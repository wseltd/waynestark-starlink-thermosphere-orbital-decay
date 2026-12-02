#!/usr/bin/env python3
"""Independent pass-by-pass numerical audit of Paper I broadside (90 deg)
observed-driver V2 (collimated-area) vs V3-pair (kinetic cavity) first crossings
of 170 km geodetic altitude across DOP853 step-size and tolerance refinement.

For each configuration (max_step = 60 s, 30 s, 10 s at rtol=1e-9/atol=1e-6, and
max_step = 5 s at rtol=1e-11/atol=1e-8), this script:
  1. Verifies the SHA-256 digests of the consumed GFZ Kp/ap and CelesTrak F10.7
     raw drivers against evidence/DATA_MANIFEST_PAPER1.json.
  2. Reproduces both DOP853 trajectories with continuous dense output.
  3. Numbers orbital revolutions from the common deployment epoch (t = 0):
       - Pass 0 (partial_initial): [0, t_apogee_1]
       - Pass k (complete, k >= 1): [t_apogee_k, t_apogee_{k+1}]
       - Partial final pass (if applicable): [t_apogee_last, t_end]
     using local maxima of geocentric radius |r(t)| as apogees.
  4. Independently locates the global WGS-84 geodetic altitude minimum on every
     pass and every descending/ascending 170 km crossing via dense-output scan +
     bounded minimization + Brent root finding (brentq, xtol=1e-12 s).
  5. Cross-checks the 60 s crossings against evidence/referee_revision_diagnostics.json
     (paper3.broadside_90deg_summary), writes a deterministic machine-readable
     JSON output to evidence/broadside_170km_pass_audit.json, and optionally
     renders Table S1 for paper/supplement.tex directly from that JSON.

CPU-only.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import hashlib
import importlib.util
import json
import math
import os
import re
import sys
from pathlib import Path
from typing import Any

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
os.environ["BLIS_NUM_THREADS"] = "1"

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

REPO = Path(__file__).resolve().parents[1]
if str(REPO / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "src"))

_SPEC = importlib.util.spec_from_file_location(
    "paper1_diag", REPO / "scripts/run_referee_revision_diagnostics.py"
)
assert _SPEC is not None and _SPEC.loader is not None
_P1 = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(_P1)

from thermosphere_consequence.aerodynamics.proxy_geometry import starlink_like_proxy  # noqa: E402
from thermosphere_consequence.domain.constants import MU_EARTH, OMEGA_EARTH  # noqa: E402
from thermosphere_consequence.drivers import space_weather as sw  # noqa: E402
from thermosphere_consequence.drivers.raw_store import RawStore  # noqa: E402
from thermosphere_consequence.events import starlink_g4_7 as EV  # noqa: E402
from thermosphere_consequence.propagation.propagator import (  # noqa: E402
    REENTRY_ALTITUDE_M,
    geodetic_altitude,
    geodetic_latlon,
    j2_acceleration,
)

THRESHOLD_M = 170_000.0
REENTRY_DIAG_M = 100_000.0
KB = 1.380649e-23
DEPLOY_TS = int(EV.DEPLOYMENT_UTC.timestamp())

REFINEMENT_CONFIGS: tuple[tuple[str, float, float, float], ...] = (
    ("60s_pub", 60.0, 1e-9, 1e-6),
    ("30s_chk", 30.0, 1e-9, 1e-6),
    ("10s_ref", 10.0, 1e-9, 1e-6),
    ("5s_tight", 5.0, 1e-11, 1e-8),
)


def verify_raw_drivers(raw_dir: Path) -> dict[str, str]:
    """Verify the three consumed GFZ/CelesTrak files against DATA_MANIFEST_PAPER1.json."""
    manifest = json.loads((REPO / "evidence/DATA_MANIFEST_PAPER1.json").read_text(encoding="utf-8"))
    pinned: dict[str, str] = {}
    for asset in manifest["assets"]:
        for rel, sha in zip(asset["payload_paths"], asset["computed_sha256"]):
            pinned[rel] = sha

    verified: dict[str, str] = {}
    for rel in (
        "data/raw/gfz/kp_2022_extended.json",
        "data/raw/gfz/kp_2022_extended_ap.json",
        "data/raw/celestrak/sw_last5years.csv",
    ):
        local_path = raw_dir / rel.removeprefix("data/raw/")
        if not local_path.is_file():
            raise FileNotFoundError(
                f"Missing required space-weather driver {local_path}. "
                "Run scripts/fetch_drivers.py or pass --raw-dir."
            )
        actual_sha = hashlib.sha256(local_path.read_bytes()).hexdigest()
        if actual_sha != pinned[rel]:
            raise RuntimeError(f"SHA-256 mismatch for {rel}: {actual_sha} != {pinned[rel]}")
        verified[rel] = actual_sha
    return verified


def _run_one_case(
    task: tuple[str, str, float, float, float, str, dict[str, float], dict[str, Any] | None],
) -> dict[str, Any]:
    label, mode, max_step_s, rtol, atol, raw_dir_str, msis_masses, spline_payload = task
    store = RawStore(Path(raw_dir_str))
    kp = sw.parse_gfz_kp_ap(
        store.read("gfz", "kp_2022_extended", ".json"),
        store.read("gfz", "kp_2022_extended_ap", ".json"),
    )
    f107 = sw.parse_celestrak_f107(store.read("celestrak", "sw_last5years", ".csv"))
    fast_msis = _P1.FastMsis00Evaluator(kp, f107, quiet_ap=None)
    spline = (
        _P1.CavityPairSplineSurrogate.from_payload(spline_payload)
        if (mode == "v3_kinetic_cavity" and spline_payload is not None)
        else None
    )
    proxy = starlink_like_proxy()
    pos0, vel0 = EV.insertion_state_vectors()
    omega_vec = np.array([0.0, 0.0, OMEGA_EARTH.value], dtype=float)
    mass_kg = float(EV.MASS_KG_NOMINAL)
    rad = math.radians(90.0)
    ca, sa = math.cos(rad), math.sin(rad)
    u_sc_body = np.array([ca, 0.0, sa], dtype=float)
    sp_order = ["N2", "O2", "O", "He", "H", "Ar", "N", "anomalous_O"]
    m_arr = np.array([msis_masses[s] for s in sp_order], dtype=np.float64)

    def rhs(t_s: float, y: np.ndarray) -> np.ndarray:
        r = y[:3]
        v = y[3:]
        alt_m = geodetic_altitude(r)
        acc_grav = -MU_EARTH.value * r / (np.linalg.norm(r) ** 3) + j2_acceleration(r)
        if alt_m < REENTRY_ALTITUDE_M:
            return np.concatenate([v, acc_grav])

        unix_s = DEPLOY_TS + float(t_s)
        gmst = _P1._gmst_from_unix(unix_s)
        lat_d, lon_d = geodetic_latlon(r, gmst)
        raw = fast_msis.eval_unix(unix_s, alt_m, lat_d, lon_d)
        nds = np.asarray(raw[1:9], dtype=np.float64)
        nds = np.where(np.isnan(nds), 0.0, nds)
        tk = float(raw[10])

        v_rel = v - np.cross(omega_vec, r)
        speed = float(np.linalg.norm(v_rel))
        x_ram = v_rel / speed
        r_hat = r / np.linalg.norm(r)
        z_raw = r_hat - float(r_hat @ x_ram) * x_ram
        z_ram = z_raw / np.linalg.norm(z_raw)

        f_body = np.zeros(3, dtype=float)
        for k_sp, _sym in enumerate(sp_order):
            nd = float(nds[k_sp])
            if nd <= 0.0:
                continue
            m_j = float(m_arr[k_sp])
            s_j = speed * math.sqrt(m_j / (2.0 * KB * tk))
            q_j = 0.5 * nd * m_j * (speed ** 2)

            v3_vecs = spline.eval_body_vectors(s_j, 0.998, 300.0, tk) if spline is not None else None
            for fac in proxy.facets:
                n_vec = np.asarray(fac.normal_body, dtype=float)
                mu = float(n_vec @ u_sc_body)
                mu = 0.0 if abs(mu) <= 1e-12 else mu
                ell = math.sqrt(max(0.0, 1.0 - mu * mu))
                is_bus_top = (abs(fac.centroid_body[2] - 0.1) < 1e-6 and fac.normal_body[2] > 0.9)
                is_arr_bot = (abs(fac.centroid_body[2] - 1.0) < 1e-6 and fac.normal_body[2] < -0.9)

                if v3_vecs is not None and is_bus_top:
                    f_body += fac.area_m2 * q_j * v3_vecs[0]
                    continue
                if v3_vecs is not None and is_arr_bot:
                    f_body += fac.area_m2 * q_j * v3_vecs[1]
                    continue

                cd, cl = _P1._sentman_cd_cl(s_j, mu, 0.998, 300.0, tk)
                chi = min(1.0, 0.9 * abs(ca / sa) / 2.8) if (is_bus_top and sa > 1e-12) else 1.0
                if chi == 0.0:
                    continue
                if ell > 1e-12:
                    w_hat = (n_vec - mu * u_sc_body) / ell
                    f_body += fac.area_m2 * q_j * chi * (-cd * u_sc_body - cl * w_hat)
                else:
                    f_body += fac.area_m2 * q_j * chi * (-cd * u_sc_body)

        f_x_ram = float(f_body[0] * ca + f_body[2] * sa)
        f_z_ram = float(-f_body[0] * sa + f_body[2] * ca)
        acc_aero = (f_x_ram * x_ram + f_z_ram * z_ram) / mass_kg
        return np.concatenate([v, acc_grav + acc_aero])

    def ev_170(t_s: float, y: np.ndarray) -> float:
        return geodetic_altitude(y[:3]) - THRESHOLD_M

    ev_170.direction = -1.0  # type: ignore[attr-defined]
    ev_170.terminal = False  # type: ignore[attr-defined]

    def ev_100(t_s: float, y: np.ndarray) -> float:
        return geodetic_altitude(y[:3]) - REENTRY_DIAG_M

    ev_100.direction = -1.0  # type: ignore[attr-defined]
    ev_100.terminal = True  # type: ignore[attr-defined]

    y0 = np.concatenate([np.asarray(pos0, dtype=float), np.asarray(vel0, dtype=float)])
    sol = solve_ivp(
        rhs,
        (0.0, 1.15 * 86400.0),
        y0,
        method="DOP853",
        rtol=rtol,
        atol=atol,
        max_step=max_step_s,
        events=[ev_170, ev_100],
        dense_output=True,
    )
    assert sol.sol is not None

    t_final = float(sol.t[-1])
    t_grid = np.arange(0.0, t_final, 1.0, dtype=float)
    if t_grid[-1] < t_final:
        t_grid = np.append(t_grid, t_final)

    y_grid = sol.sol(t_grid)
    r_mag = np.linalg.norm(y_grid[:3, :], axis=0)
    h_grid = np.array([geodetic_altitude(y_grid[:3, i]) for i in range(t_grid.size)], dtype=float)

    def r_of_t(t_val: float) -> float:
        return float(np.linalg.norm(sol.sol(float(t_val))[:3]))

    def h_of_t(t_val: float) -> float:
        return float(geodetic_altitude(sol.sol(float(t_val))[:3]))

    apogee_times: list[float] = []
    for i in range(1, r_mag.size - 1):
        if r_mag[i] >= r_mag[i - 1] and r_mag[i] > r_mag[i + 1]:
            if apogee_times and (t_grid[i] - apogee_times[-1]) < 1800.0:
                continue
            a = float(t_grid[max(0, i - 2)])
            b = float(t_grid[min(t_grid.size - 1, i + 2)])
            res = minimize_scalar(lambda tt: -r_of_t(tt), bounds=(a, b), method="bounded", options={"xatol": 1e-9})
            apogee_times.append(float(res.x))

    pass_bounds: list[tuple[int, str, float, float]] = [(0, "partial_initial", 0.0, apogee_times[0])]
    for k in range(len(apogee_times) - 1):
        pass_bounds.append((k + 1, "complete", apogee_times[k], apogee_times[k + 1]))
    if apogee_times[-1] < t_final - 1.0:
        pass_bounds.append((len(apogee_times), "partial_final", apogee_times[-1], t_final))

    passes_info: list[dict[str, Any]] = []
    all_desc: list[dict[str, Any]] = []

    for pass_num, kind, ta, tb in pass_bounds:
        i0 = int(np.searchsorted(t_grid, ta, side="left"))
        i1 = int(np.searchsorted(t_grid, tb, side="right"))
        sub_t = t_grid[i0:i1]
        sub_h = h_grid[i0:i1]

        cands: list[tuple[float, float]] = [(ta, h_of_t(ta)), (tb, h_of_t(tb))]
        for j in range(1, sub_h.size - 1):
            if sub_h[j] <= sub_h[j - 1] and sub_h[j] <= sub_h[j + 1]:
                ba = max(ta, float(sub_t[max(0, j - 2)]))
                bb = min(tb, float(sub_t[min(sub_t.size - 1, j + 2)]))
                res = minimize_scalar(h_of_t, bounds=(ba, bb), method="bounded", options={"xatol": 1e-10})
                cands.append((float(res.x), float(res.fun)))
        t_min, h_min = min(cands, key=lambda pair: pair[1])
        r_min = sol.sol(t_min)[:3]
        lat_min, lon_min = geodetic_latlon(r_min, _P1._gmst_from_unix(DEPLOY_TS + t_min))

        desc_s: list[float] = []
        asc_s: list[float] = []
        for j in range(0, sub_h.size - 1):
            f0 = float(sub_h[j] - THRESHOLD_M)
            f1 = float(sub_h[j + 1] - THRESHOLD_M)
            if f0 >= 0.0 and f1 < 0.0:
                tc = float(brentq(lambda tt: h_of_t(tt) - THRESHOLD_M, float(sub_t[j]), float(sub_t[j + 1]), xtol=1e-12, rtol=1e-14))
                desc_s.append(tc)
                all_desc.append({"pass_num": pass_num, "kind": kind, "t_s": tc})
            elif f0 < 0.0 and f1 >= 0.0:
                tc = float(brentq(lambda tt: h_of_t(tt) - THRESHOLD_M, float(sub_t[j]), float(sub_t[j + 1]), xtol=1e-12, rtol=1e-14))
                asc_s.append(tc)
            elif f0 > 0.0 and f1 > 0.0 and min(sub_h[j], sub_h[j + 1]) < THRESHOLD_M + 50.0:
                res_sub = minimize_scalar(h_of_t, bounds=(float(sub_t[j]), float(sub_t[j + 1])), method="bounded", options={"xatol": 1e-10})
                if float(res_sub.fun) < THRESHOLD_M:
                    tc = float(brentq(lambda tt: h_of_t(tt) - THRESHOLD_M, float(sub_t[j]), float(res_sub.x), xtol=1e-12, rtol=1e-14))
                    desc_s.append(tc)
                    all_desc.append({"pass_num": pass_num, "kind": kind, "t_s": tc})

        passes_info.append({
            "pass_num": pass_num,
            "kind": kind,
            "t_start_s": round(ta, 6),
            "t_end_s": round(tb, 6),
            "t_min_s": round(t_min, 6),
            "t_min_h": round(t_min / 3600.0, 6),
            "h_min_m": round(h_min, 6),
            "clearance_m": round(h_min - THRESHOLD_M, 6),
            "lat_min_deg": round(float(lat_min), 4),
            "lon_min_deg": round(float(lon_min), 4),
            "desc_crossings_s": [round(x, 6) for x in desc_s],
            "asc_crossings_s": [round(x, 6) for x in asc_s],
        })

    first_crossing = all_desc[0] if all_desc else None
    ev170_list = [float(x) for x in sol.t_events[0]]
    ev100_list = [float(x) for x in sol.t_events[1]]
    return {
        "label": label,
        "mode": mode,
        "max_step_s": max_step_s,
        "rtol": rtol,
        "atol": atol,
        "n_steps": int(sol.t.size - 1),
        "t_final_s": round(t_final, 6),
        "first_crossing_170km_independent": {
            "pass_num": int(first_crossing["pass_num"]),
            "kind": str(first_crossing["kind"]),
            "t_s": round(float(first_crossing["t_s"]), 6),
        } if first_crossing else None,
        "solver_ev170_first_s": round(ev170_list[0], 6) if ev170_list else None,
        "indep_minus_solver_s": (
            float(first_crossing["t_s"]) - ev170_list[0]
            if (first_crossing and ev170_list)
            else None
        ),
        "solver_ev100_first_s": round(ev100_list[0], 6) if ev100_list else None,
        "passes": passes_info,
    }


def _fmt_sci_tex(val: float) -> str:
    exp = int(math.floor(math.log10(abs(val))))
    mant = val / (10.0 ** exp)
    return f"${mant:.2f}\\times10^{{{exp}}}$"


def render_table_s1_latex(payload: dict[str, Any]) -> str:
    """Deterministically generate LaTeX Table S1 directly from the JSON audit payload."""
    rows_tex = []
    for row in payload["refinement_summary"]:
        ms = int(round(row["max_step_s"]))
        rtol_exp = int(round(math.log10(row["rtol"])))
        atol_exp = int(round(math.log10(row["atol"])))
        setting = (
            f"$\\Delta t_{{\\max}}={ms}\\unit{{s}}$, $\\mathrm{{rtol}}/\\mathrm{{atol}}=10^{{{rtol_exp}}}/10^{{{atol_exp}}}$"
        )
        v2_cl = f"${row['pass16_v2_clearance_m']:+.3f}$"
        v3_cl = f"${row['pass16_v3_pair_clearance_m']:+.3f}$"
        dt_min = f"${row['crossing_diff_v2_minus_v3_min']:.4f}$"
        ev_diff = _fmt_sci_tex(row["max_abs_indep_minus_ev170_s"])
        rows_tex.append(f"{setting} & {v2_cl} & {v3_cl} & {dt_min} & {ev_diff} \\\\")

    return "\n".join([
        r"\begin{table}[htbp]",
        r"\centering",
        r"\footnotesize",
        r"\setlength{\tabcolsep}{4.5pt}",
        r"\caption{Independent pass-by-pass audit of the critical broadside ($90\degree$, observed drivers, NRLMSISE-00) perigee passes near $170\unit{km}$ geodetic altitude across integrator refinement (generated directly from \nolinkurl{evidence/broadside_170km_pass_audit.json}).}",
        r"\label{tab:supp-broadside}",
        r"\begin{tabular}{lrrrr}",
        r"\toprule",
        r"integration setting & Pass~16 \texttt{V2} min & Pass~16 \texttt{V3-pair} min & crossing diff. & max root diff. \\",
        r" & $h - 170\unit{km}$ (m) & $h - 170\unit{km}$ (m) & (\texttt{V2}$-$\texttt{V3-pair}, min) & $|t_{\mathrm{indep}} - t_{\mathrm{ev}}|$ (s) \\",
        r"\midrule",
        *rows_tex,
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{table}",
    ])


def run_audit(raw_dir: Path) -> dict[str, Any]:
    verified_drivers = verify_raw_drivers(raw_dir)
    frozen = json.loads((REPO / "evidence/referee_revision_diagnostics.json").read_text(encoding="utf-8"))
    frozen_90 = frozen["paper3"]["broadside_90deg_summary"]

    sp_rows = list(csv.DictReader((REPO / "results/species_resolved_gsi/species_force_summary.csv").open(encoding="utf-8")))
    masses_kg = {r["species"]: float(r["molecular_mass_kg"]) for r in sp_rows}
    msis_masses = {s: masses_kg[s] for s in ("N2", "O2", "O", "He", "H", "Ar", "N", "anomalous_O")}
    spline_90_payload = _P1.CavityPairSplineSurrogate(90.0, s_min=0.25, s_max=30.0, n_pts=120).to_payload()

    tasks = []
    for label, max_step_s, rtol, atol in REFINEMENT_CONFIGS:
        for mode in ("v2_collimated_area", "v3_kinetic_cavity"):
            tasks.append((
                label, mode, max_step_s, rtol, atol, str(raw_dir), msis_masses,
                spline_90_payload if mode == "v3_kinetic_cavity" else None,
            ))

    n_workers = min(len(tasks), max(1, min(8, os.cpu_count() or 1)))
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        raw_out = list(pool.map(_run_one_case, tasks))

    results: dict[str, dict[str, Any]] = {lbl: {} for lbl, *_ in REFINEMENT_CONFIGS}
    for item in raw_out:
        results[item["label"]][item["mode"]] = item

    v2_10 = results["10s_ref"]["v2_collimated_area"]
    v3_10 = results["10s_ref"]["v3_kinetic_cavity"]
    crit_pass = int(v3_10["first_crossing_170km_independent"]["pass_num"])
    v2_pass = int(v2_10["first_crossing_170km_independent"]["pass_num"])

    refinement_summary: list[dict[str, Any]] = []
    for label, max_step_s, rtol, atol in REFINEMENT_CONFIGS:
        r2 = results[label]["v2_collimated_area"]
        r3 = results[label]["v3_kinetic_cavity"]
        c2 = next(p for p in r2["passes"] if p["pass_num"] == crit_pass)
        c3 = next(p for p in r3["passes"] if p["pass_num"] == crit_pass)
        t2_s = float(r2["first_crossing_170km_independent"]["t_s"])
        t3_s = float(r3["first_crossing_170km_independent"]["t_s"])
        dt_170_s = t2_s - t3_s
        t2_100_s = float(r2["solver_ev100_first_s"])
        t3_100_s = float(r3["solver_ev100_first_s"])
        dt_100_s = t2_100_s - t3_100_s
        refinement_summary.append({
            "label": label,
            "max_step_s": max_step_s,
            "rtol": rtol,
            "atol": atol,
            "critical_pass": crit_pass,
            "v2_first_crossing_pass": int(r2["first_crossing_170km_independent"]["pass_num"]),
            "v3_pair_first_crossing_pass": int(r3["first_crossing_170km_independent"]["pass_num"]),
            "pass16_v2_h_min_m": c2["h_min_m"],
            "pass16_v2_clearance_m": c2["clearance_m"],
            "pass16_v3_pair_h_min_m": c3["h_min_m"],
            "pass16_v3_pair_clearance_m": c3["clearance_m"],
            "pass16_v2_minus_v3_pair_m": round(c2["h_min_m"] - c3["h_min_m"], 6),
            "t170_v3_pair_indep_s": t3_s,
            "t170_v2_indep_s": t2_s,
            "t170_v3_pair_ev_s": r3["solver_ev170_first_s"],
            "t170_v2_ev_s": r2["solver_ev170_first_s"],
            "crossing_diff_v2_minus_v3_s": round(dt_170_s, 6),
            "crossing_diff_v2_minus_v3_min": round(dt_170_s / 60.0, 6),
            "max_abs_indep_minus_ev170_s": float(
                f"{max(abs(r2['indep_minus_solver_s']), abs(r3['indep_minus_solver_s'])):.6e}"
            ),
            "t100_v2_ev_s": t2_100_s,
            "t100_v3_pair_ev_s": t3_100_s,
            "reentry_100km_diff_v2_minus_v3_min": round(dt_100_s / 60.0, 6),
            "reentry_100km_diff_pct": round(100.0 * dt_100_s / t2_100_s, 6),
        })

    v2_60 = refinement_summary[0]["t170_v2_indep_s"]
    v3_60 = refinement_summary[0]["t170_v3_pair_indep_s"]
    frozen_v2_s = float(frozen_90["orbital_storm_170km_days"]["V2"]) * 86400.0
    frozen_v3_s = float(frozen_90["orbital_storm_170km_days"]["V3_pair"]) * 86400.0

    v2_clearances = [r["pass16_v2_clearance_m"] for r in refinement_summary]
    dt_mins = [r["crossing_diff_v2_minus_v3_min"] for r in refinement_summary]

    p2_map = {p["pass_num"]: p for p in v2_10["passes"]}
    p3_map = {p["pass_num"]: p for p in v3_10["passes"]}
    pass_by_pass_10s = []
    for pnum in range(0, v2_pass + 1):
        p2, p3 = p2_map[pnum], p3_map[pnum]
        pass_by_pass_10s.append({
            "pass_num": pnum,
            "kind": p2["kind"],
            "v2_t_min_h": p2["t_min_h"],
            "v2_h_min_m": p2["h_min_m"],
            "v2_clearance_m": p2["clearance_m"],
            "v3_pair_t_min_h": p3["t_min_h"],
            "v3_pair_h_min_m": p3["h_min_m"],
            "v3_pair_clearance_m": p3["clearance_m"],
            "v2_minus_v3_pair_m": round(p2["h_min_m"] - p3["h_min_m"], 6),
        })

    return {
        "schema": "paper1-broadside-170km-pass-audit/1",
        "deployment_utc": EV.DEPLOYMENT_UTC.isoformat(),
        "pitch_deg": 90.0,
        "atmosphere_model": "NRLMSISE-00",
        "driver_branch": "observed",
        "threshold_altitude_m": THRESHOLD_M,
        "reentry_diagnostic_altitude_m": REENTRY_DIAG_M,
        "verified_raw_driver_sha256": verified_drivers,
        "critical_pass": crit_pass,
        "v2_first_crossing_pass": v2_pass,
        "v3_pair_first_crossing_pass": crit_pass,
        "summary_bounds": {
            "pass16_v2_clearance_min_m": min(v2_clearances),
            "pass16_v2_clearance_max_m": max(v2_clearances),
            "pass16_v2_clearance_spread_m": round(max(v2_clearances) - min(v2_clearances), 6),
            "crossing_diff_min_spread_min": round(max(dt_mins) - min(dt_mins), 6),
        },
        "frozen_diagnostics_cross_check_60s": {
            "source_file": "evidence/referee_revision_diagnostics.json",
            "frozen_v2_t170_s": round(frozen_v2_s, 6),
            "frozen_v3_pair_t170_s": round(frozen_v3_s, 6),
            "frozen_crossing_diff_min": round((frozen_v2_s - frozen_v3_s) / 60.0, 6),
            "abs_diff_v2_s": float(f"{abs(v2_60 - frozen_v2_s):.6e}"),
            "abs_diff_v3_pair_s": float(f"{abs(v3_60 - frozen_v3_s):.6e}"),
        },
        "refinement_summary": refinement_summary,
        "pass_by_pass_10s": pass_by_pass_10s,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=REPO / "data/raw",
        help="Directory containing gfz/ and celestrak/ raw space-weather drivers (default: data/raw).",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=REPO / "evidence/broadside_170km_pass_audit.json",
        help="Destination path for machine-readable JSON audit output.",
    )
    parser.add_argument(
        "--update-supplement-table",
        action="store_true",
        help="Replace Table S1 (tab:supp-broadside) inside paper/supplement.tex directly from the JSON output.",
    )
    args = parser.parse_args()

    payload = run_audit(args.raw_dir)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {args.output}")

    for row in payload["refinement_summary"]:
        print(
            f"  {row['label']:8s} (max_step={row['max_step_s']:4.1f}s, rtol={row['rtol']:.0e}, atol={row['atol']:.0e}): "
            f"P16 V2={row['pass16_v2_clearance_m']:+8.3f} m | V3={row['pass16_v3_pair_clearance_m']:+9.3f} m | "
            f"dt170={row['crossing_diff_v2_minus_v3_min']:.5f} min | max|indep-ev|={row['max_abs_indep_minus_ev170_s']:.2e} s | "
            f"dt100={row['reentry_100km_diff_v2_minus_v3_min']:.4f} min ({row['reentry_100km_diff_pct']:.3f}%)"
        )

    if args.update_supplement_table:
        supp_path = REPO / "paper/supplement.tex"
        tex = supp_path.read_text(encoding="utf-8")
        new_table = render_table_s1_latex(payload)
        pat = re.compile(
            r"\\begin\{table\}\[htbp\].*?\\label\{tab:supp-broadside\}.*?\\end\{table\}",
            re.DOTALL,
        )
        updated, count = pat.subn(lambda _m: new_table, tex, count=1)
        if count != 1:
            raise RuntimeError("Could not locate unique tab:supp-broadside environment in paper/supplement.tex")
        supp_path.write_text(updated, encoding="utf-8")
        print(f"Programmatically updated Table S1 in {supp_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
