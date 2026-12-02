"""Standalone unit & verification tests for waynestark-starlink-thermosphere-orbital-decay (Paper I)."""
from __future__ import annotations

import datetime as dt
import json
import re
import subprocess
import sys
from pathlib import Path
import pytest

from thermosphere_consequence.drivers.space_weather import KpApSeries
from thermosphere_consequence.providers.nrlmsise00 import Nrlmsise00Provider
from thermosphere_consequence.protocols.atmosphere import DriverState

REPO = Path(__file__).resolve().parents[1]


def test_daily_ap_calendar_day_and_incomplete_rejection() -> None:
    day3 = (9.0, 27.0, 32.0, 67.0, 48.0, 27.0, 15.0, 12.0)
    day4 = (27.0, 27.0, 22.0, 22.0, 27.0, 56.0, 48.0, 27.0)
    times = tuple(dt.datetime(2022, 2, 3, h, 0, tzinfo=dt.UTC) for h in range(0, 24, 3)) + tuple(
        dt.datetime(2022, 2, 4, h, 0, tzinfo=dt.UTC) for h in range(0, 24, 3)
    )
    series = KpApSeries(times_utc=times, kp=(3.0,) * 16, ap=day3 + day4, status_flags=("definitive",) * 16)
    assert series.daily_ap_for(dt.datetime(2022, 2, 4, 20, 0, tzinfo=dt.UTC)) == pytest.approx(32.0, rel=1e-12)

    partial = KpApSeries(times_utc=times[:7], kp=(3.0,) * 7, ap=day3[:7], status_flags=("definitive",) * 7)
    with pytest.raises(ValueError, match="incomplete UTC calendar-day"):
        partial.daily_ap_for(dt.datetime(2022, 2, 3, 18, 0, tzinfo=dt.UTC))


def test_nrlmsise00_caveat_is_qualified_not_universal_lower_bound() -> None:
    st = Nrlmsise00Provider().state_at(
        dt.datetime(2022, 2, 4, 20, 0, tzinfo=dt.UTC), 210e3, 53.22, 0.0,
        DriverState(f107=128.2, f107a=109.1, ap_daily=32.0, ap_history=(32.0,) * 7),
    )
    note = " ".join(st.notes)
    assert "not an established universal lower bound" in note
    assert "Treat enhancement as a lower bound" not in note


def test_supplement_table_s1_matches_pass_audit_json() -> None:
    audit = json.loads((REPO / "evidence/broadside_170km_pass_audit.json").read_text(encoding="utf-8"))
    diag = json.loads((REPO / "evidence/referee_revision_diagnostics.json").read_text(encoding="utf-8"))
    frozen_90 = diag["paper3"]["broadside_90deg_summary"]
    frozen_dt_min = (
        float(frozen_90["orbital_storm_170km_days"]["V2"])
        - float(frozen_90["orbital_storm_170km_days"]["V3_pair"])
    ) * 1440.0
    assert audit["refinement_summary"][0]["crossing_diff_v2_minus_v3_min"] == pytest.approx(frozen_dt_min, abs=1e-5)

    supp_tex = (REPO / "paper/supplement.tex").read_text(encoding="utf-8")
    tab_m = re.search(r"\\label\{tab:supp-broadside\}.*?\\midrule(.*?)\\bottomrule", supp_tex, re.DOTALL)
    assert tab_m is not None
    tex_rows = [ln.strip() for ln in tab_m.group(1).splitlines() if "&" in ln]
    assert len(tex_rows) == 4
    for tex_line, rec in zip(tex_rows, audit["refinement_summary"]):
        cells = [c.strip().rstrip("\\").strip() for c in tex_line.split("&")]
        assert cells[1] == f"${rec['pass16_v2_clearance_m']:+.3f}$"
        assert cells[2] == f"${rec['pass16_v3_pair_clearance_m']:+.3f}$"
        assert cells[3] == f"${rec['crossing_diff_v2_minus_v3_min']:.4f}$"


def test_verify_all_claims_passes() -> None:
    cp = subprocess.run([sys.executable, str(REPO / "verify_all_claims.py")], cwd=str(REPO), capture_output=True, text=True, check=True)
    assert "OVERALL: PASS" in cp.stdout
