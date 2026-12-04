# Changelog

All notable releases of `waynestark-starlink-thermosphere-orbital-decay` are documented here.
Prior published releases (`v1.0.0`, `v1.1.0`, `v1.2.0`, `v1.2.1`, `v1.2.2`) remain preserved in git history and tags.

## v1.2.3 — 2026-12-04

Surgical wording clarification in the Paper I Abstract and Introduction acknowledging that selected post-launch position tracks and onboard drag estimates were released with Fang et al. (2022), while clarifying that those files do not provide the complete fleet-wide release states, attitude histories, and thruster manoeuvre records needed to reconstruct individual losses. Numerical methods, equations, tables, figures, captions, companion Supplementary Material, frozen evidence, and tests are unchanged.

- **Wording clarification (`paper/main.tex` Abstract & §1):** Replaced *"without flight telemetry"* with *"without complete flight and manoeuvre histories"* in the Abstract and revised the §1 statement so it does not imply an absence of public onboard drag data, while retaining the exact scope limitation on complete release states, attitude histories, and thruster manoeuvre records.
- **Metadata & manifest sync:** Recompiled `paper/Starlink_Paper1_Atmospheric_Response_and_Orbital_Consequences.pdf` (9 pages), bumped `CITATION.cff` and the §7 availability release tag to `1.2.3`, and refreshed `MANIFEST.sha256` (`139` files).

## v1.2.2 — 2026-12-02

Archived the standalone broadside Pass 16 clearance audit script and freshly executed machine-readable JSON output in the repository, regenerated Supplementary Material Table S1 directly from that JSON, and added automated cell-by-cell Table S1 verification to `verify_all_claims.py` and `tests/test_standalone_paper1.py`.

- **Archived audit script & machine-readable output:** Added `scripts/audit_broadside_170km_passes.py` and executed it live against the SHA-256-verified GFZ/CelesTrak drivers to generate `evidence/broadside_170km_pass_audit.json` (`60 s`, `30 s`, `10 s`, and `5 s` tight DOP853 refinement rows, Pass 0–17 altitude minima at `10 s`, continuous `100 km` diagnostic separation, and sub-microsecond cross-check against `evidence/referee_revision_diagnostics.json`).
- **Programmatic Table S1 generation (`paper/supplement.tex`, `paper/Starlink_Paper1_Supplementary_Material.pdf`):** Regenerated Table S1 directly from `evidence/broadside_170km_pass_audit.json` (showing explicit `rtol` and `atol` per row and full-precision rounding of `78.1770` and `78.1768 min` for the `10 s` and `5 s` runs).
- **Automated Table S1 reconciliation (`verify_all_claims.py`, `tests/test_standalone_paper1.py`):** Added automated checks verifying that `evidence/broadside_170km_pass_audit.json` matches `evidence/referee_revision_diagnostics.json` (`paper3.broadside_90deg_summary`) at `60 s` and that every cell of `paper/supplement.tex` Table S1 matches the JSON output.
- **Unchanged core science & main article:** Zero changes to `src/`, `config/`, historical frozen evidence (`evidence/atmosphere_audit.json`, `evidence/referee_revision_diagnostics.json`, `results/`), `paper/main.tex`, or `paper/Starlink_Paper1_Atmospheric_Response_and_Orbital_Consequences.pdf`.
- **Metadata & manifest sync:** Bumped `CITATION.cff` to `1.2.2` and updated `MANIFEST.sha256` (`139` files).

## v1.2.1 — 2026-12-02

Corrected Table S1 transcription entries in the companion Supplementary Material (`paper/supplement.tex` / `paper/Starlink_Paper1_Supplementary_Material.pdf`) so every step-size refinement row (`60 s`, `30 s`, `10 s`, `5 s`) matches the independent Pass 16 clearance audit verbatim, and added an explicit in-text citation to Table S1. Main manuscript (`paper/main.tex`, `paper/Starlink_Paper1_Atmospheric_Response_and_Orbital_Consequences.pdf`), numerical methods, scientific results, frozen evidence, and test/verification logic are unchanged.

## v1.2.0 — 2026-12-01

Adopted a compact two-column journal layout, moved extended verification and literature details into a companion Supplementary Material PDF, and applied two final wording refinements. Numerical methods, scientific results, frozen evidence, and test/verification logic are unchanged.

- **Two-column journal formatting (`paper/main.tex`):** Reformatted the main manuscript into a compact two-column journal layout with full-width title/abstract banner while preserving all equations, core tables, figures, captions, and essential limitations inside the main article.
- **Companion Supplementary Material (`paper/supplement.tex`, `paper/Starlink_Paper1_Supplementary_Material.pdf`):** Moved detailed model-by-model literature tables, driver-mode/closure checks, altitude-resolved WAM-IPE ratios, spline/step-size convergence bounds, and the independent pass-by-pass broadside 170 km audit into a companion PDF stored alongside the main article in `paper/`.
- **Narrowed propulsion-data wording (§5.2):** Replaced *"none of which is available in public data"* with *"The mission-specific operating histories needed for that calculation were unavailable to this study."*
- **Literally accurate `v1.1.0` preservation note:** Corrected the `v1.1.0` changelog entry below to note that an earlier repository-rename commit between `v1.0.0` and `v1.1.0` updated introductory repository-name docstrings in `tests/test_standalone_paper1.py` and `verify_all_claims.py` without changing any executable test or verification logic.
- **Metadata & manifest sync:** Bumped `CITATION.cff` to `1.2.0` and updated `MANIFEST.sha256` to include the companion Supplementary Material files.

## v1.1.0 — 2026-12-01

Clarified the provenance of atmospheric inputs and revised the presentation for readability. No changes to numerical methods, scientific results, frozen evidence, or test/verification logic (an earlier repository-rename commit between `v1.0.0` and `v1.1.0` updated only repository name strings, URLs, and introductory docstrings).

- **Methods clarification (§3.2):** Explicitly stated that observed GFZ/CelesTrak space-weather indices drive all MSIS atmospheric evaluations and MSIS-based trajectory integrations, whereas WAM-IPE neutral densities are sampled separately from NASA CCMC's archived operational run (§3.4) without rerunning WAM-IPE under identical forcing histories or initialisation.
- **Readability revision (Abstract, §§3.2, 3.4, 4.5, 5, 6):** Streamlined the Abstract, broke up dense exposition sentences, removed repeated multi-decimal numerical catalogues from Discussion and Conclusion while preserving all qualifications next to the conclusions they bound, and specified that the grazing discontinuity occurred in this study's legacy centroid-shadowing implementation (`V1`).
- **Metadata & manifest sync:** Recompiled `paper/Starlink_Paper1_Atmospheric_Response_and_Orbital_Consequences.pdf`, bumped `CITATION.cff` to `1.1.0`, and updated `MANIFEST.sha256`.

## v1.0.0 — 2026-11-24

Initial public standalone reproducibility release (tag `v1.0.0`).
