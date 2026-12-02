# Changelog

All notable releases of `waynestark-starlink-thermosphere-orbital-decay` are documented here.
Prior published releases (`v1.0.0`, `v1.1.0`, `v1.2.0`) remain preserved in git history and tags.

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
