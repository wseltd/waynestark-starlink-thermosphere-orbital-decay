# Changelog

All notable releases of `waynestark-starlink-thermosphere-orbital-decay` are documented here.
The original published `v1.0.0` release remains preserved in git history and tag `v1.0.0`.

## v1.1.0 — 2026-12-01

Clarified the provenance of atmospheric inputs and revised the presentation for readability.
Numerical methods and reported computational results are unchanged.

- **Methods clarification (§3.2):** Explicitly stated that observed GFZ/CelesTrak space-weather indices drive all MSIS atmospheric evaluations and MSIS-based trajectory integrations, whereas WAM-IPE neutral densities are sampled separately from NASA CCMC's archived operational run (§3.4) without rerunning WAM-IPE under identical forcing histories or initialisation.
- **Readability revision (Abstract, §§3.2, 3.4, 4.5, 5, 6):** Streamlined the Abstract, broke up dense exposition sentences, removed repeated multi-decimal numerical catalogues from Discussion and Conclusion while preserving all qualifications next to the conclusions they bound, and specified that the grazing discontinuity occurred in this study's legacy centroid-shadowing implementation (`V1`).
- **Unchanged scientific record:** Zero changes to source code (`src/`), reproduction scripts (`scripts/`), configuration (`config/`), frozen evidence/results (`evidence/`, `results/`), tests (`tests/`), equations, tables, figures, or captions.
- **Metadata & manifest sync:** Recompiled `paper/Starlink_Paper1_Atmospheric_Response_and_Orbital_Consequences.pdf`, bumped `CITATION.cff` to `1.1.0`, and updated `MANIFEST.sha256`.

## v1.0.0 — 2026-11-24

Initial public standalone reproducibility release (tag `v1.0.0`).
