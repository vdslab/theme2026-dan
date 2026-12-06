# WP2: Polygon Shape Approach Comparison (`visnotes_visual_shape_study_01`)

- esa 実験報告: https://vdslab.esa.io/posts/9385
- Git commit: `03f42f5`
- Elapsed time: `124.22s`

| Dataset | Variant | Same-Layer Overlaps | False Incl. (Total / +New / -Rem) | Max Vertex Offset (%) | Sharp Angles (<15° / <30°) | Med. Min Angle | Mean Isoperim. Ratio | 4-Dir FP Mean (Max) | Build (s) |
|---|---|---:|---|---:|---|---:|---:|---:|---:|
| `dblp_tvcg` | `S0_raw` | 0 | 663 (+0 / -0) | 0.000% | 98 / 312 | 25.1° | 4.881 | 639.2 (702) | 0.41 |
| `dblp_tvcg` | `S2_c2_repair` | 0 | 574 (+0 / -89) | 0.000% | 45 / 146 | 41.1° | 2.775 | 761.5 (860) | 0.41 |
| `dblp_tvcg` | `S3_safe_fillet` | 0 | 661 (+0 / -2) | 1.612% | 24 / 46 | 82.8° | 4.063 | 563.2 (625) | 0.29 |
| `dblp_tvcg` | `S2_S3_c2_fillet` | 0 | 569 (+0 / -5) | 1.603% | 13 / 26 | 111.7° | 2.343 | 681.8 (751) | 0.25 |
| `dblp_tvcg` | `S2_S4b_c2_env` | 0 | 574 (+0 / -0) | 0.000% | 41 / 138 | 43.7° | 2.630 | 778.5 (874) | 1.12 |
| `dblp_tvcg` | `S4b_safe_envelope` | 0 | 663 (+0 / -0) | 0.000% | 91 / 278 | 26.8° | 4.537 | 668.5 (724) | 1.15 |
| `dblp_tvcg` | `S4a_unconstrained_env` | 582 | 1704 (+1041 / -0) | 0.000% | 0 / 0 | 159.6° | 1.437 | 1739.0 (1888) | 0.14 |
| `cleaned_masuta_separated` | `S0_raw` | 0 | 3778 (+0 / -0) | 0.000% | 159 / 303 | 17.5° | 6.805 | 605.8 (684) | 1.03 |
| `cleaned_masuta_separated` | `S2_c2_repair` | 0 | 3711 (+2 / -69) | 0.000% | 136 / 275 | 18.4° | 6.191 | 582.8 (674) | 0.73 |
| `cleaned_masuta_separated` | `S3_safe_fillet` | 0 | 3761 (+1 / -18) | 1.768% | 51 / 96 | 60.2° | 5.745 | 568.5 (641) | 0.31 |
| `cleaned_masuta_separated` | `S2_S3_c2_fillet` | 0 | 3697 (+1 / -15) | 1.651% | 45 / 98 | 63.5° | 5.267 | 552.5 (633) | 0.36 |
| `cleaned_masuta_separated` | `S2_S4b_c2_env` | 0 | 3715 (+4 / -0) | 0.000% | 121 / 239 | 26.7° | 5.617 | 599.8 (694) | 1.19 |
| `cleaned_masuta_separated` | `S4b_safe_envelope` | 0 | 3784 (+6 / -0) | 0.000% | 117 / 206 | 45.1° | 5.624 | 619.5 (695) | 1.14 |
| `cleaned_masuta_separated` | `S4a_unconstrained_env` | 142 | 7223 (+3445 / -0) | 0.000% | 0 / 0 | 155.6° | 1.710 | 1112.5 (1191) | 0.14 |
| `organ_gynecologic` | `S0_raw` | 0 | 74 (+0 / -0) | 0.000% | 12 / 36 | 26.6° | 3.865 | 27.5 (55) | 0.11 |
| `organ_gynecologic` | `S3_safe_fillet` | 0 | 73 (+0 / -1) | 2.935% | 7 / 15 | 83.0° | 3.417 | 26.8 (54) | 0.08 |
| `organ_gynecologic` | `S4b_safe_envelope` | 0 | 74 (+0 / -0) | 0.000% | 9 / 24 | 47.0° | 3.472 | 29.8 (59) | 0.12 |
| `organ_gynecologic` | `S4a_unconstrained_env` | 24 | 125 (+51 / -0) | 0.000% | 0 / 0 | 156.0° | 1.768 | 48.5 (81) | 0.03 |
| `organ_urologic` | `S0_raw` | 0 | 58 (+0 / -0) | 0.000% | 9 / 22 | 24.5° | 3.321 | 36.8 (56) | 0.09 |
| `organ_urologic` | `S3_safe_fillet` | 0 | 56 (+0 / -2) | 5.453% | 0 / 4 | 69.4° | 2.867 | 33.2 (51) | 0.04 |
| `organ_urologic` | `S4b_safe_envelope` | 0 | 58 (+0 / -0) | 0.000% | 7 / 17 | 30.9° | 3.194 | 38.8 (59) | 0.08 |
| `organ_urologic` | `S4a_unconstrained_env` | 16 | 75 (+17 / -0) | 0.000% | 0 / 0 | 159.6° | 2.157 | 49.0 (74) | 0.02 |
