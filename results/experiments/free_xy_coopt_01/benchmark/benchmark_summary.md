# Phase 3 Unified Benchmark Summary (`free_xy_coopt_01`)

- Generated UTC: `2026-12-09T07:48:38.705871+00:00`
- Git commit: `1758396dcd06f5f7187441f91a4be680d160e6fe`
- Total cases: `156` (OK: `145`, Timeout: `11`, Failed: `0`)
- `STRtree` violations across all OK cases: `0`

| Dataset | Method | Seed | Status | Time(s) | K | B | P(z) | 0-Sh | 4D-FP(Span/Med/Core) | FI(Cov) | Reg | kNN5 | Valid |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | :---: |
| `dblp_tpami` | `B1_sfdp_greedy` | 0 | ok | 1.58 | 3 | 30 | 0 | 1 | 1.0/1.0/1.0 | 3 | 1.875 | 0.740 | PASS |
| `dblp_tpami` | `B2_published` | 0 | ok | 1.51 | 3 | 20 | 0 | 0 | 0.0/0.0/0.0 | 4 | 1.849 | 1.000 | PASS |
| `dblp_tpami` | `B2_scratch_paper` | 0 | ok | 9.15 | 5 | 57 | 0 | 20 | 25.25/24.25/24.25 | 87 | 1.007 | 0.415 | PASS |
| `dblp_tpami` | `B2_scratch_scalable` | 0 | timeout | 20.0706 | — | — | — | — | — | — | — | — | solve_polygon_layout.py (scalable) timed out  |
| `dblp_tpami` | `B3_L0_c2` | 0 | ok | 10.98 | 3 | 20 | 0 | 0 | 0.5/0.0/0.25 | 4 | 1.294 | 0.818 | PASS |
| `dblp_tpami` | `B3_L1_mono` | 0 | ok | 11.13 | 3 | 20 | 0 | 0 | 0.5/0.0/0.25 | 4 | 1.297 | 0.821 | PASS |
| `dblp_tpami` | `CoOpt_v2_ModeB` | 0 | ok | 10.31 | 4 | 56 | 0 | 1 | 3.75/1.5/2.75 | 5 | 1.082 | 0.474 | PASS |
| `dblp_tpami` | `CoOpt_v2_ModeA_mid` | 0 | ok | 10.11 | 3 | 21 | 0 | 0 | 0.75/0.0/0.75 | 0 | 1.053 | 0.743 | PASS |
| `dblp_tpami` | `CoOpt_v2_ModeA_low` | 0 | ok | 10.10 | 3 | 21 | 0 | 0 | 1.25/0.0/1.0 | 1 | 1.057 | 0.732 | PASS |
| `dblp_tor_2020` | `B1_sfdp_greedy` | 0 | ok | 3.06 | 3 | 104 | 1 | 2 | 3.5/2.5/3.75 | 13 | 2.533 | 0.687 | PASS |
| `dblp_tor_2020` | `B2_published` | 0 | ok | 2.52 | 3 | 57 | 0 | 0 | 2.25/0.25/1.0 | 9 | 2.309 | 1.000 | PASS |
| `dblp_tor_2020` | `B2_scratch_paper` | 0 | ok | 14.78 | 4 | 105 | 0 | 17 | 24.25/15.5/21.5 | 154 | 1.006 | 0.400 | PASS |
| `dblp_tor_2020` | `B2_scratch_scalable` | 0 | timeout | 20.0746 | — | — | — | — | — | — | — | — | solve_polygon_layout.py (scalable) timed out  |
| `dblp_tor_2020` | `B3_L0_c2` | 0 | ok | 13.41 | 3 | 57 | 0 | 0 | 2.5/0.5/2.25 | 8 | 1.525 | 0.839 | PASS |
| `dblp_tor_2020` | `B3_L1_mono` | 0 | ok | 13.19 | 3 | 57 | 0 | 0 | 1.75/0.5/1.75 | 8 | 1.530 | 0.845 | PASS |
| `dblp_tor_2020` | `CoOpt_v2_ModeB` | 0 | ok | 14.21 | 4 | 103 | 0 | 7 | 18.0/9.25/15.25 | 10 | 1.162 | 0.414 | PASS |
| `dblp_tor_2020` | `CoOpt_v2_ModeA_mid` | 0 | ok | 16.45 | 3 | 54 | 0 | 0 | 1.0/0.0/0.5 | 2 | 1.065 | 0.724 | PASS |
| `dblp_tor_2020` | `CoOpt_v2_ModeA_low` | 0 | ok | 16.42 | 3 | 59 | 0 | 0 | 1.5/0.0/0.5 | 0 | 1.066 | 0.690 | PASS |
| `dblp_tvcg` | `B1_sfdp_greedy` | 0 | ok | 5.91 | 9 | 671 | 71 | 629 | 588.0/606.75/581.0 | 539 | 3.897 | 0.404 | PASS |
| `dblp_tvcg` | `B2_published` | 0 | ok | 9.59 | 10 | 420 | 19 | 634 | 598.75/629.5/622.0 | 663 | 3.413 | 1.000 | PASS |
| `dblp_tvcg` | `B2_scratch_paper` | 0 | timeout | 20.0754 | — | — | — | — | — | — | — | — | solve_polygon_layout.py (paper) timed out aft |
| `dblp_tvcg` | `B2_scratch_scalable` | 0 | timeout | 20.1077 | — | — | — | — | — | — | — | — | solve_polygon_layout.py (scalable) timed out  |
| `dblp_tvcg` | `B3_L0_c2` | 0 | ok | 7.31 | 10 | 411 | 22 | 634 | 654.75/672.0/675.25 | 589 | 2.107 | 0.773 | PASS |
| `dblp_tvcg` | `B3_L1_mono` | 0 | ok | 62.49 | 9 | 367 | 5 | 483 | 577.5/590.75/590.25 | 162 | 1.929 | 0.616 | PASS |
| `dblp_tvcg` | `CoOpt_v2_ModeB` | 0 | ok | 22.28 | 8 | 378 | 3 | 503 | 552.5/572.5/561.75 | 143 | 2.562 | 0.491 | PASS |
| `dblp_tvcg` | `CoOpt_v2_ModeA_mid` | 0 | ok | 23.39 | 8 | 391 | 10 | 526 | 544.75/560.25/555.5 | 186 | 2.851 | 0.448 | PASS |
| `dblp_tvcg` | `CoOpt_v2_ModeA_low` | 0 | ok | 32.58 | 8 | 391 | 12 | 542 | 571.0/565.0/582.75 | 234 | 2.799 | 0.545 | PASS |
| `dblp_thms_2023` | `B1_sfdp_greedy` | 0 | ok | 13.64 | 14 | 721 | 43 | 242 | 338.25/241.25/327.25 | 323 | 3.207 | 0.504 | PASS |
| `dblp_thms_2023` | `B2_published` | 0 | ok | 9.69 | 17 | 766 | 19 | 382 | 403.75/391.5/451.0 | 612 | 7.645 | 1.000 | PASS |
| `dblp_thms_2023` | `B2_scratch_paper` | 0 | timeout | 25.0803 | — | — | — | — | — | — | — | — | solve_polygon_layout.py (paper) timed out aft |
| `dblp_thms_2023` | `B2_scratch_scalable` | 0 | timeout | 25.0777 | — | — | — | — | — | — | — | — | solve_polygon_layout.py (scalable) timed out  |
| `dblp_thms_2023` | `B3_L0_c2` | 0 | ok | 24.15 | 17 | 739 | 28 | 382 | 404.75/387.0/461.75 | 601 | 5.802 | 0.974 | PASS |
| `dblp_thms_2023` | `B3_L1_mono` | 0 | ok | 21.73 | 17 | 726 | 17 | 382 | 415.0/410.0/452.5 | 586 | 5.491 | 0.949 | PASS |
| `dblp_thms_2023` | `CoOpt_v2_ModeB` | 0 | ok | 21.03 | 14 | 887 | 25 | 469 | 712.75/544.0/693.25 | 627 | 2.328 | 0.263 | PASS |
| `dblp_thms_2023` | `CoOpt_v2_ModeA_mid` | 0 | ok | 9.97 | 17 | 702 | 13 | 316 | 389.25/355.25/447.0 | 233 | 3.127 | 0.803 | PASS |
| `dblp_thms_2023` | `CoOpt_v2_ModeA_low` | 0 | ok | 9.90 | 16 | 712 | 15 | 328 | 412.0/336.25/439.5 | 320 | 3.427 | 0.808 | PASS |
| `dblp_tpami_2020` | `B1_sfdp_greedy` | 0 | ok | 13.58 | 17 | 1881 | 216 | 2108 | 2199.75/2077.5/2160.5 | 1507 | 3.512 | 0.158 | PASS |
| `dblp_tpami_2020` | `B2_published` | 0 | ok | 41.61 | 46 | 7646 | 2546 | 19859 | 13839.25/17199.25/16882.25 | 12511 | 3.050 | 1.000 | PASS |
| `dblp_tpami_2020` | `B2_scratch_paper` | 0 | timeout | 25.0486 | — | — | — | — | — | — | — | — | solve_polygon_layout.py (paper) timed out aft |
| `dblp_tpami_2020` | `B2_scratch_scalable` | 0 | timeout | 25.0549 | — | — | — | — | — | — | — | — | solve_polygon_layout.py (scalable) timed out  |
| `dblp_tpami_2020` | `B3_L0_c2` | 0 | ok | 27.65 | 46 | 7646 | 2537 | 19859 | 13919.0/17319.0/16992.25 | 12384 | 2.629 | 0.941 | PASS |
| `dblp_tpami_2020` | `B3_L1_mono` | 0 | ok | 25.34 | 44 | 6944 | 1859 | 17957 | 13485.25/17018.0/16373.25 | 8506 | 2.578 | 0.607 | PASS |
| `dblp_tpami_2020` | `CoOpt_v2_ModeB` | 0 | ok | 19.38 | 19 | 2311 | 126 | 2353 | 2887.25/2559.5/2778.25 | 1442 | 2.985 | 0.095 | PASS |
| `dblp_tpami_2020` | `CoOpt_v2_ModeA_mid` | 0 | ok | 43.47 | 51 | 8815 | 1468 | 15500 | 10356.25/13762.75/12945.5 | 7235 | 4.847 | 0.462 | PASS |
| `dblp_tpami_2020` | `CoOpt_v2_ModeA_low` | 0 | ok | 67.70 | 52 | 8845 | 1362 | 15331 | 10129.25/13551.0/12731.75 | 6893 | 4.436 | 0.435 | PASS |
| `marseille_fixed` | `B1_sfdp_greedy` | 0 | ok | 2.91 | 6 | 111 | 1 | 19 | 23.0/20.75/24.0 | 14 | 3.071 | 0.175 | PASS |
| `marseille_fixed` | `B2_published` | 0 | ok | 2.98 | 34 | 340 | 0 | 1881 | 557.25/488.75/613.25 | 0 | 3.251 | 1.000 | PASS |
| `marseille_fixed` | `B2_scratch_paper` | 0 | ok | 11.02 | 6 | 106 | 2 | 57 | 44.5/47.25/47.0 | 23 | 1.145 | 0.228 | PASS |
| `marseille_fixed` | `B2_scratch_scalable` | 0 | ok | 24.11 | 7 | 104 | 0 | 33 | 33.25/33.5/33.5 | 22 | 1.125 | 0.215 | PASS |
| `marseille_fixed` | `B3_L0_c2` | 0 | ok | 2.45 | 34 | 342 | 0 | 1881 | 581.75/526.5/646.75 | 0 | 2.641 | 0.895 | PASS |
| `marseille_fixed` | `B3_L1_mono` | 0 | ok | 2.97 | 34 | 309 | 0 | 1797 | 684.25/474.25/904.75 | 0 | 2.230 | 0.616 | PASS |
| `marseille_fixed` | `CoOpt_v2_ModeB` | 0 | ok | 5.04 | 7 | 104 | 2 | 18 | 21.0/17.5/21.25 | 13 | 1.525 | 0.251 | PASS |
| `marseille_fixed` | `CoOpt_v2_ModeA_mid` | 0 | ok | 6.47 | 14 | 222 | 7 | 353 | 197.0/268.75/230.5 | 25 | 2.512 | 0.410 | PASS |
| `marseille_fixed` | `CoOpt_v2_ModeA_low` | 0 | ok | 9.43 | 11 | 199 | 1 | 276 | 179.5/224.5/192.75 | 18 | 2.621 | 0.371 | PASS |
| `cleaned_masuta_separated` | `B1_sfdp_greedy` | 0 | ok | 15.29 | 43 | 7971 | 1698 | 1887 | 555.25/1762.75/1609.5 | 2855 | 5.424 | 0.245 | PASS |
| `cleaned_masuta_separated` | `B2_published` | 0 | ok | 19.24 | 40 | 9142 | 2439 | 2384 | 1107.75/2202.75/2090.25 | 3797 | 5.476 | 1.000 | PASS |
| `cleaned_masuta_separated` | `B2_scratch_paper` | 0 | timeout | 25.064 | — | — | — | — | — | — | — | — | solve_polygon_layout.py (paper) timed out aft |
| `cleaned_masuta_separated` | `B2_scratch_scalable` | 0 | timeout | 25.1422 | — | — | — | — | — | — | — | — | solve_polygon_layout.py (scalable) timed out  |
| `cleaned_masuta_separated` | `B3_L0_c2` | 0 | ok | 13.08 | 40 | 5422 | 1363 | 2384 | 1088.75/2103.75/1956.5 | 3777 | 5.337 | 0.974 | PASS |
| `cleaned_masuta_separated` | `B3_L1_mono` | 0 | ok | 18.00 | 40 | 5137 | 1106 | 2275 | 1571.75/2114.75/2012.5 | 3118 | 4.597 | 0.764 | PASS |
| `cleaned_masuta_separated` | `CoOpt_v2_ModeB` | 0 | ok | 62.67 | 39 | 8304 | 1839 | 1820 | 1702.75/1870.75/1874.0 | 3494 | 4.402 | 0.116 | PASS |
| `cleaned_masuta_separated` | `CoOpt_v2_ModeA_mid` | 0 | ok | 41.60 | 39 | 5387 | 1322 | 2276 | 1015.75/2097.25/1905.75 | 3561 | 4.725 | 0.668 | PASS |
| `cleaned_masuta_separated` | `CoOpt_v2_ModeA_low` | 0 | ok | 48.33 | 40 | 5496 | 1193 | 2279 | 945.75/2051.75/1887.25 | 3401 | 5.222 | 0.644 | PASS |
| `organ_hematolymphoid` | `B1_sfdp_greedy` | 0 | ok | 0.94 | 8 | 103 | 3 | 5 | 5.5/5.5/5.5 | 5 | 2.707 | 0.618 | PASS |
| `organ_hematolymphoid` | `B1_sfdp_greedy` | 1 | ok | 0.75 | 8 | 102 | 5 | 5 | 5.25/5.25/5.25 | 8 | 1.952 | 0.573 | PASS |
| `organ_hematolymphoid` | `B1_sfdp_greedy` | 2 | ok | 0.32 | 8 | 102 | 3 | 5 | 5.75/5.75/5.75 | 4 | 2.178 | 0.591 | PASS |
| `organ_hematolymphoid` | `B2_published` | 0 | ok | 0.34 | 10 | 82 | 2 | 8 | 7.5/10.0/7.5 | 15 | 2.443 | 1.000 | PASS |
| `organ_hematolymphoid` | `B2_scratch_paper` | 0 | ok | 4.50 | 16 | 116 | 10 | 78 | 59.0/38.0/60.5 | 44 | 1.245 | 0.318 | PASS |
| `organ_hematolymphoid` | `B2_scratch_scalable` | 0 | ok | 3.23 | 13 | 116 | 15 | 40 | 36.25/39.0/37.25 | 33 | 1.228 | 0.282 | PASS |
| `organ_hematolymphoid` | `B3_L0_c2` | 0 | ok | 2.41 | 10 | 80 | 2 | 8 | 7.5/10.25/7.5 | 14 | 2.276 | 0.918 | PASS |
| `organ_hematolymphoid` | `B3_L1_mono` | 0 | ok | 1.66 | 10 | 80 | 2 | 8 | 7.5/10.25/7.75 | 14 | 2.328 | 0.964 | PASS |
| `organ_hematolymphoid` | `CoOpt_v2_ModeB` | 0 | ok | 1.66 | 10 | 87 | 1 | 1 | 2.5/5.25/2.5 | 4 | 1.250 | 0.582 | PASS |
| `organ_hematolymphoid` | `CoOpt_v2_ModeB` | 1 | ok | 1.42 | 10 | 86 | 0 | 4 | 4.0/4.0/4.0 | 14 | 1.259 | 0.536 | PASS |
| `organ_hematolymphoid` | `CoOpt_v2_ModeB` | 2 | ok | 1.50 | 10 | 87 | 2 | 0 | 2.0/4.0/2.0 | 3 | 1.245 | 0.536 | PASS |
| `organ_hematolymphoid` | `CoOpt_v2_ModeA_mid` | 0 | ok | 1.47 | 10 | 92 | 0 | 6 | 8.0/10.0/7.5 | 3 | 2.307 | 0.873 | PASS |
| `organ_hematolymphoid` | `CoOpt_v2_ModeA_mid` | 1 | ok | 1.47 | 9 | 87 | 0 | 5 | 5.5/9.0/5.0 | 3 | 2.277 | 0.846 | PASS |
| `organ_hematolymphoid` | `CoOpt_v2_ModeA_mid` | 2 | ok | 1.30 | 10 | 83 | 1 | 6 | 9.5/11.5/8.25 | 5 | 2.456 | 0.955 | PASS |
| `organ_hematolymphoid` | `CoOpt_v2_ModeA_low` | 0 | ok | 1.53 | 10 | 85 | 1 | 6 | 8.25/8.0/7.75 | 5 | 2.464 | 0.964 | PASS |
| `organ_hematolymphoid` | `CoOpt_v2_ModeA_low` | 1 | ok | 1.57 | 9 | 90 | 0 | 5 | 6.25/8.25/5.75 | 2 | 2.282 | 0.818 | PASS |
| `organ_hematolymphoid` | `CoOpt_v2_ModeA_low` | 2 | ok | 1.34 | 10 | 85 | 1 | 6 | 8.25/8.0/7.75 | 5 | 2.464 | 0.964 | PASS |
| `organ_urologic` | `B1_sfdp_greedy` | 0 | ok | 0.38 | 6 | 157 | 11 | 19 | 18.75/18.5/18.5 | 26 | 2.352 | 0.435 | PASS |
| `organ_urologic` | `B1_sfdp_greedy` | 1 | ok | 0.63 | 8 | 165 | 10 | 15 | 14.0/14.25/14.0 | 25 | 2.480 | 0.456 | PASS |
| `organ_urologic` | `B1_sfdp_greedy` | 2 | ok | 0.57 | 7 | 163 | 8 | 12 | 13.75/12.75/13.0 | 18 | 2.433 | 0.453 | PASS |
| `organ_urologic` | `B2_published` | 0 | ok | 0.65 | 10 | 167 | 13 | 47 | 44.25/44.0/44.25 | 59 | 2.561 | 1.000 | PASS |
| `organ_urologic` | `B2_scratch_paper` | 0 | ok | 2.10 | 13 | 169 | 13 | 48 | 45.0/45.25/44.5 | 76 | 1.290 | 0.291 | PASS |
| `organ_urologic` | `B2_scratch_scalable` | 0 | ok | 4.66 | 14 | 191 | 29 | 66 | 66.25/65.75/68.5 | 82 | 1.189 | 0.207 | PASS |
| `organ_urologic` | `B3_L0_c2` | 0 | ok | 4.39 | 10 | 168 | 14 | 47 | 40.5/40.75/42.0 | 54 | 2.101 | 0.793 | PASS |
| `organ_urologic` | `B3_L1_mono` | 0 | ok | 6.77 | 10 | 169 | 14 | 47 | 42.0/41.75/43.25 | 54 | 2.190 | 0.846 | PASS |
| `organ_urologic` | `CoOpt_v2_ModeB` | 0 | ok | 2.68 | 6 | 121 | 7 | 11 | 11.25/11.5/11.0 | 24 | 1.587 | 0.305 | PASS |
| `organ_urologic` | `CoOpt_v2_ModeB` | 1 | ok | 2.73 | 7 | 130 | 3 | 9 | 10.25/11.0/9.75 | 26 | 1.600 | 0.295 | PASS |
| `organ_urologic` | `CoOpt_v2_ModeB` | 2 | ok | 2.93 | 7 | 125 | 3 | 10 | 8.75/8.75/9.0 | 39 | 1.660 | 0.302 | PASS |
| `organ_urologic` | `CoOpt_v2_ModeA_mid` | 0 | ok | 3.04 | 10 | 154 | 4 | 32 | 35.75/37.25/36.0 | 19 | 2.477 | 0.681 | PASS |
| `organ_urologic` | `CoOpt_v2_ModeA_mid` | 1 | ok | 3.15 | 9 | 154 | 9 | 29 | 31.25/31.25/31.25 | 24 | 2.851 | 0.754 | PASS |
| `organ_urologic` | `CoOpt_v2_ModeA_mid` | 2 | ok | 4.25 | 9 | 157 | 7 | 40 | 36.75/35.5/37.0 | 33 | 2.434 | 0.702 | PASS |
| `organ_urologic` | `CoOpt_v2_ModeA_low` | 0 | ok | 5.74 | 9 | 161 | 4 | 33 | 33.75/34.25/33.5 | 15 | 2.691 | 0.681 | PASS |
| `organ_urologic` | `CoOpt_v2_ModeA_low` | 1 | ok | 3.81 | 9 | 160 | 3 | 24 | 26.25/26.5/26.25 | 20 | 2.830 | 0.663 | PASS |
| `organ_urologic` | `CoOpt_v2_ModeA_low` | 2 | ok | 2.52 | 9 | 150 | 15 | 33 | 36.0/35.75/36.5 | 40 | 2.390 | 0.761 | PASS |
| `organ_gynecologic` | `B1_sfdp_greedy` | 0 | ok | 1.56 | 11 | 328 | 23 | 26 | 24.5/23.5/23.5 | 40 | 2.876 | 0.361 | PASS |
| `organ_gynecologic` | `B1_sfdp_greedy` | 1 | ok | 0.84 | 10 | 322 | 23 | 26 | 24.5/22.75/22.5 | 39 | 2.752 | 0.372 | PASS |
| `organ_gynecologic` | `B1_sfdp_greedy` | 2 | ok | 0.63 | 10 | 310 | 12 | 15 | 21.25/16.0/16.75 | 25 | 2.719 | 0.407 | PASS |
| `organ_gynecologic` | `B2_published` | 0 | ok | 1.34 | 14 | 252 | 17 | 56 | 41.0/43.0/41.0 | 74 | 3.017 | 1.000 | PASS |
| `organ_gynecologic` | `B2_scratch_paper` | 0 | ok | 9.97 | 17 | 348 | 38 | 103 | 98.75/99.25/98.5 | 124 | 1.282 | 0.232 | PASS |
| `organ_gynecologic` | `B2_scratch_scalable` | 0 | ok | 16.05 | 17 | 305 | 33 | 105 | 94.25/93.75/95.5 | 94 | 1.370 | 0.228 | PASS |
| `organ_gynecologic` | `B3_L0_c2` | 0 | ok | 9.29 | 14 | 249 | 14 | 56 | 43.75/43.25/42.75 | 69 | 2.548 | 0.902 | PASS |
| `organ_gynecologic` | `B3_L1_mono` | 0 | ok | 9.11 | 14 | 253 | 15 | 56 | 44.5/45.25/44.25 | 69 | 2.565 | 0.898 | PASS |
| `organ_gynecologic` | `CoOpt_v2_ModeB` | 0 | ok | 3.14 | 13 | 227 | 6 | 52 | 39.25/46.0/42.0 | 37 | 2.207 | 0.726 | PASS |
| `organ_gynecologic` | `CoOpt_v2_ModeB` | 1 | ok | 3.69 | 10 | 210 | 5 | 7 | 8.25/8.0/8.5 | 46 | 1.832 | 0.323 | PASS |
| `organ_gynecologic` | `CoOpt_v2_ModeB` | 2 | ok | 3.32 | 10 | 205 | 3 | 4 | 12.25/11.75/10.5 | 12 | 1.647 | 0.333 | PASS |
| `organ_gynecologic` | `CoOpt_v2_ModeA_mid` | 0 | ok | 4.47 | 12 | 245 | 6 | 32 | 37.5/40.25/40.75 | 43 | 2.338 | 0.702 | PASS |
| `organ_gynecologic` | `CoOpt_v2_ModeA_mid` | 1 | ok | 3.16 | 11 | 240 | 7 | 47 | 39.75/43.5/42.5 | 44 | 2.344 | 0.754 | PASS |
| `organ_gynecologic` | `CoOpt_v2_ModeA_mid` | 2 | ok | 2.74 | 12 | 240 | 8 | 51 | 35.25/44.25/41.5 | 45 | 2.344 | 0.754 | PASS |
| `organ_gynecologic` | `CoOpt_v2_ModeA_low` | 0 | ok | 3.61 | 12 | 246 | 11 | 37 | 40.75/42.75/43.25 | 48 | 2.111 | 0.726 | PASS |
| `organ_gynecologic` | `CoOpt_v2_ModeA_low` | 1 | ok | 4.63 | 13 | 239 | 11 | 57 | 36.75/43.5/41.5 | 61 | 2.335 | 0.775 | PASS |
| `organ_gynecologic` | `CoOpt_v2_ModeA_low` | 2 | ok | 3.48 | 13 | 242 | 13 | 56 | 34.75/42.0/41.25 | 62 | 2.467 | 0.814 | PASS |
| `synth_e40` | `B1_sfdp_greedy` | 0 | ok | 0.86 | 7 | 105 | 9 | 7 | 6.5/6.25/6.75 | 14 | 1.971 | 0.470 | PASS |
| `synth_e40` | `B2_published` | 0 | ok | 0.45 | 11 | 113 | 4 | 27 | 28.75/28.5/28.75 | 22 | 2.292 | 1.000 | PASS |
| `synth_e40` | `B2_scratch_scalable` | 0 | ok | 8.61 | 7 | 84 | 3 | 8 | 10.25/10.75/10.0 | 19 | 1.132 | 0.391 | PASS |
| `synth_e40` | `CoOpt_v2_ModeA_mid` | 0 | ok | 1.89 | 8 | 94 | 0 | 14 | 12.75/11.25/13.5 | 1 | 1.677 | 0.581 | PASS |
| `synth_e40` | `CoOpt_v2_ModeB` | 0 | ok | 1.77 | 6 | 77 | 0 | 2 | 4.0/6.0/3.75 | 2 | 1.285 | 0.367 | PASS |
| `synth_e80` | `B1_sfdp_greedy` | 0 | ok | 0.97 | 10 | 288 | 32 | 36 | 35.5/34.0/34.75 | 50 | 5.669 | 0.342 | PASS |
| `synth_e80` | `B2_published` | 0 | ok | 1.24 | 14 | 280 | 15 | 126 | 127.25/129.25/125.5 | 61 | 1.898 | 1.000 | PASS |
| `synth_e80` | `B2_scratch_scalable` | 0 | ok | 9.86 | 10 | 219 | 19 | 68 | 68.5/73.75/68.0 | 76 | 1.157 | 0.236 | PASS |
| `synth_e80` | `CoOpt_v2_ModeA_mid` | 0 | ok | 4.81 | 12 | 274 | 12 | 107 | 83.75/77.5/85.75 | 27 | 2.450 | 0.685 | PASS |
| `synth_e80` | `CoOpt_v2_ModeB` | 0 | ok | 4.05 | 8 | 179 | 7 | 24 | 29.0/30.0/27.75 | 34 | 2.073 | 0.300 | PASS |
| `synth_e160` | `B1_sfdp_greedy` | 0 | ok | 1.95 | 13 | 652 | 74 | 155 | 161.25/153.75/156.75 | 105 | 2.816 | 0.343 | PASS |
| `synth_e160` | `B2_published` | 0 | ok | 2.82 | 16 | 647 | 49 | 480 | 469.25/481.0/477.5 | 151 | 2.297 | 1.000 | PASS |
| `synth_e160` | `B2_scratch_scalable` | 0 | ok | 18.99 | 10 | 442 | 42 | 216 | 237.0/245.0/230.25 | 138 | 1.333 | 0.255 | PASS |
| `synth_e160` | `CoOpt_v2_ModeA_mid` | 0 | ok | 6.66 | 13 | 501 | 18 | 238 | 204.75/217.5/210.25 | 32 | 3.415 | 0.487 | PASS |
| `synth_e160` | `CoOpt_v2_ModeB` | 0 | ok | 6.76 | 9 | 361 | 5 | 118 | 135.0/138.25/138.25 | 26 | 1.935 | 0.345 | PASS |
| `synth_e320` | `B1_sfdp_greedy` | 0 | ok | 4.21 | 23 | 1630 | 254 | 745 | 727.5/738.0/730.5 | 307 | 2.553 | 0.370 | PASS |
| `synth_e320` | `B2_published` | 0 | ok | 7.72 | 26 | 1585 | 147 | 2078 | 1967.5/1989.5/1985.25 | 430 | 3.732 | 1.000 | PASS |
| `synth_e320` | `B2_scratch_scalable` | 0 | timeout | 25.0525 | — | — | — | — | — | — | — | — | solve_polygon_layout.py (scalable) timed out  |
| `synth_e320` | `CoOpt_v2_ModeA_mid` | 0 | ok | 21.49 | 25 | 1396 | 134 | 1258 | 890.0/929.0/898.5 | 315 | 5.101 | 0.551 | PASS |
| `synth_e320` | `CoOpt_v2_ModeB` | 0 | ok | 19.40 | 19 | 1027 | 53 | 522 | 521.75/514.0/521.25 | 111 | 2.804 | 0.379 | PASS |
| `marseille_fixed` | `CoOpt_v2_ModeA_high` | 0 | ok | 6.64 | 17 | 243 | 6 | 496 | 207.25/368.5/249.0 | 39 | 2.735 | 0.454 | PASS |
| `marseille_fixed` | `CoOpt_v2_ModeA_mu6` | 0 | ok | 5.11 | 12 | 198 | 2 | 301 | 192.5/267.25/210.5 | 15 | 2.396 | 0.423 | PASS |
| `marseille_fixed` | `CoOpt_v2_ModeA_mu1` | 0 | ok | 5.62 | 13 | 220 | 2 | 284 | 192.5/269.75/210.25 | 22 | 2.492 | 0.415 | PASS |
| `marseille_fixed` | `CoOpt_v2_ModeA_mu005` | 0 | ok | 5.38 | 11 | 212 | 4 | 297 | 198.25/234.5/207.75 | 21 | 2.881 | 0.369 | PASS |
| `dblp_tvcg` | `CoOpt_v2_ModeA_high` | 0 | ok | 20.54 | 7 | 400 | 8 | 501 | 527.5/540.75/538.0 | 130 | 2.961 | 0.464 | PASS |
| `dblp_tvcg` | `CoOpt_v2_ModeA_mu6` | 0 | ok | 20.89 | 8 | 379 | 6 | 462 | 516.75/519.5/523.0 | 169 | 2.953 | 0.473 | PASS |
| `dblp_tvcg` | `CoOpt_v2_ModeA_mu1` | 0 | ok | 20.74 | 7 | 401 | 10 | 512 | 533.25/538.75/532.25 | 196 | 3.003 | 0.446 | PASS |
| `dblp_tvcg` | `CoOpt_v2_ModeA_mu005` | 0 | ok | 23.01 | 8 | 416 | 9 | 535 | 559.75/558.25/564.0 | 173 | 2.751 | 0.502 | PASS |
| `dblp_tpami` | `CoOpt_v2_ModeA_high` | 0 | ok | 6.63 | 3 | 22 | 0 | 0 | 1.75/0.25/1.5 | 1 | 1.049 | 0.733 | PASS |
| `dblp_tpami` | `CoOpt_v2_ModeA_mu6` | 0 | ok | 7.02 | 3 | 19 | 0 | 0 | 0.5/0.0/0.25 | 1 | 1.051 | 0.741 | PASS |
| `dblp_tpami` | `CoOpt_v2_ModeA_mu1` | 0 | ok | 6.32 | 3 | 22 | 0 | 0 | 0.75/0.0/0.5 | 0 | 1.050 | 0.731 | PASS |
| `dblp_tpami` | `CoOpt_v2_ModeA_mu005` | 0 | ok | 5.55 | 3 | 20 | 0 | 0 | 1.25/0.0/1.0 | 1 | 1.054 | 0.714 | PASS |
| `marseille_fixed` | `ablation_no_multilevel` | 0 | ok | 6.85 | 33 | 297 | 5 | 819 | 173.25/296.75/202.0 | 67 | 2.767 | 0.537 | PASS |
| `marseille_fixed` | `ablation_no_selective_0sh` | 0 | ok | 4.10 | 7 | 101 | 0 | 16 | 23.25/19.25/21.5 | 5 | 1.469 | 0.239 | PASS |
| `marseille_fixed` | `ablation_no_4dir_xy` | 0 | ok | 4.04 | 7 | 102 | 1 | 18 | 20.5/18.75/20.25 | 14 | 1.589 | 0.245 | PASS |
| `marseille_fixed` | `ablation_no_fi_barrier` | 0 | ok | 5.06 | 8 | 105 | 1 | 12 | 32.0/18.75/30.25 | 25 | 1.181 | 0.251 | PASS |
| `marseille_fixed` | `ablation_no_z_warmstart` | 0 | ok | 3.07 | 7 | 100 | 1 | 18 | 21.0/20.25/21.5 | 13 | 1.525 | 0.251 | PASS |
| `dblp_tvcg` | `ablation_no_multilevel` | 0 | ok | 17.74 | 8 | 405 | 4 | 537 | 592.0/604.25/606.75 | 137 | 2.571 | 0.453 | PASS |
| `dblp_tvcg` | `ablation_no_selective_0sh` | 0 | ok | 21.40 | 8 | 418 | 3 | 632 | 713.0/727.5/731.5 | 113 | 2.100 | 0.394 | PASS |
| `dblp_tvcg` | `ablation_no_4dir_xy` | 0 | ok | 23.69 | 8 | 398 | 11 | 542 | 613.25/616.5/623.0 | 118 | 2.477 | 0.496 | PASS |
| `dblp_tvcg` | `ablation_no_fi_barrier` | 0 | ok | 25.68 | 8 | 427 | 16 | 523 | 517.0/529.0/534.25 | 696 | 1.892 | 0.481 | PASS |
| `dblp_tvcg` | `ablation_no_z_warmstart` | 0 | ok | 28.35 | 8 | 383 | 2 | 514 | 555.0/590.5/573.5 | 139 | 2.512 | 0.524 | PASS |
