# Phase 0A: Dense Hypergraph Structural Diagnosis & Legacy C2 Audit

Generated UTC: `2026-12-06T15:54:34.648333+00:00`

## 1. Overlap Decomposition by Shared Vertices (0 / 1 / 2 / >=3)

| Dataset | V | E | Faces | Total |C| | 0-sh | 1-sh | 2-sh | >=3-sh | ω(C) | K_DSatur | ω(0-sh) | K(0-sh) | ω(>=1) | K(>=1) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `cleaned_masuta_separated` | 454 | 375 | 159 | 4320 | 2384 (55.2%) | 812 | 396 | 728 | 39 | 40 | 10 | 11 | 19 | 20 |
| `marseille_fixed` | 137 | 126 | 126 | 2243 | 1881 (83.9%) | 232 | 120 | 10 | 34 | 34 | 13 | 13 | 9 | 9 |
| `dblp_tpami_2020` | 2054 | 947 | 815 | 21127 | 19859 (94.0%) | 777 | 321 | 170 | 45 | 46 | 25 | 27 | 11 | 12 |
| `dblp_tvcg` | 1008 | 429 | 361 | 973 | 634 (65.2%) | 217 | 74 | 48 | 10 | 10 | 5 | 5 | 7 | 7 |

## 2. Connected Components, 5–95% Outliers & `xy_span` Inflation

| Dataset | Components | Main Comp V | xy_span | Aspect | Core Span (5–95%) | Inflation (vs 5–95%) | Inflation (vs Main) | Outliers (5–95%) | Non-Main Outliers |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `cleaned_masuta_separated` | 14 | 439 | 13.634 | 1.02:1 | 4.582 | 2.98x | 1.68x | 78 | 14 |
| `marseille_fixed` | 12 | 85 | 10.400 | 1.37:1 | 9.432 | 1.10x | 5.20x | 26 | 14 |
| `dblp_tpami_2020` | 1 | 2054 | 21.842 | 1.02:1 | 13.193 | 1.66x | 1.00x | 404 | 0 |
| `dblp_tvcg` | 1 | 1008 | 24.407 | 1.25:1 | 16.389 | 1.49x | 1.00x | 203 | 0 |

## 3. Legacy C2 Repair Audit (`results/experiments/visnotes_c2_repair_01/`)

| Dataset | Available | Disp Max/p95/Mean (norm xy_span) | k-NN (k=5 / k=10) | Min-Angle Worsened Faces (Worst Δ) | Hull-Deficit Worsened | d_min Before→After (Collapse) | New `covers` / New `contains` |
|---|---|---|---|---:|---:|---|---|
| `cleaned_masuta_separated` | Yes | 0.0782 / 0.0149 / 0.0028 | 0.9057 / 0.9253 | 9 (-33.94°) | 11 | 0.00010→0.00010 (1.0×) | 0 / 2 |
| `marseille_fixed` | No | — | — | — | — | — | — |
| `dblp_tpami_2020` | No | — | — | — | — | — | — |
| `dblp_tvcg` | Yes | 0.0423 / 0.0224 / 0.0083 | 0.7153 / 0.7905 | 5 (-13.73°) | 8 | 0.29043→0.00185 (156.9×) | 0 / 0 |

### Detailed Legacy C2 Violation Lists

#### `cleaned_masuta_separated`
- **Min-angle worsened faces**: 9 (worst: -33.94°)
  - Edge `23` (SP(Surfactant protein)): 48.81° → 14.87° (-33.94°), reg 1.409→1.404
  - Edge `170` (ERG): 26.57° → 9.87° (-16.70°), reg 2.382→2.337
  - Edge `262` (AMACR): 17.79° → 12.66° (-5.13°), reg 2.731→2.238
  - Edge `44` (S100): 3.59° → 0.46° (-3.12°), reg 11.271→10.684
  - Edge `25` (Ki67): 3.21° → 1.35° (-1.86°), reg 5.858→5.394
  - Edge `275` (HMGA2): 13.37° → 11.75° (-1.62°), reg 3.244→2.477
  - Edge `0` (TTF-1): 1.15° → 0.10° (-1.05°), reg 19.766→18.202
  - Edge `1` (p40): 36.94° → 36.17° (-0.76°), reg 1.572→1.543
  - Edge `3` (CK5/6): 16.83° → 16.65° (-0.18°), reg 2.728→2.692
- **Hull-deficit worsened faces**: 11 (worst Δ: +0.09605)
- **Collapsed vertex pairs** (< `max(1e-3*span, 0.25*d_min_0)` = 0.01363): 2 pairs
  - (323, 398): 0.15015 → 0.00670 (22.4× shrink)
  - (259, 289): 0.08817 → 0.00907 (9.7× shrink)
- **New strict `contains` intrusions**: 2 (out of 3778→3711)
  - Edge `96` (PSA) ← Node `85` (Micropapillary urothelial carcinoma), was_in_covers_before=True
  - Edge `295` (PROX1) ← Node `374` (Anastomosing haemangioma), was_in_covers_before=True

#### `dblp_tvcg`
- **Min-angle worsened faces**: 5 (worst: -13.73°)
  - Edge `40` (Visualization_and_Extraction_of_Carvings_for_Heritage_Conservation.): 84.76° → 71.03° (-13.73°), reg 1.164→1.081
  - Edge `365` (Texture-Based_Visualization_of_Unsteady_3D_Flow_by_Real-Time_Advection_and_Volumetric_Illumination.): 29.77° → 28.29° (-1.48°), reg 1.334→1.295
  - Edge `112` (Interactive_Progressive_Visualization_with_Space-Time_Error_Control.): 6.86° → 5.90° (-0.96°), reg 4.590→4.304
  - Edge `334` (Interactive_Comparison_of_Scalar_Fields_Based_on_Largest_Contours_with_Applications_to_Flow_Visualization.): 45.67° → 45.49° (-0.18°), reg 1.529→1.512
  - Edge `69` (Gaze_Stripes_-_Image-Based_Visualization_of_Eye_Tracking_Data.): 78.02° → 77.87° (-0.16°), reg 1.104→1.100
- **Hull-deficit worsened faces**: 8 (worst Δ: +0.10515)
- **Collapsed vertex pairs** (< `max(1e-3*span, 0.25*d_min_0)` = 0.07261): 29 pairs
  - (501, 546): 0.82101 → 0.00185 (443.6× shrink)
  - (312, 976): 0.50987 → 0.00265 (192.7× shrink)
  - (262, 443): 0.47732 → 0.00498 (95.8× shrink)
  - (596, 720): 0.41320 → 0.01107 (37.3× shrink)
  - (554, 768): 1.24746 → 0.01335 (93.4× shrink)
  - (307, 861): 0.60496 → 0.02128 (28.4× shrink)
  - (383, 649): 0.48905 → 0.02204 (22.2× shrink)
  - (440, 906): 0.46465 → 0.02361 (19.7× shrink)
  - (523, 723): 0.81489 → 0.03330 (24.5× shrink)
  - (274, 277): 0.47551 → 0.03442 (13.8× shrink)
- **New strict `contains` intrusions**: 0 (out of 663→574)

