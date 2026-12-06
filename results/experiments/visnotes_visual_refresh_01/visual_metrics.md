# VisNotes Visual Refresh — Quantitative Visual & Perceptual Proxy Evaluation

- Generated (UTC): `2026-12-06T10:37:40.379350+00:00`
- Mode: `all`

## 1. 4-Direction Projection FP/TP Separation (`el = 35°`, `az ∈ {45°, 135°, 225°, 315°}`)

| Dataset | Baseline Mean FP (`z=0.01`) | Proposed Mean FP (`z=0.01`) | Mean FP Δ% | Baseline Max FP | Proposed Max FP | Max FP Δ% | Proposed Mean TP | Adaptive-Z Mean FP (`z_adp`) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `dblp_tvcg_c2_repaired` | 757.2 | 668.5 | -11.7% | 804 | 709 | -11.8% | 475.2 | 761.5 (`z=0.0533`) |
| `dblp_tvcg` | 688.0 | 603.8 | -12.2% | 742 | 640 | -13.8% | 435.0 | 639.2 (`z=0.0533`) |
| `cleaned_masuta_separated_c2_repaired` | 1065.5 | 1026.8 | -3.6% | 1280 | 1191 | -7.0% | 878.0 | 582.8 (`z=0.0192`) |
| `organ_gynecologic` | 46.8 | 42.0 | -10.2% | 72 | 56 | -22.2% | 196.2 | 27.5 (`z=0.0369`) |
| `organ_urologic` | 43.5 | 41.2 | -5.2% | 51 | 49 | -3.9% | 126.0 | 36.8 (`z=0.0533`) |
| `organ_hematolymphoid` | 7.8 | 7.5 | -3.2% | 9 | 9 | -0.0% | 108.5 | 12.2 (`z=0.0533`) |

## 2. Focus Visibility Ratio & Empirical WCAG Figure–Ground Contrast (Identical Camera, 2× DPR)

| Case | Condition | Focus Vis. Ratio (Strict) | Focus Vis. Ratio (Chroma) | Sobel Edge Sharpness | Focus Med. WCAG CR | Focus P90 WCAG CR | Context Med. WCAG CR | Figure–Ground CR Ratio |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `dblp_tvcg_c2_V68` | `before_head` | 0.9556 | 0.9936 | 7.66 | 1.38:1 | 1.97:1 | 1.16:1 | 1.19× |
| `dblp_tvcg_c2_V68` | `after_default` | 0.9839 | 0.9986 | 15.93 | 2.75:1 | 6.01:1 | 1.16:1 | 2.38× |
| `dblp_tvcg_c2_V68` | `after_opaque_expand` | 0.9883 | 0.9982 | 13.93 | 4.02:1 | 7.66:1 | 1.16:1 | 3.48× |
| `masuta_c2_V256` | `before_head` | 0.7696 | 0.9341 | 15.46 | 2.26:1 | 3.48:1 | 1.28:1 | 1.76× |
| `masuta_c2_V256` | `after_default` | 0.7628 | 0.9782 | 25.61 | 3.42:1 | 6.41:1 | 1.17:1 | 2.93× |
| `masuta_c2_V256` | `after_opaque_expand` | 0.8493 | 0.9894 | 23.16 | 3.70:1 | 6.73:1 | 1.16:1 | 3.20× |

## 3. WCAG 2.1 Palette Luminance Contrast (vs. `#f8fafc` Canvas)

- Crimson Hub Pillar (`#be123c`) vs. Canvas (`#f8fafc`): **6.01:1** (vs. White Halo `#ffffff`: **6.29:1**, WCAG AA+)
- Context Slate (`#94a3b8`) solid vs. Canvas: **2.45:1** (at alpha 0.07: **1.06:1**, subdued ground)

| Palette Configuration | Colors | Solid Min CR | Solid Med. CR | Solid ≥ 3.0:1 (SC 1.4.11) | Fill Med. CR |
| --- | ---: | ---: | ---: | ---: | ---: |
| Before (`HEAD` 7-color, fill α=0.18) | 7 | 2.15:1 | 3.27:1 | 5/7 | 1.23:1 |
| After (12-color, translucent α=0.45) | 12 | 2.15:1 | 3.48:1 | 9/12 | 1.71:1 |
| After (12-color, opaque slab α=0.95) | 12 | 2.15:1 | 3.48:1 | 9/12 | 3.28:1 |

## 4. CVD (Viénot–Brettel 1999) & Grayscale Minimum Pairwise Color Difference (CIEDE2000)

| Palette | Vision Mode | Min $\Delta E_{00}$ | Median $\Delta E_{00}$ | Min $\Delta E_{76}$ | Closest Pair |
| --- | --- | ---: | ---: | ---: | --- |
| Before (`HEAD` 7-color wrapped to 12 edges) | normal | **0.00** | 42.87 | 0.00 | `#0072B2` vs `#0072B2` |
| Before (`HEAD` 7-color wrapped to 12 edges) | deuteranopia | **0.00** | 32.72 | 0.00 | `#0072B2` vs `#0072B2` |
| Before (`HEAD` 7-color wrapped to 12 edges) | protanopia | **0.00** | 27.64 | 0.00 | `#0072B2` vs `#0072B2` |
| Before (`HEAD` 7-color wrapped to 12 edges) | tritanopia | **0.00** | 38.15 | 0.00 | `#0072B2` vs `#0072B2` |
| Before (`HEAD` 7-color wrapped to 12 edges) | grayscale | **0.00** | 8.91 | 0.00 | `#0072B2` vs `#0072B2` |
| After Core 7-color (hubs ≤ 7 edges) | normal | **22.24** | 45.51 | 26.43 | `#D55E00` vs `#E69F00` |
| After Core 7-color (hubs ≤ 7 edges) | deuteranopia | **6.08** | 33.84 | 8.28 | `#0072B2` vs `#6A3D9A` |
| After Core 7-color (hubs ≤ 7 edges) | protanopia | **11.60** | 38.49 | 15.15 | `#0072B2` vs `#6A3D9A` |
| After Core 7-color (hubs ≤ 7 edges) | tritanopia | **8.03** | 38.41 | 10.70 | `#CC79A7` vs `#E69F00` |
| After Core 7-color (hubs ≤ 7 edges) | grayscale | **0.60** | 11.64 | 0.78 | `#E69F00` vs `#56B4E9` |
| After Full 12-color (hubs ≤ 12 edges) | normal | **1.17** | 44.26 | 3.22 | `#009E73` vs `#1B9E77` |
| After Full 12-color (hubs ≤ 12 edges) | deuteranopia | **1.36** | 30.34 | 1.69 | `#009E73` vs `#1B9E77` |
| After Full 12-color (hubs ≤ 12 edges) | protanopia | **1.20** | 37.59 | 1.99 | `#009E73` vs `#1B9E77` |
| After Full 12-color (hubs ≤ 12 edges) | tritanopia | **0.57** | 34.56 | 1.21 | `#009E73` vs `#1B9E77` |
| After Full 12-color (hubs ≤ 12 edges) | grayscale | **0.01** | 10.27 | 0.01 | `#1B9E77` vs `#33A02C` |

