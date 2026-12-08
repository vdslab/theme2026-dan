# VisNotes Visual Refresh — Representative Case & Hub Selection

- Generated (UTC): `2026-12-06T10:22:37.001781+00:00`
- Baseline: `greedy-input/deterministic/layout.json`
- Proposed: `proj35_4dir_w10/seed-0/layout.json`
- Ranking criteria: Span reduction rate + absolute reduction (max 40 pts), $P_{\mathrm{hub}}$ elimination $>0 \to 0$ & reduction (max 45 pts), incident edge legibility sweet spot 6–12 edges (max 25 pts), 1-hop context sanity under `pad=0.02` (max 5 pts).

## Recommended Selections by Role

| Role | Dataset | Hub ID | Label | Deg | Span (FF → Prop, Δ%) | $P_{\mathrm{hub}}$ (FF → Prop) | Score | Anon |
| --- | --- | ---: | --- | ---: | --- | --- | ---: | --- |
| `primary_public_c2_teaser` | `dblp_tvcg_c2_repaired` | `V68` | Nathalie_Henry_Riche | 7 | 6 → 1 (-83.3%) | 3 → 0 | 102.5 | No |
| `best_overall_public` | `dblp_tvcg_c2_repaired` | `V68` | Nathalie_Henry_Riche | 7 | 6 → 1 (-83.3%) | 3 → 0 | 102.5 | No |
| `secondary_public_dblp_tvcg` | `dblp_tvcg` | `V689` | Eugene_Zhang | 6 | 4 → 1 (-75.0%) | 2 → 0 | 97.7 | No |
| `secondary_public_dblp_tor_2020` | `dblp_tor_2020` | `V6` | Auke_Jan_Ijspeert | 5 | 1 → 0 (-100.0%) | 0 → 0 | 59.0 | No |
| `high_layer_anonymized_c2` | `cleaned_masuta_separated_c2_repaired` | `V180` | V_180 | 7 | 42 → 2 (-95.2%) | 22 → 0 | 108.4 | Yes |
| `high_layer_anonymized_raw` | `cleaned_masuta_separated` | `V187` | V_187 | 5 | 40 → 3 (-92.5%) | 7 → 0 | 102.0 | Yes |
| `best_organ_subgraph` | `organ_gynecologic` | `V32` | V_32 | 5 | 15 → 4 (-73.3%) | 6 → 0 | 100.5 | Yes |

## Global Dataset Summary (First-fit vs Proposed)

| Dataset | V | E | K (FF → Prop) | B (FF → Prop, Δ%) | Global $P(z)$ (FF → Prop, Δ%) | Deg 6–12 & $P_{\mathrm{hub}} > 0 \to 0$ |
| --- | ---: | ---: | --- | --- | --- | ---: |
| `dblp_tvcg` | 1008 | 429 | 10 → 10 | 704 → 402 (-42.9%) | 81 → 19 (-76.5%) | 13 |
| `dblp_tvcg_c2_repaired` | 1008 | 429 | 10 → 10 | 704 → 421 (-40.2%) | 79 → 17 (-78.5%) | 14 |
| `dblp_tor_2020` | 527 | 232 | 3 → 3 | 67 → 57 (-14.9%) | 0 → 0 (-0.0%) | 0 |
| `cleaned_masuta_separated` | 454 | 375 | 45 → 40 | 9,180 → 5,273 (-42.6%) | 2,158 → 1,289 (-40.3%) | 21 |
| `cleaned_masuta_separated_c2_repaired` | 454 | 375 | 45 → 40 | 9,180 → 5,411 (-41.1%) | 2,129 → 1,419 (-33.4%) | 25 |
| `organ_gynecologic` | 57 | 41 | 16 → 14 | 495 → 250 (-49.5%) | 45 → 14 (-68.9%) | 5 |
| `organ_urologic` | 57 | 31 | 10 → 10 | 249 → 166 (-33.3%) | 28 → 13 (-53.6%) | 3 |
| `organ_hematolymphoid` | 22 | 24 | 10 → 10 | 116 → 80 (-31.0%) | 4 → 2 (-50.0%) | 1 |

## Top-5 Candidate Hubs per Dataset

### `dblp_tvcg` (anonymize=False)

| Rank | Hub ID | Label | Deg | Ctx (`pad=0.02`) | Span (FF → Prop, Δ%) | Layers (FF → Prop) | $P_{\mathrm{hub}}$ (FF → Prop) | Score |
| ---: | ---: | --- | ---: | ---: | --- | --- | --- | ---: |
| 1 | `V689` | Eugene_Zhang | 6 | 66 | 4 → 1 (-75.0%) | L0–L4 → L1–L2 | 2 → 0 | 97.7 |
| 2 | `V68` | Nathalie_Henry_Riche | 7 | 90 | 6 → 2 (-66.7%) | L0–L6 → L5–L7 | 3 → 0 | 96.5 |
| 3 | `V38` | Melanie_Tory | 7 | 44 | 7 → 3 (-57.1%) | L0–L7 → L2–L5 | 3 → 0 | 95.7 |
| 4 | `V522` | Christoph_Garth | 6 | 48 | 3 → 1 (-66.7%) | L0–L3 → L2–L3 | 1 → 0 | 92.3 |
| 5 | `V778` | Ross_T._Whitaker | 4 | 82 | 8 → 1 (-87.5%) | L0–L8 → L2–L3 | 1 → 0 | 91.1 |

Reference hubs (previously used V103/V90):
- `V103` (Min_Chen): deg=12, span=9→4 (-55.6%), P_hub=0→0, score=53.1

### `dblp_tvcg_c2_repaired` (anonymize=False)

| Rank | Hub ID | Label | Deg | Ctx (`pad=0.02`) | Span (FF → Prop, Δ%) | Layers (FF → Prop) | $P_{\mathrm{hub}}$ (FF → Prop) | Score |
| ---: | ---: | --- | ---: | ---: | --- | --- | --- | ---: |
| 1 | `V68` | Nathalie_Henry_Riche | 7 | 92 | 6 → 1 (-83.3%) | L0–L6 → L6–L7 | 3 → 0 | 102.5 |
| 2 | `V27` | Helwig_Hauser | 8 | 119 | 6 → 1 (-83.3%) | L0–L6 → L2–L3 | 2 → 0 | 99.4 |
| 3 | `V755` | Carlos_D._Correa | 4 | 159 | 9 → 0 (-100.0%) | L0–L9 → L3–L3 | 2 → 0 | 94.4 |
| 4 | `V622` | Pak_Chung_Wong | 4 | 49 | 6 → 1 (-83.3%) | L0–L6 → L5–L6 | 1 → 0 | 90.7 |
| 5 | `V810` | Sven_Bachthaler | 2 | 42 | 7 → 0 (-100.0%) | L0–L7 → L5–L5 | 2 → 0 | 89.2 |

Reference hubs (previously used V103/V90):
- `V103` (Min_Chen): deg=12, span=9→3 (-66.7%), P_hub=0→0, score=57.0

### `dblp_tor_2020` (anonymize=False)

| Rank | Hub ID | Label | Deg | Ctx (`pad=0.02`) | Span (FF → Prop, Δ%) | Layers (FF → Prop) | $P_{\mathrm{hub}}$ (FF → Prop) | Score |
| ---: | ---: | --- | ---: | ---: | --- | --- | --- | ---: |
| 1 | `V6` | Auke_Jan_Ijspeert | 5 | 3 | 1 → 0 (-100.0%) | L0–L1 → L2–L2 | 0 → 0 | 59.0 |
| 2 | `V46` | D._Caleb_Rucker | 4 | 18 | 1 → 0 (-100.0%) | L0–L1 → L1–L1 | 0 → 0 | 54.0 |
| 3 | `V115` | Andrew_J._Petruska | 2 | 7 | 1 → 0 (-100.0%) | L0–L1 → L1–L1 | 0 → 0 | 44.0 |
| 4 | `V215` | Christian_Forster | 2 | 11 | 1 → 0 (-100.0%) | L0–L1 → L1–L1 | 0 → 0 | 44.0 |
| 5 | `V368` | Julien_Pettr | 2 | 9 | 1 → 0 (-100.0%) | L0–L1 → L1–L1 | 0 → 0 | 44.0 |

### `cleaned_masuta_separated` (anonymize=True)

| Rank | Hub ID | Label | Deg | Ctx (`pad=0.02`) | Span (FF → Prop, Δ%) | Layers (FF → Prop) | $P_{\mathrm{hub}}$ (FF → Prop) | Score |
| ---: | ---: | --- | ---: | ---: | --- | --- | --- | ---: |
| 1 | `V187` | V_187 | 5 | 261 | 40 → 3 (-92.5%) | L0–L40 → L7–L10 | 7 → 0 | 102.0 |
| 2 | `V188` | V_188 | 12 | 281 | 30 → 7 (-76.7%) | L0–L30 → L10–L17 | 4 → 0 | 100.1 |
| 3 | `V237` | V_237 | 5 | 306 | 18 → 4 (-77.8%) | L1–L19 → L22–L26 | 9 → 0 | 97.6 |
| 4 | `V288` | V_288 | 4 | 318 | 15 → 1 (-93.3%) | L0–L15 → L21–L22 | 8 → 0 | 97.5 |
| 5 | `V406` | V_406 | 4 | 286 | 41 → 4 (-90.2%) | L0–L41 → L23–L27 | 8 → 0 | 96.5 |

Reference hubs (previously used V103/V90):
- `V103` (V_103): deg=5, span=35→13 (-62.9%), P_hub=15→6, score=68.3
- `V90` (V_90): deg=29, span=40→25 (-37.5%), P_hub=4→4, score=17.7

### `cleaned_masuta_separated_c2_repaired` (anonymize=True)

| Rank | Hub ID | Label | Deg | Ctx (`pad=0.02`) | Span (FF → Prop, Δ%) | Layers (FF → Prop) | $P_{\mathrm{hub}}$ (FF → Prop) | Score |
| ---: | ---: | --- | ---: | ---: | --- | --- | --- | ---: |
| 1 | `V180` | V_180 | 7 | 261 | 42 → 2 (-95.2%) | L0–L42 → L5–L7 | 22 → 0 | 108.4 |
| 2 | `V256` | V_256 | 8 | 309 | 25 → 5 (-80.0%) | L0–L25 → L21–L26 | 7 → 0 | 103.0 |
| 3 | `V125` | V_125 | 10 | 236 | 31 → 8 (-74.2%) | L6–L37 → L23–L31 | 6 → 0 | 100.8 |
| 4 | `V126` | V_126 | 10 | 236 | 31 → 8 (-74.2%) | L6–L37 → L23–L31 | 6 → 0 | 100.8 |
| 5 | `V127` | V_127 | 10 | 236 | 31 → 8 (-74.2%) | L6–L37 → L23–L31 | 6 → 0 | 100.8 |

Reference hubs (previously used V103/V90):
- `V103` (V_103): deg=5, span=35→21 (-40.0%), P_hub=15→7, score=59.3
- `V90` (V_90): deg=29, span=40→33 (-17.5%), P_hub=4→4, score=10.9

### `organ_gynecologic` (anonymize=True)

| Rank | Hub ID | Label | Deg | Ctx (`pad=0.02`) | Span (FF → Prop, Δ%) | Layers (FF → Prop) | $P_{\mathrm{hub}}$ (FF → Prop) | Score |
| ---: | ---: | --- | ---: | ---: | --- | --- | --- | ---: |
| 1 | `V32` | V_32 | 5 | 35 | 15 → 4 (-73.3%) | L0–L15 → L0–L4 | 6 → 0 | 100.5 |
| 2 | `V31` | V_31 | 5 | 35 | 15 → 4 (-73.3%) | L0–L15 → L0–L4 | 4 → 0 | 99.0 |
| 3 | `V33` | V_33 | 5 | 35 | 15 → 4 (-73.3%) | L0–L15 → L0–L4 | 4 → 0 | 99.0 |
| 4 | `V34` | V_34 | 5 | 35 | 15 → 4 (-73.3%) | L0–L15 → L0–L4 | 4 → 0 | 99.0 |
| 5 | `V21` | V_21 | 6 | 35 | 12 → 6 (-50.0%) | L1–L13 → L4–L10 | 3 → 0 | 94.6 |

### `organ_urologic` (anonymize=True)

| Rank | Hub ID | Label | Deg | Ctx (`pad=0.02`) | Span (FF → Prop, Δ%) | Layers (FF → Prop) | $P_{\mathrm{hub}}$ (FF → Prop) | Score |
| ---: | ---: | --- | ---: | ---: | --- | --- | --- | ---: |
| 1 | `V15` | V_15 | 6 | 25 | 9 → 4 (-55.6%) | L0–L9 → L3–L7 | 2 → 0 | 94.2 |
| 2 | `V26` | V_26 | 8 | 22 | 6 → 3 (-50.0%) | L0–L6 → L1–L4 | 2 → 0 | 90.7 |
| 3 | `V27` | V_27 | 2 | 27 | 4 → 0 (-100.0%) | L2–L6 → L4–L4 | 2 → 0 | 87.7 |
| 4 | `V34` | V_34 | 2 | 18 | 7 → 0 (-100.0%) | L2–L9 → L8–L8 | 1 → 0 | 87.0 |
| 5 | `V13` | V_13 | 4 | 27 | 9 → 4 (-55.6%) | L0–L9 → L4–L8 | 1 → 0 | 82.0 |

### `organ_hematolymphoid` (anonymize=True)

| Rank | Hub ID | Label | Deg | Ctx (`pad=0.02`) | Span (FF → Prop, Δ%) | Layers (FF → Prop) | $P_{\mathrm{hub}}$ (FF → Prop) | Score |
| ---: | ---: | --- | ---: | ---: | --- | --- | --- | ---: |
| 1 | `V17` | V_17 | 6 | 18 | 9 → 4 (-55.6%) | L0–L9 → L3–L7 | 1 → 0 | 92.0 |
| 2 | `V18` | V_18 | 5 | 19 | 5 → 3 (-40.0%) | L0–L5 → L3–L6 | 2 → 1 | 55.0 |
| 3 | `V11` | V_11 | 5 | 19 | 9 → 4 (-55.6%) | L0–L9 → L3–L7 | 0 → 0 | 49.6 |
| 4 | `V6` | V_6 | 6 | 18 | 7 → 4 (-42.9%) | L0–L7 → L5–L9 | 0 → 0 | 48.8 |
| 5 | `V5` | V_5 | 2 | 19 | 9 → 1 (-88.9%) | L0–L9 → L7–L8 | 0 → 0 | 46.2 |

