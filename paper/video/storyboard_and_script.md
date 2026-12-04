# Supplemental Demonstration Video: Storyboard & Narration Script

- **Title**: *Layering Sets in Space: Preserving 2D Mental Maps for Overlapping Hypergraphs via 2.5D Parallel Planes*
- **Target Venue**: IEEE PacificVis 2027 (VisNotes Short Paper, Double-Blind Supplemental Material)
- **Deliverable**: `paper/video/visnotes_supplemental_1min.mp4` (`1920x1080`, 30 fps, H.264/MP4, 60.0s)
- **Subtitles**: `paper/video/captions.srt` (synchronized with burned-in captions)

---

## Shot Breakdown & Narration Script (60.0 s)

### Shot 1 (0:00 – 0:10) — Problem & 2D Mental-Map Preservation
- **Visuals**:
  - `0:00 – 0:02.8`: Clean opening title card introducing the double-blind paper title and core contributions (`100% XY Preservation`, `4-Azimuth Oblique Optimization`, `Zero-Regression C2 Repair`, `1-Hop Focus+Context`).
  - `0:02.8 – 0:10.0`: Live side-by-side Three.js WebGL comparison on **DBLP TVCG** (`1,008` vertices, `429` hyperedges): **2D Planar Polygons ($z = 0$)** vs. **2.5D Layered Parallel Planes** (`proj35_4dir_w10`, $K = 10$). Both synchronized cameras start near top-down (`85°` elevation) to verify `100%` identical 2D XY footprints, then tilt smoothly down to `35°` oblique elevation to reveal clean Z-layer separation and vertical vertex pillars.
- **Narration**:
  > *"Overlapping polygon hypergraphs suffer severe clutter when drawn on a single 2D plane. Rather than discarding spatial layouts, we lift hyperedges onto 2.5D parallel planes while preserving 2D vertex coordinates 100%."*
- **On-Screen Captions**:
  - `00:00.2 -> 00:04.2`: `Overlapping polygon hypergraphs suffer severe clutter when drawn on a single 2D plane.`
  - `00:04.3 -> 00:09.8`: `We lift hyperedges onto 2.5D parallel planes while preserving 2D vertex positions 100%.`

### Shot 2 (0:10 – 0:25) — Interactive 4-Azimuth Side-by-Side Comparison
- **Visuals**:
  - `0:10 – 0:25`: Live synchronized dual-pane WebGL orbit across a full `360°` sweep at `35°` elevation on **DBLP TVCG**, passing smoothly through all four symmetric azimuths (`45° → 135° → 225° → 315°`).
  - **Left Pane**: Baseline Greedy First-Fit (`greedy-input`, $K = 10$, $B = 704$, $P = 81$, $\text{max\_dir FP} = 742$).
  - **Right Pane**: Proposed 4-Direction Oblique Optimization (`proj35_4dir_w10`, $K = 10$, $B = 402$, $P = 19$, $\text{max\_dir FP} = 640$).
  - Live 2D XY minimaps show synchronized camera rays, paired with a live 4-azimuth false-crossing (`FP`) bar readout highlighting each cardinal direction (`45°: 632→580`, `135°: 671→604`, `225°: 742→640`, `315°: 707→591`).
- **Narration**:
  > *"Rotating across all four 35-degree oblique azimuths (45, 135, 225, and 315 degrees), greedy first-fit creates 81 pillar penetrations and up to 742 false crossings. Our 4-direction symmetric optimization cuts worst-case false crossings to 640 and penetrations by 76.5%, from 81 down to 19."*
- **On-Screen Captions**:
  - `00:10.2 -> 00:17.2`: `Rotating across 45°, 135°, 225°, and 315°, greedy first-fit causes 81 penetrations and up to 742 false crossings.`
  - `00:17.4 -> 00:24.8`: `Our 4-direction oblique objective cuts worst-case FP (742 to 640) and penetrations by 76.5% (81 to 19).`

### Shot 3 (0:25 – 0:42) — 1-Hop Focus+Context (`V103`) & Mental-Map Consistency
- **Visuals**:
  - `0:25 – 0:34.5`: Live viewer switches to **1-Hop Focus+Context** and triggers **Focus Zoom** on hub **`V103`** (`12` focus edges in Okabe-Ito palette + `75` context edges within `pad = 0.02 × xy_span`). Side-by-side comparison highlights `V103`'s crimson vertical pillar and contact sockets: `greedy-input` spans `9` layers with `24` 1-hop penetrations, whereas `proj35_4dir_w10` compacts the hub to span `4` (`-55.6%`) with `6` penetrations (`-75.0%`) and **`focus_fp = 0`** across all four azimuths.
  - `0:34.5 – 0:42.0`: Live hub switch from **`V103`** to neighbor hub **`V48`** (`20` focus edges, `63` shared local edges) alongside a counterfactual Z-consistency chart: sharing the global Z assignment keeps **`100%`** of context layers locked (`0` shifts), whereas independent 1-hop relayout preserves only **`34.9%`** on `V103 → V48` (**`43.75%`** mean across all 15 hub pairs).
- **Narration**:
  > *"In 1-hop Focus+Context on hub V103, our layout shrinks vertical span from 9 to 4, cuts penetrations from 24 to 6, and achieves zero focus false crossings. Switching focus to neighbor V48 preserves 100% of shared context layers, whereas independent relayout scrambles Z-depth with only 43.75% average consistency."*
- **On-Screen Captions**:
  - `00:25.2 -> 00:34.3`: `1-hop Focus+Context on V103 shrinks span (9 to 4), cuts penetrations (24 to 6), and reaches focus_fp = 0.`
  - `00:34.5 -> 00:41.8`: `Switching hubs (V103 to V48) keeps 100% shared-Z consistency vs. 43.75% under independent relayout.`

### Shot 4 (0:42 – 1:00) — Large Biological Hypergraph, C2 Repair & MILP Bounds
- **Visuals**:
  - `0:42 – 0:51.0`: Live side-by-side 1-hop Focus+Context on the large biological hypergraph **Masuta-Sep** (`454` vertices, `375` hyperedges, hub `V90` with `29` focus edges + `296` context edges): `greedy-input` vs. `proj35_4dir_w10` (`0.858 s` median C++ CSR + `STRtree` runtime; `V90` span `40 → 25`; 1-hop penetrations `2,143 → 1,289`, `-39.9%`).
  - `0:51.0 – 0:57.5`: Dual summary charts of C2 and C1 exact bounds:
    - **C2 3-Constraint Safe XY Repair (`0/0/0/0`)**: `ΔC = 0`, `ΔK = 0 (0 conflicts)`, `worsened faces = 0`, `added containments = 0`, while improving mean polygon regularity by `41.9%` on DBLP TVCG (`3.41 → 1.98`) and `8.5%` on Masuta-Sep (`5.48 → 5.01`).
    - **Enhanced MILP Lower Bounds (`≤ 30%` Gap)**: Clique quadratic-sum cuts and CGL ordering eliminate `root LP ≈ 0` collapse, reducing certified optimality gaps from `97–100%` down to `17.2%` (Hema), `30.0%` (Uro), `27.8%` (Gyn), and `1.5%` (TPAMI).
  - `0:57.5 – 1:00.0`: Clean closing summary card.
- **Narration**:
  > *"On the 375-edge biological hypergraph, our C++ CSR solver runs in 0.858 seconds, reducing hub span from 40 to 25 and 1-hop penetrations from 2,143 to 1,289. Finally, our 3-constraint XY repair achieves zero regressions (0/0/0/0), and enhanced MILP cuts certify lower-bound gaps within 30%."*
- **On-Screen Captions**:
  - `00:42.2 -> 00:50.8`: `On the biological hypergraph (0.858s C++ CSR), V90 span drops 40 to 25 and penetrations drop 2,143 to 1,289.`
  - `00:51.0 -> 00:57.5`: `C2 repair guarantees 0/0/0/0 regressions; enhanced MILP cuts certify lower-bound gaps <= 30%.`
  - `00:57.6 -> 00:59.8`: `100% XY-preserving 2.5D hypergraph layering with balanced 4-azimuth visibility.`
