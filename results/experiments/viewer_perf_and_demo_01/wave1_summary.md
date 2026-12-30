# Track B Wave 1 Summary (`viewer_perf_and_demo_01`)

- Branch: `feat/viewer-batch-perf-and-demo` (base commit `a0d560f8`)
- Worktree: `.worktrees/track-b`
- Owned files modified/created:
  - `viewer_visnotes.html`
  - `viewer_visnotes.js`
  - `experiments/viewer_perf_and_demo_01/smoke_verify.mjs`
  - `experiments/viewer_perf_and_demo_01/benchmark_viewer.mjs`
  - `experiments/viewer_perf_and_demo_01/record_demo_video.py`
  - `results/experiments/viewer_perf_and_demo_01/smoke/smoke_before_ov_report.json`
  - `results/experiments/viewer_perf_and_demo_01/smoke/smoke_after_v2_report.json`
  - `results/experiments/viewer_perf_and_demo_01/smoke/smoke_after_final_clean_report.json`
  - `results/experiments/viewer_perf_and_demo_01/smoke/smoke_after_final_report.json`
  - `results/experiments/viewer_perf_and_demo_01/smoke/smoke_cool_wcag_report.json`
  - `results/experiments/viewer_perf_and_demo_01/demo_storyboard_manifest.json`
  - `results/experiments/viewer_perf_and_demo_01/wave1_summary.md`

## Verified Changes

1. **English Default & Stale Oblique-Pillar UI/Label Cleanup**
   - `viewer_visnotes.html`: `<html lang="en">`, `<option value="en" selected>English</option>`, all 67 Japanese UI lines translated to English (`HTML JP count: 0`), `4-Azimuth (35° View)` replaces `4方位 (35° 斜投影)`.
   - `viewer_visnotes.js`: `currentLang = "en"` default, `applyLanguage` defaults to `"en"`, URL check flips to `params.get("lang") === "ja"`, stale oblique-pillar UI strings/comments cleaned while preserving all 35° computational logic (`OBLIQUE_TILT_THRESHOLD_DEG = 0.5`, `segmentTiltDeg`, `layer_node_coords`, `oblique_meta`, `computeNodeObliqueStats`).

2. **Tier 1 WebGL Speedup (`viewer_visnotes.js`)**
   - Polygons & outlines batched per `(layer, state)` into vertex-colored `BufferGeometry` with shared quantized-opacity `MeshBasicMaterial` cache (no per-edge `Mesh`/`Material`, no `userData.edge` on base meshes).
   - Active focus edges (~20–50 edges) remain separated in `this.focusGroup` for per-edge highlighting.
   - Secondary focus sub-pillars batched per `(lowerH, upperH)` gap and share one `subSockGeom`/`subSockMat`.
   - `layerGroup.position.z` provides O(K) spacing updates (`updateLayerPositions()`), with `batchKey` excluding `step` so spacing drags never rebuild polygon buffers.
   - Fixed ascending `renderOrder` per layer slot (`fill -> outline -> focus -> points -> sockets -> pillars`) keeps transparency stable.
   - Closed cylinder/sphere `InstancedMesh` materials use `FrontSide` + `forceSinglePass: true`; vertex-dot spheres reduced from `10x8` (160 tris) to `6x4` (48 tris).
   - `hitTestHover()` replaced `raycaster.intersectObjects` over thousands of meshes with analytic ray vs `K` horizontal planes `z = z_k` + layer/entry 2D bbox + point-in-polygon / segment distance testing.
   - `pick()` accelerated with a camera/state-keyed screen-space spatial grid (`cellSize = 24 px`).
   - `preserveDrawingBuffer: false` (`exportPNG()` renders synchronously right before `toDataURL`).

3. **Smoke-Test Results (`vispubdata_2010_2021_lcc/proposed_fixedxy_seed0__H_ref__two_elev_wf_best.json`, `cues=1, anonymize=0, spacing=1.0, pierce=1, focuszoom=1`, 1,419 edges / 2,988 nodes / 39 layers)**

   | Metric | Before (`a0d560f8`) | After (Tier 1) | Delta |
   | --- | ---: | ---: | --- |
   | `drawCalls` (overview) | `4,252` | `269` | **`-93.7%` (15.8x drop)** |
   | `triangles` (overview) | `1,989,251` | `486,442` | **`-75.5%` (4.09x drop)** |
   | `geometries` | `2,741` | `172` | **`-93.7%` (15.9x drop)** |
   | `usedJSHeapMB` | `77.86` | `32.57` | **`-58.2%`** |
   | `preserveDrawingBuffer` | `true` | `false` | Verified non-blank CDP + `exportPNG` (`457,218 B`) |
   | `hasEdgeMeshRefs` | `true` | `false` | Removed |
   | `batchedLayerGroups` | `0` | `39` | One per layer |
   | `sliceDrawCalls` (5 layers) | — | `140` | Verified `5 / 39 layers · 329 / 1,419 edges` |
   | `quDrawCalls` / `pfDrawCalls` | — | `989` / `863` | Down from `1,782` / `1,432` before sub-pillar batching |
   | `hoverMs25` / `pickMs25` (`smoke_after_final_report.json`) | timed out (>45s) | `416.1 ms` / `123.1 ms` | Contended run (also ran zoomed edge-hover scan); clean runs: `21.9 ms` / `4.1 ms` (`smoke_after_final_clean_report.json`), `16.6 ms` / `2.9 ms` (`smoke_after_v2_report.json`) |
   | `edgeHoverVerified` | — | `true` | Exact hit `edge id=784` on zoomed polygon interior |
   | `maxJumpQW` (7 shared) / `maxJumpQWL` (3 shared) | — | `0` / `0` | Exact 0-jump height invariance |
   | `consoleErrors` | `[]` | `[]` | Zero errors |

4. **Tests & Harnesses**
   - `node --check` passed on `viewer_visnotes.js`, `smoke_verify.mjs`, `benchmark_viewer.mjs`.
   - `python -B -m unittest tests.test_viewer_visnotes_offline tests.test_viewer_mode_ab -v`: **5/5 OK**.
   - `benchmark_viewer.mjs --dry-run`: verified paths & Edge detection (`msedge.exe`).
   - `record_demo_video.py --dry-run`: verified 1,800 frames / 60.0 s @ 30 FPS storyboard, `ffmpeg.exe` & `ffprobe.exe` present, anonymized metadata (`-map_metadata -1`).

## Unverified / Pending Wave 2 (Exclusive Heavy Slot)

- Full 3-dataset benchmark (`DBLP-TPAMI '13-'20`, `Vispubdata LCC`, `DBLP-TVCG '13-'20`) single & synced-dual FPS/memory sweep (`benchmark_viewer.mjs`) — deferred per RAM 7.825 GiB serialization rule.
- Full ~60s demo MP4 capture & encoding (`record_demo_video.py`) using Track A's recovered median TPAMI seed (`seed 4` or `seed 3`) — deferred to Wave 2 heavy slot.
- Note: Pre-existing `tests/test_viewer_adaptive_z.py` and `tests/test_viewer_visnotes_streamlined.py` already had stale assertions against base commit `a0d560f8` (e.g., `FILLET_RATIO = 0.14` vs `0.07`, `detailObliqueStats`, etc.) and were left untouched (outside Track B ownership).
- Re-capture check against `experiments/visnotes_visual_refresh_01/capture_fig_shots.mjs`: uses identical CDP `Page.captureScreenshot` after 3 rAF + 120 ms wait (verified non-blank with `preserveDrawingBuffer: false`).
- `cool_wcag` pre-Wave-2 color mode added (`COOL_WCAG_STOPS = ["#0e2a5c", "#1e5aa8", "#3385c6"]`, normalized physical height via `baseHeight()`, `COOL_WCAG_MIN_EDGE_ALPHA = 0.72`, `dark = 0.82` light-mode contours so alpha=0.72 stays WCAG >= 3.0:1, default `colorMode` kept as `layer_multi`, `?color=cool_wcag` + UI toggle). Smoke JSON: `smoke/smoke_cool_wcag_report.json` (`drawCalls=269`, `triangles=486,442`, `geometries=172`, `usedJSHeapMB=32.66`, `edgeHoverVerified=true id=784`, `maxJumpQW=0`, `maxJumpQWL=0`, `sliceDrawCalls=140`, `pngExportOk=true 456,994 B`, `hoverMs25=917.6 / pickMs25=20.9` under concurrent host load, `consoleErrors=[]`, all 3 CDP screenshots `blank=false`).
