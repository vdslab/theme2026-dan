# Viewer Performance Benchmark (after_tier1)

- Git ref: `worktree`
- Browser: `msedge.exe` (SwiftShader software WebGL)
- Viewport: `1280x800` @ DPR `1`
- Orbit frames sampled: `12`

| Dataset | Mode | Edges | Layers | Load+Build (ms) | Draw Calls | Triangles | Geometries | Hover p50/p95 (ms) | Pick p50 (ms) | Spacing tick (ms) | Mean FPS | p95 Frame (ms) | JS Heap (MB) | GPU Buf Est (MB) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| DBLP-TPAMI '13-'20 | single | 947 | 39 | 2864 | 270 | 284290 | 173 | 0/0.125 | 0 | 42.05 | 29.79 | 92.17 | 29.09 | 1.59 |
| DBLP-TPAMI '13-'20 | synced-dual | 947 | 39 | 3982 | 660 | 706434 | 425 | 0/0.125 | 0 | 97.02 | 15.41 | 100.98 | 53.24 | 3.22 |
| Vispubdata '10-'21 LCC | single | 1419 | 39 | 4549 | 269 | 486442 | 172 | 0.05/0.4 | 0 | 81.91 | 11.15 | 319.63 | 94.94 | 2.58 |
| Vispubdata '10-'21 LCC | synced-dual | 1419 | 39 | 12451 | 590 | 1112598 | 378 | 0.1/0.35 | 0 | 155.12 | 4.34 | 599.7 | 78.18 | 5.18 |
| DBLP-TVCG '13-'20 | single | 1570 | 41 | 5994 | 281 | 536760 | 181 | 0.1/0.125 | 0 | 51.6 | 24.52 | 74.26 | 79.98 | 2.82 |
| DBLP-TVCG '13-'20 | synced-dual | 1570 | 41 | 6095 | 620 | 1215938 | 400 | 0.1/0.3 | 0.1 | 115.58 | 7.91 | 162.39 | 68.09 | 5.67 |
