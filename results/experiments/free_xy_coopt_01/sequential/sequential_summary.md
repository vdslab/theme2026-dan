# Sequential 2D-then-Z Baseline Summary (`free_xy_coopt_01`)

- Generated (UTC): `2026-12-08T07:41:33.790972+00:00`
- Cases: `6`

| Dataset | Method | Init | Time(s) | K | B | P(z) | 0-Sh | ω(C≥1)/K_DS | ω_topo(≥3) | Bnd_LB | 4Dir FP (Span / MedEdge / Core) | Reg | FI | Valid |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | :---: |
| `marseille_fixed` | `B2_published` | `input_published` | 1.56 | 34 | 389 | 0 | 1881 | 9/9 | 3 | 4 | 635.5 / 556.2 / 685.5 | 3.251 | 0 | PASS |
| `marseille_fixed` | `B2_scratch_paper` | `hu-clique` | 3.55 | 6 | 105 | 3 | 55 | 5/5 | 3 | 4 | 47.0 / 52.2 / 50.0 | 1.150 | 25 | PASS |
| `marseille_fixed` | `B2_scratch_scalable` | `hu-bipartite` | 6.91 | 7 | 106 | 1 | 33 | 6/6 | 3 | 4 | 31.5 / 33.5 / 33.5 | 1.126 | 22 | PASS |
| `dblp_tvcg` | `B2_published` | `input_published` | 1.58 | 10 | 457 | 24 | 634 | 7/7 | 3 | 3 | 616.8 / 626.8 / 638.2 | 3.413 | 663 | PASS |
| `dblp_tvcg` | `B2_scratch_paper` | `hu-clique` | 11.20 | 14 | 787 | 123 | 1767 | 8/8 | 3 | 3 | 1691.0 / 1692.8 / 1694.5 | 1.040 | 2929 | PASS |
| `dblp_tvcg` | `B2_scratch_scalable` | `hu-bipartite` | 27.23 | 13 | 802 | 140 | 1790 | 8/8 | 3 | 3 | 1799.2 / 1797.0 / 1801.0 | 1.036 | 2903 | PASS |
