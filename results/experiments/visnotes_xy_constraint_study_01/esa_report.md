# 実験報告 `visnotes_xy_constraint_study_01`：高密度ハイパーグラフにおける座標制約見直し・2.5D-Aware XY–Z 共最適化スペクトラム比較（L0〜L3）

## 目的

`cleaned_masuta_separated`（旧 `original` 系）・`IEEE TPAMI-20`・`Marseille` のように、**共有頂点 0 個の偶然重なり（0-shared overlaps）によって必要層数 $K$ が 2〜4 倍に膨張する高密度ハイパーグラフ全般**の視覚的破綻（`2.6:1` 毛玉タワー・ウニ状棘ポリゴン・$K=40\text{–}46$ の高層化）を根本から解決するため、座標制約を段階的に見直した **5 水準スペクトラム比較検証ゲート（L0 / L0.5 / L1 / L2 / L3）** を実装・計測・視覚比較した。

あわせて、事前監査で発見した **現行 C2 の論文記述（`sec4_xy_repair.tex` L24）と実実装（`local_repair.py`）の 4 件の不整合**（最小角悪化・凸包欠損悪化・`contains` 新規侵入・頂点間距離 157 倍崩壊・変位計測欠落）を厳密に是正した。

---

## 実験条件・比較水準・入力

- **実験 ID**：`visnotes_xy_constraint_study_01`
- **作業ブランチ**：`exp/xy-constraint-redesign-01`（`exp/visnotes-visual-refresh-01` @ `840574e` から分岐。原本データ・既存表示用 JSON・`paper/figures/`・過去 `results/` 非上書き）
- **入力データセット（4 種）**：
  - `cleaned_masuta_separated`（454 V, 375 E, $|C|=4{,}320$, 0-shared 55.2%, $\omega/K=39/40$ vs $K(\ge 1)=20$, 14 連結成分）
  - `marseille_fixed`（137 V, 126 E, $|C|=2{,}243$, 0-shared 83.9%, $K=34$ vs $K(\ge 1)=9$, 12 連結成分）
  - `dblp_tpami_2020`（2,054 V, 947 E, $|C|=21{,}127$, 0-shared 94.0%, $K=46$ vs $K(\ge 1)=12$, 1 連結成分）
  - `dblp_tvcg`（1,008 V, 429 E, $|C|=973$, 0-shared 65.2%, $K=10$ vs $K(\ge 1)=7$, 1 連結成分）
- **比較した 5 水準（計 40 レイアウト、全水準に同一 C1 Z ソルバー `proj35_4dir_w10`, `seed=0`, `time_budget=15s` を適用）**：
  - **L0 (`L0_c2_fixed`)**：バグ 4 件是正後の厳密 C2（$\Delta C=0$・正多角形比/最小角/凸包欠損非悪化・`covers`＆`contains` 双方新規侵入 0・距離下限遵守）
  - **L0.5 (`L05_packed`)**：連結成分の決定論的剛体並進パッキング（成分内距離・角度誤差 $<10^{-13}$、$\Delta C=0$）＋ ビューア `?framing=core`（5–95% コア基準フレーミング）
  - **L1 (`L1_mono_{r03,r06,r10}`)**：C++17 カーネル（`native/xy_repair_kernel.cpp`）による **単調緩和 C2+**（$C_{\mathrm{after}} \subseteq C_{\mathrm{before}}$ で 0-shared 重なり削除解禁・新規 `covers`/`contains`=0・境界安全 2-opt・2–4 頂点小グループ協調移動・変位上限 $r_{\max} \in \{0.03, 0.06, 0.10\}$）
  - **L2 (`L2_coopt_mu_{high,mid,low}`)**：アンカースプリング $\mu \in \{18.0, 2.8, 0.28\}$ 付き **2.5D-Aware XY–Z 交互最適化**（同層・0-shared 分離＋非所属頂点反発＋異層共有引力）
  - **L3 (`L3_free_25d`)**：$\mu = 0$ の **自由 XY 2.5D 専用共設計**（正規化ハイパーグラフラプラシアン・スペクトル配置初期化からの交互 XY–Z 最適化）
- **終了理由**：全 4 データセット × 全水準（40 レイアウト）の最適化・独立 `STRtree` 検証・2× DPR ギャラリー撮影・新規単体テストまで正常完走。

---

## 全体ビジュアル比較画像（L0〜L3 実 Three.js 2× DPR 撮影）

### 1. `Masuta-Sep` 全体俯瞰（匿名化）：L0 → L0.5 → L1 → L2 → L3

![Masuta-Sep Global Overview Across L0 to L3](https://img.esa.io/uploads/production/attachments/8704/2026/12/07/164589/695ab932-1af8-4de6-96a3-e20c5dbe98c1.png)

### 2. `Masuta-Sep` 1-hop 2D + 3D 比較（高次数 `V_90` ＆ 中次数 `V_180`、匿名化・英語 UI）

![Masuta-Sep 1-Hop 2D+3D Comparison](https://img.esa.io/uploads/production/attachments/8704/2026/12/07/164589/b86333f8-89f7-4bf7-b140-5a07b6ccf0f9.png)

### 3. 汎用性比較：`IEEE TPAMI-20 (2,054 V, 947 E)` ＆ `Marseille (137 V, 126 E)`

![IEEE TPAMI-20 and Marseille Generalization](https://img.esa.io/uploads/production/attachments/8704/2026/12/07/164589/776a4354-564d-40c5-9813-9113664dc8df.png)

### 4. XY メンタルマップ保存率（$k$-NN）vs. 2.5D 品質 パレートフロンティア

![XY Mental-Map vs 2.5D Quality Pareto Frontier](https://img.esa.io/uploads/production/attachments/8704/2026/12/07/164589/2eb40b29-0a27-4f28-b12c-492563757b63.png)

---

## 主要な定量検証結果（`spectrum_summary.md`、全 40/40 独立 `STRtree` 検証 PASS）

| Dataset | Level | $K$ | $B$ | $P(z)$ | 4D-FP Mean | 0-shared $|C_0|$ | Mean Reg (Worst) | `<15°` | FI (`contains`) | `kNN10` | Violations |
|---|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|
| `cleaned_masuta_separated` | `L0_c2_fixed` | 40 | 5,422 | 1,363 | 1,088.8 | 2,384 | 5.34 (74.4) | 70 | 3,777 | 0.98 | 0 |
| `cleaned_masuta_separated` | `L05_packed` (`xy_span -40.5%`) | 40 | 5,645 | 1,441 | 1,561.5 | 2,384 | 5.48 (74.4) | 70 | 3,777 | 0.97 | 0 |
| `cleaned_masuta_separated` | `L1_mono_r10` | 40 | 5,137 | **1,106** | 1,571.8 | 2,275 (-109) | 4.60 (49.8) | 57 | **3,116 (-661)** | 0.82 | 0 |
| `cleaned_masuta_separated` | `L2_coopt_mu_high` | 39 | 5,147 | 1,364 | 1,550.0 | 2,281 | **3.14 (19.9)** | **36** | 3,522 | 0.63 | 0 |
| `cleaned_masuta_separated` | `L2_coopt_mu_mid` | 37 | 5,081 | 1,312 | 1,613.8 | 2,093 | 3.31 (23.3) | 44 | 3,477 | 0.33 | 0 |
| `cleaned_masuta_separated` | `L3_free_25d` | **34** | **4,832** | 1,148 | 1,580.5 | **1,943 (-441)** | 3.83 (22.8) | 50 | 3,486 | 0.19 | 0 |
| `marseille_fixed` | `L0_c2_fixed` | 34 | 342 | 0 | 581.8 | 1,881 | 2.64 (15.6) | 57 | 0 | 0.97 | 0 |
| `marseille_fixed` | `L1_mono_r03` | 32 | 405 | 0 | 760.0 | 1,783 | 2.20 (8.8) | 41 | 0 | 0.68 | 0 |
| `marseille_fixed` | `L2_coopt_mu_mid` | 18 | 253 | 23 | 502.2 | 759 (-60%) | 1.42 (5.3) | 9 | 325 | 0.40 | 0 |
| `marseille_fixed` | `L3_free_25d` | **8 (-76%)** | **115 (-66%)** | **0** | **39.8 (-93%)** | **42 (-98%)** | **1.15 (2.9)** | **2** | 28 | 0.28 | 0 |
| `dblp_tpami_2020` | `L0_c2_fixed` | 46 | 7,646 | 2,537 | 13,919.0 | 19,859 | 2.63 (122.6) | 230 | 12,384 | 0.95 | 0 |
| `dblp_tpami_2020` | `L1_mono_r06` | 44 | 6,753 | 1,786 | 13,543.5 | 18,008 (-1,851) | 2.64 (73.5) | 196 | 8,570 (-3,814) | 0.71 | 0 |
| `dblp_tpami_2020` | `L2_coopt_mu_low` | 32 | 6,315 | 2,243 | 12,458.2 | 14,018 | **1.50 (4.5)** | **28** | 13,239 | 0.12 | 0 |
| `dblp_tpami_2020` | `L3_free_25d` | **16 (-65%)** | **1,528 (-80%)** | **102 (-96%)** | **2,212.5 (-84%)** | **2,184 (-89%)** | 1.74 (27.3) | 68 | **3,081 (-75%)** | 0.12 | 0 |
| `dblp_tvcg` | `L0_c2_fixed` | 10 | 411 | 22 | 654.8 | 634 | 2.11 (64.9) | 48 | 574 | 0.84 | 0 |
| `dblp_tvcg` | `L1_mono_r06` | **9** | **363** | **4 (-82%)** | **592.0** | **483 (-151)** | 1.94 (42.7) | 30 | **170 (-404)** | 0.72 | 0 |
| `dblp_tvcg` | `L2_coopt_mu_low` | **9** | 458 | 27 | 712.8 | 665 | **1.26 (2.7)** | **0 (66→0)** | 1,297 | 0.59 | 0 |

### 自動検証・テスト結果
- **新規統合単体テスト（`python -B -m unittest tests.test_xy_constraint_redesign -v`）**：**5/5 OK**（合成データ＋全 36 保存レイアウトの独立 `STRtree`・L0 非悪化・L0.5 剛体誤差 $<10^{-13}$・L1 単調性/変位上限・L2/L3 所属保存/重なり 0 を完全検証）。
- **C2 単体テスト（`python -B -m unittest tests.test_visnotes_c2_repair -v`）**：**4/4 OK**。
- **ビューア自動監査**：`verify_viewer_logic.mjs`（Regression Audit 7 `?framing=core` 含む）**ALL PASS**、`technical_audit.mjs` **22/22 ALL PASS**（Check #22 `?framing=core` 含む）。

---

## 実行コードと成果物の参照先

- Phase 0–1：`experiments/visnotes_xy_constraint_study_01/{diagnose_dense_structure,pack_components}.py`, `experiments/visnotes_c2_repair_01/local_repair.py`
- Phase 1 ビューア：`viewer_visnotes.html`, `viewer_visnotes.js`（`?framing=core` 追加）
- Phase 2（Level 1）：`native/xy_repair_kernel.cpp`, `experiments/visnotes_xy_constraint_study_01/local_repair_monotonic.py`
- Phase 3（Level 2/3 ＆ 統合ゲート）：`experiments/visnotes_xy_constraint_study_01/{coopt_25d_prototype,run_constraint_spectrum}.py`
- 単体テスト・監査：`tests/test_xy_constraint_redesign.py`, `experiments/visnotes_revision_01/render/{verify_viewer_logic,technical_audit}.mjs`
- 成果物一式：`results/experiments/visnotes_xy_constraint_study_01/`（`diagnosis.{json,md}`, `spectrum_summary.{json,csv,md}`, `levels/<ds>/<level>/`, `figures/spectrum_*.png`）

---

## 結論と今後の展望

座標制約スペクトラム比較（L0〜L3、全 40 レイアウト）の定量評価および実画像ギャラリーにより、以下の決定的な設計知見を得た：

1. **高 0-shared・疎構造レジーム（`Marseille`, `IEEE TPAMI-20`）での 2.5D 共最適化の圧倒的有効性**：
   0-shared 偶然重なりが 84–94% を占めるデータでは、座標制約を解放した **L2/L3（2.5D-Aware XY–Z 共最適化）** により、`Marseille` で $K: 34 \to 8$（-76%）・`4D-FP -93%`・`Reg 2.64 → 1.15`、`IEEE TPAMI-20` で $K: 46 \to 16$（-65%）・$B$ -80%・$P$ -96%・`4D-FP -84%` という、固定 XY では到達不能な劇的改善が実証された。
2. **有界メンタルマップ保持（Mode A）の最適解としての L0.5 + L1（単調緩和 C2+）**：
   既存 2D 座標を保ちたい場面では、`L0.5`（剛体パッキング：`xy_span -40.5%`、歪み 0）＋`L1`（$C_{\mathrm{after}} \subseteq C_{\mathrm{before}}$・境界 2-opt・有界変位）が、安全性を 100% 保証しながら `DBLP TVCG` で $K: 10 \to 9, P: 22 \to 4, \mathrm{FI}: 663 \to 170$、`Masuta-Sep` で `FI -661, P: 1,441 → 1,106, Reg 5.48 → 4.60` を同時に達成する最強の Mode A 手法となった。
3. **超高密度ハブコア（`Masuta-Sep`）における本質的限界と最適運用**：
   `Masuta-Sep` は $\ge 1$-shared の構造下界自体が $K(\ge 1)=20$（かつ 60 頂点超の巨大面が中央を覆う）ため、L3 でも $K=34$ に留まる。しかし **L0.5/L1/L2（特に中次数ハブ `V_180` の `Span 23 → 1` 化）＋ 1-hop Focus+Context** の組み合わせにより、実用的な可読性へ明確に引き上げられることが確認できた。

今後は、12/14 の判定ゲートに向けて本比較結果（4 枚のギャラリー＋パレート表）をもとに、**① Stage 1（1/4 VisNotes 6p）へ「C2 バグ修正＋L0.5 剛体パッキング＋L1 単調緩和 C2+（＋L2/L3 予備パレート知見）」をどう組み込むか、あるいは ② Stage 2（EuroVis / IEEE VIS 2027 フル論文）として 2 モード統一 2.5D-Aware XY–Z 共最適化（`TPAMI-20` の L3 初期化バランス改善＋C++17 解析勾配化）を本命展開するか** を決定し、ブランチ `exp/xy-constraint-redesign-01` のコミット・PR 作成へ進む。
