# PacificVis 2027 VisNotes に向けた研究計画（2026-12-19 改訂第 6 版 `/boost`：採択インパクト最大化のためのアルゴリズム修復・知覚レンダリング刷新・原稿統合マスタープラン）

- **対象会議・締切**: IEEE PacificVis 2027 VisNotes（参考文献込み最大 **6.0 ページ**、Algorithm & Technique トラック、締切 **2027-01-04 23:59 AoE**／2026-12-19 19:14 JST 時点で残り **約 16 日**）
- **改訂履歴・参照基点**:
  - 改訂第 5 版（`feat/visnotes-selective-oblique-detangle` @ `ff02ad3`、計画記事 [esa #9618](https://vdslab.esa.io/posts/9618)）およびパイロット実験 `visnotes_selective_oblique_pilot_01` @ `d461fd0`（`49/49 verified`, [esa #9624](https://vdslab.esa.io/posts/9624)）
  - 改訂第 4 版ベンチマーク資産（`visnotes_goldilocks_bench_01` [esa #9610](https://vdslab.esa.io/posts/9610), `visnotes_goldilocks_masuta_01` [esa #9611](https://vdslab.esa.io/posts/9611), `visnotes_goldilocks_1v1_qu2017` [esa #9615](https://vdslab.esa.io/posts/9615)）
  - **本計画書（改訂第 6 版）の目的**: 改訂第 5 版パイロット終了後の監査で露呈した **5 層の課題（① 論文ビジュアル・比較設計・ストーリー、② 静的レンダリング・知覚デザイン、③ WebGL 3D ビューア、④ アルゴリズム・定式化・定量結果、⑤ 論文原稿・整合性・カバレッジ）** をすべて根本原因ベースで解消し、16 日間で IEEE PacificVis 2027 VisNotes の採択水準へ確実に到達させるための優先度付き実行計画を定める。

> **着手前確認・適用ルール遵守事項（2026-12-19）**:
> - **直接ファイル読込済み `AGENTS.md`・ルール・スキル**:
>   - `c:\Users\shink\evico\layered-hyper-graph-visualization\AGENTS.md`（および `research_overview.md`, `docs/development-workflow.md`, `.agents/skills/run-experiment/SKILL.md`）
>   - `c:\Users\shink\evico\pacificvis2027-visnotes-dan\AGENTS.md`（および `.agents/rules/scientific-writing.md`, `.agents/skills/japanese-outline/SKILL.md`）
>   - 先行研究ライブラリ: `C:\Users\shink\OneDrive - 日本大学文理学部\ゼミ関連\haipa-\先行研究\AGENT.md`
> - **esa 原文 #9193 の確認状況（`AGENTS.md` 明示義務）**:
>   - 親エージェントが `esa-mcp`（`esa_get_post`）経由で [esa 原文 #9193](https://vdslab.esa.io/posts/9193)（2026-11-24 作成、`Shipped`、`ゼミ/大学院/dan/PacificVis 2027 VisNotes採択に向けた研究計画の根本的見直し`）の全文を取得・照合済み。
>   - **#9193 方針との整合**: Qu et al. (2017) §6 の先行事例を認めた上で「2.5D ポリゴン表現自体の新規提案」および「根付き木」を撤回した方針は厳密に継承している。なお #9193 の当初 41 日スコープでは XY–Z 協調を先送りとしていたが、その後のユーザー指示（改訂第 2〜5 版）を経て、本改訂第 6 版は「2 段階連成＋選択的斜め柱＋5 不変条件＋3D 貫通監査」へ拡張した発展版である。
>   - 一次コード・実測資料（`report.md`, `pilot_4method_summary.csv`, `ablation_stage2.csv`, `pareto_alpha_cap.csv`, `sparse_guard_check.json`, `gate_summary.json`, `runs/*/*.json`, `selective_oblique_detangler.py`, `native/co_unfold_kernel.cpp`, `visnotes_oblique_metrics.py`, `render_oblique_visuals.py`, `render_bench_visuals.py`, `viewer_visnotes.js`, `viewer_visnotes.html`, `document.tex`, `OUTLINE.md`, および生成 PNG 3 枚）の直接読込・目視検証に基づき策定・敵対的監査反映した。
> - **本改訂および敵対的監査で判明した事実照合・訂正事項**:
>   - 依頼要旨では `OUTLINE.md` Abstract L11 が途中切れと記載されていたが、現行の `pacificvis2027-visnotes-dan/OUTLINE.md` L11 を直接読込したところ、`（第2段階の最終定量値は本計測後に確定）。` で文として完結していた（一方 L36 の疎データ自動 100% 垂直保持主張は `sparse_guard_check.json` `passed: false` と矛盾し、L40 の `14%` 角丸フィレット・旧配色記述も刷新対象）。
>   - 依頼要旨の Fig 1 `18.4–20.4 inch` に対し、実コード値は Fig 1 `(18.4, 22.6)`（`render_oblique_visuals.py:L718`）・Fig 2 `(20.4, 10.6)`（`L858`）・Fig 3 `(19.6, 17.6)`（`L1090`）である。
>   - 個別ラン JSON・C++ カーネル・ビューアの直接照合により、**① `reg_blend` の真の意味（Stage 1 形状への回転不変 ARAP と目標面積正 $k$ 角形への Procrustes 適合のブレンド）**、**② `Vispubdata Unconstrained-Oblique` および `pareto_alpha45` の `global_fallback_gamma` が `null`（未発火）であること**、**③ `guard_soft` の O1→O2 スパイク実測値（最大 3,249.8×）と全ラン `nit=55` 未収束**、**④ 第 2 の全面ロールバック `global_audit_bisect`（`L3116-3150`）と既存 Stage O3（`L2962-3078`）**、**⑤ `buildObliqueCylinderSegments` が `InstancedMesh` 未実装（個別 `THREE.Mesh`）であること**、**⑥ `VPR` 角度閾値不整合（計測 `0.5°` vs 描画・ビューア `1.0°`）** を確定反映した。
> - **保護・ブランチ・報告・原稿ルール**:
>   - 原本データ、既存表示用 JSON、過去実験結果（`visnotes_goldilocks_*`, `visnotes_selective_oblique_pilot_01` 等）、テンプレートファイル（`vgtc.cls`, `tvcg/*`, `*.bst`）は上書きしない。
>   - 実装・実験開始前に専用ブランチ **`feat/visnotes-rev6-quality-and-impact`**（基点：`feat/visnotes-selective-oblique-detangle` @ `ff02ad3` 想定；着手時に `git status` / `git log` で最終確認）を切って作業する。
>   - 論文採用値はすべて `git_dirty=false`・単一スレッド BLAS・独立監査違反 0 とし、内部タグ（`Phase 5B`, `v3`, `d461fd0`, `git_dirty=false`, `Honest gate note`）を論文本文・図表・キャプションへ一切露出しない。
>   - 各実装・実験フェーズ終了後は全体ビジュアル比較画像を生成・直接目視し、esa へ画像添付投稿（末尾 `## 結論と今後の展望` 必須）を行う。本リポジトリの計画策定ターン自体は計画書更新のみで、ソルバー実装・実験実行・`git push`・esa 投稿は次工程で行う。

---

## 1. 課題総括と採択戦略の転換（なぜ「現状の延長」では落ちるのか）

### 1.1 改訂第 5 版パイロットの 5 層ボトルネック一覧（直接検証根拠付き）

| 層 | 問題 ID | 確認された核心欠陥 | 根拠（ファイル・行・実測値） | VisNotes 査読リスク |
| --- | --- | --- | --- | --- |
| **1. 比較設計・ストーリー・論文ビジュアル** | P1-A | **Paradox A（サイズ非調整 MVAR の錯覚）**: 全体縮小図で `Conv` が軽く数値も高く見えるが、実は極小潰れ（`r_med_pt=0.95–1.81 pt`）で判読不能。1:1 同倍率拡大インセット比較がない。 | `pilot_4method_summary.csv`: TVCG Conv `MVAR=0.7571` (`r=1.81 pt, Cov=24.3%`) vs Stage 2 `0.7315` (`r=2.46 pt, Cov=34.9%`); Vispubdata Conv `0.5125` (`r=0.95 pt, Cov=14.8%`) vs Stage 2 `0.4795` (`r=1.99 pt, Cov=46.4%`, `X_pil=7,286.25`) | **Desk Reject / Reject 級**（視覚的に提案法が汚く・数値も負けて見える） |
| | P1-B | **Paradox B（Z スライス凡例矛盾・ズーム不全）**: `[0,1]^2` 全幅固定のまま XY 拡大せず、`layer_multi_depth_style` のスライス内 0..1 再正規化で最下層 `L0–L4` の `L4` が上層色の Amber で塗られる。 | `render_oblique_visuals.py:L155-198`, `render_bench_visuals.py:L176-180`, `comparison_oblique_chimney_zslice_cobweb.png` 直接目視 | Major（凡例と色の矛盾） |
| | P1-C | **印刷縮小破綻と内部タグ露出**: 巨大図（Fig 1 `18.4×22.6 in` / Fig 2 `20.4×10.6 in` / Fig 3 `19.6×17.6 in`）に `5.55–8.7 pt` を描き 2 段幅 `7.0 in` で `1.9–3.3 pt` へ潰れる。多重枠・10 指標サブタイトル・内部タグ（`Phase 5B`, `d461fd0`, `git_dirty=false`, `Honest gate note`）露出。 | `render_oblique_visuals.py:L718-746, L858, L1090, L1384-1394`, PNG 3 枚直接目視 | Desk Reject 級（可読性・匿名/体裁違反） |
| | P1-D | **統計・チャート欠陥**: 非ゼロ切り詰め `barh`（`0.600–0.750` 等）、**`symlog` 棒グラフ（`P_3D`, `X_pil` の視覚比率歪曲）**、単一シード `seed-0`、二重 Y 軸 `twinx`、`Unconstrained` の自動ズームアウトによる破綻隠蔽（Marseilles $\rho_B=2.359$）。 | `render_oblique_visuals.py:L1152-1153, L1217-1218, L1350-1367`, `comparison_oblique_metrics_ablation_pareto.png` 直接目視 | Major（グラフ表現不誠実） |
| | P1-E | **説明図・追跡誘導の欠落**: 非複製幾何解剖図、ドメイン注釈コールアウト、静的 2.5D の層間追跡（T2）誘導ハイライトがない。 | PNG 3 枚目視・`document.tex` 照合 | Major（説得力不足） |
| **2. 静的レンダリング・知覚デザイン** | P2-A | **紺泥濘化**: 無照明 2D 低透過フラット塗り（`dense` 時 `b_fa=0.15`）＋重暗色輪郭（`dark=0.40, b_ea=0.60–0.94`）。 | `render_oblique_visuals.py:L447-450`, `render_bench_visuals.py:L185-186` | Major（見栄え不足） |
| | P2-B | **同系色衝突・白ハロ不在**: `LAYER_MULTI_CMAP` 中層の青・藍と斜め柱スチールブルー（`#334155 → #1e40af → #1d4ed8`, 大規模時 `obq_lw=0.48, obq_alpha=0.36`）が同化。 | `render_bench_visuals.py:L81-84`, `render_oblique_visuals.py:L84-86, L288-292` | Major（柱追跡不能） |
| | P2-C | **カーディナリティ・共有関係喪失**: `len(face_records) > 400 and z_slice is None` で頂点ドット強制消去＋`fillet_polygon_ring(..., frac=0.14)` による角丸め。 | `render_oblique_visuals.py:L441, L464-465` | Major（ハイパーエッジ情報欠損） |
| | P2-D | **空間構造の手がかり不足**: 層平面スラブ・層番号不在、2D 上面図への Z 層色流用、同一層内ポリゴンの色不分離、行共有 `ylim` による 40–70% の死んだ空白。 | `render_oblique_visuals.py:L155-198, L408-436`, PNG 1・2 直接目視 | Moderate〜Major |
| **3. WebGL 3D ビューア** | P3-A | **1px クランプ・無陰影線分**: `buildSharedVertexPillars` 等が `THREE.LineSegments` + `LineBasicMaterial({linewidth: 1.5})`（Windows ANGLE WebGL2 で `1px` クランプ・方位ソートなし）。`dispGhost`/`baseBorder`/グリッド/フットプリント/`addLayerFrame` の `makeLine` 系も同様。 | `viewer_visnotes.js:L2115, L2121, L2224, L2234, L2256, L2278, L2728-2733`（他呼び出しは Phase 6C で全監査） | Major（実機スクショ劣化） |
| | P3-B | **斜め座標無視・`hubPillars` 不発・`baseGlyphs` 層無視**: `buildZSlicePillars`（L2793）と `buildTopHubPillars`（L2832）が `layer_node_coords` を無視し垂直固定。`state.hubPillars` は `state.pillars !== false` に遮蔽され不発（`L3154-3158`）。`baseGlyphs` は `edge.renderCoords` 存在時に `edge.level` を無視（`L1567-1569`）。 | `viewer_visnotes.js:L1567-1569, L2793, L2832, L3154-3158` | **Bug**（ポリゴンと柱の分離・機能不発） |
| | P3-C | **1-hop Focus 柱切断**: `sharedVertexSet` を `excludeSet` として `buildSharedVertexPillars` へ渡すため、Context 層区間の共有柱が切断される。 | `viewer_visnotes.js:L3309` | **Bug**（層間対応の断絶） |
| | P3-D | **無照明ポリゴン・WebGL 版 Paradox B/色衝突・UI 不整合**: スタジオライト（`L1799–1821`）があるのに `makeMesh`（`L1200-1213`）・`baseGlyphs` 輪郭（`L1599-1613`）・`plinthMat`（`L2211`）が `MeshBasicMaterial`、頂点（`L2065`）・`dispGhost`（`L2127, L2141`）が `PointsMaterial`。`layerColorNormalizedT`（`L417-425`）が `sliceBounds` 再正規化、`LAYER_MULTI_STOPS`（`L390-397`）青藍衝突、旧赤柱 `#be123c`（`L278`）/暗 `#fde047`（`L324`）、`FILLET_RATIO=0.14`（`L367`）、`OBLIQUE_TILT_THRESHOLD_DEG=1.0`（`L368`）。`K > 25` で全層枠消失（`L2303–2309`）。ラベル/ホバー/PNG・SVG 出力不在、HTML 未露出モード、`expand` 初期値齟齬（HTML `1.0` `L474` vs `document.tex` `2.0x` `L185`）。 | `viewer_visnotes.js` 左記各行、`viewer_visnotes.html:L429-430, L473-474`, `document.tex:L185` | Moderate〜Major |
| **4. アルゴリズム・定式化・定量結果** | P4-A | **ポリゴン縮小・角度劣化と `guard_soft` 急変・O2/O3 未収束**: `reg_blend=0.0`（`L1945`；Stage 1 形状への回転不変 ARAP のみ、`native/co_unfold_kernel.cpp:L1060-1130`）、弱い `w_reg=6.0/8.0`、O2 開始時の `face_area_min` 急変、および**既存 Stage O3 の第 2 急変**（`L2962-3078`, `w_guard: 320→1500, w_sep: 65→220, w_tilt_hard: 140→500, w_can: 26→6, w_rigid=10, med_lb*1.04`, エネルギー未記録）により、`guard_soft` が **TPAMI `66.64→39,460.17`（592.2×）・Vispubdata Unconstrained `133.61→434,207.41`（3,249.8×）・TPAMI `pareto_alpha45` `40.31→42,240.45`（1,048.0×）・`wo_parallel_coherence` `39.09→45,341.15`（1,159.9×）・`wo_3d_piercing` `53.07→40,417.76`（761.6×）** へスパイク。検証した全ランで **`nit=55` 上限到達**（未収束）し O2 終了時の `canopy_proj`・`oblique_3d_piercing` が O1 終了時より悪化。全 4 データで `r_med_pt`・$\theta_{p10}$ が劣化（TVCG: `2.88→2.46 pt`, `24.7°→13.6°`; Vispubdata: `2.36→1.99 pt`, `10.2°→6.0°`; Marseilles: `4.92→4.59 pt`, `X_2D 598→818`）。 | `selective_oblique_detangler.py:L1600, L1619, L1813-1842, L1945, L2962-3078`, `native/co_unfold_kernel.cpp:L1060-1130`, `runs/*/*.json` 直接検証 | **Reject 級**（フェアネス形骸化・品質逆行） |
| | P4-B | **H8 2 系統全面ロールバック・`crossed_faces` バグ・アブレーション逆転**: `global_fallback_gamma`（`L2673–2690`）に加え、**第 2 の全面ロールバック `global_audit_bisect`/`global_audit_gamma`（`L3116-3150`）** が存在。さらに `Step 2.4(a')`（`L2408-2448`）が `med_ok`/`sum_ok` を無視、`crossed_faces`（`L2638-2670`）が局所違反 1 件でも即 `break` し `sum_ok` ソート向き `(a_cur - a_ref)` も非対称。TPAMI では `pareto_alpha45`（`bisection_components=0`, `global_fallback_gamma=0.0`）のほか **`wo_parallel_coherence` も `global_fallback_gamma=0.040039`（`alpha_max=1.61°`, `VPR=69.8%`）** で縮小復帰。Marseilles・TVCG でも逆転発生。 | `selective_oblique_detangler.py:L2408-2448, L2638-2690, L3116-3150`, `runs/dblp_tpami_2020/*.json`, `ablation_stage2.csv`, `pareto_alpha_cap.csv` | **Reject 級**（貢献の因果崩壊） |
| | P4-C | **疎データ誤発火と Stage 1 劣化**: `pierce_f >= 1`（L832）単独で `is_abs_cong=True` となり `dblp_tpami` が `skipped_sparse=false`（`VPR=0.52`, $\alpha_{\max}=18.76^\circ$）。さらに Stage 1 が Conv `K=3, MVAR=0.9937` を `K=4, MVAR=0.7385` へ悪化。 | `selective_oblique_detangler.py:L830-836`, `sparse_guard_check.json`, `pilot_4method_summary.csv` | **Reject 級**（主張と実測の直接矛盾） |
| | P4-D | **クラスタ間交差・H6 反平行押出し・`VPR` 閾値不整合・Gate 全滅**: `_deterministic_louvain_split` クラスタ内のみ `P_coh` を掛け、さらに **H6 `rep_pen`（`L1352-1359`）が近接クラスタを反平行方向（TPAMI 実測 `[1,0]` と `[-1,0]`）へ押し分け、`0.22 * d_amp * (1-zeta^2) * d_perp`（`L1379`）の横屈曲と `r_star=0.02` ハードコード（`L1417`）** を含む。`VPR` 閾値も計測 `0.5°`（`visnotes_oblique_metrics.py:L64`）vs 描画・ビューア `1.0°`（`viewer_visnotes.js:L368`）と不整合。`gate_summary.json` では `marseille`/`tvcg` が `required_vpr=0.60` (FAIL)、`tpami`/`vispubdata` が `0.50` (PASS at `50.9%`/`51.6%`) と不統一。Vispubdata で `X_pil=7,286.25`・$\beta_{\mathrm{mean}}=9.67^\circ$ と `Unconstrained`（`3,259.25` / `6.31°`）に逆転され `gate_1/2/3` 全滅。 | `selective_oblique_detangler.py:L673-736, L933-937, L1352-1417`, `visnotes_oblique_metrics.py:L64`, `viewer_visnotes.js:L368`, `gate_summary.json`, `runs/dblp_tpami_2020/dblp_tpami_2020__proposed_selective_oblique__seed0.json` | **Reject 級**（反クモの巣主張の崩壊） |
| | P4-E | **大規模高密のヘアボール限界・計算時間**: `TPAMI '13-'20`, `Vispubdata`（Stage 2 `65.7 s` solve / `81.7 s` total）、未検証 `masuta.csv` Stage 2 における視認性上限と速度差。 | `pareto_alpha_cap.csv`, `visnotes_goldilocks_masuta_01/report.md` | Moderate（スケーラビリティ説明必要） |
| **5. 論文原稿・整合性・カバレッジ** | P5-A | `pacificvis2027-visnotes-dan/document.tex` と全 6 `figs/*.pdf` が旧 Rev.2/4 のまま未更新（`hub-focus-and-mental-map.pdf` も旧赤柱配色・共通 63 エッジ色対応／対照小窓なし）。 | `document.tex` L1-318 | **投稿不能状態** |
| | P5-B | `OUTLINE.md` L36 の疎データ 100% 垂直保持主張と実測の矛盾。また Phase 3A で優位だった `FixedXY`（TVCG `MVAR=0.8037`）・`Anchored-2.5D`・`masuta.csv` が Rev. 5 ストーリーに未統合。 | `OUTLINE.md:L36`, `visnotes_goldilocks_bench_01/report.md`, `visnotes_goldilocks_masuta_01/report.md` | Major（科学的誠実性・網羅性） |

---

### 1.2 改訂第 5 版の「危うい制約」への見直しと、採択される科学ストーリーへの再定義

改訂第 5 版の失敗は単なる実装バグだけでなく、**評価指標・比較対照・ゲート条件の設計そのものに 3 つの構造的無理** があったことに起因する。改訂第 6 版ではこれを以下の通り是正する：

1. **サイズ非調整 `MVAR` 絶対値追い（Paradox A の元凶）の撤廃 → 「同一可読サイズ帯でのパレート優位＋レジーム適応選択」へ転換**：
   - `Conventional 2.5D` の `Vispubdata` `MVAR=0.5125` や `TVCG` `0.7571` は、面を極小（`0.95 pt` / `1.81 pt`, `Cov=14.8%` / `24.3%`）に潰した結果にすぎない。無調整の `MVAR >= 0.76`（TVCG）や `>= 0.53`（Vispubdata）を単一数値ゲートにすると、**最適化器が「面を縮めるズル（`r_med_pt`・$\theta_{p10}$ 低下）」へ誘導される**。
   - **新方針（Pareto-Honest Framing）**：
     - 動作モードを **(i) Fixed-XY（座標完全保持・Regime III 疎グラフおよび高密俯瞰の基準）**、**(ii) Anchored-2.5D（有界展開 $\tau=0.25$・メンタルマップ重視）**、**(iii) Two-Stage Free + Selective-Oblique（最大可読展開＋選択的斜め柱）** の 3 レジームとして明示的に統合する。
     - Stage 2 の改善判定は、**「Stage 1 比で可読半径 $r_{\mathrm{med}}^{\mathrm{pt}}$ と最小角 $\theta_{p10}$ を劣化させない（維持率 $\ge 95\%$［目標 $\ge 97\%$］・$\theta_{p10}$ 劣化 $\le 2^\circ$ 以内）厳格制約の下で、`MVAR`・`CVR80`・$P_{\mathrm{3D}}$・$X_{\mathrm{2.5D}}$ を改善すること」** を主指標とする。
     - さらに **`Cov` 非依存の補足知覚指標（同倍率拡大時 1:1 可読面率、面積正規化遮蔽密度、および固定 `r_med_pt >= 2.5 pt` 条件での `Conv` 比較）** を併用し、Paradox A を数理的にも視覚的にも完全に解消する。
2. **「H8・O2 急変で自滅する `Unconstrained-Oblique`」の是正 → 真の非ストローマン対照へ**：
   - Rev. 5 の `Unconstrained-Oblique` の `Vispubdata` ラン（`runs/vispubdata_2010_2021_lcc/vispubdata_2010_2021_lcc__unconstrained_oblique__seed0.json`）では、**`global_fallback_gamma` は `null`（未発火）** であった。`VPR=71.9%` に戻って `X_pil` が提案法より低く見えた真因は、**① O2 開始時の `guard_soft` 3,249.8× スパイク（`133.61 → 434,207.41`）が `nit=55` 上限を消費し、`canopy_proj`（`4,058.92 → 11,220.02`, 2.76× 悪化）と `oblique_3d_piercing`（`396.37 → 1,064.54`, 2.69× 悪化）を悪化させたこと、② H8 の `alt_passes=12, local_damp_steps=2, bisection_components=8, bisection_rounds=3` による大量局所復帰** である（同様に `Vispubdata pareto_alpha45` も `global_fallback_gamma: null` だが `local_damp_steps=2, bisection_components=6, bisection_rounds=3` で自由インスタンスが `2,130 → 793`（62.8% 復帰）・`VPR=88.0%` に縮小した）。
   - **新方針**：`Unconstrained-Oblique` には **同じ形状保護（§2.1）と同じ連続 O1→O2→O3・H8 局所化修復（§2.3）** を公平に与え、「クラスタ選択・平行バンドリング・折れ曲がり抑止・傾き制限（$\alpha_{\mathrm{cap}}$）だけを外した純粋対照」にする。これにより、**全データで `VPR ≈ 0%` かつ同等以上の展開をした状態での公正なクモの巣対照（$X_{\mathrm{pil}}$, $\beta_{\mathrm{mean}}$, $\rho_B$）** が成立する。
   - **先行研究との差別化位置づけ**：先行研究ライブラリ所蔵の関連研究（`Evans 2019`, `Oliver 2024/2025`, `Qu 2017/2022`, `Feyer 2024`, `Y. Wang 2026`, `Ware & Franck 1996`）に対し、**「厳密 5 不変条件・層別無交差・垂直柱保存率と斜め傾き上限の二重制御の下で、共有頂点を折れ曲がり最小の平行斜め柱束へ選択展開する 2 段階フレームワーク」** として `document.tex` Related Work で明確に対比する（各論文の図表・数式・正確な引用条件は Phase 6F 執筆前に対応する Markdown／PDF で確認する）。
3. **16 日間で採択インパクトを最大化する 3 段階優先度（P0 / P1 / P2）**：
   - **P0（Must-Ship：これが欠けたら投稿しない）**：
     1. アルゴリズム 4 欠陥修正（形状保護 `w_reg` 強化＋`reg_blend ∈ {0.0, 0.15, 0.30}` 比較＋連続 O1→O2→O3 遷移、H8 局所化＆2 系統全面ロールバック隔離、Regime III 自動 `FixedXY` バイパス＋疎データ 100% 垂直保持、H6 修正＋クラスタ間反交差・`VPR >= 60%` 制御）。
     2. 代表 4 データ＋疎 2 データ＋公開残り 2 データ（計 8 データ）のクリーン多シード本計測（`Public6 n=3–5` / `Scale-1k n=3`、時間予算内調整）＋公平な `Unconstrained` 対照＋アブレーション＋$\alpha_{\mathrm{cap}}$ パレート。
     3. VGTC 正確寸法（1 段 `3.33 in` / 2 段 `7.0 in`）の **出版品質ベクタ PDF 図 6 枚＋`booktabs` 表 2 枚**（Paradox A/B 解消、色覚・知覚刷新、白ハロ、1:1 同倍率インセット、解剖図、ゼロ切り詰め・`symlog` 棒廃止、内部タグ完全ゼロ）。
     4. WebGL 主要バグ・レンダリング修正（`buildZSlicePillars`/`buildTopHubPillars` の斜め座標対応、`hubPillars`/`baseGlyphs` 修正、1-hop Context 柱切断修復、`expand` 初期値統一、絶対層色・青非含有パレット・陰影ポリゴン・円形頂点・新規 `InstancedMesh` 太め斜め柱・`K>25` ガイド枠・PNG 書き出し）。
     5. `OUTLINE.md`・`document.tex`（6.0 ページ厳守）・`scripts/`＋`provenance.json` の完全同期、`make check` 通過、`paper-critical-review` 模擬査読。
   - **P1（High-Impact：Go/No-Go 通過後に実施して採択率を大幅上積み）**：
     1. 実病理データ **`masuta_cleaned`（$k_{\max}=75$）に対する Stage 2 検証**（論文図表・事例・再現パッケージへ含める前に **#9193 §5.2 の出典・公開可否を確認** し、制限がある場合は公開 8 データへ完全限定）。
     2. **1 分補足動画（#9193 §2.1 / §4.2 継承）**: Feyer et al. (2024) が指摘する静的 2.5D の層間追跡負荷を運動視差で補う最強の補強材として、刷新版 WebGL ビューアの操作デモ（斜め柱切替・Z スライス・1-hop Focus）を録画・添付（公式 CFP の容量上限確認後に最終化）。
     3. WebGL 追加 UI（`outline`/`xray`/`cues`/`hubPillars` 露出、3D ホバーツールチップ／頂点・辺ラベル、SVG 出力または高解像度 PNG スナップショット自動化）。
   - **P2（Scope-Out：16 日計画では実施せず Discussion & Limitations へ誠実に集約）**：
     - 統制被験者実験、GPU 並列化による対話速度化、動的時系列ハイパーグラフへの拡張、全公開データでの MILP 双対厳密証明（Phase 2 範囲外）。

---

## 2. アルゴリズム・定式化抜本修正仕様（Layer 4 対策）

対象ファイル：`experiments/selective_oblique_detangler.py`（および必要に応じ `experiments/visnotes_goldilocks_bench_01/` の Stage 1 呼び出しを **破壊せず** 新規実験ランナー `experiments/visnotes_rev6_bench/` からレジーム判定ラッパーとして呼ぶ）。**過去の実験コード・保存結果は上書きしない。**

### 2.1 形状・角度保存と `guard_soft` 急変の完全解消（P4-A）

1. **ARAP／正多角形ブレンドの正しい再設計と重み再均衡**（`selective_oblique_detangler.py:L1589-1627, L1944-1945`, `native/co_unfold_kernel.cpp:L1060-1130`）：
   - 現行：`reg_blend = 0.0` は **Stage 1 形状（`ref_cx, ref_cy`）への回転不変 ARAP のみ** を効かせる設定である。一方、`reg_blend > 0` は **目標面積 `target_area_f` の正 $k$ 角形（`unit_reg_x, unit_reg_y`）への回転不変 Procrustes 適合** へ混ぜる係数であり、**どちらの項も面の向き自体は固定しない**。また現行 `w_reg = 6.0 / 8.0` が `w_sep = 32 / 65`・`w_can = 24 / 26`・`w_pierce = 22 / 32` に圧倒され、面が潰れて角度劣化している。
   - **修正**：
     - まず **`w_reg` を `O1: 24.0 / O2: 32.0`**（現行比 4 倍）、`w_goldi` を **`O1: 5.0 / O2: 6.0`** へ再均衡化し、一方 `w_sep`（`24 / 36`）と `w_guard`（`80 / 120`）の過剰倍率を抑えて、**「面を潰さず平行にスライドして避ける」** 勾配比へ整える。
     - `reg_blend` は正 $k$ 角形引き寄せによって $\theta_{p10}$ を改善し得る反面、Stage 1 面積・配置との乖離で衝突・`guard_soft` 増を生む恐れがあるため、**`0.35–0.50` への盲目固定は行わず、`w_reg` 強化下で `reg_blend ∈ {0.0, 0.15, 0.30}` の短時間比較** により最適値を決定する。
     - `face_area_min` を Stage 1 実測面積にアンカーした **`max(indiv_lb * 1.06, 0.90 * base_area)`**（面積非縮小保証を `0.90×` へ厳格化）、さらに `min_edge_len` も Stage 1 比で下限保護する。
     - **Stage 2 終了後の形状非劣化モニタリング** を `five_invariants` 補助診断に記録（`r_med_pt / r_med_pt_s1`, `theta_p10 / theta_p10_s1`, `X_2D / X_2D_s1`）。
2. **Stage O1 → O2 → 既存 O3 の `face_area_min` 連続ホモトピー遷移**（`L1813-1842, L2962-3078`）：
   - 現行：O2 開始時の不連続ジャンプ（`w_guard: 120 → 320`）に加え、**既存の条件付き Stage O3（`L2962-3078`）でも第 2 の急変（`w_guard: 320 → 1500, w_sep: 65 → 220, w_tilt_hard: 140 → 500, w_can: 26 → 6, w_rigid = 10, med_lb * 1.04`）** が起きている。さらに検証した全ランの `h7_o1`/`h7_o2` が **`nit=55` 上限到達**（未収束）で O2 終了時の `canopy_proj`・`oblique_3d_piercing` が O1 終了時より悪化している。
   - **修正**：
     - **O1 から連続的に面積床を保護**（`0.90 * base_area` 下限＋中央値帯の平滑ペナルティを O1・O2・O3 の 3 段階で `lambda_area = 0.35 → 0.70 → 1.00` と線形昇温）。
     - `w_guard` も `80 → 120 → 180`（O3 での `1500` ジャンプ撤廃）へ滑らかに昇温し、**既に `runs/*/*.json` の `h7_o1`/`h7_o2` に記録されている 15 項エネルギー内訳に加え、O3 前後および H8 後のエネルギー内訳を JSON 出力・CSV 集計** する（スパイクと未収束悪化が解消されたことを数値証明する）。

### 2.2 クラスタ間反交差・`VPR >= 60%` 予算制御・平行束品質改善（P4-D）

1. **グローバル近傍 `P_coh`（クラスタ横断の反交差平行化）**（`L673-736, L933-937`）：
   - 現行：`P_coh` が Louvain サブクラスタ `C_m` 内だけに閉じるため、隣接クラスタの境界で斜め柱が正面衝突して交差爆発する（`Vispubdata X_pil=7,286.25`）。
   - **修正**：
     - `P_coh` の近傍探索を「同一クラスタ内限定」から **「同一クラスタ内（重み `1.0`）＋空間距離 $d_{\mathrm{xy}} \le 3.0\,r_{\mathrm{base}}$ かつ Z 区間重複する異クラスタ境界ペア（重み `0.65`、クラスタ間反発より優先して進行方向を整合、または 2 方向が逆向きになる境界を `collar` で垂直クッション化）」** へ拡張する。
     - **H6 `initialize_terraced_cascade` の欠陥修正（`L1352-1359, L1379, L1417`）**：近接クラスタを直交・反平行方向へ押し分けていた `rep_pen`（`max(0, dot(u, prev_d))`、TPAMI で `[1,0]` と `[-1,0]` を実測）を撤廃・置換し、**隣接クラスタ同士の $\mathbf{d}_m \cdot \mathbf{d}_{m'} < -0.5$ を回避しつつ共通主軸＋微小扇開（Fan Angle $\le 25^\circ$）へ整列** させる。また初期横屈曲項 `0.22 * d_amp * (1 - zeta^2) * d_perp`（`L1379`）を縮小・ゼロ化し、`r_star=0.02` ハードコード（`L1417`）を面別 `r_star[f]` へ置換する。
2. **`VPR >= 60%` 予算制御と角度閾値の単一真実源化**：
   - 現行：`q_max=0.40, q_seg_max=0.46, collar_seg_max=0.50` のため `50.4–54.1%` へ割り込み、`gate_summary.json` も `marseille`/`tvcg` が `0.60` (FAIL)、`tpami`/`vispubdata` が `0.50` (PASS) と不統一だった。さらに垂直判定閾値が計測 `0.5°`（`visnotes_oblique_metrics.py:L64`）vs 描画・ビューア `1.0°`（`viewer_visnotes.js:L368`）と乖離している。
   - **修正**：既定予算を **`q_max=0.32, q_seg_max=0.35, collar_seg_max=0.39`** へ引き締め（`collar_seg_max=0.39` により構造的に `VPR >= 61%` を確保）、`w_vert_base`（`O1: 1.0 → O2: 2.0`）を強化し、**全 4 代表データのゲートを `VPR >= 0.60`（厳格基準 `0.5°`）に統一** する（レンダラ・ビューアの閾値も `0.5°` へ同期）。これにより `Vispubdata` で `X_pil: 7,286 → <= 3,500`・公平な `Unconstrained` 比 `-60%` 以上を目指す。
3. **計算時間の短縮と反復上限の適正決定（P4-E）**：
   - `Vispubdata`（Stage 2 `65.7 s` solve / `81.7 s` total）に対し、`max_canopy_pairs` / `max_pierce_pairs` の活性更新間隔を最適化して **`Vispubdata <= 40 s`** を目指す。ただし **検証済み全ランが既に `nit=55` 上限到達で未収束** であるため、**O1/O2 反復上限を盲目的に `40` へ削減することはしない**。連続バリア化（§2.1）後の収束曲線を見てから O1/O2/O3 反復上限を決定する。

### 2.3 H8 の 2 系統全面ロールバック隔離・局所化と `crossed_faces` バグ修正（P4-B）

- 現行：`selective_oblique_detangler.py:L2673-2690`（`global_fallback_gamma`）に加え、**第 2 の全面ロールバック `global_audit_bisect`/`global_audit_gamma`（`L3116-3150`）** が全頂点鎖へ一様スカラーを適用する。さらに **`Step 2.4(a')`（`L2408-2448`）が `old_v_cnt`/`new_v_cnt` で `med_ok`/`sum_ok` を無視** し、**`crossed_faces`（`L2638-2670`）が `if cand_sc["med_ok"] and cand_sc["sum_ok"]: if cand_sc["ok"]: ... break` により局所違反 1 件でも即 `break` して全面巻き戻しへ落下** するほか、`sum_ok` のソート向き `(a_cur - a_ref)`（`L2651`）も `med_ok` の `(med_lb - a_cur)`（`L2648`）と非対称である。
- **修正**：
  1. **Step 2.4(a') 局所違反解消の修正（`L2408-2448`）**：違反面・違反ペアに直結する自由インスタンスの **面閉包・局所 1-hop 閉包** を `beta in (0.75, 0.50, 0.25, 0.0)` で減衰＋局所鎖射影＋層別 `starrize` し、**`med_ok`/`sum_ok` の非悪化を受理条件へ追加** する。
  2. **Theorem 1 成分別二分探索と `crossed_faces` の修正（`L2565, L2638-2670`）**：`_exp in range(2)` を収束または最大 6 ホップへ拡張し、`crossed_faces` の **`cand_sc["med_ok"] and cand_sc["sum_ok"]` での早期 `break` を撤廃**（局所違反が生じた場合も該当成分の局所二分探索へ接続）かつ `sum_ok`/`med_ok` のソート基準を「面積回復あたり変位損失が最小の順（対称評価）」へ統一する。
  3. **両系統の全面ロールバック隔離**：`global_fallback_gamma`（`L2673-2690`）と **`global_audit_gamma`（`L3116-3150`）** の双方を最悪安全網として隔離し、**発火時は必ず `h8_global_fallback_triggered` / `h8_global_audit_triggered`・発火理由・残存違反件数・対象面 ID を監査ログに明示記録し、全実験ブロックで発火率 `0%` を達成条件とする**。
  4. **小規模データ（`Marseilles`, `TVCG`）のアブレーション逆転対策**：Stage 2 は決定論的であるため、**Stage 1 入力シードをペア化した多シード（`Marseilles`, `TVCG`, `TPAMI '13-'20` で共通 `seed 0,1,2`）** で評価し、各機構の主担当指標（`w/o Parallel Coherence` $\implies X_{\mathrm{pil}}$ 上昇、`w/o Polyline Smoothness` $\implies \beta_{\mathrm{mean}}$ 上昇、`w/o 3D Piercing` $\implies P_{\mathrm{3D}}$ 上昇、`w/o Vertical Sparsity` $\implies \mathrm{VPR}$ 低下）の分離を検証する。

### 2.4 Regime III 疎データ自動バイパス（Stage 1 ＆ Stage 2 双方）（P4-C）

1. **Stage 2 疎データ判定の修正**（`selective_oblique_detangler.py:L830-836`）：
   - 現行：`is_abs_cong = (depth_f >= 3 and occ_f >= 0.25) or (pierce_f >= 1) or (xing_f >= 2.0 * float(k_f))` の **`or (pierce_f >= 1)` 単独条件** が疎データ `dblp_tpami`（$K=4, P_{\mathrm{3D}}=4$）を誤発火させている。
   - **修正**：大域的な密集前提ゲートを先に置く：
     - **Graph-Level Sparse Gate**: `K <= 4` かつ `global_MVAR_s1 >= 0.90`（または `|F_hot_strict| / |E_face| < 0.05` かつ `mean_depth < 2.2`）のとき、**無条件に `skipped_sparse=True`（100% 垂直保持）**。
     - **Per-Face Gate**: `is_abs_cong = (depth_f >= 3 and occ_f >= 0.25) or (pierce_f >= 2 and depth_f >= 2) or (xing_f >= 2.0 * float(k_f) and occ_f >= 0.20)` とし、単発の孤立貫通 1 件で斜め展開しないようにする。
2. **Stage 1（全体パイプライン）の Regime III 自動 `FixedXY` 選択**：
   - `dblp_tpami`（`K_ref=3, MVAR_conv=0.9937`）や `dblp_tor`（`K_ref=3, MVAR_conv=0.9949`）では、自由 XY 展開は本質的に有害（`K=3 -> 4`, `MVAR=0.994 -> 0.739`）である。
   - 提案パイプラインの入口に **3 重幾何下界＆初期密集診断ゲート（Regime III: `K_ref <= 5` かつ `MVAR_init >= 0.92` かつ `r_med_pt_init` 非崩壊かつ `|C_0|/|E_face| < 0.50` 等）** を組み込み、**Regime III では自動的に `FixedXY`（Stage 1 座標保持 Z 最適化）＋ Stage 2 スキップ（`VPR=100%`）へルーティング** する。同時に **`DBLP-THMS+`（`K_ref=17`）や `DBLP-TVCG`（`K_ref=10`）などの非疎データに誤発火しないこと** を単体テストで明示検証する。

---

## 3. 静的レンダリング・論文ビジュアル抜本刷新仕様（Layers 1 & 2 対策）

**根本原則**：巨大 PNG に小文字を載せる方式を完全に廃止し、**IEEE PacificVis VGTC の最終実寸（1 段幅 `3.33 in` / 2 段全幅 `7.00 in`）でそのまま `figsize` を定義してベクタ PDF（`figs/*.pdf`）を直接出力する**（ラスター確認用に同一レイアウトの 300 dpi PNG も併出）。**すべての文字を最終紙面サイズで `6.5–8.5 pt` に固定** し、縮小潰れを物理的にゼロ化する。

### 3.1 知覚デザイン・配色システムの刷新（Layers 2-A〜2-D 解消）

1. **「紺泥濘化」と同系色衝突の根絶（色相の厳密役割分離）**：
   - **ポリゴン面（青系非含有の CVD 配慮・固定層パレット）**：`LAYER_MULTI_CMAP` の中層青・藍（`#2563eb`, `#6366f1`）が斜め柱スチールブルーと衝突していたため、**ポリゴンは「Soft Sage `#4f8f7d` → Olive Sand `#a3a86b` → Warm Sand `#d4a25e` → Soft Apricot/Terracotta `#c97b5d`」の青非含有 4 段階（白寄り透過＋細く澄んだ中明度輪郭 `dark=0.58–0.70`, `b_lw=0.35–0.65`, 塗り不透明度 `0.22–0.38`, 純白背景）** へ統一し、色覚多様性（deuteranopia/protanopia）シミュレータでも柱との識別性を検証する。
   - **重要**：**青・ロイヤルブルー／ティールブルー（`#1d4ed8` / `#0284c7`）は「斜め共有柱」専用色として予約** し、**垂直共有柱はニュートラルライト〜ミッドスレート（`#64748b`, α=0.22–0.38）** に抑える。これで面と柱の色相が完全に直交分離される！
   - **白ハロ（White Casing Halo）の必須導入**：すべての斜め柱およびフォーカス強調柱の下層に **`linewidth + 0.8–1.2 pt`, `color="#ffffff"`, `alpha=0.72–0.85`** の白ハロ線分を描き、密集ポリゴン輪郭を横切っても視線追跡（T2）が絶対に途切れないようにする。大規模高密時でも `obq_lw >= 0.75 pt`（紙面実寸）、`obq_alpha >= 0.55` を下限とする（現行 `0.48 / 0.36` 廃止）。
   - **2D 上面図の配色分離**：2D 上面図には Z 層色パレットを流用せず、**モノクローム・スレートまたは密度／面次数に応じたニュートラル色** を用い、**同一層内ポリゴン同士を見分ける図（スライス／解剖図）では Okabe–Ito / 離散パレットで層内個別面を色分離** する。
2. **Paradox B の完全解消（グローバル色スケール固定＋核心領域タイトズーム）**：
   - `layer_multi_depth_style` のスライス内 0..1 再正規化を廃止し、**常にデータセット全体の絶対層高 `t = layer / (K - 1)` で着色** する（`L0–L4` が常に最下層のカラーマップ色で統一され、凡例と 100% 一致する！）。Z スライス内での局所的な前後層差は **色相ではなく不透明度・輪郭太さ・層番号タグ（`L0`, `L1`, `L2`, `L3`, `L4`）** で示す。
   - `compute_shared_oblique_25d_limits` に **`xy_bbox` クロップ（密集クラスタコアのタイト拡大）** を導入し、余白が 40–70% 出る死んだ空白を **`<= 12%`** へ圧縮する。行共有 `ylim` による矮小化をやめ、各パネルの物理高さに応じた適切な `gridspec` `height_ratios` を与える。
3. **頂点カーディナリティ・層構造の復活**：
   - `len(face_records) > 400` での頂点ドット強制消去を廃止し、密度適応マイクロドット（`s=0.6–2.0 pt`, 所属層接点は白縁付き極小円）を残す。
   - **角丸フィレット `frac`** を大規模時は `0.06–0.08` へ抑えて元頂点の位置・多角形辺数が直感的に読めるようにし、インセット拡大では **真の頂点マーカー＋共有エッジ／頂点強調** を描画する。
   - 各層（または `K > 12` では 5 層おき＋スライス境界層）に **薄半透明の層平面スラブ（glass plane）と角ラベル `L0, L5, ...`** を描き、高さを一目で把握可能にする。
4. **出版品質タイポグラフィ＆チャート倫理**：
   - **多重枠・10 指標サブタイトル・内部タグを完全撤去**。各パネルのラベルは `(a) Conventional 2.5D` など最小限にし、指標は整理された本文表または簡潔な 1–2 個のキー数値コールアウト（例：`P_3D: 616 → 262`）のみとする。
   - **棒グラフはゼロ起点厳守・`symlog` 棒グラフ全面禁止**（非ゼロ切り詰め `barh` および `render_oblique_visuals.py:L1152-1153, L1217-1218` の `symlog` 棒グラフを廃止）。桁差の大きい `P_3D`/`X_pil` は **対数軸ドットプロット／ロリポップ**、差分強調は **ゼロ基準 Δ ドットプロット／ダンベル／スロープチャート** を採用する。
   - **二重 Y 軸 `twinx` 全面廃止** → 上下 2 段スモールマルチプルまたは **2D パレート散布図（横軸 `VPR` または `X_pil`、縦軸 `MVAR` または `P_3D`、点色/形状が $\alpha_{\mathrm{cap}}$）** へ刷新する。
   - **複数シード集計表示**：単一シード `seed-0` ではなく、定量図には **全シードの個別点＋中央値／IQR（または mean ± std エラーバー）** を描く。代表ビジュアルパネルは「中央値 `MVAR` に最も近いシード」を客観ルールで選定しキャプションへ明記する。
   - **`Unconstrained` 破綻隠蔽の廃止**：`Selective Oblique` と **完全同一カメラ・同一固定軸枠 `[0,1]^2`** で描画し、枠外逸脱箇所にはクリップ境界の赤／橙矢印コールアウト（`OOB: ρ_B=2.36`）を添えて破綻を隠さず可視化する。

### 3.2 IEEE PacificVis 2027 VisNotes 最終 6 ページ図表プラン（意味的番号なし命名）

すべての図を `pacificvis2027-visnotes-dan/scripts/` から自動生成し、**`figs/` にベクタ PDF（実寸固定）として出力** する：

| 出力ファイル（Semantic 名） | 紙面幅・高さ | 役割（解消する問題） |
| --- | :---: | --- |
| `figs/teaser-vertical-to-oblique-unfolding.pdf` | `7.00 × 2.35 in` | **Teaser**：`DBLP-TPAMI '13-'20`（または改善後最も劇的な代表データ）の `Conv 2.5D` → `Stage 1 Vertical` → `Stage 2 Selective Oblique` **＋右端に密集煙突 1:1 拡大インセット＆1 本の共有ハブ頂点追跡（T2）ハイライト**。パラドックス A を表紙 1 秒で完全解消。 |
| `figs/method-two-stage-oblique-pipeline.pdf` | `7.00 × 2.15 in` | **非複製幾何解剖図**：4〜5 個の玩具多角形を使い、(a) 同層無損失共有＆垂直煙突ロック、(b) 密集スコア＆二重予算クラスタ、(c) 空地テラス展開＆平行斜め柱バンドル（白ハロ解剖）、(d) Strict/Boundary 3D 貫通回避と頂点鎖閉包射影を一目で図解。 |
| `figs/visual-comparison-inset-and-slice.pdf` | `7.00 × 4.20 in` | **代表比較＋1:1 同倍率インセット＋タイト Z スライス**（Paradox A & B 決着）：(上) `Vispubdata` / `TVCG` の全体＋**同一倍率 1:1 拡大窓**（Conv の `0.95–1.81 pt` ドット潰れ vs Stage 2 の読めるポリゴンを直接対比！）、(下) 最密 5 層 `L0–L4` **絶対層色＋タイト XY クロップ＋薄ガラス層スラブ＋ドメイン注釈コールアウト**。 |
| `figs/anti-cobweb-and-pareto.pdf` | `7.00 × 2.55 in` | **対公平 `Unconstrained` クモの巣対比（同一固定枠）＋`twinx` 廃止 2D パレート曲線**：(左) `TPAMI '13-'20` の `Selective Oblique` vs `Unconstrained`（同一枠・`VPR ≈ 0%`・白ハロ付き）、(右) $\alpha_{\mathrm{cap}}$ の 2D パレートフロンティア（横 `VPR` または `X_pil`、縦 `MVAR` / `P_3D`、全シード中央値）。 |
| `figs/ablation-delta-and-metrics.pdf` | `3.33 × 2.80 in`（または `7.00 × 2.10 in`） | **ゼロ基準アブレーション Δ ダンベル／ドットプロット**（非ゼロ切り詰め `barh` 廃止・多シードエラーバー付き）で 6 機構すべての役割（逆転ゼロ）を明快提示。 |
| `figs/hub-focus-and-mental-map.pdf` | `7.00 × 2.30 in` | **WebGL 刷新後 1-hop 事例＆メンタルマップ検証**：新配色（旧赤柱廃止・スレート垂直＋スチールブルー斜め柱・太め陰影シリンダ）、`V103 → V48` 共通 63 エッジの色対応表示＋独立再彩色との対照小窓。 |
| `tables/benchmark-oblique-colayout-summary.tex` | 2 段 `booktabs` | **公開 8 データ＋（P1）`masuta_cleaned` 総合比較**：`Conv 2.5D`, `FixedXY`, `Anchored-2.5D`, `Stage 1 Vertical`, `Stage 2 Selective Oblique`, `Unconstrained Oblique` を多シード mean±std（または中央値/IQR）＋2 層公平＋Regime III 自動バイパス表記で統一提示（**`scripts/` 自動生成・手編集ゼロ**）。 |
| `tables/runtime-and-energy-audit.tex` | 1 段 `booktabs` | Stage 1 / Stage 2 計算時間内訳・H8 局所修復率（全面ロールバック 0% 証明）・`guard_soft` 推移・`Fixed` vs `Legacy` 評価差分監査サマリ。 |

*(注：旧 `safe-xy-repair.pdf` / `density-regime-gallery.pdf` / `viewpoint-four-dir-ablation.pdf` は Rev. 2/4 遺産であるため、Rev. 6 の `document.tex` 全面更新時に上記新図セットへ置換・整理する。**6.0 ページ垂直予算**：2 段幅換算の浮動図表計約 `40.3 col-in` 程度に収め、本文・表・参考文献 `24–26 本`（現有 `reference.bib` 33 本から精選）込みで総量 `<= 109 col-in`・余白 `0.05–0.10 p` を残す。生成スクリプトは意味的番号なしの `scripts/` 構成：`fetch_rev6_results.py`, `plot_teaser_unfolding.py`, `plot_method_anatomy.py`, `plot_inset_and_zslice_comparison.py`, `plot_anticobweb_and_pareto.py`, `plot_ablation_delta.py`, `generate_oblique_tables.py`。)*

---

## 4. WebGL 3D ビューア抜本修正仕様（Layer 3 対策）

対象ファイル：`viewer_visnotes.js`、`viewer_visnotes.html`（および検証用コピー。`index.html` や原本表示 JSON は上書きしない）。

| 優先 | 対象箇所 | 現状の不具合 | 修正仕様 | 検証方法 |
| :---: | --- | --- | --- | --- |
| **P0** | `viewer_visnotes.js:L2793` (`buildZSlicePillars`) / `L2832` (`buildTopHubPillars`) / `L1567-1569` (`baseGlyphs`) / `L3154-3158` (`hubPillars`) | `this.xy(node)` 垂直固定で `layer_node_coords` を無視。`baseGlyphs` は `renderCoords` 存在時に `edge.level` を無視。`state.hubPillars` は `state.pillars !== false` に遮蔽され不発。 | `this.xyAtHeight(node, h)` 補間分割へ統一、`baseGlyphs` で `edge.level` を常時参照、`hubPillars` トグル優先順位を独立化。 | 斜め柱入り JSON で接点座標誤差 `<= 1e-6`、各トグルの独立動作を目視確認。 |
| **P0** | `viewer_visnotes.js:L3309` (`prepare` 内の 1-hop 呼び出し) | `sharedVertexSet` を `excludeSet` で渡すため Context 層区間の共有柱が切断される。 | `excludeSet` を渡す代わりに **Focus 区間（高さ範囲 `[h_lo, h_hi]`）単位の重複除外** に変更し、Context 層を跨ぐ共有頂点の柱が途切れず減光表示されるようにする。 | `V103` 等で共有頂点の全所属層区間が連続していることを確認。 |
| **P0** | `viewer_visnotes.js:L2115, L2121, L2224, L2234, L2256, L2278, L2728-2733` (`LineSegments` / `makeLine` 系) | `THREE.LineSegments`（Windows ANGLE WebGL2 で `1px` クランプ・無陰影・方位ソートなし）。※現行 `buildObliqueCylinderSegments`（`L2570-2621`）は個別 `THREE.Mesh` であり **`InstancedMesh` 未実装**（既設は `nodeSphereMesh` `L3324-3358` のみ）。 | オフライン同梱可能な **太さ制御付きシリンダの `InstancedMesh` + `CylinderGeometry` 新規実装** へ置換し、白ハロ／深度テスト／透明度ソートを有効化する（背景極細グリッドのみ `LineSegments` 可）。 | ブラウザ実機（ANGLE WebGL2）で斜め柱の太さ差異・陰影・重なり順・フレームレートを確認。 |
| **P0** | `viewer_visnotes.html:L473-474` vs `document.tex:L185` | `expand` 初期値齟齬（HTML `1.0` vs 原稿 `2.0x`）。 | **単一真実源へ統一**（既定値 `1.0` に揃えて原稿を `default 1.0x, adjustable up to 2.5x` へ直すか、`2.0` が視認性最良なら HTML 既定も `2.0` へ同期——Phase 6C 実機撮影で視認性が良い方を採用）。 | HTML DOM 値と原稿記述の一致を自動検査。 |
| **P0** | `viewer_visnotes.js:L278, L324, L367-368, L390-397, L417-425, L1200-1213, L1599-1613, L2065, L2127, L2141, L2211` | `makeMesh`・`baseGlyphs` 輪郭・`plinthMat` が `MeshBasicMaterial`、`levelPoints`・`dispGhost` が正方形 `PointsMaterial`。さらに **WebGL 版 Paradox B（`layerColorNormalizedT` `L417-425` の `sliceBounds` 再正規化）・青藍衝突（`L390-397`）・旧赤/黄柱（`L278`/`L324`）・`FILLET_RATIO=0.14`（`L367`）・`OBLIQUE_TILT_THRESHOLD_DEG=1.0`（`L368`）**。 | `MeshStandardMaterial`（低光沢）＋`InstancedMesh` 円形頂点へ移行し、静的図と **完全同一の青非含有 CVD パレット・絶対層色（再正規化廃止）・`0.5°` 閾値・`0.06–0.08` フィレット** へ同期。 | 実機レンダリングで陰影・円形頂点・凡例一致・色相直交分離を確認。 |
| **P0** | `viewer_visnotes.js:L2303-2309` | `K > 25` で全幅層枠が全面消失。 | `K > 25` でも **10 層間隔の極薄基準スラブ＋上下端枠＋現在スライス境界枠＋層番号スプライト** を残し、空間的な層高さ感覚を失わせない。 | `TPAMI '13-'20`（K=30）・`Vispubdata`（K=43）で目視確認。 |
| **P1** | `viewer_visnotes.html:L429-446` & 出力・注釈 | `outline`, `xray`, `cues`, `hubPillars` が UI 未露出。3D 頂点・辺ラベル、ホバーツールチップ、PNG/SVG 書き出し不在。 | ① `outline` / `cues` / `hubPillars` トグルチップをサイドバーへ整理追加（`xray` は不要なら整理）、② Raycaster ホバーツールチップ（頂点 ID・次数・所属層数・最大傾き角・辺構成頂点）、③ **高解像度 PNG 書き出しボタン**（`preserveDrawingBuffer: true` は既設 `L1775`！）を追加し、論文図撮影を自動化。 | UI 操作・ホバー表示・PNG 書き出しファイルを検証。 |

---

## 5. 評価実験設計・再定義 Go/No-Go ゲート・原稿統合計画（Layer 5 対策）

### 5.1 決定版実験体系（新規実験 ID：`visnotes_rev6_bench_01`）

過去の全実験出力を参照専用に保持し、新規ディレクトリ `experiments/visnotes_rev6_bench_01/` および `results/experiments/visnotes_rev6_bench_01/` で **単一スレッド BLAS・`git_dirty=false`・固定単位キャンバス投影・独立 3D 監査違反 0** で実行する。

1. **比較対象（6 手法体系・Phase 3A 資産を完全統合）**：
   - `Conventional 2.5D`（Qu 2017 §6 相当 `Greedy-FirstFit`、入力固定 XY）
   - `Proposed-FixedXY`（Phase 3A 検証済み：座標完全保持＋4 方位・傘・適応 Z 最適化、Regime III 自動選択先）
   - `Proposed Anchored-2.5D (tau=0.25)`（Phase 3A 検証済み：有界展開＋メンタルマップ重視）
   - `Proposed-Vertical (Stage 1)`（Rev. 4 決定版：`Free-2.5D` 垂直柱のみ；Regime III は自動 `FixedXY`）
   - `Proposed-SelectiveOblique (Stage 1+2, Rev. 6)`（**主力**：形状保護＋連続 O1→O2→O3＋クラスタ横断 `P_coh`＋H6 扇形整列＋局所 H8＋疎バイパス）
   - `Unconstrained-Oblique (Rev. 6 Fair Control)`（**同一の形状保護・同一の局所 H8** を付与し、クラスタ選択・平行化・直線性・傾き上限・垂直疎性のみ外した真の非ストローマン対照）
2. **対象データセットとシード予算（ペア比較明示）**：
   - Stage 2 は決定論的であり、分散は **Stage 1 入力シード** に由来する。そのため Stage 1（`visnotes_goldilocks_bench_01` / `masuta_01` の参照専用成果物）と Stage 2 は **同一シード集合（共通 `0,1,2`）でペア実行** し、`provenance.json` に Stage 1 / Stage 2 双方のコミット SHA を記録する。
   - **主 4 データ（代表ビジュアル＆アブレーション＆パレート）**：`Marseilles '13`、`DBLP-TVCG '15-'17`、`DBLP-TPAMI '13-'20`、`Vispubdata '10-'21 LCC`（各 **`n=3` シード** `0,1,2`；Public6 時間余裕あれば `n=5`）。
   - **疎データ 2 件（Regime III 自動バイパス実証）**：`DBLP-TPAMI '13-'15`、`DBLP-TOR '13-'20`（`n=3`）。
   - **残余公開 2 件（公開 8 件全網羅）**：`DBLP-THMS+ '13-'23`、`DBLP-TVCG '13-'20 Primal`（`n=3`）。
   - **（P1）実ドメイン病理データ**：`masuta_cleaned`（`|V|=454, |F|=159, k_max=75, K=40`, `n=3`）に対する Stage 2 検証。
   - **Stage 2 単一除去アブレーション（7 構成 × `n=3`）**：`Marseilles '13`, `DBLP-TVCG '15-'17`, `DBLP-TPAMI '13-'20`（逆転ゼロ検証）。
   - **$\alpha_{\mathrm{cap}}$ パレート感度（$\{0^\circ, 15^\circ, 25^\circ, 35^\circ, 45^\circ\}$ × `n=3`）**：代表 4 データ（両系統全面ロールバック発火 0% 検証）。
3. **計測ログ追加（科学透明性）**：
   - `h7_o1`/`h7_o2` の 15 項エネルギー内訳は既存 JSON に記録済み。これに加えて **O3 前後および H8 後の 15 項エネルギー内訳と CSV 集計** を追加する（特に `guard_soft` の最大値・倍率推移と `nit` 到達状況）。
   - `h8_global_fallback_triggered`（`bool`）、**`h8_global_audit_triggered`（`bool`）**、`h8_global_audit_gamma`、`h8_local_damp_count`、`h8_bisect_components`、および形状維持率 `r_med_pt / r_med_pt_s1`・`theta_p10 / theta_p10_s1`・`X_2D / X_2D_s1`。

### 5.2 再定義 Go/No-Go ゲート（科学的誠実性ベース・2026-12-22 判定）

Rev. 5 の「サイズ非調整 `MVAR` 絶対値ゲート」を廃止し、**すべてのゲートが最適化目標・論文主張と 1 対 1 整合する健全ゲート** へ改訂する：

1. **ゲート 1（ハード不変条件＋疎バイパス＋H8 局所性）**：
   - 全ランで 5 原則 0 違反、同層重なり `0`、自己交差 `0`、$\alpha_{\max} \le 35.0^\circ$、$\rho_B \le 1.12$。
   - **$\mathrm{VPR} \ge 60\%$**（全 4 代表データ・全シード、厳格閾値 `0.5°` で統一）。
   - **Regime III 疎データ 2 件（`dblp_tpami`, `dblp_tor`）で `skipped_sparse=True`・`VPR=100.0%`・`FixedXY` 自動選択により Conv 比 `K` 維持（$K=3$）・`MVAR >= 0.99`**（かつ `THMS+`/`TVCG` で誤発火しないこと）。
   - **`h8_global_fallback_triggered = False` かつ `h8_global_audit_triggered = False`（両系統発火率 `0%`）**（`pareto` 全 5 角度・アブレーション全 7 構成・主力全件）。
   - **`guard_soft` スパイク抑制**：O1→O2→O3 遷移における `guard_soft` 増加倍率 **`<= 5.0×`**（592–3,250× の急変完全解消）。
2. **ゲート 2（形状非劣化＋Stage 1 垂直天井の打破）**：
   - 全 4 代表データで Stage 1 比 **`r_med_pt >= 0.95 × s1`**（現行 `0.84–0.85×` を解消！）、**`theta_p10 >= s1 - 2.0°`**（現行 `-11.1°` / `-4.2°` の崩れを解消！）。
   - 全 4 代表データで Stage 1 比 **`MVAR +0.025` 以上**・**`CVR80` 改善**・**`$P_{\mathrm{3D}}$` `-40%` 以上削減**・**`$X_{\mathrm{2.5D}}$` `-12%` 以上削減**。
   - `TVCG`, `TPAMI '13-'20`, `Vispubdata` で `Conv 2.5D` 比 **$P_{\mathrm{3D}}$ を下回り** つつ、可読サイズ（`TVCG r >= 2.7 pt`, `Vispubdata r >= 2.2 pt`）で `Conv` の極小潰れを圧倒。
3. **ゲート 3（対公平 `Unconstrained-Oblique` のクモの巣抑止＆アブレーション整合）**：
   - 全 4 代表データで `Unconstrained` が **`VPR <= 15%`**（H8 自滅ゼロ）を満たす公正比較の下、`Selective Oblique` が **$X_{\mathrm{pil,2.5D}}$ `-60%` 以上削減**・**$\beta_{\mathrm{mean}}$ `-70%` 以上削減**・**$\rho_B$ 低位維持**（かつ `Vispubdata` でも `Unconstrained` を `X_pil`・`MVAR` 双方で明確に抑止）。
   - `ablation_stage2` 多シード平均で、少なくとも `TPAMI '13-'20` と `TVCG` において主要 4 項（`Terraced Init`, `Parallel Coherence`, `Polyline Smoothness`, `3D Piercing`）の除去がそれぞれの主担当指標を明確に悪化させる（逆転ゼロまたは機構説明可能）。
4. **ゲート 4（実寸 `7.0 in` 印刷＆WebGL 実機ビジュアル肉眼判定）**：
   - 新生成 `figs/*.pdf`（300 dpi ラスタ確認）で、① Paradox A/B 完全解消、② 最小文字 `>= 6.5 pt`・白ハロ付き斜め柱・紺泥濘ゼロ・死んだ空白 `<= 12%`、③ 内部タグゼロ、④ ゼロ起点チャート・`twinx` ゼロ、⑤ WebGL 実機で斜め柱太線・陰影・1-hop 連続柱・`K>25` 枠維持を確認。
   - **Go/No-Go 不通過時の戦略切替先（#9193 §4.2 継承）**：12/22 時点でゲート 1–4 の根本未達により PacificVis 2027 VisNotes への強行投稿を見送る場合は、**EuroVis 2027 Short Papers**（例年 2 月中旬締切・2026 年実績 2/18 AoE）または **IEEE VIS 2027 Short Papers**（例年 4 月末締切・2026 年実績 4/30 AoE）へ戦略的に切り替える。

### 5.3 原稿・`OUTLINE.md`・`scripts/` 完全整合仕様（`pacificvis2027-visnotes-dan`）

- **`OUTLINE.md` 改訂ポイント**（`japanese-outline` 4 点監査必須）：
  - Abstract L11：`（第2段階の最終定量値は本計測後に確定）。` を決定版多シード実測値（主要指標 ≤ 4 個）へ置換。
  - L36：Stage 1 ＆ Stage 2 双方の Regime III 自動 `FixedXY` バイパスを正確に記述。
  - L40：`14%` 凸安全角丸フィレット・旧ディープスチールブルー斜め柱・`"ソフト多色パレット"` 記述を Rev. 6 新パレット・`6–8%` フィレット・白ハロへ同期。
  - `FixedXY` / `Anchored-2.5D` / `Free + Selective Oblique` の 3 レジーム設計指針（Discussion `[5-1]`）および（P1）`masuta_cleaned` 検証位置づけを追加。
  - Semantic Float 名を §3.2 の 6 図＋2 表へ完全同期。
- **`document.tex` 全面書き換え（6.0 ページ厳守・1 行 1 文ルール）**：
  - `AGENTS.md` / `scientific-writing.md` / `latex-and-vgtc.md` 完全準拠：Title Case、`\Cref`/`\cref`/`~`、中黒ダッシュ `---` 禁止、AI バズワードゼロ、内部タグゼロ、`\includegraphics[alt={...}]` 全件、`booktabs`、`\shortauthor{...}`、匿名化維持。
  - `expand` 初期値記述（L185）を `viewer_visnotes.html` と完全一致させる。
  - 全図・全表は `pacificvis2027-visnotes-dan/scripts/` の Python スクリプトが `results/experiments/visnotes_rev6_bench_01/` と `data/provenance.json` から自動生成（手編集ゼロ）。

---

## 6. 16 日間実行スケジュール（2026-12-19 → 2027-01-04 AoE）

| 日程 | フェーズ | 主要タスク（優先度） | 完了ゲート |
| --- | --- | --- | --- |
| **12/19（Day 0）** | **Phase 6-0：改訂第 6 版計画承認** | 本計画書確定（ユーザー承認）・既存作業ツリーと `git status` の確認。 | 計画合意、5 層全項目カバー確認。 |
| **12/20–12/21（Day 1–2）** | **Phase 6A：アルゴリズム 4 欠陥修復＆診断検証（P0）** | ブランチ `feat/visnotes-rev6-quality-and-impact` 作成。① `w_reg` 強化＋`reg_blend ∈ {0.0, 0.15, 0.30}` 短時間比較＋O1→O2→O3 連続化（O3/H8 エネルギーログ追加）、② H6 `rep_pen` 撤廃・横屈曲抑制・`r_star[f]` 化＋クラスタ横断 `P_coh`＋`q_max=0.32, q_seg_max=0.35, collar_seg_max=0.39`（`VPR>=60%`, 閾値 `0.5°` 統一）、③ H8 両系統ロールバック隔離（`global_fallback_gamma`・`global_audit_gamma`）＋`Step 2.4(a')`/`crossed_faces` バグ修正、④ Regime III 疎ゲート（`THMS+`/`TVCG` 非誤爆検証付き）、⑤ 公平な `Unconstrained` 実装、⑥ 単体テスト＋`seed-0` 4+2 データ短時間試行。 | 全単体テスト PASS、`guard_soft` 倍率 `<= 5×`、両系統ロールバック `0%`、`dblp_tpami`/`dblp_tor` `VPR=100%`・`K=3`、形状維持率 `>= 0.95×`。 |
| **12/22（Day 3）** | **Phase 6B：新ビジュアル試作＆Go/No-Go 中間判定（P0）** | VGTC 実寸（`7.0 in` / `3.33 in`）ベクタレンダラ試作（新色相分離パレット・白ハロ・絶対層色 Z スライス・タイトクロップ・1:1 同倍率インセット・ゼロ起点 Δ 図・解剖図）。代表 4 データで **§5.2 ゲート 1–4 判定**＋esa 中間報告投稿（添付画像目視確認）。 | ゲート 1–4 全 PASS（未達項目は当日〜12/23 午前に集中調整）。 |
| **12/23–12/24（Day 4–5）** | **Phase 6C：WebGL ビューア修正＆実機検証（P0＋P1）** | `buildZSlicePillars`/`buildTopHubPillars` 斜め追従、1-hop Context 柱切断修復、太さ・陰影付き斜め柱（ANGLE WebGL2 対応）、ポリゴン陰影＆円形頂点、`K>25` 基準スラブ、`expand` 統一、（P1）UI チップ露出・ホバーツールチップ・PNG 書き出し。実機撮影して `hub-focus-and-mental-map.pdf` 素材および（P1）1 分補足動画の録画を取得。 | 斜め柱追従誤差 `<= 1e-6`、1-hop 連続柱・太さ・陰影・`K>25` 枠・PNG 書き出しをブラウザ実機で目視 PASS。 |
| **12/25–12/26（Day 6–7）** | **Phase 6D：決定版多シード本計測（`git_dirty=false`）（P0＋P1）** | クリーンコミット・単一スレッド BLAS で ① 公開 8 データ × 6 手法（`n=3`, 疎 2 件含む）、② アブレーション 7 構成 × 3 データ（`n=3`）、③ $\alpha_{\mathrm{cap}}$ パレート 5 点 × 4 データ（`n=3`）、④（P1）`masuta_cleaned` Stage 2（`n=3`）を実行・全件独立 3D 監査・SHA-256 記録。esa 決定版報告投稿。 | 全件 `verified=true`・5 原則違反 `0`・両系統全面ロールバック `0%`・esa URL 記録。 |
| **12/27–12/28（Day 8–9）** | **Phase 6E：`scripts/` による論文図表完全自動生成（P0）** | `pacificvis2027-visnotes-dan/scripts/` から §3.2 の全 6 図（ベクタ PDF）＋2 表（`booktabs` `.tex`）＋`data/provenance.json` を自動生成し、300 dpi ラスタで全枚直接目視検品（文字 `>= 6.5 pt`・白ハロ・見切れゼロ・内部タグゼロ）。 | 全図表意味的命名・来歴完全一致・実寸印刷可読性 PASS。 |
| **12/29–01/01（Day 10–13）** | **Phase 6F：`OUTLINE.md` 更新 ＆ `document.tex` 全面執筆（P0）** | `OUTLINE.md` を決定版実測値で同期（4 点監査）、`document.tex` を 1 行 1 文ルールで全面改稿（最大 6.0 ページ厳守）、`make check`（`make lint` + Docker `texlive/texlive:latest` `-Werror`）を各節ごとに通す。 | `make check` エラー 0・警告 0・6.0 ページぴったり以内。 |
| **01/02（Day 14）** | **Phase 6G：模擬査読・全数値／図表突合・修正（P0）** | `paper-critical-review` スキルによる厳格模擬査読、CSV⇄`tables/*.tex`⇄本文⇄図の 100% 数値突合、**公式 CFP（`https://pacificvis2027.github.io/contribute/short-papers/`）の single/double-blind 規定・補足動画容量上限の直接確認（#9193 §5.3）**、匿名化・PDF フォント・`alt={...}` 監査、必要修正の反映と最終 `make check`。 | 受理ブロッカー 0。 |
| **01/03（Day 15）** | **Phase 6H：最終投稿（余裕 24 時間前完了）** | PCS へ最終 PDF 投稿・ダウンロード PDF 目視点検。 | 投稿完了確認。 |
| **01/04（Day 16）** | **緊急予備バッファ（締切 23:59 AoE）** | 万一の差し替え・体裁微修正用。 | 締切厳守完了。 |

---

## 7. リスク管理・フォールバック方針

1. **計算予算リスク（12/25–26 本計測が長引く場合）**：
   - 公開 8 データ × `n=3` でも `Vispubdata` Stage 2 が `40 s` なら 24 ランで約 16 分、Stage 1 は検証済み出力を参照専用再利用（再最適化ゼロ・**Stage 1 / Stage 2 双方のコミット SHA-256 を `provenance.json` にペア記録**）すれば、Stage 2 本計測・アブレーション・パレート・`masuta` を単一スレッドで **実測見込み約 65–80 分（安全枠 2–3 時間以内）** に完結できる。万一長引く場合は `n=3` を優先し、Public6 残余シード追加（`n=5`）は時間余裕時のみ実施する。
2. **形状保護強化で `MVAR` ゲインが縮む場合**：
   - 絶対に `r_med_pt` や $\theta_{p10}$ を再び犠牲にしない。代わりに **① クラスタごとの許容シフト $\tau_{\mathrm{layer}}$ 微調整（`0.22 -> 0.25`）と $\alpha_{\mathrm{soft}}$（`22° -> 26°`）、② Stage O1 の `w_can`/`w_stag` を維持したまま `w_reg` の重みと `reg_blend ∈ {0.0, 0.15, 0.30}`（`0.0`＝純回転不変 ARAP、`>0`＝目標面積正 $k$ 角形 Procrustes）のバランスを微調整する** ことで、面積・角度を保ったまま並行スライドを最大化する。
3. **12/23 時点で WebGL 厚線シェーダが複雑すぎる場合**：
   - `THREE.Line2`/`LineMaterial` の新規外部依存は避け（オフライン原則遵守）、既に Focus 頂点 `nodeSphereMesh`（`L3324-3358`）で実績のある `THREE.InstancedMesh` パターンを用いて、**新規に `InstancedMesh` + `CylinderGeometry` で全斜め柱＆主要ハブ柱をインスタンス化実装する**（現行 `buildObliqueCylinderSegments` `L2570-2621` は個別 `THREE.Mesh` 生成であり `InstancedMesh` 未実装。`Vispubdata` 規模での半透明ソートとフレームレートを実機検証必須）。
4. **6.0 ページ超過リスク**：
   - VisNotes は参考文献込み厳格 6.0 ページ。§3.2 の 6 図を **最大 5–6 図（`ablation` を 1 段幅 `3.33 in` 化、`method` 高さを `1.95 in` へ圧縮、浮動図表計約 `40.3 col-in` 以内）** に設計し、参考文献は現有 `reference.bib` 33 本から精選 **24–26 本** に絞って余裕 `0.05–0.10 p` を残す。

---

## 8. 本改訂時点での確認済み項目・未検証項目

### 8.1 確認済み項目
- 両リポジトリおよび先行研究ライブラリの必読ファイル読込確認：`layered-hyper-graph-visualization/AGENTS.md`, `docs/development-workflow.md`, `.agents/skills/run-experiment/SKILL.md`, `research_overview.md`, `pacificvis2027-visnotes-dan/AGENTS.md`, `.agents/rules/scientific-writing.md`, `.agents/skills/japanese-outline/SKILL.md`, 先行研究ライブラリ `AGENT.md`。
- パイロット実コード・C++ カーネル・個別ラン JSON 検証：`selective_oblique_detangler.py`（`L673-736`, `L830-836`, `L1352-1417`, `L1589-1627`, `L1813-1842`, `L1944-1945`, `L2408-2448`, `L2638-2695`, `L2962-3160`）、`native/co_unfold_kernel.cpp`（`L1055-1135`：`reg_blend` 真の意味確定）、`visnotes_oblique_metrics.py`（`L55-95`：`0.5°` 閾値）、`render_oblique_visuals.py`（`L84-86`, `L155-198`, `L288-292`, `L441-465`, `L718-746`, `L850-866`, `L1082-1098`, `L1145-1230`, `L1350-1394`）、`render_bench_visuals.py`（`L81-84`, `L176-188`）、`gate_summary.json`、`sparse_guard_check.json`、`pilot_4method_summary.csv`、`ablation_stage2.csv`、`pareto_alpha_cap.csv`、`runs/vispubdata_2010_2021_lcc/{unconstrained_oblique, pareto_alpha45}__seed0.json`、`runs/dblp_tpami_2020/{proposed_selective_oblique, ablation_wo_parallel_coherence, ablation_wo_3d_piercing, pareto_alpha45}__seed0.json`（`guard_soft` スパイク・`nit=55`・`global_fallback_gamma` 検証済み；`pareto_alpha15` は `h7_o1` 末尾〜`h7_o2` 冒頭 `L250-280` を確認）。
- ビューア実コード＆原稿検証：`viewer_visnotes.js`（`L270-335`, `L360-430`, `L1195-1220`, `L1562-1618`, `L1799-1821`, `L2060-2146`, `L2208-2284`, `L2303-2309`, `L2565-2625`, `L2728-2733`, `L2793`, `L2832`, `L3148-3166`, `L3309-3360`）、`viewer_visnotes.html`（`L429-446`, `L473-474`）、`document.tex`（`L1-318`）、`OUTLINE.md`（`L1-62`、L11 文末完結・L36 矛盾・L40 配色/フィレット同期対象確認）。
- 生成済み PNG 3 枚（`comparison_oblique_3stage_all4.png`, `comparison_oblique_chimney_zslice_cobweb.png`, `comparison_oblique_metrics_ablation_pareto.png`）の直接目視確認。
- 原本データ、既存表示用 JSON、過去実験結果、論文リポジトリのファイルには一切変更を加えていないことの確認。
- [esa 原文 #9193](https://vdslab.esa.io/posts/9193)（2026-11-24、`Shipped`）を親エージェントが `esa-mcp` 経由で全文取得・照合済み（Qu et al. 2017 §6 位置づけ・根付き木撤回・`masuta.csv` 公開可否・1 分補足動画・公式 CFP 確認・代替投稿先の 5 点を反映）。

### 8.2 未検証項目
- PacificVis 2027 VisNotes 公式 CFP（`https://pacificvis2027.github.io/contribute/short-papers/`）の single/double-blind 明文規定・補足動画容量上限（ブラウザ直接確認待ち、#9193 §5.3）。
- `masuta.csv` の出典および論文図表・事例・再現パッケージへの公開可否（#9193 §5.2、ユーザー確認待ち）。
- Git 状態・ブランチ・コミット SHA・`pacificvis2027-visnotes-dan/figs/*.pdf` 実ファイル一覧（同サンドボックスエラーによりコマンド実行不可）。
- `runs/` 配下のうち本セッションで個別再読込していない一部ラン（`marseille_fixed`, `dblp_tvcg`, `vispubdata__proposed`, `dblp_tpami__ablation_wo_terraced_init` 末尾等）の詳細 JSON および `viewer_visnotes.js` の未監査箇所（`L2329`, `L3249` 等を含む残り `makeLine` 呼び出し全件）。
- 本計画で設計した全改修（アルゴリズム修正・新レンダラ・WebGL 改修・決定版多シード本計測・論文図表自動生成・`document.tex` 更新・`make check`・`InstancedMesh` 半透明ソート性能検証）の実装・実行・検証（次フェーズ Phase 6A〜6H 対象）。

---

## 結論と今後の展望

本改訂第 6 版計画（敵対的監査反映済み）は、改訂第 5 版パイロット（`visnotes_selective_oblique_pilot_01`）および現原稿・C++ カーネル・ビューア・レンダラの直接監査で特定された **5 層の課題** を場当たり的な体裁修正ではなく **構造的な根本原因** から解消するマスタープランである。特に、(1) ポリゴン縮小・`guard_soft` 592–3,250× スパイク・`nit=55` 未収束を招く弱 `w_reg`・O2/O3 不連続バリアの連続化と `reg_blend` の正しい再設計（ARAP vs 正 $k$ 角形 Procrustes の比較）、(2) H8 両系統全面ロールバック（`global_fallback_gamma` および `global_audit_gamma`）の隔離と `Step 2.4(a')`/`crossed_faces` バグ修正、(3) Stage 1・Stage 2 双方の Regime III 疎データ自動 `FixedXY` バイパス（`THMS+`/`TVCG` 非誤爆保証付き）、(4) H6 `rep_pen`/横屈曲/`r_star` 修正＋クラスタ横断 `P_coh`＋`VPR >= 60%`（閾値 `0.5°` 統一）と真の公平 `Unconstrained` 対照、(5) 「サイズ非調整 `MVAR` 単一ゲート」を脱した **パレート誠実評価＋青非含有 CVD 固定パレット＆白ハロ＆`symlog` 棒禁止＆VGTC 実寸ベクタ PDF（1:1 インセット・絶対層色・ゼロ起点 Δ 図）**、(6) WebGL 3D ビューアの座標追従・1-hop 連続柱・`hubPillars`/`baseGlyphs` 修正・新規 `InstancedMesh` シリンダ刷新を一貫設計した。今後はユーザー承認後、直ちに専用ブランチ `feat/visnotes-rev6-quality-and-impact` を作成して 12/20–21 の Phase 6A（アルゴリズム修復と単体・短時間検証）から着手し、12/22 のゲート判定・12/23–24 の WebGL 刷新・12/25–26 の `git_dirty=false` 本計測を経て、2027-01-03 までに IEEE PacificVis 2027 VisNotes（最大 6.0 ページ）へ採択水準の原稿を完成・投稿する。
