# 実験報告 `visnotes_visual_shape_study_01`：VisNotes 全体ビジュアル刷新 WP1（基礎バグ修正・撮影復旧）および WP2（ポリゴン形状 5 アプローチ比較検証）

## 目的

IEEE PacificVis 2027 VisNotes の採択に向けた全体ビジュアル刷新計画（ブランチ `exp/visnotes-visual-refresh-01`）の第 1 マイルストーンとして、以下 2 点を実装・検証した。

1. **WP1（比較一貫性の基礎バグ修正とオフライン撮影パイプライン復旧）**：
   - `viewer_visnotes.js` の並置比較 A/B で層番号順ソートにより同一エッジの色が変化するバグを修正（`(uniqueMemberCount desc, id asc)` の層非依存 12 色決定論的配色へ変更）。
   - 固定 `LAYER_STEP = 0.01` によるソケット団子化を解消するため、層数 $K$ に応じた適応 Z スケールおよび連動ソケット半径を導入。
   - `?anonymize=1`（決定論的匿名 ID 切替）、`?chromeless=1`（ステージ専用高 DPI 撮影）、`?az=&el=&spacing=` の URL 指定、および形状比較用の `render_polygon` フックを追加。
   - `capture_viewer_screenshot.mjs` の `/vendor/three/` 配信漏れによる 404 破損を修復し、完全オフラインの高 DPI CLI 撮影に対応。
2. **WP2（ポリゴン形状表現アプローチの比較検証ゲート）**：
   - 強凹・棘状ポリゴンの見栄え改善に関し、幾何安全性（同一層重なり $=0$、非所属頂点の新規偽包含 $=0$、所属頂点位置の視認整合性）と視覚品質を両立する最適手法を特定するため、複数アプローチを同一条件で定量・目視比較した。

---

## 実験条件と検証設定

- **実験 ID**：`visnotes_visual_shape_study_01`（初回 `run-01` で `round(x, 8)` による `1e-9` スリバー誤差を発見・修正し、フル精度保存＋厳格 `covers` ガード＋`S2+S4b` 追加の `run-02` を本報告の確定結果とする）
- **実行ブランチ / 基準コミット**：`exp/visnotes-visual-refresh-01`（HEAD: `03f42f5` + 未コミット WP1/WP2 変更）
- **入力データセット（4 種、`visnotes_final_bench_01` の `proj35_4dir_w10/seed-0`）**：
  - `dblp_tvcg`（$K=10$, Focus V103）＋ C2 修復版 `dblp_tvcg_c2_repaired`
  - `cleaned_masuta_separated`（$K=40$, Focus V90）＋ C2 修復版 `cleaned_masuta_separated_c2_repaired`
  - `organ_gynecologic`（Focus V9）
  - `organ_urologic`（Focus V11）
- **比較アプローチ（決定論的処理、乱数シード依存なし）**：
  - `S0_raw`：入力 XY の厳密多角形（ベースライン）
  - `S2_c2_repair`：C2 3 制約安全局所座標修復（`visnotes_c2_repair_01` 検証済み座標）
  - `S3_safe_fillet`：視覚専用・安全クランプ角丸め（二次ベジェ `ratio=0.22`、二分探索バックトラックで同層重なり・偽包含を制限）
  - `S2_S3_c2_fillet`：C2 安全局所修復＋安全クランプ角丸め
  - `S4b_safe_envelope`：視覚専用・安全クランプ外側丸み包絡（`radius=0.012*span`、BubbleSets 風の外側バッファを二分探索クランプ）
  - `S2_S4b_c2_env`：C2 安全局所修復＋安全クランプ外側丸み包絡
  - `S4a_unconstrained_env`：無制約の外側丸み包絡（対照群：`radius=0.012*span` 固定、安全クランプなし）
- **実行コマンド**：
  - `node experiments/visnotes_revision_01/render/verify_viewer_logic.mjs`
  - `python -B experiments/visnotes_visual_shape_study_01/run_shape_comparison.py`
- **実行時間・終了理由**：全 4 データセット・全条件＋2D ギャラリー 4 枚＋実 Three.js 2.5D 高 DPI ギャラリー 3 枚（計 18 ショット）が `124.22s` で正常完走。

---

## 主要な定量検証結果（`run-02`、独立 `STRtree` 検証）

| Dataset | Variant | Same-Layer Overlaps | False Incl. (Total / +New / -Rem) | Max Vertex Offset (%) | Sharp Angles (<15° / <30°) | Med. Min Angle | Mean Isoperim. Ratio | 4-Dir FP Mean (Max) | Build (s) |
|---|---|---:|---|---:|---|---:|---:|---:|---:|
| `dblp_tvcg` | `S0_raw` | 0 | 663 (+0 / -0) | 0.000% | 98 / 312 | 25.1° | 4.881 | 639.2 (702) | 0.41 |
| `dblp_tvcg` | `S2_c2_repair` | 0 | 574 (+0 / -89) | 0.000% | 45 / 146 | 41.1° | 2.775 | 761.5 (860) | 0.41 |
| `dblp_tvcg` | `S3_safe_fillet` | 0 | 661 (+0 / -2) | 1.612% | 24 / 46 | 82.8° | 4.063 | 563.2 (625) | 0.29 |
| `dblp_tvcg` | `S2_S3_c2_fillet` | 0 | 569 (+0 / -5) | 1.603% | 13 / 26 | 111.7° | 2.343 | 681.8 (751) | 0.25 |
| `dblp_tvcg` | `S2_S4b_c2_env` | 0 | 574 (+0 / -0) | 0.000% | 41 / 138 | 43.7° | 2.630 | 778.5 (874) | 1.12 |
| `dblp_tvcg` | `S4b_safe_envelope` | 0 | 663 (+0 / -0) | 0.000% | 91 / 278 | 26.8° | 4.537 | 668.5 (724) | 1.15 |
| `dblp_tvcg` | `S4a_unconstrained_env` | **582** | 1704 (**+1041** / -0) | 0.000% | 0 / 0 | 159.6° | 1.437 | **1739.0** (1888) | 0.14 |
| `cleaned_masuta_separated` | `S0_raw` | 0 | 3778 (+0 / -0) | 0.000% | 159 / 303 | 17.5° | 6.805 | 605.8 (684) | 1.03 |
| `cleaned_masuta_separated` | `S2_c2_repair` | 0 | 3711 (+2 / -69) | 0.000% | 136 / 275 | 18.4° | 6.191 | 582.8 (674) | 0.73 |
| `cleaned_masuta_separated` | `S3_safe_fillet` | 0 | 3761 (+1 / -18) | 1.768% | 51 / 96 | 60.2° | 5.745 | 568.5 (641) | 0.31 |
| `cleaned_masuta_separated` | `S2_S3_c2_fillet` | 0 | 3697 (+1 / -15) | 1.651% | 45 / 98 | 63.5° | 5.267 | **552.5** (633) | 0.36 |
| `cleaned_masuta_separated` | `S2_S4b_c2_env` | 0 | 3715 (+4 / -0) | 0.000% | 121 / 239 | 26.7° | 5.617 | 599.8 (694) | 1.19 |
| `cleaned_masuta_separated` | `S4b_safe_envelope` | 0 | 3784 (+6 / -0) | 0.000% | 117 / 206 | 45.1° | 5.624 | 619.5 (695) | 1.14 |
| `cleaned_masuta_separated` | `S4a_unconstrained_env` | **142** | 7223 (**+3445** / -0) | 0.000% | 0 / 0 | 155.6° | 1.710 | **1112.5** (1191) | 0.14 |
| `organ_gynecologic` | `S0_raw` | 0 | 74 (+0 / -0) | 0.000% | 12 / 36 | 26.6° | 3.865 | 27.5 (55) | 0.11 |
| `organ_gynecologic` | `S3_safe_fillet` | 0 | 73 (+0 / -1) | 2.935% | 7 / 15 | 83.0° | 3.417 | 26.8 (54) | 0.08 |
| `organ_gynecologic` | `S4b_safe_envelope` | 0 | 74 (+0 / -0) | 0.000% | 9 / 24 | 47.0° | 3.472 | 29.8 (59) | 0.12 |
| `organ_gynecologic` | `S4a_unconstrained_env` | **24** | 125 (**+51** / -0) | 0.000% | 0 / 0 | 156.0° | 1.768 | **48.5** (81) | 0.03 |
| `organ_urologic` | `S0_raw` | 0 | 58 (+0 / -0) | 0.000% | 9 / 22 | 24.5° | 3.321 | 36.8 (56) | 0.09 |
| `organ_urologic` | `S3_safe_fillet` | 0 | 56 (+0 / -2) | 5.453% | 0 / 4 | 69.4° | 2.867 | 33.2 (51) | 0.04 |
| `organ_urologic` | `S4b_safe_envelope` | 0 | 58 (+0 / -0) | 0.000% | 7 / 17 | 30.9° | 3.194 | 38.8 (59) | 0.08 |
| `organ_urologic` | `S4a_unconstrained_env` | **16** | 75 (**+17** / -0) | 0.000% | 0 / 0 | 159.6° | 2.157 | **49.0** (74) | 0.02 |

※注：本記事は MCP 経由のテキスト投稿のため画像添付は未実施。比較ギャラリー PNG（2D × 4 枚・実 Three.js 2.5D × 3 枚）および WP1 検証ショットはローカルの `results/experiments/visnotes_visual_shape_study_01/run-02/figures/` および `wp1_verify/` に保存・目視確認済み。

---

## 検証で判明した主要な技術的知見

1. **WP1 の劇的な比較視認性改善**：
   - 層非依存 12 色配色と適応 Z スケールの導入だけで、並置比較 A/B の同一エッジ色が 100% 一致し、Proposed 側のソケット団子化と「Proposed のほうが見づらく見える逆転現象」が解消された。`verify_viewer_logic.mjs` も全項目 PASS。
2. **無制約丸み包絡（`S4a`）の致命的破綻を定量実証**：
   - BubbleSets 風の無制約外側バッファ（`S4a`）は一見滑らかだが、DBLP で同層重なり `582` 件・新規偽包含 `+1,041` 件・4 方位 FP `639.2 → 1,739.0`（2.7 倍悪化）、`cleaned_masuta_separated` で同層重なり `142` 件・新規偽包含 `+3,445` 件と、2.5D 層分離の前提が完全に崩壊することを確認した。
3. **安全クランプ付き内側角丸め（`S3` / `S2+S3`）の長短**：
   - フル精度保存＋厳格ガードにより全データで `ov = 0` を達成し、鋭角 `<15°` を DBLP `98 → 13`（-86.7%）、Masuta `159 → 45`（-71.7%）まで削減、4 方位 FP も最小化（Masuta `552.5`）した。
   - 一方で 2D クローズアップ目視では、鋭角先端の所属頂点がポリゴン境界の外側に最大 `1.6%–5.5%` 浮いて見える現象が確認され、紙面の標準表現としては所属誤認リスクが残る。
4. **C2 安全局所修復（`S2`）の圧倒的バランス**：
   - `S2` は `ov = 0`・層数 $K$ 不変・所属頂点ズレ `0.000%` のまま、DBLP で偽包含 `-89` 件・鋭角 `<15°` を `98 → 45`・等周比 `4.881 → 2.775` へ大幅改善し、2D・3D 双方で端正な多角形形状を実現した（`S2+S4b` は安全クランプが厳しく働き `S2` 単独と大差ない）。

---

## 実行コードと成果物の参照先

- 実験スクリプト：`experiments/visnotes_visual_shape_study_01/run_shape_comparison.py`
- ビューア・撮影改修：`viewer_visnotes.js`、`viewer_visnotes.html`、`experiments/visnotes_revision_01/render/capture_viewer_screenshot.mjs`
- 検証結果（`run-02`）：`results/experiments/visnotes_visual_shape_study_01/run-02/summary.json`、`summary.csv`、`summary.md`、`figures/gallery_2d_*.png`、`figures/gallery_3d_*.png`

---

## 結論と今後の展望

WP1 の基礎バグ修正（層非依存配色・適応 Z スケール・オフライン高 DPI 撮影復旧）により、比較ビューアにおける視覚的逆転とメンタルマップ破壊を完全に解消した。続く WP2 の形状 5 アプローチ比較検証（`visnotes_visual_shape_study_01/run-02`）により、**(1) 無制約の丸み包絡（`S4a`）は重なり・偽包含を激増させ不適であること、(2) 安全角丸め（`S3`）は鋭角と 4 方位 FP を最小化する一方で頂点の微小な外浮き（`1.6–5.5%`）を生じること、(3) 論文の既存柱 C2（`S2` 安全局所修復）は頂点ズレ `0.000%`・`ov = 0`・偽包含大幅減のまま 2D/3D 形状を大幅に端正化できること** が定量・目視の両面で明確になった。

今後は、本比較結果をもとに最終採用する形状表現（第一推奨：紙面標準は **`S2` C2 安全局所修復＋3D 質感** とし、ビューア任意オプションとして控えめな `S2+S3` 角丸めを併設）を確定した上で、WP3（学術ライト・建築モデル調の 3D 照明・微厚スラブ・円筒柱・球体ノード）、WP4（ハイブリッド空間表現・高層数層枠間引き・アコーディオン展開・英語 UI）、および WP5–WP6（IEEE VGTC 実寸 7.16" での Fig. 1–5 統一刷新・Visual Ablation・定量知覚監査）へ進む。
