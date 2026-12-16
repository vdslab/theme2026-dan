# AGENTS.md

[研究概要](research_overview.md) に、研究の目的と現行の数理定式化をまとめている。

## 共通ルール

- **実装・実験・検証に着手する前に**、対象の作業ツリーのルートにある `AGENTS.md` をファイルから読み、担当箇所に適用される指示とスキルを確認する。読める状態を確認してから作業を始める。 [着手前の指示確認](docs/development-workflow.md#着手前の指示確認)
- 作業を委任する場合は、担当する作業ツリーのルートと `AGENTS.md` のパスを渡す。委任先は着手前に自分でファイルを読み、確認したパスと担当作業に適用するルールを親エージェントに伝える。再委任先にも同じ手順を適用する。
- 研究計画の見直しについて判断、質問、実装・実験の計画を行う前に、[esa の原文](https://vdslab.esa.io/posts/9193) を確認し、原文の方針と未決事項に基づいて進める。リポジトリ内の関連資料は [研究計画の見直し](research_plan_revision.md) を参照する。原文を取得できない場合は、その旨を明示する。
- 新しい実験に着手する前に、実験専用の Git ブランチを作成し、そのブランチで作業する。
- 実験用ブランチでの `git add` と `git commit`、同ブランチへの `git push`、同ブランチからのプルリクエスト作成を許可する。ステージする差分と送信先は [Git とプルリクエスト](docs/development-workflow.md#git-とプルリクエスト) に沿って確認する。
- このリポジトリに関する esa への投稿を常時許可する。実験や各実装フェーズの終了後は [esa への実験報告](.agents/skills/report-experiment-to-esa/SKILL.md) に従い、指定カテゴリへの投稿（省略不可）と記事 URL の記録を行う。また、すべての esa 報告は末尾を必ず `## 結論と今後の展望` セクションで締めくくる。
- 今後の実験報告には全体のビジュアル比較画像を必ず作成して本文へ織り込み、可能なら `python tools/post_esa_report.py --upload-images ...` で esa へ添付して報告する（`write:attachment` 権限がない場合や添付不可時はローカル画像保存先を明記する）。
- 原本データ、既存の表示用 JSON、過去の実験結果を上書きしない。
- 作業中に手順やスキルの誤り・不足が分かったら、その場で関連する Markdown を更新し、必要な手順書を追加する。 [作業手順とスキルの改善](docs/development-workflow.md#作業手順とスキルの改善)
- 完了報告には、変更した箇所で確かめたことと未検証の項目を記載する。検証方法は [変更別の確認手順](docs/development-workflow.md#変更別の確認手順) を参照する。

## スキル

作業に着手するときに、該当するスキルを読む。

- [実験の実行と検証](.agents/skills/run-experiment/SKILL.md) — 比較条件と予算、動作確認、成果物の保存、結果の検証、中断と再開。
- [esa への実験報告](.agents/skills/report-experiment-to-esa/SKILL.md) — 実験終了後の報告内容、投稿先、認証、投稿できなかった場合の保存。

## 参照資料

- 処理内容と実行コマンドは [README](README.md)。
- レイヤー割り当ての設計は [根付き木の実装計画](rooted_tree_layer_assignment_plan.md) と [ダミーレイヤー探索の実装計画](dummy_layers_implementation_plan.md)。
- XY 平面の処理は [自動配置手法の調査](polygon_auto_layout_research.md)、[ポリゴン整形](polygon_layout_reproduction.md)、[整形後の配置調整](polygon_arrangement.md)。
- 保存済みの計測条件と結果は [過去の実験と結果](docs/experiment-history.md) と [根付き木の探索法・目的関数の比較](results/experiments/tree_optimization_comparison_01/summary.md)。

## フォルダ構成

ルートには `solve` で始まる Python ファイル、`original.json`、`original.txt`、`masuta.csv`、`layered_hypergraph.json`、`layers_hypergraph.json`、`index.html`、Markdown を配置する。Git・Python 環境・エディター設定・自動生成キャッシュは従来の場所に保持する。

| フォルダ | 内容 |
| --- | --- |
| polygon_layout/ | ポリゴン配置の補助 Python モジュールと C++ カーネル |
| tools/ | データ変換、比較画像の作成、esa への実験報告 |
| tests/ | ソルバーとポリゴン処理のテスト |
| results/layouts/ | 過去の XY 配置・実験候補 JSON |
| results/layers/ | 過去のレイヤー割り当て、初期解、チェックポイント |
| results/reports/ | 計算・品質評価レポート |
| results/previews/ | 比較画像、SVG、全ポリゴン確認 HTML |
| backups/ | 入力の退避データ、以前のバックアップ、移動記録 |

移動したファイルの一覧と移動直後のハッシュは [移動記録](backups/reorganization_20261113.json) に記録している。ソースと Markdown は、その後に import・参照先を更新している。既存ソルバーの既定出力先は従来どおりなので、新しい結果を分類して保存する場合は出力ファイル名や `--report` / `--preview` / `--initial-output` / `--checkpoint` を指定する。

以下のコマンドはプロジェクトのルートから実行する。

~~~powershell
python tools/convert.py
python tools/plot_polygon_comparison.py backups/original_before_polygon_layout.json original.json results/previews/polygon_layout_comparison.png
python -B -m unittest discover -s tests -v
~~~

## esa への実験レポート投稿

`vdslab` チーム向けに `write:post` の PAT v2 を発行する。API 経由で画像も添付する場合は `write:attachment` を含める。リポジトリ直下に `.env.esa.local` がなければ、次のコマンドで作成する。

~~~powershell
Copy-Item .env.esa.example .env.esa.local
~~~

`.env.esa.local` の `ESA_ACCESS_TOKEN=` の直後にトークンを 1 行で記入する。このファイルは Git の追跡対象外。環境変数 `ESA_ACCESS_TOKEN` が設定されている場合はそちらを優先する。

~~~powershell
python tools/post_esa_report.py --check-config
python tools/post_esa_report.py --title "実験報告 tree_optimization_comparison_01" --report "results/experiments/tree_optimization_comparison_01/report.md"
python tools/post_esa_report.py --upload-images --title "実験報告 <実験ID>" --report "results/experiments/<実験ID>/report.md"
~~~

`--check-config` はトークンが設定されているかを通信せずに確認する。投稿時は `--report` に作成済みの UTF-8 Markdown を指定する。投稿が成功すると、`vdslab` の `ゼミ/大学院/dan` に作成した記事の URL が出力される。

## 先行研究ライブラリ

手法の設計・比較・評価やVisNotes原稿の作業では、[文献調査の方針](<C:/Users/shink/OneDrive - 日本大学文理学部/ゼミ関連/haipa-/先行研究/AGENT.md>) を読み、[文献一覧](<C:/Users/shink/OneDrive - 日本大学文理学部/ゼミ関連/haipa-/先行研究/文献一覧.md>) から該当する論文のMarkdownを参照する。図表・数式は対応するPDFで確認する。新たに調査した手法論文も、同じ方針に従って先行研究フォルダにPDFとMarkdownを保存し、一覧を更新する。3領域の横断調査まとめは [文献調査レポート](<C:/Users/shink/OneDrive - 日本大学文理学部/ゼミ関連/haipa-/先行研究/deep_research_literature_report.md>) を参照する。
