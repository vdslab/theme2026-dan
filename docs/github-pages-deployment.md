# GitHub Pages 公開ビューアの構築・デプロイ手順

このリポジトリの WebGL ビューア（`viewer_visnotes.html` / `viewer_visnotes.js`）と、ライセンス確認済みの公開データセットのみを静的サイト `site/` にまとめ、GitHub Pages（`https://vdslab.github.io/theme2026-dan/`）で公開する手順です。

## 公開対象データの原則

- **公開可能なデータセットのみ収録**します。`tools/pages_allowlist.json` に明示登録されたデータセット以外は `site/data/` にコピーされません。
- `masuta.csv`、`cleaned_masuta*`、由来未確認の `original.json` / `layered_hypergraph.json` / `layers_hypergraph.json`、および `.env*` やローカルパス（`C:\Users\...` 等）を含む成果物は、ビルドスクリプトの検査で自動的にエラー停止します。
- 既存の原本データ、ルート直下の `index.html`、`viewer_visnotes.html`、`viewer_visnotes.js`、過去の実験結果は変更しません。

## サイト構成

| パス | 役割 |
| --- | --- |
| `tools/pages_allowlist.json` | 公開データセット許可リスト（ソース相対パス、出典、ライセンス、比較ペア定義） |
| `tools/pages_assets/pages_catalog.js` | データセット選択ドロップダウン・2 画面比較切替・出典モーダルの実装 |
| `tools/pages_assets/pages_catalog.css` | 選択バー・モーダル・フッターのスタイル |
| `tools/build_pages_site.py` | `site/` を再生成し、JSON スキーマ・禁止語・絶対パス・SHA-256 を検証するスクリプト |
| `site/` | 公開用静的サイト一式（`.nojekyll`、`index.html`、`viewer_visnotes.js`、`vendor/three/`、`data/`、`manifest.json`） |
| `.github/workflows/deploy-pages.yml` | `main` ブランチの `site/**` 更新時に GitHub Pages へデプロイするワークフロー |

すべて相対パス（`./vendor/three/...`、`./data/catalog.json` 等）で参照するため、`/theme2026-dan/` のようなサブパス配下でもそのまま動作します。

## 再生成手順

プロジェクトルートから実行します。

```powershell
.\.venv\Scripts\python.exe tools\build_pages_site.py --allowlist tools\pages_allowlist.json --output site
```

主なオプション:

- `--root <alias>=<dir>`: allowlist 内の `source_root` 別名を解決するディレクトリを上書き（未指定時は `git rev-parse --git-common-dir` から `main` と `<main>/.worktrees/track-a` を自動検出）
- `--repo-root <dir>`: `viewer_visnotes.{html,js}` と `vendor/three/` を含む基準リポジトリルート（既定は `.`）
- `--minify`: 出力 `site/data/*.json` の空白を除去して配信サイズを縮小（数値や構造は不変）
- `--clean`: 出力先を初期化したうえで再構築

生成後、以下を確認します。

1. `site/data/catalog.json` と `site/manifest.json` の件数・サイズ・SHA-256 が一致していること
2. `site/` 配下に `masuta`・`layered_hypergraph.json`・ローカルパス・メール文字列・外部 CDN URL が混入していないこと
3. サブパス `http://127.0.0.1:<port>/theme2026-dan/` で起動し、全データセット切替・2 画面比較・出典モーダルがコンソールエラー 0 件・HTTP 4xx/5xx 0 件で動作すること

## GitHub Pages のデプロイ方式

次のいずれかを選択できます（`Settings > Pages`）。

1. **Deploy from a branch（`gh-pages`）**
   - `gh-pages` は `site/` の中身だけをルートに配置した孤立（orphan）ブランチとして作成します（`.nojekyll` 必須）。
   - `Settings > Pages > Build and deployment` で `Source: Deploy from a branch`、`Branch: gh-pages / (root)` を指定します。
2. **GitHub Actions（`.github/workflows/deploy-pages.yml`）**
   - PR を `main` にマージしたうえで、`Settings > Pages > Source: GitHub Actions` を指定します。
   - `site/**` またはワークフロー更新時に自動で `site/` がデプロイされます。

## URL パラメータ

- `?dataset=<id>`: 初期表示する公開データセットを指定
- `?dataset=<id>&compare=1`: ペアのベースライン（例: `Qu uniform`）と左右 2 画面で比較表示
- `?lang=ja` / `?lang=en`: 表示言語を切り替え（既定は `en`）
- `?a=...&b=...&vertex=...&low=...&high=...`: 既存のビューア互換パラメータをそのまま利用可能
