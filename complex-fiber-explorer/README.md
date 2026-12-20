# Complex Fiber Explorer
Holomorphic Geometry and Real Projections。ビルド不要の静的Webアプリ（HTML / CSS / JavaScript のみ）です。

## 構成
```
complex-fiber-explorer/
  index.html        画面（相対パスのみ）
  assets/app.css
  src/math.js       数学エンジン（DOM非依存。Node でもテスト可）
  src/analysis.js   Phase 5 の解析（記号微分の利用・特異点・射影方向の比較）
  src/ui.js         画面と Canvas 描画
  tests/run.cjs     単体テスト: node complex-fiber-explorer/tests/run.cjs
```

## GitHub Pages に載せる
1. この zip をリポジトリ直下で展開します。既存の HTML と同じ階層に `complex-fiber-explorer/` が追加されます。
2. 既存のトップページなどからリンクします: `<a href="complex-fiber-explorer/">Complex Fiber Explorer</a>`
3. GitHub の Settings → Pages → Source を「Deploy from a branch」、Branch を `main` / `(root)` にします。
4. 数分後に `https://<ユーザー名>.github.io/<リポジトリ名>/complex-fiber-explorer/` で公開されます。

## 他のページと一緒に使うときの注意
- 相対パスと通常の `<script>`（ES module 不使用）だけで書いてあるので、サブフォルダ公開でも、`index.html` のダブルクリックでも動きます。
- localStorage のキーは `complex-fiber-explorer:v1` です。同じドメインの他ページと衝突しません。
- `.nojekyll` は Jekyll 処理を無効にするための空ファイルです。リポジトリに既にあれば上書き不要です。
- `.github/workflows/complex-fiber-explorer-test.yml` は、このフォルダが変更されたときにテストを自動実行します（不要なら削除してください）。

## 数式表示（KaTeX）
数式の一部は KaTeX（jsdelivr の CDN、MathML 出力）で表示します。読み込めない環境（オフラインなど）では通常の文字表示に自動で切り替わります。
