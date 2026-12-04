# C2 Safe Local Shape Repair (`visnotes_c2_repair_01`)

- esa 実験報告: https://vdslab.esa.io/posts/9336

Qu et al. (2017) §4 の 4 原則に基づく 3 制約安全局所形状修復の検証結果。

| Dataset | Faces | Moves | Time (s) | ΔC | K (Before→After) | Worsened | New Cont. | Removed Cont. | Mean Reg (Before→After) | Med Reg (Before→After) | Mean Perim (Before→After) | Med Min Angle (Before→After) |
|---|---:|---:|---:|---:|---|---:|---:|---:|---|---|---|---|
| `cleaned_masuta_separated` | 159 | 328 | 35.00 | 0 | 40→40 | 0 | 0 | 70 | 5.4757→5.0095 | 2.6493→2.4269 | 6.2997→6.1408 | 17.49°→18.43° |
| `cleaned_masuta` | 159 | 239 | 35.01 | 0 | 40→40 | 0 | 0 | 62 | 5.4757→5.0465 | 2.6493→2.4704 | 6.2997→6.1616 | 16.53°→17.65° |
| `dblp_tvcg` | 361 | 3524 | 35.01 | 0 | 10→10 | 0 | 0 | 89 | 3.4126→1.9833 | 1.9387→1.3268 | 4.3753→4.4112 | 25.12°→41.15° |
| `original` | 168 | 396 | 35.00 | 0 | 39→39 | 0 | 0 | 59 | 4.9639→4.5601 | 2.5772→2.3904 | 6.2897→6.0929 | 17.74°→19.79° |
