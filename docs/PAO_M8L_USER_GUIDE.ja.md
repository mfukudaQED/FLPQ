# M8-L：局所物理量解析用PAOスプライン

M8-L (Local analysis spline) は通常利用候補として採用した方式で、FLPQ後処理で元のPAOの内側形状と微分の滑らかさを優先する方式。SCFの基底を再最適化するものではない。M8-Nと同じ末端標本除外・Global quintic・8次Hermite C4/C3接続を用いるが、積分拘束、事後規格化、Laplacian追加正則化は行わない。

## 使用方法

独立したOpenMX-PAO-Resamplerを取得し、Python 3とNumPyを用いる。Resampler側の`tools/flpq-pao-m8l.py`、`tools/flpq-pao-m8n.py`、`tools/flpq-pao-prepare.py` の3本を同じディレクトリに置き、FLPQのprimitive PAOに一致する元PAOを指定する。NumPyは係数生成時のみ必要。

```bash
python3 /path/to/OpenMX-PAO-Resampler/tools/flpq-pao-m8l.py Na9.0.pao \
  --basis s3p2d1 --species 0 --margin 0.10 \
  --output-dir PAO_Spline_M8L
```

出力は species_0.spline と species_0.fit.json。前者は既存 FLPQ_SPLINE 1 形式。後者は簡潔な生成条件・標本数・fit残差であり、FLPQ通常実行には不要。既存ファイルの上書きは拒否する。複数元素はOpenMXのspecies順に --species 0,1,... を指定し、同じ出力ディレクトリにそれぞれのPAOから生成する。basisは実際のprimitive動径多重度（既存Readerのs〜f、連続表記）。高l対応は今回対象外。

| オプション | 意味 |
|---|---|
| --margin | 対数半径での除外幅。既存方式から引き継いだ既定値0.10。Na9.0-s3p2d1で推奨。全PAOへの最適性は未確認 |
| --intervals | 既存adaptive knot生成の基準区間数（既定120） |
| --smooth | 無次元半径に関する三階微分正則化の既存係数（既定1e-14） |
| --species | 元のOpenMX計算と一致するspecies番号（既定0） |

FLPQ入力では既存の設定を用いる（M8-L専用の入力キーワードや再ビルドは不要）。

```text
PAO.Radial.Method Spline
PAO.Angular.Method Cartesian
PAO.Spline.Directory /absolute/path/to/PAO_Spline_M8L
```

既存SCFの `OpenMX_LPQ.bin`、`OpenMX_LPQ_DM/` を置いた作業ディレクトリで、Spline対応のFLPQバイナリを通常どおり実行する。構造・格子・物理量出力条件も従来どおり。相対パスはFLPQ実行時の作業ディレクトリを基準とする。Spline使用時に `PAO.Radial.Margin` は無効であり、marginは係数生成時の `--margin` で指定する。既定のLegacy/Sphericalは変更していない。

```bash
mpiexec -n 4 /path/to/FLPQ/source/flpq flpq.inp > flpq.log
```

上は一般的な起動例。各HPCの既存MPI起動条件を使用する。任意断面を直接評価する場合は [断面評価ガイド](PLANE_DIRECT_GUIDE.ja.md) を参照。

## 理論

接続半径 $r_m=r_c\exp(-m)$（$m$はmargin）。$r_i\le r_m$ の元標本のみを使用し、物理半径の台形重み $\Delta r_i/r_c$ に基づく最小二乗と既存三階微分正則化を解く。

$$
J=\sum_{r_i\le r_m}\frac{\Delta r_i}{r_c}|R(r_i)-R_i^{\rm PAO}|^2+\lambda r_c^5\int_0^{r_c}|R'''(r)|^2\,dr .
$$

原点の正則条件と内部C4、r_mでC4接続、r_cで0〜3階の厳密なゼロを維持。末端係数は内側基底の線形写像。事後に振幅を調整しない。

## 使用上の注意

局所量の滑らかさは局所量の正確さを保証しない。特に大きいmarginでは物理的な末端成分を失い得る。Na9.0のs3の元ノルム比はmargin=.05/.10/.15/.20で.99572/.95247/.85873/.68777。積分量を厳密に必要とする研究に無条件に用いない。同一中心S、全セル電子数、運動エネルギーの変化は必要に応じて独立解析する（合否基準ではない）。固定DMが同じでも実空間物理量は変わり得る。Job14171でbcc Naの固定DMを用いた512²のxy・対角2断面を評価済み。margin=0.10ではM8比のゼロ等高線曲率RMSが52.2%・31.6%低下し、M8-Nとの差は等高線距離95パーセンタイルで0.002037・0.001288 bohr。margin=0.05は曲率RMSがM8比で増加した。したがってNa9.0-s3p2d1では0.10を推奨する。他元素・他物質・3Dゼロ面・全セル積分の妥当性は未確認。軌道別の恣意的な設定は行わない。

詳細な利用方法は[FLPQ SKILL](../skills/flpq/SKILL.md)と[原子例](../examples/atomic/README.md)を参照。開発時の比較報告・研究データは配布対象外。

M8-Aの積分拘束最適化・追加正則化探索は保留。既存方式は変更・削除しない。通常利用には解析スクリプト・検証用データ・M8-Aソルバーは不要。
