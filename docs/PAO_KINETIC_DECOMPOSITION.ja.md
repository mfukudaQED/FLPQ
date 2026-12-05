# Case P1/P2：電子運動エネルギー密度のPAO対寄与分解

FLPQ v0.3.0公開候補。研究用のExperimental機能。通常の既定動作では無効。

## 目的

既存固定DMの相対格子並進とPAO微分を利用し、低密度領域のゼロ等高線の原因を分析する。k点積分済みDMを再利用するので、個別k点の位相のみを抽出する機能ではない。元の密度行列、PAO、格子列挙、物理量定義を変更しない。

## 使用方法

既存NaのPlane入力に次の行を追加する。

```text
Output.Kinetic.Decomposition on
```

既定値off。onの場合、Output.Quantitiesとは独立して診断DAT一式を出力する。通常の電子密度・運動エネルギー密度も必要なら従来通りOutput.Quantitiesで選択する。例：

```text
Grid.Mode Plane
Dens_Ngrid 512 512 1
save_memory_3d off
Output.Format legacy
Output.Quantities electron_density, kinetic_energy_density
Output.Kinetic.Decomposition on
```

既存Plane.Method/Plane.Unit/座標/PAO設定は維持する。初期実装は単一元素種、非磁性SpinP_switch=0、非縮約基底Cnt_switch=0、非輸送Solver!=4、Plane、legacy DAT、save_memory_3d offに限定。未対応条件でonなら明示的に停止する。offは従来の条件を制限しない。Job14119の保存ヘッダはSpinP_switch=0、Solver=3、Cnt_switch=0、SpeciesNum=1。Na9.0-s3p2d1の14基底・6動径軌道が対象。HDF5、多元素、磁性、縮約PAO、3D診断は今回未実装。

## 定義

非磁性の既存LPQと同じ原子単位・スピン係数。順序付きPAO対（中心周期像も含む）の寄与を

$$
q_{Ai,Bj,\mathbf T,\mathbf R}(\mathbf r)
=-D_{Ai,Bj}(\mathbf T)\phi_{Ai,\mathbf R}(\mathbf r)
(\partial_x^2+\partial_y^2+\partial_z^2)\phi_{Bj,\mathbf R+\mathbf T}(\mathbf r)
$$

とする。Cartesian traceのddOrbs[1..3]を用いる（既存kinetic_energy_densityと同じ）。DMは既存の非磁性spin=0ブロック。逆向き対も通常の縮約通りに含み、追加の2倍係数を掛けない。

| DAT名（LPQ.以下） | 定義 |
|---|---|
| kinetic_dm_self.dat | T=0、A=B、i=j |
| kinetic_dm_intra_atom.dat | T=0、A=B、i!=j |
| kinetic_dm_intra_cell.dat | T=0、A!=B |
| kinetic_dm_inter_cell.dat | T!=0 |
| kinetic_orb_l0_n1.dat〜n3.dat | s1〜s3、微分作用側j |
| kinetic_orb_l1_n1.dat〜n2.dat | p1〜p2、微分作用側j、全角度成分 |
| kinetic_orb_l2_n1.dat | d1、微分作用側j、全角度成分 |
| kinetic_abs_pair_sum.dat | 全順序付きPAO対の絶対値和 |
| kinetic_eta_group.dat | abs(sum(t_group))/sum(abs(t_group)) |
| kinetic_eta_pair.dat | abs(sum(t_group))/sum(abs(q_pair)) |

Naでは13個の追加scalar DAT。座標とスカラーの既存形式を使用。etaは無次元、他は運動エネルギー密度の原子単位。分母ゼロは未定義なのでNaN、有限分母の丸めによる1超過は1に制限。etaはすべての周期像・MPI担当原子の縮約完了後に算出する。etaが小さいだけで数値振動の証明とはならない。成分別の絶対寄与、低密度マスク、tの勾配・ケース差も調べる。分類と軌道寄与は基底・セルの選び方に依存する。

## 実装

- Input_std.c / flpq.h：任意入力と診断配列宣言。
- Set_ddDensity_Grid_fuku.c：4点処理・端数処理の既存PAO/微分/DMキャッシュから共通kinetic_pairsを呼ぶ。相対セル分類はatv_ijk[ncn[A][h]][1..3]、原子・軌道番号を使う。格子点自身のセル番号で分類しない。軌道マップはSpe_Num_Basisのl,multiplicity,angular component順。
- 診断ON時のみOpenMPスレッド別の格子寄与を確保し、担当原子のバッファに合算。A→B通信の既存パック/送受信/展開のstrideに4+6+1=11成分を追加（Na）。既存7成分は従来の順序のまま。MPIメッセージ数を増やさない。絶対値はPAO対ごとに計算してから加算。
- out_LPQ.c：既存calc_LPQ/Print_LPQ_3D/Merge_Filesで診断スカラーを出力。既存物理量IDと衝突しない内部負IDを用いる。出力後に診断B配列を解放。
- OFF時は追加配列・追加寄与計算・追加MPI成分・診断DATなし。既存縮約式と通常出力は維持。H固定DMの最小試験では通常の運動エネルギー密度と寄与総和がDAT丸め精度内で一致。OFF/ONの独立性能比較は未実施。

## 検証と後続

開発版の固定DM Na断面に対する寄与解析を実施済み。統合版は変更Cソースの構文検査、既存物理量選択試験、HDF5=0軽量リンクビルドおよび最適化HDF5=1リンクビルドに合格した。統合版のH原子固定DM・4 MPI・32²断面でDM分類4成分の総和の最大絶対差1.70e-10 a.u.、動径軌道3分類の総和の最大絶対差1.60e-10 a.u.を確認した。統合版での一般条件の性能比較は未実施。通常利用時はoffを維持し、必要な場合のみ明示選択する。新しい条件への拡張は未実装。
