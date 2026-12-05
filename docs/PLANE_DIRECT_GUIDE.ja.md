# 任意断面の直接評価（Plane モード）

## 目的と状態

FLPQ v0.3.0公開候補の任意断面評価。固定SCF密度行列・既存PAOの3次元Cartesian微分・原子対の重なりリスト・MPI A→B縮約・DAT出力を再利用する。3次元メッシュからの補間やSCF再計算は不要。開発版で固定DM断面評価の実績があり、統合版でもH原子・4 MPIの固定DM実計算でVolumeとNormal断面の一致を確認した。

## 入力

既存の固定DM用入力を新規作業ディレクトリにコピーし、格子設定部分を以下に置き換える（既存のDM・PAO設定を維持）。

```text
Grid.Mode Plane
Dens_Ngrid 512 512 1
dens_origin.unit AU
dens_origin 0.0 0.0 0.0
Grid_vectors.Unit AU
<Grid_vectors
8.0 8.0 0.0
0.0 0.0 8.0
1.0 -1.0 0.0
Grid_vectors>
save_memory_3d off
Output.Format legacy
```

例は斜めの有限断面。第1・第2ベクトルがサンプリング範囲、第3ベクトルは逆格子計算用の補助ベクトルで面内にない任意の非零ベクトル。結晶の物理的周期並進とは独立。点は $r_{ij}=r_0+i U/N_u+j V/N_v$（$0\le i<N_u$, $0\le j<N_v$）。終点は含まない。原点は3成分とも明示。座標は既存DATのbohr、物理量はa.u.。Ngrid3=1 のためスカラーもcubeではなくDATとなる（既存header.cubeはメタデータ用）。出力には既存の座標精度が適用される。出力物理量は既存Output.Quantitiesを使用。出力先が既存成果物と衝突しない新規作業ディレクトリで実行すること。

## 断面指定方式（Vectors / ThreePoints / Normal / Miller）

全方式で Grid.Mode Plane、Dens_Ngrid Nu Nv 1（Nu,Nv>=2）、save_memory_3d off、Output.Format legacy を指定する。Plane.Method 省略時は Vectors（旧Plane入力と互換）。

| キーワード | 意味 |
|---|---|
| Plane.Method | Vectors / ThreePoints / Normal / Miller |
| Plane.Unit | Ang（既定）/ AU / Fractional |
| Plane.Size.Unit | Ang / AU。既定は Plane.Unit が AU なら AU、それ以外は Ang |
| Plane.Rotation | 法線を軸とする右手系の面内回転、degree（既定0） |

### Vectors（既存方式）

上記入力例をそのまま使用できる。Plane.Method Vectors を明示してもよい。Plane.Unit は dens_origin.unit と Grid_vectors.Unit の既定値として働き、既存の個別単位指定を優先する。Planeでは両方とも Fractional を使用できる。分率座標・分率変位は元の結晶格子でCartesian bohrに変換する。Volumeでは従来のAng/AUのみ。

### ThreePoints（3点指定）

~~~text
Grid.Mode Plane
Plane.Method ThreePoints
Plane.Unit Fractional
Dens_Ngrid 512 512 1
<Plane.Points
0.0 0.0 0.0
1.0 1.0 0.0
0.0 0.0 1.0
Plane.Points>
save_memory_3d off
Output.Format legacy
~~~

3点 A, B, C をCartesianに変換後、始点 A、第1ベクトル B-A、第2ベクトル C-A とする。領域は三角形ではなく平行四辺形。3点の重複や共線配置は不可。補助第3ベクトルは単位法線（1 bohr）を自動生成する。分率座標では元セル基底に対する係数であり、直交座標を仮定しない。

### Normal（法線指定）

~~~text
Grid.Mode Plane
Plane.Method Normal
Plane.Unit Ang
Dens_Ngrid 512 512 1
Plane.Center 2.0 2.0 2.0
Plane.Normal 1.0 1.0 1.0
Plane.Size 10.0 10.0
Plane.Rotation 30.0
save_memory_3d off
Output.Format legacy
~~~

Plane.Normal は常に無次元のCartesian方向（Plane.Unitの影響なし）。非零であれば長さは任意。法線と最も平行でないCartesian座標軸を面内に正射影し、正規化して u とする（絶対成分最小の軸、同値なら x, y, z の順）。v = n × u。正の回転角は u から v に向かう。幅・高さを乗じて U,V を生成し、始点は Center-(U+V)/2。Center は連続領域の中心であって、終点を含まない離散格子点の重心ではない。偶数格子では中心点を評価する。

### Miller（ミラー指数指定）

~~~text
Grid.Mode Plane
Plane.Method Miller
Plane.Unit Fractional
Dens_Ngrid 512 512 1
Plane.Miller 1 1 0
Plane.Center 0.5 0.5 0.5
Plane.Size.Unit Ang
Plane.Size 8.0 8.0
Plane.Rotation 0.0
save_memory_3d off
Output.Format legacy
~~~

h,k,l は整数で (0,0,0) は不可。元のOpenMXセルの逆格子 b_i（共通因子2πは省略可能）で G=h b_1+k b_2+l b_3 を計算し、正規化して法線とする。非直交格子にも適用する。指数は面の向きのみを指定し、Plane.Center が面を通過する位置を決める。整数倍の指数は同じ向き（負の倍数は法線が反転）。六方晶では3指数表記を用いる。4指数のMiller–Bravais表記は未対応。指数は入力SCFセルに対するもの。

### 共通事項

- Plane.Unit Fractional は位置座標（Vectorsの変位を含む）に適用する。Normal/Millerのサイズは必ず実長単位Ang/AUで指定する。
- ThreePoints/Normal/Miller では dens_origin と Grid_vectors を併記しない。生成方式の座標はOpenMX_LPQ.bin読込後に元の物理格子からCartesian bohrへ変換する。
- 全方式は共通の始点・格子ベクトルに変換し、既存の物理周期像探索、PAO微分、固定DM、MPI縮約、DATをそのまま利用する。
- 周期像のCpyCell制限、終点を含まない格子、対応出力は既存Planeモードと同じ。

## 周期像

各原子について元の物理格子 tv_ori の逆格子により候補並進を求める。実空間で $|r_{ij}+T_R-R_A|\le r_{cut,A}$ の点だけを GN・既存物理周期像番号の対として列挙。表示格子の周期折返しは行わない。隣接原子の既存 ncn、atv、atv_ijk と共通の添字規約を保つので、PAO評価・固定DMの原子対縮約は変更不要。複数像が同じGNに寄与することを許す。Planeで原子の支持域が空の場合も扱う。

## 制約

- 保存済み OpenMX_LPQ.bin の CpyCell に必要な物理周期像が含まれること。物理逆格子で求めた保守的な候補範囲が外に出る場合は停止する（実際の支持域が範囲内でも拒否することがある）。無制限の遠方・巨大断面は未対応。
- 3次元周期の通常Solver向け。輸送Solver 4、HDF5、低メモリ3D分割はPlaneでは未対応。
- 格子点数はMPIランク数以上で、既存int添字の範囲内。補助ベクトルは面内でないこと。
- 面はゼロ厚さ。PAO微分は面内2次元微分に置換せず、従来の3次元微分を使う。体積積分・電子数・3Dエネルギー積分には使わない。
- Grid.Mode を省略または Volume にすると既存3D経路を使用。

## 確認と残件

統合したCソースはGCCとIntel MPIヘッダによる構文検査に合格した。既存の物理量選択試験も合格。統合版のHDF5=0軽量リンクビルド（Intel MPI/ICC、-O0）は成功。最適化HDF5=1リンクビルドも成功した。H原子32³ Volumeと32² Normal断面では共通点1,024点で全4物理量のDAT値が一致した。他の3方式を含む全方式の統合版での比較は未実施。詳細は[検証結果](VALIDATION_V030.md)を参照。HDF5断面は未対応。通常の3D経路を変更せず、断面は明示選択した場合だけ利用する。
