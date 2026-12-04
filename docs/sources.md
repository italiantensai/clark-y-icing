# 出典と条件

## 実験資料

- 実験書「11. 2次元単独翼の特性試験」付録，冊子p.86：c=150.2mm，翼幅69.7mm，Table 2・Fig.5に圧力孔位置．ローカルの`実験書.pdf(1).pdf`で確認した．
- 本人の「実験発表スライド」測定条件・物性値：21.9℃，空気密度1.196kg/m³，低速16.02m/s・高速24.39m/s，迎角-10〜45°を5°刻み．
- 翼の取り付け向きは，2026-12-04に本人へ確認し，平らな面が下側とした．計算もこの向きのClark Yを用いる．
- 2026年度の実験用Excelを確認した．過年度の他学生のレポートを今回の測定値として使用しない．元のスライド・実験書・Excelや個人情報をこのリポジトリにコピーしない．

## 外部ソフトウェアと数値データ

- [UIUC Airfoil Coordinates Database: Clark Y](https://m-selig.ae.illinois.edu/ads/coord/clarky.dat)．上下面各61点．取得内容SHA-256: `bd1822f02d71bf66357774ec58279ff26f75f911414cded2fb34cafd15935f13`．元のファイルは実行時に取得し，権利条件を独自コードのMIT表示に置き換えない．
- [SU2 8.6.0 Harrier](https://github.com/su2code/SU2/releases/tag/v8.6.0)，commit `7048fd35f56d4bf52e586429d6746a36a10255f8`．LGPL 2.1．ソルバ本体は変更していない．Linux OpenMP配布zipのSHA-256: `b306dcb7e76caec54e376542916aae14a32abd6c2f6fa8b871ec10ffe80b41ac`．
- [SU2の非圧縮NACA0012設定例](https://github.com/su2code/SU2/blob/v8.6.0/TestCases/incomp_rans/naca0012/naca0012.cfg)を参照し，翼形状，物理条件，領域，反復条件，出力を本研究用に設定した．元のNACA0012の計算結果をClark Yの検証結果として扱わない．
- [SU2 CFlowIncOutput.cpp](https://github.com/su2code/SU2/blob/v8.6.0/SU2_CFD/src/output/CFlowIncOutput.cpp)で，圧力係数・速度・壁面y+の出力定義を確認した．
- [Gmsh 4.15.2](https://gmsh.info/doc/texinfo/gmsh.html)．スプライン・2次元境界層・SU2出力を使用する．
- Python依存パッケージは`requirements-lock.txt`，Julia依存は`Project.toml`・`Manifest.toml`に記録した．

## 授業との対応

[最終プロジェクト](https://t2lab-it.github.io/thermofluid-exercise-2026/assignments/final-project.html)と[環境構築・移行の案内](https://t2lab-it.github.io/thermofluid-exercise-2026/guides/final-project-handoff.html)を参照した．通常課題のソルバはコピーしていない．学んだ保存則，格子・残差の検証，解析的な期待値との比較を，本研究の検査に適用した．
