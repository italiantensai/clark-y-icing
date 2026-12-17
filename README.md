# 着氷位置と突風がClark Y翼の揚力に及ぼす影響

風洞実験を基準に，氷を模した滑らかな突起の位置が，翼表面圧力・揚力・剥離に与える影響を比較する．

## 比較の方針

無着氷を基準に，同じ断面積・支持幅の突起を上面の5位置へ置き，位置以外の物理条件をそろえる．定常RANSと，突風あり／同じ形状の無突風対照によるURANSを比較する．実験との照合は実施したが，圧力分布に大きな差が残り，基準翼を検証済みとはしない．

着氷は固定した形状としてモデル化する．氷の成長・融解・脱落，水滴との二相流は扱わない．

SU2を流れの計算に使用し，スプラインによる形状とGmsh格子を用意する．Julia 1.13.0で圧力から空気力を求める処理を検証する．

## 2026-12-17の更新

上面80%・95%位置の定常計算を追加し，無着氷＋5位置の6条件を比較した．突風あり／無突風対照の12条件と，代表2形状の数値設定を変えた4条件を計算した．揚抗力・表面圧力・壁面摩擦・速度場・渦度・突風応答を保存した．

単一格子の予備解析であり，実験再現や格子・時間収束を確定した結果ではない．時間刻みと内部反復上限を同時に変えた感度確認を区別して報告する．LESは実施していない．

[追加計算の結果・条件・再現手順](docs/expanded-results-2026-12-17.md) ／ [揚抗力](results/2026-12-17/steady_lift_drag.png) ／ [突風応答](results/2026-12-17/gust_lift_history.png) ／ [突風中・通過後の渦度](results/2026-12-17/gust_vorticity.png)

## 2026-12-11の更新（当時の記録）

低速・公称迎角5°の実験を圧力孔位置で初めて照合した．現状は前方のCpに大きな差があり，基準翼は検証済みとはしない．圧力孔対応・水位符号・実験の迎角基準を確認する．測定点ごとの値と図は非公開の`.local/experiment/comparison/`，集約指標は`results/baseline_validation.json`に保存する．

上面x/c=0.80・0.95の等面積突起を追加した形状案を作成した．これは後方に置いた場合の感度比較であり，実際にその位置へ氷が形成される予測ではない．翼の最後端は変更しない．従来の4条件の計算設定は変更せず，追加計画を`config/extensions.json`に分けた．

```bash
python scripts/prepare_extensions.py
# 私有の実験データがある環境でのみ実行する
python scripts/compare_experiment.py
```

[実験照合・後縁側形状・突風の計画](docs/validation-and-extensions.md)に今回の結果と残る確認事項を記す．

## 記録

- 2026-12-04：空の公開リポジトリとして新規作成．授業課題リポジトリを流用せず，このリポジトリで計画・実装・結果を管理する．
- 実験の元ファイルと会話全文は公開対象に含めない．

## 再現環境と小さなCPU検査

WSL2 Ubuntu 24.04，Python 3.12，Julia 1.13.0を使用する．次をリポジトリのルートで実行する．

```bash
python3 scripts/setup.py
source scripts/env.sh
julia +1.13.0 --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
python -m pytest -q tests
julia +1.13.0 --project=. scripts/cpu_example.jl
python scripts/study.py geometry
```

セットアップは専用`.venv`と`.tools`を使う．SU2公式zip・座標・venv作成用補助ツールはSHA-256を照合する．Ubuntuの必要ライブラリはローカルに展開する．APTの一覧が古く取得に失敗する場合は，Ubuntu側で一覧を更新して再実行する．

CPU検査は圧力の積分を解析的な値と照合する小さな例で，CFD計算の代わりではない．`geometry_comparison.png`には位置だけを変えた形状を示す．形状を見て氷の位置や量を変更する場合は`config/study.json`を編集する．

## 試行計算と解析

```bash
source scripts/env.sh
for case_name in clean leading front middle; do
  python scripts/study.py prepare --case "$case_name"
  python scripts/study.py solve --case "$case_name"
  python scripts/settle.py --case "$case_name"
done
python scripts/analyze.py --settled
julia +1.13.0 --project=. scripts/analyze_surface.jl
```

生の格子・ソルバ出力は`runs/`，小容量の診断・表面Cp・図は`results/`に保存する．再解析・再作図は最後の2コマンドで行う．入力設定と格子のhash，収束判定，力の変動幅，壁面y+を`pilot_summary.json`に記録する．圧力CSVは無次元座標・Cp，図中の速度は主流速度に対する比である．

最初に適応CFLで5000反復し，その保存場を初期値としてCFL=5の一定値で最大600反復する．後段は`runs/settled_*`に保存し，親の格子・反復履歴・再開場のhashも記録する．前段だけの診断には`python scripts/analyze.py`を使う．

同じ入力・ソルバ・出力のhashがそろう完了計算は再利用する．別の条件，壊れた出力，ソルバ失敗を完了計算として再利用しない．解析時にも実行記録を照合し，新しい入力と古い出力の組合せを拒否する．初期試行には導入前の記録があり，実行記録の有無を診断に明記する．

`pilot_checks_passed`がfalseなら，収束した結果として位置間の順位を決めない．trueでも本番の結論には格子・領域依存性と実験照合を追加する．

- [問い・式・境界・数値条件と判定](docs/method.md)
- [今回の到達点と次の検証](docs/progress.md)
- [出典・参照元と利用条件](docs/sources.md)
- [AI提案と確認方法](docs/ai_decisions.md)
- [形状の比較](results/geometry_comparison.png)
- [試行の圧力](results/pilot_pressure.png)，[流れ](results/pilot_flow.png)，[収束](results/pilot_convergence.png)

## 参照

- [授業の最終プロジェクト](https://t2lab-it.github.io/thermofluid-exercise-2026/assignments/final-project.html)
- [SU2](https://su2code.github.io/)
- [UIUC Clark Y座標](https://m-selig.ae.illinois.edu/ads/coord/clarky.dat)
- [Gmsh](https://gmsh.info/)

独自コードはMIT License．外部ソフトウェア・データは各出典の利用条件に従う．
