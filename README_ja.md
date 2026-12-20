# 有限の四元数ゲージ回転子網における三重項輸送と一重項・三重項間の干渉

Muacca · DPPUv8 Paper 16 · **v1** · 初版 2026-12-20

## 要旨

スピン三重項がどこへ移動するか、また、一重項に対するその位相がどう変化するかを、単一の励起帯で同時に記述できるだろうか。本稿では、局所的な $`Q_8`$ ゲージ拘束の下にある、状態空間を切り詰めた $`SU(2)`$ 回転子を8頂点の網上で調べる。局所回転の後に内環の向かい合う二辺の結合を2.5%弱めると、後半の三つの時間窓のいずれでも、最も強く応答する外側の辺が入れ替わる。中央の窓では、送信点の反対側の脚の応答が **52.04ポイントから1.72ポイント** に低下する。

対称化した二つの有限行列について、6頂点が占有された最短被覆に由来する帯の正準生成子の展開が $`t=1/16`$ で収束することを証明する。二次から十次まで、調べたすべての偶数次で、2配置・3窓の計6例すべてについて応答が最大の脚を正しく予測できた。全ハミルトニアンから得た共通の準備状態、二次写像、静止残余を用いると、調べた次数のうち、次数選択に使った両配置で四つの精度基準を初めてすべて満たすのは**八次**であった。八次近似における後半の二乗平均平方根（RMS）誤差は、どの脚でも **0.159ポイント以下**、一重項と三重項の干渉を捉える複素信号で **0.0255以下** である。

応答が最大の脚の入れ替わりは、四つの三重項の間の準位分裂で説明できる。一方、位相誤差の大きさを左右する主な要因は、一重項を基準とした平均周波数である。受信信号に含まれる弱い高周波成分には帯外の状態が関わる。三つの有限グラフで、全作用の固有対から構成した二系列の帯間コヒーレンス項を差し引くと、指定した負の周波数区間に残る複素係数のノルムは、いずれも元の **0.43%未満** となる。

[英語版PDF](DPPUv8-paper16.pdf)・[英語LaTeX原稿](LaTeX/main.tex)・[参考文献](REFERENCES.md)・[変更履歴](CHANGELOG.md)

## 本文と付録

- [第1節　序論](DPPUv8-paper16_sec01.md)
- [第2節　四元数ゲージ回転子網とその孤立帯](DPPUv8-paper16_sec02.md)
- [第3節　初期状態の準備、二つの読み出しと精度基準](DPPUv8-paper16_sec03.md)
- [第4節　正準生成子と八次有効ハミルトニアン](DPPUv8-paper16_sec04.md)
- [第5節　同じ近似で捉える輸送と位相](DPPUv8-paper16_sec05.md)
- [第6節　三重項の準位分裂と一重項を基準とする平均周波数](DPPUv8-paper16_sec06.md)
- [第7節　八次近似の精度を制限するもの](DPPUv8-paper16_sec07.md)
- [第8節　有効空間に四つの状態を加える](DPPUv8-paper16_sec08.md)
- [第9節　三つのグラフにおける帯間の周波数とその重み](DPPUv8-paper16_sec09.md)
- [第10節　考察と結論](DPPUv8-paper16_sec10.md)
- [付録A　行列要素・測定の規約・数値検算](DPPUv8-paper16_appA.md)
- [付録B　正準展開の収束](DPPUv8-paper16_appB.md)
- [付録C　四つのモード・中間時刻のパルス・帯間ギャップ](DPPUv8-paper16_appC.md)
- [付録D　次数の選択と事前に予測を固定した転用試験](DPPUv8-paper16_appD.md)
- [付録E　縮約した記述と追加の対照計算](DPPUv8-paper16_appE.md)
- [付録F　数値検算と再現性](DPPUv8-paper16_appF.md)

## データとコードの利用

[Version 1の配布資料](README.md)には、縮約した有限行列、検出器の波形、数値表、検算・作図用のプログラムを収録した。入力と検査の範囲は[付録F.4](DPPUv8-paper16_appF.md#secF-4)に示す。[データと規約](data/README.md)・[数値表と各列の定義](data/tables/README.md)・[実行環境](requirements.txt)

Python 3.12.10でこのフォルダを作業ディレクトリとして、次のコマンドを実行する。順に依存パッケージを導入し、位相基準、八次予測の精度、平均周波数置換の診断、付録Bの整数不等式を検査する。

~~~sh
python -m pip install -r requirements.txt
python -I -B script/check_axis.py
python -I -B script/check_accuracy.py
python -I -B script/check_mean.py
python -I -B script/certificate.py
~~~

次のコマンドは、縮約行列から準備状態と主帯を求め直し、二次から十次までの各偶数次の予測、転用試験の対照、八次の平均周波数置換を再計算する。比較対象となる全作用の長時間波形と、帯外解析に用いたスペクトルの抜粋は同梱データを利用する。

~~~sh
python -I -B script/recompute.py
~~~

[日本語版の図10点](LaTeX/figures/ja/)を再生成するには、以下を実行する。最初の2行は `LaTeX/figures/` にある英語版の数値図7点のPDFを上書きする。同梱のPDFを使う場合は最後の行だけを実行すればよい。この行は数値図のPDF 6点とLaTeX原稿内の図3点を使い、図4だけは右端の目盛りに余白を取って同じデータから描き直す。画像はPNG形式で新しいディレクトリまたは空のディレクトリに出力する。生成には pdfLaTeX と Poppler の `pdftoppm` を使う。

~~~sh
python -I -B script/band_figures.py
python -I -B script/signal_figures.py
python -I -B script/markdown_figures.py --output figures_ja_new
~~~

[英語版PDFの組版](README.md#building-the-article)・[ライセンス](LICENSE)

## 謝辞

2026年12月に、数値解析と検算、結果と構成案のレビュー、英語原稿と図の作成を支援した Claude Opus 5.5、Gemini 4 Neon、GPT Astra 6.3、Grok 4.7 に感謝する。内容と残る誤りの責任は著者にある。

本研究は非公式の共同プロジェクト **DPPU**（**D**onut-like topology, **P**lanck-scale compactness, **P**recession dynamics, **U**niverse）の中で進めた。
