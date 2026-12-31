# MEGADOCK 4.2.0

[English](README.md)

MEGADOCKは、2つのタンパク質の立体構造から、両者がどのように結合するかを予測するドッキングソフトウェアです。高速フーリエ変換（FFT）を使って、2つのタンパク質の相対的な向きと位置を探索し、複合体の構造候補をスコアの高い順に出力します。

CPUとNVIDIA GPUに対応し、各ノード内ではOpenMPで計算を並列化します。多数のタンパク質ペアをまとめて計算する場合は、ジョブ表にペアを記載し、MPIを使って複数のノードに処理を分散できます。

[![ライセンス CC BY-NC 4.0](https://img.shields.io/badge/License-CC%20BY--NC%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by-nc/4.0/)
![ビルド状況](https://github.com/akiyamalab/MEGADOCK/workflows/Build%20containers/badge.svg?branch=master)

## 4.2.0での変更点

CPU版とGPU版の両方に独自のFFT実装を導入しました。これにより、FFTW、cuFFT、CUDA Samplesが不要になりました。

- CPU版は、CUDAをインストールせずにビルドして実行できます。
- GPU版のビルドにはCUDA Toolkitが必要です。GPUで実行するには、対応するNVIDIAドライバも必要です。
- MPI版をビルドする場合は、MPIの開発用ヘッダとC++コンパイララッパー（`mpicxx`）もご用意ください。

## GPU版の性能

NVIDIA Tesla T4を1基使い、タンパク質271ペアのドッキングにかかる時間を比較しました。4.2.0向けに最適化した開発版では、[旧版](https://github.com/akiyamalab/MEGADOCK/commit/87c8432494e0b05daaa17f191c15a56a6840a42d)に比べてドッキング計算が約3.5倍速くなりました。

| 計測区間（271ペアの合計） | 旧版 | 開発版 | 高速化率 |
| --- | ---: | ---: | ---: |
| ドッキング計算のみ | 2,665.88秒 | 761.99秒 | 3.50倍 |
| プログラムの起動から終了まで | 2,808.77秒 | 888.57秒 | 3.16倍 |

計測には、Protein-Protein Docking Benchmark 5.5に収録されている結合状態（bound）の構造を使いました。旧版と開発版のどちらでも `-G 1 -T 1 -t 1` を指定し、各ペアについてリガンドの向きを3,600通り調べました。開発版では `MD_NATIVE_TABLE=1` を設定し、検証用のデータも出力しました。

旧版と開発版は、Google Colabの別々のT4セッションで各ペアにつき1回ずつ実行しました。高速化率は、旧版の合計時間を開発版の合計時間で割った値です。実際の高速化率は、GPUの種類やFFTの点数、入力するタンパク質の構造によって異なります。

## クイックスタート

ここでは、付属のPDBファイルを使ってドッキング計算を試します。まず、x86-64版のLinux環境にGNU Make 4.3以上、Python 3.9以上、OpenMPに対応したC++17コンパイラを用意してください。ソースコードの取得方法や必要なパッケージについては、[ビルドガイド](doc/BUILD_ja.md)をご覧ください。

お使いの環境に合わせて、GPU版かCPU版のどちらかを選んでください。以下のコマンドは、リポジトリのルートディレクトリ（`Makefile` がある場所）で実行します。

### GPUを使う場合

`make` を実行すると、既定の設定（`USE_GPU=1`、`USE_MPI=0`）で単一ノード用のGPU版と付属ツールをビルドします。

次の例では、NVIDIA T4向けの既定値（`SM=75`）を使います。ほかのGPUをお使いの場合は、そのGPUのCompute Capabilityに合わせて `SM` を指定してください。たとえば、Compute Capabilityが8.0の場合は、最初の行を `make SM=80` に変更します。

```sh
make
./megadock-gpu --version
./megadock-gpu -G 1 -T 1 -t 1 \
  -R data/1gcq_r.pdb -L data/1gcq_l.pdb -r 24 -N 10 -o gpu.out
```

最新のソースコードからビルドした場合、上の実行例では既定で最適化済みのFFT点数表を使います。点数表を使わない場合は、環境変数 `MD_NATIVE_TABLE=0` を設定してください。

### CPUのみを使う場合

CPU版は `make cpu` または `make USE_GPU=0` でビルドできます。次の例では、OpenMPのスレッド数を2に設定して実行します。

```sh
make cpu
./megadock --version
OMP_NUM_THREADS=2 ./megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb -r 24 -N 10 -o cpu.out
```

### 計算結果の確認

どちらの例でも、動作確認のためにリガンドの向きを24通りに絞り、スコアの高い順に10件の候補を出力します。既定の3,600通りの向きで計算するには、`-r 24` を省略してください。

計算結果は、GPU版では `gpu.out`、CPU版では `cpu.out` に保存されます。各候補の立体構造を書き出す方法は、コマンドガイドの「[デコイの生成](doc/README_ja.md#デコイの生成)」をご覧ください。

`make test` を実行すると、CPU版でのサンプル計算に加えて、引数の処理や出力の互換性も確認できます。

### PDBx/mmCIF形式の入力

最新のソースコードからビルドすると、圧縮していない `.cif` と `.mmcif` を直接読み込めます。MPI版を含め、PDB形式とmmCIF形式を組み合わせて使えます。`decoygen` の出力にはリガンドと同じ形式を指定してください。

```sh
./megadock -R receptor.pdb -L ligand.cif -o dock.out
./decoygen pose.cif ligand.cif dock.out 1
```

レセプターの[特定の残基をブロックする](doc/README_ja.md#残基のブロック)には、`block` を使います。ファイルの内容からPDB形式とmmCIF形式を自動判定し、入力と同じ形式で標準出力に書き出します。

ドッキング計算では、`ANISOU` などの異方性変位パラメータを使いません。`decoygen` と `block` は、これらのデータを出力から除き、占有率と等方性B因子は保持します。詳しくは、コマンドガイドの「[PDBx/mmCIF形式の入力](doc/README_ja.md#pdbxmmcif形式の入力)」をご覧ください。

### ビルド対象の一覧

| 実行環境 | ビルドコマンド | 実行ファイル |
| --- | --- | --- |
| GPU＋OpenMP | `make gpu SM=75` | `./megadock-gpu` |
| CPU＋OpenMP | `make cpu` | `./megadock` |
| GPU＋MPI＋OpenMP | `make mpi-gpu SM=75` | `./megadock-gpu-dp` |
| CPU＋MPI＋OpenMP | `make mpi-cpu` | `./megadock-dp` |

## ドキュメント

- [ビルドガイド](doc/BUILD_ja.md)では、コンパイラの指定方法、旧版からの移行手順、FFTの設定、テスト方法を説明しています。
- [コマンドガイド](doc/README_ja.md)では、実行例を交えながら、各オプションの意味、MPIのジョブ表の書き方、付属ツールの使い方を説明しています。
- [Dockerイメージのビルドと実行（英語）](doc/README_for_docker.md)
- [Docker Hub](https://hub.docker.com/r/tonets/megadock)から、CPU版とGPU版のイメージを取得できます。

## 参考文献

1. Masahito Ohue, Takehiro Shimoda, Shuji Suzuki, Yuri Matsuzaki, Takashi Ishida, Yutaka Akiyama. [MEGADOCK 4.0: an ultra-high-performance protein-protein docking software for heterogeneous supercomputers](https://doi.org/10.1093/bioinformatics/btu532). *Bioinformatics*, 30(22), 3281-3283, 2014.
2. Masahito Ohue, Yuri Matsuzaki, Nobuyuki Uchikoga, Takashi Ishida, Yutaka Akiyama. [MEGADOCK: An all-to-all protein-protein interaction prediction system using tertiary structure data](https://doi.org/10.2174/09298665113209990050). *Protein and Peptide Letters*, 21(8), 766-778, 2014.

## 旧バージョン

過去のバージョンは、[MEGADOCKのアーカイブ](http://www.bi.cs.titech.ac.jp/megadock/archives/)から入手できます。

## ライセンス

MEGADOCKは、CC BY-NC 4.0のもとで公開しています。詳しくは[LICENSE](LICENSE)をご覧ください。

MEGADOCKやその派生物を営利目的で利用するには、事前に正式な許諾を得る必要があります。商用利用をご検討の方は、MEGADOCKの開発元までお問い合わせください。東京工業大学発ベンチャーの[Ahead Biocomputing, Co. Ltd.](https://ahead-biocomputing.co.jp/en/)が提供する有償ライセンスをご案内します。

## 研究助成

本研究の一部は、JSPS科研費の基盤研究（A）（課題番号24240044）の助成を受けて実施しました。

---

Copyright © 2014-2026 Akiyama Laboratory, Institute of Science Tokyo, All Rights Reserved.
