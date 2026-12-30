# MEGADOCK 4.2.0

[English](README.md)

MEGADOCKは、高速フーリエ変換（FFT）を用いてタンパク質間のドッキング計算を行うソフトウェアである。CPUとNVIDIA GPUに対応し、ノード内ではOpenMPで並列計算を行う。複数ノードでは、ジョブ表に記載したタンパク質ペアの計算をMPIで分配できる。

[![ライセンス CC BY-NC 4.0](https://img.shields.io/badge/License-CC%20BY--NC%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by-nc/4.0/)
![ビルド状況](https://github.com/akiyamalab/MEGADOCK/workflows/Build%20containers/badge.svg?branch=master)

## 4.2.0での変更点

CPU版とGPU版の両方に独自のFFT実装を導入した。FFTW、cuFFT、CUDA Samplesは不要である。

- CPU版はCUDAをインストールしていない環境でもビルド・実行できる。
- GPU版のビルドにはCUDA Toolkit、GPUでの実行には対応するNVIDIAドライバが必要である。
- MPI版のビルドには、MPIの開発用ヘッダとC++コンパイララッパー（`mpicxx`）も必要である。

## GPU版の性能

NVIDIA Tesla T4を1基使用した比較で、4.2.0向けに開発したGPU版はドッキング計算を約3.5倍高速化した。271ペアの合計ドッキング時間は2,665.88秒から761.99秒に短縮された。起動から終了までの実時間の合計は2,808.77秒から888.57秒となり、3.16倍の高速化であった。

Protein-Protein Docking Benchmark 5.5の結合状態（bound）の構造271ペアを用い、各ペアにつき3,600回転、`-G 1 -T 1 -t 1` で計測した。[旧版](https://github.com/akiyamalab/MEGADOCK/commit/87c8432494e0b05daaa17f191c15a56a6840a42d)と最適化した開発版を別々のColab T4セッションで各ペア1回ずつ実行し、合計時間の比から高速化率を求めた。開発版では `MD_NATIVE_TABLE=1` を有効にし、検証用の出力も記録した。高速化率はGPU、FFT点数、入力構造によって異なる。

## クイックスタート

x86-64 Linux上で、GNU Make 4.3以上、Python 3.9以上、OpenMP対応のC++17コンパイラを用意する。ソースコードの取得方法と必要なパッケージは[ビルドガイド](doc/BUILD_ja.md)を参照のこと。以下のコマンドはリポジトリのルートディレクトリで実行する。

### GPUを使う場合

`make` の既定値は `USE_GPU=1`、`USE_MPI=0` であり、単一ノード用のGPU版と付属ツールをビルドする。既定のコンパイル対象はNVIDIA T4（`SM=75`）である。別のGPUを使う場合は、計算能力に合わせて `make -j2 SM=80` のように指定する。

```sh
make -j2
./megadock-gpu --version
MD_NATIVE_TABLE=1 ./megadock-gpu -G 1 -T 1 -t 1 \
  -R data/1gcq_r.pdb -L data/1gcq_l.pdb -r 24 -N 10 -o gpu.out
```

### CPUのみを使う場合

CUDAを使わずにCPU版をビルドするには、`make cpu` または `make USE_GPU=0` を実行する。

```sh
make -j2 cpu
./megadock --version
OMP_NUM_THREADS=2 ./megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb -r 24 -N 10 -o cpu.out
```

いずれの例も、付属の構造データを使って24通りの回転を調べ、上位10件を `gpu.out` または `cpu.out` に出力する。`-r 24` を省略すると、既定の3,600通りの回転を調べる。`make test` ではCPU版のサンプル計算、引数の処理、出力の互換性を確認できる。

### ビルド対象の一覧

| 実行環境 | ビルドコマンド | 実行ファイル |
| --- | --- | --- |
| GPU＋OpenMP | `make gpu SM=75` | `./megadock-gpu` |
| CPU＋OpenMP | `make cpu` | `./megadock` |
| GPU＋MPI＋OpenMP | `make mpi-gpu SM=75` | `./megadock-gpu-dp` |
| CPU＋MPI＋OpenMP | `make mpi-cpu` | `./megadock-dp` |

## ドキュメント

- [ビルドガイド](doc/BUILD_ja.md)　コンパイラの指定、旧版からの移行、FFTの設定、動作テスト
- [コマンドガイド](doc/README_ja.md)　実行例、オプション、MPIジョブ表、付属ツール
- [Dockerイメージのビルドと実行（英語）](doc/README_for_docker.md)
- [Docker Hub](https://hub.docker.com/r/akiyamalab/megadock/)

## 参考文献

1. Masahito Ohue, Takehiro Shimoda, Shuji Suzuki, Yuri Matsuzaki, Takashi Ishida, Yutaka Akiyama. [MEGADOCK 4.0: an ultra-high-performance protein-protein docking software for heterogeneous supercomputers](https://doi.org/10.1093/bioinformatics/btu532). *Bioinformatics*, 30(22), 3281-3283, 2014.
2. Masahito Ohue, Yuri Matsuzaki, Nobuyuki Uchikoga, Takashi Ishida, Yutaka Akiyama. [MEGADOCK: An all-to-all protein-protein interaction prediction system using tertiary structure data](https://doi.org/10.2174/09298665113209990050). *Protein and Peptide Letters*, 21(8), 766-778, 2014.

## 旧バージョン

[MEGADOCKのアーカイブ](http://www.bi.cs.titech.ac.jp/megadock/archives/)

## ライセンス

MEGADOCKのライセンスはCC BY-NC 4.0である。詳細は[LICENSE](LICENSE)を参照のこと。

本ソフトウェアおよびその派生物を営利目的で利用するには、事前に正式な許諾を得る必要がある。商用利用を検討する場合は、東京工業大学発ベンチャーの[Ahead Biocomputing, Co. Ltd.](https://ahead-biocomputing.co.jp/en/)が提供する有償ライセンスについて開発元に問い合わせること。

## 研究助成

本研究の一部は、JSPS科研費 基盤研究（A）（課題番号24240044）の助成を受けたものである。

---

Copyright © 2014-2026 Akiyama Laboratory, Institute of Science Tokyo, All Rights Reserved.
