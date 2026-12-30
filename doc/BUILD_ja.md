# MEGADOCK 4.2.0 ビルドガイド

[English](BUILD.md) · [概要](../README_ja.md) · [コマンドガイド](README_ja.md)

CPU版とGPU版は、いずれもリポジトリに含まれる独自のFFT実装を使う。FFTWやcuFFTとのリンク、CUDA Samplesのヘッダは不要である。CPU版のみを使う場合はCUDAのインストールも不要である。

## 必要な環境

| 項目 | CPU版 | GPU版 | CPU＋MPI版 | GPU＋MPI版 |
| --- | :---: | :---: | :---: | :---: |
| x86-64 Linux、C++17、OpenMP | 必須 | 必須 | 必須 | 必須 |
| GNU Make 4.3以上、Python 3.9以上 | 必須 | 必須 | 必須 | 必須 |
| CUDA Toolkit（`nvcc`、CUDAランタイム） | 不要 | 必須 | 不要 | 必須 |
| MPI開発用ヘッダ、`mpicxx` | 不要 | 不要 | 必須 | 必須 |

ビルド時にPythonの標準ライブラリを使ってCPU用のC++コードを生成する。付属の `block` はPython 3、`ppiscore` はPerlで動作する。`src/contact.py` はビルドには使用しない。

Ubuntu 24.04で開発ツールをインストールする例を示す。

```sh
sudo apt-get update
sudo apt-get install build-essential python3 git
# MPI版をビルドする場合のみ追加する
sudo apt-get install openmpi-bin libopenmpi-dev
```

GPU版をビルドする場合は、対象GPUとホストコンパイラの両方に対応する[CUDA Toolkit](https://developer.nvidia.com/cuda-toolkit)を用意する。コンパイルはGPUのないマシンでも行える。GPUでの実行には、対応するNVIDIAドライバが必要である。

## ビルド対象の選択

```sh
git clone https://github.com/akiyamalab/MEGADOCK.git
cd MEGADOCK
```

リポジトリのルートディレクトリで、目的に応じて以下のいずれかを実行する。引数なしの `make` は単一ノード用のGPU版をビルドする。CUDAを使わない環境では `make cpu` または `make USE_GPU=0` を選ぶ。

| コマンド | ルートディレクトリに生成される実行ファイル |
| --- | --- |
| `make -j2` または `make -j2 gpu SM=75` | `megadock-gpu` |
| `make -j2 cpu` | `megadock` |
| `make -j2 mpi-cpu` | `megadock-dp` |
| `make -j2 mpi-gpu SM=75` | `megadock-gpu-dp` |
| `make -j2 all SM=75` | `megadock` と `megadock-gpu` |
| `make tools` | `decoygen` と `calcrg` |

本体をビルドすると `decoygen` と `calcrg` も生成される。ルートディレクトリの実行ファイルは `bin/` 内のファイルへのシンボリックリンクである。別の場所にインストールする場合は `bin/` 内の実体をコピーする。

`make clean` は `work/build/` 以下のビルド生成物と実行ファイル、シンボリックリンクを削除する。`make allclean` は旧版のオブジェクトファイル用ディレクトリも削除する。

### バージョンの確認

本体の4種類の実行ファイルは、いずれも `--version` または `-V` を単独で指定するとバージョンを表示する。たとえば `./megadock --version` の出力は `MEGADOCK 4.2.0` である。この確認には入力ファイルやGPUは不要である。MPI版はランク0だけが出力し、バージョンの確認は1ランクでも行える。

### CPU版を起動できない場合

単一ノードのCPU版は `make cpu` でビルドし、リポジトリのルートで `./megadock -h` を実行する。ビルドしてもカレントディレクトリは `PATH` に追加されない。`megadock-dp` はMPI版の実行ファイルである。

`libfftw3f.so.3` が見つからないというエラーが出る場合は、旧版の実行ファイルを使っている可能性がある。4.2.0のソースからビルドし直し、`./megadock --version` で確認する。

## ビルド時の設定

| 変数 | 既定値 | 用途 |
| --- | --- | --- |
| `USE_GPU` | `1` | ターゲット省略時にGPU版（`1`）かCPU版（`0`）を選ぶ |
| `USE_MPI` | `0` | ターゲット省略時にMPIを使う場合は `1` にする |
| `CXX` | `g++` | C++コンパイラとCUDAのホストコンパイラ |
| `MPICXX` | `mpicxx` | MPIドライバのコンパイルと最終リンクに使うコンパイララッパー |
| `PYTHON` | `python3` | CPU用コードの生成に使うPythonインタプリタ |
| `CUDA_HOME` | `nvcc` の場所から推定 | `include/`、`bin/`、`lib64/` を含むCUDA Toolkitのルート |
| `NVCC` | `PATH` 上の `nvcc` または `CUDA_HOME/bin/nvcc` | CUDAコンパイラ |
| `SM` | `75` | 対象GPUの計算能力。T4の場合は `75` または `sm_75` |
| `MD_SMALL_BUILD` | `0` | `1` でCPUのSIMDコード生成を80点と128点に限定し、開発時のビルドを短縮する |

生成したFFTカーネルのコンパイルには数分かかる場合がある。メモリに余裕がない場合は、同時に実行するジョブ数を `-j1` に減らす。CUDA Toolkitの場所とホストコンパイラを明示してGPU版をビルドする例を示す。

```sh
make -j2 gpu SM=75 CUDA_HOME=/usr/local/cuda CXX=g++-12
```

`CXX` を変更してMPI版をビルドする場合は、そのコンパイラに対応したMPIラッパーを選ぶ。実行時には、GPU版で `libcudart`、MPI版でMPIランタイムを読み込めるようにする。CUDA Toolkitを `/usr/local/cuda` にインストールした場合は、必要に応じて `/usr/local/cuda/lib64` を共有ライブラリの検索パスに加える。

## サンプルの実行

ビルドした実行ファイルに対応するコマンドを選ぶ。CPU版とGPU版は24回転を計算して上位10件を出力する。MPI版の例ではジョブ表を読み込み、各ペアについて3回転を計算して上位1件を出力する。

```sh
OMP_NUM_THREADS=2 ./megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb \
  -r 24 -N 10 -o cpu.out

MD_NATIVE_TABLE=1 ./megadock-gpu -G 1 -T 1 -t 1 \
  -R data/1gcq_r.pdb -L data/1gcq_l.pdb -r 24 -N 10 -o gpu.out

OMP_NUM_THREADS=1 mpiexec -n 2 ./megadock-dp -tb data/SAMPLE.table -r 3 -N 1
OMP_NUM_THREADS=1 mpiexec -n 2 ./megadock-gpu-dp -tb data/SAMPLE.table -r 3 -N 1
```

MPIでの計算には、ジョブを分配するランクが1つ、計算を担うランクが1つ以上必要である。サンプルのジョブ表はリポジトリのルートからの相対パスを使っている。その他の使用例は[コマンドガイド](README_ja.md)を参照のこと。

## FFTの選択

### CPU版

ビルド時にAVX2とAVX-512のカーネルを生成し、実行時にCPUが対応する命令セットを選ぶ。AVX2版はFMAを、AVX-512版はさらにAVX-512FとAVX-512DQを必要とする。必要な命令セットが使えない場合や、指定したFFT点数に対応するカーネルがない場合は、スカラー版の混合基数FFTを使う。

`MD_HOST_SIMD=0` でスカラー版を、対応CPUでは `MD_HOST_ISA=avx2` でAVX2版を確認できる。OpenMPは回転ごとの計算を並列化する。ワーカー数を増やすと、3次元格子の保持に必要なメモリが増える場合がある。

### GPU版

GPU版は特定の点数に最適化したカーネルと汎用の混合基数FFTを備える。GPUメモリの許す範囲で、最大1,024点までの偶数に対応する。CPU版、GPU版ともに `-F 0` でFFT点数を自動選択する。正の値を明示する場合は、入力構造を収められる大きさの偶数を指定する。FFTのメモリ使用量は各軸の点数の3乗に比例する。

GPU 1基、ワーカー1つ、`-t 1` の条件で `MD_NATIVE_TABLE=1` を設定すると、空間格子を維持したまま、80〜256点の候補から選んだFFT点数までゼロ埋めする。正の点数を `-F` で指定した場合や、`-O` で詳細出力を有効にした場合は、この自動調整を行わない。Tesla T4では128〜256点の一部に専用の最適化を施している。

GPU版で `-t` に2以上を指定した場合は、並列集約の各ブロックで候補を1件ずつ残し、その中から上位を選ぶ。浮動小数点演算の丸め誤差により、スコアや僅差の候補の順位が変わる場合がある。

## 旧版からの移行

- `make` の既定値は旧版と同じ `USE_GPU=1`、`USE_MPI=0` である。
- `USE_GPU` と `USE_MPI` は従来どおりそれぞれ `0` または `1` で指定できる。`make cpu` のようにターゲットを明示した場合は、そちらが優先される。
- `CPPCOMPILER`、`MPICOMPILER`、`CUDA_INSTALL_PATH`、`SM_VERSIONS` も使用できる。新規スクリプトでは、順に `CXX`、`MPICXX`、`CUDA_HOME`、`SM` を使用する。
- 既存のビルドスクリプトから `FFTW_INSTALL_PATH`、`CUDA_SAMPLES_PATH`、`-lfftw3f`、`-lcufft` の指定を削除する。Colab用の `make -f Makefile.colab` も共通のMakefileを使用し、既定でGPU版をビルドする。
- 旧版から切り替えた場合は再ビルドする。CPU版とGPU版はC++とCUDAのソースコード、およびCPU用FFTライブラリを共有する。

## テスト

### CPU版

```sh
make -j2 test
make -j2 check
```

`make test` は付属サンプル、スカラーFFT、引数の処理、元素欄を省略したPDBの読み込み、`decoygen` を確認する。Perlが使える場合は、外部スコアファイルの有無を切り替えて `ppiscore` もテストする。

`make check` はFFTの数値検証を行う。数値検証にはAVX2とFMA、または上記のAVX-512の実行条件を満たすCPUが必要である。

### MPI版

```sh
make -j2 mpi-cpu
python3 tests/mpi_smoke.py
```

テストには3ランクを起動できるMPI環境が必要である。

### GPU版

```sh
make -j2 cpu gpu SM=75
python3 tests/cli.py --gpu
```

実機テストには単一ノード用のCPU版とGPU版の両方、および使用可能なCUDAデバイスが必要である。GPUのないビルド環境でも、CUDAランタイムがあればGPU版のCPU実行経路を確認できる。

```sh
python3 tests/cli.py --gpu-host-only
make -j2 mpi-gpu SM=75
python3 tests/mpi_smoke.py --binary ./megadock-gpu-dp --gpu-host-only
```

`tests/check_fft_blocks.py` と `tests/check_{x,y,z}6.py` は、合成データを使って一部のCUDAカーネルの演算と添字計算をCPU上で検証する。GPU上の実行は検証対象に含まれない。
