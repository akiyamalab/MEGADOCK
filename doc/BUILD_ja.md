# MEGADOCK 4.2.0 ビルドガイド

[English](BUILD.md) · [概要](../README_ja.md) · [コマンドガイド](README_ja.md)

このガイドでは、MEGADOCKのソースコードの取得から、ビルド、サンプルを使った動作確認までの手順を説明します。

MEGADOCK 4.2.0では、CPU版とGPU版の両方に独自の高速フーリエ変換（FFT）を実装しています。FFTWやcuFFTをリンクする必要はなく、CUDA Samplesのヘッダも不要です。CPU版だけを使う場合は、CUDAをインストールする必要もありません。

## 必要な環境

| 項目 | CPU版 | GPU版 | CPU＋MPI版 | GPU＋MPI版 |
| --- | :---: | :---: | :---: | :---: |
| x86-64 Linux、C++17、OpenMP | 必須 | 必須 | 必須 | 必須 |
| GNU Make 4.3以上、Python 3.9以上 | 必須 | 必須 | 必須 | 必須 |
| CUDA Toolkit（`nvcc`、CUDAランタイム） | 不要 | 必須 | 不要 | 必須 |
| MPI開発用ヘッダ、`mpicxx` | 不要 | 不要 | 必須 | 必須 |

ビルド時にCPU向けのC++コードを生成するスクリプトと、付属ツールの `block`、`ppiscore` は、いずれもPython 3の標準ライブラリだけで動作します。Perlや追加のPythonパッケージは必要ありません。`src/contact.py` はビルドには使いません。

Ubuntu 24.04では、次のコマンドで開発ツールをインストールできます。

```sh
sudo apt-get update
sudo apt-get install build-essential python3 git
# MPI版をビルドする場合のみ、次のコマンドも実行してください
sudo apt-get install openmpi-bin libopenmpi-dev
```

GPU版をビルドする場合は、お使いのGPUとホストコンパイラの両方に対応した[CUDA Toolkit](https://developer.nvidia.com/cuda-toolkit)をインストールしてください。GPUを搭載していないマシンでもビルドできます。GPUで計算を実行するマシンには、対応するNVIDIAドライバが必要です。

## ビルド対象の選択

まず、ソースコードを取得し、リポジトリのルートディレクトリに移動します。

```sh
git clone https://github.com/akiyamalab/MEGADOCK.git
cd MEGADOCK
```

次の表から、お使いの環境に合うコマンドを選んで実行してください。`make` だけを実行すると、単一ノード用のGPU版をビルドします。CUDAを使わない場合は、`make cpu` または `make USE_GPU=0` でCPU版をビルドできます。

| コマンド | ルートディレクトリに生成される実行ファイル |
| --- | --- |
| `make -j2` または `make -j2 gpu SM=75` | `megadock-gpu` |
| `make -j2 cpu` | `megadock` |
| `make -j2 mpi-cpu` | `megadock-dp` |
| `make -j2 mpi-gpu SM=75` | `megadock-gpu-dp` |
| `make -j2 all SM=75` | `megadock` と `megadock-gpu` |
| `make tools` | `decoygen` と `calcrg` |

MEGADOCK本体をビルドすると、付属ツールの `decoygen` と `calcrg` も同時にビルドされます。ルートディレクトリに作成されるのは、`bin/` 内の実行ファイルへのシンボリックリンクです。別の場所にインストールする場合は、`bin/` から実行ファイルをコピーしてください。

`ppiscore` コマンドを別の場所で使う場合は、リポジトリのルートディレクトリにある `ppiscore` と `ppiscore.py` の2つを、同じディレクトリにコピーしてください。

`make clean` を実行すると、`work/build/` 内のビルド生成物、`bin/` 内の実行ファイル、ルートディレクトリのシンボリックリンクを削除できます。旧版のオブジェクトファイルを格納したディレクトリもまとめて削除する場合は、`make allclean` を使ってください。

### バージョンの確認

本体の4種類の実行ファイルは、どれも `--version` または `-V` だけを指定するとバージョンを表示します。たとえば、CPU版で `./megadock --version` を実行すると、`MEGADOCK 4.2.0` と表示されます。

バージョンの確認には、入力ファイルもGPUも必要ありません。MPI版でも1ランクで確認できます。複数のランクで実行した場合は、ランク0だけがバージョンを表示します。

### CPU版を起動できない場合

単一ノードでCPU版を使う場合は、リポジトリのルートディレクトリで `make cpu` を実行し、続けて `./megadock -h` でヘルプが表示されるか確認してください。ビルドしても現在のディレクトリは `PATH` に追加されないため、コマンドの先頭に `./` を付けてください。なお、`megadock-dp` はMPI版の実行ファイルです。

`libfftw3f.so.3` が見つからないというエラーが出る場合は、旧版の実行ファイルを使っている可能性があります。4.2.0のソースコードからビルドし直し、`./megadock --version` でバージョンを確認してください。

## ビルド時の設定

| 変数 | 既定値 | 用途 |
| --- | --- | --- |
| `USE_GPU` | `1` | ビルド対象を省略したときに、GPU版（`1`）とCPU版（`0`）のどちらをビルドするかを指定します。 |
| `USE_MPI` | `0` | ビルド対象を省略したときにMPI版をビルドするには、`1` を指定します。 |
| `CXX` | `g++` | C++コンパイラを指定します。CUDAのホストコンパイラにも同じものを使います。 |
| `MPICXX` | `mpicxx` | MPIドライバのコンパイルと最終リンクに使うコンパイララッパーを指定します。 |
| `PYTHON` | `python3` | CPU向けのコード生成に使うPythonインタプリタを指定します。 |
| `CUDA_HOME` | `nvcc` の場所から推定 | `include/`、`bin/`、`lib64/` を含むCUDA Toolkitのルートディレクトリを指定します。 |
| `NVCC` | `PATH` 上の `nvcc` または `CUDA_HOME/bin/nvcc` | CUDAコンパイラを指定します。 |
| `SM` | `75` | お使いのGPUのCompute Capabilityに合わせて指定します。たとえば、T4では `75` または `sm_75` を指定します。 |
| `MD_SMALL_BUILD` | `0` | `1` にすると、CPU向けのSIMDコードを80点と128点のFFTに限って生成し、開発時のビルド時間を短縮できます。 |

生成したFFTカーネルのコンパイルには、数分かかることがあります。メモリが不足する場合は、`-j2` を `-j1` に変更して、ビルドのジョブを1つずつ実行してください。

次の例では、CUDA Toolkitのインストール先とホストコンパイラを指定して、GPU版をビルドします。

```sh
make -j2 gpu SM=75 CUDA_HOME=/usr/local/cuda CXX=g++-12
```

MPI版のビルドで `CXX` を変更する場合は、`MPICXX` にも、そのコンパイラに対応するMPIラッパーを設定してください。

GPU版の実行には `libcudart` が、MPI版の実行にはMPIランタイムが必要です。たとえば、CUDA Toolkitを `/usr/local/cuda` にインストールした場合は、必要に応じて `/usr/local/cuda/lib64` を共有ライブラリの検索パスに追加してください。

## サンプルの実行

ビルドした実行ファイルに合わせて、次のいずれかのコマンドを実行してください。単一ノード用の例では、CPU版とGPU版のどちらもリガンドの向きを24通り調べ、スコアの高い順に10件の候補を出力します。MPI版の例では、ジョブ表の各ペアについてリガンドの向きを3通り調べ、最もスコアの高い候補を1件ずつ出力します。

```sh
OMP_NUM_THREADS=2 ./megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb \
  -r 24 -N 10 -o cpu.out

MD_NATIVE_TABLE=1 ./megadock-gpu -G 1 -T 1 -t 1 \
  -R data/1gcq_r.pdb -L data/1gcq_l.pdb -r 24 -N 10 -o gpu.out

OMP_NUM_THREADS=1 mpiexec -n 2 ./megadock-dp -tb data/SAMPLE.table -r 3 -N 1
OMP_NUM_THREADS=1 mpiexec -n 2 ./megadock-gpu-dp -tb data/SAMPLE.table -r 3 -N 1
```

MPI版でドッキング計算を行うには、少なくとも2ランクが必要です。ランク0がジョブを割り当て、残りのランクが計算を担当します。サンプルのジョブ表では、リポジトリのルートディレクトリからの相対パスで入力ファイルを指定しています。ほかの実行例は[コマンドガイド](README_ja.md)をご覧ください。

## FFTの選択

CPU版とGPU版のどちらでも、`-F 0` を指定すると、MEGADOCKが入力構造に合わせて1軸あたりのFFTの点数を自動で選びます。手動で指定する場合は、入力構造が収まる大きさの正の偶数を選んでください。3次元FFTに必要なメモリ容量は、1軸あたりの点数の3乗に比例します。

### CPU版

CPU版では、ビルド時にAVX2用とAVX-512用のFFTカーネルを生成し、実行時にお使いのCPUに合ったものを自動で選びます。AVX2版にはAVX2とFMAが、AVX-512版にはさらにAVX-512FとAVX-512DQが必要です。CPUが必要な命令セットに対応していない場合や、指定した点数に対応するカーネルがない場合は、スカラー版の混合基数FFTを使います。

スカラー版の動作を確認するには、環境変数 `MD_HOST_SIMD=0` を設定してください。AVX2とFMAに対応したCPUでは、`MD_HOST_ISA=avx2` を設定してAVX2版を試すこともできます。

OpenMPを使って、リガンドの向きごとに計算を並列化します。ワーカー数を増やすと、3次元格子のデータを保持するために、より多くのメモリが必要になることがあります。

### GPU版

GPU版では、特定の点数に最適化したFFTカーネルと、汎用の混合基数FFTを使い分けます。GPUメモリに収まる範囲で、1軸あたり最大1,024点までの偶数を指定できます。Tesla T4向けには、128〜256点のうち一部の点数に対して、さらに最適化したカーネルを用意しています。

最適化したFFT点数表を使うには、環境変数 `MD_NATIVE_TABLE=1` を設定し、実行時に `-G 1 -T 1 -t 1` を指定してください。この設定では、GPUを1基、ワーカーを1つ使い、各回転で最もスコアの高い候補を1件残します。

自動選択した点数が80〜256点の範囲にあるときは、空間格子の大きさを変えずに、FFTの点数だけを表に合わせて調整します。点数を増やす場合は、追加した部分をゼロで埋めます。

`-F` で正の点数を指定した場合や、`-O` で詳細出力を有効にした場合は、この自動調整を行いません。

`-t` に2以上を指定すると、GPU版では並列処理の各ブロックで最もスコアの高い候補を1件ずつ残し、その中から上位の候補を選びます。浮動小数点演算の丸め誤差によって、スコアがわずかに変わったり、スコアの近い候補の順位が入れ替わったりすることがあります。

## 旧版からの移行

旧版から4.2.0に切り替えたら、ソースコードからビルドし直してください。CPU版とGPU版は、C++とCUDAのソースコードに加え、CPU用のFFTライブラリも共有しています。

- `make` の既定値は、旧版と同じく `USE_GPU=1`、`USE_MPI=0` です。どちらの変数にも、従来どおり `0` または `1` を指定できます。`make cpu` のようにビルド対象を明示すると、そちらが優先されます。
- ビルドスクリプトに `FFTW_INSTALL_PATH`、`CUDA_SAMPLES_PATH`、`-lfftw3f`、`-lcufft` の指定が残っている場合は、削除してください。
- Google Colabで `make -f Makefile.colab` を実行した場合も、共通のMakefileを使います。既定ではGPU版をビルドします。

旧版の変数名も引き続き使えます。新しくビルドスクリプトを書く場合は、次の表の右側の変数名を使ってください。

| 旧版の変数名 | 4.2.0で推奨する変数名 |
| --- | --- |
| `CPPCOMPILER` | `CXX` |
| `MPICOMPILER` | `MPICXX` |
| `CUDA_INSTALL_PATH` | `CUDA_HOME` |
| `SM_VERSIONS` | `SM` |

## テスト

### CPU版

```sh
make -j2 test
make -j2 check
```

`make test` では、付属データを使ったドッキング計算、スカラー版FFTの動作、コマンドライン引数の処理、元素欄を省略したPDBファイルの読み込みを確認します。同じ構造をPDB形式とmmCIF形式で読み込んだときのドッキング結果と、`decoygen` で変換した座標も比較します。`ppiscore` は、外部スコアファイルを使う場合と使わない場合の両方でテストします。

`make check` では、FFTの計算結果を数値的に検証します。このテストには、AVX2版またはAVX-512版を実行できるCPUが必要です。

### MPI版

```sh
make -j2 mpi-cpu
python3 tests/mpi_smoke.py
```

このテストには、3ランクを同時に起動できるMPI環境が必要です。

### GPU版

```sh
make -j2 cpu gpu SM=75
python3 tests/cli.py --gpu
python3 tests/mmcif_input.py --binary ./megadock-gpu
```

GPUでテストを実行するには、単一ノード用のCPU版とGPU版の両方に加えて、利用可能なCUDA対応GPUが必要です。

GPUを搭載していないマシンでも、CUDAランタイムがあれば、次のコマンドでGPU版のプログラムがCPUだけで動作することを確認できます。最初のコマンドを実行する前に、上の例と同じように単一ノード用のCPU版とGPU版をビルドしておいてください。

```sh
python3 tests/cli.py --gpu-host-only
python3 tests/mmcif_input.py --binary ./megadock-gpu --gpu-host-only
make -j2 mpi-gpu SM=75
python3 tests/mpi_smoke.py --binary ./megadock-gpu-dp --gpu-host-only
```

`tests/check_fft_blocks.py` と `tests/check_{x,y,z}6.py` では、合成データを使い、一部のCUDAカーネルの演算と配列の添字計算をCPU上で検証します。これらのテストでは、GPU上での動作は確認できません。
