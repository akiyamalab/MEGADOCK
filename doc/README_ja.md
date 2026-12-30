# MEGADOCK 4.2.0 コマンドガイド

[English](README.md)

本ガイドでは、MEGADOCKの実行方法と付属ツールの使い方を説明する。各実行ファイルの作成方法は[ビルドガイド](BUILD_ja.md)を参照のこと。以下の例では、リポジトリのルートディレクトリでコマンドを実行する。サンプルのPDBファイルとジョブ表は[dataディレクトリ](../data/)に収録されている。

4種類の実行ファイルはいずれも、`--version` または `-V` だけを指定するとバージョンを表示する。小文字の `-v` はボクセルの一辺の長さを指定するオプションである。

## 実行環境とコマンドの対応

| 実行環境 | 実行ファイル | 並列化方式 |
| --- | --- | --- |
| [単一ノードのGPU](#単一ノードでの実行) | `megadock-gpu` | CUDA、OpenMP |
| [単一ノードのCPU](#単一ノードでの実行) | `megadock` | OpenMP |
| [GPUクラスタ](#複数ノードでの実行) | `megadock-gpu-dp` | CUDA、OpenMP、MPI |
| [CPUクラスタ](#複数ノードでの実行) | `megadock-dp` | OpenMP、MPI |

各プロセスのスレッド数は[OpenMPの設定](#スレッド数の設定)で調整できる。

| 付属ツール | 用途 |
| --- | --- |
| `decoygen` | [ドッキング結果からのデコイ生成](#デコイの生成) |
| `block` | [レセプターの特定の残基をブロック](#残基のブロック) |
| `ppiscore` | [タンパク質間相互作用の予測](#タンパク質間相互作用の予測) |

## 単一ノードでの実行

レセプターとリガンドのPDBファイルをそれぞれ `-R`、`-L` で指定する。`-o` は出力先のファイル名を指定する。実行環境に合わせて、次のいずれかを実行する。

### 付属データでの実行例

```sh
# GPU版
./megadock-gpu -R data/1gcq_r.pdb -L data/1gcq_l.pdb -o data/1gcq_r-1gcq_l.out

# CPU版
./megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb -o data/1gcq_r-1gcq_l.out
```

1基のGPUで最適化済みのFFT点数表を使うには、環境変数 `MD_NATIVE_TABLE=1` を設定し、`-G 1 -T 1 -t 1` を指定する。CPUワーカーを追加すると、各ワーカーに回転の計算を分配するため、異なる実装が選ばれる場合がある。詳細はビルドガイドの「[FFTの選択](BUILD_ja.md#fftの選択)」を参照のこと。

### ドッキングのオプション

| 必須オプション | 入力 |
| --- | --- |
| `-R [filename]` | レセプターのPDBファイル |
| `-L [filename]` | リガンドのPDBファイル |

| 任意オプション | 既定値 | 説明 |
| --- | --- | --- |
| `-o [filename]` | `レセプター名-リガンド名.out` | 出力ファイル名。省略時には各入力ファイル名からディレクトリと拡張子を除いて組み合わせる |
| `-O` | 無効 | 詳細な結果を `.detail` および `.csv` にも出力する |
| `-N [integer]` | `2000` | 全回転を通じて出力する上位候補の数 |
| `-t [integer]` | `1` | 各回転で保持する上位候補の数 |
| `-F [integer]` | `0` | 1軸あたりのFFT点数。`0` は自動選択。手動で指定する場合は、入力構造が収まる正の偶数とする |
| `-G [integer]` | 認識したGPU数 | 使用するGPU数の上限。`0` はCPUのみで実行する |
| `-T [integer]` | OpenMPの上限 | GPU担当分を含むワーカー数の上限 |
| `-v [float]` | 1.2 Å | ボクセルの一辺の長さ |
| `-D` | 無効 | 回転の刻みを既定の15°（3,600通り）から6°（54,000通り）に変更する |
| `-r [integer]` | `3600` | 回転数。`1`、`3`、`24`、`360`、`3600`、`54000` から選択する |
| `-e [float]` | `1.0` | 静電相互作用項の重み |
| `-d [float]` | `1.0` | 疎水性相互作用項の重み |
| `-a [float]` | `-45.0` | rPSCにおけるレセプターのコア領域のペナルティ |
| `-b [float]` | `1.0` | rPSCにおけるリガンドのコア領域のペナルティ |
| `-f [1/2/3]` | `3` | スコア関数。`1` はrPSCのみ、`2` はrPSC + Elec、`3` はrPSC + Elec + RDE |
| `-h` | | ヘルプを表示する |

出力できる候補数の上限は、回転数と `-t` の値の積である。例えば `-r 24 -t 3` の場合、`-N` に72を超える値を指定しても出力は最大72件となる。

## 複数ノードでの実行

MPI版はジョブ表に記載した複数のドッキング計算を並列に処理する。ランク0がジョブを割り当て、残りのランクが計算を担当するため、少なくとも2ランクが必要である。次の例では4ランクのうち3ランクが計算を担当する。

```sh
# GPUクラスタ
mpirun -n 4 ./megadock-gpu-dp -tb data/SAMPLE.table

# CPUクラスタ
mpirun -n 4 ./megadock-dp -tb data/SAMPLE.table
```

GPU版では、ジョブスケジューラで各ワーカーにGPUを割り当てる。各ワーカーは、そのプロセスから認識できるGPUを使用する。

### MPI版のオプション

| オプション | 既定値 | 説明 |
| --- | --- | --- |
| `-tb [filename]` | 必須 | ドッキングのジョブ表（`.table`） |
| `-lg [filename]` | `master.log` | ランク0が出力するログのファイル名 |
| `-rt [integer]` | `0` | 再試行回数。従来の再試行処理では全ジョブが完了しても `MPI_Abort` が呼ばれる場合があるため、既定値の `0` を推奨する |

### ジョブ表の書式

ジョブ表はテキストファイルである。先頭の `TITLE` 行にジョブ名、`PARAM` 行に共通の[ドッキングオプション](#ドッキングのオプション)を記述する。以降は1行を1ジョブとし、列をタブで区切る。`PARAM` 内の `$1`、`$2` には、各行の第1列、第2列の値がそれぞれ入る。

付属の[data/SAMPLE.table](../data/SAMPLE.table)では、2つのPDBファイルを組み合わせて4件のジョブを定義している。

```text
TITLE=sample jobs
PARAM=-R $1 -L $2 -O
data/1gcq_r.pdb	data/1gcq_r.pdb
data/1gcq_r.pdb	data/1gcq_l.pdb
data/1gcq_l.pdb	data/1gcq_r.pdb
data/1gcq_l.pdb	data/1gcq_l.pdb
```

## スレッド数の設定

環境変数 `OMP_NUM_THREADS` でプロセスごとのOpenMPスレッド数を設定する。`-T` でワーカー数をさらに制限できる。

```sh
# 単一プロセスで8スレッドを使用する
export OMP_NUM_THREADS=8
./megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb -o sample.out

# Open MPIで各プロセスに8スレッドを設定する
mpirun -n 4 -x OMP_NUM_THREADS=8 ./megadock-dp -tb data/SAMPLE.table
```

## デコイの生成

ドッキング結果の `.out` ファイルには、先頭4行のヘッダに続いて候補が1行に1件ずつ記録される。各行の内容はリガンドの回転角3成分、レセプターの中心を基準とした並進量3成分（ボクセル単位）、ドッキングスコアである。`decoygen` は指定した順位の回転と並進を元のリガンドの座標に適用する。

### 第1位の候補を出力する

次のブロック全体をリポジトリのルートディレクトリで実行する。CPU版と `decoygen` をビルドし、付属のPDBファイルを使って新しいディレクトリに結果を出力する。ディレクトリ名は画面に表示される。途中でコマンドが失敗すると処理を中断するため、以前の `dock.out` を誤って使うことがない。

```sh
(
  set -e
  make -j2 cpu
  run=$(mktemp -d ./megadock-decoys.XXXXXX)
  printf '%s\n' "$run"
  OMP_NUM_THREADS=2 ./megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb \
    -r 24 -N 10 -o "$run/dock.out"
  ./decoygen "$run/lig.1.pdb" data/1gcq_l.pdb "$run/dock.out" 1
  cat data/1gcq_r.pdb "$run/lig.1.pdb" > "$run/decoy.1.pdb"
)
```

`decoygen` の4つの引数は順番が決まっている。ファイル名を角括弧で囲む必要はない。

| 順番 | 指定例 | 内容 |
| --- | --- | --- |
| 1 | `"$run/lig.1.pdb"` | 回転・並進後のリガンドを出力するPDBファイル。2つの入力ファイルと異なる新しいパスを指定する |
| 2 | `data/1gcq_l.pdb` | 今回のドッキング計算で `-L` に指定した元のリガンドのPDBファイル |
| 3 | `"$run/dock.out"` | 同じ計算で `-o` に指定したドッキング結果ファイル |
| 4 | `1` | 1から始まる順位。上の例では10件を出力するため、1から10までを指定できる |

最後の `cat` で、付属のレセプターと回転・並進後のリガンドを合わせた複合体を `decoy.1.pdb` に保存する。レセプターは `decoygen` の引数には含めない。

### 全候補を出力する

すべての候補の複合体を生成する場合は、上のブロック内の `./decoygen` と `cat` の2行を次のループに置き換える。ヘッダを除いた実際の候補数を数えるため、出力が既定の2,000件より少ない場合にも使える。

```sh
count=$(awk 'NR > 4 && NF {n++} END {print n+0}' "$run/dock.out")
for i in $(seq 1 "$count")
do
  ./decoygen "$run/lig.$i.pdb" data/1gcq_l.pdb "$run/dock.out" "$i"
  cat data/1gcq_r.pdb "$run/lig.$i.pdb" > "$run/decoy.$i.pdb"
done
```

## 残基のブロック

Python 3スクリプト `block` は、レセプターの指定した残基の名前を `BLK` に変更し、変更後のPDBデータを標準出力に書き出す。対象はレセプター側の残基に限られる。

引数は順にPDBファイル、鎖ID、残基番号のリストである。残基番号は空白を入れずにカンマで区切る。ハイフンは両端を含む範囲を表し、`182-186` は182番から186番までの5残基を指定する。

```sh
./block data/1gcq_r.pdb B 182-186,189,195-198,204 > blocked.pdb
```

## タンパク質間相互作用の予測

Perlスクリプト `ppiscore` は、MEGADOCKの `.out` ファイルからタンパク質間相互作用の評価値（PPIスコア `E`）を計算する。[ZRANK1](http://zdock.umassmed.edu/software/)の利用は任意である。スコアを直接読み取るため、デコイのPDBファイルは不要である。

### 再順位付けを行わない場合

次の例では24通りの回転について各回転の上位3件を保持し、合計72件を出力して評価する。既定の3,600回転で `-t 3` を指定して全候補を評価する場合は、`-N 10800` を指定し、`ppiscore` の第2引数も `10800` とする。

```sh
(
  set -e
  make -j2 cpu
  run=$(mktemp -d ./megadock-ppi.XXXXXX)
  printf '%s\n' "$run"
  OMP_NUM_THREADS=2 ./megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb \
    -r 24 -t 3 -N 72 -o "$run/dock.out"
  ./ppiscore "$run/dock.out" 72
)
```

第2引数は評価に使う候補数である。2以上かつ出力された候補数以下の整数を指定する。選んだ候補のMEGADOCKスコアがすべて同じ場合は評価値を定義できない。`ppiscore` は、選択した候補の先頭のスコアから、選択した候補群の平均値を引き、同じ候補群の母標準偏差で割った値（zスコア）を `E` として出力する。

### 外部スコアで再順位付けを行う場合

第3引数にファイルを追加すると、候補の選択順を変えられる。例えば `./ppiscore dock.out 72 scores.tsv` は `scores.tsv` のスコアを使って順位を付ける。この形式を使う場合は、必ず対象の `dock.out` に対応するファイルを用意する。

- ヘッダなしのタブ区切りファイルとする。`.out` の先頭4行を除く全候補について、元の順番のまま1候補につき1行を記載する。
- 第1列はラベルである。候補との対応は行の位置で決まる。第2列に有限の数値を記載し、値が小さい候補ほど上位となる。
- 外部スコアの用途は順位付けに限られる。zスコアの計算には元の `.out` の各候補の第7列にあるMEGADOCKスコアを使う。別の手法でも同じ形式のファイルを読み込めるが、順位や `E` はZRANK1を使った場合と異なる可能性がある。

### 水素原子の扱い

MEGADOCKはドッキング入力の読み込み時に、水素と判定した原子を除外する。PDBの元素欄（77～78列）を優先し、元素欄がないか空欄の場合は標準的な原子名から判定する。判定が曖昧な場合は元素欄を明記する。`decoygen` は元のリガンドの座標を変換し、水素を付加しない。`ppiscore` は座標を読み込まない。外部ツールで再順位付けを行う場合は、そのツールの入力要件を確認する。

詳細は[PPIスコアの解説](http://www.bi.cs.titech.ac.jp/megadock/ppi.html)および以下の文献を参照のこと。

## 参考文献

- Masahito Ohue, Takehiro Shimoda, Shuji Suzuki, Yuri Matsuzaki, Takashi Ishida, Yutaka Akiyama. MEGADOCK 4.0: an ultra-high-performance protein-protein docking software for heterogeneous supercomputers. Bioinformatics, 30(22), 3281-3283, 2014.

- Masahito Ohue, Yuri Matsuzaki, Nobuyuki Uchikoga, Takashi Ishida, Yutaka Akiyama. MEGADOCK: An all-to-all protein-protein interaction prediction system using tertiary structure data. Protein and Peptide Letters, 21(8), 766-778, 2014.

- Takehiro Shimoda, Takashi Ishida, Shuji Suzuki, Masahito Ohue, Yutaka Akiyama. MEGADOCK-GPU: An accelerated protein-protein docking calculation on GPUs. In Proc. ACM-BCB 2013 (ParBio Workshop 2013), 884-890, 2013.

- Yuri Matsuzaki, Nobuyuki Uchikoga, Masahito Ohue, Takehiro Shimoda, Toshiyuki Sato, Takashi Ishida, Yutaka Akiyama. MEGADOCK 3.0: A high-performance protein-protein interaction prediction software using hybrid parallel computing for petascale supercomputing environments. Source Code for Biology and Medicine, 8(1): 18, 2013.

- Masahito Ohue, Yuri Matsuzaki, Takashi Ishida, Yutaka Akiyama. Improvement of the Protein-Protein Docking Prediction by Introducing a Simple Hydrophobic Interaction Model: an Application to Interaction Pathway Analysis. Lecture Note in Bioinformatics 7632 (In Proc. of PRIB 2012), 178-187, Springer Heidelberg, 2012.

## 問い合わせ先

- [megadock@bi.c.titech.ac.jp](mailto:megadock@bi.c.titech.ac.jp)
- [MEGADOCK公式サイト](http://www.bi.cs.titech.ac.jp/megadock)
