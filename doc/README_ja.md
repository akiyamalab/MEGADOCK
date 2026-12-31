# MEGADOCK 4.2.0 コマンドガイド

[English](README.md)

本ガイドでは、MEGADOCKの実行方法と付属ツールの使い方を説明します。ビルドの手順は[ビルドガイド](BUILD_ja.md)をご覧ください。

以下のコマンドは、リポジトリのルートディレクトリで実行してください。サンプルのPDBファイルとジョブ表は[dataディレクトリ](../data/)にあります。

どの実行ファイルでも、`--version` または `-V` だけを指定すると、バージョンを確認できます。小文字の `-v` は、ボクセルの一辺の長さを指定するオプションです。

## 実行環境とコマンドの対応

| 実行環境 | 実行ファイル | 並列化方式 |
| --- | --- | --- |
| [単一ノードのGPU](#単一ノードでの実行) | `megadock-gpu` | CUDA、OpenMP |
| [単一ノードのCPU](#単一ノードでの実行) | `megadock` | OpenMP |
| [GPUクラスタ](#複数ノードでの実行) | `megadock-gpu-dp` | CUDA、OpenMP、MPI |
| [CPUクラスタ](#複数ノードでの実行) | `megadock-dp` | OpenMP、MPI |

プロセスごとのスレッド数は[OpenMPの設定](#スレッド数の設定)で調整できます。

| 付属ツール | 用途 |
| --- | --- |
| `decoygen` | [ドッキング結果からのデコイ生成](#デコイの生成) |
| `block` | [レセプターの特定の残基をブロック](#残基のブロック) |
| `ppiscore` | [タンパク質間相互作用の予測](#タンパク質間相互作用の予測) |

## 単一ノードでの実行

レセプターの構造ファイルを `-R`、リガンドの構造ファイルを `-L` で指定します。`-o` には結果の出力先となるファイル名を指定してください。

### 付属データでの実行例

お使いの環境に合わせて、GPU版またはCPU版のどちらかを実行してください。

```sh
# GPU版
./megadock-gpu -R data/1gcq_r.pdb -L data/1gcq_l.pdb -o data/1gcq_r-1gcq_l.out

# CPU版
./megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb -o data/1gcq_r-1gcq_l.out
```

最新のソースコードからビルドした場合、`-G 1 -T 1 -t 1` を指定すると、既定でGPU向けに最適化したFFT点数表を使います。点数表を使わない場合は、環境変数 `MD_NATIVE_TABLE=0` を設定してください。CPUワーカーを追加すると、回転ごとの計算を各ワーカーに振り分けるため、この点数表は使いません。詳しくは、ビルドガイドの「[FFTの選択](BUILD_ja.md#fftの選択)」をご覧ください。

### PDBx/mmCIF形式の入力

最新のソースコードからビルドすると、CPU版とGPU版のどちらでも、PDB形式とテキストのPDBx/mmCIF形式を直接読み込めます。mmCIFファイルの拡張子には `.cif` または `.mmcif` を使ってください。大文字と小文字は区別しません。`.gz` ファイルはあらかじめ展開してください。追加のライブラリやPDB形式への変換は不要です。

```sh
./megadock -R receptor.cif -L ligand.mmcif -o dock.out
./decoygen pose.cif ligand.mmcif dock.out 1
```

レセプターとリガンドで異なる形式を指定できます。MPI版のジョブ表でも両形式を混在させられます。

mmCIFでは、最初の `_atom_site` にある最初のモデルの全鎖を使います。水素原子を除き、別配座や `HETATM` の原子も計算に含めます。特定の鎖だけを使う場合や、溶媒や別配座を除きたい場合は、あらかじめ入力ファイルを整えてください。

原子名と残基名には `auth_atom_id` と `auth_comp_id` を優先し、欠けている値はそれぞれ `label_atom_id` と `label_comp_id` で補います。両形式とも、原子型の判定には別配座の記号を使いません。PDBの17列目に記号があると原子型を正しく判定できない問題を修正したため、該当するPDBファイルでは4.2.0とスコアが変わる場合があります。

ドッキング計算では異方性変位パラメータを使いません。`decoygen` と [`block`](#残基のブロック) は、PDBの `ANISOU` と `SIGUIJ`、mmCIFの `_atom_site_anisotrop` と `_atom_site.aniso_*` を出力から除きます。`adp_type` または `thermal_displace_type` の値が `Uani` か `Bani` の場合は、その値を `?`（不明）に変更します。占有率と等方性B因子は保持します。

### ドッキングのオプション

| 必須オプション | 入力 |
| --- | --- |
| `-R [filename]` | レセプターの構造ファイル（PDBまたはmmCIF） |
| `-L [filename]` | リガンドの構造ファイル（PDBまたはmmCIF） |

| 任意オプション | 既定値 | 説明 |
| --- | --- | --- |
| `-o [filename]` | `レセプター名-リガンド名.out` | 出力ファイル名を指定します。省略すると、各入力ファイル名からディレクトリと拡張子を除き、ハイフンでつないだ名前に `.out` を付けます。 |
| `-O` | 無効 | 詳細な結果を `.detail` と `.csv` にも出力します。 |
| `-N [integer]` | `2000` | すべての回転を通じて、上位何件の候補を出力するかを指定します。 |
| `-t [integer]` | `1` | 回転ごとに上位何件の候補を残すかを指定します。 |
| `-F [integer]` | `0` | 1軸あたりのFFT点数を指定します。`0` で自動選択します。手動で設定する場合は、入力構造が収まる正の偶数を指定してください。 |
| `-G [integer]` | 認識したGPU数 | 使用するGPU数の上限を指定します。`0` を指定するとCPUのみで実行します。 |
| `-T [integer]` | OpenMPの上限 | GPUを担当するワーカーも含めて、ワーカー数の上限を指定します。 |
| `-v [float]` | 1.2 Å | ボクセルの一辺の長さを指定します。 |
| `-D` | 無効 | 回転の刻みを既定の15°（3,600通り）から6°（54,000通り）に変更します。 |
| `-r [integer]` | `3600` | 回転数を `1`、`3`、`24`、`360`、`3600`、`54000` から選びます。 |
| `-e [float]` | `1.0` | 静電相互作用項の重みを指定します。 |
| `-d [float]` | `1.0` | 疎水性相互作用項の重みを指定します。 |
| `-a [float]` | `-45.0` | rPSCでレセプターのコア領域に与えるペナルティを指定します。 |
| `-b [float]` | `1.0` | rPSCでリガンドのコア領域に与えるペナルティを指定します。 |
| `-f [1/2/3]` | `3` | スコア関数を選びます。`1` はrPSCのみ、`2` はrPSC + Elec、`3` はrPSC + Elec + RDEです。 |
| `-h` | | ヘルプを表示します。 |

出力できる候補数の上限は、回転数に `-t` の値を掛けた数です。例えば `-r 24 -t 3` の場合は、`-N` に72を超える値を指定しても、出力は最大72件です。

## 複数ノードでの実行

MPI版では、ジョブ表に記載した複数のドッキング計算を並列に実行します。ランク0がジョブを割り当て、残りのランクが計算を担当するため、少なくとも2ランクが必要です。次の例では、4ランクのうち3ランクが計算を担当します。

```sh
# GPUクラスタ
mpirun -n 4 ./megadock-gpu-dp -tb data/SAMPLE.table

# CPUクラスタ
mpirun -n 4 ./megadock-dp -tb data/SAMPLE.table
```

GPU版では、ジョブスケジューラを使って各ワーカーにGPUを割り当ててください。各ワーカーが使用できるのは、そのプロセスから認識できるGPUです。

### MPI版のオプション

| オプション | 既定値 | 説明 |
| --- | --- | --- |
| `-tb [filename]` | 必須 | ドッキングのジョブ表（`.table`）を指定します。 |
| `-lg [filename]` | `master.log` | ランク0が出力するログのファイル名を指定します。 |
| `-rt [integer]` | `0` | 再試行の回数を指定します。従来の再試行処理では、すべてのジョブが完了していても `MPI_Abort` が呼ばれる場合があるため、既定値の `0` をおすすめします。 |

### ジョブ表の書式

ジョブ表はテキストファイルで作成します。先頭の `TITLE` 行にジョブ名、`PARAM` 行に全ジョブに共通の[ドッキングオプション](#ドッキングのオプション)を記述してください。続けて、1行に1件ずつジョブを記述し、各列をタブで区切ります。`PARAM` 行の `$1` と `$2` には、それぞれ各ジョブの第1列と第2列の値が入ります。

付属の[data/SAMPLE.table](../data/SAMPLE.table)では、2つのPDBファイルを組み合わせて4件のジョブを定義しています。

```text
TITLE=sample jobs
PARAM=-R $1 -L $2 -O
data/1gcq_r.pdb	data/1gcq_r.pdb
data/1gcq_r.pdb	data/1gcq_l.pdb
data/1gcq_l.pdb	data/1gcq_r.pdb
data/1gcq_l.pdb	data/1gcq_l.pdb
```

## スレッド数の設定

環境変数 `OMP_NUM_THREADS` で、プロセスごとのOpenMPスレッド数を設定します。ワーカー数をさらに制限したい場合は `-T` を指定してください。

```sh
# 単一のプロセスで8スレッドを使います
export OMP_NUM_THREADS=8
./megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb -o sample.out

# Open MPIでプロセスごとに8スレッドを使います
mpirun -n 4 -x OMP_NUM_THREADS=8 ./megadock-dp -tb data/SAMPLE.table
```

## デコイの生成

ドッキング結果の `.out` ファイルでは、先頭4行がヘッダで、5行目以降に候補が1行に1件ずつ記録されます。各行には、リガンドの回転角3成分、レセプターの中心を基準とした並進量3成分（ボクセル単位）、ドッキングスコアが並びます。

`decoygen` を使うと、指定した順位の候補に合わせて元のリガンドを回転・並進し、その座標を元のリガンドと同じ形式で保存できます。

リガンドがmmCIF形式の場合は、[出力先に `.cif` または `.mmcif` を指定します](#pdbxmmcif形式の入力)。出力には最初のモデルの `_atom_site` だけが含まれ、複数文字の鎖IDや元の構造に含まれる水素原子も保持されます。複合体を表示するには、レセプターと出力したリガンドを分子ビューアでそれぞれ開いてください。以下の例で使う `cat` による連結はPDB形式専用です。

### 1位の候補の出力

リポジトリのルートディレクトリで、次のコマンドを括弧ごとまとめて実行してください。CPU版と `decoygen` をビルドし、付属のPDBファイルを使ってドッキング計算を行います。

実行のたびに新しい出力ディレクトリを作成し、画面にその名前を表示します。途中でコマンドが失敗すると処理が停止するため、以前の `dock.out` を誤って使う心配はありません。

```sh
(
  set -e
  make cpu
  run=$(mktemp -d ./megadock-decoys.XXXXXX)
  printf '%s\n' "$run"
  OMP_NUM_THREADS=2 ./megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb \
    -r 24 -N 10 -o "$run/dock.out"
  ./decoygen "$run/lig.1.pdb" data/1gcq_l.pdb "$run/dock.out" 1
  cat data/1gcq_r.pdb "$run/lig.1.pdb" > "$run/decoy.1.pdb"
)
```

`decoygen` には、次の順に4つの引数を渡してください。ファイル名は角括弧で囲まずに指定します。

| 順番 | 指定例 | 内容 |
| --- | --- | --- |
| 1 | `"$run/lig.1.pdb"` | 回転・並進後のリガンドを保存するPDBファイルです。2つの入力ファイルとは異なる新しいパスを指定してください。 |
| 2 | `data/1gcq_l.pdb` | ドッキング計算で `-L` に指定した元のリガンドのPDBファイルです。 |
| 3 | `"$run/dock.out"` | 同じ計算で `-o` に指定したドッキング結果のファイルです。 |
| 4 | `1` | 出力する候補の順位を1から数えて指定します。上の例では候補が10件あるので、1から10までの値を指定できます。 |

最後に `cat` で、レセプターと回転・並進後のリガンドを1つにまとめ、複合体の構造を `decoy.1.pdb` に保存します。`decoygen` にレセプターを渡す必要はありません。

### すべての候補の出力

すべての候補について複合体の構造を出力するには、上の例の `./decoygen` と `cat` の2行を次のループに置き換えてください。ヘッダを除いて実際の候補数を数えるので、出力件数が既定の2,000件より少なくても使えます。

```sh
count=$(awk 'NR > 4 && NF {n++} END {print n+0}' "$run/dock.out")
for i in $(seq 1 "$count")
do
  ./decoygen "$run/lig.$i.pdb" data/1gcq_l.pdb "$run/dock.out" "$i"
  cat data/1gcq_r.pdb "$run/lig.$i.pdb" > "$run/decoy.$i.pdb"
done
```

## 残基のブロック

Python 3スクリプト `block` を使うと、レセプターの特定の残基をブロックできます。ファイルの内容から非圧縮のPDB形式とPDBx/mmCIF形式を自動判定し、指定した残基の名前を `BLK` に変更して、入力と同じ形式で標準出力に書き出します。指定範囲外の残基も含め、すべての[異方性変位パラメータ](#pdbxmmcif形式の入力)を出力から除きます。

引数には、レセプターのファイル名、鎖ID、残基番号のリストをこの順に指定してください。残基番号は空白を入れずにカンマで区切ります。ハイフンで範囲を指定すると両端も含まれます。例えば `182-186` は182番から186番までの5残基を表します。

```sh
./block data/1gcq_r.pdb B 182-186,189,195-198,204 > blocked.pdb
```

mmCIFでは、`AA` のように複数文字の鎖IDも指定できます。ドッキング計算に使う出力ファイルには、`.cif` または `.mmcif` の拡張子を付けてください。

```sh
./block receptor.cif AA 182-186,189 > blocked.cif
./megadock -R blocked.cif -L ligand.mmcif -o dock.out
```

mmCIFの `_atom_site` 表では、鎖IDに `auth_asym_id`、残基番号に `auth_seq_id` を優先して使います。欠けている値はそれぞれ `label_asym_id` と `label_seq_id` で補います。残基名を示す `auth_comp_id` と `label_comp_id` の両方がある場合は、どちらも更新します。

`block` はすべてのモデルで該当する残基を変更します。mmCIFを使ったドッキング計算では、最初の `_atom_site` 表の最初のモデルだけを使います。

該当する残基が1つもない場合は、座標を出力せず、標準エラー出力にメッセージを表示します。この場合の終了コードは0以外です。

## タンパク質間相互作用の予測

`ppiscore` は、MEGADOCKの `.out` ファイルからタンパク質間相互作用の評価値（PPIスコア `E`）を計算します。Python 3の標準ライブラリだけで動作し、Perlは不要です。`./ppiscore` の引数は従来と同じです。

[ZRANK1](http://zdock.umassmed.edu/software/)の利用は任意です。スコアを直接読み取るため、デコイのPDBファイルを用意する必要はありません。

### 再順位付けを行わない場合

次の例では、24通りの回転それぞれについて上位3件を残し、合計72件の候補を出力して評価します。既定の3,600通りの回転で `-t 3` を使い、すべての候補を評価する場合は、`-N 10800` を指定し、`ppiscore` の第2引数にも `10800` を指定してください。

```sh
(
  set -e
  make cpu
  run=$(mktemp -d ./megadock-ppi.XXXXXX)
  printf '%s\n' "$run"
  OMP_NUM_THREADS=2 ./megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb \
    -r 24 -t 3 -N 72 -o "$run/dock.out"
  ./ppiscore "$run/dock.out" 72
)
```

第2引数には、評価に使う候補数を指定します。出力された候補数を超えない正の整数を指定してください。

`ppiscore` は、1位の候補のMEGADOCKスコアから、評価対象とする候補全体の平均スコアを引き、その差を母標準偏差で割ります。この値（zスコア）が `E` です。

評価対象が1件だけの場合や、すべての候補のMEGADOCKスコアが同じ場合は、母標準偏差が0になるため、`E` を計算できません。コマンドラインでは従来どおり `!!zero divided error!!` と表示されます。

### 外部スコアで再順位付けを行う場合

第3引数に外部スコアのファイルを指定すると、候補を選ぶ順番を変えられます。例えば `./ppiscore dock.out 72 scores.tsv` では、`scores.tsv` のスコアを使って順位を付けます。必ず対象の `dock.out` に対応するファイルを用意してください。

- ヘッダなしのタブ区切りファイルを用意してください。`.out` の先頭4行を除き、すべての候補を元の順番のまま1行に1件ずつ記載します。
- 第1列にはラベルを記載します。候補との対応は行の位置で決まります。第2列には有限の数値を記載してください。値が小さい候補ほど上位になります。
- 外部スコアは順位付けにだけ使います。zスコアの計算には、元の `.out` の各候補の第7列にあるMEGADOCKスコアを使います。別の手法で得たスコアも同じ形式で読み込めますが、順位や `E` はZRANK1を使った場合と異なることがあります。

### PythonからPPIスコアを計算する場合

リポジトリのルートディレクトリでPython 3を起動してください。次の例では、同じディレクトリに72件以上の候補を含む `dock.out` があるとします。上の実行例で作成したファイルを使う場合は、画面に表示されたディレクトリ内の `dock.out` へのパスを指定してください。

```python
from ppiscore import calculate_ppiscore

score = calculate_ppiscore('dock.out', 72)
print(score)
```

対応する外部スコアファイルも同じディレクトリにある場合は、`calculate_ppiscore('dock.out', 72, 'scores.tsv')` で再順位付けできます。どちらの場合も、関数は表示用に丸める前の `E` を `float` 型で返します。入力が不正な場合や評価対象のスコアの分散が0の場合は `ValueError`、ファイルにアクセスできない場合は `OSError` が発生します。

### 水素原子の扱い

MEGADOCKは、ドッキング用の構造ファイルを読み込む際に、水素と判定した原子を除外します。判定にはPDBの元素欄（77～78列）またはmmCIFの `_atom_site.type_symbol` を優先し、元素の情報がない場合は標準的な原子名を使います。原子名だけでは判定が難しい場合は、元素を明記してください。

`decoygen` は元のリガンドの座標を変換しますが、水素は付加しません。`ppiscore` は座標を読み込みません。外部ツールで再順位付けを行う場合は、そのツールの入力要件をご確認ください。

詳しくは、[PPIスコアの解説](http://www.bi.cs.titech.ac.jp/megadock/ppi.html)と以下の文献をご覧ください。

## 参考文献

- Masahito Ohue, Takehiro Shimoda, Shuji Suzuki, Yuri Matsuzaki, Takashi Ishida, Yutaka Akiyama. MEGADOCK 4.0: an ultra-high-performance protein-protein docking software for heterogeneous supercomputers. Bioinformatics, 30(22), 3281-3283, 2014.

- Masahito Ohue, Yuri Matsuzaki, Nobuyuki Uchikoga, Takashi Ishida, Yutaka Akiyama. MEGADOCK: An all-to-all protein-protein interaction prediction system using tertiary structure data. Protein and Peptide Letters, 21(8), 766-778, 2014.

- Takehiro Shimoda, Takashi Ishida, Shuji Suzuki, Masahito Ohue, Yutaka Akiyama. MEGADOCK-GPU: An accelerated protein-protein docking calculation on GPUs. In Proc. ACM-BCB 2013 (ParBio Workshop 2013), 884-890, 2013.

- Yuri Matsuzaki, Nobuyuki Uchikoga, Masahito Ohue, Takehiro Shimoda, Toshiyuki Sato, Takashi Ishida, Yutaka Akiyama. MEGADOCK 3.0: A high-performance protein-protein interaction prediction software using hybrid parallel computing for petascale supercomputing environments. Source Code for Biology and Medicine, 8(1): 18, 2013.

- Masahito Ohue, Yuri Matsuzaki, Takashi Ishida, Yutaka Akiyama. Improvement of the Protein-Protein Docking Prediction by Introducing a Simple Hydrophobic Interaction Model: an Application to Interaction Pathway Analysis. Lecture Note in Bioinformatics 7632 (In Proc. of PRIB 2012), 178-187, Springer Heidelberg, 2012.

## 問い合わせ先

- [megadock@bi.c.titech.ac.jp](mailto:megadock@bi.c.titech.ac.jp)
- [MEGADOCK公式サイト](http://www.bi.cs.titech.ac.jp/megadock)
