# MEGADOCK 4.2.0 command guide

[日本語](README_ja.md)

This guide describes the MEGADOCK command line and sample data.
See the [build guide](BUILD.md) to compile the CPU, GPU or MPI programs.

Use `--version` or `-V` alone to print the version of any of the four
programs. The lowercase `-v` option still sets the voxel size.

> Note: The sample input files (`.pdb`, `.table`) are stored in `data` directory.


## Section Link

Please select your target environment and check the command example.

| Type | Target Env.     | Binary             | Note 
|:----:|-----------------|--------------------| :-
|  (a) | [GPU cluster](#command-for-multiple-nodes-environment) | `megadock-gpu-dp`  | multiple nodes
|  (b) | [CPU cluster](#command-for-multiple-nodes-environment) | `megadock-dp`      | multiple nodes
|  (c) | [GPU node](#command-for-single-node-environment)      | `megadock-gpu`     | single node
|  (d) | [CPU node](#command-for-single-node-environment)      | `megadock`         | single node

Other Commands:

| Command    | Note
| :-         | :-
| `decoygen` | [Generate PDB or mmCIF files from docking output](#generate-decoy-from-docking-output)
| `block`    | [Blocking target residues](#blocking-target-residues)
| `ppiscore` | [Protein-Protein interaction prediction](#protein-protein-interaction-prediction)

----

# Command for Single Node Environment

Target Environments:

  - (c) Compile for GPU node (GPU)
  - (d) Compile for CPU node (only thread parallelization)

Pass the receptor and ligand structures to `-R` and `-L`, respectively.
Use `-o` for the output filename. Run the command for your build from the
repository root.

## Run the bundled sample

```sh
# (c) GPU single node
./megadock-gpu -R data/1gcq_r.pdb -L data/1gcq_l.pdb -o data/1gcq_r-1gcq_l.out

# (d) CPU single node
./megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb -o data/1gcq_r-1gcq_l.out
```

With `-G 1 -T 1 -t 1`, the current source build uses the optimized GPU FFT
length table by default. Set `MD_NATIVE_TABLE=0` to disable it. With extra
CPU workers, MEGADOCK distributes rotations across workers and skips the
table. See the [FFT settings](BUILD.md#fft-selection).

## PDBx/mmCIF input

The current source build reads PDB and text PDBx/mmCIF on CPU and GPU.
Use `.cif` or `.mmcif` (case-insensitive) for mmCIF. Decompress `.gz` files
first. The formats can differ between partners and between rows of an MPI
job table. No conversion or additional library is required.

```sh
./megadock -R receptor.cif -L ligand.mmcif -o dock.out
./decoygen pose.cif ligand.mmcif dock.out 1
```

MEGADOCK uses the first model in the first `_atom_site` table. It reads
all chains, including alternate positions and `HETATM` records, and skips
hydrogen for docking. Prepare the desired chains and remove any unwanted
solvent or alternate positions before docking. The reader uses
`auth_atom_id` and `auth_comp_id` for scoring, falling back to
`label_atom_id` and `label_comp_id` when the corresponding value is missing.
In both formats, alternate location IDs are excluded from atom type lookup.
This corrects the scoring of PDB records with a nonblank column 17 in 4.2.0.

Docking ignores anisotropic displacement parameters. `decoygen` and
[`block`](#blocking-target-residues) omit PDB `ANISOU` and `SIGUIJ` records,
the mmCIF `_atom_site_anisotrop` category and inline `_atom_site.aniso_*`
fields. If `adp_type` or `thermal_displace_type` specifies `Uani` or `Bani`,
the output uses `?` for that value. Occupancy and isotropic B factors are
preserved.

## Parameters for docking calculation

| Required            | Note
| :-------------------| :-
| `-R [filename]`     | receptor structure (PDB or mmCIF)
| `-L [filename]`     | ligand structure (PDB or mmCIF)


| Optional                  | default       | Note
| :------------------------ | :------------ | :-- 
| `-o [filename]`           | $R-$L.out     | output filename (output)
| `-O`                      |               | output docking detail files
| `-N [integer]`            | 2000          | set the number of output predictions
| `-t [integer]`            | 1             | set the number of predictions per rotation
| `-F [integer]`            |               | even FFT length, with 0 selecting automatic sizing
| `-G [integer]`            | visible GPUs   | limit the number of GPUs, or use 0 for CPU execution
| `-T [integer]`            | OpenMP limit   | cap the worker count, including GPU workers
| `-v [float]`              | 1.2 (angstrom)| set the voxel pitch size
| `-D`                      |               | set the 6 deg. (54000 angles) of rotational sampling (default to none, 15 deg. (3600 angles) of rotational sampling)
| `-r [integer]`            | 3600          | number of rotations (1, 3, 24, 360, 3600 or 54000)
| `-e [float]`              | 1.0           | set the electrostatics term ratio
| `-d [float]`              | 1.0           | set the hydrophobic term ratio
| `-a [float]`              | -45.0         | set the rPSC receptor core penalty
| `-b [float]`              | 1.0           | set the rPSC ligand core penalty
| `-f [1/2/3]`              | 3             | set function (1: rPSC only, 2: rPSC+Elec, 3: rPSC+Elec+RDE, default to 3)
| `-h`                      |               | show command help


----

# Command for Multiple Nodes Environment

Target Environments:

- (a) Compile for GPU cluster (GPU & MPI)
- (b) Compile for CPU cluster (MPI)

## Command example

```sh
# (a) GPU & MPI (e.g. 4 MPI processes)
mpirun -n 4 ./megadock-gpu-dp -tb data/SAMPLE.table

# (b) CPU & MPI (e.g. 4 MPI processes)
mpirun -n 4 ./megadock-dp -tb data/SAMPLE.table
```


Use at least two MPI ranks. Rank 0 schedules the jobs and the remaining
ranks process the table. For the GPU program, use the scheduler to assign
devices to the workers. Each worker sees the devices visible to its process.

## Parameters for parallel execution

| Required                     | Note
| :----------------------------| :-
| `-tb [filename] `            | docking table (.table)


| Optional                  | default       | Note
| :------------------------ | :------------ | :-- 
| `-lg [filename]`          | master.log    | log filename
| `-rt [integer]`           | 0             | Keep the default. The legacy retry path can call `MPI_Abort` even when all jobs complete.


## Example of docking table (.table)

Parameters and docking target list should be written in a text file.
A table file should have `TITLE` and `PARAM` lines followed by parameters listed by the same order as in the `PARAM` line.
`SAMPLE.table` file in this package shows an example.

- [data/SAMPLE.table](../data/SAMPLE.table)

```
TITLE=sample jobs
PARAM=-R $1 -L $2 -O
data/1gcq_r.pdb	data/1gcq_r.pdb
data/1gcq_r.pdb	data/1gcq_l.pdb
data/1gcq_l.pdb	data/1gcq_r.pdb
data/1gcq_l.pdb	data/1gcq_l.pdb
```

You can specify docking parameters loaded by MEGADOCK by setting `PARAM` in the table file.
Lines follows the `PARAM` lines specifies parameters for each docking job which will be distributed to available nodes by MPI.

### More details about parameters for each docking calculation

- [See above section](#parameters-for-docking-calculation)

----

# Thread parallelization (OpenMP)

Set `OMP_NUM_THREADS` to control the number of OpenMP workers per process.
The `-T` option can further limit this number.

```sh
# e.g.) megadock binary using 8 OpenMP threads
export OMP_NUM_THREADS=8
./megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb -o sample.out

# e.g.) each MPI process uses 8 OpenMP threads
mpirun -n 4 -x OMP_NUM_THREADS=8 ./megadock-dp -tb data/SAMPLE.table
```

----


# Generate decoy from docking output

The `.out` file has four header lines followed by one row per prediction.
Each row records three rotation angles, three translations in voxel units
relative to the receptor center, and the docking score. `decoygen` applies
the transformation at a chosen rank to the original ligand coordinates.

Use the same format for the output and the original ligand. For an mmCIF
ligand, [write a `.cif` or `.mmcif` file](#pdbxmmcif-input). It contains
the transformed first model's `_atom_site` table, including the original
chain IDs and any hydrogen atoms. Other categories are omitted. Load the
receptor and pose as separate structures in your viewer. The `cat` examples
below apply only to PDB files.

## Generate the top-ranked decoy

Run this entire block from the repository root. It builds the CPU program
and `decoygen`, uses the bundled files, and prints the path of the fresh
output directory.
The subshell stops if a command fails, so a previous run cannot supply a
stale `dock.out`.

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

The four arguments to `decoygen` are positional. Use actual file paths
without square brackets.

| Position | Example | Meaning |
| --- | --- | --- |
| 1 | `"$run/lig.1.pdb"` | Output PDB of the transformed ligand. Choose a new path distinct from both inputs. |
| 2 | `data/1gcq_l.pdb` | Original ligand PDB passed to `-L` in this run. |
| 3 | `"$run/dock.out"` | MEGADOCK result written by `-o` in this run. |
| 4 | `1` | One-based rank in the result. The example writes ten predictions, so ranks 1 through 10 are valid. |

The final `cat` command combines the sample receptor and transformed
ligand in `decoy.1.pdb`. The receptor is not an argument to `decoygen`.

## Generate every decoy

To generate all complexes instead, replace the `./decoygen` and `cat`
lines inside the block above with the loop below. It counts the actual
predictions after the header, so it also works with fewer than the default
2,000 predictions.

```sh
count=$(awk 'NR > 4 && NF {n++} END {print n+0}' "$run/dock.out")
for i in $(seq 1 "$count")
do
  ./decoygen "$run/lig.$i.pdb" data/1gcq_l.pdb "$run/dock.out" "$i"
  cat data/1gcq_r.pdb "$run/lig.$i.pdb" > "$run/decoy.$i.pdb"
done
```

----

# Blocking target residues

The Python 3 script `block` renames selected receptor residues to `BLK`.
It detects uncompressed PDB or PDBx/mmCIF from the file contents and writes
the same format to standard output. It removes [anisotropic displacement
data](#pdbxmmcif-input) from all residues, including those outside the
selected range.

Supply the receptor file, a chain ID and a comma-separated list of residue
numbers without spaces. A range such as `182-186` includes both endpoints.

```sh
./block data/1gcq_r.pdb B 182-186,189,195-198,204 > blocked.pdb
```

For mmCIF, you can use multi-character chain IDs such as `AA`. Save the
output with a `.cif` or `.mmcif` extension so MEGADOCK can read it.

```sh
./block receptor.cif AA 182-186,189 > blocked.cif
./megadock -R blocked.cif -L ligand.mmcif -o dock.out
```

In the mmCIF `_atom_site` table, `block` uses `auth_asym_id` for the chain
and `auth_seq_id` for the residue number. Missing values fall back to
`label_asym_id` and `label_seq_id`, respectively. It updates both
`auth_comp_id` and `label_comp_id` when present. The script edits matching
rows in all models. For docking, MEGADOCK uses only the first model in the
first `_atom_site` table.

If no residue matches, `block` writes a message to standard error, exits
with a nonzero status and writes no coordinates to standard output.

----

# Protein-Protein interaction prediction

`ppiscore` calculates the protein-protein interaction score `E` directly
from a MEGADOCK `.out` file. It uses only the Python 3 standard library.
The `./ppiscore` command keeps its existing arguments and no longer requires
Perl. [ZRANK1](http://zdock.umassmed.edu/software/) is optional. You do
not need decoy PDB files.

## Calculate the score without reranking

This short example uses 24 rotations and retains three predictions per
rotation. It writes and evaluates 72 predictions. With the default 3,600
rotations and `-t 3`, use `-N 10800` and pass `10800` to `ppiscore` to
include all predictions.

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

The second argument selects the number of predictions to evaluate. Use a
positive integer no larger than the number of prediction rows. The script
reports the first selected score as a z-score relative to the selected
MEGADOCK scores, using their population standard deviation.

To obtain a numeric score, select at least two predictions with different
scores. If you select one prediction or all selected scores are identical,
the variance is zero and the command still prints `!!zero divided error!!`.

## Use an optional ranking file

A third argument changes the order used to select predictions. For example,
`./ppiscore dock.out 72 scores.tsv` reads external scores from `scores.tsv`.
Use this form only after preparing the file for that exact `dock.out`.

- Supply a tab-separated file without a header, with one row for every
  prediction in the original `.out` order. Omit the four header lines.
- Column 1 is a label. The script matches rows by position and ignores this label.
  Column 2 must contain a finite numeric score. Smaller scores rank first.
- External scores determine ordering only. The z-score still uses the
  original MEGADOCK scores from column 7 of the prediction rows. A file
  with the same format from another method can be read, but the resulting
  ranking and `E` may differ from those obtained with ZRANK1.

## Calculate the score in Python

Start Python 3 in the repository root. This example assumes that `dock.out`
is in that directory and contains at least 72 predictions. If you ran the
example above, use the path to `dock.out` in the directory it printed.

```python
from ppiscore import calculate_ppiscore

score = calculate_ppiscore('dock.out', 72)
print(score)
```

If you also have a matching ranking file in the same directory, use
`calculate_ppiscore('dock.out', 72, 'scores.tsv')`. Both calls return
`E` as a `float` before rounding for display. Invalid input or zero
variance raises `ValueError`. File access errors raise `OSError`.

## Hydrogen atoms

MEGADOCK skips atoms identified as hydrogen when reading docking inputs.
The PDB element field (columns 77 and 78) or mmCIF `_atom_site.type_symbol`
takes precedence. When the field
is absent or blank, the reader uses conventional atom names. Fill in the
element field to avoid ambiguity. `decoygen` transforms existing ligand
coordinates without adding hydrogen atoms. `ppiscore` reads no coordinates.
Any separate reranking program has its own input requirements.

See the [PPI score documentation](http://www.bi.cs.titech.ac.jp/megadock/ppi.html)
and the references below for background.

----

## References

- Masahito Ohue, Takehiro Shimoda, Shuji Suzuki, Yuri Matsuzaki, Takashi Ishida, Yutaka Akiyama. MEGADOCK 4.0: an ultra-high-performance protein-protein docking software for heterogeneous supercomputers. Bioinformatics, 30(22), 3281-3283, 2014.

- Masahito Ohue, Yuri Matsuzaki, Nobuyuki Uchikoga, Takashi Ishida, Yutaka Akiyama. MEGADOCK: An all-to-all protein-protein interaction prediction system using tertiary structure data. Protein and Peptide Letters, 21(8), 766-778, 2014.

- Takehiro Shimoda, Takashi Ishida, Shuji Suzuki, Masahito Ohue, Yutaka Akiyama. MEGADOCK-GPU: An accelerated protein-protein docking calculation on GPUs. In Proc. ACM-BCB 2013 (ParBio Workshop 2013), 884-890, 2013.
 
- Yuri Matsuzaki, Nobuyuki Uchikoga, Masahito Ohue, Takehiro Shimoda, Toshiyuki Sato, Takashi Ishida, Yutaka Akiyama. MEGADOCK 3.0: A high-performance protein-protein interaction prediction software using hybrid parallel computing for petascale supercomputing environments. Source Code for Biology and Medicine, 8(1): 18, 2013.

- Masahito Ohue, Yuri Matsuzaki, Takashi Ishida, Yutaka Akiyama. Improvement of the Protein-Protein Docking Prediction by Introducing a Simple Hydrophobic Interaction Model: an Application to Interaction Pathway Analysis. Lecture Note in Bioinformatics 7632 (In Proc. of PRIB 2012), 178-187, Springer Heidelberg, 2012.

----

## Contact

- Email : megadock@bi.c.titech.ac.jp
- URL : http://www.bi.cs.titech.ac.jp/megadock
