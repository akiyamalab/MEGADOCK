# MEGADOCK 4.2.0

[日本語](README_ja.md)

MEGADOCK performs FFT-based protein docking on CPUs and NVIDIA GPUs. It uses
OpenMP on each node and supports MPI job tables for clusters.

[![License: CC BY-NC 4.0](https://img.shields.io/badge/License-CC%20BY--NC%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by-nc/4.0/)

![Build Status](https://github.com/akiyamalab/MEGADOCK/workflows/Build%20containers/badge.svg?branch=master)

## Native FFT backends

MEGADOCK now includes its CPU and CUDA FFT implementations. **FFTW, cuFFT and
CUDA Samples are no longer required.** The CPU build runs without CUDA. The
GPU build still requires the CUDA Toolkit and a compatible NVIDIA driver at
runtime. The MPI targets additionally require an MPI C++ compiler wrapper.

## GPU performance

On a single NVIDIA Tesla T4, the GPU implementation developed for 4.2.0
achieved a 3.50× speedup in the docking step. Total docking time fell from
2,665.88 s to 761.99 s. End-to-end wall time improved by 3.16×, from
2,808.77 s to 888.57 s.

The comparison used 271 bound pairs from Protein-Protein Docking Benchmark 5.5,
3,600 rotations per pair and `-G 1 -T 1 -t 1`. Each speedup is the ratio of
total times across all pairs. We ran the [original code](https://github.com/akiyamalab/MEGADOCK/commit/87c8432494e0b05daaa17f191c15a56a6840a42d)
and the optimized development build once per pair in separate Colab T4
sessions. The optimized run used `MD_NATIVE_TABLE=1` and included additional
validation output. Results depend on hardware, FFT sizes and inputs.

## Quick start

On x86-64 Linux, install GNU Make 4.3 or later, Python 3.9 or later and a C++17
compiler with OpenMP support. Run the commands in the repository root.

Plain `make` builds the single-node GPU program (`USE_GPU=1`, `USE_MPI=0`)
and the command-line utilities. The default CUDA target is `SM=75` for an
NVIDIA T4. Set `SM` to match your GPU, for example `make SM=80`.

```sh
make
./megadock-gpu --version
./megadock-gpu -G 1 -T 1 -t 1 \
  -R data/1gcq_r.pdb -L data/1gcq_l.pdb -r 24 -N 10 -o gpu.out
```

With the current source build, the GPU example uses the optimized FFT
length table by default. Set `MD_NATIVE_TABLE=0` to disable it.

For a CPU-only build without CUDA, use `make cpu` or `make USE_GPU=0`.

```sh
make cpu
./megadock --version
OMP_NUM_THREADS=2 ./megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb -r 24 -N 10 -o cpu.out
```

The examples use 24 rotations for a quick check. Omit `-r 24` for the
default 3,600 rotations. Run `make test` to check the CPU example, argument
handling and output compatibility.

### PDBx/mmCIF input

The current source build reads uncompressed `.cif` and `.mmcif` files
directly. You can mix PDB and mmCIF in the same run, including MPI jobs.
Use the ligand's format for the output of `decoygen`.

```sh
./megadock -R receptor.pdb -L ligand.cif -o dock.out
./decoygen pose.cif ligand.cif dock.out 1
```

To [block selected receptor residues](doc/README.md#blocking-target-residues),
use `block`. It detects PDB or mmCIF from the file contents and writes the
same format to standard output.

Docking ignores anisotropic displacement data such as `ANISOU`.
`decoygen` and `block` omit these data and retain occupancy and isotropic
B factors. See [structure input](doc/README.md#pdbxmmcif-input) for details.

## Build targets

| Environment | Build target | Command |
| --- | --- | --- |
| CPU with OpenMP | `make cpu` | `./megadock` |
| GPU with OpenMP | `make gpu SM=75` | `./megadock-gpu` |
| CPU with MPI | `make mpi-cpu` | `./megadock-dp` |
| GPU with MPI | `make mpi-gpu SM=75` | `./megadock-gpu-dp` |

The [build guide](doc/BUILD.md) describes compiler selection, migration from
the previous Makefile, optional FFT settings and tests.

## Documentation

- [Command reference and examples](doc/README.md)
- [Build from source](doc/BUILD.md)
- [Build and run containers](doc/README_for_docker.md)
- [CPU and GPU images on Docker Hub](https://hub.docker.com/r/tonets/megadock)

## Reference

Masahito Ohue, Takehiro Shimoda, Shuji Suzuki, Yuri Matsuzaki, Takashi Ishida, Yutaka Akiyama. **MEGADOCK 4.0: an ultra-high-performance protein-protein docking software for heterogeneous supercomputers**, *Bioinformatics*, 30(22): 3281-3283, 2014. http://doi.org/10.1093/bioinformatics/btu532

Masahito Ohue, Yuri Matsuzaki, Nobuyuki Uchikoga, Takashi Ishida, Yutaka Akiyama. **MEGADOCK: An all-to-all protein-protein interaction prediction system using tertiary structure data**, *Protein and Peptide Letters*, 21(8): 766-778, 2014. https://doi.org/10.2174/09298665113209990050


## Older Versions

[http://www.bi.cs.titech.ac.jp/megadock/archives/](http://www.bi.cs.titech.ac.jp/megadock/archives/)


## License

MEGADOCK is licensed by CC BY-NC 4.0. (See [LICENSE](./LICENSE))
This software and derivatives are NOT allowed for any commercial use without formal prior authorization. If you are considering commercial use, please contact us as there are differently charged use options licensed by [Ahead Biocomputing, Co. Ltd.](https://ahead-biocomputing.co.jp/en/), a private company as a Tokyo Tech Venture.

## Funding

This work is partially supported by JSPS Grant-in-Aid for Scientific Research (KAKENHI) (A) Grant Number 24240044.

----
Copyright © 2014-2026 Akiyama Laboratory, Institute of Science Tokyo, All Rights Reserved.
