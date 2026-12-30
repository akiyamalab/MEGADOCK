# MEGADOCK 4.2.0

MEGADOCK performs FFT-based protein docking on CPUs and NVIDIA GPUs. It uses
OpenMP on each node and supports MPI job tables for clusters.

[![License: CC BY-NC 4.0](https://img.shields.io/badge/License-CC%20BY--NC%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by-nc/4.0/)

![Build Status](https://github.com/akiyamalab/MEGADOCK/workflows/Build%20containers/badge.svg?branch=master)

## Native FFT backends

MEGADOCK now includes its CPU and CUDA FFT implementations. **FFTW, cuFFT and
CUDA Samples are no longer required.** The CPU build runs without CUDA. The
GPU build still requires the CUDA Toolkit and a compatible NVIDIA driver at
runtime. The MPI targets additionally require an MPI C++ compiler wrapper.

## Quick start

On x86-64 Linux, install GNU Make 4.3 or later, Python 3.9 or later and a C++17 compiler
with OpenMP support. Run the following commands in the repository root.

```sh
make -j2 cpu
./megadock --version
OMP_NUM_THREADS=2 ./megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb -r 24 -N 10 -o cpu.out
```

For a single NVIDIA T4, build for compute capability 7.5 and run one OpenMP
worker on one GPU. Replace `75` with the architecture of your target GPU.

```sh
make -j2 gpu SM=75
MD_NATIVE_TABLE=1 ./megadock-gpu -G 1 -T 1 -t 1 \
  -R data/1gcq_r.pdb -L data/1gcq_l.pdb -r 24 -N 10 -o gpu.out
```

The examples use 24 rotations for a quick check. Omit `-r 24` for the
default 3,600 rotations. Run `make test` to check the CPU example, argument
handling and output compatibility.

| Environment | Build target | Command |
| --- | --- | --- |
| CPU with OpenMP | `make cpu` | `./megadock` |
| GPU with OpenMP | `make gpu SM=75` | `./megadock-gpu` |
| CPU with MPI | `make mpi-cpu` | `./megadock-dp` |
| GPU with MPI | `make mpi-gpu SM=75` | `./megadock-gpu-dp` |

A plain `make` builds the CPU program and the command-line utilities.
The [build guide](doc/BUILD.md) describes compiler selection, migration from
the previous Makefile, optional FFT settings and tests.

## Documentation

- [Command reference and examples](doc/README.md)
- [Build from source](doc/BUILD.md)
- [Build and run containers](doc/README_for_docker.md)
- [Docker Hub](https://hub.docker.com/r/akiyamalab/megadock/)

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
Copyright © 2014-2022 Akiyama Laboratory, Tokyo Institute of Technology, All Rights Reserved.
