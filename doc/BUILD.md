# Building MEGADOCK 4.2.0

[日本語](BUILD_ja.md)

The CPU and GPU programs use the FFT implementations in this repository.
They do not link FFTW or cuFFT and they do not include headers from CUDA
Samples. A CPU build needs no CUDA installation.

## Requirements

| Component | CPU | GPU | CPU with MPI | GPU with MPI |
| --- | :---: | :---: | :---: | :---: |
| x86-64 Linux, C++17, OpenMP | Yes | Yes | Yes | Yes |
| GNU Make 4.3 or later, Python 3.9 or later | Yes | Yes | Yes | Yes |
| CUDA Toolkit with `nvcc` and CUDA runtime | | Yes | | Yes |
| MPI development headers and `mpicxx` | | | Yes | Yes |

The CPU code generator and the auxiliary tools `block` and `ppiscore` use
only the Python 3 standard library. Neither Perl nor additional Python
packages are required.
The optional `src/contact.py` script is outside the build.

For example, on Ubuntu 24.04 the host tools can be installed with

```sh
sudo apt-get update
sudo apt-get install build-essential python3 git
# For the MPI targets only
sudo apt-get install openmpi-bin libopenmpi-dev
```

For GPU builds, install a [CUDA Toolkit](https://developer.nvidia.com/cuda-toolkit)
that supports your GPU architecture and host compiler. Execution requires a
compatible NVIDIA driver. A GPU is unnecessary for compilation.

## Choose a target

```sh
git clone https://github.com/akiyamalab/MEGADOCK.git
cd MEGADOCK
```

Run one of the following commands in the source directory. Plain `make`
builds the single-node GPU program and requires the CUDA Toolkit. Use
`make cpu` or `make USE_GPU=0` on a host without CUDA.

| Command | Output in the repository root |
| --- | --- |
| `make` or `make gpu SM=75` | `megadock-gpu` |
| `make cpu` | `megadock` |
| `make mpi-cpu` | `megadock-dp` |
| `make mpi-gpu SM=75` | `megadock-gpu-dp` |
| `make all SM=75` | Both single-node programs |
| `make tools` | `decoygen` and `calcrg` |

The program targets also build both utilities. The commands in the table
create symbolic links in the repository root to the executables in `bin/`.
To install the programs elsewhere, copy the executables from `bin/`.
To install the `ppiscore` command, copy both `ppiscore` and `ppiscore.py`
from the repository root into the same directory.

Build products live under `work/build/`.
Use `make clean` to remove them and the generated executables. Use
`make allclean` to also remove object directories from earlier releases.

Run any of the four programs with `--version` or `-V` alone to check the
build. For example, `./megadock --version` prints `MEGADOCK 4.2.0`.
This check needs no input files or GPU. MPI prints the version on rank 0
and accepts a single rank for this check.

### Troubleshooting a CPU installation

For a single CPU node, run `make cpu` and then `./megadock -h` in the
repository root. The build does not add the current directory to `PATH`.
`megadock-dp` is the MPI executable. If the loader still requests
`libfftw3f.so.3`, rebuild from the 4.2.0 sources and check
`./megadock --version` to rule out an older executable on `PATH`.

## Compiler options

| Variable | Default | Use |
| --- | --- | --- |
| `USE_GPU` | `1` | Select GPU (`1`) or CPU (`0`) for the default target |
| `USE_MPI` | `0` | Enable MPI (`1`) for the default target |
| `CXX` | `g++` | C++ compiler and CUDA host compiler |
| `MPICXX` | `mpicxx` | MPI compiler wrapper for the driver and final link |
| `PYTHON` | `python3` | Interpreter for the CPU code generator |
| `CUDA_HOME` | Derived from `nvcc` | Toolkit root with `include/`, `bin/` and `lib64/` |
| `NVCC` | `nvcc` on PATH or under `CUDA_HOME/bin` | CUDA compiler |
| `SM` | `75` | CUDA target, for example `75` or `sm_75` for T4 |
| `MD_SMALL_BUILD` | `0` | Set to 1 for a shorter development build with SIMD code for 80 and 128 only |

The generated kernels can take several minutes to compile. The following
example specifies the GPU target, CUDA Toolkit directory and host compiler.

```sh
make gpu SM=75 CUDA_HOME=/usr/local/cuda CXX=g++-12
```

Choose a matching MPI wrapper when overriding `CXX`. Ensure that the loader
can find `libcudart` for GPU binaries and the MPI runtime for distributed
binaries. For example, if your toolkit is installed under `/usr/local/cuda`,
add `/usr/local/cuda/lib64` to the runtime library search path if needed.

## Run a short sample

```sh
OMP_NUM_THREADS=2 ./megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb \
  -r 24 -N 10 -o cpu.out

./megadock-gpu -G 1 -T 1 -t 1 \
  -R data/1gcq_r.pdb -L data/1gcq_l.pdb -r 24 -N 10 -o gpu.out

OMP_NUM_THREADS=1 mpiexec -n 2 ./megadock-dp -tb data/SAMPLE.table -r 3 -N 1
OMP_NUM_THREADS=1 mpiexec -n 2 ./megadock-gpu-dp -tb data/SAMPLE.table -r 3 -N 1
```

Choose the example matching the binary you built. MPI uses one coordinator
and at least one worker. The sample table uses paths relative to the repository
root. See the [command reference](README.md) for more examples.

## FFT selection

The CPU build generates AVX2 and AVX-512 kernels and selects a supported
implementation at runtime. AVX2 requires FMA. The AVX-512 path also requires
AVX-512F and AVX-512DQ. CPUs without the required features and lengths without
a generated kernel use the scalar mixed-radix implementation.
Set `MD_HOST_SIMD=0` to check the scalar path or `MD_HOST_ISA=avx2` to test
AVX2 on a supported host. OpenMP parallelizes rotations. Each additional
worker can increase the memory needed for the 3-D grids.

The CUDA implementation includes specialized lengths and a general
mixed-radix fallback. The GPU FFT accepts even lengths up to 1024, subject
to available memory. Both CPU and GPU programs accept `-F 0` for automatic
selection. Explicit positive lengths must be even and large enough for the
input. FFT memory use grows with the cube of the length.

With one GPU, one worker and one pose per rotation (`-G 1 -T 1 -t 1`), the
current source build uses the optimized FFT length table by default
(`MD_NATIVE_TABLE=1`). For automatically selected lengths from 80 through
256, MEGADOCK pads the FFT with zeros as needed without changing the spatial
grid. Set `MD_NATIVE_TABLE=0` to disable this adjustment. A positive `-F`,
detailed output (`-O`) or an explicit `MD_PAD_FFT` (including `0`) bypasses
the table.

Tesla T4 has additional tuned kernels for selected lengths from 128
through 256. The GPU path for `-t` greater than one retains one
candidate per reduction block before selecting the highest scores. Floating
point roundoff can change scores or the ordering of closely ranked results.

## Migration from the previous build

- Plain `make` retains the previous defaults of `USE_GPU=1` and `USE_MPI=0`.
- Existing invocations with `USE_GPU=0|1` and `USE_MPI=0|1` still select the
  default target. An explicit named target takes precedence.
- The aliases `CPPCOMPILER`, `MPICOMPILER`, `CUDA_INSTALL_PATH` and
  `SM_VERSIONS` are accepted. New scripts should use `CXX`, `MPICXX`,
  `CUDA_HOME` and `SM`.
- Remove any `FFTW_INSTALL_PATH`, `CUDA_SAMPLES_PATH`, `-lfftw3f` and
  `-lcufft` settings from your local build scripts. The Colab entry point
  `make -f Makefile.colab` delegates to the same Makefile and defaults to GPU.
- Rebuild after switching from the previous tree. CPU and GPU builds now
  share the C++ and CUDA source files and a single CPU FFT library.

## Tests

```sh
make test
make check
make mpi-cpu
python3 tests/mpi_smoke.py
make gpu SM=75
python3 tests/cli.py --gpu
python3 tests/mmcif_input.py --binary ./megadock-gpu
```

`make test` verifies the bundled CPU example, the scalar fallback,
argument handling, short PDB records, PDB/mmCIF equivalence and
`decoygen` with both formats. It always tests
`ppiscore` with and without an external ranking file.
The numerical checks in `make check`
require AVX2 with FMA or the supported AVX-512 features.
The MPI test needs a launcher with three available slots. The GPU test
requires both single-node executables and an accessible CUDA device.
On a build host without a GPU, check the CPU path of the CUDA programs with
`python3 tests/cli.py --gpu-host-only`,
`python3 tests/mmcif_input.py --binary ./megadock-gpu --gpu-host-only` and
`python3 tests/mpi_smoke.py --binary ./megadock-gpu-dp --gpu-host-only`.
These checks need the CUDA runtime library.

The optional host emulations in `tests/check_fft_blocks.py` and
`tests/check_{x,y,z}6.py` exercise the arithmetic and indexing of selected
CUDA kernels using synthetic inputs. They do not test device execution.
