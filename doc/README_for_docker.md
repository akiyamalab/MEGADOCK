# MEGADOCK 4.2.0 with Docker

Build these images from the repository root on Linux x86-64. They use the same
[Makefile](../Makefile) as a [native build](BUILD.md). MEGADOCK uses its own
FFT kernels. No separate installation of FFTW, cuFFT or CUDA Samples is needed.

The examples below use local tags. The images on
[Docker Hub](https://hub.docker.com/r/akiyamalab/megadock/) may correspond to an
earlier release.

## Build the images

Choose the image for your system. Each build uses two compiler jobs by default.
Pass `--build-arg JOBS=1` to reduce peak memory use.

```sh
docker build -f Dockerfiles/cpu/Dockerfile -t megadock:cpu .
docker build -f Dockerfiles/gpu/Dockerfile -t megadock:gpu .
docker build -f Dockerfiles/mpi/Dockerfile -t megadock:mpi .
```

Check the version in the CPU image with
`docker run --rm megadock:cpu megadock --version`. Each image also records
the version in the `org.opencontainers.image.version` label.

| Image | Command | Make target |
| --- | --- | --- |
| CPU with OpenMP | `megadock` | `cpu` |
| GPU with OpenMP | `megadock-gpu` | `gpu` |
| CPU with MPI and OpenMP | `megadock-dp` | `mpi-cpu` |

The GPU build defaults to `SM=75` (Tesla T4). Select the target architecture
with `--build-arg SM=80`, for example. The `CUDA_VERSION` build argument selects
matching NVIDIA CUDA development and base images for Ubuntu 24.04. Use a CUDA
version that supports your target architecture. Building the image does not
require a GPU. Running it requires a compatible NVIDIA driver and the
[NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/install-guide.html).

## Run the examples

The working directory is `/opt/MEGADOCK`. The three images include the sample
data and the commands `decoygen`, `calcrg`, `block` and `ppiscore`. Mount a
directory for results to keep the output after the container exits.

```sh
mkdir -p results
docker run --rm -v "$PWD/results:/out" megadock:cpu \
  megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb -o /out/cpu.out

docker run --rm --gpus all -v "$PWD/results:/out" megadock:gpu \
  megadock-gpu -R data/1gcq_r.pdb -L data/1gcq_l.pdb -o /out/gpu.out
```

For your own input files, mount their directory with `-v "$PWD/inputs:/inputs:ro"`
and specify the paths inside the container with `-R` and `-L`.

The MPI example runs one coordinator and one worker in a single container.
It runs as an unprivileged user in a writable directory. The sample results
are temporary.

```sh
docker run --rm --user nobody --workdir /tmp -e HOME=/tmp \
  -e OMP_NUM_THREADS=1 megadock:mpi sh -c \
  'cp -R "$MEGADOCK_WORK_DIR/data" . && mpirun --bind-to none -np 2 megadock-dp -tb data/SAMPLE.table'
```

See the [command reference](README.md) for the job table format and output options.
