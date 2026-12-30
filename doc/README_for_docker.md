# MEGADOCK 4.2.0 with Docker

Prebuilt CPU and GPU images for Linux x86-64 are available on
[Docker Hub](https://hub.docker.com/r/tonets/megadock). MEGADOCK uses its own
FFT kernels. No separate installation of FFTW, cuFFT or CUDA Samples is needed.

## Pull a release image

Choose the image for your system. The versioned tags below select MEGADOCK
4.2.0. The `cpu` and `latest` tags track the current CPU image, and `gpu`
tracks the current GPU image.

```sh
docker pull tonets/megadock:4.2.0-cpu
docker run --rm tonets/megadock:4.2.0-cpu megadock --version

docker pull tonets/megadock:4.2.0-gpu
docker run --rm --gpus all tonets/megadock:4.2.0-gpu megadock-gpu --version
```

The GPU image uses CUDA 13.0.3 and targets `SM=75` (Tesla T4). It requires a
compatible NVIDIA driver and the
[NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/install-guide.html).
For MPI or a custom GPU architecture, build the image locally.

## Build images locally

Run these commands from the repository root. They use the same
[Makefile](../Makefile) as a [native build](BUILD.md). Each build uses two
compiler jobs by default. Pass `--build-arg JOBS=1` to reduce peak memory use.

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

To target a different GPU, pass `--build-arg SM=80`, for example.
The `CUDA_VERSION` build argument selects matching NVIDIA CUDA development
and base images for Ubuntu 24.04. Use a CUDA version that supports your
target architecture. Building the image does not require a GPU.

## Run the examples

The working directory is `/opt/MEGADOCK`. The three images include the sample
data and the commands `decoygen`, `calcrg`, `block` and `ppiscore`. Mount a
directory for results to keep the output after the container exits.
For local builds, replace the CPU and GPU image names below with
`megadock:cpu` and `megadock:gpu`, respectively.

```sh
mkdir -p results
docker run --rm -v "$PWD/results:/out" tonets/megadock:4.2.0-cpu \
  megadock -R data/1gcq_r.pdb -L data/1gcq_l.pdb -o /out/cpu.out

docker run --rm --gpus all -v "$PWD/results:/out" tonets/megadock:4.2.0-gpu \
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
