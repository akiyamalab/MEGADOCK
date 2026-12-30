ARG CUDA_VERSION=13.0.3
FROM nvidia/cuda:${CUDA_VERSION}-devel-ubuntu24.04 AS build

RUN apt-get update && apt-get install -y --no-install-recommends \
        g++ make python3 \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /build
COPY Makefile ./
COPY src/ src/
COPY kernels/ kernels/
COPY table/ table/
ARG JOBS=2
ARG SM=75
RUN make -j"${JOBS}" gpu tools SM="${SM}"

# The executable only needs the CUDA runtime from the base image.
FROM nvidia/cuda:${CUDA_VERSION}-base-ubuntu24.04
LABEL org.opencontainers.image.source="https://github.com/akiyamalab/MEGADOCK"
LABEL org.opencontainers.image.version="4.2.0"
RUN apt-get update && apt-get install -y --no-install-recommends \
        libgomp1 libstdc++6 python3 \
    && rm -rf /var/lib/apt/lists/*
ENV MEGADOCK_WORK_DIR=/opt/MEGADOCK
WORKDIR ${MEGADOCK_WORK_DIR}
COPY --from=build /build/bin/megadock-gpu /build/bin/decoygen /build/bin/calcrg ./
COPY LICENSE block ppiscore ppiscore.py ./
COPY data/1gcq_r.pdb data/1gcq_l.pdb data/SAMPLE.table ./data/
RUN set -eu; \
    for tool in megadock-gpu decoygen calcrg block ppiscore; do \
        test -x "./$tool"; \
        ln -s "$MEGADOCK_WORK_DIR/$tool" "/usr/local/bin/$tool"; \
    done
