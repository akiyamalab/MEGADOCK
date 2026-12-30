FROM ubuntu:24.04 AS build

RUN apt-get update && apt-get install -y --no-install-recommends \
        g++ libopenmpi-dev make openmpi-bin python3 \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /build
COPY Makefile ./
COPY src/ src/
COPY kernels/ kernels/
COPY table/ table/
ARG JOBS=2
RUN make -j"${JOBS}" mpi-cpu tools

FROM ubuntu:24.04
LABEL org.opencontainers.image.source="https://github.com/akiyamalab/MEGADOCK"
LABEL org.opencontainers.image.version="4.2.0"
RUN apt-get update && apt-get install -y --no-install-recommends \
        libgomp1 libstdc++6 openmpi-bin openssh-client python3 \
    && rm -rf /var/lib/apt/lists/*
ENV MEGADOCK_WORK_DIR=/opt/MEGADOCK OMP_NUM_THREADS=8
WORKDIR ${MEGADOCK_WORK_DIR}
COPY --from=build /build/bin/megadock-dp /build/bin/decoygen /build/bin/calcrg ./
COPY LICENSE block ppiscore ppiscore.py ./
COPY data/1gcq_r.pdb data/1gcq_l.pdb data/SAMPLE.table ./data/
RUN set -eu; \
    for tool in megadock-dp decoygen calcrg block ppiscore; do \
        test -x "./$tool"; \
        ln -s "$MEGADOCK_WORK_DIR/$tool" "/usr/local/bin/$tool"; \
    done
