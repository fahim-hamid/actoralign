FROM ubuntu:24.04

ARG LLVM_VERSION=23
ARG PARASAIL_REF=v2.6.2
ARG SEQAN_REF=3.4.2
ARG SWIPE_REF=v2.1.1
ARG SW_ACTORS_REF=f0bc71f1a23031918336cf7cde2709a79a89b75b
ARG BLAST_REF=2.17.0

RUN apt-get update \
    && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
      autoconf automake build-essential ca-certificates cmake curl git gnupg libtool make \
      ninja-build pkg-config python3 zlib1g-dev libbz2-dev libcurl4-openssl-dev libhts-dev \
      libssl-dev libzstd-dev \
    && curl -fsSL https://apt.llvm.org/llvm-snapshot.gpg.key -o /usr/share/keyrings/llvm.asc \
    && echo "deb [signed-by=/usr/share/keyrings/llvm.asc] http://apt.llvm.org/noble/ llvm-toolchain-noble-${LLVM_VERSION} main" > /etc/apt/sources.list.d/llvm.list \
    && apt-get update \
    && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
      clang-${LLVM_VERSION} lld-${LLVM_VERSION} libomp-${LLVM_VERSION}-dev \
    && rm -rf /var/lib/apt/lists/*

ENV CC=clang-${LLVM_VERSION}
ENV CXX=clang++-${LLVM_VERSION}
ENV PATH=/opt/bench/bin:${PATH}
ENV LD_LIBRARY_PATH=/opt/bench/lib:/opt/bench/lib64
WORKDIR /opt/source

RUN git clone --filter=blob:none https://github.com/actor-framework/actor-framework.git caf \
    && git -C caf checkout 1.0.2 \
    && cd caf \
    && ./configure --prefix=/opt/bench --cc=${CC} --cxx=${CXX} \
    && cmake --build build --parallel \
    && cmake --install build

RUN git clone --filter=blob:none https://github.com/jeffdaily/parasail.git parasail \
    && git -C parasail checkout ${PARASAIL_REF} \
    && cd parasail \
    && autoreconf -fi \
    && ./configure --prefix=/opt/bench CC=${CC} CXX=${CXX} \
      CFLAGS="-O3 -march=native -DNDEBUG" CXXFLAGS="-O3 -march=native -DNDEBUG" \
    && make -j"$(nproc)" \
    && make install

RUN git clone --filter=blob:none https://github.com/torognes/swipe.git swipe \
    && git -C swipe checkout ${SWIPE_REF} \
    && make -C swipe swipe CXX=${CXX} CXXFLAGS="-Wall -O3 -march=native -DNDEBUG" \
    && install swipe/swipe /opt/bench/bin/swipe

RUN git clone --filter=blob:none https://git.cs.usask.ca/numerical_simulations_lab/actors/papers/sw-actors.git sw-actors \
    && git -C sw-actors checkout ${SW_ACTORS_REF} \
    && make -C sw-actors CXX=${CXX} \
      CXXFLAGS="-std=c++17 -O3 -march=native -DNDEBUG -Iinclude -I/opt/bench/include -L/opt/bench/lib -L/opt/bench/lib64" \
    && install sw-actors/build/swActor /opt/bench/bin/swActor

RUN git clone --filter=blob:none https://github.com/seqan/seqan3.git seqan3 \
    && git -C seqan3 checkout ${SEQAN_REF} \
    && git -C seqan3 submodule update --init --recursive

COPY benchmarks/CMakeLists.txt benchmarks/seqan.cpp /opt/source/benchmark-tools/
RUN cmake -S /opt/source/benchmark-tools -B /opt/source/benchmark-tools/build -G Ninja \
      -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_PREFIX_PATH=/opt/source/seqan3/cmake \
      -DCMAKE_CXX_FLAGS_RELEASE="-O3 -march=native -DNDEBUG" \
    && cmake --build /opt/source/benchmark-tools/build --parallel \
    && install /opt/source/benchmark-tools/build/seqan-bench /opt/bench/bin/seqan-bench

RUN curl -fsSL \
      "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/${BLAST_REF}/ncbi-blast-${BLAST_REF}+-src.tar.gz" \
      -o blast.tar.gz \
    && tar -xzf blast.tar.gz \
    && cd "ncbi-blast-${BLAST_REF}+-src/c++" \
    && CC=${CC} CXX=${CXX} CFLAGS="-O3 -march=native -DNDEBUG" \
      CXXFLAGS="-O3 -march=native -DNDEBUG" ./configure --prefix=/opt/bench \
    && cd ReleaseMT/build \
    && make -j"$(nproc)" all_r \
    && install ../bin/blastn ../bin/makeblastdb /opt/bench/bin/ \
    && cd /opt/source \
    && rm -rf blast.tar.gz "ncbi-blast-${BLAST_REF}+-src"

COPY . /opt/actoralign
WORKDIR /opt/actoralign
RUN cmake -S . -B build-bench -G Ninja \
      -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_CXX_FLAGS_RELEASE="-O3 -march=native -DNDEBUG" \
    && cmake --build build-bench --target actoralign --parallel \
    && python3 dataset/kernels/generate.py --check

ENTRYPOINT ["python3", "benchmarks/benchmark.py"]
CMD ["--help"]
