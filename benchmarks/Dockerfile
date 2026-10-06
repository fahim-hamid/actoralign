FROM ubuntu:24.04

ARG LLVM_VERSION=23
ARG BUILD_JOBS=32
ARG CAF_VERSION=1.1.0
ARG PARASAIL_VERSION=2.6.2+dfsg-1ubuntu2
ARG SEQAN_VERSION=3.4.2
ARG SWIPE_VERSION=2.1.1
ARG SW_ACTORS_REF=f0bc71f1a23031918336cf7cde2709a79a89b75b
ARG BLAST_VERSION=2.17.0

RUN test "$(dpkg --print-architecture)" = amd64

RUN apt-get update \
    && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
      build-essential ca-certificates cmake curl git gnupg libssl-dev make ninja-build pkg-config \
      parasail=${PARASAIL_VERSION} libparasail8t64=${PARASAIL_VERSION} \
      libparasail-dev=${PARASAIL_VERSION} python3 python3-matplotlib xz-utils zlib1g-dev \
    && curl -fsSL https://apt.llvm.org/llvm-snapshot.gpg.key -o /usr/share/keyrings/llvm.asc \
    && echo "deb [signed-by=/usr/share/keyrings/llvm.asc] https://apt.llvm.org/noble/ llvm-toolchain-noble-${LLVM_VERSION} main" > /etc/apt/sources.list.d/llvm.list \
    && apt-get update \
    && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
      clang-${LLVM_VERSION} libc++-${LLVM_VERSION}-dev libc++abi-${LLVM_VERSION}-dev \
      libomp-${LLVM_VERSION}-dev lld-${LLVM_VERSION} llvm-${LLVM_VERSION} \
    && rm -rf /var/lib/apt/lists/*

ENV CC=clang-${LLVM_VERSION}
ENV CXX=clang++-${LLVM_VERSION}
ENV PATH=/opt/bench/bin:/usr/lib/llvm-${LLVM_VERSION}/bin:${PATH}
ENV LD_LIBRARY_PATH=/opt/bench/lib:/opt/bench/lib64
WORKDIR /opt/source

RUN install -d /opt/bench/bin

RUN git clone --depth 1 --branch ${CAF_VERSION} \
      https://github.com/actor-framework/actor-framework.git caf \
    && cmake -S caf -B caf/build -G Ninja \
      -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_C_COMPILER=${CC} \
      -DCMAKE_CXX_COMPILER=${CXX} \
      -DCMAKE_CXX_FLAGS_RELEASE="-O3 -march=native -DNDEBUG -stdlib=libc++ -include cstdlib" \
      -DCMAKE_INSTALL_PREFIX=/opt/bench \
      -DCAF_ENABLE_EXAMPLES=OFF \
      -DCAF_ENABLE_IO_MODULE=OFF \
      -DCAF_ENABLE_NET_MODULE=OFF \
      -DCAF_ENABLE_TESTING=OFF \
      -DBUILD_SHARED_LIBS=OFF \
    && cmake --build caf/build --parallel ${BUILD_JOBS} \
    && cmake --install caf/build \
    && rm -rf caf

RUN git clone --depth 1 --branch 1.0.2 \
      https://github.com/actor-framework/actor-framework.git sw-actors-caf \
    && cmake -S sw-actors-caf -B sw-actors-caf/build -G Ninja \
      -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_C_COMPILER=${CC} \
      -DCMAKE_CXX_COMPILER=${CXX} \
      -DCMAKE_CXX_FLAGS_RELEASE="-O3 -march=native -DNDEBUG -include cstdlib" \
      -DCMAKE_INSTALL_PREFIX=/opt/sw-actors-caf \
      -DCAF_ENABLE_EXAMPLES=OFF \
      -DCAF_ENABLE_IO_MODULE=ON \
      -DCAF_ENABLE_NET_MODULE=OFF \
      -DCAF_ENABLE_TESTING=OFF \
      -DBUILD_SHARED_LIBS=OFF \
    && cmake --build sw-actors-caf/build --parallel ${BUILD_JOBS} \
    && cmake --install sw-actors-caf/build \
    && rm -rf sw-actors-caf

RUN curl -fsSL \
      "https://github.com/torognes/swipe/releases/download/v${SWIPE_VERSION}/swipe-${SWIPE_VERSION}-linux-x86_64" \
      -o swipe \
    && echo "bfd5334a97c6d389f3e6db2cf5d6790a24a180e2d8c30f1538b7d9cc18c1e4e4  swipe" | sha256sum --check --status \
    && install -m 755 swipe /opt/bench/bin/swipe \
    && rm swipe

RUN git clone https://git.cs.usask.ca/numerical_simulations_lab/actors/papers/sw-actors.git sw-actors \
    && git -C sw-actors checkout ${SW_ACTORS_REF} \
    && make -C sw-actors -j"${BUILD_JOBS}" CXX=${CXX} \
      CXXFLAGS="-std=c++17 -O3 -march=native -DNDEBUG -Iinclude -I/opt/sw-actors-caf/include -L/opt/sw-actors-caf/lib -L/opt/sw-actors-caf/lib64" \
      LIBS="-lcaf_io -lcaf_core" \
    && install sw-actors/build/swActor /opt/bench/bin/swActor \
    && rm -rf sw-actors

RUN curl -fsSL \
      "https://github.com/seqan/seqan3/releases/download/${SEQAN_VERSION}/seqan3-${SEQAN_VERSION}-Linux.tar.xz" \
      -o seqan.tar.xz \
    && echo "ca238d213f3185b60ef7cc57219069c64097b224437c0a0438eb751a93c09bdf  seqan.tar.xz" | sha256sum --check --status \
    && tar -xJf seqan.tar.xz

COPY benchmarks/CMakeLists.txt benchmarks/seqan.cpp /opt/source/benchmark-tools/
RUN cmake -S /opt/source/benchmark-tools -B /opt/source/benchmark-tools/build -G Ninja \
      -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_CXX_COMPILER=${CXX} \
      -DCMAKE_CXX_FLAGS_RELEASE="-O3 -march=native -DNDEBUG" \
      -DCMAKE_PREFIX_PATH="/opt/source/seqan3-${SEQAN_VERSION}-Linux" \
    && cmake --build /opt/source/benchmark-tools/build --parallel ${BUILD_JOBS} \
    && install /opt/source/benchmark-tools/build/seqan-bench /opt/bench/bin/seqan-bench \
    && rm -rf /opt/source/benchmark-tools \
      "/opt/source/seqan3-${SEQAN_VERSION}-Linux" /opt/source/seqan.tar.xz

RUN curl -fsSL \
      "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/${BLAST_VERSION}/ncbi-blast-${BLAST_VERSION}+-x64-linux.tar.gz" \
      -o blast.tar.gz \
    && echo "3888112d8207831aa47371d93583c601f058f88b5db22dc782438b039a3a411b  blast.tar.gz" | sha256sum --check --status \
    && tar -xzf blast.tar.gz \
    && install "ncbi-blast-${BLAST_VERSION}+/bin/blastn" \
      "ncbi-blast-${BLAST_VERSION}+/bin/makeblastdb" /opt/bench/bin/ \
    && rm -rf blast.tar.gz "ncbi-blast-${BLAST_VERSION}+"

# ksw2, SSW, Opal and WFA2-lib are fetched by cmake/benchlibs.cmake at configure time.
COPY . /opt/actoralign
WORKDIR /opt/actoralign
RUN cmake -S . -B build-bench -G Ninja \
      -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_CXX_COMPILER=${CXX} \
      -DCMAKE_CXX_FLAGS_RELEASE="-O3 -march=native -DNDEBUG -stdlib=libc++ -Wno-c2y-extensions" \
      -DCMAKE_PREFIX_PATH=/opt/bench \
      -DACTORALIGN_BUILD_BENCHMARKS=ON \
      -DBUILD_TESTING=OFF \
    && cmake --build build-bench --target actoralign actoralign-bench actoralign-executors --parallel ${BUILD_JOBS} \
    && python3 dataset/kernels/generate.py --check \
    && build-bench/actoralign --help >/dev/null \
    && build-bench/actoralign-bench --list=1 | grep -c parasail \
    && seqan-bench --version \
    && blastn -version

ENTRYPOINT ["python3", "benchmarks/benchmark.py"]
CMD ["--help"]
