# Replication of "Efficient Incremental Penetration Depth Estimation between
# Convex Geometries" (IROS 2024), CPU only.
#
# Build:  docker build -t osrr/weigao95__mind-fcl:demo .
# Demo:   docker run --rm osrr/weigao95__mind-fcl:demo
# Tests:  docker run --rm osrr/weigao95__mind-fcl:demo docker/run_tests.sh
# Authors' benchmark: ... build/test/mpr_refine_benchmark
FROM ubuntu:22.04

RUN apt-get update \
 && apt-get install -y --no-install-recommends \
      build-essential cmake libeigen3-dev libccd-dev libfcl-dev \
      python3 python3-numpy python3-scipy \
 && rm -rf /var/lib/apt/lists/*

ARG JOBS=3
WORKDIR /opt/mind-fcl
COPY CMakeLists.txt fcl-config.cmake.in fcl.pc.in package.xml LICENSE ./
COPY CMakeModules CMakeModules
COPY include include
COPY src src
COPY test test
RUN cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
 && cmake --build build -j "${JOBS}"

COPY docker docker
RUN cmake -S docker -B /opt/bench -DCMAKE_BUILD_TYPE=Release \
 && cmake --build /opt/bench -j "${JOBS}"

RUN useradd --create-home demo && chown -R demo /opt/mind-fcl/build
USER demo
CMD ["python3", "docker/run_demo.py"]
