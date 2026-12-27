# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

# Cross toolchain: x86_64 Ubuntu 24.04 build host -> aarch64 arm64 SBSA.
# Covers DGX Spark (GB10, sm_121) and Grace Hopper (GH200, sm_90) alike -- same host architecture,
# only the CUDA fatbin differs, and that is chosen with -DJFJOCH_CUDA_ARCHITECTURES.
#
# Relies on Debian multiarch rather than a separate sysroot: arm64 libraries live in
# /usr/lib/aarch64-linux-gnu and headers are shared in /usr/include, so CMAKE_LIBRARY_ARCHITECTURE
# is what steers find_library() rather than CMAKE_SYSROOT.
set(CMAKE_SYSTEM_NAME      Linux)
set(CMAKE_SYSTEM_PROCESSOR aarch64)

set(CMAKE_C_COMPILER   aarch64-linux-gnu-gcc)
set(CMAKE_CXX_COMPILER aarch64-linux-gnu-g++)
set(CMAKE_LIBRARY_ARCHITECTURE aarch64-linux-gnu)

# Programs must come from the build host (nvcc, ninja); libraries and headers from the target.
# /opt/eigen-3.4 is listed explicitly: this image installs Eigen from source there rather than as
# libeigen3-dev, and CMAKE_FIND_ROOT_PATH_MODE_PACKAGE ONLY confines find_package to these roots,
# so without it find_package(Eigen3 3.4 REQUIRED) fails even though the headers are present. Eigen
# is header-only, so serving it from outside the target roots is safe.
set(CMAKE_FIND_ROOT_PATH /usr/lib/aarch64-linux-gnu /usr /opt/eigen-3.4)
set(CMAKE_FIND_ROOT_PATH_MODE_PROGRAM NEVER)
set(CMAKE_FIND_ROOT_PATH_MODE_LIBRARY ONLY)
set(CMAKE_FIND_ROOT_PATH_MODE_INCLUDE ONLY)
set(CMAKE_FIND_ROOT_PATH_MODE_PACKAGE ONLY)

# HDF5 runs two try_run() probes (config/ConfigureChecks.cmake); without an emulator the configure
# aborts. libzmq guards its own run-checks with NOT CMAKE_CROSSCOMPILING and needs nothing here.
set(CMAKE_CROSSCOMPILING_EMULATOR /usr/bin/qemu-aarch64-static)

# --- CUDA -------------------------------------------------------------------------------------
# nvcc is an x86_64 binary that emits aarch64 host code: -ccbin picks the cross host compiler and
# -target-dir picks which targets/<dir> tree supplies CUDA's headers and libraries.
set(CMAKE_CUDA_COMPILER      /usr/local/cuda/bin/nvcc)
set(CMAKE_CUDA_HOST_COMPILER aarch64-linux-gnu-g++)
# fatbinary_section.h ships ONLY in targets/x86_64-linux/include -- it is a host-side codegen header,
# not a target one -- so -target-dir alone leaves the generated .stub.c unable to find it and EVERY
# .cu fails with "fatbinary_section.h: No such file or directory". The header is architecture-neutral,
# so adding the host include dir back is correct rather than a workaround.
set(CMAKE_CUDA_FLAGS_INIT    "-target-dir sbsa-linux -I/usr/local/cuda/include")
# Without this, find_package(CUDAToolkit) resolves against the x86_64 tree and hands back x86
# libraries.
set(CUDAToolkit_ROOT /usr/local/cuda/targets/sbsa-linux)
