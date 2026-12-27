#!/usr/bin/env bash
# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
# The parts of CUDA 12.9.1 that the build uses, from NVIDIA's own archives into /usr/local/cuda: nvcc,
# cuobjdump, and the headers and static libraries of the runtime. Run by the CI jobs in the
# jfjoch-build image and not at the image build: the image is public, and CUDA not ours to publish.
#
#   docker/install-cuda.sh           # to build for x86-64
#   docker/install-cuda.sh sbsa      # to cross-compile for aarch64
#
# To change the version, take paths and checksums from
# https://developer.download.nvidia.com/compute/cuda/redist/redistrib_<version>.json
set -euo pipefail

arch=${1:-x86_64}
root=/usr/local/cuda
host=$root/targets/x86_64-linux
target=$root/targets/$arch-linux
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

get() {   # get <sha256> <archive> <directory>
    curl -fsSL --retry 3 -o "$tmp/archive" "https://developer.download.nvidia.com/compute/cuda/redist/$2"
    echo "$1  $tmp/archive" | sha256sum -c -
    mkdir -p "$3"
    tar xJf "$tmp/archive" -C "$3" --strip-components=1 --no-same-owner
}

# The compiler runs on x86-64 whatever it compiles for
get 7a1a5b652e5ef85c82b721d10672fc9a2dbaab44e9bd3c65a69517bf53998c35 \
    cuda_nvcc/linux-x86_64/cuda_nvcc-linux-x86_64-12.9.86-archive.tar.xz $root
get ee0de40e8c18068bfcc53e73510e7e7a1a80555205347940df67fa525d24452f \
    cuda_cuobjdump/linux-x86_64/cuda_cuobjdump-linux-x86_64-12.9.82-archive.tar.xz $root

# In an installed toolkit, include and lib64 are those of the host
mkdir -p $host $target/include
mv $root/include $root/lib $host/
ln -s targets/x86_64-linux/include $root/include
ln -s targets/x86_64-linux/lib $root/lib64
if [ "$arch" = sbsa ]; then cp -r $host/include/{crt,fatbinary_section.h} $target/include/; fi

if [ "$arch" = x86_64 ]; then
    libraries="1f6ad42d4f530b24bfa35894ccf6b7209d2354f59101fd62ec4a6192a184ce99 cuda_cudart 12.9.79
               819bc39192955e6ba2067de39b85f30e157de462945e54b12bfdeda429d793fb cuda_nvtx 12.9.79
               8b1a5095669e94f2f9afd7715533314d418179e9452be61e2fde4c82a3e542aa cuda_cccl 12.9.27"
else
    libraries="8b422a3b2cb8452cb678181b0bf9d7aa7342df168b5319c5488ae3b8514101fc cuda_cudart 12.9.79
               dae359c2c51f83a5cd402468f481a82aeb6d32d79dc707d3625607e83cf97ceb cuda_nvtx 12.9.79
               8c3da24801b500f1d9217d191bb4b63e5d2096c8e7d0b7695e876853180ba82f cuda_cccl 12.9.27"
fi
while read -r sha256 name version; do
    get $sha256 $name/linux-$arch/$name-linux-$arch-$version-archive.tar.xz "$tmp/$name"
    cp -a "$tmp/$name/include" $target/
    if [ -d "$tmp/$name/lib" ]; then cp -a "$tmp/$name/lib" $target/; fi   # some are headers only
    rm -r "${tmp:?}/$name"
done <<< "$libraries"
