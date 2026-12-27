# Jungfraujoch XDS plugin - third-party software notices

The Jungfraujoch XDS plugin is licensed under **GPL-3.0** (see `LICENSE`). It statically links the
third-party components below, and its entry points are adapted from Durin; their verbatim license texts are in `licenses/`.

| Component | Version | Copyright | License (SPDX) | License text |
|---|---|---|---|---|
| [HDF5](https://github.com/HDFGroup/hdf5) | 2.2.0 | The HDF Group; UIUC | BSD-3-Clause-style + Apache-2.0 | `licenses/hdf5.txt` |
| [zlib-ng](https://github.com/zlib-ng/zlib-ng) | 2.3.3 | Jean-loup Gailly and Mark Adler; the zlib-ng contributors | Zlib | `licenses/zlib.txt` |
| [Zstandard](https://github.com/facebook/zstd) | 1.5.7 | Meta Platforms, Inc. | BSD-3-Clause OR GPL-2.0-only (used under BSD-3-Clause) | `licenses/zstd.txt` |
| [LZ4](https://github.com/lz4/lz4) | 1.9.4 (vendored) | Yann Collet | BSD-2-Clause | `licenses/lz4.txt` |
| [Bitshuffle](https://github.com/kiyo-masui/bitshuffle) | (vendored) | Kiyoshi Masui | MIT | `licenses/bitshuffle.txt` |
| [Bitshuffle (h-perf)](https://github.com/kalcutter/bitshuffle) | (vendored) | Kal Conley | Apache-2.0 | `licenses/bitshuffle-hperf.txt` |
| [Durin](https://github.com/DiamondLightSource/durin) (adapted: `plugin.h`, `plugin.cpp`) | - | Diamond Light Source Ltd.; Global Phasing Ltd. | BSD-3-Clause | `licenses/durin.txt` |
