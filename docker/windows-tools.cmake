# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
#
# What the Windows build needs beside Visual Studio, CMake and Ninja, into a directory of its own: CUDA 13.3.0,
# Qt 6.11.1 and NSIS 3.10, from the archives of their makers. Nothing is installed on the machine.
#
#   cmake -DDEST=ci-tools -P docker/windows-tools.cmake
#
# gives ci-tools/cuda (CUDA_PATH), ci-tools/qt (CMAKE_PREFIX_PATH) and ci-tools/nsis (PATH).
get_filename_component(DEST "${DEST}" ABSOLUTE)

function(get dir url sha256)
    message(STATUS "${url}")
    file(DOWNLOAD "${url}" ${DEST}/archive EXPECTED_HASH SHA256=${sha256} TLS_VERIFY ON)
    file(ARCHIVE_EXTRACT INPUT ${DEST}/archive DESTINATION ${dir})
    file(REMOVE ${DEST}/archive)
endfunction()

# The archives of CUDA and NSIS hold everything in one directory, which is left out; those of Qt do not
function(get_inner dir url sha256)
    get(${DEST}/unpacked ${url} ${sha256})
    file(GLOB inner ${DEST}/unpacked/*)
    file(COPY ${inner}/ DESTINATION ${dir})
    file(REMOVE_RECURSE ${DEST}/unpacked)
endfunction()

# Versions and checksums: https://developer.download.nvidia.com/compute/cuda/redist/redistrib_13.3.0.json
# Not 12.9: its CUB does not compile on Windows for sm_100 and up.
function(get_cuda name version sha256)
    get_inner(${DEST}/cuda https://developer.download.nvidia.com/compute/cuda/redist/${name}/windows-x86_64/${name}-windows-x86_64-${version}-archive.zip ${sha256})
endfunction()
get_cuda(cuda_nvcc 13.3.33 8fed1ab69ed4e637ad76baff572579630674df9ff02570777800782ee5bdfbc5)
get_cuda(cuda_crt 13.3.33 752c528281a06a0ddf89237d760ffd6acde1b9cd59efc35803c2591127ef55f0)
get_cuda(libnvvm 13.3.33 e8e48fcceb3ffeb3e421f29fc40252580c6dfd2a841bea3490782233048a5f00)
get_cuda(cuda_cudart 13.3.29 1feb7dd266813ffe8dbc24e115183a5ac35a4795c8d34aca0df85ab616b64d9c)
get_cuda(cuda_nvtx 13.3.29 027baa3516c9a9c8512721e9bb3d0415c6d6bde93ec9521fa1d39a413f9f1844)
get_cuda(cccl 13.3.3.3.1 607dcfca31da168171fbdae5b7096ade646c4c2b1e0ff2899077dde0ccbdd6fb)

function(get_qt package module sha256)
    get(${DEST}/qt https://download.qt.io/online/qtsdkrepository/windows_x86/desktop/qt6_6111/qt6_6111_msvc2022_64/${package}.win64_msvc2022_64/6.11.1-0-202605090529${module}-Windows-Windows_11_24H2-MSVC2022-Windows-Windows_11_24H2-X86_64.7z ${sha256})
endfunction()
get_qt(qt.qt6.6111 qtbase 7f97edc3937fec7383eb865e010ed5128155bf9c80a563abca450860f3e9bef5)
get_qt(qt.qt6.6111 qtsvg 1d75ccf1f1a8fc78612c2c78bc2448f8f68949096d38ff9afe21980e0cb3d9b5)
get_qt(qt.qt6.6111 qttools 748f455851e0d81cd0e65232f6110840eda2bb980c4a4abf7e58ce97c2ff0f71)   # lconvert, for windeployqt
get_qt(qt.qt6.6111 qttranslations 2da76e41de1ed46542b8648e5d92b18f916817fac1d76121a209d72a0123093c)
get_qt(qt.qt6.6111.addons.qtcharts qtcharts fc1c6a0ab681f0657be393f4e43182d461a3498bbbc32ffab4128f9c99a87b01)

get_inner(${DEST}/nsis https://downloads.sourceforge.net/project/nsis/NSIS%203/3.10/nsis-3.10.zip
    fcdce3229717a2a148e7cda0ab5bdb667f39d8fb33ede1da8dabc336bd5ad110)
