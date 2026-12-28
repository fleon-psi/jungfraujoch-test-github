# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""What the images must be, worked out in numpy without any code of Jungfraujoch, and readers for the
formats the broker answers with."""

import io
import os
import struct

os.environ["OMP_NUM_THREADS"] = "1"  # bitshuffle starts a thread on every core for each image, which is slower
import bitshuffle
import cbor2
import numpy as np
import tifffile

HC = 12.39854  # keV x Angstrom, as in common/Definitions.h; 1e-5 above the exact 12.398420
MODULE = (512, 1024)  # lines, columns of a module as read out


def random_module_images(n_images, n_modules, dtype=np.int16, low=0, high=20000):
    """Images as the detector reads them out, (image, module, line, column); all pixels differ, the same every run."""
    return np.random.default_rng(20261228).integers(low, high, (n_images, n_modules, *MODULE), dtype)


def as_uploaded(image):
    """The body of PUT /config/internal_generator_image: two bytes for every pixel of every module.
    The mock card hands these bytes to the broker as its own output, whatever the depth of the output,
    so of an image of 32 bits only the first half of a module can be given; the rest is zero."""
    return b"".join(module.tobytes()[:2 * module.size].ljust(2 * module.size, b"\0") for module in image)


def assemble(image, detector, gap):
    """The full image out of the module images; `detector` as in the configuration file, `gap` the value
    between the modules. The pixels that touch another chip are twice as large, 512 lines are stored as 514
    and 1024 columns as 1030: a large pixel takes two (at the corner of four chips, four) and its count is shared."""
    lines, columns = np.arange(512), np.arange(1024)
    line_share, column_share = np.isin(lines, (255, 256)) + 1, np.isin(columns % 256, (0, 255)) + 1
    column_share[[0, -1]] = 1
    share = np.outer(line_share, column_share)
    stored = np.where((image > np.iinfo(image.dtype).min) & (image < np.iinfo(image.dtype).max),
                      (image / share).astype(image.dtype), image)
    stored = stored.repeat(line_share, axis=1).repeat(column_share, axis=2)

    if "standard_geometry" in detector:
        g = detector["standard_geometry"]
        places = [dict(x0=(m % g["modules_in_row"]) * (1030 + g["gap_x"]), y0=(m // g["modules_in_row"]) * (514 + g["gap_y"]),
                       fast_axis="Xp", slow_axis="Yp") for m in range(g["nmodules"])]
    else:
        places = detector["custom_geometry"]
    step = {"Xp": (1, 0), "Xn": (-1, 0), "Yp": (0, 1), "Yn": (0, -1)}
    line, column = np.mgrid[:514, :1030]
    x = [p["x0"] + column * step[p["fast_axis"]][0] + line * step[p["slow_axis"]][0] for p in places]
    y = [p["y0"] + column * step[p["fast_axis"]][1] + line * step[p["slow_axis"]][1] for p in places]
    full = np.full((np.max(y) + 1, np.max(x) + 1), gap, image.dtype)
    full[np.array(y), np.array(x)] = stored
    return full[::-1] if detector["mirror_y"] else full


def read_tiff(data):
    return tifffile.imread(io.BytesIO(data))


def write_tiff(array):
    out = io.BytesIO()
    tifffile.imwrite(out, array)
    return out.getvalue()


def compress(array):
    """bitshuffle/LZ4 with the header DECTRIS and HDF5 put in front: total size and block size in bytes, big endian."""
    block = 8192 // array.itemsize
    return struct.pack(">QI", array.nbytes, 8192) + bitshuffle.compress_lz4(array, block).tobytes()


def decompress(data, algorithm, shape, dtype):
    unpack = {"bslz4": bitshuffle.decompress_lz4, "bszstd": bitshuffle.decompress_zstd}[algorithm]
    size, block = struct.unpack(">QI", data[:12])
    assert size == np.prod(shape) * dtype.itemsize
    return unpack(np.frombuffer(data, np.uint8, offset=12), shape, dtype, block // dtype.itemsize)


# RFC 8746 typed arrays, little endian
CBOR_TYPES = {64: "u1", 69: "<u2", 70: "<u4", 71: "<u8", 72: "i1", 77: "<i2", 78: "<i4", 79: "<i8",
              84: "<f2", 85: "<f4", 86: "<f8"}


def cbor_array(tag):
    """A typed array of the image stream: multi-dimensional (tag 40) or not, compressed (DECTRIS tag 56500) or not."""
    shape = None
    if tag.tag == 40:
        shape, tag = tag.value
    dtype = np.dtype(CBOR_TYPES[tag.tag])
    if isinstance(tag.value, cbor2.CBORTag):
        algorithm, _, data = tag.value.value
        return decompress(data, algorithm, tuple(shape), dtype)
    array = np.frombuffer(tag.value, dtype)
    return array if shape is None else array.reshape(shape)


def to_cbor_array(array):
    """The same in the other direction, as a DECTRIS detector sends its images."""
    tag = next(t for t, name in CBOR_TYPES.items() if np.dtype(name) == array.dtype)
    data = cbor2.CBORTag(56500, ["bslz4", array.itemsize, compress(array)])
    return cbor2.CBORTag(40, [list(array.shape), cbor2.CBORTag(tag, data)])
