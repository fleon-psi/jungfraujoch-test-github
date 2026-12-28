// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <tiffio.h>
#include <tiffio.hxx>
#include <cstdint>
#include <cstring>
#include <sstream>

#include "JFJochTIFF.h"
#include "../common/JFJochException.h"


void WriteTIFF(TIFF *tiff, const CompressedImage& image, bool deflate) {

    if (tiff == nullptr)
        throw JFJochException(JFJochExceptionCategory::TIFFGeneratorError, "TIFFStreamOpen error");

    std::vector<uint8_t> buffer;
    image.GetUncompressed(buffer);

    TIFFSetField(tiff, TIFFTAG_IMAGEWIDTH, image.GetWidth());  // set the width of the image
    TIFFSetField(tiff, TIFFTAG_IMAGELENGTH, image.GetHeight());    // set the height of the image

    switch (image.GetMode()) {
        case CompressedImageMode::RGB:
            TIFFSetField(tiff, TIFFTAG_BITSPERSAMPLE, 8);
            TIFFSetField(tiff, TIFFTAG_SAMPLESPERPIXEL, 3);
            TIFFSetField(tiff, TIFFTAG_PHOTOMETRIC, PHOTOMETRIC_RGB);
            TIFFSetField(tiff, TIFFTAG_SAMPLEFORMAT, SAMPLEFORMAT_UINT);
            break;
        case CompressedImageMode::Int8:
            TIFFSetField(tiff, TIFFTAG_BITSPERSAMPLE, 8);
            TIFFSetField(tiff, TIFFTAG_SAMPLESPERPIXEL, 1);
            TIFFSetField(tiff, TIFFTAG_SAMPLEFORMAT, SAMPLEFORMAT_INT);
            break;
        case CompressedImageMode::Int16:
            TIFFSetField(tiff, TIFFTAG_BITSPERSAMPLE, 16);
            TIFFSetField(tiff, TIFFTAG_SAMPLESPERPIXEL, 1);
            TIFFSetField(tiff, TIFFTAG_SAMPLEFORMAT, SAMPLEFORMAT_INT);
            break;
        case CompressedImageMode::Int32:
            TIFFSetField(tiff, TIFFTAG_BITSPERSAMPLE, 32);
            TIFFSetField(tiff, TIFFTAG_SAMPLESPERPIXEL, 1);
            TIFFSetField(tiff, TIFFTAG_SAMPLEFORMAT, SAMPLEFORMAT_INT);
            break;
        case CompressedImageMode::Uint8:
            TIFFSetField(tiff, TIFFTAG_BITSPERSAMPLE, 8);
            TIFFSetField(tiff, TIFFTAG_SAMPLESPERPIXEL, 1);
            TIFFSetField(tiff, TIFFTAG_SAMPLEFORMAT, SAMPLEFORMAT_UINT);
            break;
        case CompressedImageMode::Uint16:
            TIFFSetField(tiff, TIFFTAG_BITSPERSAMPLE, 16);
            TIFFSetField(tiff, TIFFTAG_SAMPLESPERPIXEL, 1);
            TIFFSetField(tiff, TIFFTAG_SAMPLEFORMAT, SAMPLEFORMAT_UINT);
            break;
        case CompressedImageMode::Uint32:
            TIFFSetField(tiff, TIFFTAG_BITSPERSAMPLE, 32);
            TIFFSetField(tiff, TIFFTAG_SAMPLESPERPIXEL, 1);
            TIFFSetField(tiff, TIFFTAG_SAMPLEFORMAT, SAMPLEFORMAT_UINT);
            break;
        case CompressedImageMode::Float16:
            TIFFSetField(tiff, TIFFTAG_BITSPERSAMPLE, 16);
            TIFFSetField(tiff, TIFFTAG_SAMPLEFORMAT, SAMPLEFORMAT_IEEEFP);  // Float format
            TIFFSetField(tiff, TIFFTAG_SAMPLESPERPIXEL, 1);
            break;
        case CompressedImageMode::Float32:
            TIFFSetField(tiff, TIFFTAG_BITSPERSAMPLE, 32);
            TIFFSetField(tiff, TIFFTAG_SAMPLEFORMAT, SAMPLEFORMAT_IEEEFP);  // Float format
            TIFFSetField(tiff, TIFFTAG_SAMPLESPERPIXEL, 1);
            break;
        case CompressedImageMode::Float64:
            TIFFSetField(tiff, TIFFTAG_BITSPERSAMPLE, 64);
            TIFFSetField(tiff, TIFFTAG_SAMPLEFORMAT, SAMPLEFORMAT_IEEEFP);  // Float format
            TIFFSetField(tiff, TIFFTAG_SAMPLESPERPIXEL, 1);
            break;
    }
    // Readers that go by the baseline TIFF tags (PIL, ImageMagick) refuse an image without this one.
    if (image.GetMode() != CompressedImageMode::RGB)
        TIFFSetField(tiff, TIFFTAG_PHOTOMETRIC, PHOTOMETRIC_MINISBLACK);
    TIFFSetField(tiff, TIFFTAG_PLANARCONFIG, PLANARCONFIG_CONTIG);
    TIFFSetField(tiff, TIFFTAG_ORIENTATION, ORIENTATION_TOPLEFT);
    TIFFSetField(tiff, TIFFTAG_COMPRESSION, deflate ? COMPRESSION_ADOBE_DEFLATE : COMPRESSION_NONE);
    TIFFSetField(tiff, TIFFTAG_ROWSPERSTRIP, image.GetHeight());

    if (TIFFWriteEncodedStrip(tiff, 0, buffer.data(), image.GetUncompressedSize()) < 0)
        throw JFJochException(JFJochExceptionCategory::TIFFGeneratorError, "TIFFWriteEncodedStrip error");
}

std::string WriteTIFFToString(const CompressedImage& image, bool deflate) {
    std::stringstream os;

    TIFF *tiff = TIFFStreamOpen("x", (std::ostream *) &os);
    WriteTIFF(tiff, image, deflate);
    TIFFClose(tiff);

    return os.str();
}

void WriteTIFFToFile(const std::string &filename, const CompressedImage& image) {
    TIFF *tiff = TIFFOpen(filename.c_str(), "w");

    WriteTIFF(tiff, image, false);

    TIFFClose(tiff);
}

CompressedImage ReadTIFF(const std::string &s, std::vector<uint8_t> &buffer) {
    if (s.empty())
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid, "No TIFF file provided");
    uint32_t rows_per_string = 0;

    uint16_t elem_size = 0;
    uint16_t format = 0;
    uint32_t cols = 0;
    uint32_t lines = 0;

    std::istringstream input_TIFF_stream(s);
    TIFF* tiff = TIFFStreamOpen("MemTIFF", &input_TIFF_stream);
    if (tiff == nullptr)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,"Not a proper TIFF file");

    TIFFGetField(tiff, TIFFTAG_IMAGEWIDTH, &cols);  // get the width of the image
    TIFFGetField(tiff, TIFFTAG_IMAGELENGTH, &lines);    // get the height of the image
    TIFFGetField(tiff, TIFFTAG_BITSPERSAMPLE, &elem_size);    // get the size of the channels
    TIFFGetField(tiff, TIFFTAG_ROWSPERSTRIP, &rows_per_string);
    TIFFGetField(tiff, TIFFTAG_SAMPLEFORMAT, &format);

    if (elem_size % 8 != 0)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid, "Only byte-aligned TIFF samples are supported");

    const size_t elem_size_bytes = elem_size / 8;
    if (cols == 0 || lines == 0 || elem_size_bytes == 0)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,"Size wrong");

    const size_t scanline_bytes = static_cast<size_t>(cols) * elem_size_bytes;
    if (scanline_bytes != TIFFScanlineSize(tiff))
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid, "TIFFScanlineSize mismatch");

    // Guard the buffer size against overflow: a huge IMAGELENGTH could otherwise wrap
    // scanline_bytes * lines to a small value, undersizing the buffer that TIFFReadScanline writes into.
    if (lines > SIZE_MAX / scanline_bytes)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid, "TIFF image too large");

    buffer.resize(scanline_bytes * lines);

    for (uint32_t i = 0; i < lines; i++) {
        if (TIFFReadScanline(tiff, buffer.data() + static_cast<size_t>(i) * scanline_bytes, i, 0) < 0)
            throw JFJochException(JFJochExceptionCategory::InputParameterInvalid, "TIFFReadScanline error");
    }

    TIFFClose(tiff);

    CompressedImageMode mode = CalcImageMode(elem_size_bytes, (format == SAMPLEFORMAT_IEEEFP), (format == SAMPLEFORMAT_INT));
    return CompressedImage(buffer, cols, lines, mode);
}

std::vector<uint16_t> ReadTIFFFromString16(const std::string &s, uint32_t &cols, uint32_t &lines) {
    std::vector<uint8_t> buffer;
    CompressedImage image = ReadTIFF(s, buffer);

    if (image.GetByteDepth() != sizeof(uint16_t) || image.GetNumChannels() != 1)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid, "Only 16-bit format supported");

    cols = image.GetWidth();
    lines = image.GetHeight();

    std::vector<uint16_t> ret(static_cast<size_t>(cols) * lines);
    memcpy(ret.data(), buffer.data(), buffer.size());
    return ret;
}

void SuppressTIFFErrors() {
    TIFFSetErrorHandler(nullptr);
}
