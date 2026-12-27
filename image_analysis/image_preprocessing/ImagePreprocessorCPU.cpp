// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "ImagePreprocessorCPU.h"

#include <algorithm>
#include <limits>
#include <type_traits>

ImagePreprocessorCPU::ImagePreprocessorCPU(const DiffractionExperiment &experiment, const PixelMask &mask)
    : ImagePreprocessor(experiment),
      mask_bits(mask.GetPackedMask()),
      run_mask_bits(mask.GetPackedRunMask()) {
    if (mask.GetMask().size() != npixels)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              "Pixel mask size doesn't match the image");
}

ImageStatistics ImagePreprocessorCPU::Analyze(ImagePreprocessorBuffer &processed_image, const uint8_t *image_ptr, CompressedImageMode image_mode) {
    if (processed_image.size() != npixels)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid, "Processed image size mismatch");

    ImageStatistics ret{};
    AnalyzeBlock(processed_image, 0, image_ptr, npixels, image_mode, ret);
    return ret;
}

void ImagePreprocessorCPU::AnalyzeBlock(ImagePreprocessorBuffer &processed_image, size_t first, const uint8_t *input,
                                        size_t n, CompressedImageMode image_mode, ImageStatistics &stats) {
    switch (image_mode) {
        case CompressedImageMode::Int8:
            return AnalyzeBlock<int8_t>(processed_image, first, input, n, INT8_MIN, INT8_MAX, stats);
        case CompressedImageMode::Int16:
            return AnalyzeBlock<int16_t>(processed_image, first, input, n, INT16_MIN, INT16_MAX, stats);
        case CompressedImageMode::Int32:
            return AnalyzeBlock<int32_t>(processed_image, first, input, n, INT32_MIN, INT32_MAX, stats);
        case CompressedImageMode::Uint8:
            return AnalyzeBlock<uint8_t>(processed_image, first, input, n, UINT8_MAX, UINT8_MAX, stats);
        case CompressedImageMode::Uint16:
            return AnalyzeBlock<uint16_t>(processed_image, first, input, n, UINT16_MAX, UINT16_MAX, stats);
        case CompressedImageMode::Uint32:
            return AnalyzeBlock<uint32_t>(processed_image, first, input, n, UINT32_MAX, UINT32_MAX, stats);
        default:
            throw JFJochException(JFJochExceptionCategory::InputParameterInvalid, "RGB/float mode not supported");
    }
}

namespace {

// A run is cut at MAX_RUN pixels, which is what lets AnalyzeRun take its sum in two 32-bit halves.
constexpr size_t MAX_RUN = 32768;

// The pixels of a run with none masked. A loop of nothing but plain reductions, and a function of its
// own with its own accumulators, so that it vectorises with GCC and clang alike: the counts and the sum
// are additions, and the extremes are taken over keys that order as the values do (a signed type's sign
// bit flipped), where a pixel that does not count gives the key no maximum or minimum can be moved by
// (GCC leaves a std::max of a selected value scalar). The sum is taken of the pixel masked in its own
// width, in two halves - each value's low 16 bits, and the rest - which MAX_RUN pixels cannot overflow in
// 32 bits, so the loop keeps the vector width of the image it writes. All integers, so these are the
// statistics of the pixel-by-pixel tests, whatever the order.
template<class T>
void AnalyzeRun(const T *image, int32_t *out, size_t n, T err_pixel_val, T sat_pixel_val,
                uint64_t &n_error_out, uint64_t &n_saturated_out, int64_t &sum_out, T &max_out, T &min_out) {
    using U = std::make_unsigned_t<T>;
    using Wide = std::conditional_t<std::is_signed_v<T>, int64_t, uint64_t>;
    constexpr U flip = std::is_signed_v<T> ? static_cast<U>(U{1} << (8 * sizeof(T) - 1)) : U{0};
    uint32_t n_error = 0, n_saturated = 0;
    uint32_t sum_lo = 0;
    int32_t sum_hi = 0;
    U key_max = static_cast<U>(max_out) ^ flip, key_min = static_cast<U>(min_out) ^ flip;
    for (size_t i = 0; i < n; i++) {
        const T v = image[i];
        // Error/invalid marker = the pixel type's extreme value (0xFFFFFFFF for EIGER uint32). Tested
        // before saturation, since for unsigned types the marker also exceeds sat_pixel_val (which is
        // clipped to the HDF5 saturation_value).
        const bool is_error = v == err_pixel_val;
        const bool is_saturated = !is_error & (v >= sat_pixel_val);
        const U counted = static_cast<U>(-static_cast<int>(!is_error & !is_saturated));   // all bits, or none
        out[i] = is_error ? INT32_MIN : is_saturated ? INT32_MAX : static_cast<int32_t>(v);
        n_error += is_error;
        n_saturated += is_saturated;
        const T add = static_cast<T>(static_cast<U>(v) & counted);
        sum_lo += static_cast<uint32_t>(add) & 0xFFFFu;
        sum_hi += static_cast<int32_t>(static_cast<Wide>(add) >> 16);
        const U key = static_cast<U>(v) ^ flip;
        key_max = std::max<U>(key_max, key & counted);
        key_min = std::min<U>(key_min, key | static_cast<U>(~counted));
    }
    n_error_out += n_error;
    n_saturated_out += n_saturated;
    sum_out += static_cast<int64_t>(sum_hi) * 65536 + sum_lo;
    max_out = static_cast<T>(key_max ^ flip);
    min_out = static_cast<T>(key_min ^ flip);
}

} // namespace

template<class T>
void ImagePreprocessorCPU::AnalyzeBlock(ImagePreprocessorBuffer &processed_image, size_t first, const uint8_t *input,
                                        size_t n, T err_pixel_val, T sat_pixel_val, ImageStatistics &ret) {
    auto image = reinterpret_cast<const T *>(input);
    int32_t *out = processed_image.data() + first;

    if (sat_pixel_val > saturation_limit)
        sat_pixel_val = static_cast<T>(saturation_limit);

    uint64_t n_masked = 0, n_error = 0, n_saturated = 0;
    int64_t sum = 0;
    T vmax = std::numeric_limits<T>::lowest(), vmin = std::numeric_limits<T>::max();
    // Runs of whole mask words with no pixel masked - nearly all of a detector - go to AnalyzeRun, and
    // runs of whole words under the device mask (the gaps between modules) are filled without their
    // pixels being looked at; the rest is tested pixel by pixel.
    for (size_t i = 0; i < n;) {
        const size_t word = (first + i) / 32;
        if ((first + i) % 32 == 0) {
            size_t end = i;
            while (end + 32 <= n && end - i < MAX_RUN && mask_bits[(first + end) / 32] == 0)
                end += 32;
            if (end > i) {
                AnalyzeRun(image + i, out + i, end - i, err_pixel_val, sat_pixel_val, n_error, n_saturated, sum,
                           vmax, vmin);
                i = end;
                continue;
            }
            while (end + 32 <= n && mask_bits[(first + end) / 32] == UINT32_MAX
                   && run_mask_bits[(first + end) / 32] == 0)
                end += 32;
            if (end > i) {
                std::fill(out + i, out + end, INT32_MIN);
                n_masked += end - i;
                i = end;
                continue;
            }
        }
        const T v = image[i];
        const bool masked = (mask_bits[word] >> ((first + i) % 32)) & 1U;
        const bool run_masked = masked && ((run_mask_bits[word] >> ((first + i) % 32)) & 1U);
        const bool is_error = v == err_pixel_val;
        const bool is_saturated = !is_error && v >= sat_pixel_val;
        const bool valid = !is_error && !is_saturated;
        out[i] = (masked || is_error) ? INT32_MIN : is_saturated ? INT32_MAX : static_cast<int32_t>(v);
        n_masked += masked;
        n_error += !masked && is_error;
        n_saturated += !masked && is_saturated;
        // A pixel masked only by what a run determined still counts in the sum (see ImageStatistics).
        if (valid && (!masked || run_masked))
            sum += v;
        if (valid && !masked) {
            vmax = std::max(vmax, v);
            vmin = std::min(vmin, v);
        }
        i++;
    }
    ret.masked_pixel_count += n_masked;
    ret.error_pixel_count += n_error;
    ret.saturated_pixel_count += n_saturated;
    ret.pixel_sum += sum;
    if (n_masked + n_error + n_saturated < n) {   // some pixel counted
        ret.max_value = std::max<long long>(ret.max_value, vmax);
        ret.min_value = std::min<long long>(ret.min_value, vmin);
    }
}
