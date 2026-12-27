// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "JFJochReceiverDarkMask.h"
#include "../frame_serialize/CBORStream2Serializer.h"

JFJochReceiverDarkMask::JFJochReceiverDarkMask(const DiffractionExperiment &in_experiment,
                                               const PixelMask &in_pixel_mask,
                                               ImagePuller &in_image_puller,
                                               ImagePusher &in_image_pusher,
                                               Logger &in_logger,
                                               int64_t forward_and_sum_nthreads,
                                               const SpotFindingSettings &in_spot_finding_settings,
                                               JFJochReceiverCurrentStatus &in_current_status,
                                               JFJochReceiverPlots &in_plots,
                                               ImageBuffer &in_image_buffer)
    : JFJochReceiverStream(in_experiment,
                           in_pixel_mask,
                           in_image_puller,
                           in_image_pusher,
                           in_logger,
                           forward_and_sum_nthreads,
                           in_spot_finding_settings,
                           in_current_status,
                           in_plots,
                           in_image_buffer),
      mask_buffer(nthreads),
      dark_mask_analysis(in_experiment.GetDarkMaskSettings(), in_experiment.GetPixelsNum()) {
    StartThreads();
}

JFJochReceiverDarkMask::~JFJochReceiverDarkMask() {
    cancelled = true;
    JoinThreads();
}

void JFJochReceiverDarkMask::OnImage(uint32_t id, DataMessage &data_msg, std::chrono::steady_clock::time_point received) {
    CountImage(data_msg);

    dark_mask_analysis.AnalyzeImage(data_msg, mask_buffer[id]);

    auto loc = image_buffer.GetImageSlot();

    if (loc == nullptr)
        writer_queue_full = true;
    else {
        auto writer_buffer = (uint8_t *) loc->GetImage();
        CBORStream2Serializer serializer(writer_buffer, experiment.GetImageBufferLocationSize());
        if (SerializeImageOrDrop(serializer, data_msg, *loc,
                                 experiment.GetImageBufferLocationSize(), logger)) {
            loc->SetImageNumber(data_msg.number);
            loc->SetImageSize(serializer.GetBufferSize());
            loc->SetIndexed(false);
            loc->release();
        }
    }
}

// A dark mask run has frames and no images.
int64_t JFJochReceiverDarkMask::ExpectedImages() const {
    return experiment.GetFrameNum();
}

JFJochReceiverOutput JFJochReceiverDarkMask::GetFinalStatistics() const {
    JFJochReceiverOutput ret = JFJochReceiver::GetFinalStatistics();
    ret.dark_mask_result = dark_mask_analysis.GetMask();
    return ret;
}
