// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

// Private to the Rugnux implementation files (Rugnux*.cpp): what the phases of one RunPipeline call
// share. Neither the viewer nor the tests include it.

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <deque>
#include <exception>
#include <future>
#include <memory>
#include <mutex>
#include <optional>
#include <thread>
#include <vector>

#include "Rugnux.h"
#include "RugnuxSample.h"
#include "../common/CUDAWrapper.h"
#include "../common/Logger.h"
#include "../common/ScanResultGenerator.h"
#include "../reader/JFJochReader.h"
#include "../image_analysis/IndexAndRefine.h"
#include "../image_analysis/indexing/IndexerThreadPool.h"

// Helpers more than one of the implementation files calls; defined in Rugnux.cpp.
namespace rugnux_internal {
    bool IsFatalResourceError(const std::exception &e);
    // The machine's failure - the card or the host out of memory, a GPU fault - and not the data's: a
    // hypothesis it stopped has not been tested.
    bool IsResourceError(const std::exception &e);
    float BeamCenterNeed_pxl(const DiffractionExperiment &experiment);
    GoniometerAxis ScaleRotation(const GoniometerAxis &g, float k);
    void RaiseFFTBoundForKnownCell(IndexingSettings &settings, const DiffractionExperiment &x);

    // Writing an image to the process file takes the global HDF5 mutex, which is the same mutex every
    // worker thread needs to fetch its next image. The write itself is short, but with a worker per
    // hardware thread they spend longer queueing for the lock than the writing takes: on a 16 Mpx
    // rotation dataset the per-image loop runs 7.7 s with 8 workers and 13.1 s with 48. Give the image
    // sink (ProcessConfig::image_sink) to one thread and let the workers post to it, and the lock has
    // one taker again.
    //
    // A DataMessage does not own its pixels - it points into the reader's buffer - so the raw image is
    // parked in the queue beside it. Without that the worker frees the pixels on its next iteration and
    // the writer reads whatever landed there.
    class ProcessFileWriter {
    public:
        ProcessFileWriter(RugnuxImageSink &writer, size_t capacity)
            : writer_(writer), capacity_(capacity),
              thread_([this] { Run(); }) {}

        // Post one image. Blocks while the queue is full, which is what stops a run whose analysis
        // outpaces its writer from holding every image it has ever processed in memory.
        void Post(const DataMessage &msg, std::shared_ptr<JFJochReaderRawImage> img) {
            std::unique_lock lock(m_);
            space_.wait(lock, [this] { return queue_.size() < capacity_ || failed_; });
            if (failed_)
                return;   // the error is rethrown by Finish(); dropping the rest is deliberate
            queue_.push_back({msg, std::move(img)});
            work_.notify_one();
        }

        // Drain, join, and rethrow whatever the writer thread hit. Must be called before the sink is
        // used for anything else - the end message.
        void Finish() {
            {
                std::lock_guard lock(m_);
                done_ = true;
            }
            work_.notify_one();
            if (thread_.joinable())
                thread_.join();
            if (error_)
                std::rethrow_exception(error_);
        }

        ~ProcessFileWriter() {
            {
                std::lock_guard lock(m_);
                done_ = true;
                failed_ = true;   // an unwinding run should not wait for the backlog to be written
            }
            work_.notify_one();
            space_.notify_all();
            if (thread_.joinable())
                thread_.join();
        }

    private:
        struct Job {
            DataMessage msg;
            std::shared_ptr<JFJochReaderRawImage> img;
        };

        void Run() {
            while (true) {
                Job job;
                {
                    std::unique_lock lock(m_);
                    work_.wait(lock, [this] { return !queue_.empty() || done_; });
                    if (queue_.empty())
                        return;
                    job = std::move(queue_.front());
                    queue_.pop_front();
                }
                space_.notify_one();
                try {
                    // A frame its reader handed over as the file stores it - miniCBF, marCCD - is written
                    // as the int32 image it decodes to: those encodings never leave the process.
                    const CompressionAlgorithm algorithm = job.msg.image.GetCompressionAlgorithm();
                    if (algorithm == CompressionAlgorithm::CBF_BYTE_OFFSET
                        || algorithm == CompressionAlgorithm::UINT16_WIDENED) {
                        const CompressedImage stored = job.msg.image;
                        stored.GetUncompressed(decoded_);
                        job.msg.image = CompressedImage(decoded_.data(), decoded_.size(), stored.GetWidth(),
                                                        stored.GetHeight(), stored.GetMode());
                    }
                    writer_.Write(job.msg);
                } catch (...) {
                    std::lock_guard lock(m_);
                    if (!error_)
                        error_ = std::current_exception();
                    failed_ = true;
                    space_.notify_all();
                    return;
                }
            }
        }

        RugnuxImageSink &writer_;
        const size_t capacity_;
        std::mutex m_;
        std::condition_variable work_;
        std::condition_variable space_;
        std::deque<Job> queue_;
        std::vector<uint8_t> decoded_;
        bool done_ = false;
        bool failed_ = false;
        std::exception_ptr error_;
        std::thread thread_;
    };
}

// The locals of one RunPipeline call that its phases (FirstPassRotationIndexing, ImagePass,
// FitCalibration, ScaleMergeAndSymmetry) read or write, by reference: RunPipeline owns every one of
// them and builds this once, before the first phase. Each phase binds the names it uses at its top,
// so the body below reads exactly as it did inside RunPipeline.
struct PipelineLocals {
    Logger &logger;
    ProcessResult &result;
    RugnuxObserver *observer;
    const bool geometry_prepass;
    const bool full;
    const bool calibration;
    const bool calibration_spots;
    const bool per_image_analysis;
    const bool write_output;
    const int start_image;
    const int end_image;
    const int images_to_process;
    const int prepass_images;
    const int loop_end;
    const std::shared_ptr<const JFJochReaderDataset> &dataset;
    AzimuthalIntegrationMapping &mapping;
    JFJochReceiverPlots &plots;
    RugnuxImageSink *const sink;   // the output pass's image sink; null where it streams to none
    std::unique_ptr<rugnux_internal::ProcessFileWriter> &writer_queue;
    std::unique_ptr<IndexerThreadPool> &indexer_pool;
    std::unique_ptr<IndexAndRefine> &indexer;
    const float indexing_bound_A;
    std::future<LeftoverLatticeCensus> &census_future;
    bool &superseded;
    bool &ambiguity_reference;
    const std::chrono::steady_clock::time_point start_time;
    std::atomic<uint64_t> &total_uncompressed_bytes;
    EndMessage &end_msg;
    // The per-image scalars of an output pass with no image sink, for its end message (RunPipeline).
    std::optional<ScanResultGenerator> &scan_result;
    std::future<std::vector<MtzTable::Batch>> &unmerged_mtz;
    // What the main line holds through its merge (RunPipeline), for the merge to say how much of the card
    // it holds once that is known; null in a probe pass.
    GPUMerge *gpu_merge = nullptr;
    // The canonical pass's post-refinement fit, run beside its merge chain (ScaleMergeAndSymmetry)
    // and joined by RunPipeline when that returns: its log lines and notes wait in these until then.
    Logger postrefine_log = Logger::Buffered();
    std::vector<std::string> postrefine_notes;
    std::future<void> postrefine_ahead;   // last, so on an exception it is waited for first
};
