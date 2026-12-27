// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <cerrno>
#include <cstring>
#include <fstream>
#include <iterator>
#include "../common/JFJochMath.h"
#ifndef _WIN32
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#endif

#include "JFJochImageReadingWorker.h"
#include "../reader/JFJochReaderImage.h"   // JFJochReaderImage + GAP/ERROR/SATURATED sentinels
#include "../image_analysis/geom_refinement/AssignSpotsToRings.h"
#include "../image_analysis/spot_finding/StrongPixelSet.h"
#include "../image_analysis/spot_finding/SpotUtils.h"
#include "../image_analysis/spot_finding/ImageSpotFinder.h"
#include <QVector>
#include <QMutexLocker>
#include <QFileInfo>
#include <algorithm>

#include "../preview/JFJochTIFF.h"
#include "../image_analysis/beam_stop/ShadowFinder.h"
#include "../image_analysis/geom_refinement/BeamCenterFromBackground.h"
#include "../rugnux/RugnuxDefaults.h"
#include "../rugnux/RugnuxCommandLine.h"
#include "../broker/ModulePlacementConvert.h"
#include "../rugnux/RugnuxSample.h"
#include "../rugnux/Rugnux.h"   // ProcessConfig

namespace {
    enum class PreflightResult {
        Ok,
        NotYetVisible,      // ENOENT, ESTALE, etc.
        PermissionDenied,   // EACCES, EPERM
        IsDirectory,
        OtherError
    };

    PreflightResult preflight_open_ro(const QString& filename, std::string& reason_out) {
        reason_out.clear();

#ifndef _WIN32
        const QByteArray path = filename.toLocal8Bit();
        errno = 0;
        const int fd = ::open(path.constData(), O_RDONLY | O_CLOEXEC);
        if (fd >= 0) {
            struct stat st;
            if (fstat(fd, &st) == 0 && S_ISDIR(st.st_mode)) {
                ::close(fd);
                reason_out = "Path is a directory";
                return PreflightResult::IsDirectory;
            }
            ::close(fd);
            return PreflightResult::Ok;
        }

        const int e = errno;
        reason_out = fmt::format("{} (errno={} {})", std::strerror(e), e, std::strerror(e));

        // NFS can transiently report missing/stale entries.
        if (e == ENOENT || e == ESTALE || e == EIO || e == ETIMEDOUT || e == ENOTCONN)
            return PreflightResult::NotYetVisible;

        if (e == EACCES || e == EPERM)
            return PreflightResult::PermissionDenied;

        if (e == EISDIR)
            return PreflightResult::IsDirectory;

        return PreflightResult::OtherError;
#else
        // No NFS-style transient-errno semantics off POSIX; use a portable check.
        const QFileInfo info(filename);
        if (!info.exists()) {
            reason_out = "File not visible yet";
            return PreflightResult::NotYetVisible;
        }
        if (info.isDir()) {
            reason_out = "Path is a directory";
            return PreflightResult::IsDirectory;
        }
        if (!info.isReadable()) {
            reason_out = "Permission denied";
            return PreflightResult::PermissionDenied;
        }
        return PreflightResult::Ok;
#endif
    }
}

JFJochImageReadingWorker::JFJochImageReadingWorker(const SpotFindingSettings &settings,
                                                   const DiffractionExperiment &experiment, QObject *parent)
    : QObject(parent),
      indexing_settings(experiment.GetIndexingSettings()),
      azint_settings(experiment.GetAzimuthalIntegrationSettings()),
      bragg_settings(experiment.GetBraggIntegrationSettings()),
      scaling_settings(experiment.GetScalingSettings()) {
    qRegisterMetaType<QVector<QRect>>("QVector<QRect>");
    qRegisterMetaType<BrokerStatus>("BrokerStatus");
    qRegisterMetaType<ROIDefinition>("ROIDefinition");
    qRegisterMetaType<BraggIntegrationSettings>("BraggIntegrationSettings");
    qRegisterMetaType<ScalingSettings>("ScalingSettings");
    qRegisterMetaType<RunData>("RunData");
    qRegisterMetaType<QVector<RunData>>("QVector<RunData>");
    qRegisterMetaType<QVector<qint64>>("QVector<qint64>");
    qRegisterMetaType<ReferenceMtzInfo>("ReferenceMtzInfo");
    qRegisterMetaType<ModuleGeometryInfo>("ModuleGeometryInfo");
    spot_finding_settings = settings;

    indexing = std::make_unique<IndexerThreadPool>(indexing_settings, IndexerConstruction::OnFirstUse);
    http_reader.Experiment(experiment);
    hdf5_reader.Experiment(experiment);
    cbf_reader.Experiment(experiment);
    marccd_reader.Experiment(experiment);
    smv_reader.Experiment(experiment);
    sfrm_reader.Experiment(experiment);

    autoload_timer = new QTimer(this);
    autoload_timer->setInterval(autoload_interval);
    connect(autoload_timer, &QTimer::timeout, this, &JFJochImageReadingWorker::AutoLoadTimerExpired);

    status_timer = new QTimer(this);
    status_timer->setInterval(status_interval);
    connect(status_timer, &QTimer::timeout, this, &JFJochImageReadingWorker::StatusTimerExpired);

    file_open_retry_timer = new QTimer(this);
    file_open_retry_timer->setSingleShot(true);
    connect(file_open_retry_timer, &QTimer::timeout, this, &JFJochImageReadingWorker::FileOpenRetryTimerExpired);
}


void JFJochImageReadingWorker::ResetFileOpenRetry_i() {
    // Assumes m locked!
    if (file_open_retry_timer)
        file_open_retry_timer->stop();

    // Signal UI to close the dialog if we were active
    if (file_open_retry_active)
        emit fileLoadRetryStatus(false, "");

    file_open_retry_active = false;
    file_open_retry_warned = false;
    file_open_retry_attempts = 0;
    file_open_retry_delay_ms = 50;
    file_open_retry_elapsed.invalidate();
    pending_load = {};
}

void JFJochImageReadingWorker::ScheduleFileOpenRetry_i(const QString& reason) {
    // Assumes m locked!
    if (!file_open_retry_active) {
        file_open_retry_active = true;
        file_open_retry_warned = false;
        file_open_retry_attempts = 0;
        file_open_retry_delay_ms = 50;
        file_open_retry_elapsed.restart();
    }

    if (!file_open_retry_warned) {
        file_open_retry_warned = true;
        logger.Warning(fmt::format(
            "File '{}' not available yet (GPFS/NFS). Retrying with back-off up to 10 s. Reason: {}",
            pending_load.filename.toStdString(), reason.toStdString()));

        // Signal UI to show the dialog
        emit fileLoadRetryStatus(true, fmt::format("Waiting for file {} to appear on disk...", pending_load.filename.toStdString()).c_str());
    } else {
        logger.Debug(fmt::format(
            "Retry pending for file '{}'. Reason: {}",
            pending_load.filename.toStdString(), reason.toStdString()));
    }

    if (file_open_retry_elapsed.isValid() && file_open_retry_elapsed.elapsed() >= 10'000) {
        std::string msg = fmt::format(
            "Timed out waiting for file '{}' after 10 s ({} attempt(s))",
            pending_load.filename.toStdString(), file_open_retry_attempts);

        logger.Error(msg);

        // Reset first (closes the progress dialog)
        ResetFileOpenRetry_i();

        // Then show the error dialog
        emit fileLoadError("File Open Timeout", QString::fromStdString(msg));
        return;
    }

    const int delay = file_open_retry_delay_ms;
    file_open_retry_delay_ms = std::min(file_open_retry_delay_ms * 2, file_open_retry_delay_max_ms);

    if (file_open_retry_timer)
        file_open_retry_timer->start(delay);
}

void JFJochImageReadingWorker::FileOpenRetryTimerExpired() {
    PendingLoadRequest req;

    QMutexLocker ul(&m);

    if (!file_open_retry_active)
        return;

    req = pending_load;

    // Re-trigger LoadFile, but keep retry=true so we stay in the retry loop.
    LoadFile_i(req.filename, req.image_number, req.summation, true);
}

void JFJochImageReadingWorker::LoadFile_i(const QString &filename, qint64 image_number, qint64 summation, bool retry) {
       try {
        // The file (in file mode) is already open: nothing to (re)read, just move to the requested
        // image. Without this, a caller that re-issues LoadFile per image instead of LoadImage (e.g.
        // a D-Bus client stepping through a dataset) pays a full close+reopen+reparse of the HDF5
        // dataset for every single image, instead of the cheap single-image read LoadImage does.
        // This also means re-opening the SAME path never re-reads it. That is deliberate: SWMR /
        // growing files are not supported anywhere in the reader stack - a file we open is expected
        // to be final (see JFJochHDF5Reader) - so there is no legitimate reason to re-read a path
        // that is already open. A file still being written is picked up by closing and reopening.
        if (!http_mode && !filename.isEmpty() && filename == current_file) {
            LoadImage_i(image_number, summation);
            return;
        }

        std::shared_ptr<const JFJochReaderDataset> dataset;
        auto start = std::chrono::high_resolution_clock::now();

        if (filename.startsWith("http://") || filename.startsWith("https://")) {
            http_mode = true;
            cbf_mode = false;
            http_reader.ReadURL(filename.toStdString());
            total_images = http_reader.GetNumberOfImages();
            dataset = http_reader.GetDataset();
            SetHttpConnected_i(true, filename);
            EmitModuleGeometry_i(ModuleGeometryInfo::State::Held, "it is not used on a live stream");
            status_timer->start();
            if (image_number < 0)
                setAutoLoadMode_i(AutoloadMode::HTTPSync);
            else
                setAutoLoadMode_i(AutoloadMode::None);

        } else {
            http_mode = false;
            status_timer->stop();
            SetHttpConnected_i(false, "");

            if (retry) {
                pending_load.filename = filename;
                pending_load.image_number = image_number;
                pending_load.summation = summation;

                std::string reason;
                const PreflightResult pr = preflight_open_ro(filename, reason);

                switch (pr) {
                    case PreflightResult::Ok:
                        break;
                    case PreflightResult::NotYetVisible:
                        ScheduleFileOpenRetry_i(QString::fromStdString(reason));
                        return; // IMPORTANT: do not try to open the file yet
                    case PreflightResult::PermissionDenied:
                        logger.Error(fmt::format(
                            "Permission denied opening '{}' (read-only preflight failed: {}). Not retrying.",
                            filename.toStdString(), reason));
                        emit fileLoadError("Permission Denied", QString::fromStdString(reason));
                        ResetFileOpenRetry_i();
                        return;
                    case PreflightResult::IsDirectory:
                        logger.Error(fmt::format(
                            "Error opening '{}': {}. Not retrying.",
                            filename.toStdString(), reason));
                        emit fileLoadError("Cannot open directory", QString::fromStdString(reason));
                        ResetFileOpenRetry_i();
                        return;
                    case PreflightResult::OtherError:
                        logger.Error(fmt::format(
                            "Other error '{}' (read-only preflight failed: {}). Not retrying.",
                            filename.toStdString(), reason));
                        emit fileLoadError("File Open Error", QString::fromStdString(reason));
                        ResetFileOpenRetry_i();
                        return;
                }

                // At this point we will attempt the real open.
                file_open_retry_attempts++;
            }

            // Naming one frame of a raw sweep opens the whole sweep it belongs to; anything else
            // is HDF5. The three raw formats are told apart by their CONTENT, never by the file
            // name - ".img" is used by all of miniCBF, marCCD and SMV depending on the writer.
            // Release the previously open file first, so switching format leaves nothing behind.
            file_reader->Close();
            if (raw_reader_)
                raw_reader_->Close();   // a raw sweep showing one of its runs has both open
            raw_reader_ = nullptr;
            raw_runs_.clear();
            raw_active_ = "Original";
            const std::string path = filename.toStdString();
            // The files of one dataset, where the open dialog gave several: this one and the rest. A module
            // geometry file among them (told by its contents) is theirs, and is kept for the files opened later.
            std::vector<std::string> files;
            bool geometry_given = false;
            if (pending_files_.contains(filename))
                for (const auto &f: pending_files_) {
                    if (HoldsModuleGeometryOnly(f.toStdString())) {
                        geometry_file_ = f;
                        geometry_kind_ = ModuleGeometryKindOf(f.toStdString());
                        geometry_hold_.Clear();
                        geometry_given = true;
                    } else
                        files.push_back(f.toStdString());
                }
            else
                files.push_back(path);
            pending_files_.clear();
            dataset_files_.clear();
            for (const auto &f: files)
                dataset_files_ << QString::fromStdString(f);
            // An HDF5 file that says nothing of its detector is read as a CrystFEL geometry lays it out. A file
            // that states its detector (NXmx) is read by that, and takes the geometry's panels as its modules below.
            const std::string geometry = geometry_file_.toStdString();
            const bool lays_out = geometry_kind_ == ModuleGeometryKind::CrystFEL && !HoldsNXmxDetector(path);
            QString geometry_misfit;
            read_through_geometry_ = false;
            cbf_mode = true;
            if (geometry_given && lays_out) {
                file_reader = &xfel_reader;
                xfel_reader.ReadFiles(files, geometry);
                read_through_geometry_ = true;
            } else if (JFJochXFELReader::CanReadPanelTable(path)) {
                file_reader = &xfel_reader;
                xfel_reader.ReadPanelTable(files);
            } else if (JFJochXFELReader::CanReadCXI(path)) {
                file_reader = &xfel_reader;
                xfel_reader.ReadCXI(files);
            } else if (JFJochXTCReader::CanRead(path)) {
                file_reader = &xtc_reader;
                xtc_reader.ReadFiles(files);
            } else if (JFJochCBFReader::CanRead(path)) {
                file_reader = &cbf_reader;
                cbf_reader.ReadFiles(path);
            } else if (JFJochMarCCDReader::CanRead(path)) {
                file_reader = &marccd_reader;
                marccd_reader.ReadFiles(path);
            } else if (JFJochSMVReader::CanRead(path)) {
                file_reader = &smv_reader;
                smv_reader.ReadFiles(path);
            } else if (JFJochSFRMReader::CanRead(path)) {
                file_reader = &sfrm_reader;
                sfrm_reader.ReadFiles(path);
            } else if (JFJochTIFFReader::CanRead(path)) {
                // A TIFF that is not marCCD: one picture to look at, e.g. a pixel mask rugnux wrote.
                file_reader = &tiff_reader;
                tiff_reader.ReadFile(path);
            } else {
                // The geometry held from an earlier file lays this one out, if it describes its frames
                if (lays_out) {
                    try {
                        file_reader = &xfel_reader;
                        xfel_reader.ReadFiles(files, geometry);
                        read_through_geometry_ = true;
                    } catch (const std::exception &e) {
                        geometry_misfit = e.what();
                        xfel_reader.Close();
                    }
                }
                if (!read_through_geometry_) {
                    cbf_mode = false;
                    file_reader = &hdf5_reader;
                    hdf5_reader.ReadFile(path);
                }
            }
            if (const auto read = file_reader->GetDataset())
                file_modules_ = read->experiment.GetModules();
            if (read_through_geometry_)
                EmitModuleGeometry_i(ModuleGeometryInfo::State::Applied, "");
            else if (!geometry_misfit.isEmpty())
                EmitModuleGeometry_i(ModuleGeometryInfo::State::Held, "it does not fit this file: " + geometry_misfit);
            else
                OfferModuleGeometry_i(geometry_given);
            if (cbf_mode)
                raw_reader_ = file_reader;
            total_images = file_reader->GetNumberOfImages();
            dataset = file_reader->GetDataset();
            setAutoLoadMode_i(AutoloadMode::None);

            if (retry && file_open_retry_active) {
                logger.Info(fmt::format(
                    "File '{}' opened after {} attempt(s), waited {} ms",
                    filename.toStdString(),
                    file_open_retry_attempts,
                    file_open_retry_elapsed.isValid() ? file_open_retry_elapsed.elapsed() : 0));
            }
            ResetFileOpenRetry_i();
        }

        current_image.reset();
        current_image_ptr.reset();   // the previous file's image must not be re-emitted against this dataset
        current_summation = 1;
        current_file = filename;
        // An image number carried over from the previous dataset (e.g. a D-Bus caller keeping its
        // position) may not exist in this one: open the file at its first image instead of showing none.
        if (!http_mode && image_number >= 0 && image_number + summation > total_images) {
            logger.Warning("Image {} out of range for {} ({} images), showing image 0",
                           image_number, filename.toStdString(), total_images);
            image_number = 0;
            summation = 1;
        }
        if (dataset) {
            curr_experiment = dataset->experiment;
            roi_override_.reset();   // new file: use its ROIs, forget any earlier edits
            file_goniometer_ = dataset->experiment.GetGoniometer();   // before the panel edits it
            file_detect_ice_rings_ = dataset->file_detect_ice_rings;
            curr_experiment.ImportIndexingSettings(indexing_settings);
            curr_experiment.ImportAzimuthalIntegrationSettings(azint_settings);
            curr_experiment.ImportBraggIntegrationSettings(bragg_settings);
            curr_experiment.ImportScalingSettings(scaling_settings);
            UpdateAzint_i(dataset.get());
        }

        EmitDatasetLoaded_i(dataset);
        EmitReferenceInfo_i();   // refresh the reference's consistency check against the new dataset

        // Reset the run collection for the freshly opened file (file mode only has snapshots).
        run_labels_.clear();
        if (!http_mode)
            run_labels_["Original"] = "Original";
        EmitRuns_i();
        emit fileOpened();   // listeners (e.g. the jobs table) reset their per-file state

        auto end = std::chrono::high_resolution_clock::now();
        auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
        logger.Info(fmt::format("Loaded file {} in {} ms", filename.toStdString(), duration));

        LoadImage_i(image_number, summation);
    } catch (const HttpUnauthorized &e) {
        // Expected whenever the dataset changes hands: no dialog, the status bar says what to do.
        ResetFileOpenRetry_i();
        HandleUnauthorized_i(filename);
    } catch (std::exception &e) {
        logger.Error(fmt::format("Error loading file {} {}", filename.toStdString(), e.what()));
        emit fileLoadError("File Load Error", QString::fromStdString(e.what()));
        ResetFileOpenRetry_i();

        EmitDatasetLoaded_i({});
        EmitImageLoaded_i({});
        EmitModuleGeometry_i(ModuleGeometryInfo::State::Held, "no file is open");
    }
}

void JFJochImageReadingWorker::SetFileList(const QStringList &files) {
    QMutexLocker ul(&m);
    pending_files_ = files;
}

DetectorModules JFJochImageReadingWorker::GeometryModules_i() const {
    if (geometry_kind_ != ModuleGeometryKind::Placement)
        return ReadModuleGeometry(geometry_file_.toStdString(), geometry_kind_, file_reader->GetDataset()->experiment);
    // A placement names the file's own modules and says where each of them lies
    std::ifstream in(geometry_file_.toStdString());
    const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    return ModulesPlaced(file_modules_, ParseModulePlacement(text));
}

QString JFJochImageReadingWorker::OfferModuleGeometry_i(bool by_user) {
    if (geometry_file_.isEmpty()) {
        EmitModuleGeometry_i(ModuleGeometryInfo::State::None, "");
        return "";
    }
    const auto read = file_reader->GetDataset();
    if (!read)
        return "";
    const int64_t width = read->experiment.GetXPixelsNum();
    const int64_t height = read->experiment.GetYPixelsNum();
    DetectorModules modules;
    ModuleGeometryHold::Decision decision;
    try {
        modules = GeometryModules_i();
        decision = by_user ? geometry_hold_.Put(modules, file_modules_, width, height)
                           : geometry_hold_.Offer(modules, file_modules_, width, height);
    } catch (const std::exception &e) {
        decision = {ModuleGeometryHold::Use::Misfit, e.what()};
    }
    if (decision.use == ModuleGeometryHold::Use::Applied) {
        file_reader->UpdateModules(modules);
        EmitModuleGeometry_i(ModuleGeometryInfo::State::Applied, "");
        return "";
    }
    file_reader->UpdateModules(file_modules_);
    QString reason = QString::fromStdString(decision.reason);
    if (decision.use == ModuleGeometryHold::Use::Misfit)
        reason = "it does not fit this file: " + reason;
    EmitModuleGeometry_i(ModuleGeometryInfo::State::Held, reason);
    return reason;
}

void JFJochImageReadingWorker::EmitModuleGeometry_i(ModuleGeometryInfo::State state, const QString &reason) {
    ModuleGeometryInfo info;
    info.state = geometry_file_.isEmpty() ? ModuleGeometryInfo::State::None : state;
    info.file = geometry_file_;
    info.reason = reason;
    geometry_in_use_ = info.state == ModuleGeometryInfo::State::Applied;
    emit moduleGeometryChanged(info);
    if (info.state == ModuleGeometryInfo::State::Held)
        logger.Warning("Module geometry {} not used: {}", geometry_file_.toStdString(), reason.toStdString());
    else if (info.state == ModuleGeometryInfo::State::Applied)
        logger.Info("Module geometry {} used", geometry_file_.toStdString());
}

void JFJochImageReadingWorker::SetModuleGeometry(const QString &filename) {
    QMutexLocker ul(&m);
    const ModuleGeometryKind kind = ModuleGeometryKindOf(filename.toStdString());
    if (kind == ModuleGeometryKind::None) {
        emit fileLoadError("Module geometry",
                           filename + " holds no module geometry: it is neither a CrystFEL geometry file, nor an "
                           "NXmx file with detector modules, nor a module placement file.");
        return;
    }
    geometry_file_ = filename;
    geometry_kind_ = kind;
    geometry_hold_.Clear();
    PutModuleGeometry_i();
}

void JFJochImageReadingWorker::ReapplyModuleGeometry() {
    QMutexLocker ul(&m);
    if (!geometry_file_.isEmpty())
        PutModuleGeometry_i();
}

void JFJochImageReadingWorker::PutModuleGeometry_i() {
    if (http_mode || !current_image_ptr) {
        EmitModuleGeometry_i(ModuleGeometryInfo::State::Held, "no file is open");
        return;
    }
    if (read_through_geometry_) {
        // The frames themselves are laid out by a geometry: read the dataset again
        pending_files_ = dataset_files_;
        LoadFile_i(current_file, current_image.value_or(0), current_summation, false);
        return;
    }
    try {
        const QString refused = OfferModuleGeometry_i(true);
        if (!refused.isEmpty()) {
            emit fileLoadError("Module geometry not used",
                               geometry_file_ + " is not used on this file: " + refused
                               + ".\n\nIt is kept for the next file it fits.");
            return;
        }
        UpdateDataset_i(std::nullopt);
        LoadImage_i(current_image.value_or(0), current_summation);   // spots and analysis anew, on these modules
    } catch (const std::exception &e) {
        logger.Error("Module geometry: {}", e.what());
    }
}

void JFJochImageReadingWorker::ClearModuleGeometry() {
    QMutexLocker ul(&m);
    geometry_file_.clear();
    geometry_kind_ = ModuleGeometryKind::None;
    geometry_hold_.Clear();
    EmitModuleGeometry_i(ModuleGeometryInfo::State::None, "");
    // A file read through the geometry keeps the layout it was read with
    if (http_mode || !current_image_ptr || read_through_geometry_)
        return;
    try {
        file_reader->UpdateModules(file_modules_);
        UpdateDataset_i(std::nullopt);
        LoadImage_i(current_image.value_or(0), current_summation);
    } catch (const std::exception &e) {
        logger.Error("Module geometry: {}", e.what());
    }
}

void JFJochImageReadingWorker::LoadFile(const QString &filename, qint64 image_number, qint64 summation, bool retry) {
    QMutexLocker ul(&m);

    ResetFileOpenRetry_i();
    LoadFile_i(filename, image_number, summation, retry);
}

void JFJochImageReadingWorker::CloseFile() {
    QMutexLocker ul(&m);

    ResetFileOpenRetry_i();

    if (http_mode)
        http_reader.Close();
    else
        file_reader->Close();

    status_timer->stop();
    setAutoLoadMode_i(AutoloadMode::None);
    SetHttpConnected_i(false, "");

    current_image_ptr.reset();
    current_image.reset();
    current_summation = 1;
    total_images = 0;
    current_file = "";
    EmitImageLoaded_i({});
    EmitDatasetLoaded_i({});
    EmitModuleGeometry_i(ModuleGeometryInfo::State::Held, "no file is open");
}

void JFJochImageReadingWorker::LoadImage(int64_t image_number, int64_t summation) {
    QMutexLocker ul(&m);
    // Manually selecting an image while following live drops to dataset-only follow:
    // the chosen image stays put while plots and image count keep updating.
    if (autoload_mode == AutoloadMode::HTTPSync || autoload_mode == AutoloadMode::HTTPSyncDataset)
        setAutoLoadMode_i(AutoloadMode::HTTPSyncDataset);
    else
        setAutoLoadMode_i(AutoloadMode::None);
    if ((image_number == current_image) && (current_summation == summation))
        return;
    LoadImage_i(image_number, summation);
}

void JFJochImageReadingWorker::UpdateAnalysisExperiment_i() {
    analysis_experiment = curr_experiment;
    // A JUNGFRAU file converted at an energy per count other than the particle's, as rugnux analyses it. Here,
    // where every change of the experiment or the spot-finding settings ends; the panels carry no gain.
    ApplyRugnuxPixelGain(analysis_experiment, spot_finding_settings, RugnuxJungfrauGain(curr_experiment));
    auto settings = analysis_experiment.GetIndexingSettings();
    settings.RotationIndexing(false);
    analysis_experiment.ImportIndexingSettings(settings);
}

void JFJochImageReadingWorker::UpdateAzint_i(const JFJochReaderDataset *dataset) {
    if (dataset) {
        UpdateAnalysisExperiment_i();
        azint_mapping = std::make_unique<AzimuthalIntegrationMapping>(curr_experiment, *dataset->pixel_mask);
        // Interactive/live analysis only needs the current image's result (returned per image); it
        // never scales the accumulated run, so don't retain the whole-run integration_outcome vector.
        index_and_refine = std::make_unique<IndexAndRefine>(analysis_experiment, indexing.get(), /*retain_outcomes=*/false);
        image_analysis = std::make_unique<MXAnalysisWithoutFPGA>(analysis_experiment, *azint_mapping, *dataset->pixel_mask,
            *index_and_refine.get(), /*enable_fused_adaptive_gpu=*/true);

        last_profile_.reset();
    }
}

void JFJochImageReadingWorker::LoadImage_i(int64_t image_number, int64_t summation) {
    // Assumes m locked!
    try {
        if (summation <= 0)
            return;

        std::vector<int32_t> image;
        auto start = std::chrono::high_resolution_clock::now();

        if (http_mode) {
            if (image_number < 0 && summation != 1)
                return;
            const auto tmp_image_ptr = http_reader.LoadImage(image_number, summation);
            if (image_number < 0 && tmp_image_ptr == nullptr) {
                logger.Debug("No change in online buffer, not updating viewer");
                return; // Do nothing, since there is no update in the file
            }
            current_image_ptr = tmp_image_ptr;
            total_images = http_reader.GetNumberOfImages();
            EmitDatasetLoaded_i(http_reader.GetDataset());
        } else {
            if (image_number < 0 || image_number + summation > total_images)
                return;
            current_image_ptr = file_reader->LoadImage(image_number, summation);
        }

        if (!current_image_ptr) {
            EmitImageLoaded_i({});
            return;
        }

        ApplyROIOverrideToImage_i();   // edited ROIs win over the file's for every image

        current_image = current_image_ptr->ImageData().number;
        current_summation = summation;

        auto end = std::chrono::high_resolution_clock::now();

        if (auto_reanalyze) {
            ReanalyzeImage_i();
        } else if (image_analysis && !curr_experiment.ROI().empty()) {
            // ROIs are wanted even when a full re-analysis is not; compute only those.
            try {
                image_analysis->AnalyzeROIOnly(current_image_ptr->ImageData());
            } catch (const std::exception &e) {
                logger.Error("ROI-only analysis failed: {}", e.what());
            }
        }

        auto end_analysis = std::chrono::high_resolution_clock::now();

        auto duration_1 = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
        auto duration_2 = std::chrono::duration_cast<std::chrono::milliseconds>(end_analysis - end).count();

        // Adapt autoload interval from moving average of (load + analysis) time
        if (autoload_mode != AutoloadMode::None) {
            const int total_ms = static_cast<int>(duration_1 + duration_2);
            autoload_ms_ma.Add(static_cast<float>(total_ms));

            const auto avg_ms = autoload_ms_ma.Read();
            if (avg_ms.has_value()) {
                int proposed_ms = static_cast<int>(avg_ms.value() * autoload_safety_factor);
                proposed_ms = std::clamp(proposed_ms, autoload_interval_min_ms, autoload_interval_max_ms);

                if (proposed_ms != autoload_interval) {
                    autoload_interval = proposed_ms;
                    autoload_timer->setInterval(autoload_interval);
                }
            }

            if (autoload_mode == AutoloadMode::HTTPSync)
                emit liveRateChanged(autoload_interval > 0 ? 1000.0 / autoload_interval : 0.0);
        }

        logger.Info("Loaded image {} in {}/{} ms Autoload timer set to {} ms", image_number, duration_1, duration_2, autoload_interval);
        emit imageNumberChanged(total_images, current_image.value());
        EmitImageLoaded_i(current_image_ptr);
    } catch (const HttpUnauthorized &) {
        HandleUnauthorized_i(current_file);
    } catch (std::exception &e) {
        logger.Error("Error loading image {}: {}", image_number, e.what());
    }
}

void JFJochImageReadingWorker::UpdateDataset_i(const std::optional<DiffractionExperiment> &experiment) {
    if (!current_image_ptr)
        return;

    std::shared_ptr<const JFJochReaderDataset> dataset;

    if (http_mode) {
        if (experiment)
            http_reader.UpdateGeomMetadata(experiment.value());
        dataset = http_reader.GetDataset();
    } else {
        if (experiment)
            file_reader->UpdateGeomMetadata(experiment.value());
        dataset = file_reader->GetDataset();
    }
    if (!dataset) {
        logger.Error("UpdateDataset_i: dataset is null (http_mode={}) - skipping update to avoid crash", http_mode);
        return;
    }

    curr_experiment = dataset->experiment;
    if (roi_override_)
        curr_experiment.ROI().SetROI(*roi_override_);   // keep edited ROIs across settings changes
    curr_experiment.ImportIndexingSettings(indexing_settings);
    curr_experiment.ImportAzimuthalIntegrationSettings(azint_settings);
    curr_experiment.ImportBraggIntegrationSettings(bragg_settings);
    curr_experiment.ImportScalingSettings(scaling_settings);
    UpdateAzint_i(dataset.get());

    EmitDatasetLoaded_i(dataset);

    current_image_ptr = std::make_shared<JFJochReaderImage>(current_image_ptr->ImageData(), dataset);
    ApplyROIOverrideToImage_i();

    if (auto_reanalyze)
        ReanalyzeImage_i();
    EmitImageLoaded_i(current_image_ptr);
}

void JFJochImageReadingWorker::UpdateDataset(const DiffractionExperiment &experiment) {
    QMutexLocker ul(&m);
    try {
        UpdateDataset_i(experiment);
    } catch (const std::exception &e) {
        logger.Error("Dataset update failed: {}", e.what());
    }
}

void JFJochImageReadingWorker::ReanalyzeImage_i() {
    if (!current_image_ptr || !azint_mapping || !image_analysis)
        return;

    auto start_time = std::chrono::high_resolution_clock::now();
    auto new_image = std::make_shared<JFJochReaderImage>(*current_image_ptr);
    auto new_image_dataset = new_image->CreateMutableDataset();

    new_image_dataset->experiment.ImportIndexingSettings(indexing_settings);
    new_image_dataset->experiment.ImportAzimuthalIntegrationSettings(azint_settings);
    new_image_dataset->az_int_bin_to_phi = azint_mapping->GetBinToPhi();
    new_image_dataset->az_int_bin_to_q = azint_mapping->GetBinToQ();
    new_image_dataset->azimuthal_bins = azint_mapping->GetAzimuthalBinCount();
    new_image_dataset->q_bins = azint_mapping->GetQBinCount();

    // Azimuthal profile for the analysis/display pipeline. AzimuthalIntegrationProfile
    // holds a mutex (non-copyable), so keep it via unique_ptr re-created each analysis.
    last_profile_ = std::make_unique<AzimuthalIntegrationProfile>(*azint_mapping);

    // The copy carries the previous analysis: an image that no longer indexes must not show its old lattice
    DataMessage &msg = new_image->ImageData();
    msg.indexing_result.reset();
    msg.indexing_lattice.reset();
    msg.indexing_extra_lattices.clear();
    msg.indexing_lattice_count.reset();
    msg.indexing_unit_cell.reset();
    msg.spot_count_indexed.reset();
    msg.lattice_type.reset();
    msg.profile_radius.reset();
    msg.mosaicity_deg.reset();
    msg.b_factor.reset();
    msg.integrated_reflections.reset();
    msg.reflections.clear();
    msg.integration_B_logI.clear();
    msg.integration_B_one_over_d_square.clear();
    msg.integration_Isigma.clear();
    msg.integration_Isigma_one_over_d_square.clear();
    msg.beam_corr_x.reset();
    msg.beam_corr_y.reset();
    msg.image_scale_factor.reset();
    msg.image_scale_cc.reset();
    msg.image_scale_mosaicity.reset();

    try {
        image_analysis->Analyze(msg, *last_profile_, spot_finding_settings);
    } catch (const std::exception &e) {
        logger.Error("Analysis of image failed: {}", e.what());
        return;
    }

    current_image_ptr = new_image;
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    logger.Info("Analysis of image in {} ms", duration.count());
}

void JFJochImageReadingWorker::Analyze() {
    QMutexLocker locker(&m);
    ReanalyzeImage_i();
    EmitImageLoaded_i(current_image_ptr);
}

void JFJochImageReadingWorker::FindCenter(QVector<float> ring_q, bool guess, bool refine_tilt) {
    QMutexLocker locker(&m);
    if (!current_image_ptr)
        return;
    logger.Info("Finding center");

    DiffractionGeometry geom = current_image_ptr->Dataset().experiment.GetDiffractionGeometry();
    const std::vector<float> ring_Q(ring_q.begin(), ring_q.end());
    // A diverged fit is rejected by the setters (NaN beam, sub-mm distance), so they sit in the try too.
    try {
        if (guess)
            GuessGeometry(geom, current_image_ptr->ImageData().spots, ring_Q, refine_tilt);
        else
            OptimizeGeometry(geom, current_image_ptr->ImageData().spots, ring_Q, refine_tilt);

        logger.Info("Geometry found X: {} pxl Y: {} pxl Dist: {} mm", geom.GetBeamX_pxl(), geom.GetBeamY_pxl(),
                    geom.GetDetectorDistance_mm());

        DiffractionExperiment new_experiment = current_image_ptr->Dataset().experiment;
        new_experiment.BeamX_pxl(geom.GetBeamX_pxl()).BeamY_pxl(geom.GetBeamY_pxl())
                .DetectorDistance_mm(geom.GetDetectorDistance_mm())
                .PoniRot1_rad(geom.GetPoniRot1_rad())
                .PoniRot2_rad(geom.GetPoniRot2_rad())
                .PoniRot3_rad(geom.GetPoniRot3_rad());
        UpdateDataset_i(new_experiment);
    } catch (const std::exception &e) {
        logger.Error("Finding beam center failed: {}", e.what());
        return;
    }

    QVector<float> rings;
    for (int i = 0; i < 15 && i < ring_Q.size(); i++) {
        rings.push_back(2 * PI / ring_Q[i]);
    }
    emit setRings(rings);
}

void JFJochImageReadingWorker::UpdateSpotFindingSettings(const SpotFindingSettings &settings,
                                                         const IndexingSettings &indexing,
                                                         int64_t max_spots) {
    QMutexLocker locker(&m);
    indexing_settings.Algorithm(indexing.GetAlgorithm());
    indexing_settings.GeomRefinementAlgorithm(indexing.GetGeomRefinementAlgorithm());
    indexing_settings.RotationIndexing(indexing.GetRotationIndexing());   // the rotation axis drives this
    indexing_settings.Tolerance(indexing.GetTolerance());
    indexing_settings.ViableCellMinSpots(indexing.GetViableCellMinSpots());
    indexing_settings.IndexIceRings(indexing.GetIndexIceRings());
    indexing_settings.UnitCellDistTolerance(indexing.GetUnitCellDistTolerance());
    // The setters range-check and throw. This runs as a queued slot on the worker's event loop, where
    // an escaping exception is std::terminate rather than a message, so report it as FindCenter does
    // and keep the previous settings.
    try {
        curr_experiment.ImportIndexingSettings(indexing_settings);
        curr_experiment.MaxSpotCount(max_spots);
    } catch (const JFJochException &e) {
        logger.ErrorException(e);
        return;
    }
    spot_finding_settings = settings;
    UpdateAnalysisExperiment_i();

    if (auto_reanalyze) {
        ReanalyzeImage_i();
        EmitImageLoaded_i(current_image_ptr);
    }
}

void JFJochImageReadingWorker::ReanalyzeImages(bool input) {
    QMutexLocker locker(&m);
    auto_reanalyze = input;

    if (auto_reanalyze) {
        ReanalyzeImage_i();
        EmitImageLoaded_i(current_image_ptr);
    }
}


void JFJochImageReadingWorker::UpdateAzintSettings(const AzimuthalIntegrationSettings &settings) {
    QMutexLocker locker(&m);
    // Checked here, not only where the mapping is built: settings that cannot be mapped would
    // otherwise be kept and fail every later file open and dataset update.
    if (settings.GetBinCount() >= UINT16_MAX) {
        logger.Error("Azimuthal integration settings ignored: {} bins, at most 65534 supported",
                     settings.GetBinCount());
        return;
    }
    azint_settings = settings;
    try {
        UpdateDataset_i(std::nullopt);
    } catch (const std::exception &e) {
        logger.Error("Azimuthal integration update failed: {}", e.what());
    }
}

void JFJochImageReadingWorker::UpdateBraggIntegrationSettings(BraggIntegrationSettings settings) {
    QMutexLocker locker(&m);
    bragg_settings = settings;
    try {
        UpdateDataset_i(std::nullopt);
    } catch (const std::exception &e) {
        logger.Error("Bragg integration update failed: {}", e.what());
    }
}

void JFJochImageReadingWorker::UpdateScalingSettings(ScalingSettings settings) {
    QMutexLocker locker(&m);
    scaling_settings = settings;
    // Scaling only affects the processing-job post-pass (jobs read curr_experiment via
    // GetReprocessingInputs), not interactive single-image analysis - just store + import it.
    curr_experiment.ImportScalingSettings(scaling_settings);
}

void JFJochImageReadingWorker::SetReferenceMtz(QString path, QString column) {
    QMutexLocker locker(&m);
    try {
        reference_ = LoadReferenceMtz(
            path.toStdString(),
            column.isEmpty() ? std::nullopt : std::optional<std::string>(column.toStdString()));
        reference_path_ = path;
        logger.Info(fmt::format("Loaded {} reference reflections from {} ({}, column {})",
                                reference_->reflections.size(), path.toStdString(),
                                reference_->source, reference_->used_column));
    } catch (const std::exception &e) {
        reference_.reset();
        reference_path_.clear();
        logger.Error(fmt::format("Error reading reference {}: {}", path.toStdString(), e.what()));
        ReferenceMtzInfo info;
        info.warning = QString("Load failed: ") + e.what();   // loaded stays false
        emit referenceMtzChanged(info);
        return;
    }
    EmitReferenceInfo_i();
}

void JFJochImageReadingWorker::ClearReferenceMtz() {
    QMutexLocker locker(&m);
    reference_.reset();
    EmitReferenceInfo_i();
}

void JFJochImageReadingWorker::EmitReferenceInfo_i() {
    // Assumes m locked. Builds the display summary from the stored reference and the current data,
    // so the consistency warning reflects whichever dataset is loaded now.
    ReferenceMtzInfo info;
    if (!reference_) {
        emit referenceMtzChanged(info);   // loaded = false: "No reference loaded"
        return;
    }

    info.loaded = true;
    for (const auto &c : reference_->candidate_columns)
        info.columns << QString::fromStdString(c.label);
    info.used_column = QString::fromStdString(reference_->used_column);

    QString summary = QString::fromStdString(reference_->source) + ": "
                      + QString::number(static_cast<qulonglong>(reference_->reflections.size())) + " refl";
    if (reference_->d_max > 0.0)
        summary += QString::asprintf(", %.2f-%.2f A", reference_->d_max, reference_->d_min);
    if (!reference_->space_group_name.empty())
        summary += ", " + QString::fromStdString(reference_->space_group_name);
    if (reference_->cell)
        summary += QString::asprintf(", %.1f %.1f %.1f %.1f %.1f %.1f",
                                     reference_->cell->a, reference_->cell->b, reference_->cell->c,
                                     reference_->cell->alpha, reference_->cell->beta, reference_->cell->gamma);
    info.summary = summary;

    const auto data_sg = curr_experiment.GetSpaceGroupNumber().has_value()
        ? std::optional<int>(static_cast<int>(*curr_experiment.GetSpaceGroupNumber()))
        : std::nullopt;
    info.warning = QString::fromStdString(
        ReferenceConsistencyWarning(*reference_, curr_experiment.GetUnitCell(), data_sg));

    emit referenceMtzChanged(info);
}

void JFJochImageReadingWorker::SetROIDefinition(const ROIDefinition &rois) {
    QMutexLocker locker(&m);
    try {
        SetROIDefinition_i(rois);
    } catch (const std::exception &e) {
        logger.Error("ROI update failed: {}", e.what());
    }
}

void JFJochImageReadingWorker::MaskFromSelectedROI(QString name, bool add) {
    QMutexLocker locker(&m);
    if (!current_image_ptr)
        return;

    const auto &exp = current_image_ptr->Dataset().experiment;
    const auto rois = exp.ROI().GetROIDefinition();
    const std::string n = name.toStdString();

    const ROIElement *elem = nullptr;
    for (const auto &b : rois.boxes)     if (b.GetName() == n) { elem = &b; break; }
    if (!elem) for (const auto &c : rois.circles)   if (c.GetName() == n) { elem = &c; break; }
    if (!elem) for (const auto &a : rois.azimuthal) if (a.GetName() == n) { elem = &a; break; }
    if (!elem)
        return;

    auto user_mask = current_image_ptr->Dataset().pixel_mask->GetUserMask();
    auto geom = exp.GetDiffractionGeometry();
    // ROIs are drawn on the detector plane, so each stored pixel is tested where it is on the plane
    exp.GetModules().ForEachPixel(exp.GetXPixelsNum(), exp.GetYPixelsNum(),
                                  [&](int64_t, size_t index, double px, double py) {
        const float res = geom.PxlToRes(px, py);
        const float phi = geom.Phi_rad(px, py) * 180.0f / static_cast<float>(PI);
        if (elem->CheckROI(std::lround(px), std::lround(py), res, phi))
            user_mask[index] = add ? 1 : 0;
    });
    UpdateUserMask_i(user_mask);
}

void JFJochImageReadingWorker::DownloadROIsFromServer() {
    QMutexLocker locker(&m);
    if (!http_mode)
        return;
    try {
        SetROIDefinition_i(http_reader.GetROIDefinitions());
    } catch (const std::exception &e) {
        logger.Error("Download ROIs from server failed: {}", e.what());
    }
}

void JFJochImageReadingWorker::UploadROIsToServer() {
    QMutexLocker locker(&m);
    if (!http_mode)
        return;
    try {
        http_reader.UploadROIDefinitions(curr_experiment.ROI().GetROIDefinition());
    } catch (const std::exception &e) {
        logger.Error("Upload ROIs to server failed: {}", e.what());
    }
}

void JFJochImageReadingWorker::SetROIDefinition_i(const ROIDefinition &rois) {
    // The worker experiment is the source of truth; the analysis ROI engine is rebuilt
    // for it so newly loaded images pick up the change automatically. From now on the
    // edited ROIs override whatever the file carried.
    roi_override_ = rois;
    curr_experiment.ROI().SetROI(rois);
    UpdateAnalysisExperiment_i();
    if (image_analysis)
        image_analysis->RebuildROI();

    if (!current_image_ptr)
        return;

    // Mutate the dataset too, so the canvas (which draws image->Dataset().experiment.ROI())
    // reflects the edit, then recompute only the ROIs for the current image.
    auto mutable_dataset = current_image_ptr->CreateMutableDataset();
    mutable_dataset->experiment.ROI().SetROI(rois);
    std::shared_ptr<const JFJochReaderDataset> dataset = mutable_dataset;
    current_image_ptr = std::make_shared<JFJochReaderImage>(current_image_ptr->ImageData(), dataset);

    if (image_analysis) {
        try {
            // AnalyzeROIOnly, not RunROIOnly: the latter integrates whatever the preprocessor
            // buffer already holds, and an image that carried no ROI when it loaded was never
            // preprocessed at all (see LoadImage_i), so every sum would come back zero. That is
            // exactly the case here - the user has just drawn the first ROI. Preprocessing the
            // image again costs a pass over it, which is affordable at ROI-editing rates.
            image_analysis->AnalyzeROIOnly(current_image_ptr->ImageData());
        } catch (const std::exception &e) {
            logger.Error("ROI-only analysis failed: {}", e.what());
        }
    }

    EmitDatasetLoaded_i(dataset);
    EmitImageLoaded_i(current_image_ptr);
}

void JFJochImageReadingWorker::ApplyROIOverrideToImage_i() {
    if (!roi_override_ || !current_image_ptr)
        return;
    auto md = current_image_ptr->CreateMutableDataset();
    md->experiment.ROI().SetROI(*roi_override_);
    current_image_ptr = std::make_shared<JFJochReaderImage>(
        current_image_ptr->ImageData(), std::shared_ptr<const JFJochReaderDataset>(md));
}

void JFJochImageReadingWorker::UpdateUserMask_i(const std::vector<uint32_t> &mask) {
    std::shared_ptr<const JFJochReaderDataset> dataset;
    try {
        if (http_mode) {
            http_reader.UpdateUserMask(mask);
            dataset = http_reader.GetDataset();
        } else {
            file_reader->UpdateUserMask(mask);
            dataset = file_reader->GetDataset();
        }

        if (!dataset) {
            logger.Error("UpdateUserMask_i: dataset is null (http_mode={}) - skipping update to avoid crash", http_mode);
            return;
        }

        UpdateAzint_i(dataset.get());

        EmitDatasetLoaded_i(dataset);

        current_image_ptr = std::make_shared<JFJochReaderImage>(current_image_ptr->ImageData(), dataset);
    } catch (const std::exception &e) {
        logger.Error("User mask update failed: {}", e.what());
        return;
    }

    if (current_image.has_value())
        LoadImage_i(current_image.value(), current_summation);
}


void JFJochImageReadingWorker::ClearUserMask() {
    QMutexLocker locker(&m);
    if (!current_image_ptr)
        return;

    auto user_mask = std::vector<uint32_t>(current_image_ptr->Dataset().experiment.GetXPixelsNum() * current_image_ptr->Dataset().experiment.GetYPixelsNum(), 0);
    UpdateUserMask_i(user_mask);
}

void JFJochImageReadingWorker::SetPixelMask_i(const PixelMask &mask) {
    file_reader->SetPixelMask(mask);
    const auto dataset = file_reader->GetDataset();
    UpdateAzint_i(dataset.get());
    EmitDatasetLoaded_i(dataset);
    current_image_ptr = std::make_shared<JFJochReaderImage>(current_image_ptr->ImageData(), dataset);
    if (current_image.has_value())
        LoadImage_i(current_image.value(), current_summation);
}

void JFJochImageReadingWorker::FindBeamStop() {
    QMutexLocker locker(&m);
    if (http_mode || !current_image_ptr)
        return;
    try {
        const auto start = std::chrono::steady_clock::now();
        PixelMask mask = *current_image_ptr->Dataset().pixel_mask;
        mask.ClearBeamStopMask(curr_experiment);   // a new search replaces the shadow found before

        // The images rugnux's pre-scan projects: on a rotation sweep from its first part (PrepassEnd),
        // whose length is taken at the file's rotation increment.
        const bool rotation = curr_experiment.IsRotationIndexing();
        const int images = rotation
            ? PrepassEndImage(0, static_cast<int>(total_images), ProcessConfig().prepass_fraction,
                              file_goniometer_ ? file_goniometer_->GetIncrement_deg() : 0.0f)
            : static_cast<int>(total_images);
        const std::vector<int> sample = PreScanSample(images, RUGNUX_DETECT_BEAM_STOP_FRAMES, rotation);
        emit writeStatusBar(QString("Beam stop: projecting %1 images...").arg(sample.size()));

        ShadowFinder finder(curr_experiment, mask);
        JFJochReaderRawImage raw;
        std::vector<uint8_t> buffer;
        for (const int number : sample) {
            if (!file_reader->ReadRawImage(number, raw))
                continue;
            DataMessage msg{};
            msg.image = raw.image;
            msg.number = number;
            msg.original_number = number;
            finder.AddImage(msg, buffer);
        }

        // The rings are drawn about the centre the background puts the beam at, as rugnux does.
        const std::vector<float> projection = finder.GetMeanProjection();
        if (const auto centre = FindBeamCenterFromBackground(curr_experiment, mask, projection))
            finder.BeamCenter(centre->beam_x_pxl, centre->beam_y_pxl);
        std::vector<uint32_t> shadow = finder.GetMask();
        // A pixel reading the detector's no-data mark is dead, not shadowed (as in rugnux).
        for (size_t i = 0; i < shadow.size(); i++)
            if (!(projection[i] > -0.5f))
                shadow[i] = 0;
        mask.LoadBeamStopMask(curr_experiment, shadow);

        // Stills also lose what an obstruction at the edge of the beam path dims, grown by the reach of
        // the background ring beyond the signal disk (Rugnux::MaskOuterShadow).
        if (!rotation) {
            const auto &bis = curr_experiment.GetBraggIntegrationSettings();
            const int margin = static_cast<int>(std::ceil(bis.GetR3() - bis.GetR1()));
            auto outer = FindOuterShadow(curr_experiment, mask, projection, finder.GetFrameCount(), margin);
            const auto &m = mask.GetMask();
            for (size_t i = 0; i < outer.size(); i++)
                outer[i] |= (m[i] >> PixelMask::BeamStopPixelBit) & 1u;
            mask.LoadBeamStopMask(curr_experiment, outer);
        }
        SetPixelMask_i(mask);
        const auto &m = mask.GetMask();
        const size_t shadowed = std::count_if(m.begin(), m.end(), [](uint32_t v) {
            return (v & (1u << PixelMask::BeamStopPixelBit)) != 0;
        });

        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        const QString text = shadowed == 0
            ? QString("Beam stop: no shadow found in %1 images (%2 s)").arg(finder.GetFrameCount()).arg(seconds, 0, 'f', 1)
            : QString("Beam stop: %1 pixels (%2 % of the detector) found in %3 images (%4 s)")
                  .arg(shadowed).arg(100.0 * shadowed / m.size(), 0, 'f', 2)
                  .arg(finder.GetFrameCount()).arg(seconds, 0, 'f', 1);
        logger.Info("{}", text.toStdString());
        emit writeStatusBar(text);
    } catch (const std::exception &e) {
        logger.Error("Beam stop detection failed: {}", e.what());
        emit writeStatusBar(QString("Beam stop detection failed: %1").arg(e.what()));
    }
}

void JFJochImageReadingWorker::ClearBeamStop() {
    QMutexLocker locker(&m);
    if (http_mode || !current_image_ptr)
        return;
    PixelMask mask = *current_image_ptr->Dataset().pixel_mask;
    mask.ClearBeamStopMask(curr_experiment);
    SetPixelMask_i(mask);
}

void JFJochImageReadingWorker::SaveUserMaskTIFF(QString filename) {
    QMutexLocker locker(&m);
    if (!current_image_ptr)
        return;
    // The user mask and the beam-stop shadow: what the user has drawn and found on this dataset, so the
    // file is a complete mask to give back (rugnux --mask) rather than one without the shadow.
    auto user_mask = current_image_ptr->Dataset().pixel_mask->GetMask();
    for (auto &v : user_mask)
        v = (v & ((1u << PixelMask::UserMaskedPixelBit) | (1u << PixelMask::BeamStopPixelBit))) != 0 ? 1 : 0;
    CompressedImage mask_image(user_mask, current_image_ptr->Dataset().experiment.GetXPixelsNum(), current_image_ptr->Dataset().experiment.GetYPixelsNum());
    try {
        WriteTIFFToFile(filename.toStdString(), mask_image);
    } catch (const std::exception &e) {
        logger.Error("Could not write mask TIFF {}: {}", filename.toStdString(), e.what());
        emit fileLoadError("Mask Save Error", QString::fromStdString(e.what()));
    }
}

void JFJochImageReadingWorker::LoadUserMaskTIFF(QString filename, bool replace) {
    QMutexLocker locker(&m);
    if (!current_image_ptr)
        return;

    std::ifstream f(filename.toStdString(), std::ios::binary);
    const std::string content((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());

    // An 8-, 16- or 32-bit integer TIFF of the detector's size; a non-zero pixel masks. replace starts
    // the user mask from what the TIFF says, add keeps the current one and adds the TIFF's pixels.
    PixelMask mask = *current_image_ptr->Dataset().pixel_mask;
    try {
        std::vector<uint8_t> buffer;
        const CompressedImage image = ReadTIFF(content, buffer);
        if (replace)
            mask.LoadUserMask(current_image_ptr->Dataset().experiment, image);
        else
            mask.AddUserMask(current_image_ptr->Dataset().experiment, image);
    } catch (const std::exception &e) {
        logger.Error("Could not load mask TIFF {}: {}", filename.toStdString(), e.what());
        emit fileLoadError("Mask Load Error", QString::fromStdString(e.what()));
        return;
    }

    UpdateUserMask_i(mask.GetUserMask());
}

void JFJochImageReadingWorker::UploadUserMask() {
    QMutexLocker locker(&m);
    if (!current_image_ptr)
        return;

    auto user_mask = current_image_ptr->Dataset().pixel_mask->GetUserMask();
    if (!http_mode)
        return;
    try {
        http_reader.UploadUserMask(user_mask);
    } catch (const HttpUnauthorized &) {
        HandleUnauthorized_i(current_file);
    } catch (const std::exception &e) {
        logger.Error("Upload of user mask failed: {}", e.what());
    }
}

void JFJochImageReadingWorker::LoadCalibration(QString dataset) {
    if (!http_mode) {
        auto tmp = std::make_shared<SimpleImage>();

        try {
            tmp->image = hdf5_reader.ReadCalibration(tmp->buffer, dataset.toStdString());

            std::shared_ptr<const SimpleImage> ctmp = tmp;
            emit simpleImageLoaded(ctmp);
        } catch (const std::exception &e) {
            logger.Info("Error loading calibration: {}", e.what());
        }
    } else
        logger.Info("HTTP mode doesn't allow to read calibration (at the moment");
}

void JFJochImageReadingWorker::AutoLoadTimerExpired() {
    QMutexLocker locker(&m);

    // Backpressure (all auto modes): don't hand the GUI more frames than it has rendered - it acks
    // each one via ImageConsumed(). Without this a fast producer (live follow or movie playback)
    // outruns rendering and the queued imageLoaded events pile up unbounded. Intermediate frames are
    // skipped, which for a live monitor is exactly right (the next fetch grabs the newest image).
    if (images_in_flight >= max_images_in_flight)
        return;
    // Same gate for datasets: covers HTTPSyncDataset (which emits no image), so its per-tick
    // datasetLoaded flood is throttled to the GUI's dataset drain rate instead of piling up.
    if (datasets_in_flight >= max_datasets_in_flight)
        return;

    switch (autoload_mode) {
        case AutoloadMode::HTTPSync:
            if (http_mode)
                LoadImage_i(-1 , 1);
            break;
        case AutoloadMode::HTTPSyncDataset:
            if (http_mode)
                RefreshDatasetOnly_i();
            break;
        case AutoloadMode::Movie: {
            if (total_images == 0 || !current_image)
                return;
            int64_t new_image = (current_image.value() + jump_value) % total_images;
            LoadImage_i(new_image, current_summation);
            break;
        }
        case AutoloadMode::None:
            break;
    }
}

void JFJochImageReadingWorker::EmitImageLoaded_i(const std::shared_ptr<const JFJochReaderImage>& image) {
    // Assumes m locked! Count every frame handed to the GUI; ImageConsumed() decrements it once the
    // frame has been rendered. AutoLoadTimerExpired caps how many frames may be in flight at once.
    ++images_in_flight;
    emit imageLoaded(image);
}

void JFJochImageReadingWorker::ImageConsumed() {
    QMutexLocker locker(&m);
    --images_in_flight;
}

void JFJochImageReadingWorker::EmitDatasetLoaded_i(const std::shared_ptr<const JFJochReaderDataset>& dataset) {
    // Assumes m locked! Dataset-stream analogue of EmitImageLoaded_i. Each queued datasetLoaded event
    // pins a whole dataset; DatasetConsumed() decrements once the GUI has fanned it out and rendered
    // it, and AutoLoadTimerExpired refuses to produce another live refresh while the cap is reached.
    ++datasets_in_flight;
    emit datasetLoaded(dataset);
}

void JFJochImageReadingWorker::DatasetConsumed() {
    QMutexLocker locker(&m);
    --datasets_in_flight;
}

void JFJochImageReadingWorker::SetHttpConnected_i(bool connected, const QString &addr) {
    // Assumes m locked! Only signals on a real change so the status bar does not flicker.
    if (connected == http_connected)
        return;
    http_connected = connected;
    emit httpConnectionChanged(connected, addr);
}

void JFJochImageReadingWorker::RefreshDatasetOnly_i() {
    // Assumes m locked! Updates dataset/plots and image count without touching the displayed image.
    if (!http_mode)
        return;
    try {
        int64_t num_images = 0;
        auto dataset = http_reader.RefreshDatasetIfChanged(num_images);
        SetHttpConnected_i(true, current_file);

        if (num_images != total_images) {
            total_images = num_images;
            if (current_image.has_value())
                emit imageNumberChanged(total_images, current_image.value());
        }
        if (dataset)
            EmitDatasetLoaded_i(dataset);
    } catch (const HttpUnauthorized &) {
        HandleUnauthorized_i(current_file);
    } catch (std::exception &e) {
        logger.Debug("Dataset refresh failed: {}", e.what());
        SetHttpConnected_i(false, current_file);
    }
}

void JFJochImageReadingWorker::HandleUnauthorized_i(const QString &filename) {
    logger.Info("Broker refused the current dataset (token required)");
    SetHttpConnected_i(true, filename);   // the broker is reachable, only the dataset is closed to us
    setAutoLoadMode_i(AutoloadMode::None);
    current_image_ptr.reset();
    current_image = {};
    EmitDatasetLoaded_i({});
    EmitImageLoaded_i({});
    emit httpAuthRequired("Dataset is protected: enter its token in File > Open HTTP Connection");
}

void JFJochImageReadingWorker::SetHttpToken(QString token) {
    QMutexLocker locker(&m);
    http_reader.Token(token.toStdString());
}

void JFJochImageReadingWorker::StatusTimerExpired() {
    QMutexLocker locker(&m);
    if (!http_mode)
        return;
    try {
        BrokerStatus status = http_reader.GetBrokerStatus();
        SetHttpConnected_i(true, current_file);
        emit brokerStatusUpdated(status);
    } catch (std::exception &e) {
        SetHttpConnected_i(false, current_file);
    }
}

void JFJochImageReadingWorker::setAutoLoadMode_i(AutoloadMode in_mode) {
    autoload_mode = in_mode;
    if (autoload_mode == AutoloadMode::None)
        autoload_timer->stop();
    else
        autoload_timer->start();
    if (autoload_mode != AutoloadMode::HTTPSync)
        emit liveRateChanged(0.0);
    emit autoloadChanged(autoload_mode);
}

void JFJochImageReadingWorker::setAutoLoadMode(AutoloadMode mode) {
    QMutexLocker ul(&m);

    switch (mode) {
        case AutoloadMode::HTTPSync:
        case AutoloadMode::HTTPSyncDataset:
            if (http_mode)
                setAutoLoadMode_i(mode);
            else
                setAutoLoadMode_i(AutoloadMode::None);
            break;
        case AutoloadMode::Movie:
            setAutoLoadMode_i(mode);
            break;
        case AutoloadMode::None:
            setAutoLoadMode_i(mode);
            break;
    }
}

void JFJochImageReadingWorker::setAutoLoadJump(int64_t val) {
    QMutexLocker ul(&m);
    if (val > 0)
        jump_value = val;
}

ReprocessingInputs JFJochImageReadingWorker::GetReprocessingInputs() const {
    QMutexLocker ul(&m);
    ReprocessingInputs in;
    if (http_mode || current_file.isEmpty() || !current_image_ptr)
        return in;
    in.file = current_file;
    in.experiment = curr_experiment;
    in.pixel_mask = *current_image_ptr->Dataset().pixel_mask;
    in.spot_finding = spot_finding_settings;
    in.file_goniometer = file_goniometer_;
    in.file_detect_ice_rings = file_detect_ice_rings_;
    if (reference_) {
        in.reference_data = reference_->reflections;
        in.reference_has_free_flags = reference_->has_free_flags;
        in.reference_cell = reference_->cell;
        if (!reference_->space_group_xhm.empty())
            if (const auto *sg = gemmi::find_spacegroup_by_name(reference_->space_group_xhm))
                in.reference_space_group = *sg;
        in.reference_path = reference_path_;
        in.reference_column = QString::fromStdString(reference_->used_column);
    }
    in.model_path = model_path_;
    if (geometry_in_use_) {
        in.geometry_file = geometry_file_;
        in.geometry_option = QString::fromStdString(RugnuxGeometryOption(geometry_kind_, read_through_geometry_));
    }
    in.valid = true;
    return in;
}

void JFJochImageReadingWorker::SetModelPath(QString path) {
    QMutexLocker locker(&m);
    model_path_ = path;
}

void JFJochImageReadingWorker::ActivateSnapshot_i(const QString &name) {
    // Assumes m locked! Switch the reader's active metadata snapshot and refresh the view.
    const std::string id = name.toStdString();
    if (cbf_mode) {
        if (id == "Original") {
            file_reader = raw_reader_;
        } else {
            hdf5_reader.ReadFile(raw_runs_.at(id).path, raw_reader_);   // analysis from the run, pixels from the sweep
            raw_runs_.at(id).dataset = hdf5_reader.GetDataset();
            file_reader = &hdf5_reader;
        }
        raw_active_ = id;
        total_images = file_reader->GetNumberOfImages();
    } else {
        hdf5_reader.SetActiveSnapshot(id);
    }
    auto dataset = file_reader->GetDataset();
    if (!dataset)
        return;

    curr_experiment = dataset->experiment;
    curr_experiment.ImportIndexingSettings(indexing_settings);
    curr_experiment.ImportAzimuthalIntegrationSettings(azint_settings);
    UpdateAzint_i(dataset.get());
    EmitDatasetLoaded_i(dataset);

    emit snapshotsChanged(RunNames_i(), QString::fromStdString(ActiveRun_i()));
    EmitRuns_i();

    if (current_image.has_value()) {
        // A snapshot carries its own per-image results; just re-read the image against the new
        // metadata source, never re-run analysis (that would re-index on every snapshot switch).
        // A raw sweep's run is a file of its own, which may hold fewer images than the sweep.
        const bool prev_reanalyze = auto_reanalyze;
        auto_reanalyze = false;
        LoadImage_i(std::min<int64_t>(current_image.value(), total_images - 1), current_summation);
        auto_reanalyze = prev_reanalyze;
    }
}

std::string JFJochImageReadingWorker::ActiveRun_i() const {
    return cbf_mode ? raw_active_ : hdf5_reader.ActiveSnapshot();
}

QStringList JFJochImageReadingWorker::RunNames_i() const {
    QStringList names;
    if (cbf_mode) {
        names << "Original";
        for (const auto &[id, run]: raw_runs_)
            names << QString::fromStdString(id);
    } else {
        for (const auto &n: hdf5_reader.SnapshotNames())
            names << QString::fromStdString(n);
    }
    return names;
}

void JFJochImageReadingWorker::EmitRuns_i() {
    // Assumes m locked! Build the run list (every snapshot dataset + its display label).
    std::vector<std::pair<std::string, std::shared_ptr<const JFJochReaderDataset>>> datasets;
    if (cbf_mode) {
        datasets.emplace_back("Original", raw_reader_->GetDataset());
        for (const auto &[id, run]: raw_runs_)
            datasets.emplace_back(id, run.dataset);
    } else if (!http_mode) {
        datasets = hdf5_reader.AllSnapshotDatasets();
    }
    QVector<RunData> runs;
    for (const auto &[id, dataset]: datasets) {
        const auto it = run_labels_.find(id);
        const QString label = (it != run_labels_.end()) ? it->second : QString::fromStdString(id);
        runs.push_back(RunData{QString::fromStdString(id), label, dataset});
    }
    emit runsChanged(runs, http_mode ? QString() : QString::fromStdString(ActiveRun_i()));
}

void JFJochImageReadingWorker::RenameRun(QString id, QString label) {
    QMutexLocker ul(&m);
    run_labels_[id.toStdString()] = label;
    EmitRuns_i();
}

void JFJochImageReadingWorker::RemoveRun(QString id) {
    QMutexLocker ul(&m);
    if (http_mode || id == "Original")
        return;
    if (cbf_mode) {
        raw_runs_.erase(id.toStdString());
        if (raw_active_ == id.toStdString())
            raw_active_ = "Original";
    } else {
        hdf5_reader.RemoveSnapshot(id.toStdString());
    }
    run_labels_.erase(id.toStdString());
    // Refresh the (possibly now-Original) active view; ActivateSnapshot_i also re-emits runsChanged.
    try {
        ActivateSnapshot_i(QString::fromStdString(ActiveRun_i()));
    } catch (const std::exception &e) {
        logger.Error("Could not activate run after removal: {}", e.what());
    }
}

void JFJochImageReadingWorker::RegisterProcessingSnapshot(QString id, QString label, QString master_path) {
    QMutexLocker ul(&m);
    if (http_mode)
        return;
    try {
        if (cbf_mode)
            raw_runs_[id.toStdString()] = RawRun{master_path.toStdString(), nullptr};   // read on activation
        else
            hdf5_reader.RegisterSnapshot(id.toStdString(), master_path.toStdString());
        run_labels_[id.toStdString()] = label;
        ActivateSnapshot_i(id);   // activates + emits datasetLoaded / snapshotsChanged / runsChanged
    } catch (const std::exception &e) {
        logger.Error("Failed to register snapshot {}: {}", id.toStdString(), e.what());
        emit fileLoadError("Snapshot error", QString::fromStdString(e.what()));
        if (cbf_mode && raw_runs_.erase(id.toStdString()) > 0)
            ActivateSnapshot_i("Original");   // the run's file did not read; back to the sweep
    }
}

void JFJochImageReadingWorker::SetActiveSnapshot(QString name) {
    QMutexLocker ul(&m);
    if (http_mode)
        return;
    try {
        ActivateSnapshot_i(name);
    } catch (const std::exception &e) {
        logger.Error("Failed to activate snapshot {}: {}", name.toStdString(), e.what());
    }
}

