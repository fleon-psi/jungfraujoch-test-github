// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "DatasetFromStartMessage.h"

#include <filesystem>

std::shared_ptr<JFJochReaderDataset> DatasetFromStartMessage(const StartMessage &start,
                                                             const DiffractionExperiment &defaults) {
    auto dataset = std::make_shared<JFJochReaderDataset>();
    dataset->arm_date = start.arm_date;
    dataset->jfjoch_release = start.jfjoch_release;
    dataset->error_value = start.error_value;
    dataset->file_detect_ice_rings = start.detect_ice_rings;

    auto &x = dataset->experiment;
    x = defaults;
    // The reader hands every image out as signed 32-bit, as JFJochHDF5Reader does.
    x.BitDepthImage(32);
    x.PixelSigned(true);
    x.FilePrefix(std::filesystem::path(start.file_prefix).filename().string());
    x.BeamX_pxl(start.beam_center_x);
    x.BeamY_pxl(start.beam_center_y);
    x.DetectorDistance_mm(start.detector_distance * 1000.0f);
    x.PoniRot1_rad(start.poni_rot1.value_or(0.0f));
    x.PoniRot2_rad(start.poni_rot2.value_or(0.0f));
    x.PoniRot3_rad(start.poni_rot3.value_or(0.0f));
    if (start.incident_wavelength_spread)
        x.BandwidthFWHM(start.incident_wavelength_spread.value() / start.incident_wavelength);
    x.DetectIceRings(start.detect_ice_rings.value_or(false));

    DetectorSetup detector = DetDECTRIS(start.image_size_x, start.image_size_y, start.detector_description, {});
    detector.PixelSize_um(start.pixel_size_x * 1e6f);
    detector.MirrorY(start.mirror_y);
    detector.ImageOrientation(DetectorOrientation(start.detector_orientation_mirror_y,
                                                  start.detector_orientation_quarter_turns));
    detector.SensorThickness_um(start.sensor_thickness * 1e6f);
    detector.SensorMaterial(start.sensor_material);
    detector.SaturationLimit(SaturationLimitFromValue(start.saturation_value));
    detector.BitDepthImage(32);
    detector.MinFrameTime(std::chrono::microseconds(0));
    detector.MinCountTime(std::chrono::microseconds(0));
    detector.ReadOutTime(std::chrono::nanoseconds(0));
    x.Detector(detector);
    // The modules one by one, where the start message states them (a JUNGFRAU's, as imaged).
    if (!start.detector_modules.empty())
        x.Modules(DetectorModules(start.detector_modules));
    x.SetUnitCell(start.unit_cell);
    if (start.space_group_number)
        x.SpaceGroupNumber(static_cast<int64_t>(*start.space_group_number));

    x.FrameTime(std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::duration<float>(start.frame_time)),
                std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::duration<float>(start.count_time)));

    x.Goniometer(start.goniometer);
    x.GridScan(start.grid_scan);
    x.Smargon(start.smargon_position);
    x.NumTriggers(1);
    x.ImagesPerTrigger(static_cast<int64_t>(start.number_of_images));

    InstrumentMetadata instrument;
    instrument.SourceName(start.source_name);
    instrument.SourceType(start.source_type);
    instrument.InstrumentName(start.instrument_name);
    x.ImportInstrumentMetadata(instrument).IncidentWavelength_A(start.incident_wavelength);
    // The energy of one count of a JUNGFRAU's converted images (in eV), as the master file states it
    if (start.jungfrau_conversion_factor)
        x.JungfrauConversionFactor_keV(start.jungfrau_conversion_factor.value() / 1000.0f);
    x.SampleName(start.sample_name);
    x.SampleTemperature_K(start.sample_temperature_K);
    x.RingCurrent_mA(start.ring_current_mA);
    x.TotalFlux(start.total_flux);
    x.AttenuatorTransmission(start.attenuator_transmission);
    if (start.beam_size_x && start.beam_size_y) {
        x.BeamSizeX_um(start.beam_size_x.value() * 1e6f);
        x.BeamSizeY_um(start.beam_size_y.value() * 1e6f);
    }

    if (!start.pixel_mask.empty())
        dataset->pixel_mask = std::make_shared<const PixelMask>(start.pixel_mask.begin()->second);
    else
        dataset->pixel_mask = std::make_shared<const PixelMask>(
                std::vector<uint32_t>(start.image_size_x * start.image_size_y));
    return dataset;
}
