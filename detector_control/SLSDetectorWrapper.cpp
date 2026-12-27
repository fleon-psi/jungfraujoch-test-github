// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <algorithm>
#include <map>
#include <thread>

#include <sls/ClientSocket.h>
#include <sls/Version.h>
#include <sls/sls_detector_funcs.h>

#include "../common/JFJochException.h"
#include "../common/Definitions.h"
#include "SLSDetectorWrapper.h"

namespace {
    constexpr uint64_t BASE_DETECTOR_MAC = 0xAABBCCDDEE10;

    // Reported as temperature / high voltage of an inactive half-module
    constexpr int64_t INACTIVE_MODULE_PLACEHOLDER = -1;

    // Version of the detector server at `hostname` ("name" or "name:port"). This request is the same in all
    // versions of the package.
    sls::Version ServerVersion(const std::string &hostname) {
        const auto colon = hostname.find(':');
        const int port = (colon == std::string::npos) ? DEFAULT_TCP_CNTRL_PORTNO : std::stoi(hostname.substr(colon + 1));
        char reply[MAX_STR_LENGTH] = {};
        sls::DetectorSocket(hostname.substr(0, colon), port)
                .sendCommandThenRead(F_GET_SERVER_VERSION, nullptr, 0, reply, sizeof(reply));
        return sls::Version(reply);
    }
}

SLSDetectorWrapper::SLSDetectorWrapper() {
    logger.Info("SLS detector package {}", det.getPackageVersion());
}

std::vector<int64_t> SLSDetectorWrapper::MapToLogical(const sls::Result<int> &sls_values) const {
    std::vector<int64_t> out(n_logical_units, INACTIVE_MODULE_PLACEHOLDER);
    for (size_t s = 0; s < sls_values.size(); s++)
        out[sls_to_logical[s]] = sls_values[s];
    return out;
}

void SLSDetectorWrapper::Initialize(DiffractionExperiment& experiment,
                                    const std::vector<AcquisitionDeviceNetConfig>& net_config) {
    logger.Info("Initialize detector {}", experiment.GetDetectorSetup().GetDescription());

    det_type = experiment.GetDetectorSetup().GetDetectorType();
    try {
        // One hostname per module for JUNGFRAU, per half-module for EIGER (2 * module + half);
        // DetectorSetup has checked their number. An empty one marks an inactive half-module.
        auto module_hostname = experiment.GetDetectorModuleHostname();
        n_logical_units = static_cast<int>(module_hostname.size());

        std::vector<std::string> active_hostname;
        std::vector<int> logical_to_sls(n_logical_units, -1); // -1 if inactive
        sls_to_logical.clear();
        for (int k = 0; k < n_logical_units; k++) {
            if (module_hostname[k].empty()) {
                logger.Info("Logical half-module {} is inactive (empty hostname) - excluded from detector", k);
            } else {
                logical_to_sls[k] = static_cast<int>(active_hostname.size());
                active_hostname.push_back(module_hostname[k]);
                sls_to_logical.push_back(k);
            }
        }

        if (active_hostname.empty())
            throw JFJochException(JFJochExceptionCategory::Detector,
                                  "No active module hostname provided");

        // The package refuses another major version too, but does not say what to do about it
        const auto sls_version = experiment.GetDetectorSetup().GetSLSDetectorVersion();
        for (const auto &hostname : active_hostname) {
            const auto server_version = ServerVersion(hostname);
            if (server_version.hasSemanticVersioning() && (server_version.getMajorVersion() != sls_version))
                throw JFJochException(JFJochExceptionCategory::Detector,
                                      "Detector server on " + hostname + " has version " + server_version.concise()
                                      + ", but sls_detector_version is " + std::to_string(sls_version)
                                      + ". Set \"sls_detector_version\": " + std::to_string(server_version.getMajorVersion())
                                      + " for this detector in the broker configuration");
        }

        // The package remembers the modules of the previous run in shared memory. If they are the same, stop
        // them first, since setHostname() fails for a running module (e.g. after a crash of the broker).
        bool network_cleared = false;
        if (!det.empty() && std::ranges::equal(det.getHostname(), active_hostname)) {
            det.stopDetector();

            // JUNGFRAU: a module applies its network configuration, which takes 2 s, at each change that leaves
            // it complete, and setHostname() makes one in each module, one after the other. So make it incomplete
            // first: with one interface a module forgets the settings of the second one. A module restarted
            // since has no destination, and would refuse this before setHostname().
            if (det_type == DetectorType::JUNGFRAU && !det.getDestinationUDPIP().any(sls::IpAddr())) {
                det.setNumberofUDPInterfaces(1);
                det.setNumberofUDPInterfaces(2);
                network_cleared = true;
            }
        }

        det.setHostname(active_hostname);

        auto mod_cfg = experiment.GetDetectorModuleConfig(net_config);

        if (det_type == DetectorType::JUNGFRAU) {
            if (active_hostname.size() != module_hostname.size())
                throw JFJochException(JFJochExceptionCategory::Detector,
                                      "Inactive modules are not supported for JUNGFRAU");

            if (!network_cleared) {
                // Throws if a module is in error state
                det.stopDetector();
                det.setNumberofUDPInterfaces(1);
            }
            det.setNumberofUDPInterfaces(2);

            // The network configuration is incomplete now, and nothing in this loop may complete it: the last
            // value comes after the loop, for many modules in one call, which the package sends in parallel.
            for (int i = 0; i < mod_cfg.size(); i++) {
                logger.Info("Configure network for module {}", i);

                auto &cfg = mod_cfg[i];

                det.setSourceUDPIP(sls::IpAddr(cfg.ipv4_src_addr_1), {i});
                det.setSourceUDPMAC(sls::MacAddr(BASE_DETECTOR_MAC + i * 2), {i});

                det.setDestinationUDPPort(16384 + (cfg.data_stream<<8) + cfg.module_id_in_data_stream * 2, i);
                det.setDestinationUDPIP(sls::IpAddr(cfg.ipv4_dest_addr_1), {i});
                det.setDestinationUDPMAC(sls::MacAddr(cfg.mac_addr_dest_1), {i});

                if (experiment.GetUDPInterfaceCount() == 2) {
                    det.setSourceUDPIP2(sls::IpAddr(cfg.ipv4_src_addr_2), {i});
                    det.setSourceUDPMAC2(sls::MacAddr(BASE_DETECTOR_MAC + i * 2 + 1), {i});
                    det.setDestinationUDPPort2(16384 + (cfg.data_stream<<8) + cfg.module_id_in_data_stream * 2 + 1, i);
                    det.setDestinationUDPIP2(sls::IpAddr(cfg.ipv4_dest_addr_2), {i});
                }
            }

            if (experiment.GetUDPInterfaceCount() == 2) {
                // The same for all modules of a data stream
                std::map<std::string, std::vector<int>> modules_by_mac;
                for (int i = 0; i < mod_cfg.size(); i++)
                    modules_by_mac[mod_cfg[i].mac_addr_dest_2].push_back(i);
                for (const auto &[mac, modules] : modules_by_mac)
                    det.setDestinationUDPMAC2(sls::MacAddr(mac), modules);
            } else {
                det.setNumberofUDPInterfaces(1);
            }

            // Row in the UDP header; the detector server sets row + 1 for the second interface.
            // Must follow setHostname() and setNumberofUDPInterfaces(), which reset it.
            for (int i = 0; i < mod_cfg.size(); i++)
                det.setRow(static_cast<int>(mod_cfg[i].module_id_in_data_stream * 2), {i});

            det.setTemperatureControl(true);
            det.setThresholdTemperature(experiment.GetDetectorSetup().GetTempThreshold_degC());

            auto tx_delay = experiment.GetDetectorSetup().GetTxDelay();
            for (int i = 0; i < tx_delay.size(); i++)
                det.setTransmissionDelayFrame(tx_delay[i], {i});

            if (experiment.GetUDPInterfaceCount() == 2)
                det.setReadoutSpeed(slsDetectorDefs::speedLevel::FULL_SPEED);
            else
                det.setReadoutSpeed(slsDetectorDefs::speedLevel::HALF_SPEED);

            det.setAutoComparatorDisable(true);
            if (!det.getPowerChip().squash(false)) {
                det.setPowerChip(true);
                std::this_thread::sleep_for(std::chrono::seconds(5));
            }

        } else {
            det.setInterruptSubframe(true);
            det.setTenGiga(true);

            auto trim_directory = experiment.GetDetectorSetup().GetTrimFileDirectory();
            if (!trim_directory.empty()) {
                std::vector<int> trim_en = experiment.GetDetectorSetup().GetTrimEnergies_eV();
                if (trim_en.empty())
                    throw JFJochException(JFJochExceptionCategory::Detector, "Trimming energies not provided");
                det.setTrimEnergies(trim_en);
                det.setSettingsPath(trim_directory);
            }
            auto trim_files = experiment.GetDetectorSetup().GetTrimFileNames();

            for (int i = 0; i < mod_cfg.size(); i++) {
                auto &cfg = mod_cfg[i];

                for (int h = 0; h < 2; h++) {
                    int logical = 2 * i + h;
                    int s = logical_to_sls[logical];
                    if (s < 0)
                        continue;

                    logger.Info("Configure network for half-module {} (SLS index {})", logical, s);

                    // The UDP destination port carries the LOGICAL module id and
                    // half, so the surviving modules land at the correct place in
                    // the assembled image regardless of the SLS index shift.
                    uint16_t port = 16384 + (cfg.data_stream << 8) + cfg.module_id_in_data_stream * 2 + h;
                    det.setDestinationUDPPort(port, s);
                    det.setDestinationUDPPort2(port, s);

                    det.setSourceUDPIP(sls::IpAddr(cfg.ipv4_src_addr_1), {s});
                    det.setDestinationUDPIP(sls::IpAddr(cfg.ipv4_dest_addr_1), {s});
                    det.setDestinationUDPMAC(sls::MacAddr(cfg.mac_addr_dest_1), {s});

                    if (!trim_files.empty())
                        det.loadTrimbits(trim_files[logical], {s});
                }
            }
        }
        det.setHighVoltage(experiment.GetDetectorSetup().GetHighVoltage());
    } catch (const std::exception &e) {
        logger.ErrorException(e);
        throw JFJochException(JFJochExceptionCategory::Detector, e.what());
    }
    logger.Info("   ... done");
}

void SLSDetectorWrapper::Start(const DiffractionExperiment& experiment) {
    logger.Info("Start");

    try {
        if (det_type == DetectorType::EIGER) {
            auto energy_threshold_ev = experiment.GetEigerThreshold_keV() * 1000.0f;
            if (det.getThresholdEnergy().squash(0) != energy_threshold_ev)
                det.setThresholdEnergy(energy_threshold_ev);

            // For EIGER exposure time needs to be updated for every measurement
            det.setDynamicRange(experiment.GetEigerBitDepth());
            det.setPeriod(experiment.GetDetectorPeriod());
            det.setExptime(experiment.GetFrameCountTime());
        }

        InternalStop();

        det.setNextFrameNumber(1);
        det.setNumberOfFrames(experiment.GetFrameNumPerTrigger() / experiment.GetStorageCellNumber());
        det.setNumberOfTriggers(experiment.GetNumTriggers());

        det.startDetector();
    } catch (const JFJochException &) {
        throw; // already a categorised JFJoch exception (incl. critical detector error) - keep its type
    } catch (std::exception &e) {
        logger.ErrorException(e);
        throw JFJochException(JFJochExceptionCategory::Detector, e.what());
    }

    logger.Info("   ... done");
}

void SLSDetectorWrapper::InternalStop() {
    // Assume it is executed in try-catch!
    auto state = GetState();
    if (state == DetectorState::ERROR)
        throw JFJochCriticalException("Detector in error state");
    if (state == DetectorState::IDLE)
        return;

    try {
        det.stopDetector();
    } catch (const std::exception &e) {
        // Sometimes stop gives problem - ignore these
        logger.Warning("Problem with stopping the detector - ignored: {}", e.what());
    }
    std::this_thread::sleep_for(std::chrono::milliseconds(10));
    if (GetState() != DetectorState::IDLE)
        throw JFJochException(JFJochExceptionCategory::Detector,
                              "Detector busy and cannot be stopped");
}

void SLSDetectorWrapper::Deactivate() {
    logger.Info("Deactivate");
    try {
        InternalStop();
        if (det_type == DetectorType::JUNGFRAU) {
            det.setHighVoltage(0);
            std::this_thread::sleep_for(std::chrono::seconds(5));

            det.setPowerChip(false);
            det.setMaster(false, -1); // -1 = all modules, whichever one was master
            det.setSynchronization(false);
        }
    } catch (const JFJochException &) {
        throw; // already categorised (incl. critical detector error) - keep its type
    } catch (std::exception &e) {
        logger.ErrorException(e);
        throw JFJochException(JFJochExceptionCategory::Detector, e.what());
    }
    logger.Info("   ... done");
}

void SLSDetectorWrapper::Stop() {
    logger.Info("Stop");
    try {
        InternalStop();
    } catch (const JFJochException &) {
        throw; // already categorised (incl. critical detector error) - keep its type
    } catch (std::exception &e) {
        logger.ErrorException(e);
        throw JFJochException(JFJochExceptionCategory::Detector, e.what());
    }
    logger.Info("   ... done");
}

void SLSDetectorWrapper::Trigger() {
    logger.Info("Trigger");
    try {
        det.sendSoftwareTrigger();
    } catch (std::exception &e) {
        logger.ErrorException(e);
        throw JFJochException(JFJochExceptionCategory::Detector, e.what());
    }
    logger.Info("   ... done");
}

DetectorState SLSDetectorWrapper::GetState() const {
    using enum slsDetectorDefs::runStatus;
    try {
        auto status = det.getDetectorStatus();
        if (status.any(ERROR))
            return DetectorState::ERROR;
        if (status.contains_only(IDLE, STOPPED, RUN_FINISHED))
            return DetectorState::IDLE;
        if (status.contains_only(WAITING))
            return DetectorState::WAITING;
        return DetectorState::BUSY;
    } catch (std::exception &e) {
        throw JFJochException(JFJochExceptionCategory::Detector, e.what());
    }
}

DetectorStatus SLSDetectorWrapper::GetStatus() const {
    DetectorStatus status{};
    status.detector_server_version = det.getDetectorServerVersion().squash("mixed");
    status.detector_state = GetState();

    if (det_type == DetectorType::JUNGFRAU) {
        auto power = det.getPowerChip();
        if (power.contains_only(true))
            status.power_state = DetectorPowerState::ON;
        else if (power.contains_only(false))
            status.power_state = DetectorPowerState::OFF;
        else
            status.power_state = DetectorPowerState::PARTIAL;

        for (int64_t triggers : det.getNumberOfTriggersLeft())
            status.remaining_triggers = std::max(status.remaining_triggers, triggers);
    } else {
        status.power_state = DetectorPowerState::ON;
        status.remaining_triggers = -1;
    }

    status.temperature_fpga_degC = MapToLogical(det.getTemperature(slsDetectorDefs::TEMPERATURE_FPGA));
    status.high_voltage_V = MapToLogical(det.getHighVoltage());
    return status;
}

void SLSDetectorWrapper::Configure(const DiffractionExperiment &experiment) {
    if (det_type == DetectorType::JUNGFRAU) {
        if (experiment.IsFixedGainG1()) {
            det.setGainMode(slsDetectorDefs::gainMode::FIX_G1);
        } else {
            switch (experiment.GetDetectorMode()) {
                case DetectorMode::PedestalG1:
                    det.setGainMode(slsDetectorDefs::gainMode::FORCE_SWITCH_G1);
                    break;
                case DetectorMode::PedestalG2:
                    det.setGainMode(slsDetectorDefs::gainMode::FORCE_SWITCH_G2);
                    break;
                default:
                    det.setGainMode(slsDetectorDefs::gainMode::DYNAMIC);
                    break;
            }
        }

        det.setStorageCellStart(experiment.GetStorageCellStart());
        det.setNumberOfAdditionalStorageCells(experiment.GetStorageCellNumber() - 1);
        det.setStorageCellDelay(experiment.GetStorageCellDelay() - MIN_STORAGE_CELL_DELAY);

        if (experiment.IsUsingGainHG0())
            det.setSettings(slsDetectorDefs::HIGHGAIN0);
        else
            det.setSettings(slsDetectorDefs::GAIN0);

        if (experiment.IsDetectorModuleSync()) {
            det.setMaster(true, static_cast<int>(experiment.GetDetectorSetup().GetMasterModule()));
            det.setSynchronization(true);
        }
        det.setDelayAfterTrigger(experiment.GetDetectorDelay());
    } else {
        auto energy_threshold = experiment.GetDetectorSettings().GetEigerThreshold_keV();
        if (energy_threshold.has_value())
            det.setThresholdEnergy(std::lround(energy_threshold.value() * 1000.0));
    }

    // Burst and gated are EIGER only, a JUNGFRAU server refuses them
    switch (experiment.GetDetectorTiming()) {
        case DetectorTiming::Auto:
            det.setTimingMode(slsDetectorDefs::timingMode::AUTO_TIMING);
            break;
        case DetectorTiming::Trigger:
            det.setTimingMode(slsDetectorDefs::timingMode::TRIGGER_EXPOSURE);
            break;
        case DetectorTiming::Burst:
            det.setTimingMode(slsDetectorDefs::timingMode::BURST_TRIGGER);
            break;
        case DetectorTiming::Gated:
            det.setTimingMode(slsDetectorDefs::timingMode::GATED);
            break;
    }

    det.setPeriod(experiment.GetDetectorPeriod());
    det.setExptime(experiment.GetFrameCountTime());
}

void SLSDetectorWrapper::LoadPixelMask(PixelMask &mask) {
    // Do nothing
}
