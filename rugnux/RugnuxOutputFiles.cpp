// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "RugnuxOutputFiles.h"

#include <cmath>
#include <filesystem>
#include <fstream>

#include <nlohmann/json.hpp>

#include "../writer/FileWriter.h"
#include "../writer/WriteModel.h"
#include "../writer/WriteRugnuxFiles.h"

namespace {

// The unexplained blobs of the refined model's difference map (DensityBlobs.h), strongest first.
void WriteDensityBlobs(const std::vector<DensityBlob> &blobs, const std::string &path, Logger &logger) {
    std::ofstream f(path, std::ofstream::out | std::ofstream::trunc);
    if (!f) {
        logger.Warning("Cannot open {} for writing", path);
        return;
    }
    f << DensityBlobsJson(DensityBlobsToMessage(blobs));
    logger.Info("Difference-map blobs written to {}", path);
}

// The solvent audit of the refined model (SolventSites.h), one entry per site in model order, and what the water
// build (SolventBuild.h) added, removed and reported as not solvent, where it ran.
void WriteSolventSites(const std::vector<SolventSite> &sites, const SolventBuildResult *build, const std::string &path,
                       Logger &logger) {
    std::ofstream f(path, std::ofstream::out | std::ofstream::trunc);
    if (!f) {
        logger.Warning("Cannot open {} for writing", path);
        return;
    }
    // NaN and infinity (no such map, no such neighbour) as null
    auto num = [](double v) { return std::isfinite(v) ? nlohmann::json(v) : nlohmann::json(); };
    const char *cations[BVS_CATIONS] = {"MG", "NA", "K", "CA"};
    nlohmann::json list = nlohmann::json::array();
    for (const SolventSite &s : sites) {
        nlohmann::json bvs, nvecsum, score, anomalous_expected;
        for (int c = 0; c < BVS_CATIONS; c++) {
            bvs[cations[c]] = s.bvs[c];
            nvecsum[cations[c]] = s.nvecsum[c];
        }
        for (int k = 0; k < SOLVENT_SPECIES; k++)
        {
            score[SolventSpeciesName(static_cast<SolventSpecies>(k))] = s.score[k];
            anomalous_expected[SolventSpeciesName(static_cast<SolventSpecies>(k))] = num(s.anomalous_expected[k]);
        }
        list.push_back({{"label", s.label}, {"chain", s.chain}, {"seqid", s.seqid},
                        {"altloc", s.altloc ? std::string(1, s.altloc) : std::string()},
                        {"xyz", {s.pos.x, s.pos.y, s.pos.z}}, {"occupancy", s.occupancy}, {"b_iso", s.b_iso},
                        {"sigma_xyz_A", s.sigma_xyz},
                        {"bands", {{"below_1.9", s.n_below_19}, {"1.9-2.3", s.n_19_23}, {"2.3-2.6", s.n_23_26},
                                   {"2.6-3.2", s.n_26_32}, {"3.2-3.4", s.n_32_34}, {"3.4-3.6", s.n_34_36}}},
                        {"donors", s.donors}, {"acceptors", s.acceptors}, {"donor_acceptors", s.donor_acceptors},
                        {"min_ligand_distance_A", num(s.min_ligand_distance)},
                        {"nearest_positive_A", num(s.nearest_positive)}, {"nearest_negative_A", num(s.nearest_negative)},
                        {"positive_within_3.5", s.positive_contacts}, {"negative_within_3.2", s.negative_contacts},
                        {"nearest_ion_A", num(s.nearest_ion)}, {"ions_within_4.2", s.ions_within_42},
                        {"ions_within_6", s.ions_within_6}, {"bvs", bvs}, {"nvecsum", nvecsum},
                        {"map_sigma", num(s.map_sigma)}, {"difference_sigma", num(s.difference_sigma)},
                        {"anomalous_sigma", num(s.anomalous_sigma)}, {"anomalous_expected", anomalous_expected},
                        {"measured_at", {s.measured_at.x, s.measured_at.y, s.measured_at.z}},
                        {"peak_shift_A", s.peak_shift}, {"b_env", num(s.b_env)}, {"electrons", num(s.electrons)},
                        {"electron_spread", num(s.electron_spread)}, {"n7_ligands", s.n7_ligands},
                        {"n7_off_plane", s.n7_off_plane}, {"score", score},
                        {"best", SolventSpeciesName(s.best)}, {"ambiguous", s.ambiguous},
                        {"agrees", SolventLabelAgrees(s)}, {"neighbours", s.neighbours}});
    }
    nlohmann::json out{{"sites", list}};
    if (build != nullptr && build->ran) {
        nlohmann::json edits = nlohmann::json::array();
        for (const SolventEdit &e : build->edits)
            edits.push_back({{"kind", SolventEditKindName(e.kind)}, {"round", e.round}, {"site", e.site},
                             {"xyz", {e.pos.x, e.pos.y, e.pos.z}}, {"difference_sigma", num(e.difference_sigma)},
                             {"map_sigma", num(e.map_sigma)}, {"b_iso", num(e.b_iso)},
                             {"elongation", num(e.elongation)}, {"species", e.species}, {"reason", e.reason}});
        out["build"] = {{"rounds", build->rounds}, {"added", build->added}, {"removed", build->removed},
                        {"relabelled", build->relabelled},
                        {"not_solvent", build->not_solvent}, {"stop", build->stop}, {"seconds", build->seconds},
                        {"edits", edits}};
    }
    f << out.dump(1) << "\n";
    logger.Info("Solvent sites written to {}", path);
}

// The files of one output pass at `prefix`, all but its _process.h5.
void WriteOutputs(const RugnuxOutputs &o, const std::string &prefix, const OutputProvenance &provenance,
                  size_t nthreads, Logger &logger) {
    if (o.merged)
        WriteMergedOutput(*o.merged, prefix, provenance, nthreads, /*hkl=*/true);
    if (o.twin)
        WriteMergedOutput(*o.twin, prefix, provenance, nthreads, /*hkl=*/false);
    if (o.model_prior)
        WriteMergedOutput(*o.model_prior, prefix, provenance, nthreads, /*hkl=*/false);
    for (const auto &g: o.groups)
        WriteMergedOutput(g, prefix, provenance, nthreads, /*hkl=*/false);
    if (o.maps)
        WriteModelMaps(*o.maps, prefix, logger);
    if (o.model_prior_maps)
        WriteModelMaps(*o.model_prior_maps, prefix + "_mr", logger);
    if (o.placed_model)
        WritePlacedModel(*o.placed_model->model, o.placed_model->cell, o.placed_model->space_group, prefix, logger);
    if (o.model_prior_placed_model)
        WritePlacedModel(*o.model_prior_placed_model->model, o.model_prior_placed_model->cell,
                         o.model_prior_placed_model->space_group, prefix + "_mr", logger);
    if (o.refined_model)
        WritePlacedModel(*o.refined_model->model, o.refined_model->cell, o.refined_model->space_group,
                         prefix + "_refined", logger);
    if (o.refined_maps)
        WriteModelMaps(*o.refined_maps, prefix + "_refined", logger);
    for (const auto &g: o.group_models)
        WriteGroupModel(g, prefix, logger);
    if (o.blobs)
        WriteDensityBlobs(*o.blobs, prefix + "_blobs.json", logger);
    if (o.solvent)
        WriteSolventSites(*o.solvent, o.solvent_build ? &*o.solvent_build : nullptr, prefix + "_solvent.json", logger);
    if (o.unmerged) {
        WriteMtz(*o.unmerged, prefix + "_unmerged.mtz");
        logger.Info("Unmerged observations written to {}_unmerged.mtz", prefix);
    }
    if (!o.detector_jpeg.empty()) {
        const std::string path = prefix + "_detector.jpg";
        std::ofstream f(path, std::ofstream::out | std::ofstream::trunc | std::ofstream::binary);
        if (f) {
            f.write(o.detector_jpeg.data(), static_cast<std::streamsize>(o.detector_jpeg.size()));
            logger.Info("Detector diagnostic image written to {}", path);
        } else
            logger.Warning("Cannot open {} for writing", path);
    }
    if (!o.detector_tiff.empty()) {
        const std::string path = prefix + "_detector.tiff";
        std::ofstream f(path, std::ofstream::out | std::ofstream::trunc | std::ofstream::binary);
        if (f) {
            f.write(o.detector_tiff.data(), static_cast<std::streamsize>(o.detector_tiff.size()));
            logger.Info("Pixel mask of the run written to {}", path);
        } else
            logger.Warning("Cannot open {} for writing", path);
    }
    if (o.plot) {
        WritePerImagePlot(prefix, *o.plot);
        logger.Info("Per-image table written to {}_plot.txt", prefix);
    }
}

}  // namespace

ProcessFileSink::ProcessFileSink(std::string prefix) : prefix_(std::move(prefix)) {}

ProcessFileSink::~ProcessFileSink() = default;

void ProcessFileSink::Start(const StartMessage &start, const std::string &label) {
    writer_.reset();
    StartMessage s = start;
    s.file_prefix = prefix_ + label;
    writer_ = std::make_unique<FileWriter>(s, /*check_overwrite_at_start=*/true, /*trusted_path=*/true);
}

void ProcessFileSink::Write(const DataMessage &msg) {
    writer_->Write(msg);
}

void ProcessFileSink::End(const EndMessage &end) {
    if (!writer_)
        return;   // abandoned
    writer_->WriteHDF5(end);
    writer_->Finalize();
    writer_.reset();
}

// The writer's destructor removes the temporary files of a file it never finalized.
void ProcessFileSink::Abandon() {
    writer_.reset();
}

void WriteRugnuxOutputs(const ProcessResult &result, const std::string &prefix, const OutputProvenance &provenance,
                        size_t nthreads, Logger &logger) {
    if (result.outputs) {
        WriteOutputs(*result.outputs, prefix, provenance, nthreads, logger);
        if (result.outputs->process_start) {
            StartMessage start = *result.outputs->process_start;
            start.file_prefix = prefix;
            FileWriter writer(start, /*check_overwrite_at_start=*/true, /*trusted_path=*/true);
            writer.WriteHDF5(result.end_message);
            writer.Finalize();
        }
    }
    if (result.doubled_cell) {
        const ProcessResult::DoubledCell &h = *result.doubled_cell;
        if (h.other_outputs)
            WriteOutputs(*h.other_outputs, prefix + h.other_suffix, provenance, nthreads, logger);
        // The doubled cell's pass put its per-image analysis under a name of its own; where it is the answer,
        // the two _process.h5 files trade names, as the other files of the two passes are named.
        std::error_code ec;
        if (h.adopted && std::filesystem::exists(prefix + "_doubled_process.h5", ec)) {
            if (std::filesystem::exists(prefix + "_process.h5", ec))
                std::filesystem::rename(prefix + "_process.h5", prefix + h.other_suffix + "_process.h5", ec);
            std::filesystem::rename(prefix + "_doubled_process.h5", prefix + "_process.h5", ec);
        }
    }
}

void WriteMergedOutput(const MergedOutput &merged, const std::string &prefix, const OutputProvenance &provenance,
                       size_t nthreads, bool hkl) {
    // An MTZ, an mmCIF and a SHELX HKLF-4 .hkl with its .ins - each has its uses downstream (MTZ for the CCP4 / phenix
    // reflection tools, mmCIF for deposition and as the self-describing native format, HKLF-4 for SHELXL
    // refinement and SHELXC / ANODE substructure solution). The .hkl holds the unmerged scaled fulls where the
    // merge provides them (rotation), the merged reflections otherwise (stills). A merge of several sweeps
    // writes its merged I(+)/I(-) as well: their difference allows each sweep its own mean intensity
    // (CombineSweepDifferences), which a program re-merging the fulls across the sweeps would undo.
    const std::string file = prefix + merged.suffix;
    WriteMtz(merged.mtz, file + ".mtz");
    const CellEsd *esd = merged.cell_esd ? &*merged.cell_esd : nullptr;
    WriteMmcifReflections(merged.reflections, merged.cell, merged.experiment, merged.statistics, merged.error_model,
                          merged.twinning, provenance, file + ".cif", nthreads, esd);
    if (!hkl)
        return;
    const bool several_sweeps = merged.experiment.GetScalingSettings().GetSweepSegments().size() > 1;
    if (!merged.scaled_fulls.empty() && !several_sweeps)
        WriteShelxHklReflections(merged.scaled_fulls, file + ".hkl", nthreads);
    else if (several_sweeps)
        WriteShelxHklReflections(merged.reflections, merged.experiment, file + ".hkl", nthreads);
    else {
        WriteShelxHklReflections(merged.reflections, merged.experiment, file + ".hkl", nthreads);
        // Stills: also the merge and its two half-sets as CrystFEL reflection lists, which CCP4's
        // import_serial takes to statistics and an MTZ at any resolution cut.
        WriteCrystfelReflections(merged.reflections, merged.experiment, file + "_crystfel.hkl");
    }
    // The SHELX instructions beside it, with the cell's e.s.d.s as ZERR where the run measured them.
    WriteShelxIns(merged.cell, esd, merged.experiment, std::filesystem::path(file).filename().string(),
                  file + ".ins");
}

void WriteModelMaps(const ModelMaps &maps, const std::string &prefix, Logger &logger) {
    WriteMtz(maps.coefficients, prefix + "_maps.mtz");
    logger.Info("Model validation: wrote {}_maps.mtz", prefix);
}

void WriteRefinedModel(const RefinementResult &rf, const UnitCell &cell, const gemmi::SpaceGroup &space_group,
                       const std::string &prefix, Logger &logger) {
    WritePlacedModel(*rf.model, cell, space_group, prefix + "_refined", logger);
    WriteModelMaps(*rf.maps, prefix + "_refined", logger);
    WriteDensityBlobs(rf.blobs, prefix + "_blobs.json", logger);
    if (rf.solvent)
        WriteSolventSites(*rf.solvent, &rf.solvent_build, prefix + "_solvent.json", logger);
}

void WriteGroupModel(const GroupModelOutput &g, const std::string &prefix, Logger &logger) {
    if (g.maps)
        WriteModelMaps(*g.maps, prefix + g.suffix, logger);
    if (g.refined_model)
        WritePlacedModel(*g.refined_model->model, g.refined_model->cell, g.refined_model->space_group,
                         prefix + g.suffix + "_refined", logger);
    if (g.refined_maps)
        WriteModelMaps(*g.refined_maps, prefix + g.suffix + "_refined", logger);
    if (g.difference) {
        WriteMtz(*g.difference, prefix + g.suffix + "_diff.mtz");
        logger.Info("Difference map: wrote {}{}_diff.mtz", prefix, g.suffix);
    }
}

void WritePerImagePlot(const std::string &prefix, const PerImagePlot &plot) {
    const std::string path = prefix + "_plot.txt";
    std::ofstream file(path, std::ofstream::out | std::ofstream::trunc);
    if (!file)
        throw JFJochException(JFJochExceptionCategory::FileWriteError, "Cannot open " + path + " for writing");
    file << PerImagePlotText(plot);
}

ReportDocument WriteResultReport(const std::string &output_prefix,
                                 const std::string &input_file,
                                 const DiffractionExperiment &experiment,
                                 const ProcessResult &result,
                                 Logger &logger,
                                 const RunProvenance &provenance) {
    ReportDocument doc = BuildReportDocument(output_prefix, input_file, experiment, result, provenance);
    if (output_prefix.empty())
        return doc;   // "compute the statistics, persist nothing"

    const std::string filename = output_prefix + "_report.txt";
    // The report is unconditional, so it must never be the reason a run fails: a run that produced a
    // good .mtz must survive an unwritable path or a full disk. Report the failure and carry on.
    try {
        std::ofstream file(filename);
        file.exceptions(std::ios::failbit | std::ios::badbit);
        file << RenderReportText(doc, provenance.developer);
    } catch (const std::exception &e) {
        logger.Warning("Could not write the results report {}: {}", filename, e.what());
    }
    return doc;
}

ReportDocument WriteRefineOutputs(const RefineOnlyResult &result, const std::string &prefix,
                                  const std::string &input_file, const std::string &model_file, Logger &logger,
                                  const RunProvenance &provenance) {
    ReportDocument doc = BuildRefineReportDocument(prefix, input_file, model_file, result, provenance);
    if (prefix.empty())
        return doc;
    const RefinementResult &rf = result.refinement;
    if (rf.ok) {
        const gemmi::UnitCell &c = rf.model->cell;
        const UnitCell cell{static_cast<float>(c.a), static_cast<float>(c.b), static_cast<float>(c.c),
                            static_cast<float>(c.alpha), static_cast<float>(c.beta), static_cast<float>(c.gamma)};
        WriteRefinedModel(rf, cell, *gemmi::find_spacegroup_by_name(result.space_group), prefix, logger);
    }
    try {
        std::ofstream file(prefix + "_report.txt");
        file.exceptions(std::ios::failbit | std::ios::badbit);
        file << RenderReportText(doc, provenance.developer);
    } catch (const std::exception &e) {
        logger.Warning("Could not write the results report {}_report.txt: {}", prefix, e.what());
    }
    return doc;
}
