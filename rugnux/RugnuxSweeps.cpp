// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "RugnuxSweeps.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <map>
#include <set>
#include <stdexcept>

#include <spdlog/fmt/fmt.h>

#include "../reader/JFJochMultiReader.h"

namespace {
    // How far two sweeps may state the wavelength apart and still be one dataset: JFJochMultiReader's
    // tolerance for the inputs of one stills run.
    constexpr double WAVELENGTH_TOLERANCE = 1e-3;   // relative

    std::string Lower(std::string s) {
        std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
        return s;
    }
}

std::string RugnuxFrameTemplate(const std::string &path) {
    const std::filesystem::path p(path);
    std::string name = p.filename().string();
    size_t end = name.size();
    while (end > 0 && !std::isdigit(static_cast<unsigned char>(name[end - 1])))
        end--;
    if (end == 0)
        return {};
    size_t start = end;
    while (start > 0 && std::isdigit(static_cast<unsigned char>(name[start - 1])))
        start--;
    name.replace(start, end - start, std::string(end - start, '#'));
    return (p.parent_path() / name).string();
}

RugnuxSweepPlan PlanRugnuxSweeps(
        const std::vector<std::string> &inputs,
        const std::function<RugnuxInputDescription(const std::string &)> &describe_file,
        const std::function<std::vector<RugnuxInputDescription>(const std::vector<std::string> &)> &describe_sweeps) {
    RugnuxSweepPlan plan;
    if (inputs.empty())
        return plan;

    std::vector<RugnuxInputDescription> files;
    for (const auto &f: inputs)
        files.push_back(describe_file(f));
    // One input: several sweeps only where it is a master holding several scans.
    if (inputs.size() == 1 && (files[0].foreign || !files[0].frame_template.empty()))
        return plan;
    const bool any_foreign = std::any_of(files.begin(), files.end(), [](const auto &d) { return d.foreign; });
    const size_t n_frames = std::count_if(files.begin(), files.end(),
                                          [](const auto &d) { return !d.frame_template.empty(); });
    // Inputs of the stills readers, or a mix of frames and masters: read as before, which takes the
    // former and refuses the latter.
    if (any_foreign || (n_frames != 0 && n_frames != inputs.size()))
        return plan;

    std::vector<RugnuxInputDescription> sweeps;
    if (n_frames == inputs.size()) {
        std::set<std::string> seen;
        for (size_t i = 0; i < inputs.size(); i++)
            if (seen.insert(files[i].frame_template).second)
                plan.sweeps.push_back({inputs[i], files[i].frame_template, true});
        if (plan.sweeps.size() == 1)
            return plan;
        std::vector<std::string> first_frames;
        for (const auto &s: plan.sweeps)
            first_frames.push_back(s.input);
        sweeps = describe_sweeps(first_frames);
    } else {
        // A first input of stills is a stills run, read together as before - and refused there if any
        // other input turns. A rotation first input asks every other one.
        sweeps = describe_sweeps({inputs[0]});
        if (!sweeps[0].rotation)
            return plan;
        const auto others = describe_sweeps({inputs.begin() + 1, inputs.end()});
        sweeps.insert(sweeps.end(), others.begin(), others.end());
        std::vector<std::string> rotation, stills;
        for (size_t i = 0; i < inputs.size(); i++)
            (sweeps[i].rotation ? rotation : stills).push_back(inputs[i]);
        if (!stills.empty())
            throw std::runtime_error(fmt::format(
                    "{} is a rotation sweep and {} a stills collection: rotation sweeps and stills are not "
                    "processed together; give them in separate runs", rotation.front(), stills.front()));
        // A master holding several scans is one sweep per scan, read from it as -s / -e would give them.
        std::vector<RugnuxInputDescription> per_sweep;
        for (size_t i = 0; i < inputs.size(); i++) {
            if (sweeps[i].scans.size() < 2) {
                plan.sweeps.push_back({inputs[i], inputs[i], false});
                per_sweep.push_back(sweeps[i]);
                continue;
            }
            for (size_t j = 0; j < sweeps[i].scans.size(); j++) {
                const auto [first, end] = sweeps[i].scans[j];
                plan.sweeps.push_back({inputs[i], fmt::format("{} scan {} (images {}-{})", inputs[i], j + 1,
                                                              first, end - 1), false});
                plan.sweeps.back().first_image = first;
                plan.sweeps.back().end_image = end;
                per_sweep.push_back(sweeps[i]);
            }
        }
        sweeps = per_sweep;
        if (plan.sweeps.size() < 2)
            return {};
    }

    for (size_t k = 0; k < plan.sweeps.size(); k++) {
        plan.sweeps[k].images = sweeps[k].images;
        plan.sweeps[k].increment_deg = sweeps[k].increment_deg;
    }
    std::vector<double> wavelength;
    for (const auto &d: sweeps)
        wavelength.push_back(d.wavelength_A);
    for (size_t k = 1; k < plan.sweeps.size(); k++)
        if (std::fabs(wavelength[k] - wavelength[0]) > WAVELENGTH_TOLERANCE * wavelength[0])
            throw std::runtime_error(fmt::format(
                    "{} is at {:.5f} A and {} at {:.5f} A: sweeps at different wavelengths are not processed "
                    "together; give them in separate runs", plan.sweeps[0].label, wavelength[0],
                    plan.sweeps[k].label, wavelength[k]));
    plan.wavelength_A = wavelength[0];
    return plan;
}

std::vector<std::string> RugnuxSiblingSweeps(const RugnuxSweepPlan &plan, const std::vector<std::string> &extensions) {
    namespace fs = std::filesystem;
    std::set<std::string> given, dirs_frames, dirs_masters;
    for (const auto &s: plan.sweeps) {
        const fs::path p(s.input);
        const std::string dir = p.parent_path().empty() ? "." : p.parent_path().string();
        if (s.frames) {
            given.insert(fs::path(s.label).filename().string());
            dirs_frames.insert(dir);
        } else {
            given.insert(p.filename().string());
            dirs_masters.insert(dir);
        }
    }
    auto has_extension = [&](std::string name) {
        name = Lower(name);
        if (name.size() > 3 && name.ends_with(".gz"))
            name.resize(name.size() - 3);
        return std::any_of(extensions.begin(), extensions.end(), [&](const auto &e) { return name.ends_with(e); });
    };

    // template (or master) name -> files, in name order
    std::map<std::string, size_t> found;
    std::error_code ec;
    for (const auto &dir: dirs_frames)
        for (const auto &e: fs::directory_iterator(dir, ec)) {
            const std::string name = e.path().filename().string();
            if (!e.is_regular_file() || !has_extension(name))
                continue;
            const std::string t = fs::path(RugnuxFrameTemplate(e.path().string())).filename().string();
            if (!t.empty() && !given.contains(t))
                found[(fs::path(dir) / t).string()]++;
        }
    for (const auto &dir: dirs_masters)
        for (const auto &e: fs::directory_iterator(dir, ec)) {
            const std::string name = e.path().filename().string();
            if (e.is_regular_file() && name.ends_with("_master.h5") && !given.contains(name))
                found[(fs::path(dir) / name).string()] = 0;
        }

    std::vector<std::string> out;
    for (const auto &[name, n]: found)
        out.push_back(n > 0 ? fmt::format("{} ({} frame{})", name, n, n == 1 ? "" : "s") : name);
    return out;
}

std::vector<std::vector<size_t>> GroupStillsBySetup(const std::vector<DiffractionExperiment> &setups) {
    std::vector<std::vector<size_t>> groups;
    for (size_t i = 0; i < setups.size(); i++) {
        size_t k = 0;
        while (k < groups.size() && !JFJochMultiReader::SameGeometry(setups[groups[k].front()], setups[i]))
            k++;
        if (k == groups.size())
            groups.emplace_back();
        groups[k].push_back(i);
    }
    return groups;
}
