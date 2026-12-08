// cabgen — command line front end of the physics core (ARCHITECTURE.md §3).
//   cabgen render  cab.json -o out.wav [--rate 48000] [--length 2048] [--format f32|s24|s16] [--no-trim] [--norm ...]
//   cabgen info    cab.json [--rate] [--length] [--csv response.csv]
//   cabgen bench   cab.json [--runs 100]
//   cabgen default -o cab.json        (writes the default configuration as a starting point)
// Everything physical happens in IrEngine; this file only parses arguments and prints results.
#include <CLI/CLI.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <exception>
#include <fstream>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

#include "boxwright/config/json.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/engine.hpp"
#include "boxwright/fit/fit.hpp"
#include "boxwright/io/wav.hpp"

namespace {

struct Common {
    std::string config;
    double rate = 48000.0;
    int length = 2048;
    std::string norm;      // empty = keep config
    bool noTrim = false;
};

bw::CabinetConfig loadWithOverrides(const Common& o) {
    bw::CabinetConfig c = o.config.empty() ? bw::presets::defaultConfig() : bw::loadConfigFile(o.config);
    if (o.noTrim) c.output.trimBulkDelay = false;
    if (o.norm == "none") c.output.normalization = bw::Normalization::None;
    else if (o.norm == "peak") c.output.normalization = bw::Normalization::Peak;
    else if (o.norm == "loudness") c.output.normalization = bw::Normalization::Loudness;
    return c;
}

void printDiagnostics(const bw::IrResult& r) {
    const auto& d = r.diag;
    std::printf("config hash        %016llx\n", static_cast<unsigned long long>(r.configHash));
    std::printf("f_c                %.2f Hz\n", d.fc);
    std::printf("Q_tc               %.3f\n", d.Qtc);
    std::printf("net volume         %.2f L\n", d.netVolume * 1e3);
    std::printf("C_ab               %.4e m^3/Pa\n", d.compliance);
    std::printf("front cavity f     %.0f Hz\n", d.frontCavityHz);
    if (d.openingResonanceHz > 0) std::printf("opening resonance  %.1f Hz\n", d.openingResonanceHz);
    std::printf("bulk delay t0      %.4f ms\n", d.bulkDelaySeconds * 1e3);
    std::printf("N_fft used         %d\n", d.nfftUsed);
    std::printf("tail residual      %.1f dB\n", d.tailResidualDb);
    std::printf("truncated energy   %.1f dB\n", d.truncatedEnergyDb);
    std::printf("applied gain       %.6g\n", d.appliedGain);
    std::printf("generate time      %.2f ms\n", d.generateMs);
    for (const auto& st : d.stageMs) std::printf("  %-26s %10.2f ms\n", st.stage.c_str(), st.ms);
    std::printf("cavity modes      ");
    for (const auto& m : d.lowestCavityModes) std::printf(" (%d,%d,%d) %.0f Hz;", m.nx, m.ny, m.nz, m.frequency);
    std::printf("\ncone modes        ");
    for (std::size_t i = 0; i < d.coneModesHz.size() && i < 12; ++i) std::printf(" %.0f", d.coneModesHz[i]);
    std::printf(" Hz\n");
    for (const auto& w : d.warnings) std::printf("warning: %s\n", w.c_str());
}

double percentile(std::vector<double> v, double p) {
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    const auto idx = static_cast<std::size_t>(std::clamp(p * static_cast<double>(v.size() - 1), 0.0,
                                                         static_cast<double>(v.size() - 1)));
    return v[idx];
}

} // namespace

int main(int argc, char** argv) {
    CLI::App app{"cabgen — physics-based guitar cabinet IR generator"};
    app.require_subcommand(1);

    Common rc;
    std::string out, format = "s24";
    auto* render = app.add_subcommand("render", "render an IR to a WAV file");
    render->add_option("config", rc.config, "cabinet JSON")->required()->check(CLI::ExistingFile);
    render->add_option("-o,--output", out, "output WAV")->required();
    render->add_option("--rate", rc.rate, "sample rate, Hz")->check(CLI::Range(22050.0, 192000.0));
    render->add_option("--length", rc.length, "IR length, samples")->check(CLI::Range(1024, 8192));
    render->add_option("--format", format, "f32 | s24 | s16")->check(CLI::IsMember({"f32", "s24", "s16"}));
    render->add_flag("--no-trim", rc.noTrim, "keep the full propagation delay");
    render->add_option("--norm", rc.norm, "none | peak | loudness")->check(CLI::IsMember({"none", "peak", "loudness"}));

    Common ic;
    std::string csv;
    auto* info = app.add_subcommand("info", "print model diagnostics");
    info->add_option("config", ic.config, "cabinet JSON (omit for the default config)")->check(CLI::ExistingFile);
    info->add_option("--rate", ic.rate, "sample rate, Hz");
    info->add_option("--length", ic.length, "IR length, samples");
    info->add_option("--csv", csv, "write frequency, |H| dB, phase, |Z|, arg Z to this CSV");

    Common bc;
    int runs = 100;
    auto* bench = app.add_subcommand("bench", "regeneration time per cache layer");
    bench->add_option("config", bc.config, "cabinet JSON (omit for the default config)")->check(CLI::ExistingFile);
    bench->add_option("--runs", runs, "runs per layer")->check(CLI::Range(1, 10000));
    bench->add_option("--rate", bc.rate, "sample rate, Hz");
    bench->add_option("--length", bc.length, "IR length, samples");

    std::string defOut;
    auto* def = app.add_subcommand("default", "write the default configuration JSON");
    def->add_option("-o,--output", defOut, "output JSON")->required();

    // Breakup fit (MODEL §3.5): adjusts the ShellFE material parameters of a speaker preset to a measured curve.
    std::string fitSpeaker, fitCurve, fitBaffle, fitOut, fitSource;
    double fitDistance = 1.0, fitVolts = 2.83, fitAnchorHz = 200.0;
    bool fitModalTable = false;
    int fitStarts = 3, fitIterations = 40;
    auto* fitCmd = app.add_subcommand("fit-breakup", "fit breakup material parameters to a digitized on-axis curve (MODEL 3.5)");
    fitCmd->add_option("--speaker", fitSpeaker, "speaker preset JSON (presets/speakers format)")
        ->required()->check(CLI::ExistingFile);
    fitCmd->add_option("--curve", fitCurve, "on-axis curve CSV: frequency_Hz, level_dB_SPL")
        ->required()->check(CLI::ExistingFile);
    fitCmd->add_option("--baffle", fitBaffle, "iec | infinite")->required()->check(CLI::IsMember({"iec", "infinite"}));
    fitCmd->add_option("--distance", fitDistance, "on-axis distance from the baffle front plane, m")
        ->check(CLI::PositiveNumber);
    fitCmd->add_option("--volts", fitVolts, "drive voltage, V")->check(CLI::PositiveNumber);
    fitCmd->add_option("-o,--output", fitOut, "output speaker preset JSON")->required();
    fitCmd->add_flag("--emit-modal-table", fitModalTable, "also write the fitted breakup modes in the MODEL 3.3 form");
    fitCmd->add_option("--source", fitSource, "provenance: datasheet name or URL");
    fitCmd->add_option("--starts", fitStarts, "deterministic starts")->check(CLI::Range(1, 16));
    fitCmd->add_option("--max-iterations", fitIterations, "Levenberg-Marquardt iterations per start")
        ->check(CLI::Range(1, 1000));
    fitCmd->add_option("--anchor-spacing", fitAnchorHz, "waveguide anchor spacing, Hz (MODEL 4.2)")
        ->check(CLI::Range(20.0, 1000.0));

    CLI11_PARSE(app, argc, argv);

    try {
        if (*render) {
            bw::IrEngine eng;
            const auto cfg = loadWithOverrides(rc);
            const auto r = eng.generate(cfg, bw::RenderSpec{rc.rate, rc.length});
            const auto fmt = format == "f32" ? bw::io::WavFormat::Float32
                           : format == "s16" ? bw::io::WavFormat::Pcm16 : bw::io::WavFormat::Pcm24;
            bw::io::writeWav(out, r.ir, rc.rate, fmt);
            std::printf("wrote %s (%d samples @ %.0f Hz, %.2f ms)\n", out.c_str(), rc.length, rc.rate, r.diag.generateMs);
            for (const auto& w : r.diag.warnings) std::printf("warning: %s\n", w.c_str());
        } else if (*info) {
            bw::IrEngine eng;
            const auto r = eng.generate(loadWithOverrides(ic), bw::RenderSpec{ic.rate, ic.length});
            printDiagnostics(r);
            if (!csv.empty()) {
                std::ofstream f(csv);
                f << "frequency_hz,magnitude_db,phase_rad,impedance_ohm,impedance_phase_rad\n";
                for (std::size_t i = 0; i < r.diag.response.size(); ++i) {
                    const auto& a = r.diag.response[i];
                    const auto& z = r.diag.impedance[i];
                    f << a.frequency << ',' << a.magnitudeDb << ',' << a.phaseRad << ',' << z.magnitudeDb << ','
                      << z.phaseRad << '\n';
                }
            }
        } else if (*bench) {
            const auto base = loadWithOverrides(bc);
            const bw::RenderSpec spec{bc.rate, bc.length};
            // Each scenario perturbs a field read by exactly one cache layer (MODEL §12.1), with a new value on
            // every run, so every run is a real regeneration of that layer and the ones below it (some layers keep
            // several entries, e.g. the interior-mic anchors, so revisiting a value would be a cache hit).
            struct Scenario {
                const char* name;
                std::function<void(bw::CabinetConfig&, int)> edit;
            };
            const std::vector<Scenario> scen = {
                {"L4 amp R_s", [](bw::CabinetConfig& c, int i) { c.amp.outputResistance = 0.1 + 0.01 * i; }},
                {"L3 mic distance", [](bw::CabinetConfig& c, int i) { c.mic.distance = 0.02 + 0.0005 * i; }},
                {"L2 cabinet width", [](bw::CabinetConfig& c, int i) { c.cabinet.width += 0.001 * i; }},
                {"L1 cutout radius", [](bw::CabinetConfig& c, int i) { c.mounting.cutoutRadius += 0.0005 * i; }},
                {"L0 cone thickness", [](bw::CabinetConfig& c, int i) { c.speaker.cone.thickness *= 1.0 + 0.01 * i; }},
            };
            bw::IrEngine eng;
            (void)eng.generate(base, spec);  // warm caches
            std::printf("%-20s %10s %10s %10s\n", "layer", "median ms", "p95 ms", "max ms");
            for (const auto& s : scen) {
                std::vector<double> t;
                const int n = (std::string(s.name).rfind("L0", 0) == 0 || std::string(s.name).rfind("L1", 0) == 0)
                                  ? std::max(1, runs / 10) : runs;
                for (int i = 0; i < n; ++i) {
                    auto c = base;
                    s.edit(c, i + 1);
                    const auto t0 = std::chrono::steady_clock::now();
                    (void)eng.generate(c, spec);
                    t.push_back(std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count());
                }
                std::printf("%-20s %10.2f %10.2f %10.2f\n", s.name, percentile(t, 0.5), percentile(t, 0.95),
                            percentile(t, 1.0));
            }
        } else if (*fitCmd) {
            bw::fit::Condition cond;
            cond.baffle = fitBaffle == "iec" ? bw::fit::Baffle::IEC : bw::fit::Baffle::Infinite;
            cond.distance = fitDistance;
            cond.volts = fitVolts;
            bw::fit::FitOptions fo;
            fo.starts = fitStarts;
            fo.maxIterations = fitIterations;
            fo.waveguide.anchorSpacingHz = fitAnchorHz;
            fo.emitModalTable = fitModalTable;
            fo.source = fitSource;
            fo.progress = [](const std::string& line) { std::fprintf(stderr, "%s\n", line.c_str()); };
            const bw::SpeakerPreset start = bw::fit::readSpeakerJson(fitSpeaker);
            const bw::fit::Measurement meas = bw::fit::readMeasurementCsv(fitCurve);
            const bw::fit::FitResult result = bw::fit::fitBreakup(start, meas, cond, fo);
            bw::fit::writeSpeakerJson(result.preset, fitOut);
            std::printf("%s", bw::fit::formatReport(result, cond, fo).c_str());
            std::printf("wrote %s\n", fitOut.c_str());
        } else if (*def) {
            bw::saveConfigFile(bw::presets::defaultConfig(), defOut);
            std::printf("wrote %s\n", defOut.c_str());
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "cabgen: %s\n", e.what());
        return 1;
    }
    return 0;
}
