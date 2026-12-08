// Exporter.cpp: the export thread. The WAV is written from the IR exactly as the engine returns it; the export does not
// re-normalise or trim, so the file matches what the plugin plays for the same settings.
#include "Exporter.hpp"

#include <exception>
#include <utility>

namespace bw::plugin {
namespace {

std::string joinErrors(const std::vector<std::string>& errors) {
    std::string out;
    for (const auto& error : errors) {
        if (!out.empty()) out += "; ";
        out += error;
    }
    return out;
}

}  // namespace

std::optional<bw::io::WavFormat> parseExportFormat(const std::string& name) {
    if (name == "wav24") return bw::io::WavFormat::Pcm24;
    if (name == "wav32f") return bw::io::WavFormat::Float32;
    return std::nullopt;
}

Exporter::Exporter(std::unique_ptr<IrGenerator> generator) : generator_(std::move(generator)) {
    if (generator_) generator_->setCancelFlag(&cancel_);
}

Exporter::~Exporter() {
    // Closing the plugin must not wait for a whole build: the engine stops at its next stage boundary.
    cancel_.store(true);
    if (thread_.joinable()) thread_.join();
}

bool Exporter::start(RenderRequest request, std::string path, bw::io::WavFormat format, ExportDone done) {
    if (busy_.exchange(true)) return false;
    // run() clears busy_ as its last statement, so the previous thread has finished or is about to return.
    if (thread_.joinable()) thread_.join();
    thread_ = std::thread([this, request = std::move(request), path = std::move(path), format, done = std::move(done)]() {
        run(request, path, format, done);
    });
    return true;
}

void Exporter::run(const RenderRequest& request, const std::string& path, bw::io::WavFormat format, const ExportDone& done) {
    ExportResult result;
    result.path = path;
    try {
        if (!request.valid()) {
            result.error = joinErrors(request.errors);
        } else if (!generator_) {
            result.error = "no IR engine";
        } else {
            const bw::IrResult ir = generator_->generate(request.config, request.spec);
            bw::io::writeWav(path, ir.ir, request.spec.sampleRate, format);
            result.ok = true;
        }
    } catch (const bw::GenerationCancelled&) {
        result.ok = false;
        result.error = "the export was cancelled";
    } catch (const std::exception& e) {
        result.ok = false;
        result.error = e.what();
    } catch (...) {
        result.ok = false;
        result.error = "the export failed";
    }
    if (done) done(result);
    busy_.store(false);
}

}  // namespace bw::plugin
