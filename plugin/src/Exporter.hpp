#pragma once
// Exporter.hpp: background export of one IR to a WAV file (PARAMS.md §4, exportIr). The export runs on its own thread with
// its own generator, so audio keeps playing while the engine works. One export runs at a time.
#include <atomic>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <thread>

#include "boxwright/io/wav.hpp"
#include "IrGenerator.hpp"
#include "ParamMapper.hpp"

namespace bw::plugin {

struct ExportResult {
    bool ok = false;
    std::string path;
    std::string error;
};

// Runs on the export thread. It must not start another export.
using ExportDone = std::function<void(const ExportResult&)>;

// "wav24" is 24-bit PCM and "wav32f" is 32-bit float (PARAMS.md §4). Any other name is nullopt.
std::optional<bw::io::WavFormat> parseExportFormat(const std::string& name);

class Exporter {
public:
    explicit Exporter(std::unique_ptr<IrGenerator> generator);
    ~Exporter();
    Exporter(const Exporter&) = delete;
    Exporter& operator=(const Exporter&) = delete;

    // Starts the export and returns true. Returns false, starting nothing, while an export is running.
    bool start(RenderRequest request, std::string path, bw::io::WavFormat format, ExportDone done);

    bool busy() const noexcept { return busy_.load(); }

private:
    void run(const RenderRequest& request, const std::string& path, bw::io::WavFormat format, const ExportDone& done);

    std::unique_ptr<IrGenerator> generator_;
    std::atomic<bool> busy_{false};
    std::atomic<bool> cancel_{false};  // set by the destructor: a running export stops at the engine's next stage
    std::thread thread_;
};

}  // namespace bw::plugin
