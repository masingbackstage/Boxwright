// MODEL §16 test 7 (partial): the synth target sees spectra, delays and scalar options only. Its
// sources and headers must not include geometry, configuration, physics or solver headers. CMake
// layering enforces this at link time; this test catches it at the source level.
#include <catch2/catch_test_macros.hpp>

#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace fs = std::filesystem;

namespace {

constexpr const char* kForbiddenIncludes[] = {
    "boxwright/config",    "boxwright/cavity", "boxwright/waveguide", "boxwright/structure", "boxwright/driver",
    "boxwright/radiation", "boxwright/mic",    "boxwright/physics",   "boxwright/solve",     "boxwright/engine.hpp",
};

} // namespace

TEST_CASE("synth sources and headers include no geometry, config or physics headers", "[synth][validation][test7]") {
    const fs::path root = BW_SOURCE_DIR;
    const std::vector<fs::path> dirs{root / "core" / "src" / "synth",
                                     root / "core" / "include" / "boxwright" / "synth"};

    std::size_t filesScanned = 0;
    for (const fs::path& dir : dirs) {
        REQUIRE(fs::is_directory(dir));
        for (const fs::directory_entry& entry : fs::directory_iterator(dir)) {
            if (!entry.is_regular_file()) continue;
            const fs::path ext = entry.path().extension();
            if (ext != ".cpp" && ext != ".hpp") continue;
            ++filesScanned;

            std::ifstream in(entry.path());
            REQUIRE(in.is_open());
            std::string line;
            std::size_t lineNo = 0;
            while (std::getline(in, line)) {
                ++lineNo;
                if (line.find("#include") == std::string::npos) continue;
                for (const char* banned : kForbiddenIncludes) {
                    INFO(entry.path().string() << ":" << lineNo << ": " << line);
                    CHECK(line.find(banned) == std::string::npos);
                }
            }
        }
    }
    // The scan must actually reach synth.cpp and synth.hpp, or the check proves nothing.
    CHECK(filesScanned >= 2);
}
