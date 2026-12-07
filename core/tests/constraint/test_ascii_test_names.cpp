// Every Catch2 test name and tag in core/tests and dsp/tests must be pure ASCII (AGENTS.md): ctest passes the
// names as filters on the command line, and on Windows non-ASCII characters are mangled so the test silently
// matches nothing and is reported as failed.
#include <catch2/catch_test_macros.hpp>

#include <filesystem>
#include <fstream>
#include <regex>
#include <sstream>
#include <string>

namespace fs = std::filesystem;

TEST_CASE("test names and tags are pure ASCII", "[constraint]") {
    const fs::path root = BW_SOURCE_DIR;
    const std::regex testCase(R"((TEST_CASE|SECTION|TEMPLATE_TEST_CASE)\s*\(\s*"([^"]*)\"(\s*,\s*"([^"]*)\")?)");
    std::size_t names = 0;
    for (const fs::path& dir : {root / "core" / "tests", root / "dsp" / "tests"}) {
        if (!fs::is_directory(dir)) continue;
        for (const fs::directory_entry& e : fs::recursive_directory_iterator(dir)) {
            if (!e.is_regular_file() || e.path().extension() != ".cpp") continue;
            std::ifstream in(e.path(), std::ios::binary);
            std::stringstream ss;
            ss << in.rdbuf();
            const std::string text = ss.str();
            for (std::sregex_iterator it(text.begin(), text.end(), testCase), end; it != end; ++it) {
                ++names;
                const std::string s = (*it)[2].str() + (*it)[4].str();
                bool ascii = true;
                for (const char ch : s) ascii = ascii && static_cast<unsigned char>(ch) < 0x80;
                INFO(e.path().string() << ": " << s);
                CHECK(ascii);
            }
        }
    }
    CHECK(names > 50);  // the scan must actually see the test sources
}
