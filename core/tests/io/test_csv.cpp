// Tests for bw::io::readCsv (ARCHITECTURE.md §1 io/ layer). Each case writes its own text file, because
// test cases can run in parallel under ctest.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "boxwright/io/wav.hpp"

using namespace bw;
using Catch::Matchers::WithinAbs;
namespace fs = std::filesystem;

namespace {

class TempCsv {
public:
    explicit TempCsv(const std::string& stem)
        : path_((fs::temp_directory_path() / ("boxwright_test_" + stem + ".csv")).string()) {}
    ~TempCsv() {
        std::error_code ec;
        fs::remove(path_, ec);
    }
    void write(const std::string& text) const {
        std::ofstream f(path_, std::ios::binary | std::ios::trunc);
        REQUIRE(f.is_open());
        f << text;
        REQUIRE(f.good());
    }
    const std::string& path() const { return path_; }

private:
    std::string path_;
};

} // namespace

TEST_CASE("CSV: comma, semicolon, tab and space separators parse identically", "[io]") {
    const std::vector<std::vector<double>> expected{{20.0, 1.5}, {1000.0, -0.25}, {20000.0, 3.0e-2}};
    const TempCsv comma("csv_comma");
    comma.write("20,1.5\n1000,-0.25\n20000,3.0e-2\n");
    const TempCsv semi("csv_semi");
    semi.write("20;1.5\n1000;-0.25\n20000;3.0e-2\n");
    const TempCsv tab("csv_tab");
    tab.write("20\t1.5\n1000\t-0.25\n20000\t3.0e-2\n");
    const TempCsv space("csv_space");
    space.write("20 1.5\n1000   -0.25\n20000  3.0e-2\n");
    const TempCsv mixed("csv_mixed");
    mixed.write("20 , 1.5\n1000 ; -0.25 \n20000,\t3.0e-2\n");

    for (const TempCsv* f : {&comma, &semi, &tab, &space, &mixed}) {
        INFO(f->path());
        const auto rows = io::readCsv(f->path());
        REQUIRE(rows.size() == expected.size());
        for (std::size_t r = 0; r < rows.size(); ++r) {
            REQUIRE(rows[r].size() == 2);
            CHECK_THAT(rows[r][0], WithinAbs(expected[r][0], 0.0));
            CHECK_THAT(rows[r][1], WithinAbs(expected[r][1], 0.0));
        }
    }
}

TEST_CASE("CSV: a non-numeric first line is a header and is skipped", "[io]") {
    const TempCsv f("csv_header");
    f.write("frequency_hz,magnitude_db\n100,-3.5\n200,-1.25\n");
    const auto rows = io::readCsv(f.path());
    REQUIRE(rows.size() == 2);
    CHECK(rows[0][0] == 100.0);
    CHECK(rows[1][1] == -1.25);
}

TEST_CASE("CSV: '#' comments, blank lines and whitespace-only lines are ignored", "[io]") {
    const TempCsv f("csv_comments");
    f.write("# measured response, 2026-01-02\n"
            "\n"
            "freq;mag  # header row, skipped\n"
            "   \t  \n"
            "50;0.5   # first point\n"
            "# interior comment\n"
            "60;0.6\n"
            "\n");
    const auto rows = io::readCsv(f.path());
    REQUIRE(rows.size() == 2);
    CHECK(rows[0][0] == 50.0);
    CHECK(rows[0][1] == 0.5);
    CHECK(rows[1][0] == 60.0);
    CHECK(rows[1][1] == 0.6);
}

TEST_CASE("CSV: CRLF line endings and a UTF-8 byte-order mark are accepted", "[io]") {
    const TempCsv f("csv_crlf_bom");
    f.write("\xEF\xBB\xBF" "f,m\r\n1,2\r\n3,4\r\n");
    const auto rows = io::readCsv(f.path());
    REQUIRE(rows.size() == 2);
    CHECK(rows[0][0] == 1.0);
    CHECK(rows[1][1] == 4.0);
}

TEST_CASE("CSV: signs, exponents and the decimal point '.' are parsed in the C locale", "[io]") {
    const TempCsv f("csv_numbers");
    f.write("+1.5e3,-2.5E-2\n.5,5.\n-0,+7\n");
    const auto rows = io::readCsv(f.path());
    REQUIRE(rows.size() == 3);
    CHECK(rows[0][0] == 1500.0);
    CHECK(rows[0][1] == -0.025);
    CHECK(rows[1][0] == 0.5);
    CHECK(rows[1][1] == 5.0);
    CHECK(rows[2][1] == 7.0);
}

TEST_CASE("CSV: a trailing separator is ignored, a doubled separator is an error", "[io]") {
    const TempCsv trailing("csv_trailing");
    trailing.write("1;2;\n3;4;\n");
    const auto rows = io::readCsv(trailing.path());
    REQUIRE(rows.size() == 2);
    CHECK(rows[1][1] == 4.0);

    const TempCsv doubled("csv_doubled");
    doubled.write("1;2\n3;;4\n");
    CHECK_THROWS_AS(io::readCsv(doubled.path()), std::runtime_error);
}

TEST_CASE("CSV: non-numeric content after the first data line is an error", "[io]") {
    const TempCsv f("csv_bad_row");
    f.write("1,2\n3,oops\n5,6\n");
    CHECK_THROWS_AS(io::readCsv(f.path()), std::runtime_error);
}

TEST_CASE("CSV: a row with a different column count is an error", "[io]") {
    const TempCsv f("csv_ragged");
    f.write("1,2,3\n4,5\n");
    CHECK_THROWS_AS(io::readCsv(f.path()), std::runtime_error);
}

TEST_CASE("CSV: an empty or comment-only file gives no rows", "[io]") {
    const TempCsv empty("csv_empty");
    empty.write("");
    CHECK(io::readCsv(empty.path()).empty());

    const TempCsv comments("csv_only_comments");
    comments.write("# nothing here\n\n   \n");
    CHECK(io::readCsv(comments.path()).empty());
}

TEST_CASE("CSV: a missing file is reported as an error", "[io]") {
    CHECK_THROWS_AS(io::readCsv("/nonexistent/boxwright/missing.csv"), std::runtime_error);
}
