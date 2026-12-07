// Tests for bw::io WAV encoding and decoding (ARCHITECTURE.md §1 io/ layer, §4.6 export format).
// Round trips go through real files. Malformed and extensible headers are built byte by byte in the test.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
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

// A scratch file that is removed when the test leaves scope, even if a REQUIRE aborts it.
class TempFile {
public:
    explicit TempFile(const std::string& stem)
        : path_((fs::temp_directory_path() / ("boxwright_test_" + stem + ".wav")).string()) {}
    ~TempFile() {
        std::error_code ec;
        fs::remove(path_, ec);
    }
    const std::string& path() const { return path_; }

private:
    std::string path_;
};

void writeBytes(const std::string& path, const std::vector<unsigned char>& bytes) {
    std::ofstream f(path, std::ios::binary | std::ios::trunc);
    REQUIRE(f.is_open());
    f.write(reinterpret_cast<const char*>(bytes.data()), static_cast<std::streamsize>(bytes.size()));
    REQUIRE(f.good());
}

// Little-endian append, written byte by byte like the code under test.
void putLE(std::vector<unsigned char>& b, std::uint64_t v, int nbytes) {
    for (int i = 0; i < nbytes; ++i) b.push_back(static_cast<unsigned char>((v >> (8 * i)) & 0xFFu));
}
void putTag(std::vector<unsigned char>& b, const char* tag) {
    for (int i = 0; i < 4; ++i) b.push_back(static_cast<unsigned char>(tag[i]));
}
void addChunk(std::vector<unsigned char>& b, const char* tag, const std::vector<unsigned char>& body) {
    putTag(b, tag);
    putLE(b, body.size(), 4);
    b.insert(b.end(), body.begin(), body.end());
    if (body.size() % 2 != 0) b.push_back(0);  // RIFF word alignment
}
std::vector<unsigned char> makeRiff(const std::vector<unsigned char>& chunks) {
    std::vector<unsigned char> out;
    putTag(out, "RIFF");
    putLE(out, 4 + chunks.size(), 4);
    putTag(out, "WAVE");
    out.insert(out.end(), chunks.begin(), chunks.end());
    return out;
}

// 16-byte WAVEFORMAT body.
std::vector<unsigned char> plainFmt(std::uint16_t tag, std::uint16_t channels, std::uint32_t rate, std::uint16_t bits) {
    std::vector<unsigned char> b;
    const std::uint32_t blockAlign = channels * (bits / 8u);
    putLE(b, tag, 2);
    putLE(b, channels, 2);
    putLE(b, rate, 4);
    putLE(b, rate * blockAlign, 4);
    putLE(b, blockAlign, 2);
    putLE(b, bits, 2);
    return b;
}

// 40-byte WAVE_FORMAT_EXTENSIBLE body. The SubFormat GUID starts with the real format code.
std::vector<unsigned char> extensibleFmt(std::uint16_t channels, std::uint32_t rate, std::uint16_t container,
                                         std::uint16_t validBits, std::uint16_t subFormat) {
    std::vector<unsigned char> b = plainFmt(0xFFFE, channels, rate, container);
    putLE(b, 22, 2);         // cbSize
    putLE(b, validBits, 2);  // wValidBitsPerSample
    putLE(b, 0x4u, 4);       // dwChannelMask (front left)
    putLE(b, subFormat, 2);  // GUID Data1 low word carries the format code
    const unsigned char guidTail[14] = {0x00, 0x00, 0x00, 0x00, 0x10, 0x00, 0x80,
                                        0x00, 0x00, 0xAA, 0x00, 0x38, 0x9B, 0x71};
    b.insert(b.end(), guidTail, guidTail + 14);
    return b;
}

std::uint16_t u16(const std::vector<unsigned char>& b, std::size_t off) {
    return static_cast<std::uint16_t>(b[off] | (b[off + 1] << 8));
}
std::uint32_t u32(const std::vector<unsigned char>& b, std::size_t off) {
    return static_cast<std::uint32_t>(b[off]) | (static_cast<std::uint32_t>(b[off + 1]) << 8) |
           (static_cast<std::uint32_t>(b[off + 2]) << 16) | (static_cast<std::uint32_t>(b[off + 3]) << 24);
}

std::vector<float> testSignal() {
    std::vector<float> x;
    for (int i = 0; i < 1000; ++i) x.push_back(static_cast<float>(0.9 * std::sin(0.0628 * i) * std::exp(-0.002 * i)));
    x.push_back(1.0f);
    x.push_back(-1.0f);
    x.push_back(0.5f);
    x.push_back(-0.5f);
    x.push_back(0.0f);
    return x;
}

} // namespace

TEST_CASE("PCM16 round trip is within one LSB", "[io]") {
    const TempFile tmp("pcm16_roundtrip");
    const std::vector<float> x = testSignal();
    io::writeWav(tmp.path(), x, 48000.0, io::WavFormat::Pcm16);
    const io::WavData d = io::readWav(tmp.path());
    REQUIRE(d.sampleRate == 48000.0);
    REQUIRE(d.channels == 1);
    REQUIRE(d.samples.size() == x.size());
    for (std::size_t i = 0; i < x.size(); ++i) REQUIRE_THAT(d.samples[i], WithinAbs(x[i], 1.0 / 32767.0));
}

TEST_CASE("PCM24 round trip is within one LSB", "[io]") {
    const TempFile tmp("pcm24_roundtrip");
    const std::vector<float> x = testSignal();
    io::writeWav(tmp.path(), x, 96000.0, io::WavFormat::Pcm24);
    const io::WavData d = io::readWav(tmp.path());
    REQUIRE(d.sampleRate == 96000.0);
    REQUIRE(d.samples.size() == x.size());
    for (std::size_t i = 0; i < x.size(); ++i) REQUIRE_THAT(d.samples[i], WithinAbs(x[i], 1.0 / 8388607.0));
}

TEST_CASE("Float32 round trip is exact, including values above full scale", "[io]") {
    const TempFile tmp("float32_roundtrip");
    std::vector<float> x = testSignal();
    x.push_back(1.5f);   // float output is not clamped
    x.push_back(-2.25f);
    io::writeWav(tmp.path(), x, 44100.0, io::WavFormat::Float32);
    const io::WavData d = io::readWav(tmp.path());
    REQUIRE(d.sampleRate == 44100.0);
    REQUIRE(d.samples.size() == x.size());
    for (std::size_t i = 0; i < x.size(); ++i) REQUIRE(d.samples[i] == x[i]);
}

TEST_CASE("PCM output clamps to the unit range", "[io]") {
    const TempFile tmp("pcm_clamp");
    const std::vector<float> x{1.5f, -3.0f, 1.0f, -1.0f};
    io::writeWav(tmp.path(), x, 48000.0, io::WavFormat::Pcm16);
    const io::WavData d = io::readWav(tmp.path());
    REQUIRE(d.samples.size() == 4);
    CHECK(d.samples[0] == 1.0f);
    CHECK(d.samples[1] == -1.0f);
    CHECK(d.samples[2] == 1.0f);
    CHECK(d.samples[3] == -1.0f);
}

TEST_CASE("PCM16 rounds halves away from zero and stores little-endian", "[io]") {
    // 0.5·32767 = 16383.5 → 16384 = 0x4000; −16383.5 → −16384 = 0xC000.
    const auto pos = io::encodeWav({0.5f}, 48000.0, io::WavFormat::Pcm16);
    REQUIRE(pos.size() == 46);
    CHECK(pos[44] == 0x00);
    CHECK(pos[45] == 0x40);
    const auto neg = io::encodeWav({-0.5f}, 48000.0, io::WavFormat::Pcm16);
    CHECK(neg[44] == 0x00);
    CHECK(neg[45] == 0xC0);
}

TEST_CASE("PCM24 rounds halves away from zero and stores three little-endian bytes", "[io]") {
    // 0.5·8388607 = 4194303.5 → 4194304 = 0x400000; −1 → −8388607 = 0x800001.
    const auto half = io::encodeWav({0.5f}, 48000.0, io::WavFormat::Pcm24);
    REQUIRE(half.size() == 48);  // one 3-byte sample is odd, so a pad byte follows
    CHECK(half[44] == 0x00);
    CHECK(half[45] == 0x00);
    CHECK(half[46] == 0x40);
    const auto minusOne = io::encodeWav({-1.0f}, 48000.0, io::WavFormat::Pcm24);
    CHECK(minusOne[44] == 0x01);
    CHECK(minusOne[45] == 0x00);
    CHECK(minusOne[46] == 0x80);
}

TEST_CASE("PCM16 header fields: RIFF, fmt, data, rounded integer rate", "[io]") {
    const auto b = io::encodeWav({0.0f, 0.25f, -0.25f}, 44100.4, io::WavFormat::Pcm16);
    REQUIRE(b.size() == 50);  // 44 bytes of header plus 6 bytes of samples
    CHECK(std::memcmp(b.data(), "RIFF", 4) == 0);
    CHECK(u32(b, 4) == 42);
    CHECK(std::memcmp(b.data() + 8, "WAVE", 4) == 0);
    CHECK(std::memcmp(b.data() + 12, "fmt ", 4) == 0);
    CHECK(u32(b, 16) == 16);
    CHECK(u16(b, 20) == 1);      // PCM
    CHECK(u16(b, 22) == 1);      // mono
    CHECK(u32(b, 24) == 44100);  // 44100.4 rounds to 44100
    CHECK(u32(b, 28) == 88200);  // byte rate
    CHECK(u16(b, 32) == 2);      // block align
    CHECK(u16(b, 34) == 16);     // bits
    CHECK(std::memcmp(b.data() + 36, "data", 4) == 0);
    CHECK(u32(b, 40) == 6);
}

TEST_CASE("Float32 writes format 3 with a fact chunk", "[io]") {
    const auto b = io::encodeWav({1.0f, 2.0f, 3.0f}, 48000.0, io::WavFormat::Float32);
    REQUIRE(b.size() == 70);
    CHECK(u32(b, 4) == 62);
    CHECK(u32(b, 16) == 18);  // fmt chunk carries cbSize for non-PCM formats
    CHECK(u16(b, 20) == 3);   // IEEE float
    CHECK(u16(b, 34) == 32);
    CHECK(u16(b, 36) == 0);   // cbSize
    CHECK(std::memcmp(b.data() + 38, "fact", 4) == 0);
    CHECK(u32(b, 42) == 4);
    CHECK(u32(b, 46) == 3);   // frame count
    CHECK(std::memcmp(b.data() + 50, "data", 4) == 0);
    CHECK(u32(b, 54) == 12);
}

TEST_CASE("odd PCM24 data is padded to a word boundary", "[io]") {
    const auto one = io::encodeWav({0.1f}, 48000.0, io::WavFormat::Pcm24);
    CHECK(one.size() == 48);  // 12 + 24 + 8 + 3 data + 1 pad
    CHECK(u32(one, 4) == 40);
    CHECK(u32(one, 40) == 3);  // the chunk size excludes the pad byte

    const auto two = io::encodeWav({0.1f, 0.2f}, 48000.0, io::WavFormat::Pcm24);
    CHECK(two.size() == 50);
    CHECK(u32(two, 4) == 42);
}

TEST_CASE("empty input produces a valid empty file", "[io]") {
    const TempFile tmp("empty");
    io::writeWav(tmp.path(), {}, 48000.0, io::WavFormat::Pcm16);
    const io::WavData d = io::readWav(tmp.path());
    CHECK(d.samples.empty());
    CHECK(d.sampleRate == 48000.0);
}

TEST_CASE("extensible PCM24 in a 32-bit container reads with the correct scale", "[io]") {
    // Left-justified 24 valid bits in a 32-bit container, plus an odd-sized LIST chunk and a fact chunk
    // that the reader must skip.
    std::vector<unsigned char> chunks;
    addChunk(chunks, "fmt ", extensibleFmt(1, 96000, 32, 24, 1));
    addChunk(chunks, "LIST", {'I', 'N', 'F', 'O', 'x'});  // 5 bytes, padded to 6
    addChunk(chunks, "fact", {3, 0, 0, 0});
    std::vector<unsigned char> data;
    const std::int32_t values[] = {1 << 30, -(1 << 29), 0, 2147483647};  // 0.5, −0.25, 0, ~1
    for (std::int32_t v : values) putLE(data, static_cast<std::uint32_t>(v), 4);
    addChunk(chunks, "data", data);
    const TempFile tmp("extensible_pcm");
    writeBytes(tmp.path(), makeRiff(chunks));

    const io::WavData d = io::readWav(tmp.path());
    REQUIRE(d.sampleRate == 96000.0);
    REQUIRE(d.samples.size() == 4);
    CHECK_THAT(d.samples[0], WithinAbs(0.5, 1e-7));
    CHECK_THAT(d.samples[1], WithinAbs(-0.25, 1e-7));
    CHECK(d.samples[2] == 0.0f);
    CHECK_THAT(d.samples[3], WithinAbs(1.0, 1e-7));
}

TEST_CASE("extensible IEEE float32 is recognized by its SubFormat", "[io]") {
    std::vector<unsigned char> chunks;
    addChunk(chunks, "fmt ", extensibleFmt(1, 48000, 32, 32, 3));
    std::vector<unsigned char> data;
    for (float v : {0.75f, -0.125f}) putLE(data, std::bit_cast<std::uint32_t>(v), 4);
    addChunk(chunks, "data", data);
    const TempFile tmp("extensible_float");
    writeBytes(tmp.path(), makeRiff(chunks));
    const io::WavData d = io::readWav(tmp.path());
    REQUIRE(d.samples.size() == 2);
    CHECK(d.samples[0] == 0.75f);
    CHECK(d.samples[1] == -0.125f);
}

TEST_CASE("float64 and 16-bit PCM are read and clamped correctly", "[io]") {
    std::vector<unsigned char> chunks;
    addChunk(chunks, "fmt ", plainFmt(3, 1, 48000, 64));
    std::vector<unsigned char> data;
    for (double v : {0.1234567890123, -2.5}) putLE(data, std::bit_cast<std::uint64_t>(v), 8);
    addChunk(chunks, "data", data);
    const TempFile tmp("float64");
    writeBytes(tmp.path(), makeRiff(chunks));
    const io::WavData d = io::readWav(tmp.path());
    REQUIRE(d.samples.size() == 2);
    CHECK(d.samples[0] == static_cast<float>(0.1234567890123));
    CHECK(d.samples[1] == -2.5f);  // float64 is not clamped

    std::vector<unsigned char> chunks16;
    addChunk(chunks16, "fmt ", plainFmt(1, 1, 48000, 16));
    std::vector<unsigned char> data16;
    putLE(data16, static_cast<std::uint16_t>(static_cast<std::int16_t>(-32768)), 2);  // beyond −1 after scaling
    putLE(data16, static_cast<std::uint16_t>(static_cast<std::int16_t>(16384)), 2);
    addChunk(chunks16, "data", data16);
    const TempFile tmp16("pcm16_extremes");
    writeBytes(tmp16.path(), makeRiff(chunks16));
    const io::WavData d16 = io::readWav(tmp16.path());
    REQUIRE(d16.samples.size() == 2);
    CHECK(d16.samples[0] == -1.0f);  // −32768/32767 is clamped to −1
    CHECK_THAT(d16.samples[1], WithinAbs(16384.0 / 32767.0, 1e-7));
}

TEST_CASE("stereo: channel 0 by default, interleaved with allChannels", "[io]") {
    std::vector<unsigned char> chunks;
    addChunk(chunks, "fmt ", plainFmt(1, 2, 48000, 16));
    std::vector<unsigned char> data;
    // Frames: (L,R) = (0.5, −0.5), (0.25, 0.75), (−1, 1)
    const std::int16_t pcm[] = {16384, -16384, 8192, 24576, -32767, 32767};
    for (std::int16_t v : pcm) putLE(data, static_cast<std::uint16_t>(v), 2);
    addChunk(chunks, "data", data);
    const TempFile tmp("stereo");
    writeBytes(tmp.path(), makeRiff(chunks));

    const io::WavData left = io::readWav(tmp.path());
    CHECK(left.channels == 2);
    REQUIRE(left.samples.size() == 3);
    CHECK_THAT(left.samples[0], WithinAbs(16384.0 / 32767.0, 1e-7));
    CHECK_THAT(left.samples[1], WithinAbs(8192.0 / 32767.0, 1e-7));
    CHECK_THAT(left.samples[2], WithinAbs(-1.0, 1e-7));

    const io::WavData all = io::readWav(tmp.path(), true);
    CHECK(all.channels == 2);
    REQUIRE(all.samples.size() == 6);
    CHECK_THAT(all.samples[1], WithinAbs(-16384.0 / 32767.0, 1e-7));
    CHECK_THAT(all.samples[3], WithinAbs(24576.0 / 32767.0, 1e-7));
    CHECK_THAT(all.samples[5], WithinAbs(1.0, 1e-7));
}

TEST_CASE("a data chunk that overruns the file is read up to the end", "[io]") {
    std::vector<unsigned char> chunks;
    addChunk(chunks, "fmt ", plainFmt(3, 1, 48000, 32));
    std::vector<unsigned char> data;
    for (float v : {0.5f, 0.25f, 0.125f}) putLE(data, std::bit_cast<std::uint32_t>(v), 4);
    addChunk(chunks, "data", data);
    std::vector<unsigned char> file = makeRiff(chunks);
    // Claim 400 bytes of data but provide only the three samples.
    const std::size_t sizeField = file.size() - data.size() - 4;
    file[sizeField] = 0x90;
    file[sizeField + 1] = 0x01;
    const TempFile tmp("overrun");
    writeBytes(tmp.path(), file);
    const io::WavData d = io::readWav(tmp.path());
    REQUIRE(d.samples.size() == 3);
    CHECK(d.samples[2] == 0.125f);
}

TEST_CASE("malformed or unsupported files are rejected with a clear error", "[io]") {
    const TempFile tmp("malformed");

    writeBytes(tmp.path(), {'n', 'o', 't', ' ', 'a', ' ', 'w', 'a', 'v', 'e', ' ', 'f', 'i', 'l', 'e'});
    CHECK_THROWS_AS(io::readWav(tmp.path()), std::runtime_error);

    std::vector<unsigned char> noData;
    addChunk(noData, "fmt ", plainFmt(1, 1, 48000, 16));
    writeBytes(tmp.path(), makeRiff(noData));
    CHECK_THROWS_AS(io::readWav(tmp.path()), std::runtime_error);

    std::vector<unsigned char> pcm8;
    addChunk(pcm8, "fmt ", plainFmt(1, 1, 48000, 8));
    addChunk(pcm8, "data", {0x80, 0x90});
    writeBytes(tmp.path(), makeRiff(pcm8));
    CHECK_THROWS_AS(io::readWav(tmp.path()), std::runtime_error);

    std::vector<unsigned char> mu;
    addChunk(mu, "fmt ", plainFmt(7, 1, 8000, 8));  // µ-law
    addChunk(mu, "data", {0x80});
    writeBytes(tmp.path(), makeRiff(mu));
    CHECK_THROWS_AS(io::readWav(tmp.path()), std::runtime_error);

    CHECK_THROWS_AS(io::readWav("/nonexistent/boxwright/missing.wav"), std::runtime_error);
    CHECK_THROWS_AS(io::encodeWav({0.0f}, 0.0, io::WavFormat::Pcm16), std::invalid_argument);
}
