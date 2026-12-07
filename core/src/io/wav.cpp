// RIFF/WAVE mono writer, robust WAVE reader and numeric CSV reader (ARCHITECTURE.md §1, io/ layer).
// Every multi-byte field is written and read byte by byte, so the bytes do not depend on host
// endianness, struct padding or the C locale.
#include "boxwright/io/wav.hpp"

#include <algorithm>
#include <bit>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>

namespace bw::io {
namespace {

constexpr std::uint16_t kTagPcm = 1;
constexpr std::uint16_t kTagIeeeFloat = 3;
constexpr std::uint16_t kTagExtensible = 0xFFFE;

// Full-scale divisors. The writer multiplies by these and the reader divides by them, so a PCM
// round trip is exact to half an LSB.
constexpr double kScale16 = 32767.0;
constexpr double kScale24 = 8388607.0;
constexpr double kScale32 = 2147483647.0;

// --- byte helpers ----------------------------------------------------------------------------

void put8(std::vector<unsigned char>& out, std::uint32_t v) {
    out.push_back(static_cast<unsigned char>(v & 0xFFu));
}
void put16(std::vector<unsigned char>& out, std::uint32_t v) {
    put8(out, v);
    put8(out, v >> 8);
}
void put32(std::vector<unsigned char>& out, std::uint32_t v) {
    put16(out, v);
    put16(out, v >> 16);
}
void putTag(std::vector<unsigned char>& out, const char* tag) {
    for (int i = 0; i < 4; ++i) out.push_back(static_cast<unsigned char>(tag[i]));
}

std::uint16_t get16(const unsigned char* p) {
    return static_cast<std::uint16_t>(p[0] | (p[1] << 8));
}
std::uint32_t get32(const unsigned char* p) {
    return static_cast<std::uint32_t>(p[0]) | (static_cast<std::uint32_t>(p[1]) << 8) |
           (static_cast<std::uint32_t>(p[2]) << 16) | (static_cast<std::uint32_t>(p[3]) << 24);
}
std::uint64_t get64(const unsigned char* p) {
    return static_cast<std::uint64_t>(get32(p)) | (static_cast<std::uint64_t>(get32(p + 4)) << 32);
}

// NaN becomes silence; everything else is clamped to the PCM range.
double clampUnit(float x) {
    if (std::isnan(x)) return 0.0;
    return std::clamp(static_cast<double>(x), -1.0, 1.0);
}

// --- writer ----------------------------------------------------------------------------------

// Samples are converted with std::round, which rounds halves away from zero.
void encodeSample(std::vector<unsigned char>& out, float x, WavFormat fmt) {
    switch (fmt) {
        case WavFormat::Pcm16: {
            const auto v = static_cast<std::int32_t>(std::round(clampUnit(x) * kScale16));
            put16(out, static_cast<std::uint32_t>(v));  // two's complement, low 16 bits
            break;
        }
        case WavFormat::Pcm24: {
            const auto v = static_cast<std::int32_t>(std::round(clampUnit(x) * kScale24));
            const auto u = static_cast<std::uint32_t>(v) & 0xFFFFFFu;
            put8(out, u);
            put8(out, u >> 8);
            put8(out, u >> 16);
            break;
        }
        case WavFormat::Float32:
            // Stored exactly: no clamping and no rounding for float output.
            put32(out, std::bit_cast<std::uint32_t>(x));
            break;
    }
}

// --- reader ----------------------------------------------------------------------------------

std::vector<unsigned char> readFileBytes(const std::string& path, const char* who) {
    std::ifstream f(path, std::ios::binary | std::ios::ate);
    if (!f) throw std::runtime_error(std::string(who) + ": cannot open '" + path + "'");
    const std::streamoff size = f.tellg();
    if (size < 0) throw std::runtime_error(std::string(who) + ": cannot determine size of '" + path + "'");
    std::vector<unsigned char> bytes(static_cast<std::size_t>(size));
    f.seekg(0, std::ios::beg);
    if (!bytes.empty()) {
        f.read(reinterpret_cast<char*>(bytes.data()), static_cast<std::streamsize>(bytes.size()));
        if (f.gcount() != static_cast<std::streamsize>(bytes.size()))
            throw std::runtime_error(std::string(who) + ": short read on '" + path + "'");
    }
    return bytes;
}

// Decodes one sample of `bits` width at p. PCM is clamped to [-1,1]; float is passed through.
float decodeSample(const unsigned char* p, std::uint16_t tag, unsigned bits) {
    if (tag == kTagIeeeFloat) {
        if (bits == 32) return std::bit_cast<float>(get32(p));
        return static_cast<float>(std::bit_cast<double>(get64(p)));
    }
    double v = 0.0;
    switch (bits) {
        case 16:
            v = static_cast<std::int16_t>(get16(p)) / kScale16;
            break;
        case 24: {
            const std::uint32_t u = static_cast<std::uint32_t>(p[0]) | (static_cast<std::uint32_t>(p[1]) << 8) |
                                    (static_cast<std::uint32_t>(p[2]) << 16);
            // Shift into the top 24 bits of an int32, then arithmetic-shift back to sign-extend.
            const auto s = static_cast<std::int32_t>(u << 8) >> 8;
            v = s / kScale24;
            break;
        }
        default:  // 32
            v = static_cast<std::int32_t>(get32(p)) / kScale32;
            break;
    }
    return static_cast<float>(std::clamp(v, -1.0, 1.0));
}

// --- CSV helpers -----------------------------------------------------------------------------

bool isBlank(char c) { return c == ' ' || c == '\t' || c == '\r' || c == '\f' || c == '\v'; }
bool isFieldSeparator(char c) { return c == ',' || c == ';'; }

// Parses one double with std::from_chars, which ignores the C locale (decimal point is '.' only).
bool parseNumber(std::string_view tok, double& value) {
    if (tok.size() > 1 && tok[0] == '+' && tok[1] != '+' && tok[1] != '-') tok.remove_prefix(1);
    if (tok.empty()) return false;
    const char* last = tok.data() + tok.size();
    const auto res = std::from_chars(tok.data(), last, value);
    return res.ec == std::errc() && res.ptr == last;
}

enum class LineKind { Blank, Numeric, NonNumeric };

// Tokenizes one CSV line. Fields are separated by ',' or ';' and, independently, by runs of
// whitespace. A leading or doubled separator is an empty field and makes the line non-numeric. A
// single trailing separator is ignored, which matches common spreadsheet exports.
LineKind parseCsvLine(std::string_view line, std::vector<double>& row) {
    if (const std::size_t hash = line.find('#'); hash != std::string_view::npos) line = line.substr(0, hash);
    row.clear();
    bool expectValue = true;  // a value (or a field) must come next
    std::size_t i = 0;
    while (i < line.size()) {
        if (isBlank(line[i])) {
            ++i;
            continue;
        }
        if (isFieldSeparator(line[i])) {
            if (expectValue) return LineKind::NonNumeric;  // empty field
            expectValue = true;
            ++i;
            continue;
        }
        std::size_t j = i;
        while (j < line.size() && !isBlank(line[j]) && !isFieldSeparator(line[j])) ++j;
        double v = 0.0;
        if (!parseNumber(line.substr(i, j - i), v)) return LineKind::NonNumeric;
        row.push_back(v);
        expectValue = false;
        i = j;
    }
    if (row.empty()) return LineKind::Blank;
    return LineKind::Numeric;
}

} // namespace

// --- public API ------------------------------------------------------------------------------

std::vector<unsigned char> encodeWav(const std::vector<float>& samples, double sampleRate, WavFormat fmt) {
    if (!(sampleRate >= 1.0) || sampleRate > 4294967295.0)
        throw std::invalid_argument("encodeWav: sample rate must be between 1 and 2^32-1 Hz");
    const auto rate = static_cast<std::uint32_t>(std::llround(sampleRate));

    const bool isFloat = fmt == WavFormat::Float32;
    const std::uint16_t bits = fmt == WavFormat::Pcm16 ? 16 : (fmt == WavFormat::Pcm24 ? 24 : 32);
    const std::uint32_t bytesPerSample = bits / 8;

    constexpr std::uint64_t kMaxRiff = std::numeric_limits<std::uint32_t>::max() - 128u;
    if (static_cast<std::uint64_t>(samples.size()) * bytesPerSample > kMaxRiff)
        throw std::invalid_argument("encodeWav: too many samples for one RIFF file");
    const auto dataBytes = static_cast<std::uint32_t>(samples.size() * bytesPerSample);
    const std::uint32_t fmtBytes = isFloat ? 18u : 16u;  // WAVE_FORMAT_IEEE_FLOAT carries a cbSize field
    const std::uint32_t factBytes = isFloat ? 12u : 0u;  // 'fact' chunk: 8-byte header plus frame count
    const std::uint32_t pad = dataBytes & 1u;            // RIFF chunks are word aligned
    const std::uint32_t riffSize = 4u + (8u + fmtBytes) + factBytes + (8u + dataBytes + pad);

    std::vector<unsigned char> out;
    out.reserve(8u + static_cast<std::size_t>(riffSize));
    putTag(out, "RIFF");
    put32(out, riffSize);
    putTag(out, "WAVE");

    putTag(out, "fmt ");
    put32(out, fmtBytes);
    put16(out, isFloat ? kTagIeeeFloat : kTagPcm);
    put16(out, 1);  // mono
    put32(out, rate);
    put32(out, static_cast<std::uint32_t>(static_cast<std::uint64_t>(rate) * bytesPerSample));  // byte rate
    put16(out, bytesPerSample);                                                                  // block align
    put16(out, bits);
    if (isFloat) put16(out, 0);  // cbSize

    if (isFloat) {
        putTag(out, "fact");
        put32(out, 4);
        put32(out, static_cast<std::uint32_t>(samples.size()));
    }

    putTag(out, "data");
    put32(out, dataBytes);
    for (float x : samples) encodeSample(out, x, fmt);
    if (pad) out.push_back(0);
    return out;
}

void writeWav(const std::string& path, const std::vector<float>& samples, double sampleRate, WavFormat fmt) {
    const std::vector<unsigned char> bytes = encodeWav(samples, sampleRate, fmt);
    std::ofstream f(path, std::ios::binary | std::ios::trunc);
    if (!f) throw std::runtime_error("writeWav: cannot open '" + path + "' for writing");
    f.write(reinterpret_cast<const char*>(bytes.data()), static_cast<std::streamsize>(bytes.size()));
    f.close();
    if (!f) throw std::runtime_error("writeWav: write failed for '" + path + "'");
}

WavData readWav(const std::string& path, bool allChannels) {
    const std::vector<unsigned char> file = readFileBytes(path, "readWav");
    if (file.size() < 12 || std::memcmp(file.data(), "RIFF", 4) != 0 || std::memcmp(file.data() + 8, "WAVE", 4) != 0)
        throw std::runtime_error("readWav: '" + path + "' is not a RIFF/WAVE file");

    // Walk every chunk. Unknown chunks are skipped, and odd sizes are followed by a pad byte.
    bool haveFmt = false;
    bool haveData = false;
    std::uint16_t tag = 0;
    unsigned channels = 0;
    std::uint32_t rate = 0;
    std::uint16_t blockAlign = 0;
    unsigned bits = 0;
    std::size_t dataOff = 0;
    std::size_t dataLen = 0;

    std::size_t pos = 12;
    while (pos + 8 <= file.size()) {
        const unsigned char* h = file.data() + pos;
        const std::size_t body = pos + 8;
        const std::size_t remaining = file.size() - body;
        const std::uint32_t size = get32(h + 4);
        if (std::memcmp(h, "fmt ", 4) == 0 && !haveFmt) {
            if (size < 16 || size > remaining) throw std::runtime_error("readWav: malformed fmt chunk in '" + path + "'");
            const unsigned char* p = file.data() + body;
            tag = get16(p);
            channels = get16(p + 2);
            rate = get32(p + 4);
            blockAlign = get16(p + 12);
            bits = get16(p + 14);
            if (tag == kTagExtensible) {
                // WAVE_FORMAT_EXTENSIBLE: the real format is the first two bytes of the SubFormat GUID,
                // at fmt-body offset 24 (after cbSize, validBits and channel mask).
                if (size < 40) throw std::runtime_error("readWav: truncated WAVE_FORMAT_EXTENSIBLE fmt chunk in '" + path + "'");
                tag = get16(p + 24);
            }
            haveFmt = true;
        } else if (std::memcmp(h, "data", 4) == 0 && !haveData) {
            // Tolerate streamed or truncated files whose data size overruns the file.
            dataOff = body;
            dataLen = std::min<std::size_t>(size, remaining);
            haveData = true;
        }
        if (size > remaining) break;  // a truncated chunk ends the walk; nothing after it can be trusted
        pos = body + size + (size & 1u);
    }

    if (!haveFmt) throw std::runtime_error("readWav: no fmt chunk in '" + path + "'");
    if (!haveData) throw std::runtime_error("readWav: no data chunk in '" + path + "'");
    if (channels < 1) throw std::runtime_error("readWav: zero channels in '" + path + "'");
    if (rate < 1) throw std::runtime_error("readWav: zero sample rate in '" + path + "'");
    if (tag == kTagPcm) {
        if (bits != 16 && bits != 24 && bits != 32)
            throw std::runtime_error("readWav: unsupported PCM width " + std::to_string(bits) + " in '" + path + "'");
    } else if (tag == kTagIeeeFloat) {
        if (bits != 32 && bits != 64)
            throw std::runtime_error("readWav: unsupported float width " + std::to_string(bits) + " in '" + path + "'");
    } else {
        throw std::runtime_error("readWav: unsupported format tag " + std::to_string(tag) + " in '" + path + "'");
    }
    const std::size_t bytesPerSample = bits / 8;
    if (blockAlign != channels * bytesPerSample)
        throw std::runtime_error("readWav: unsupported block alignment in '" + path + "'");

    const std::size_t frames = dataLen / blockAlign;
    const unsigned outChannels = allChannels ? channels : 1u;
    WavData out;
    out.sampleRate = static_cast<double>(rate);
    out.channels = static_cast<int>(channels);
    out.samples.resize(frames * outChannels);
    for (std::size_t f = 0; f < frames; ++f) {
        for (unsigned c = 0; c < outChannels; ++c) {
            const std::size_t offset = dataOff + f * blockAlign + static_cast<std::size_t>(c) * bytesPerSample;
            out.samples[f * outChannels + c] = decodeSample(file.data() + offset, tag, bits);
        }
    }
    return out;
}

std::vector<std::vector<double>> readCsv(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("readCsv: cannot open '" + path + "'");

    std::vector<std::vector<double>> rows;
    std::string line;
    std::size_t lineNo = 0;
    bool headerSkipped = false;
    std::vector<double> parsed;
    while (std::getline(f, line)) {
        ++lineNo;
        if (lineNo == 1 && line.size() >= 3 && line.compare(0, 3, "\xEF\xBB\xBF") == 0) line.erase(0, 3);  // UTF-8 BOM
        const LineKind kind = parseCsvLine(line, parsed);
        if (kind == LineKind::Blank) continue;
        if (kind == LineKind::NonNumeric) {
            // Only the first data-bearing line may be a non-numeric header. Anything later is an error.
            if (rows.empty() && !headerSkipped) {
                headerSkipped = true;
                continue;
            }
            throw std::runtime_error("readCsv: non-numeric content on line " + std::to_string(lineNo) + " of '" + path + "'");
        }
        if (!rows.empty() && parsed.size() != rows.front().size())
            throw std::runtime_error("readCsv: line " + std::to_string(lineNo) + " has " + std::to_string(parsed.size()) +
                                     " fields, expected " + std::to_string(rows.front().size()) + " in '" + path + "'");
        rows.push_back(parsed);
    }
    return rows;
}

} // namespace bw::io
