#pragma once
// Minimal RIFF/WAVE writer/reader for mono IRs (MODEL/ARCHITECTURE §4.6). Little-endian, no deps.
#include <string>
#include <vector>

namespace bw::io {

enum class WavFormat { Pcm16, Pcm24, Float32 };

// Writes mono samples (clamped to [-1,1] for PCM; TPDF dither is NOT applied — IRs are deterministic).
void writeWav(const std::string& path, const std::vector<float>& samples, double sampleRate, WavFormat fmt);
std::vector<unsigned char> encodeWav(const std::vector<float>& samples, double sampleRate, WavFormat fmt);

struct WavData { std::vector<float> samples; double sampleRate = 0; int channels = 0; };
// Reads PCM 16/24/32 and float32 WAV; returns channel 0 (or all interleaved if allChannels).
WavData readWav(const std::string& path, bool allChannels = false);

// Reads a 2+ column numeric CSV (comma/semicolon/whitespace separated, '#' comments, optional header).
std::vector<std::vector<double>> readCsv(const std::string& path);

} // namespace bw::io
