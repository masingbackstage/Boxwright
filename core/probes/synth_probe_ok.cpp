// Constraint test 7b (MODEL §16), positive half: a program linked ONLY against the synth target builds and
// runs. synth's public entry takes a spectrum, a delay and scalar options.
#include <complex>
#include <vector>

#include "boxwright/synth/synth.hpp"

int main() {
    const int nfft = 4096;
    std::vector<std::complex<double>> H(static_cast<std::size_t>(nfft / 2 + 1), std::complex<double>(1.0, 0.0));
    H[0] = 0.0;
    bw::synth::SynthOptions so;
    so.sampleRate = 48000.0;
    so.irLength = 1024;
    const auto r = bw::synth::synthesize(H, nfft, so);
    return r.ir.size() == 1024 ? 0 : 1;
}
