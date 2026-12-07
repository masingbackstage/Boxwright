// FrontPath: decimated evaluation of the exact per-bin solve (MODEL §4.2 cost control), accessors and the
// front-cavity diagnostic (MODEL §4.4).
//
// The exact solve runs on every D-th bin, on every bin below D, and on the last bin ("anchors"). The bins below
// D are solved exactly because the first decimation interval is where Zf and T bend most near DC. Between
// anchors the front load Zf is interpolated with complex Catmull–Rom. The aperture transfer T carries the transit
// delay e^{−jωτ_s} of the duct (τ_s = (z_ap − flatZ)/c), which is removed before interpolation and restored after
// it. DC: Zf(0) = 0 and T(0) = 0 exactly. The structural coordinates are displacements (MODEL §3.4), so the
// aperture volume flow is driven through jω and vanishes with ω; the zero is the analytic limit, not an
// extrapolation from the first anchor.
#include "impl.hpp"

#include <algorithm>
#include <cmath>
#include <memory>

namespace bw::waveguide {

namespace {

// Catmull–Rom through anchors at non-uniform bins (uniform tangents on the stencil). `value(j)` returns the
// matrix at anchor j. Exact at anchor bins.
template <class ValueAt>
CMat catmullRomAt(const std::vector<std::size_t>& anchors, std::size_t k, ValueAt value) {
    const std::size_t n = anchors.size();
    const std::size_t i = static_cast<std::size_t>(std::upper_bound(anchors.begin(), anchors.end(), k) - anchors.begin());
    if (i == 0) return value(0);
    if (i >= n) return value(n - 1);
    const std::size_t lo = i - 1;
    if (anchors[lo] == k) return value(lo);
    const double t = static_cast<double>(k - anchors[lo]) / static_cast<double>(anchors[i] - anchors[lo]);
    const std::size_t i0 = lo > 0 ? lo - 1 : 0;
    const std::size_t i3 = std::min(i + 1, n - 1);
    const CMat v0 = value(i0), v1 = value(lo), v2 = value(i), v3 = value(i3);
    return 0.5 * (2.0 * v1 + (v2 - v0) * t + (2.0 * v0 - 5.0 * v1 + 4.0 * v2 - v3) * (t * t) +
                  (3.0 * v1 - 3.0 * v2 + v3 - v0) * (t * t * t));
}

// Front-cavity resonance (MODEL §4.4): lowest frequency where Im Z^f_00 crosses from mass-like (+) to
// compliance-like (−), by linear interpolation of the crossing on the interpolated grid. 0 if none in band.
double cavityResonance(const FrontPath::Impl& I) {
    if (I.M < 1) return 0.0;
    const std::size_t nb = I.grid.numBins();
    double prevIm = 0.0, prevF = 0.0;
    bool have = false;
    for (std::size_t k = 1; k < nb; ++k) {
        const CMat Z = catmullRomAt(I.anchorBin, k, [&](std::size_t j) { return I.zfAnchor[j]; });
        const double im = Z(0, 0).imag();
        const double f = I.grid.frequency(k);
        if (have && prevIm > 0.0 && im <= 0.0) {
            const double t = prevIm / (prevIm - im);
            return prevF + t * (f - prevF);
        }
        prevIm = im;
        prevF = f;
        have = true;
    }
    return 0.0;
}

}  // namespace

FrontPath::FrontPath(const CabinetConfig& c, int driverIndex, const structure::StructuralModes& modes,
                     const FrequencyGrid& grid, const Air& air, const WaveguideOptions& opt)
    : impl_(std::make_unique<Impl>()) {
    Impl& I = *impl_;
    I.opt = opt;
    I.air = air;
    I.grid = grid;
    I.M = static_cast<int>(modes.omega.size());
    // Duct modes: the Bessel-zero table holds kMaxZeroIndex+1 entries; at least 3 modes are always kept.
    I.Nmax = std::clamp(opt.maxModes, 3, detail::kMaxZeroIndex + 1);
    const Mounting mounting = mountingOf(c, driverIndex);
    I.wall = buildWall(c, mounting, std::max(4, opt.sections));

    I.geom.mounting = mounting;
    I.geom.apertureZ = I.wall.apertureZ;
    I.geom.apertureRadius = I.wall.apertureR;
    I.geom.baffleFrontZ = I.wall.baffleFrontZ;
    for (const Section& s : I.wall.sections) {
        I.geom.sectionZ0.push_back(s.z0);
        I.geom.sectionZ1.push_back(s.z1);
        I.geom.sectionRadius.push_back(s.R);
    }

    I.alpha.resize(static_cast<std::size_t>(I.Nmax));
    I.J0alpha.resize(static_cast<std::size_t>(I.Nmax));
    for (int m = 0; m < I.Nmax; ++m) {
        const std::size_t i = static_cast<std::size_t>(m);
        I.alpha[i] = detail::besselJ1Zero(m);
        double j0 = 0.0, j1 = 0.0;
        detail::besselJ0J1(I.alpha[i], j0, j1);
        I.J0alpha[i] = j0;
    }

    buildPlanes(I, makeSamples(modes));

    // Anchors: every D-th bin, every bin below D (exact first interval, see header), and the last bin. DC is not
    // an anchor: Zf(0) and T(0) are zero by construction.
    const std::size_t nb = grid.numBins();
    const std::size_t D = static_cast<std::size_t>(std::max(1, opt.decimation));
    for (std::size_t kb = 1; kb < nb; ++kb) {
        if (kb < D || kb % D == 0 || kb == nb - 1) I.anchorBin.push_back(kb);
    }
    I.tauS = (I.wall.apertureZ - I.wall.flatZ) / air.c;
    for (const std::size_t kb : I.anchorBin) {
        BinSolution st;
        solveBin(I, kb, st, false);
        I.zfAnchor.push_back(st.Zf);
        I.tAnchor.push_back(st.T);
    }
    I.cavityHz = cavityResonance(I);
}

FrontPath::~FrontPath() = default;
FrontPath::FrontPath(FrontPath&&) noexcept = default;
FrontPath& FrontPath::operator=(FrontPath&&) noexcept = default;

const FrontPathGeometry& FrontPath::geometry() const { return impl_->geom; }

int FrontPath::numStructuralModes() const { return impl_->M; }

int FrontPath::numApertureModes() const { return impl_->Nmax; }

void FrontPath::frontLoad(std::size_t k, std::vector<cplx>& Zf) const {
    const Impl& I = *impl_;
    const std::size_t M = static_cast<std::size_t>(I.M);
    Zf.assign(M * M, cplx{});
    if (k == 0 || M == 0) return;  // Zf(0) = 0 exactly
    const CMat Z = catmullRomAt(I.anchorBin, k, [&](std::size_t j) { return I.zfAnchor[j]; });
    for (std::size_t p = 0; p < M; ++p) {
        for (std::size_t q = 0; q < M; ++q) Zf[p * M + q] = Z(static_cast<Eigen::Index>(p), static_cast<Eigen::Index>(q));
    }
}

void FrontPath::apertureTransfer(std::size_t k, std::vector<cplx>& T) const {
    const Impl& I = *impl_;
    const std::size_t Na = static_cast<std::size_t>(I.Nmax);
    const std::size_t M = static_cast<std::size_t>(I.M);
    T.assign(Na * M, cplx{});
    if (k == 0 || M == 0) return;  // T(0) = 0: the volume flow is driven through jω (see header)
    // Delay removed before interpolation: T_smooth(j) = T(j)·e^{+jω_j τ_s}; restored at bin k.
    const CMat Ts = catmullRomAt(I.anchorBin, k, [&](std::size_t j) {
        return I.tAnchor[j] * std::exp(kJ * (I.grid.omega(I.anchorBin[j]) * I.tauS));
    });
    const cplx restore = std::exp(-kJ * (I.grid.omega(k) * I.tauS));
    for (std::size_t p = 0; p < Na; ++p) {
        for (std::size_t q = 0; q < M; ++q) {
            T[p * M + q] = Ts(static_cast<Eigen::Index>(p), static_cast<Eigen::Index>(q)) * restore;
        }
    }
}

std::vector<std::function<double(double)>> FrontPath::apertureProfiles() const {
    const Impl& I = *impl_;
    const double a = I.wall.apertureR;
    std::vector<std::function<double(double)>> out;
    for (int m = 0; m < I.Nmax; ++m) {
        const double al = I.alpha[static_cast<std::size_t>(m)];
        const double j0a = I.J0alpha[static_cast<std::size_t>(m)];
        out.push_back([al, j0a, a](double r) {
            double j0 = 0.0, j1 = 0.0;
            detail::besselJ0J1(al * r / a, j0, j1);
            return j0 / j0a;
        });
    }
    return out;
}

bool FrontPath::interiorField(std::size_t k, const Vec3& pLocal, const Vec3& axisLocal,
                              std::vector<cplx>& pressure, std::vector<cplx>& gradient) const {
    return solveInterior(*impl_, k, pLocal, axisLocal, pressure, gradient);
}

double FrontPath::frontCavityResonanceHz() const { return impl_->cavityHz; }

}  // namespace bw::waveguide
