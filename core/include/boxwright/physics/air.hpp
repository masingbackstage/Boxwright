#pragma once
// Air properties from temperature and static pressure (MODEL.md §0).
// Sources: c(T) = 331.3·sqrt(1 + T/273.15) m/s (dry air, ISO 9613-1 approximation);
// ρ = P0 / (R_air · T_K), R_air = 287.058 J/(kg·K);
// μ(T): Sutherland's law, μ_ref = 1.716e-5 Pa·s at 273.15 K, S = 110.4 K (White, Viscous Fluid Flow, 3rd ed.);
// γ = 1.4, Pr = 0.71 (dry air near 20 °C).
#include <cmath>

namespace bw {

struct Air {
    double temperatureC = 20.0;     // °C
    double staticPressure = 101325; // Pa
    double rho = 1.2041;            // kg/m³
    double c = 343.24;              // m/s
    double mu = 1.81e-5;            // Pa·s, dynamic viscosity
    double gamma = 1.4;             // ratio of specific heats
    double prandtl = 0.71;          // Prandtl number

    double rhoC2() const { return rho * c * c; }  // bulk modulus (adiabatic), Pa
    double rhoC() const { return rho * c; }       // characteristic impedance, Pa·s/m
};

inline Air makeAir(double temperatureC = 20.0, double staticPressure = 101325.0) {
    Air a;
    a.temperatureC = temperatureC;
    a.staticPressure = staticPressure;
    const double TK = temperatureC + 273.15;
    a.c = 331.3 * std::sqrt(1.0 + temperatureC / 273.15);
    a.rho = staticPressure / (287.058 * TK);
    a.mu = 1.716e-5 * std::pow(TK / 273.15, 1.5) * (273.15 + 110.4) / (TK + 110.4);
    return a;
}

} // namespace bw
