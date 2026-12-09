# Boxwright — Physical Model

Status: **Phase 0 draft for review.** Nothing in here is implemented yet.

This document defines every equation the IR generator solves, the assumptions behind each one, which user parameter enters which sub-model, the frequency range where each approximation holds, and what the model deliberately does not do. Code comments refer back to section numbers here (`// MODEL §5.3`).

---

## 0. Conventions

| Item | Convention |
|---|---|
| Units | SI throughout the core (m, kg, s, Pa, Ω, H, N, m³/s). cm/mm/dB only at the UI boundary. |
| Time dependence | $e^{j\omega t}$. Outgoing spherical wave $e^{-jkR}/R$. $k=\omega/c$. |
| Air | $\rho_0$, $c$ computed from temperature $T$ (default 20 °C) and static pressure (101 325 Pa) by ideal gas: $c = 331.3\sqrt{1+T/273.15}$, $\rho_0 = P_0/(R_{air}T_K)$. Viscosity $\mu$, heat-capacity ratio $\gamma=1.4$, Prandtl number $Pr=0.71$. All in `core/include/boxwright/physics/constants.hpp` with sources. |
| Acoustic impedance | $Z_a = p/U$ (Pa·s/m³), $U$ volume velocity (m³/s). Mechanical $Z_m = F/v$. $Z_m = S^2 Z_a$ for a piston. |
| Coordinates | Cabinet frame: origin at the lower-left corner of the **front face of the baffle**, $x$ right, $y$ up, $z$ out of the cabinet toward the listener. Internal cavity occupies $z\in[-L_z-t_b,\,-t_b]$ for a rectangular box. For a slanted cabinet (§5.6) the baffle is bent at $y=H/2$, each driver has its own frame (§5.6.6), and the cavity is the polygon of §5.6.1. |
| Signal | The plugin input sample is interpreted as **amplifier open-circuit voltage** $E$ (1.0 full scale = 1 V before the output gain stage, see §11.6). The IR is mic output per volt. |

---

## 1. System overview

For each frequency $\omega$ on a dense grid (§11), the core solves one coupled linear system:

```
 E ──Zs──┬─ wiring network ──┬── driver 1: Ze(ω) ⇄ Bl ⇄ cone modes ⇄ front waveguide ⇄ aperture radiation ─┐
         │                   ├── driver 2 …                     ⇅                                           │
         │                   └── driver N                 shared cavity (modal, mutual coupling)            │
         │                                                      ⇅                                           │
         │                                          opening / panels (open & half-open, phase 4 panels)     │
         └────────────────────────────────────────────────────────────────────────────────────────────────── ▼
                       field at the microphone = Σ(aperture rings, rear opening, panels, baffle edges) → mic transducer → H(ω)
```

Then $h[n] = \text{IFFT}\{H\}$ with delay handling, truncation and normalization (§11). Geometry never touches $H$ after it is solved; it only enters the sub-models in §§3–9.

### 1.1 Parameter → sub-model map

| User parameter | Enters | Section |
|---|---|---|
| External W, H, D | Cavity dimensions $L_x,L_y,L_z$ → modal frequencies, compliance (n=0 mode), diffuse-field volume/area; baffle edges for diffraction; rear diffraction paths; panel sizes | §5, §8.4, §9 |
| Wall thickness $t_w$ | Internal dimensions; panel stiffness/mass (phase 4) | §5.1, §9 |
| Baffle thickness $t_b$ | Internal depth; **cutout duct length** (rear-loaded front path, front-loaded rear path); baffle panel (phase 4) | §4, §5.1 |
| Back panel thickness | Internal depth; back panel plate | §5.1, §9 |
| Material | Panel E, ρ, η (phase 4). No effect before phase 4; UI marks it so | §9 |
| Tolex | Added surface mass + loss on panels (phase 4); visual-only before | §9.3 |
| Back type + opening size/position | Port/aperture set in the cavity problem; rear radiation sources | §5.5, §8.5 |
| Lining amount / type | Wall surface impedance → modal damping; fill → complex compressibility; diffuse absorption | §5.3 |
| Layout / driver positions | Disk-averaged mode shapes at each driver (self + cross terms); source positions for radiation; mutual radiation | §5.2, §6, §8 |
| Mounting (front/rear), cutout radius, edge profile, per-driver override | Front waveguide geometry (cone recess + gasket + duct + flare), rear duct | §4 |
| Speaker preset | T/S, voice-coil model, cone/cap/surround geometry and materials → structural modes | §2, §3 |
| Amp output impedance | Source impedance $Z_s$ in the electrical network | §2.3 |
| Wiring (auto from layout, overridable) | Electrical network topology | §6.3 |
| Mic type, position, distance+reference, tilt | Field points, gradient direction, capsule model | §8, §10 |
| Output normalization, delay trim | Scalar gain and pure delay only (frequency-independent) | §11 |
| Grille cloth | Normal-incidence transmission of a limp porous sheet, only for field points outside the grille plane | §8.6 |

---

## 2. Driver: electrical and lumped mechanical part

### 2.1 Thiele–Small inputs and derived values

Preset inputs: $R_e, B\ell, M_{ms}, C_{ms}, R_{ms}, S_d$ plus voice-coil inductance model (§2.2). Derived and displayed:

$$\omega_s = \frac{1}{\sqrt{M_{ms}C_{ms}}},\quad Q_{ms}=\frac{\omega_s M_{ms}}{R_{ms}},\quad Q_{es}=\frac{\omega_s M_{ms} R_e}{(B\ell)^2},\quad Q_{ts}=\frac{Q_{ms}Q_{es}}{Q_{ms}+Q_{es}},\quad V_{as}=\rho_0 c^2 S_d^2 C_{ms}.$$

If a preset also lists $f_s, Q_{es}, Q_{ms}, V_{as}$ (datasheets usually do), the loader recomputes them from the primary set and **warns if any differs by more than 5 %** (datasheet values are often rounded or measured under different conditions). The primary set wins.

**Air-load bookkeeping.** Datasheet $M_{ms}$ is measured in free air and includes the air mass on both sides of the cone. The coupled model adds the air loads explicitly (front waveguide/radiation, rear cavity), so the structural model uses the diaphragm-only mass

$$M_{md} = M_{ms} - 2\,M_{air,free},\qquad M_{air,free} = \rho_0\,\pi a^2\,\delta,\quad \delta = 0.61\,a,\quad a=\sqrt{S_d/\pi},$$

i.e. the unflanged-piston end correction per side. This is an approximation (a driver frame is neither flanged nor unflanged); the value is a named constant with its source (Beranek & Mellow 2012, §13) and is one of the calibration knobs for phase 5.

### 2.2 Voice-coil impedance (semi-inductance)

Default **LR-2** model:

$$Z_e(\omega) = R_e + j\omega L_e + \frac{j\omega L_2 R_2}{R_2 + j\omega L_2}.$$

Alternative selectable per preset: **Wright** model $Z_e = R_e + K_r\omega^{X_r} + jK_i\omega^{X_i}$ (Wright 1990). Pure $L_e$ is available only as the degenerate LR-2 with $L_2=0$, for tests.

Validity: both are empirical fits to eddy-current behaviour; valid over the band they were fitted on (typically 20 Hz–20 kHz). Above that they are extrapolated; this only matters at 88.2/96 kHz and is above the mic rolloff.

### 2.3 Amplifier source

The amp is a Thévenin source: open-circuit voltage $E$ and output impedance

$$Z_s(\omega) = R_s\;(+\,j\omega L_s \text{ optional}).$$

UI control "Amp output impedance" maps to $R_s$ referred to the cabinet's nominal load: from $\approx 0.05\,\Omega$ (solid state, damping factor ≫ 50) to $\approx 2\text{–}3\times$ nominal load (tube, no negative feedback). The UI shows both $R_s$ and the equivalent damping factor $DF = Z_{nom}/R_s$. A high $R_s$ turns the driver's motional impedance peaks (resonance, cavity-loaded peaks, the high-frequency inductive rise) into voltage gain — this is the physical mechanism and no further shaping is applied.

---

## 3. Cone, dust cap and surround as a distributed structure

A rigid piston is only valid while the cone moves as a unit, i.e. below the first axisymmetric bending mode (typically 1–2 kHz for 12" paper cones). The guitar-speaker character lives above that, so the cone is a **distributed structure**.

### 3.1 Geometry

Per preset (all in metres):

- $r_{vc}$: voice-coil / neck radius; $r_o$: cone outer radius (cone–surround joint); $h_c$: cone depth (neck to rim, axial); profile: straight or curved (parabolic or exponential flare parameter $\kappa_p$).
- Dust cap: base radius $r_{dc}$, dome height $h_{dc}$ (spherical cap), material.
- Surround: half-roll width $w_s$, roll height, material; outer radius $r_s=r_o+w_s$.
- Voice coil + former mass $m_{vc}$ at the neck; spider (at neck) and surround stiffness split: $1/C_{ms} = k_{sp} + k_{su}$, default $k_{su}/k_{sp}=0.3$.
- Frame: flange thickness $t_f$, frame inner (opening) radius, displacement volume $V_{drv}$ (magnet + basket, used in §5.1).

The effective radiating area computed from this geometry (cone + cap + half the surround) is checked against $S_d$ (warn > 5 %).

### 3.2 Axisymmetric shell finite-element model (default)

The radiator (cap + cone + surround) is meshed along its meridian with **conical-frustum shell elements** (Grafton & Strome 1963 type, 3 DOF per node: axial $u$, radial $w$, rotation $\beta$; axisymmetric, circumferential order 0). Material per region: Young's modulus $E$, density $\rho_s$, thickness $t$, Poisson $\nu$, **hysteretic loss factor $\eta$** (complex modulus $E(1+j\eta)$). Typical paper cone: $E\approx 1.5\text{–}4$ GPa, $\rho_s\approx 400\text{–}700$ kg/m³, $t\approx 0.3\text{–}0.5$ mm, $\eta\approx 0.03\text{–}0.08$ (sources in the constants file; generic presets say "approximated").

Boundary/attachment: voice-coil mass $m_{vc}$ lumped at the neck node; spider spring $k_{sp}$ (axial) at the neck; surround outer edge tied to the frame through $k_{su}$ (or, if the surround is meshed, the outer surround node is clamped and $k_{su}$ is what the mesh produces — the preset declares which).

**Consistency with T/S.** The total moving mass of the FE model is scaled (via $m_{vc}$) so that it equals $M_{md}$ (§2.2), and the static stiffness equals $1/C_{ms}$. Then the FE rigid-body mode lands at $\omega_0=1/\sqrt{M_{md}C_{ms}}$ in vacuo; with air loads (§4–§6) the in-air resonance returns to $f_s$ — this is test 5.

Solve the real generalized eigenproblem $K\phi = \omega^2 M\phi$ (with real $E$) for modes up to $1.5\,f_{max}$ (≈ 10–25 modes, $f_{max}=\min(f_s^{host}/2, 24\text{ kHz})$). Mass-normalize $\phi_n$. Damping: modal loss factor $\eta_n = \phi_n^T K_I \phi_n/\omega_n^2$ (imaginary part of stiffness projected; exact for proportional, a standard approximation otherwise). The rigid mode gets the T/S mechanical resistance instead: $\zeta_0 = R_{ms}/(2M_{md}\omega_0)$.

Mesh: ≥ 8 elements per bending wavelength at $1.5f_{max}$ (≈ 240 elements, ≈ 730 DOF for a paper 12" cone at $f_{max}$ = 24 kHz). The voice-coil end of the cone is guided radially (radial displacement 0 at the neck; spider + gap). The dense generalized eigen-solve takes ≈ 0.3 s, so the result is cached per speaker preset (§12, layer L0); a speaker change is the only edit that pays it. The preset must be mass-consistent: shell mass + voice-coil mass = $M_{md}$ (the solver derives the voice-coil mass and warns if the shell alone exceeds $M_{md}$).

**Domain check.** The lowest constrained FE mode must be the suspension mode: it must lie within 5 % of $\omega_0 = 1/\sqrt{M_{md}C_{ms}}$ (the same bound as the T/S consistency checks of §2.1 and §3.1). If it does not, the lowest mode is a bending mode of a radiator too flexible for the suspension model (a flat disc of the generic cone material has it at 41.8 Hz instead of 99.8 Hz, with $q_0 = 20\,S_d$), and the input is refused with an error rather than computed. The 5 % bound is a consistency choice, not a physical constant: shipped presets sit at 0.3–0.9 %.

### 3.3 Explicit modal table (alternative)

A preset may instead give a modal table $\{f_n, \eta_n, m_n, \text{shape}\}$ where shape is either sampled $(s, u_n(s), w_n(s))$ along the meridian or one of the parametric families (n nodal circles, cosine family Gram–Schmidt-orthogonalised against the rigid mode with area weighting). Produced by the fitting tool (§3.5) or literature. Both representations feed the same downstream code.

### 3.4 Modal mobility and outputs

For driver $i$ and mode $n$ (n = 0 rigid):

$$Z_n(\omega) = m_n\left(j\omega + \frac{\omega_n^2(1+j\eta_n)}{j\omega}\right)\quad(n\ge1),\qquad Z_0 = j\omega M_{md} + R_{ms} + \frac{1}{j\omega C_{ms}}.$$

Per mode the downstream code needs:
- $\phi_n(\text{neck})$: axial modal displacement at the voice coil (force input and back-EMF output, reciprocity),
- $q_n = \int_S \phi_{n,\perp}\,dS$: modal volume displacement (normal component over cap + cone + surround),
- the normal velocity profile $v_{n,\perp}(s)$ along the meridian: the source distribution for the front waveguide (§4).

### 3.5 Breakup fitting tool (`cabgen fit-breakup`)

Input: a CSV of digitized on-axis SPL $(f, L)$ from a datasheet, the measurement condition (infinite baffle or IEC baffle 1.65 × 1.35 m; distance; drive voltage), and the speaker's T/S and geometry.

Free parameters: the cone/cap/surround **material** parameters ($E$, $\rho_s$, $t$, $\eta$ per region, flare $\kappa_p$, $k_{su}/k_{sp}$), within physically plausible bounds. The forward model is the full simulation (driver in the stated baffle, Rayleigh at the stated distance — for an IEC baffle, the baffle diffraction of §8.4 applies).

Objective: 1/6-octave-smoothed log-magnitude error over 200 Hz – 10 kHz (published curves are magnitude only, typically 1/3-octave or 1/6-octave smoothed), plus a weak prior pulling toward the generic material values. Optimizer: Levenberg–Marquardt in log-parameter space with several deterministic starts. Output: a preset JSON with fitted material values, the fit residual per band, and provenance (source document, date). Option `--emit-modal-table` also writes §3.3 form.

Limitation, stated in the tool output: magnitude-only fits are non-unique; the fitted materials are "effective" values that reproduce the curve, not measured properties.

---

## 4. Front path: speaker mounting and the cutout

### 4.1 Geometry of the front waveguide

The region in front of the cone, up to the plane where the field is released into the half-space in front of the cabinet (the **aperture plane** $z_a$), is an axisymmetric waveguide whose wall radius $R(z)$ is:

| Mounting | Sections, from cone toward listener |
|---|---|
| **Rear-loaded** (behind the baffle) | cone recess (radius growing from $r_{dc}$ to $r_s$, bounded below by the moving cap/cone/surround) → gasket/flange gap $t_g$ (radius = frame opening) → **cutout duct** length $t_b$, radius $a_{cut}$ → edge profile (chamfer: conical flare; roundover: quarter-circle flare, radius $r_{ro}$) → aperture at the baffle front plane |
| **Front-loaded** (on the baffle front) | cone recess → aperture at the cone rim plane (frame front), which sits $t_g$ in front of the baffle front face |

The cone recess is bounded by the moving surface itself, so the moving cone is the **source boundary** of the waveguide. In both mountings the same code path solves it, which is what makes the $t_b\to0$ limit converge (test 8).

### 4.2 Multimodal waveguide solution

The waveguide is discretized into $N_s$ (≈ 24–32) short cylindrical sections (stair-case approximation of the cone surface and of any flare). In each section the pressure is expanded on the axisymmetric rigid-duct modes

$$p(r,z) = \sum_{m=0}^{N_b-1}\left(A_m e^{-jk_m z} + B_m e^{jk_m z}\right)\psi_m(r),\quad \psi_m = J_0(\alpha_m r/R),\quad k_m=\sqrt{k^2-(\alpha_m/R)^2},$$

with $J_0'(\alpha_m)=0$ and the branch $\text{Im}\,k_m\le0$ (evanescent modes decay). At every step between sections the field is matched by projecting continuity of pressure and axial velocity over the common cross-section; the annular part of the wider section that is cone surface is a **velocity source** with the cone's normal velocity projected onto the axis (volume velocity conserved: $v_{ax}\,dA = v_\perp dS$). This is the standard multimodal admittance/impedance-matrix method (Pagneux, Amir & Kergomard 1996; Kemp 2002). The duct walls are rigid; visco-thermal boundary-layer loss is added per section to $k_m$ via the Kirchhoff wide-duct correction (small; included for honesty).

At the aperture the termination is the **modal radiation impedance matrix of a baffled circular aperture** $Z^{rad}_{mm'}(ka)$ (Zorumski 1973), computed by numerical integration once per aperture radius on a $ka$ grid and cached (a pure function of $ka$ and $m,m'$).

$N_b$ is **frequency-independent** (fixed by geometry and the band): per section, all modes that propagate in that section at $f_{max} = f_s/2$ plus 4 evanescent, capped at 24 (floor 3). A count that steps with frequency is a frequency-dependent discretization: the truncated solution jumps at every step (measured 3.8 dB in $T_{00}$ at 6381 Hz on the default cabinet, and about −35 dB of pre-onset energy for a microphone inside the waveguide), which violates §11.2. The exact field has no jump at a duct cut-on: inside a finite section the modal solution depends on $k_m^2$ only ($\cos k_mL$, $k_m\sin k_mL$, $\sin(k_mL)/k_m$), so it is analytic through $k_m = 0$.

Outputs per driver, per frequency:
1. **Front modal load matrix** $Z^{f}_{nn'}(\omega) = \int_S p^{(n')} \phi_{n,\perp}\, dS$ — generalized pressure force on cone mode $n$ per unit modal velocity of mode $n'$. Includes the added acoustic mass of the cutout duct, the front-cavity resonance, and radiation damping. Full matrix: fluid loading couples breakup modes.
2. **Aperture transfer** $T_{m n}(\omega)$: aperture modal velocity amplitude per unit modal velocity of cone mode $n$; used for radiation to the mic (§8).
3. **Interior field operator**: for a microphone inside the waveguide (closer to the dust cap than the aperture plane, a real situation for a front-loaded deep cone or a 5 mm cap distance), pressure and its gradient are evaluated directly from the modal field of the section containing the mic. The capsule enters through the diaphragm product rule of §10 (default 12 radial × 16 azimuthal points, weights summing to 1): per absolute anchor $f_j=j\cdot 20$ Hz the operator is $\sum_q w_q\,(\alpha p_q+(1-\alpha)g_q)$, summed over the points inside the section. Points outside the section contribute nothing and are reported. If no point of nonzero weight lies inside, the interior field is undefined and the call is refused rather than returning silence (§8.1).

Physical content: the duct adds a mass $\approx\rho_0 t_b/(\pi a_{cut}^2)$ in series plus the flanged end correction; the recess + duct forms a front cavity whose lowest resonance is the **front-cavity resonance** reported in the UI (§4.4); the cutout lip shades high frequencies because the field must pass a step/edge (higher-order duct modes scatter back and are reflected at the lip); a chamfer or roundover reduces this because the flare is part of the waveguide geometry. None of this is a filter: it is what the mode-matching produces for the given geometry.

Validity: exact for an axisymmetric geometry up to the stair-case and modal truncation error, both controlled by $N_s, N_b$. Not modelled: the basket spokes in front of a front-loaded cone (they are behind the cone) and the basket in the rear-loaded flange gap; non-axisymmetric cutouts (e.g. a cutout that overlaps a baffle edge).

Cost control: the waveguide depends only on speaker geometry/modes, mounting, $t_b$, cutout and edge profile, and the frequency grid. It is cached (§12) and its outputs are smooth in frequency (the recess is < 0.5 ms long and strongly radiation-damped), so it is evaluated on **anchor frequencies with a fixed absolute spacing** $\Delta f_a$ (independent of $N_{fft}$: one solve serves every grid of the aliasing loop, §11.4) and interpolated to the grid bins after removing the section transit delay, with a Kaiser-windowed sinc kernel (12 taps, β = 8, over the Hermitian-extended anchor sequence; one segment: the duct-mode counts do not depend on frequency). A complex cubic was measured to leave a −41 dB replica and is not used. Default $\Delta f_a$ = 20 Hz (replica −82 dB on $Z^f_{00}$, −90 dB on $T_{00}$; 30 Hz fails at −79.5 dB). Unit tests bound the interpolation error against the full-resolution solve (< 0.1 dB, < 1° below 16 kHz) **and** its time-domain image: interpolating at spacing $\Delta f_a$ creates replicas of the residual at $t = \pm1/\Delta f_a$, whose energy must be < −80 dB re the transfer's own energy (measured on $Z^f_{00}$ and $T_{00}$ with $N_{fft}$ large enough that the replica is resolved).

### 4.3 Rear duct for front-loaded mounting

For a front-loaded speaker the cutout lies **behind** the cone: the cone's back radiates through the basket and the cutout (length $t_b$, radius $a_{cut}$) into the cavity. Modelled as a plane-wave transmission line (2×2 transfer matrix) between the cone's rear face and the cavity port at the inner baffle face; its input impedance replaces the bare cavity impedance at that driver's rear (§5). Valid while the duct's first non-planar mode is cut off: $f < 1.84\,c/(2\pi a_{cut})$ (≈ 700 Hz for a 280 mm cutout); above that the rear load is in the diffuse/statistical regime of §5.4 anyway, where only the duct's added mass is kept. For rear-loaded mounting the cone's back is directly in the cavity (no duct): rear load is the cavity impedance at the driver position. For a driver on the tilted plane of a slanted cabinet (§5.6) the duct lies along that driver's axis $\hat n_i$, and its length $t_b$ is measured along $\hat n_i$.

### 4.4 Front-cavity resonance (diagnostic and test 8)

Reported as the lowest frequency where $\text{Im}\,Z^f_{00}$ (rigid-mode front load) crosses from mass-like to compliance-like with a local maximum of $\text{Re}\,Z^f_{00}$. Analytic reference for test 8: the lowest eigenfrequency of the same geometry in the **1-D plane-wave (Webster) approximation** — conical frustum (recess) + cylinder (duct), rigid at the neck section, terminated by the flanged end correction $0.8216\,a_{cut}$ — solved from its transcendental equation. Test geometry is chosen with $k a_{cut} < 1$ at the resonance (small driver, e.g. 6.5" with a deep cone) so the 1-D reference is valid; tolerance 5 %.

---

## 5. Enclosure

### 5.1 Internal geometry

$$L_x = W - 2t_w,\quad L_y = H - 2t_w,\quad L_z = D - t_b - t_{back},\qquad V_{net} = L_xL_yL_z - \sum_i V_{drv,i} - V_{brace}.$$

$V_{drv}$ (magnet + basket) and bracing are removed from the volume (compliance) only; the modal basis remains that of the full rectangle (they are not modelled as scatterers — stated limitation). $t_{back}=0$ for a fully open back. For the slanted cabinet (§5.6.1) $L_y$ and $L_z$ are the bounding dimensions of the internal cross-section, and $V_{box}=L_xA_\Omega$ with $A_\Omega$ the area of that cross-section.

### 5.2 Closed box: modal Green's function with mutual coupling

Rigid-wall modes $\Psi_{\mathbf n}(\mathbf x) = \cos\frac{n_x\pi x}{L_x}\cos\frac{n_y\pi y}{L_y}\cos\frac{n_z\pi z'}{L_z}$, $\omega_{\mathbf n} = c\pi\sqrt{(n_x/L_x)^2+(n_y/L_y)^2+(n_z/L_z)^2}$, norm $\Lambda_{\mathbf n} = \frac{1}{\varepsilon_{n_x}\varepsilon_{n_y}\varepsilon_{n_z}}$ ($\varepsilon_0=1,\ \varepsilon_{n>0}=2$). For the slanted cabinet the modes are those of §5.6.2 (cross-section eigenfunctions times the cosine across the width); the rest of this section applies unchanged.

The acoustic transfer impedance from a volume-velocity source $U_j$ (driver $j$'s rear face, disk $D_j$) to the disk-averaged pressure at driver $i$:

$$Z^{cav}_{ij}(\omega) = \frac{\rho_0 c^2}{V_{eff}}\sum_{\mathbf n} \frac{j\omega\,\bar\Psi_{\mathbf n,i}\,\bar\Psi_{\mathbf n,j}}{\Lambda_{\mathbf n}\left(\omega_{\mathbf n}^2 - \omega^2 + 2j\delta_{\mathbf n}\omega\right)},\qquad \bar\Psi_{\mathbf n,i} = \frac{1}{|D_i|}\int_{D_i}\Psi_{\mathbf n}\,dS.$$

- The $\mathbf n = 0$ term is the **lumped compliance** $1/(j\omega C_{ab})$, $C_{ab}=V_{eff}/(\rho_0c^2)$, with its loss $\delta_0$ — so the closed-box resonance of test 1 is a consequence of this sum, not a separate formula.
- Off-diagonal $i\ne j$ terms are the **mutual coupling** between drivers through the shared air (all drivers see one volume, not $V/N$ each).
- Disk averaging (numerical, 2-D Gauss over the disk, 16–64 points) gives each driver's finite-size coupling to each mode, and depends on the driver's position in its plane ($x,y$; for the slanted cabinet also the plane it lies on, §5.6.3) — layout enters here.
- **Truncation residual**: modes with $\omega_{\mathbf n} > \omega_{trunc}$ ($\omega_{trunc} = \sqrt{2}\,\omega_{switch}$, and at most `maxModes` modes) are replaced by their quasi-static (mass-like) sum: $Z^{res}_{ij} = j\omega M^{res}_{ij}$, where $M^{res}_{ii}$ = (low-frequency radiation mass of a baffled piston of the driver's area, $8\rho_0/(3\pi^2 a)$) minus the static mass already carried by the retained modes, clamped ≥ 0; $M^{res}_{i\ne j}$ = $\rho_0/(2\pi d_{ij})$ minus retained part, clamped. This restores the local near-field air mass a truncated modal sum misses.

### 5.3 Losses: lining and fill

**Lining on walls** (thickness $d_\ell$, flow resistivity $\sigma$, coverage fraction per wall): surface impedance of a porous layer on a rigid backing, $Z_s = -jZ_c\cot(k_c d_\ell)$, with Miki (1990) characteristic impedance and wavenumber ($e^{j\omega t}$ convention):

$$Z_c = \rho_0c\left[1+0.070\,X^{-0.632} - j\,0.107\,X^{-0.632}\right],\quad k_c = \frac{\omega}{c}\left[1+0.109\,X^{-0.618} - j\,0.160\,X^{-0.618}\right],\quad X = f/\sigma.$$

Valid for $0.01 < X < 1$ (f in Hz, σ in Pa·s/m²); outside that range the model clamps $X$ and the UI flags it. Modal damping by first-order perturbation (Morse & Ingard 1968, §9.4; Kuttruff, *Room Acoustics*):

$$\delta_{\mathbf n} = \frac{c}{2\Lambda_{\mathbf n}V}\oint \text{Re}\{\beta(\omega_{\mathbf n})\}\,\Psi_{\mathbf n}^2\,dS + \delta_{air}(\omega_{\mathbf n}),\qquad \beta = \rho_0c/Z_s.$$

The surface integral is analytic per wall for the cosine modes (each wall contributes its area times a factor 1/2 or 1 per tangential index). Bare wood walls use a small measured-order absorption (α ≈ 0.02–0.05, constants file) — they are not perfectly rigid. Phase 4 replaces "bare wall" absorption by the panel model (§9) where panels are enabled.

**Fill** (fraction $\phi_f$ of the volume filled with fibrous material): the effective compressibility of the filled part moves from adiabatic toward isothermal with a relaxation frequency set by fibre properties; implemented with the Leach (1989) / Bradbury (1976)-type complex compressibility, giving a complex $V_{eff} = V_{net}\left[1+\phi_f(\gamma-1)\,F(\omega)\right]$ where $F\to1$ at low and $\to0$ at high frequency. Default: no fill (guitar cabs rarely are stuffed); lining on walls is the usual case.

### 5.4 Above $f_{switch}$: dense-mode continuum (causal statistical rear load)

Modal density grows as $f^2$; above $f_{switch}$ (default: the frequency below which the box has ≈ 150 modes, $f_{switch} = \left(150\cdot 3c^3/(4\pi V_{box})\right)^{1/3}$, clamped to 0.8–5 kHz — ≈ 3 kHz for a 1×12, ≈ 2 kHz for a 4×12; configurable) individual modes are no longer summed. Their place is taken by the **continuum limit** of the same modal sum. The statistical (diffuse-field) estimate of the rear load per driver is

$$Z^{diff}_{ii} = Z^{pist}_{half}(ka),$$

where $Z^{pist}_{half}$ is the baffled-piston radiation impedance into the half-space behind the baffle (the direct field) and $Z^{diff}_{i\ne j}$ the mutual radiation impedance of two baffled pistons (§6.2). The reverberant field adds **nothing to the frequency-averaged resistance**: averaged over many modes, the power a velocity source feeds into a reverberant enclosure equals its free-field (here: half-space, the source sits in a wall) radiated power, independent of the absorption (Schroeder & Kuttruff 1962; Lyon & DeJong, *Theory and Application of SEA*, §2). The reverberant term $4\rho_0c(1-\bar\alpha)/(\bar\alpha S_{tot})$ describes the mean-square *pressure fluctuation* about that mean (it is what makes the discrete modes peaky), not a resistance, and must not be added. (An earlier revision added it; measured on the default 1×12 it made the continuum's resistance ≈ 10× the modal mean, 7.2·10⁴ vs 7.0·10³ Pa·s/m³ over 1.85–4.2 kHz, while ρc/S = 7.8·10³; its static mass then exceeded the low-frequency mass budget.) This estimate is used **only for its resistance**, as the spectral weight of a continuum of damped modes:

$$Z^{cav}_{ij}(s) = \underbrace{\sum_{\mathbf n}\bigl(1-r(\omega_{\mathbf n})\bigr)Z_{\mathbf n,ij}(s)}_{\text{discrete modes, §5.2}} + \underbrace{\int_0^{\infty} r(\omega')\,\rho_{ij}(\omega')\,\frac{s}{s^2+2\delta(\omega')s+\omega'^2}\,d\omega'}_{\text{continuum}} + s\,M^{res}_{ij},\qquad \rho_{ij}(\omega') = \frac{2}{\pi}\,\text{Re}\,Z^{diff}_{ij}(\omega'),$$

with $s=j\omega$, $Z_{\mathbf n,ij}$ the mode-$\mathbf n$ term of §5.2, and $r(\omega')$ a **crossover in mode frequency** rising from 0 at $f_{switch}/\sqrt2$ to 1 at $f_{switch}\sqrt2$, linear in $\log f$. $\delta(\omega')$ is the decay rate a mode at $\omega'$ would have (§5.3 with the wall-averaged absorption, plus air); it only sets the smoothing width of the continuum.

Why this form: every term is a damped resonator (or a mass) with a frequency-independent weight, so $Z^{cav}$ is **causal and passive by construction** (Re $Z \ge 0$, Hermitian part positive semidefinite since $\rho$ is the resistance matrix of a passive radiator). For $\delta\ll\omega$ the continuum's resistance is $\tfrac{\pi}{2}\rho = \text{Re}\,Z^{diff}$, i.e. the diffuse-field result, and its reactance is whatever causality (Kramers–Kronig) requires — it is not taken from $Z^{diff}$. A crossover applied in the *evaluation* frequency ω, $(1-t(\omega))Z^{modal}+t(\omega)Z^{diff}$ with real $t$, is a zero-phase operation and produces pre-onset ringing in the IR (measured ≈ −55 dB within 1 ms before the onset for the default 1×12, violating test 6); it is not used. The previous estimate-blend is replaced, not kept as an option.

- The continuum's upper limit is $\Omega_{max} = 2\pi f_s$ (twice Nyquist); above it $\rho$ is taken constant, whose contribution is the exact mass $s\,\rho_{ij}(\Omega_{max})/\Omega_{max}$ — nothing is truncated.
- The residual mass of §5.2 subtracts the static mass carried by the continuum as well as by the retained modes: $M^{res}_{ij} = M^{LF}_{ij} - \sum_{\mathbf n}(1-r(\omega_{\mathbf n}))\,\text{(static mass of mode }\mathbf n) - \int r\rho_{ij}/\omega'^2\,d\omega'$, clamped as in §5.2, so the low-frequency limit (test 1) is unchanged. The budget must close without the clamp acting for every preset box (unit-tested: low-frequency $Z^{cav}$ below $f_{switch}/2$ independent of $f_{switch}$); if it does not, that is a modelling error to report, not a case for the clamp.
- Evaluation: $\rho$ is piecewise linear on segments fine enough to resolve $\text{Re}\,Z^{diff}$ (mutual terms oscillate with period $c/d_{ij}$), and each segment's integral is done in closed form ($\int (a+b\omega')\,s/(\omega'^2+\beta^2)\,d\omega'$ with $\beta^2 = s^2+2\delta s$, Re β > 0: atan/log, principal branches are continuous along the real ω' path for δ > 0).
- Front-loaded drivers: the rear duct two-port of §4.3 is applied to this $Z^{cav}$ at all frequencies (a plane-wave line is causal and passive); above its first cut-on the plane-wave assumption is a documented approximation (§15).
- With cavity modes disabled (`enableCavityModes = false`) the rear load is the lumped $n=0$ term plus the residual mass of the full piston (no discrete modes, no continuum).
- Open and half-open backs use the same construction over the full port set, drivers and opening patches (§5.5). There is no separate open-back blend.

Continuity and causality are unit-tested: the rear-load resistance tracks Re $Z^{diff}$ above $f_{switch}\sqrt2$ within 1 dB (1/3-octave averages), the driver velocity response has no step > 1 dB across the crossover, and the time-domain precursor of $1/(S^2Z^{cav}_{ii}+R_0)$ is < −80 dB (§16 test 6 is the end-to-end check). At these frequencies the cone is mass-controlled and the rear load is a small correction; the main effects of the box above a few kHz enter through panels (phase 4) and the open-back rear field.

### 5.5 Open back and half-open back

The back panel has an opening (area $S_o$, rectangle $w_o\times h_o$ at position $y_o$; fully open: the whole back face). The opening is discretized into $P$ rectangular patches (default 4×4; cost grows as $(N_d+P)^2$ per mode per bin); the cavity problem becomes a multiport: drivers' rear faces + opening patches, using the rigid-wall modal Green's function of §5.2 between all ports (patch-averaged mode shapes), with the opening patches terminated by the **radiation impedance matrix of the patches into the outside** (self term: equivalent baffled piston of equal area; mutual: the baffled-piston mutual of §6.2 with the equal-area radius). The point-source form $j\omega\rho_0e^{-jkd}/(2\pi d)$ is not used: it lacks the piston directivity $2J_1(ka)/ka$ of the self term, and its real part is indefinite above $ka\approx0.3$ (measured on a 4×4 open back: 347 of 349 bins with a negative eigenvalue of $\text{Re}\,Z^{rad}$, against none for the piston form). For a half-open back the opening is cut through the back panel, so each patch also carries the neck mass $j\omega\rho_0 t_{back}/S_{patch}$ (plane-wave, $kt_{back}\ll1$). The truncation residual mass of §5.2 applies to every port pair: same-wall pairs as in §5.2 (driver–driver on the baffle, patch–patch on the back, equal-area radius for a patch's self term), and driver–patch pairs on opposite walls with the point mass $\rho_0/(2\pi d)$. Each is reduced by the static mass of the retained modes and of the continuum (§5.4). The patch's outside radiation impedance does not contain its cavity-side near field; that field is carried by the interior self term of the continuum. The back plane is treated as a rigid baffle around the opening. For a half-open back this is the real back panel. For a fully open back the real flange is only the wall thickness, so this approximation overestimates the opening's radiation mass (flanged vs unflanged end correction, 0.82a vs 0.61a, ≈ 25 %); it is listed in §15. This is the "pressure-release approximation plus radiation impedance of the opening" of the spec, done as a port, so the result is continuous in the opening size from 0 (closed box) to fully open.

**Causal construction for openings.** The port network is treated by the construction of §5.4 applied to every port pair (drivers and patches), with no real-weight blend. For ports $a,b$ the port matrix is

$$G_{ab}(s)=\sum_{\mathbf n}\bigl(1-r(\omega_{\mathbf n})\bigr)\frac{\rho_0c^2}{V}\,\frac{\psi_{\mathbf n,a}\psi_{\mathbf n,b}}{\Lambda_{\mathbf n}}\,\frac{s}{s^2+2\delta_{\mathbf n}s+\omega_{\mathbf n}^2}+\int_0^\infty r(\omega')\,\rho_{ab}(\omega')\,\frac{s}{s^2+2\delta(\omega')s+\omega'^2}\,d\omega'+s\,M^{res}_{ab},$$

with $\rho_{ab}=\tfrac2\pi\,\text{Re}\,Z^{diff}_{ab}$. $Z^{diff}_{aa}$ is the baffled piston of port $a$ (equal area for a patch), and $Z^{diff}_{ab}$ is the baffled-piston mutual of §6.2 at the 3-D distance between the ports (a driver on the baffle, a patch on the back wall at distance $L_z$). The crossover $r$ is the mode-frequency crossover of §5.4, applied to openings as to closed boxes, and $\delta$ and $M^{res}$ are as in §5.2–§5.4 for every pair. The drivers' rear impedance is the Schur complement of the patch terminations, and the patch volume velocities per unit driver volume velocity are

$$Z^{rear}=G_{dd}-G_{dp}(G_{pp}+Z^{rad})^{-1}G_{pd},\qquad U_{patch}=(G_{pp}+Z^{rad})^{-1}G_{pd}\,U_{drv}.$$

The rear duct two-ports of §4.3 are applied to $Z^{rear}$ afterwards, as for closed boxes.

**Causality and passivity.** Every term of $G$ is a damped resonator or a mass whose weight depends on the mode or panel, not on the evaluation frequency. $G$ is therefore analytic for $\text{Re}\,s>0$, with poles at $\text{Re}\,s=-\delta<0$. Its Hermitian part is positive semidefinite: a mode term contributes a rank-one PSD matrix times $2\delta\omega^2/|\omega_{\mathbf n}^2-\omega^2+2j\delta\omega|^2\ge0$, and each $\rho$ is a radiation-resistance matrix. $Z^{rad}$ is positive-real (the baffled-piston form of §6.2). The Schur complement of a passive multiport with a passive termination is positive-real, so $Z^{rear}$ and $U_{patch}$ are causal and passive. No real function of $\omega$ multiplies a model anywhere (§11.2).

**Validity.** The patch resolution (4×4, far-field mutual for $d\gtrsim2a$) limits the accuracy of the emission above $f_{open}$ (§15). It does not affect causality. Below $f_{switch}/\sqrt2$ all weights $r$ are zero, so the rear load and the patch velocities are those of the port model with unit mode weights. That model is continuous with the patch model of this section below $f_{open}/2$ (tolerance and measurement in §16). $f_{open}=c/(4\max(\text{patch size}))$ marks where the patch resolution becomes the limit; it is not a blend boundary.

Physics that emerges: low-frequency front/rear cancellation (dipole), cavity-opening resonances, and the open-back "boxy" peaks, all from geometry.

---

### 5.6 Slanted cabinet (`Layout::L4x12Slant`)

The front baffle is bent at the hinge $y_j=H/2$: the lower half stays in the plane $z=0$, and the upper half leans back by the slant angle $\theta$ (`Cabinet::slantAngleDeg`, $0\le\theta<90^\circ$). The back and side panels keep their planes. At $\theta=0$ every formula of this section reduces to the rectangular box of §5.2–§5.4 (same modes, same $Z^{cav}$, same radiation), and the slanted code path is checked against that box (§16 rows 25–28 and 34). Scope: closed back, no panels, layout `L4x12Slant` only (§5.6.7).

**5.6.1 Geometry.** In the cabinet frame of §0 the outer baffle is

$$z_{out}(y)=\begin{cases}0, & 0\le y\le H/2,\\ -(y-H/2)\tan\theta, & H/2\le y\le H,\end{cases}$$

with outward normal $\hat n_u=(0,\sin\theta,\cos\theta)$ and up-slope tangent $\hat t=(0,\cos\theta,-\sin\theta)$ on the upper half, so that $\hat x\times\hat t=\hat n_u$. The top panel is horizontal at $y=H$ and its front edge lies at $z=-(H/2)\tan\theta$; the back panel is at $z=-D$; the side panels are at $x=0$ and $x=W$. The internal dimensions are $L_x=W-2t_w$, $L_y=H-2t_w$ and $L_z=D-t_b-t_{back}$, the bounding box of the cross-section. The internal cross-section $\Omega$ in the $(y,z)$ plane is the pentagon with vertices

$$Q_1=(t_w,\,-t_b),\quad Q_2=\Bigl(\tfrac H2-t_b\tan\tfrac\theta2,\,-t_b\Bigr),\quad Q_3=\Bigl(H-t_w,\,-\bigl(\tfrac H2-t_w\bigr)\tan\theta-\tfrac{t_b}{\cos\theta}\Bigr),$$
$$Q_4=\bigl(H-t_w,\,-(D-t_{back})\bigr),\quad Q_5=\bigl(t_w,\,-(D-t_{back})\bigr).$$

$Q_2$ is where the inner face of the lower baffle meets the inner face of the upper baffle (the outer plane moved by $t_b$ along $-\hat n_u$), and $Q_3$ is where the upper inner face meets the inner face of the top. The interior angles are $\pi/2$ at $Q_1$, $Q_4$, $Q_5$, $\pi-\theta$ at $Q_2$ and $\pi/2+\theta$ at $Q_3$, so $\Omega$ is convex. The geometry is admissible only if $H/2-t_b\tan(\theta/2)>t_w$ and $z_{Q_3}>z_{Q_4}$; otherwise it is refused (§5.6.7).

In the internal frame of §5.1, $x'=x-t_w$, $y'=y-t_w$, $z'=-(z+t_b)$ (so $z'=0$ on the inner face of the lower baffle and $z'=L_z$ on the inner face of the back), $\Omega$ has vertices $(0,0)$, $(L_{y2},0)$, $(L_y,h_3)$, $(L_y,L_z)$, $(0,L_z)$, where

$$L_{y2}=\tfrac H2-t_w-t_b\tan\tfrac\theta2,\qquad h_3=\bigl(\tfrac H2-t_w\bigr)\tan\theta+t_b\Bigl(\tfrac1{\cos\theta}-1\Bigr).$$

It is the rectangle $[0,L_y]\times[0,L_z]$ with one right triangle removed, so

$$A_\Omega=L_yL_z-\tfrac12\,(L_y-L_{y2})\,h_3,\qquad V_{box}=L_x\,A_\Omega,\qquad S_{int}=2A_\Omega+L_x\,P_\Omega,$$

with $P_\Omega$ the perimeter of $\Omega$, and $V_{net}=V_{box}-\sum_iV_{drv,i}-V_{brace}$ as in §5.1. At $\theta=0$, $h_3=0$ and $A_\Omega=L_yL_z$.

**5.6.2 Cross-section modes and discretisation.** Let $\Phi_m$, $m=0,1,\dots$, be the Neumann eigenfunctions of $\Omega$ in the internal frame:

$$\nabla_T^2\Phi_m+\kappa_m^2\Phi_m=0\ \text{in }\Omega,\qquad \partial_\nu\Phi_m=0\ \text{on }\partial\Omega,\qquad \frac1{A_\Omega}\int_\Omega\Phi_m\Phi_{m'}\,dA=\delta_{mm'},$$

with $0=\kappa_0<\kappa_1\le\kappa_2\le\cdots$. Every corner of $\Omega$ is convex, so there is no corner singularity and standard finite-element convergence applies. The rigid-wall modes of the slanted box are, for $\mathbf n=(n_x,m)$ with $n_x\ge0$,

$$\Psi_{\mathbf n}=\cos\frac{n_x\pi x'}{L_x}\,\Phi_m(y',z'),\qquad \omega_{\mathbf n}=c\sqrt{\kappa_m^2+\Bigl(\frac{n_x\pi}{L_x}\Bigr)^2},\qquad \Lambda_{\mathbf n}=\frac1{V_{box}}\int\Psi_{\mathbf n}^2\,dV=\frac1{\varepsilon_{n_x}}.$$

At $\theta=0$, $\Phi_m=\sqrt{\varepsilon_{n_y}\varepsilon_{n_z}}\cos(n_y\pi y'/L_y)\cos(n_z\pi z'/L_z)$ and $\kappa_m^2=(n_y\pi/L_y)^2+(n_z\pi/L_z)^2$. Here $\Lambda_{\mathbf n}$ is the volume mean of $\Psi_{\mathbf n}^2$. §5.2 writes the unscaled cosine modes with $\Lambda_{\mathbf n}=1/(\varepsilon_{n_x}\varepsilon_{n_y}\varepsilon_{n_z})$. The two forms give the same $\bar\Psi_i\bar\Psi_j/\Lambda_{\mathbf n}$, so §5.2 is reproduced term by term.

*Mesh.* $\Omega$ is meshed by a shear-mapped quadrilateral grid: $n_y$ columns with nodes at $y'_k$ (including $y'=L_{y2}$) and $n_z$ rows $z'_{kj}=z_{low}(y'_k)+\frac{j}{n_z}\bigl(L_z-z_{low}(y'_k)\bigr)$, where $z_{low}=0$ for $y'\le L_{y2}$ and $z_{low}$ rises linearly to $h_3$ at $y'=L_y$. Each quadrilateral is split into two triangles that carry six-node quadratic (P2) Lagrange elements. The mesh rule is: element edge length $h\le\lambda_1/10$, with $\lambda_1=c/f_1$ and $f_1=f_s\sqrt2$. The P2 nodes are spaced $h/2$ along each edge, so there are at least 20 per wavelength at the top of the crossover (§5.4). The first rule, $h\le\lambda_1/5$, met the band criterion of §16 row 26 (0.008 dB) but not its pointwise one: a κ error of $5.8\cdot10^{-4}$ near 2.8 kHz shifted the high-Q peaks of $Z_{12}$ by $3.4\cdot10^{-2}\max\lvert Z^{ref}_{11}\rvert$. At $\lambda_1/10$ it is $2.4\cdot10^{-3}$, at about four times the cross-section cost (0.65 s instead of 0.16 s for the 4×12 at 48 kHz). The accuracy this rule delivers is measured in §16 rows 25–27, not assumed.

*Eigenproblem.* The stiffness $K$ and consistent mass $M$ are assembled from exact element integrals (a 3-point rule for $K$, a 6-point rule exact to degree 4 for $M$). The generalised problem $K\phi=\kappa^2M\phi$ is solved for all $\kappa\le\kappa_{max}=2\pi f_1/c$, with $\phi^{T}M\phi=A_\Omega$. Completeness is checked by Sylvester's law of inertia: the number of eigenvalues returned must equal the number of negative pivots of $K-\kappa_{max}^2M$.

*Modes above $f_1$.* For $f_{\mathbf n}>f_1$ the crossover weight is $r=1$, so these modes have zero weight in §5.2 and §5.4, both in the modal sum and in the static-mass subtraction. They are not computed; the continuum and the residual of §5.4 carry them.

**5.6.3 Driver coupling.** Driver $i$ has its outer centre $\mathbf C_i=(x_i,\,y_i,\,z_{out}(y_i))$ on the outer baffle, its axis $\hat n_i$ ($\hat z$ on the lower half, $\hat n_u$ on the upper half) and in-plane axes $\hat x$ and $\hat t_i$ ($\hat t_i=\hat y$ on the lower half). The layout `L4x12Slant` uses the driver positions of `L4x12` (rows at $y=H/2\pm0.155$ m), so its upper row lies on the tilted plane. The rear face of driver $i$ is the disk of radius $a_i$ of §5.2, in the inner plane through $\mathbf C_i^{in}=\mathbf C_i-t_b\hat n_i$:

$$\mathbf P(r,\varphi)=\mathbf C_i^{in}+r\cos\varphi\,\hat x+r\sin\varphi\,\hat t_i,\qquad \bar\Psi_{\mathbf n,i}=\frac1{\pi a_i^2}\int_0^{a_i}\!\!\int_0^{2\pi}\Psi_{\mathbf n}\bigl(\mathbf P(r,\varphi)\bigr)\,d\varphi\,r\,dr,$$

where $\Psi_{\mathbf n}$ at a point is the FE interpolant of §5.6.2 and the disk quadrature is that of §5.2. The disk must lie in $\Omega$ (§5.6.7). The formula of §5.2 for $Z^{cav}_{ij}$ then applies with these $\bar\Psi$ and the $\Lambda_{\mathbf n}$ above; the residual masses use the 3-D distance between rear-face centres.

**5.6.4 Losses.** The wall admittance is the same on every wall, as in §5.3. The two side panels ($x'=0$ and $x'=L_x$, where $\cos^2=1$) each give $\int_\Omega\Phi_m^2\,dA=A_\Omega$. The lateral walls, $\partial\Omega\times[0,L_x]$, give $(L_x/\varepsilon_{n_x})\oint_{\partial\Omega}\Phi_m^2\,ds$. Hence

$$\delta_{\mathbf n}=\frac{c}{2\Lambda_{\mathbf n}V_{box}}\,\text{Re}\,\beta\oint\Psi_{\mathbf n}^2\,dS=\frac{c\,\text{Re}\,\beta}{2V_{box}}\Bigl[2\varepsilon_{n_x}A_\Omega+L_x\oint_{\partial\Omega}\Phi_m^2\,ds\Bigr]\ \ (+\,\delta_{air}),$$

with the boundary integral by a 3-point Gauss rule on each boundary element edge (exact for $\Phi_m^2$ on a P2 edge, a quartic). For the rectangle the bracket is $2\varepsilon_{n_x}L_yL_z+2L_x(\varepsilon_{n_y}L_z+\varepsilon_{n_z}L_y)$, and the formula reproduces the cosine-mode damping of §5.3.

**5.6.5 Truncation, residual and continuum.** §5.2 and §5.4 apply with $V=V_{box}$, $S=S_{int}$, and the 3-D distances of §5.6.3. The modal sums carry the weights $1-r(\omega_{\mathbf n})$, which vanish for every mode not computed (§5.6.2), so the computed set is exact for those sums.

**5.6.6 Front radiation.**

(a) *Driver frames.* Each driver's waveguide (§4), its Rayleigh integral and its cross paths (§8.1) are evaluated in its own frame: origin $\mathbf C_i$, rotation $R_i=[\hat x\ \hat t_i\ \hat n_i]$. A field point enters as $\mathbf x_\ell=R_i^{T}(\mathbf x-\mathbf C_i)$, and the aperture is the plane $z_\ell=0$ with normal $+z_\ell$. The infinite-baffle assumption of §8.1 applies per plane, and points behind a driver's plane are handled by that driver's rule in §8.1. The mic pose is defined in the frame of its referenced driver (§10). For a single-plane cabinet $R_i=I$ and nothing changes.

(b) *Edges.* §8.4 applies to each straight segment of the front outline, with the faces and exterior angles of its table.

(c) *Mutual front radiation between planes.* For drivers on different planes, §6.2 is replaced by

$$Z^{fm}_{ij}=\frac{j\omega\rho_0}{2\pi d_{ij}}\,e^{-jkd_{ij}}\,D_i\,D_j,\qquad D_k=\begin{cases}\dfrac{2J_1(ka_k s_k)}{ka_k s_k}, & c_k\ge0,\\[1.2ex] 0, & c_k<0,\end{cases}\qquad c_k=\hat n_k\cdot\hat u_k,\quad s_k=\sqrt{1-c_k^2},$$

where $k\in\{i,j\}$, $\hat u_i=\hat d_{ij}$ and $\hat u_j=-\hat d_{ij}$ are the unit vectors from each driver toward the other, $d_{ij}=|\mathbf C_j-\mathbf C_i|$ and $\hat d_{ij}=(\mathbf C_j-\mathbf C_i)/d_{ij}$. $c_k<0$ means the other driver lies behind the plane of driver $k$, so $Z^{fm}_{ij}=0$ if either driver lies behind the other's plane. In the infinite-baffle model the coupling then has to pass the hinge, and it is omitted (§15 item 29). Each $c_k$ is taken from driver $k$ toward the other driver, so swapping $i$ and $j$ leaves $D_i$ and $D_j$ unchanged and $Z^{fm}$ is reciprocal. For coplanar drivers ($c_i=c_j=0$, $s_i=s_j=1$) it reduces to §6.2.

**5.6.7 Admissibility and refusals.** The following raise `std::invalid_argument` when the configuration is validated: (i) an open or half-open back with the slant (the opening patches of §5.5 are not built on the prism); (ii) `enablePanels` with the slant (§9 is not built on the prism); (iii) a nonzero `slantAngleDeg` with a layout other than `L4x12Slant`; (iv) $\theta\notin[0^\circ,90^\circ)$, or an inadmissible $\Omega$ (§5.6.1); (v) a driver whose cutout (its outer radius) crosses the hinge line $y=H/2$, or whose rear disk (§5.6.3) is not inside $\Omega$.

**5.6.8 Checks.** §16 rows 25–35. The hinge wedge's zero at $\theta=0$ and its match to the GTD coefficient at a tilt are row 30.

---

## 6. Coupled solution per frequency

### 6.1 Per-driver reduction

For driver $i$ with $M+1$ structural modes, modal velocity vector $\mathbf a_i$:

$$\big[\text{diag}(Z_n) + Z^{f}_i\big]\mathbf a_i = B\ell\,I_i\,\boldsymbol\phi_{vc} + \mathbf q\,P^{r}_i - \mathbf q\,P^{f,mut}_i$$

- $Z^f_i$: front waveguide modal load (§4.2), full matrix.
- $P^r_i$: rear pressure at driver $i$ (uniform over the cone's back; it is a disk average): $P^r_i = -\sum_j Z^{rear}_{ij} Q_j$, where $Q_j = \mathbf q^T\mathbf a_j$ is driver $j$'s front volume velocity (the rear sees $-Q_j$). $Z^{rear}$ = cavity (§5.2–5.5), including the rear duct (§4.3) for front-loaded drivers.
- $P^{f,mut}_i = \sum_{j\ne i} Z^{fm}_{ij} Q_j$: front mutual radiation between drivers (§6.2).

Let $\mathbf A_i = (\text{diag}(Z_n)+Z^f_i)^{-1}$ (one LU of size ≤ 26, two right-hand sides). Define scalars $\alpha_i = \mathbf q^T\mathbf A_i\boldsymbol\phi_{vc}$, $b_i = \mathbf q^T\mathbf A_i\mathbf q$, $c_i = \boldsymbol\phi_{vc}^T\mathbf A_i\boldsymbol\phi_{vc}$, and $\alpha'_i=\boldsymbol\phi_{vc}^T\mathbf A_i\mathbf q$ ($=\alpha_i$ when $Z^f$ is symmetric, which reciprocity guarantees). The net pressure opposing forward motion of driver $i$ is $P_i = P^{f,mut}_i - P^r_i = \sum_j (Z^{fm}_{ij} + Z^{rear}_{ij})Q_j \equiv \sum_j Z^{ac}_{ij}Q_j$ (with $Z^{fm}_{ii}=0$; the self front load is already inside $\mathbf A_i$), so $Q_i = B\ell\,\alpha_i I_i - b_i P_i$ and $v_{vc,i} = B\ell\,c_i I_i - \alpha'_i P_i$, giving

$$\mathbf Q = \big(\mathbf 1 + \text{diag}(b)\,\mathbf Z^{ac}\big)^{-1}\text{diag}(B\ell\,\alpha)\,\mathbf I,$$

$$\mathbf V = \Big[\text{diag}\big(Z_e + (B\ell)^2c\big) - \text{diag}(B\ell\,\alpha')\,\mathbf Z^{ac}\big(\mathbf 1+\text{diag}(b)\mathbf Z^{ac}\big)^{-1}\text{diag}(B\ell\,\alpha)\Big]\mathbf I \equiv \mathbf Z^{drv}\,\mathbf I.$$

$\mathbf Z^{drv}$ ($N_d\times N_d$) is the electrical impedance matrix of all drivers *in the cabinet*, including box loading and mutual coupling. Its trace terms are what the impedance plot shows (§13).

### 6.2 Front mutual radiation

Between driver apertures $i\ne j$ at centre distance $d_{ij}$: $Z^{fm}_{ij} = \frac{j\omega\rho_0}{2\pi d_{ij}}e^{-jkd_{ij}}\,\frac{2J_1(ka_i)}{ka_i}\frac{2J_1(ka_j)}{ka_j}$ (baffled point-source approximation with piston directivity at grazing incidence). Valid for $d_{ij} \gtrsim 2a$ (true for all standard layouts); the baffle is treated as infinite for this term (edges are a second-order correction to a second-order effect). For drivers on the two planes of a slanted cabinet the rule of §5.6.6(c) replaces the in-plane factors; it reduces to the formula above for coplanar drivers.

### 6.3 Electrical network

Wiring: parallel, series, series-parallel (2+2), or custom (adjacency list). Modified nodal analysis with the voltage source $E$, $Z_s$, and the driver block $\mathbf V=\mathbf Z^{drv}\mathbf I$ gives $\mathbf I$ per volt. Then $\mathbf Q$, $\mathbf a_i$ (back-substitution), aperture modal velocities $\mathbf u^{ap}_i = T_i\mathbf a_i$, rear port volume velocities, and (phase 4) panel velocities.

Per-frequency cost: $N_d$ LUs of size ≤ 26 + one $N_d\times N_d$ solve; for a 4×12 ≈ 0.1 MFLOP, i.e. < 5 ms for 16 k bins.

---

## 7. (reserved: room — off, not planned before phase 5)

---

## 8. Radiation to the microphone

### 8.1 Rayleigh integral from the aperture, near-field

For a field point $\mathbf x$ in front of the baffle, each driver's aperture plane (baffled, §8.4 for edges) radiates

$$p(\mathbf x) = \frac{j\omega\rho_0}{2\pi}\int_{A} u_z(\mathbf y)\,\frac{e^{-jkR}}{R}\,dA,\qquad R = |\mathbf x-\mathbf y|,$$

with $u_z = \sum_m u^{ap}_m\psi_m(r)$. No far-field approximation is made; close distances (0–10 cm) are evaluated directly.

**Driver frames.** Each driver's Rayleigh integral, waveguide and cross paths are evaluated in that driver's own frame (§5.6.6(a)). For a cabinet whose front is one plane the frame is the cabinet frame, and the formulas above are written in it.

**Discretization.** Rings in $r$ × azimuthal segments; the azimuthal count per ring is chosen adaptively so the path-length variation across a patch is $<\lambda_{min}/8$ (one segment when the mic is on the axis). The integral is evaluated **in the time domain as a delay histogram**: each patch contributes an impulse $w_i\,\delta(t-R_i/c)/R_i$ for each aperture mode $m$; impulses are written with a band-limited fractional-delay kernel (Kaiser-windowed sinc, 32 taps, at $2\times$ the output rate), then one FFT per $(i,m)$ gives $G_{i,m}(\omega)$ exactly up to the kernel bandwidth. Multiplying by $j\omega\rho_0/(2\pi)$ completes the Rayleigh integral. This is exact (not an interpolation) and costs O(patches × kernel + FFT).

**Mic inside a waveguide** (on or behind a driver's aperture plane, within its aperture radius): that driver's field is the interior field of §4.2 instead, and no other driver reaches the capsule except through that driver's mouth (cross paths, below). Behind the plane but outside every waveguide, the baffle shields the capsule from that driver: its direct path is zero, its edge diffraction is not added, and the engine warns that the field is not modelled.

**Cross paths.** The mouth of the holding driver $i$ is its disc of radius $a_i$ in its baffle plane. Each other driver $j$ contributes the disc average of its own Rayleigh integral over that mouth, $\bar p_{ij}=\sum_q w_q\,p_j(\mathbf y_q)$ with $\sum_q w_q=1$ (6 Gauss–Legendre radial nodes × 12 azimuths). The mouth points lie on the plane of disc $j$ (coplanar drivers) or in front of it, so $p_j$ is taken at the on-plane limit described below. The disc average is carried inward as a plane wave: a capsule quadrature point at depth $\Delta$ below the mouth sees the inward wave $e^{-jk\Delta}$, and its gradient along the capsule axis is $\frac{1}{jk}\hat{\mathbf m}\cdot\nabla p=\hat m_z\,p$. The first-order pattern of §8.2 then gives, per unit $U_j$,

$$\sum_q w_q\,\bigl(\alpha+(1-\alpha)\hat m_z\bigr)\,e^{-jk\Delta_q}\,\bar p_{ij}.$$

When every point of the capsule disc is at the same depth $\Delta$ below the mouth (a disc parallel to the mouth, as on the axis), the sum collapses exactly to one phasor, $\bigl(\sum_q w_q(\alpha+(1-\alpha)\hat m_z)\bigr)e^{-jk\Delta}\,\bar p_{ij}$. This is an identity, not an approximation: the engine uses it when the depths agree to $10^{-12}$ m and keeps the sum otherwise, so the per-bin cost no longer grows with the number of capsule points.

The plane-wave carry and the disc average are the only approximations of this path. No standing wave in the duct, no radiation load at the mouth and no edge diffraction of the other drivers are included (§15 item 27). If driver $j$'s plane lies in front of the mouth, its field does not exist there, and its path is omitted with a warning.

**On-plane limit.** A field point on the plane of a disc but outside it is the limit $d\to0^+$ of the Rayleigh integral. The integrand is bounded there and the integral is continuous across the plane, so the value is that limit. For $d=0$ the radial rings are refined toward the point's radius (annulus width $\min(h_{max},(\rho_0-r)/4)$), which resolves the integrand and ends the ring construction. Points on the disc itself, and points behind the plane, are refused.

Validity: the Rayleigh integral is exact for a planar velocity distribution in an infinite rigid baffle. The finite baffle is accounted for by §8.4. The aperture plane is planar by construction, so the cone's depth is handled exactly by the waveguide rather than approximately by "Rayleigh with depth". The cross paths of the close mic are plane-mode fields: they are valid below the first cut-on of the mouth, $f_c=1.8412\,c/(2\pi a_i)\approx 0.72$ kHz for $a=0.14$ m, and only with the carry and omissions stated above (§15 item 27).

### 8.2 Gradient (for the microphone)

The pressure-gradient part of the mic needs $\hat{\mathbf m}\cdot\nabla p$ along the capsule axis $\hat{\mathbf m}$. Per patch,

$$\frac{1}{jk}\hat{\mathbf m}\cdot\nabla p_i = -p_i\left(1+\frac{1}{jkR_i}\right)(\hat{\mathbf m}\cdot\hat{\mathbf R}_i),$$

so a second delay histogram with weights $(\hat{\mathbf m}\cdot\hat{\mathbf R}_i)/R_i$ and a third with $(\hat{\mathbf m}\cdot\hat{\mathbf R}_i)/R_i^2$ (later multiplied by $c/(j\omega)$) produce the exact near-field gradient. At $\omega\to0$ the $j\omega\rho_0\cdot c/(j\omega)=\rho_0c$ product is finite. **Proximity effect emerges here** — it is not a separate curve.

### 8.3 Multiple drivers

All drivers' contributions are summed with their own geometry; the delays between drivers (e.g. 4×12 diagonal neighbours ≈ 0.4–0.5 m) give the comb filtering naturally.

### 8.4 Baffle edge diffraction

The front baffle is finite. Its edges are 90° exterior wedges (exterior angle $\theta_W = 3\pi/2$). First-order diffraction uses the **edge-source / BTM model** (Svensson, Fred & Vanderkooy 1999):

$$p_{diff}(\mathbf x,t) = -\frac{\nu}{4\pi}\int_{edge}\delta\!\left(t-\frac{m(z)+l(z)}{c}\right)\frac{\beta(z)}{m(z)\,l(z)}\,dz\times(\text{source strength}),\quad \nu=\pi/\theta_W,$$

$$\beta = \sum_{\pm\pm}\frac{\sin\big(\nu(\pi\pm\theta_S\pm\theta_R)\big)}{\cosh(\nu\eta)-\cos\big(\nu(\pi\pm\theta_S\pm\theta_R)\big)},\quad \eta=\cosh^{-1}\frac{ml+(z-z_S)(z-z_R)}{r_Sr_R}.$$

$\beta$ is frequency-independent, so the edge integral is again a delay histogram (same machinery as §8.1). The source is the driver aperture represented as a point at its centre on the wedge face (handled with the standard "source on the face" factor), weighted in frequency by the aperture's radiation toward the edge (grazing directivity $2J_1(ka)/(ka)$ for mode 0; per-mode directivity for higher aperture modes). Baffle W/H and the driver's position on it set all path lengths and angles; the baffle step (half-space → full-space, 6 dB at low frequency for a distant mic) and edge ripple emerge.

**Generic wedges (slanted cabinet, §5.6.6(b)).** The formula holds for any exterior angle $\theta_W$, with $\nu=\pi/\theta_W$ and each wedge's own face normals. The front outline of a slanted closed box is the set of straight wedges in the table below (cabinet frame, §5.6.1).

| Edge | Location | $\theta_W$ |
|---|---|---|
| Bottom front | $y=0$, $z=0$, $0\le x\le W$ | $3\pi/2$ |
| Side, lower part | $x=0$ and $x=W$, $0\le y\le H/2$ | $3\pi/2$ |
| Hinge junction | $y=H/2$, $z=0$, $0\le x\le W$ (the two baffle planes meet) | $\pi+\theta$ |
| Side, upper part | $x=0$ and $x=W$, $H/2\le y\le H$ | $3\pi/2$ |
| Top front | $y=H$, $z=-(H/2)\tan\theta$, $0\le x\le W$ | $3\pi/2-\theta$ |

The top-front exterior angle is $3\pi/2-\theta$ because the box's interior angle there is $\pi/2+\theta$. At $\theta=0$ the hinge is a flat baffle ($\nu=1$), and its BTM coefficient $\beta$ vanishes identically (§16 row 30). For $\theta>0$ it is a salient (convex) edge of the same kind as the box edges, with exterior angle $\pi+\theta$ and $\nu=\pi/(\pi+\theta)$; every driver's direct field is diffracted by it at first order (item 8 of §15).

**Summed form.** The edge integral is linear in the field point and its weight, so the terms of every capsule quadrature point of §10 are summed before any transform. Each edge point of each term deposits its impulse once into three sequences on the internal time axis (rate $2f_s$): the pressure sequence with weight $w$, and two gradient sequences with weights $-w\,(\hat{\mathbf m}\cdot\hat{\mathbf l})$ and $-w\,(\hat{\mathbf m}\cdot\hat{\mathbf l})/l$, where $\hat{\mathbf l}$ points from the edge point to the field point. Each impulse is a Kaiser-windowed sinc (Kaiser parameter 7.857, 35 taps: $\pm17$ internal samples about the nearest sample), the band-limited fractional-delay scheme of §8.1 with the edge's own window. A front edge of length $L$ is split into $\lceil L/h\rceil$ uniform cells (midpoint rule), where $h=\max\{\lambda(f_s/2)/4,\ 2\ \text{mm}\}$ depends on the sample rate only. The sequences therefore hold nothing that depends on the grid, and one sum serves every aliasing pass (§11.4) of its sample rate. For a grid, each sequence is folded onto a circular buffer of $2N_{fft}$ samples and transformed once; the DFT of the folded buffer equals the DTFT at the grid frequencies, so the fold is exact. With $P$, $A$, $B$ the three transforms, the spectra are $p=G\,j\omega\rho_0P$ and $g=G\,(j\omega\rho_0A+\rho_0c\,B)$. The grazing directivity $G$ is applied once per bin, and the gradient's $1/(jk)=c/(j\omega)$ factor turns $B$ into $\rho_0c\,B$, which is finite as $\omega\to0$ (§8.2). Three transforms per sum and grid serve any number of field points.

Normalization: the source strength is that of the free monopole of §8.1, $e^{-jkR}/(4\pi R)$ per unit, so the prefactor above carries an extra $1/(4\pi)$ relative to the bare BTM kernel; it is fixed independently by the GTD (Keller) wedge-coefficient limit in the tests.

Validity: first-order diffraction only. Second-order (edge-to-edge) is included only for rear paths (§8.5). First-order BTM is exact for a single wedge but not for a closed box: the low-frequency limit of a far on-axis baffle step comes out ≈ −7.3 dB instead of the exact −6.0 dB (measured, 0.5 m square face; the missing part is carried by edge-to-edge paths). For close mics the diffracted field is ≈ 20–40 dB below the direct field and the model's accuracy there is irrelevant; for distant mics it matters and is good to within the first-order assumption.

### 8.5 Rear radiation (open / half-open)

The opening patches' volume velocities (§5.5) are point sources on the back face. A mic in front has no line of sight to them: the paths go over the back edge, along a side/top/bottom wall, and over the front edge. **Second-order BTM** (edge-to-edge, Svensson's discrete formulation) computes these; the histogram method keeps cost linear in (edge points)², with edge points ≤ 32 per edge → ≲ 10⁴ contributions per patch group, precomputed per geometry and mic pose. The contributions of one patch, summed over the capsule quadrature points with their weights (§10), form one time-domain sum (§8.4). The sum is built when the L3 entry is first computed in a render (§12.1) and is reused by every aliasing pass of that render. The emission is the patch volume velocity of §5.5 (the port network including its continuum), propagated to the microphone by the same transfer: $p_{rear}(s)=\sum_p U_{patch,p}(s)\,T_p(s)$, one causal expression at every frequency. There is no statistical source and no blend. The diffuse-field share $\tau_o=S_o/(S_o+\sum_w\alpha_wS_w)$ (Kuttruff), which a statistical source would use, is what the continuum should reproduce, because the openings' outside conductance and the walls' absorption divide the interior energy in that ratio. Its agreement is checked in §16 rather than assumed. Result: dipole cancellation at LF and the path-length comb that makes open backs sound open.

### 8.6 Grille cloth

A limp porous sheet with flow resistance $R_g$ (Pa·s/m) and surface mass $m_g$ (kg/m²): normal-incidence transmission $\tau(\omega) = \left[1+\frac{Z_g}{2\rho_0c}\right]^{-1}$, $Z_g = \left(R_g^{-1}+(j\omega m_g)^{-1}\right)^{-1}$. Applied only to contributions reaching field points in front of the grille plane. Typical grille cloth: $R_g\approx 20$–$100$ Pa·s/m → $|\tau|$ within 0.1–0.5 dB of unity. Default off; honestly tiny.

---

## 9. Panels (phase 4)

Panels are active only with `ModelOptions::enablePanels` (default off). With it off no panel code runs and the output is the rigid-walled model of §§5–8, bit-identical to phase 3 (test `[panel][gate]`). Time convention $e^{+j\omega t}$, $k=\omega/c$, $\rho_0$ air density.

### 9.0 Walls and frame

The cavity frame is that of §5.1: $x\in[0,L_x]$, $y\in[0,L_y]$, $z'\in[0,L_z]$, with $z'=0$ at the inner face of the baffle and $z'=L_z$ at the inner face of the back. Six walls bound the cavity. Each is a plate of size $a\times b$ and thickness $h$, with plate coordinates $(u,v)$ and displacement $\xi$ positive away from the cavity:

| Wall | Cavity face | $(u,v)$ | $a\times b$ | $h$ |
|---|---|---|---|---|
| baffle | $z'=0$ | $(x,y)$ | $L_x\times L_y$ | $t_b$ |
| back | $z'=L_z$ | $(x,y)$ | $L_x\times L_y$ | $t_{back}$ |
| left, right | $x=0$, $x=L_x$ | $(y,z')$ | $L_y\times L_z$ | $t_w$ |
| bottom, top | $y=0$, $y=L_y$ | $(x,z')$ | $L_x\times L_z$ | $t_w$ |

Cutouts: the baffle has a circular cutout of radius $a_{cut}$ (`mounting.cutoutRadius`) at each driver centre (§4.3). A half-open back has a rectangular cutout for each opening of §5.5. A fully open back has no back plate. Other walls have no cutouts.

### 9.1 Plates

Each wall is an orthotropic Kirchhoff plate, face grain along $u$ ($E_x$) and across it along $v$ ($E_y$):

$$D_x=\frac{E_xh^3}{12(1-\nu_{xy}\nu_{yx})},\quad D_y=\frac{E_yh^3}{12(1-\nu_{xy}\nu_{yx})},\quad \nu_{yx}=\nu_{xy}\frac{E_y}{E_x},\quad D_1=\nu_{xy}D_y,\quad D_k=\frac{G_{xy}h^3}{12},\quad H=D_1+2D_k .$$

The free-vibration equation is $D_x w_{uuuu}+2H\,w_{uuvv}+D_y w_{vvvv}+m_s\ddot w=0$. $H$ is the twisting rigidity (called $D_{xy}$ in earlier drafts). The surface mass is $m_s=\rho h+m_{tolex}$ (§9.3) and the loss factor is $\eta_k=\eta_{mat}+\Delta\eta_{tolex}$. Material presets and their sources are in `physics/materials.hpp`.

The boundary is simply supported (default) or clamped on all four edges (`Cabinet::panelBoundary`). Real joints lie between these two (§15). The Ritz–Galerkin basis is the product $X_p(u)Y_q(v)$, $1\le p,q\le N_b$, with $N_b=$ `kPanelBasisCount` $=6$. Every basis function vanishes on the edges. For $w=0$ on the whole boundary, $\int w_{uu}w_{vv}=\int w_{uv}^2$, so the twisting term enters as $2H$ and the bilinear form separates:

$$\mathbf K = D_x\,\Xi_u\otimes M_v + D_y\,M_u\otimes \Xi_v + 2H\,G_u\otimes G_v,\qquad \mathbf M = m_s\,M_u\otimes M_v,$$

with the one-dimensional Gram matrices $M=\int XX$, $G=\int X'X'$, $\Xi=\int X''X''$ by Gauss–Legendre quadrature (at least 32 points). The modes solve $\mathbf K c=\omega^2\mathbf M c$.

- Simply supported: $X_p=\sin(p\pi u/a)$. The basis diagonalises the problem exactly: $\omega_{pq}^2=\frac{\pi^4}{m_s}\big[D_x(p/a)^4+2H(p/a)^2(q/b)^2+D_y(q/b)^4\big]$.
- Clamped: $X(u)=\cosh\beta u-\cos\beta u-\sigma(\sinh\beta u-\sin\beta u)$, $\sigma=\frac{\cosh\beta a-\cos\beta a}{\sinh\beta a-\sin\beta a}$, with $\cos\beta a\cosh\beta a=1$. The first six roots are $\beta_pa=4.730041,\ 7.853205,\ 10.995608,\ 14.137168,\ 17.278760,\ 20.420352$ (Blevins 1979, clamped–clamped beam; Leissa 1969, NASA SP-160).

Cutouts. The Ritz integrals run over the wall minus its cutouts with the same basis: the exact rectangle integrals minus the cutout integrals. Each cutout is subtracted with its own quadrature, not with a mask on the plate grid: a circular cutout by Gauss–Legendre in the radius (24 nodes) and uniform in the angle (96 nodes, periodic), a rectangular opening by tensor Gauss–Legendre (32 nodes per direction). The hole edge is therefore resolved to the quadrature accuracy for any radius. The same nodes with negative weights form the signed quadrature of §9.2. On a hole the identity does not hold, so the cutout integrals use the full energy density (both second-derivative products and the twisting term). Hole edges are free (natural conditions), and the basis satisfies the outer conditions. The computed frequencies are therefore Rayleigh–Ritz upper bounds for the perforated plate. The basis does not resolve the stress field around a large hole, so the bound need not be tight for the lowest modes (§15). Driver frames and their stiffness are not modelled. A cutout that is not inside its wall is an error and is not clipped.

Mass normalisation: $\int_{wall\setminus cut} m_s w_k^2\,dA=1$. Only plate modes with $f_k\le f_c$ enter the coupling (§9.2).

### 9.2 Fluid–structure coupling

**Coupling sets.** The sets are fixed by frequency and do not depend on $\omega$: cavity modes $\mathbf n$ of §5.2 with $f_{\mathbf n}\le f_c$, including $\mathbf n=0$; plate modes with $f_k\le f_c$; $f_c=$ `kPanelCouplingMaxHz` $=2$ kHz. The modal weights $w_{\mathbf n}=1-r(f_{\mathbf n})$ (§5.4) and damping $\delta_{\mathbf n}$ (§5.3) are those of the cavity. Modes above $f_c$ stay in the cavity model but do not couple to the walls (§9.7).

**Modal Green's function.** For $\mathbf n\ne0$, with $\Lambda_{\mathbf n}=1/(\varepsilon_{n_x}\varepsilon_{n_y}\varepsilon_{n_z})$ as in §5.2 and $V_{box}$ the box volume used by the modal terms (§5.3):

$$G_{\mathbf n}(\omega)=\frac{j\omega\rho_0c^2\,w_{\mathbf n}}{\Lambda_{\mathbf n}V_{box}\,(\omega_{\mathbf n}^2-\omega^2+2j\delta_{\mathbf n}\omega)} .$$

The $\mathbf n=0$ term is the net-volume compliance $G_0=\rho_0c^2/\big(V_{eff}(2\delta_0+j\omega)\big)$, with the complex $V_{eff}$ of §5.3. This equals the $\mathbf n=0$ limit of the expression above with $V_{box}\to V_{eff}$.

**Coupling integrals.** On each wall the cavity mode is $\Psi_{\mathbf n}=\sigma\cos\cdot\cos$ in the wall's plate coordinates. The in-plane indices are $(n_x,n_y)$ for the baffle and back, $(n_y,n_z)$ for left and right, and $(n_x,n_z)$ for bottom and top. The factor is $\sigma=1$ at the near face ($z'=0$, $x=0$, $y=0$) and $\sigma=(-1)^{n_\perp}$ at the far face. Define

$$S_{\mathbf nk}=\int_{wall\setminus cut} w_k\,\Psi_{\mathbf n}\,dA,\qquad I_k=S_{0k},$$

and the disk averages $\bar\Psi_{\mathbf n j}$ over the rear face of driver $j$ (§5.2). All of these are independent of $\omega$ and are computed once per geometry with the signed quadrature of §9.1, which excludes the cutouts.

**Equations** ($e^{+j\omega t}$). $U_j$ is the volume velocity entering the cavity at driver $j$'s rear face (drive below). The cavity amplitudes and the plate equations are

$$a_{\mathbf n}=G_{\mathbf n}\Big[\sum_j U_j\bar\Psi_{\mathbf n j}-j\omega\sum_k S_{\mathbf n k}\xi_k\Big],\qquad p_{cav}=\sum_{\mathbf n}a_{\mathbf n}\Psi_{\mathbf n},$$

$$\big(\omega_k^2(1+j\eta_k)-\omega^2\big)\xi_k=\sum_{\mathbf n}a_{\mathbf n}S_{\mathbf n k}-j\omega\sum_l Z^{ext}_{kl}\xi_l .$$

Eliminating $a_{\mathbf n}$ gives

$$\mathbf A(\omega)\,\boldsymbol\xi=\mathbf Y(\omega)\,\mathbf U,\qquad \mathbf A=\mathrm{diag}\big(\omega_k^2(1+j\eta_k)-\omega^2\big)+j\omega\big(\mathbf Z^{ext}+\mathbf B\big),$$

$$\mathbf B_{kl}=\sum_{\mathbf n}S_{\mathbf n k}G_{\mathbf n}S_{\mathbf n l},\qquad \mathbf Y_{kj}=\sum_{\mathbf n}S_{\mathbf n k}G_{\mathbf n}\bar\Psi_{\mathbf n j}.$$

**Driver impedance.** The disk-averaged pressure at driver $i$ is $P_i=\sum_{\mathbf n}a_{\mathbf n}\bar\Psi_{\mathbf n i}$, so $\mathbf P=\big(\mathbf Z^{cav}+\Delta\mathbf Z\big)\mathbf U$ with

$$\Delta\mathbf Z(\omega)=-j\omega\,\mathbf Y^{T}\mathbf A^{-1}\mathbf Y .$$

$\mathbf Z^{cav}$ is the modal, residual and continuum impedance of §§5.2–5.4, unchanged. $\Delta\mathbf Z$ is symmetric because $\mathbf A$ and $\mathbf B$ are (reciprocity). For a single mode, a flexible wall adds positive reactance $\propto1/\omega$ below its resonance, which softens the cavity.

**Placement and drive.** $\Delta\mathbf Z$ is added to the mouth impedance after the continuum (§5.4) and before the duct two-ports of §4.3; for open and half-open backs, after the Schur elimination of the opening patches (§5.5): $\mathbf Z_{rear}=\mathrm{Duct}\big[\mathbf Z^{cav}+\Delta\mathbf Z\big]$. With $\Delta\mathbf Z=0$ this is exactly the §5 result. The wall drive is the mouth volume velocity, not the cone-side flow. With the duct relation $\mathbf U_1=\mathbf C_d\mathbf p_2+\mathbf D_d\mathbf U_2$ of §4.3 and $\mathbf U_1=-\mathbf Q$ at the cone (§6.1),

$$\mathbf U=\big(\mathbf C_d(\mathbf Z^{cav}+\Delta\mathbf Z)+\mathbf D_d\big)^{-1}(-\mathbf Q).$$

This is the inverse the duct already forms (§4.3), so no duct approximation is made. For a rear-loaded driver $\mathbf C_d=0$ and $\mathbf D_d=1$, so $\mathbf U=-\mathbf Q$.

**Open and half-open backs.** $\Delta\mathbf Z$ is added to the driver block of the port model (§5.5), after the opening patches are eliminated and before the ducts. The patch transfer $X$ of §5.5 is taken from the same evaluation, without $\Delta\mathbf Z$, so the emission stays causal. Opening patches are not coupled to the walls, and the coupling uses the closed-box modes. A half-open back plate is coupled as a plate with its openings as cutouts (§9.1).

**Exterior radiation (monopole).** $\mathbf Z^{ext}$ is block-diagonal over walls, with $Z^{ext}_{kl}=Z_a(\omega)\,I_kI_l$ within a wall. $Z_a$ is the acoustic impedance $p/U$ of a baffled rectangular piston of the wall's size (`radiation::baffledRectImpedance`). Walls do not radiate to each other in this term. This is the net-volume term only (§9.7).

**Causality and passivity.** The coupling sets, weights and damping are fixed and do not depend on $\omega$. $\Delta\mathbf Z$ is therefore a finite linear system with fixed coefficients, plus the outgoing-wave term $Z^{ext}$. Its poles lie in $\mathrm{Im}\,\omega>0$, which is causal for $e^{+j\omega t}$, because every term is damped. A frequency-dependent weight in $\omega$ would be zero-phase and would ring before onset (§5.4), so none is used. Passivity of $\mathrm{Re}(\mathbf Z^{cav}+\Delta\mathbf Z)$ is checked numerically (§9.7).

### 9.3 Tolex

With `cabinet.tolex` set, every wall carries the surface mass and loss increment of `tolexProperties()` (`physics/materials.hpp`): $m_s=\rho h+m_{tolex}$ and $\eta_k=\eta_{mat}+\Delta\eta_{tolex}$. A constrained-layer effect of the fabric and adhesive is not modelled (§15). The effect is expected to be small; the panel-radiated energy fraction of §9.5 shows it.

### 9.4 Radiation to the microphone

Each wall moves with normal velocity $j\omega\xi_k w_k$. A wall radiates to a field point $\mathbf R$ only where $\hat n\cdot(\mathbf R-\mathbf y)>0$ (the half-space test). The pressure and microphone gradient are those of §§8.1–8.2, with $r=|\mathbf R-\mathbf y|$ and $\hat r=(\mathbf R-\mathbf y)/r$:

$$p=\frac{j\omega\rho_0}{2\pi}\int u_n\frac{e^{-jkr}}{r}\,dA,\qquad g=-\frac{\rho_0c}{2\pi}\int u_n\Big(jk+\frac1r\Big)(\hat m\cdot\hat r)\frac{e^{-jkr}}{r}\,dA .$$

The paths are:

- **Baffle, direct.** The distributed Rayleigh integral over the baffle minus cutouts, with the quadrature of §8.1 (path-length variation below $\lambda/8$ at $f_c$). Each plate mode is a fixed aperture mode, so its transfer is a delay-histogram spectrum computed once per geometry, as for the driver apertures of §8.1.
- **Baffle, edges.** The net volume $U_k=j\omega\xi_kI_k$ is treated as a point source at the baffle centre. It gives first-order BTM over the four front edges (`radiation::frontEdgeDiffraction` with a point source). This is exact for the net-volume part only (§9.7).
- **Left, right, bottom, top.** The net volume of each wall is a point source at the wall centre, radiating into the half-space of its outward normal, $p=j\omega\rho_0 U e^{-jkr}/(2\pi r)$. Its edge path is first-order BTM over the single front edge the wall meets (left E3, right E4, top E2, bottom E1, §8.4 numbering). The other edges are not included.
- **Back.** Only the edge-to-edge path, second order (`radiation::rearToFrontDiffraction`, §8.5), from the back centre. The direct path is zero by the half-space test.

The grille (§8.6) multiplies the baffle paths, which pass the front face. The side, top, bottom and back paths do not pass the grille. Each path is then combined through the microphone of §10 exactly as the driver paths are. The single-edge contribution is implemented in `panel/edge.cpp`. It reuses the geometry and the delay histogram of `radiation/diffraction.cpp`, and the four front-edge contributions of a front-face source sum to `frontEdgeDiffraction` (test `[panel][edge]`).

The panel field is $\mathbf p_{pan}(\omega)=\sum_k j\omega\xi_k\,\mathbf T_k(\omega)$, with $\mathbf T_k$ the unit-velocity transfer of the paths above. It is added to the driver field, with the grille factor applied to the baffle part only.

### 9.5 Radiated power and diagnostics

The wall velocities are $\boldsymbol\xi=\mathbf A^{-1}\mathbf Y\mathbf U$ with $\mathbf U$ from §9.2. The radiated power of the walls in the monopole model is $P_{wall}=\tfrac12\mathrm{Re}(Z_a)\,|U_{ext}|^2$, with $U_{ext}=\sum_k j\omega\xi_kI_k$ per wall. The driver front power is $P_{drv,i}=\tfrac12\mathrm{Re}(Z_{pist,i})\,|Q_i|^2$. The panel-radiated energy fraction is

$$f_{pan}=\frac{\sum_{\omega}P_{wall}}{\sum_{\omega}P_{wall}+\sum_{\omega}\sum_iP_{drv,i}},$$

summed over the bins. It is a diagnostic and does not enter the IR. The lowest three uncoupled plate frequencies of each wall are also reported.

### 9.6 Cache layers, cost and determinism

- **Panel geometry layer** (after L2 and L3 of §12.1): plate modes, $S$, $I$, $Z_a$, and the baffle mode transfers per mic pose. Keyed by the fields these read: wall dimensions and thicknesses, material and its moduli, density and loss, tolex flag, boundary, cutout centres and radii, back type, mic pose and pattern, and the grid. It is row L2b of the §12.1 table.
- **Per-bin solve** (L4): $\mathbf A$, $\Delta\mathbf Z$ and $\boldsymbol\xi$ are recomputed at each regeneration and not cached.
- Cost per bin: forming $\mathbf B$ costs $M^2N_c$ complex multiply-adds and the factorisation of $\mathbf A$ about $M^3/3$, with the measured $M=36$ plate modes and $N_c=65$ cavity modes of the default 1×12 at $f_c=2$ kHz ($M=77$ and $N_c=416$ at 4 kHz). Measured in phase 4 with `cabgen bench` (10 runs), the coupled solve (L4) costs about 3 s per regeneration with panels on, against about 32 ms with panels off. This sits outside the §12.2 budget and is reported by the bench.
- Determinism: each bin is computed independently, and sums run in a fixed order over modes and bins. The result does not depend on the thread count.

### 9.7 Validity, limits and checks

- **Coupled sets.** Modes above $f_c=2$ kHz are excluded from the coupling sets (not from the cavity). The truncation is checked by changing $f_c$ (`[panel][convergence]`, a known failure against its 1 % tolerance; 11.7 % at f_c = 1 kHz).
- **Exterior radiation.** The monopole term is the net-volume radiation of each wall. It is accurate for $kL\lesssim1$, i.e. roughly $f\lesssim c/(2\pi L)\approx 90$ Hz for a 0.6 m wall. Above that, zero-net-volume modes radiate nothing in this model and the damping of the others is inaccurate. The next model up is the modal radiation-impedance matrix from the Rayleigh double integral. It is not implemented in phase 4 (§15).
- **Baffle edges.** The net-volume monopole gives the edge diffraction of the baffle's velocity distribution only approximately (§9.4).
- **Plates.** Thin-plate Kirchhoff theory with $h\ll\lambda_{bending}$ (§14).
- **Checks** (`core/tests/panel/`): simply supported isotropic modes against the closed form (0.1 %); clamped square against Leissa's $\lambda^2=35.99$ (1 %); zero coupling gives $\Delta\mathbf Z=0$ exactly; a very stiff heavy panel converges to the rigid wall; $\Delta\mathbf Z$ symmetric; $\mathrm{Re}(\mathbf Z^{cav}+\Delta\mathbf Z)$ positive semidefinite; a panel-mode resonance within one bin of an independent small eigenproblem; energy-fraction ordering; determinism and cancel with panels on; §16 test 6 with panels on; `enablePanels=false` bit-identical.

---

## 10. Microphone

Output for a field point $\mathbf x_m$ with axis $\hat{\mathbf m}$:

$$s(\omega) = S_{cap}(\omega)\left[\alpha\,\bar p + (1-\alpha)\,\bar g\right],\qquad g = \frac{1}{jk}\hat{\mathbf m}\cdot\nabla p\ \ (\text{§8.2}),$$

- $\alpha\in[0,1]$: polar pattern (1 = omni, 0.5 = cardioid, 0 = figure-8). For a plane wave this gives the textbook $\alpha+(1-\alpha)\cos\theta$; for spherical/near fields it gives the distance-dependent proximity effect automatically.
- Bars: averaging over the diaphragm (disk of radius $r_{cap}$), so a large diaphragm loses HF off axis and in strongly non-uniform near fields — this falls out of evaluating the field at the quadrature points. The disk average is a **product rule**: Gauss–Legendre in $s=\rho/r_{cap}$ with $N_r$ nodes $s_i$ (weights $w_i$ on $(0,1)$, summing to 1), crossed with $N_\phi$ uniform azimuths $\varphi_l=2\pi l/N_\phi$. Each point carries $2s_iw_i/N_\phi$, so the weights sum to 1, and $2\int_0^1 sF(s)\,ds$ (with $F$ the azimuthal mean) is exact for polynomials in $s$ of degree $\le 2N_r-2$ and for azimuthal harmonics of order below $N_\phi$; the disk moments of total degree up to $\min(2N_r-2,\,N_\phi-1)$ are exact. The 7-point rule it replaces is exact only to degree 5 (on axis its average is $\tfrac14+\tfrac34 J_0(\sqrt{2/3}\,x)$, against the exact $2J_1(x)/x$). Defaults $N_r=12$, $N_\phi=16$ (`model.capsuleRadialNodes`, `model.capsuleAzimuthNodes`). The cross-path mouth rule of §8.1 (6 × 12) is a separate rule and is not changed by this. The edge terms of §8.4 and §8.5 are linear in the field point and its weight, so their quadrature sums are formed in the time domain before any transform, one sum per driver and one per back-face patch. This is exact to rounding: it agrees with the point-by-point sum to $10^{-12}$ of the largest term (test `[diffraction][sum]`).
  - **Convergence criterion.** The orders are those at which, for the reference cases below, the 1/6-octave levels (99 Hz to 16 kHz, from the IR at 48 kHz) at the default orders and at doubled orders ($2N_r$, $2N_\phi$) differ by at most 0.2 dB in every band. The reference cases are the 1×12 with the dust-cap reference, the capsule on axis at 0 and 2 cm, and laterally offset by 30 mm at 0 cm and 50 mm at 2 cm. At $(12,16)\to(24,32)$ the largest band change is 6·10⁻⁶ dB (0 cm, offset) and 1.6·10⁻⁵ dB (2 cm, offset); on axis it is exactly 0 dB, since the on-axis average is exact at any order. Off-axis capsules need the azimuthal order: doubling from $(12,8)$ to $(24,16)$ moves the levels by 0.26 dB at 10 kHz (30 mm offset), and $(6,4)\to(12,8)$ by 5 dB. The error is aliasing of the equally spaced azimuths, of order $J_{N_\phi}(\kappa a)\,J_{N_\phi}(\kappa d)$ for a duct mode of radial wavenumber $\kappa$ and a capsule at offset $d$, which is why $N_\phi=16$.
  - **Checks** (unit tests `[mic][quadrature]`). Each duct mode $\psi_m=J_0(\alpha_m r/a_{cut})$ averages over the disk to $2J_1(x)/x$ on axis, with $x=\alpha_m r_{cap}/a_{cut}$ (worst deviation $5\cdot10^{-15}$ over $m=1..24$ at $r_{cap}=9$ mm), and to $J_0(\kappa d)\,2J_1(x)/x$ at offset $d$ (worst $3\cdot10^{-8}$ at $d=30$ mm and $2\cdot10^{-8}$ at $d=60$ mm). The radial rule is accurate to $2\cdot10^{-10}$ up to $x=16$. The largest argument on the retained modes is $x_{max}=\alpha_{24}\,r_{cap}/a_{cut}$ ($\alpha_{24}=76.18$, the 24th zero of $J_1$; $a_{cut}$ the duct throat radius of §4.2), which stays below 16 for capsules up to 29 mm at the default $a_{cut}=0.141$ m ($x_{max}\approx4.9$ for the 9 mm capsule). Beyond $x=16$ the truncation error rises steeply (outside the test: $1.6\cdot10^{-8}$ at $x=20$ and $2.9\cdot10^{-7}$ at $x=24$), so a smaller throat or a larger capsule needs a higher radial order; that case is not tested. A 1 mm capsule differs from the 7-point rule by $7.8\cdot10^{-7}$ on the mode averages.
  - **Closed form for an axis-normal disc inside a waveguide** (interior anchors of §4.2; `interiorDiscAnchors`; tests `[waveguide][closed-form]`). For a disc of radius $a$ whose axis is parallel to the waveguide axis and which lies inside one stair-case section of radius $R_s$ about a centre at radial offset $\rho_c$ ($\rho_c+a\le R_s$), the Graf addition theorem integrated over the disc gives, for each duct mode $\psi_m=J_0(\alpha_m r/R_s)/J_0(\alpha_m)$,
    $$\frac{1}{\pi a^2}\int_{\rm disc}\psi_m\,dA=\psi_m(\rho_c)\,F_m,\qquad F_m=\frac{2J_1(x_m)}{x_m},\quad x_m=\frac{\alpha_m a}{R_s}.$$
    The pressure and the axial gradient are linear in the modal shapes, so the disc-averaged anchors are the centre values with each duct mode weighted by $F_m$: one solve per anchor, as before, and one centre evaluation in place of the $N_rN_\phi$ points. This is exact; the closed form and the 48 × 64 quadrature agree to $2\cdot10^{-13}$ in the tests.
    The closed form applies when (i) the axis is parallel to the waveguide axis (transverse components zero to $10^{-12}$ relative), (ii) the disc lies inside the section that holds its centre, and (iii) the centre is not on a face shared by two sections. Condition (iii) is conservative: on such a face the first-match rule of §4.2 could assign the other disc points to the other section, and the equal-radius case would be consistent, but it keeps the quadrature. A tilted capsule keeps the quadrature, since its transverse gradient is not an axial derivative of the modes.
    Accuracy of the quadrature the closed form replaces (12 × 16, relative to the largest anchor; printed by the hidden test `[.][closed-form][diagnostic]`). On the axis it agrees to $6.5\cdot10^{-15}$ or better for $a$ from 2 to 20 mm: the integrand is radial, and the 12-point Gauss rule integrates $\rho^{2k}$ exactly for $k\le11$. Off the axis the error grows steeply with the radius: at offsets of 36 mm and 90 mm it is $1.4\cdot10^{-10}$ for $a=9$ mm, $3\cdot10^{-7}$ for 15 mm and $1.5\cdot10^{-5}$ for 20 mm. The default 9 mm capsule is far below the 0.2 dB criterion above; for larger capsules off axis the closed form is what keeps the disc average exact.
- $S_{cap}(\omega)$: capsule transducer response, a mechanical model of the diaphragm (2nd-order diaphragm resonance $f_d, Q_d$ with peak height $G_d$, a 2nd-order LF corner $f_{lo}$ and a 2nd-order HF rolloff, all applied to the whole capsule output $\alpha\bar p+(1-\alpha)\bar g$; for small-diaphragm condensers the resonance is at the top of the band or above it; a large (≈ 1") diaphragm, with more mass for its tension, has it in the top octave, where it is the familiar presence peak): this is the *microphone's* frequency response, not a cabinet-dependent filter. Presets: "Dynamic cardioid (57-style), generic", "Ribbon figure-8, generic", "Small-diaphragm condenser, generic", "Large-diaphragm condenser, generic", "421-style dynamic cardioid, generic". Labelled generic in the UI.

Mic placement parameters: speaker index, $x/y$ offset from cone centre, distance $d$ along the baffle normal from the chosen **reference plane** (dust-cap apex, cone rim / aperture plane, or grille/baffle front plane — shown in the UI), tilt angle and tilt azimuth (default: tilted toward cone centre). For the slanted cabinet the baffle normal in this sentence is the axis $\hat n_i$ of the referenced driver, and the offsets are measured in its frame (§5.6.6(a)).

---

## 11. IR synthesis

### 11.1 Frequency grid

Output length $N_{out}\in[1024, 8192]$ at host rate $f_s$. Grid: $N_{fft} = 4N_{out}$ (minimum), bins $f_k = kf_s/N_{fft}$, $k=0\ldots N_{fft}/2$. $H(0)=0$ (exact: a sealed box radiates nothing at DC; an open box neither). Nyquist bin: real part only. All sub-models are evaluated at $f_k$. The front path is solved exactly at absolute anchors $f_j = j\,\Delta f_a$ and interpolated to $f_k$ by the kernel of §4.2 (no decimated grid; the legacy `waveguideDecimation` key is read and ignored, and never written).

### 11.2 Inverse transform

Every sub-model must be a causal transfer function of $s=j\omega$ (built from resonators, delays, lumped elements, rational or exact functions). Switching between two estimates of the same quantity by a real, frequency-dependent weight $t(\omega)$ is a zero-phase filter and is not allowed: it shows up as pre-onset energy (test 6). Crossovers between numerical methods are done in a parameter that preserves causality (e.g. mode frequency, §5.4).

$h_{long} = \text{IRFFT}_{N_{fft}}\{H\}$ (real, true phase: no minimum-phase conversion).

**Sampling chain (fixed anti-alias response).** The IR is the physical response as a sampled measurement would record it: $H$ is multiplied by a fixed, zero-phase anti-alias response $A(f)$ = 1 for $f \le f_a = \max(20\text{ kHz},\,0.9 f_N)$ and $\tfrac12\bigl(1+\cos\pi\tfrac{f-f_a}{f_N-f_a}\bigr)$ up to Nyquist $f_N$ (constants `kAntiAliasPassbandFraction`, `kAntiAliasMinPassbandHz`). This stands in for the linear-phase decimation filter every measured IR passes through (delta-sigma ADC filters pass to ≈ 0.4535·fs ≈ 0.907·$f_N$). It is identical for every configuration and leaves the audio band (≤ 20 kHz) untouched at every supported rate, so it is not a cabinet EQ. Without it, a response that is still ≈ −44 dB at Nyquist (cone breakup, default cabinet) is cut by a brick wall, and the sinc pre-ringing of the direct-sound onset wraps to the end of the buffer. Measured on the default cabinet at 48 kHz (mic 1 m): tail residual −76 dB, pre-onset −71 dB without $A$; −85 dB and −85 dB with it (test 6 then passes at all four rates). Band-limit pre-ringing is not acausality: the causality checks of individual sub-models whose spectra do not decay at Nyquist ($Z^f$, $T$ per unit modal velocity) are made with the same $A(f)$ applied in the test.

### 11.3 Propagation delay and optional trim

$t_0$ = the shortest acoustic path from any radiating point to the mic divided by $c$. With **trim on** (default), $H$ is multiplied by $e^{+j\omega\tau}$, $\tau = t_0 - G/f_s$, $G$ = 16 samples at 48 kHz (scaled with rate): the onset lands $G$ samples into the IR, so band-limited pre-ringing of the onset is not wrapped to the end of the buffer. $\tau$ may be negative ($t_0 < G/f_s$, e.g. a microphone a few mm from the dust cap): the IR is then delayed. For a microphone inside the waveguide, $t_0$ is the shortest straight distance from the capsule quadrature points to the section floors (radiator and rigid steps; a lower bound) over $c$. With other drivers present, the cross paths of §8.1 enter the minimum as well: each other driver $j$ contributes $(\sqrt{d_j^2+g_j^2}+\Delta_{min})/c$, where $d_j$ is its plane separation from this mouth, $g_j$ the lateral gap between the two discs and $\Delta_{min}$ the shallowest capsule depth below the mouth. Each term is a lower bound on its path, so $t_0$ never exceeds the earliest arrival (for two coplanar discs 2.5 $a$ apart, $g=0.5a$: the earliest cross arrival is 0.2177 ms against the bound 0.2040 ms, §15 item 27). $\tau$ is fractional; the trim is a pure delay applied in the frequency domain and is the same for any cabinet geometry (it depends only on the shortest path, which is a physical distance). With **trim off**, the full propagation delay is kept.

### 11.4 Truncation and time-aliasing control

$h = h_{long}[0..N_{out})$ with a half-Hann fade over the last $\min(N_{out}/8, 512)$ samples.

Aliasing check: tail energy $E_{tail} = \sum_{n=N_{fft}/2}^{N_{fft}-1}h_{long}^2$ relative to total. If $> -80$ dB (lightly damped modes in a low-loss box), $N_{fft}$ is doubled (up to $\max(16N_{out},\;16N_{out}f_s/48\text{ kHz})$, rounded up to a power of two: the cap is the time span of $16N_{out}$ samples at 48 kHz, because a box rings for a time, not a number of samples) and the solve repeated. The diagnostics report the final $N_{fft}$ and the residual. Energy beyond $N_{out}$ that is cut by truncation is also reported (the user picked the IR length).

### 11.5 Determinism

For a given `CabinetConfig`, sample rate and options, output is bit-identical across runs on the same build and machine: fixed iteration orders, frequency bins are independent so parallelization over bins does not change any sum, no `-ffast-math`, `-ffp-contract=off`, FFT = pocketfft (deterministic). Cross-platform bit-identity is not promised; cross-platform agreement is tested to −100 dB.

### 11.6 Level and normalization (scalar gain only)

- **None (physical)**: $h$ in Pa-equivalent mic output per volt × a fixed global constant $K_{ref}$ (one number for the whole plugin, chosen so a 1×12 close-miked at 2.83 V peaks near −12 dBFS). Relative levels between configurations are physical.
- **Peak**: scale to −1 dBFS peak.
- **Loudness-matched**: scale so the IR's response to pink noise, K-weighted (ITU-R BS.1770 pre-filter), has a fixed energy. Used for A/B so level differences don't fool comparisons.

All three are a single real scalar applied to $h$. No frequency-dependent processing of the finished IR exists anywhere (test 7).

---

## 12. Numerical strategy and performance

### 12.1 Cache layers (each keyed by a hash of exactly the config fields it reads)

| Layer | Contents | Invalidated by |
|---|---|---|
| L0 structural | Speaker FE modes, $q_n$, $\phi_{vc}$, normal-velocity profiles | Speaker preset |
| L1 front path | $Z^f_i(\omega)$, $T_i(\omega)$, interior-field operator | L0, mounting, $t_b$, cutout, edge profile, $t_g$, grid; the interior operator also by mic pose, $\alpha$ and, for a disc that takes the closed form of §10, its centre and radius (tagged, so the two key spaces stay apart); otherwise by the capsule quadrature points and weights (§10) |
| L2 cavity | Mode list, disk/patch-averaged shapes, damping, residual masses, port set | W/H/D, $t_w$, $t_b$, $t_{back}$, layout, slant angle (§5.6), lining/fill, back type/opening, $T$, mounting (rear duct) |
| L3 radiation | Aperture/edge/rear delay-histogram spectra $G(\omega)$; for a capsule inside a waveguide, the other drivers' disc-averaged mouth spectra and the duct index (§8.1), in the same entry | Mic pose & type geometry, capsule quadrature orders (§10; the key hashes the whole model block), layout, slant angle (driver frames, edge wedges), aperture radii, baffle W/H, back geometry, grid (the cross-path spectra depend on the same inputs as the direct aperture spectra, so no key is added) |
| L2b panels (§9.6) | Plate modes, $S$, $I$, $Z_a$ and the coupling set's $G_n$; mic-pose transfers $\mathbf T_k$ (keyed also by the cavity layer, the pose and the capsule quadrature points and weights, §10) | Wall W/H/D, $t_w$, $t_b$, $t_{back}$, material moduli, density and loss, tolex, boundary, cutouts, back type, $f_c$, L2, grid; the transfers also by mic pose, pattern and capsule quadrature (§10) |
| L4 solve | Per-frequency coupled solve, IFFT, trim, fade, normalization | Everything (cheap: driver electrical, amp, wiring) |

Dragging a mic recomputes L3+L4; dragging cabinet width recomputes L2+L3+L4; changing amp impedance recomputes L4 only. With panels on, a mic drag also re-makes the L2b transfers, and a width drag re-makes L2b.

The per-point sums of the interior operator (§10) and of the inward cross path (§8.1) are closed-form where they apply: the Graf disc identity for an axis-normal disc inside one section, and one phasor for a disc parallel to the mouth. Both are exact, so the cost of a width or mic drag no longer grows with the number of capsule quadrature points in those cases, and the keys above are unchanged apart from the L1 entry. The exterior edge sums of §8.4 and §8.5 take the same inputs as the L3 entry, so they add no key. They are built only on an L3 miss, over the capsule quadrature points, and are held for the rest of that render. The aliasing passes of §11.4 reuse them, so a pass on a new grid costs one fold and three transforms per sum, not a rebuild.

### 12.2 Budget (target: < 30 ms per regeneration at 48 kHz, $N_{out}=2048$, $N_{fft}=8192$, 4097 bins, single 2.5 GHz core + up to 4 worker threads)

| Stage | Estimate |
|---|---|
| L2 modal sum (≤ ~300 modes below $f_{trunc}$, ≤ 4 drivers, bins below $f_{switch}$) | 3–6 ms |
| L1 waveguide (absolute anchors every $\Delta f_a$, $N_b\le24$, $N_s\le32$) | 10–25 ms, only on mounting/cutout/speaker change |
| L3 histograms + FFTs | 2–5 ms |
| L4 coupled solve + IFFT | 2–5 ms |

Worst cases (open back with 64 ports, 96 kHz, $N_{out}=8192$) will exceed 30 ms; the worker's coalescing keeps the UI responsive, and phase reports will give measured numbers.

---

## 13. Diagnostics shown to the user

Computed from the model, not from the IR: system resonance $f_c$ and $Q_{tc}$ (from the poles of the rigid-mode equation with box loading); front-cavity resonance (§4.4); lowest 10 cavity modes $(n_x,n_y,n_z)$ and frequency; open-back opening resonance; driver(s) impedance magnitude/phase in the box ($\mathbf Z^{drv}$ as seen by the amp through the wiring); magnitude response with the previous one as ghost; IR waveform; $N_{fft}$ used, tail residual, regeneration time.

---

## 14. Validity ranges (summary)

| Sub-model | Valid | Beyond | Handled by |
|---|---|---|---|
| T/S lumped rigid mode | below first cone mode | — | §3 FE modes |
| Shell FE axisymmetric | all modes with ≥ 8 elem/λ_bending | non-axisymmetric (rocking, circumferential) modes not represented | limitation §15 |
| Cavity modal sum | $f<f_{switch}$ | modal density too high | §5.4 continuum |
| Rear duct plane wave | $f < 1.84c/(2\pi a_{cut})$ | — | §5.4 keeps added mass only |
| Front waveguide multimodal | up to $N_b$ truncation (24 modes ≈ 20 kHz for 140 mm) | — | — |
| Opening ports | $f<c/(4\,\text{patch})$ | — | §5.4 + direct rear |
| Miki porous model | $0.01<f/\sigma<1$ | clamped + UI flag | — |
| Rayleigh aperture | exact for infinite baffle | finite baffle | §8.4 |
| BTM diffraction | exact for infinite wedge, 1st/2nd order | higher orders | neglected (small) |
| Mic first-order + capsule | generic first-order mics | real multi-port capsules | limitation |
| Panels (Kirchhoff) | $h < \lambda_{bending}/6$ | thick-plate effects | limitation; ≥ 10 kHz irrelevant |
| Panel exterior radiation (monopole) | $kL\lesssim1$: about 90 Hz for a 0.6 m wall | zero-net-volume modes radiate nothing; their radiation damping is inaccurate | §9.4, §9.7 |
| Plate–cavity coupling | plate and cavity modes with $f\le f_c=2$ kHz | modes above $f_c$ stay in the cavity only | §9.2, §9.7 |
| Panel field at the microphone | microphone in front of the baffle plane ($z>0$) | behind it the panel field is skipped, with a warning | §9.4 |

---

## 15. Known limitations

1. **Linear only.** No $B\ell(x)$, $C_{ms}(x)$, cone break-up nonlinearity or voice-coil heating. An IR is linear by definition; this is inherent, not an omission.
2. **Axisymmetric cone.** Circumferential ("bell"/rocking) modes are not modelled. They radiate weakly on axis but contribute off axis and at far-off-centre mic positions. Corrugated/ribbed cones are represented by effective material values.
3. **Mic body** does not scatter (a real SM57-size body at 1 cm does).
4. **Box interior is a rigid-walled rectangle** when panels are off. With panels on (§9), the six walls are coupled plates for modes up to 2 kHz; magnets, baskets and braces are volume displacement only (not scatterers).
5. **Single temperature**, still air.
6. **Fully open back** radiates as an aperture in a rigid back plane (§5.5): opening radiation mass ≈ 25 % high.
7. **Front-loaded frame offset**: the aperture plane for front-loaded drivers is treated as baffled by an infinite plane (the frame flange + baffle, offset $t_g$ ignored for the Rayleigh integral; included for diffraction geometry).
8. **Edge diffraction** first order (front), second order (rear); no third order. Consequence: the far-field baffle step of a closed box settles near −7.3 dB instead of −6.0 dB at very low frequency (§8.4); close-mic IRs are unaffected (diffracted field 20–40 dB below direct).
9. **Fitted breakup parameters** are effective values (magnitude-only data is non-unique).
10. **Air-load bookkeeping** ($M_{air,free}$) is an approximation tied to how datasheet $M_{ms}$ was measured.
11. **No room.** Off by default per spec.
12. **Rear duct above cut-on** (front-loaded): plane-wave two-port applied at all frequencies (§5.4); higher duct modes above $1.84c/(2\pi a_{cut})$ are not represented.
13. **Open-back patch resolution** (§5.5, §8.5): the opening is resolved by $P=4\times4$ patches, which is coarse above $f_{open}$. The emission level and phase above $f_{open}$ are accurate only as far as this resolution allows (accuracy, not causality). The former real-weight blend between the patch model and a statistical rear source, which produced pre-onset energy in open and half-open IRs, has been removed (§5.5, §8.5).
14. **Panel boundaries** are simply supported (default) or clamped; real joints lie between these (§9.1). Driver frames and their stiffness are not modelled (§9.1).
15. **Panel cutouts** are treated by Rayleigh–Ritz over the perforated wall. The result is an upper bound whose accuracy for large holes, such as a 12-inch baffle cutout, is not established (§9.1).
16. **Exterior radiation of the walls is a monopole (net-volume) model** (§9.2, §9.7). It is accurate for $kL\lesssim1$, roughly 90 Hz for a 0.6 m wall. Above that, zero-net-volume modes radiate nothing in this model, and the radiation damping of the others is inaccurate. The modal radiation-impedance matrix is the next model and is not implemented in phase 4.
17. **Plate–cavity coupling is truncated** to plate and cavity modes below 2 kHz (§9.2). Cavity modes above that stay in the cavity model but do not couple to the walls, and the continuum does not couple at all. Measured in phase 4: raising f_c from 2 kHz to 4 kHz moves the mouth correction by 5.2 % of its band peak, at the lowest back-wall mode (164 Hz) (`[panel][convergence]`).
18. **Panel radiation to the microphone** uses the distributed Rayleigh integral only for the baffle. The other walls are monopoles with first-order edge diffraction (second order for the back), and a side wall uses only the one front edge it meets (§9.4).
19. **Open and half-open backs**: panel coupling uses the closed-box modes for the driver ports and does not couple the opening patches to the walls (§9.2).
20. **Tolex** is added mass and loss. Constrained-layer effects of the fabric are not modelled (§9.3).
21. **Panel cost** is outside the §12.2 budget. The per-bin coupled solve is O(M²N_c + M³) (§9.6); the phase-4 bench reports the measured time.
22. **Cutouts and openings** are integrated over the wall minus its cutouts by polar quadrature (§9.1), not on a grid mask. A cutout or opening that does not lie inside its wall is rejected: the engine then keeps the walls rigid and reports `panels: wall geometry rejected`.
23. **Equal-area radius.** The exterior impedance $Z_a$ of each wall is that of a baffled piston of equal area $a=\sqrt{wh/\pi}$ (§9.2), and the edge paths use the same radius in their grazing directivity (§9.4). The rectangular wall is replaced by that disk for these terms, and the error of the replacement is not estimated.
24. **Microphone behind the baffle plane.** For a microphone at $z\le0$, inside the cabinet, the panel field of §9.4 is not evaluated. The walls still load the cavity (ΔZ and ξ) and f_pan is still reported, and the engine warns. The default microphone (2 cm from the dust cap) lies there for the default cabinet, at z = −40.9 mm, so the default IR carries no panel radiation.
25. **Front waveguide discretisation** (§4.2): at the default $N_s = 28$ stair sections the front transfer T of a 12" rear-loaded driver is within about 1.5 dB of the converged (896-section) solution, worst near 12 kHz; 0.2 dB needs about 450 sections (measured 11× the construction cost). The section-count convergence test (28 → 56 within 0.2 dB / 2°) is therefore a known failure. An area-overlap junction remap was tried and rejected: it made the 56→112 steps smaller but moved the default 0.9 dB further from the converged answer. Open item: a cheaper per-section solve or a higher-order wall discretisation.
26. **Open-back causality status** (§5.4, §5.5; §16 rows 15 and 17). Test 6 and the driver-velocity precursor are met. Two §5.4 statements are not met as worded: the 1 dB step across the crossover (row 15), where the closed box also exceeds 1 dB and the modal reference has a larger step in the same band; and the −80 dB precursor of the inverse line $1/(S^2Z^{cav}_{ii}+R_0)$ (row 17), measured at about −50 dB in $[16,64)$ samples. $R_0$ is not defined in this document. Both checks are tagged `[!shouldfail]` and report their measured values; their bounds were not changed.
27. **Close-mic cross paths** (§8.1, §11.3; §16 rows 18–24). The plane-mode mouth field of §8.1 was measured at the mouth of driver 0 in the 2x12 layout (disc radius $a=0.14$ m, disc gap 0.030 m, centre spacing 0.310 m), with driver 1 as the source. The level of driver 1 at driver 0's mouth, $\lvert\bar p_{01}/U_1\rvert$ relative to the baffled piston impedance $\lvert Z_0\rvert$ of §6.2, is $-11.0$, $-11.6$, $-13.5$, $-24.0$ and $-32.1$ dB at 100, 250, 500, 1000 and 2000 Hz. The disc average is the mouth field only below the first cut-on of the mouth, $f_c=1.8412\,c/(2\pi a)\approx 0.72$ kHz. The on-axis value of the mouth departs from the disc average by $3.3$, $5.5$, $24$, $207$ and $752$ % at 100, 250, 500, 1000 and 2000 Hz, so above cut-on the disc average is no longer the mouth field. The first non-planar mouth mode decays over $1/\kappa\approx 0.11$ m at 500 Hz; with the capsule about 41 mm below the baffle front (§15 item 24) it still carries $e^{-\kappa\Delta}\approx 0.68$ of its mouth amplitude. The 24 % departure at 500 Hz (≈ 2 dB in magnitude) is the plane-mode error at that frequency. The on-plane limit is continuous with the front field: 0.0001 dB over 20–500 Hz, and 0.9 % complex at 498 Hz (the $k\delta$ phase of the 1 mm carry). The 6 × 12 disc rule agrees with a 24 × 24 midpoint rule to 0.0004, 0.0001 and 0.0018 dB at 100, 250 and 500 Hz. The earliest cross arrival of the test geometry is 0.2177 ms, against the §11.3 bound $g/c=0.2040$ ms. Omitted: the duct standing wave, the mouth radiation load, the edge diffraction of the other drivers when the capsule is in a waveguide, and any non-planar mouth mode in the carry. The test-6 pre-onset window is empty at the close mic ($t_0=0.0583$ ms = 2.8 samples at 48 kHz, guard 32 samples), so that check is not applicable there (§16 row 22).
28. **Time-aliasing residual of the cavity modes** (§11.4). For `generic-1x12-open-combo` with its own 2048-sample IR (cap 32768) the tail residual is −86.3 dB and no warning is raised. At 1024 samples (cap 16384) it is −73.1 dB and the aliasing warning appears; at 22.05 kHz with 1024 samples it is −55.4 dB. With the cavity modes disabled it is −82.9 dB at $N_{fft}=4096$, with no warning; removing breakup changes it by 0.6 dB, removing the grille, tolex or edge diffraction changes nothing, and a closed back is worse (−63.4 dB). With no lining, the cavity modes are damped by the bare-wall absorption $\alpha=0.03$ ($\text{Re}\,\beta=\alpha/8$, `kBareWoodAbsorption`) and by the opening where there is one, so their ring-down outlasts the cap's span, and the check reads the second half of the buffer, which still holds about −73 dB. The multi-driver presets carry the same warning. At the 32768 cap their residuals are −74.5 dB (2x12 closed) and −67.6 dB (4x12 closed) at the close mic, and −70.4 dB and −63.3 dB at a 1 m mic. With the cavity modes disabled, the 2x12 close-mic residual is −83.6 dB, but the 4x12 residual at 1 m is still −73.5 dB, so a second source is not identified. The cap and the −80 dB threshold are unchanged, and the IRs above do not meet the §11.4 threshold; the engine flags each one.
29. **Slanted cabinet: front coupling between planes** (§5.6.6(c)). Drivers on different planes are coupled through the front only when each lies in front of the other's plane. Otherwise the path must go round the hinge, and it is omitted. The rule is symmetric and reduces to §6.2 exactly at $\theta=0$, where the rows are coplanar. It is discontinuous at $\theta=0^+$: for any $\theta>0$ the upper row lies behind the lower plane, so the cross-plane term drops from its in-plane value to zero. The true coupling is a diffraction problem that varies continuously with $\theta$ and $ka$; the next model up (hinge diffraction of the mutual term) is not implemented, and no test bounds the size of the jump.
30. **Slanted cabinet: first-order edges only** (§5.6.6(b)). The side edges bend at the hinge and the top-front edge meets the side panels at corners. Each straight segment is diffracted at first order (item 8 applies), and the vertex terms at the bends are not included.
31. **Slanted cabinet: cross-section discretisation and truncation** (§5.6.2). The cross-section is P2 at 10 nodes per wavelength at $f_s\sqrt2$. Modes above $f_s\sqrt2$ carry no weight and are not computed, so no convergence is claimed above that frequency. The accuracy is that of §16 rows 25–27 only.
32. **Slanted cabinet: scope** (§5.6.7). Open and half-open backs, panels, and layouts other than `L4x12Slant` are refused. The patch model of §5.5 and the panel model of §9 are not built on the prism.
33. **Slanted cabinet: shielding of the lower drivers at the close mic.** The default close mic sits 2 cm from the dust cap of an upper driver (index 0 or 1, §10). Its point lies inside that driver's waveguide, so the other upper drivers reach it through that mouth (cross paths, §8.1). At $\theta>0$ the point is also behind the plane of the lower drivers ($z<0$ in the cabinet frame), so their direct paths and their paths through the upper mouth are omitted with a warning, as §8.1 prescribes. The hinge diffraction that would carry them is the same missing model as item 29 and is not implemented. At $\theta=0$ the rows are coplanar and nothing is omitted.

---

## 16. Validation tests (all automated in `/core/tests`)

| # | Test | Reference and tolerance |
|---|---|---|
| 1 | Closed box | (a) Lumped check: with modes > 0 disabled, no losses and front load fixed at the free-air mass, $f_c=f_s\sqrt{1+V_{as}/V_b}$ and $Q_{tc}=Q_{ts}\sqrt{1+V_{as}/V_b}$ within 0.5 % for $V_b\in\{20,40,80,160\}$ L. (b) Full model: $f_c$ matches $f_s\sqrt{1+V_{as}/V_b}\sqrt{M_{ms}/M_{eff}}$ (exact mass bookkeeping) within 2 %. Doubling $V_b$ lowers $f_c$ by the predicted ratio within 2 %. |
| 2 | Cavity modes | Peaks of $\text{Re}\,Z^{rear}_{ii}$ for a source off all nodal planes coincide with $c/2\sqrt{\sum(n/L)^2}$ within one bin + 0.5 % for the first 10 modes. |
| 3 | Rayleigh | Rigid flat piston $a=0.1$ m: on-axis $|p(z)| = 2\rho_0c\,v\,|\sin(\tfrac k2(\sqrt{z^2+a^2}-z))|$ within 0.2 dB for $z\in[1\text{ cm},2\text{ m}]$, 100 Hz–20 kHz; far-field directivity $2J_1(ka\sin\theta)/(ka\sin\theta)$ within 0.3 dB at $r=50a$ (excluding nulls ±1°). |
| 4 | Proximity | Point source, mic at $r$: figure-8 $|g/p| = \sqrt{1+(kr)^{-2}}$, cardioid $|\tfrac12+\tfrac12(1+\tfrac{1}{jkr})| $ within 0.1 dB for $r\in\{1,5,10,30\}$ cm. |
| 5 | Impedance | Free-air (driver alone, unflanged, no box): $|Z|$ peak at $f_s$ ± 1 %, peak value $R_e(1+Q_{ms}/Q_{es})$ ± 3 %; in box: peak at $f_c$ ± 2 %. |
| 6 | IR sanity | Energy before $t_0 - G/f_s - 32/f_s$ (trim off: before $t_0$ minus kernel half-length) < −60 dB re total; tail residual < −80 dB; two runs bit-identical; 44.1/48/88.2/96 kHz all pass. |
| 7 | Constraint | (a) Changing $L_x$ changes the mode list and $C_{ab}$, and L2 cache key; (b) link-time: the `synth` target (IFFT/trim/fade/normalize) cannot see geometry types — enforced by CMake target layering and a test that compiles a probe against `synth` headers only; (c) a scan test asserts the only operations applied to a finished IR are: scalar gain, pure delay, the fixed fade. |
| 8 | Mounting | (a) As $t_b\to0$ (and $t_g\to0$) rear- and front-loaded responses converge: max deviation < 0.1 dB, 20 Hz–20 kHz at $t_b=10^{-5}$ m, monotone approach over $t_b\in\{18,9,4.5,1\}$ mm. (b) Front-cavity resonance within 5 % of the 1-D Webster reference (§4.4). |
| 9 | Plugin | pluginval strictness ≥ 5 (Linux + Windows CI); offline bounce of a scripted automation run bit-identical across 3 runs; no allocation/lock on the audio thread (RealtimeSanitizer `[[clang::nonblocking]]` on Linux clang builds + an allocation-counting hook in the test host). |
| 10 | Open and half-open backs: test 6 | Row 6 criteria for both backs at 44.1/48/88.2/96 kHz (nfft 32768 at 44.1 and 48 kHz, 65536 at 88.2 and 96 kHz). The pre-onset window is $t_0f_s-32$ samples, which contains row 6's window, so this is the stricter reading. Pre-onset energy re total, in dB: open −86.1 / −85.1 / −77.6 / −76.7; half-open −85.9 / −84.9 / −77.5 / −76.5. Tail residual, in dB: open −84.3 / −80.4 / −84.4 / −80.4; half-open −93.7 / −93.0 / −93.7 / −93.0. Repeated runs bit-identical. Pass; the 48 kHz open tail residual is 0.4 dB inside its limit. |
| 11 | Open and half-open backs: passivity and reciprocity | Rear impedance of four drivers, 1 Hz–24 kHz, 1001 points: no negative $\text{Re}\,Z_{ii}$; smallest eigenvalue of the Hermitian part relative to its trace $+2.0\cdot10^{-4}$ (open, 107.8 Hz) and $+8.4\cdot10^{-6}$ (half-open, 61.9 Hz); $\max|Z_{ij}-Z_{ji}|/\max|Z| = 1.4\cdot10^{-12}$ (open) and $6.6\cdot10^{-13}$ (half-open). Bounds $-10^{-9}$ and $10^{-9}$ chosen here. Pass. |
| 12 | Open and half-open backs: determinism | A fresh and a warm `CavityModel` give bit-identical rear impedance and patch velocities at 200 frequencies, both backs. Pass. |
| 13 | Open and half-open backs: switch independence | Rear load below $f_{switch}/2$ against a 10 kHz-switch modal reference, 120 points: worst $|20\log_{10}(|Z|/|Z_{ref}|)|$ 0.062 dB (open, 1529 Hz) and 0.019 dB (half-open, 1554 Hz); worst $|\Delta Z|/|Z_{ref}|$ 1.18 % and 0.34 %. Bound 0.1 dB chosen here (as row 8). This is the low-frequency check that §5.5 Validity refers to; it does not separately test the patch model below $f_{open}/2$. Pass. |
| 14 | Open and half-open backs: dipole below $f_{open}$ | Patch flows against the driver rear volume velocity, $\lvert\sum_p U_{patch,p}-U\rvert/\lvert U\rvert$: 1.05 %, 2.39 %, 4.34 % at 20, 30, 40 Hz (open); 2.08 %, 4.80 %, 8.90 % (half-open). Log-slope 20→40 Hz 2.05 (open) and 2.09 (half-open), asserted in $[1.8,\,2.2]$ (chosen here; this section has no absolute row). Pass. |
| 15 | Open and half-open backs: continuity across the crossover (§5.4 wording) | Largest 1/24-octave step of $\lvert v\rvert$ inside $[f_{switch}/\sqrt2,\,f_{switch}\sqrt2]$: 1.92 dB (open) and 2.55 dB (half-open), against the 1 dB of §5.4. **Not met**; tagged `[!shouldfail]`. The 10 kHz-switch modal reference, which has no crossover in this band, has steps of 3.81 dB and 2.75 dB, and the closed box of `test_causal_continuum` has 3.24 dB (1×12 rear): the step comes from the modal structure of the response, not from the crossover. The relative criterion of `test_causal_continuum` (inside ≤ neighbouring octaves + 1 dB) is met, with neighbouring octaves at 6.71 dB and 4.32 dB. |
| 16 | Open and half-open backs: driver-velocity causality | Pre-onset energy of $v$ at nfft 65536: $[16,64)$ −88.2 dB (open) and −88.7 dB (half-open); $[64,256)$ −118.1 dB and −118.5 dB. Bound −80 dB. Pass. |
| 17 | Open and half-open backs: inverse-line causality | Pre-onset energy of $1/(S^2Z_{11}+1)$ at nfft 65536: $[16,64)$ −50.8 dB (open) and −50.6 dB (half-open), against −80 dB. **Not met**; tagged `[!shouldfail]`. $[64,256)$ (−44.9 and −44.6 dB) carries period-aliased energy and is printed, not asserted. The constant in the denominator is 1, as in the closed-box test; $R_0$ of §5.4 is not defined in this document. |
| 18 | Close mic: on-plane continuity (§8.1) | Coplanar discs, $a=0.14$ m, 2.5 $a$ apart: $\lvert 20\log_{10}(\lvert p_{on}\rvert/\lvert p_{front}\rvert)\rvert \le 0.5$ dB, and complex error $\le 0.06\,\lvert p_{front}\rvert$ for the on-plane value carried inward by $\delta=1$ mm, 20–500 Hz (stated before the run). Measured 0.0001 dB (23 Hz) and 0.0091 (498 Hz). Pass. |
| 19 | Close mic: on-plane termination and refusals (§8.1) | On the plane at $\rho=a(1+10^{-9})$, $1.5a$ and $3a$: finite spectra, so the ring construction ends. On the disc ($\rho=0.5a$) and behind the plane ($z=-1$ cm): `std::invalid_argument`. Pass. |
| 20 | Close mic: onset bound (§11.3) | Coplanar discs at 2.5 $a$, lateral gap $g=0.5a$: $c\cdot\text{min delay}\in[\,g-\lambda_{min}/8,\; g+a/2\,]$. Measured 0.2177 ms against $g/c=0.2040$ ms. Pass. |
| 21 | Close mic: presets, layouts, speaker 1, baffle plane at 0 cm (§8.1) | The seven builtin cabinet presets that exist before §5.6, and the four layouts other than `L4x12Slant` (the slanted preset and layout are excluded here: their shielding warnings are expected, §15 item 33, and row 31 covers them); speaker index 1 and the baffle-plane reference at 0 cm, for 2x12 and 4x12; 48 kHz, default render. Each IR is finite, peaks above $10^{-4}$ of full scale, and raises no "omitted" or "behind the baffle plane" warning. Pass. Aliasing warnings and residuals are reported, not asserted (§15 item 28). |
| 22 | Close mic: test-6 pre-onset criterion (2x12, 4x12) | Trim off. The pre-onset window $\lfloor t_0 f_s-32\rfloor$ is empty ($t_0=0.0583$ ms = 2.8 samples), so the criterion is not applicable here. It is asserted only when the window is non-empty; none is asserted. |
| 23 | Close mic: determinism (2x12, 4x12) | Cold engine, second cold engine and warm engine give bit-identical IRs and equal config hashes. Pass. |
| 24 | Close mic: quadrature and plane-mode measurement (§8.1, §15 item 27) | Disc average (6 × 12) against a 24 × 24 midpoint rule at 100, 250 and 500 Hz: $\le 0.1$ dB and complex relative error $\le 0.0116$ (measured $\le 0.0018$ dB and $\le 2.4\cdot10^{-4}$). The levels and on-axis departures of §15 item 27 are printed, not asserted. Pass. |
| 25 | Slanted box, θ = 0: cross-section modes (`[slant]`) | First 20 eigenvalues of §5.6.2 at the default mesh (κ₀ = 0 included) against the rectangle $\kappa^2=(n_y\pi/L_y)^2+(n_z\pi/L_z)^2$, sorted: relative error of κ ≤ 0.5 %; κ₀ ≤ 10⁻⁶ κ₁ (the constant mode's Rayleigh quotient is round-off of order ε κ²_max, about 2·10⁻⁷ κ₁ at the default geometry, so 10⁻⁸ is below what double precision can resolve). Stated before the run. |
| 26 | Slanted box, θ = 0: rear impedance against `CavityModel` (`[slant]`) | 4×12 defaults, closed box, 4 drivers, 40 Hz – $f_s\sqrt2$. 1/3-octave power averages of $\lvert Z_{11}\rvert$ and $\lvert Z_{12}\rvert$ agree with the rectangular `CavityModel` within 0.3 dB in every band; $\max_f\lvert Z_{12}-Z^{ref}_{12}\rvert\le10^{-2}\max_f\lvert Z^{ref}_{11}\rvert$. Stated before the run. |
| 27 | Slanted box: mesh convergence (`[slant]`) | Element edge $h$ halved (P2 at $h/2$): the lowest 10 cross-section frequencies at θ = 0 and θ = 30° change by < 0.1 % (relative). |
| 28 | Slanted box, θ = 30°: non-rectangular cross-section (`[slant]`) | (a) $V_{box}$ equals $L_xA_\Omega$ with $A_\Omega$ from the rectangle-minus-triangle formula of §5.6.1, and equals $L_x$ times the shoelace area of $Q_1\dots Q_5$, both to $10^{-12}$ relative. (b) The first non-zero cross-section mode at the default mesh agrees with the mesh halved twice ($h/4$) within 0.05 %. |
| 29 | Slanted box, θ = 30°: reciprocity and passivity (`[slant]`) | Rear impedance of the four 4×12 drivers, 1 Hz – $f_s\sqrt2$, 1001 points: $\max\lvert Z_{ij}-Z_{ji}\rvert/\max\lvert Z\rvert\le10^{-9}$; smallest eigenvalue of the Hermitian part $\ge-10^{-9}\,\mathrm{tr}$ at each point; $\lvert Z^{fm}_{ij}-Z^{fm}_{ji}\rvert\le10^{-12}\lvert Z^{fm}_{ij}\rvert$ for every pair. |
| 30 | Slanted box: junction wedge (`[slant]`, `[radiation]`) | (a) At θ = 0 the BTM sum of the hinge wedge vanishes to $10^{-12}$ for all source and observer angles on a 36 × 36 grid. (b) At θ = 30° its far-field BTM coefficient agrees with the GTD (Keller) coefficient for exterior angle π + θ, the reference of the §8.4 normalisation, within 1 % at 60 observer angles away from the shadow boundaries. |
| 31 | Slanted box: engine, finite IR (`[slant]`, `[solve]`) | `generic-4x12-slant-closed` at 48 kHz, for the default close mic and for a mic at 1 m: every sample finite, peak above $10^{-4}$ of full scale. Omitted-path warnings are reported, not asserted (§15 item 33). |
| 32 | Slanted box: test 6 at four rates (`[slant]`, `[validation]`, `[test6]`) | Row 6 criteria for the slant preset at 44.1, 48, 88.2 and 96 kHz (default close mic and 1 m); repeated runs bit-identical. If the long-ring residual of §15 item 28 occurs at a rate, that case is tagged `[!shouldfail]` and its measured values are printed; no bound is changed. |
| 33 | Slanted box: determinism (`[slant]`) | Cold, second cold and warm engine give bit-identical IRs and equal config hashes (as row 23). |
| 34 | Slanted box at θ = 0 against the straight 4×12 (`[slant]`) | `L4x12Slant` at θ = 0 and `L4x12`, same closed cabinet, default close mic and 1 m: 1/3-octave magnitudes in 100 Hz–2 kHz agree within 0.2 dB; IR peak sample within 1 sample at 48 kHz. |
| 35 | Slanted box: refusals (`[slant]`) | `std::invalid_argument` for: open or half-open back; panels enabled; nonzero slant with a layout other than `L4x12Slant`; θ ≥ 90° or an inadmissible Ω; a driver cutout crossing the hinge. |

Additional internal tests: duct mode-matching convergence in $N_s, N_b$; waveguide interpolation error (§4.2); open-back continuity as opening → 0 (→ closed box); $f_{switch}$ crossover continuity and causality (§5.4); FE mesh convergence and rigid-mode frequency; Miki validity flags; reciprocity ($Z^f$ symmetric, $Z^{cav}$ symmetric).

---

## 17. References

- Beranek, L. & Mellow, T. (2012). *Acoustics: Sound Fields and Transducers.* Academic Press. (radiation impedances, end corrections, T/S)
- Blevins, R. D. (1979). *Formulas for Natural Frequency and Mode Shape.* Van Nostrand Reinhold. (plate and beam frequencies, simply supported and clamped edges)
- Small, R. H. (1972–73). Closed-box loudspeaker systems, Parts I–II. *JAES* 20/21.
- Wright, J. R. (1990). An empirical model for loudspeaker motor impedance. *JAES* 38(10).
- Leach, W. M. (2002). Loudspeaker voice-coil inductance losses. *JAES* 50(6). (LR-2 / semi-inductance)
- Leissa, A. W. (1969). *Vibration of Plates.* NASA SP-160. (plate modes; the clamped square λ² = 35.99 of §9.7)
- Grafton, P. E. & Strome, D. R. (1963). Analysis of axisymmetrical shells by the direct stiffness method. *AIAA J.* 1(10).
- Pagneux, V., Amir, N. & Kergomard, J. (1996). A study of wave propagation in varying cross-section waveguides by modal decomposition. *JASA* 100(4).
- Kemp, J. A. (2002). *Theoretical and experimental study of wave propagation in brass musical instruments.* PhD thesis, Univ. of Edinburgh. (multimodal stepped ducts)
- Zorumski, W. E. (1973). Generalized radiation impedances and reflection coefficients of circular and annular ducts. *JASA* 54(6).
- Morse, P. M. & Ingard, K. U. (1968). *Theoretical Acoustics.* McGraw-Hill. (cavity modes, wall admittance perturbation)
- Kuttruff, H. *Room Acoustics*, 6th ed. (diffuse field)
- Miki, Y. (1990). Acoustical properties of porous materials — modifications of Delany–Bazley models. *J. Acoust. Soc. Jpn (E)* 11(1).
- Bradbury, L. J. S. (1976). The use of fibrous materials in loudspeaker enclosures. *JAES* 24(3).
- Svensson, U. P., Fred, R. I. & Vanderkooy, J. (1999). An analytic secondary source model of edge diffraction impulse responses. *JASA* 106(5).
- Vanderkooy, J. (1991). A simple theory of cabinet edge diffraction. *JAES* 39(12).
- USDA Forest Products Laboratory (2021). *Wood Handbook*, FPL-GTR-282.
- ITU-R BS.1770-5 (loudness pre-filter, for normalization only).
