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
| Coordinates | Cabinet frame: origin at the lower-left corner of the **front face of the baffle**, $x$ right, $y$ up, $z$ out of the cabinet toward the listener. Internal cavity occupies $z\in[-L_z-t_b,\,-t_b]$. |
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
3. **Interior field operator**: for a microphone inside the waveguide (closer to the dust cap than the aperture plane, a real situation for a front-loaded deep cone or a 5 mm cap distance), pressure and its gradient are evaluated directly from the modal field of the section containing the mic.

Physical content: the duct adds a mass $\approx\rho_0 t_b/(\pi a_{cut}^2)$ in series plus the flanged end correction; the recess + duct forms a front cavity whose lowest resonance is the **front-cavity resonance** reported in the UI (§4.4); the cutout lip shades high frequencies because the field must pass a step/edge (higher-order duct modes scatter back and are reflected at the lip); a chamfer or roundover reduces this because the flare is part of the waveguide geometry. None of this is a filter: it is what the mode-matching produces for the given geometry.

Validity: exact for an axisymmetric geometry up to the stair-case and modal truncation error, both controlled by $N_s, N_b$. Not modelled: the basket spokes in front of a front-loaded cone (they are behind the cone) and the basket in the rear-loaded flange gap; non-axisymmetric cutouts (e.g. a cutout that overlaps a baffle edge).

Cost control: the waveguide depends only on speaker geometry/modes, mounting, $t_b$, cutout and edge profile, and the frequency grid. It is cached (§12) and its outputs are smooth in frequency (the recess is < 0.5 ms long and strongly radiation-damped), so it is evaluated on **anchor frequencies with a fixed absolute spacing** $\Delta f_a$ (independent of $N_{fft}$: one solve serves every grid of the aliasing loop, §11.4) and interpolated to the grid bins after removing the section transit delay, with a Kaiser-windowed sinc kernel (12 taps, β = 8, over the Hermitian-extended anchor sequence; one segment: the duct-mode counts do not depend on frequency). A complex cubic was measured to leave a −41 dB replica and is not used. Default $\Delta f_a$ = 20 Hz (replica −82 dB on $Z^f_{00}$, −90 dB on $T_{00}$; 30 Hz fails at −79.5 dB). Unit tests bound the interpolation error against the full-resolution solve (< 0.1 dB, < 1° below 16 kHz) **and** its time-domain image: interpolating at spacing $\Delta f_a$ creates replicas of the residual at $t = \pm1/\Delta f_a$, whose energy must be < −80 dB re the transfer's own energy (measured on $Z^f_{00}$ and $T_{00}$ with $N_{fft}$ large enough that the replica is resolved).

### 4.3 Rear duct for front-loaded mounting

For a front-loaded speaker the cutout lies **behind** the cone: the cone's back radiates through the basket and the cutout (length $t_b$, radius $a_{cut}$) into the cavity. Modelled as a plane-wave transmission line (2×2 transfer matrix) between the cone's rear face and the cavity port at the inner baffle face; its input impedance replaces the bare cavity impedance at that driver's rear (§5). Valid while the duct's first non-planar mode is cut off: $f < 1.84\,c/(2\pi a_{cut})$ (≈ 700 Hz for a 280 mm cutout); above that the rear load is in the diffuse/statistical regime of §5.4 anyway, where only the duct's added mass is kept. For rear-loaded mounting the cone's back is directly in the cavity (no duct): rear load is the cavity impedance at the driver position.

### 4.4 Front-cavity resonance (diagnostic and test 8)

Reported as the lowest frequency where $\text{Im}\,Z^f_{00}$ (rigid-mode front load) crosses from mass-like to compliance-like with a local maximum of $\text{Re}\,Z^f_{00}$. Analytic reference for test 8: the lowest eigenfrequency of the same geometry in the **1-D plane-wave (Webster) approximation** — conical frustum (recess) + cylinder (duct), rigid at the neck section, terminated by the flanged end correction $0.8216\,a_{cut}$ — solved from its transcendental equation. Test geometry is chosen with $k a_{cut} < 1$ at the resonance (small driver, e.g. 6.5" with a deep cone) so the 1-D reference is valid; tolerance 5 %.

---

## 5. Enclosure

### 5.1 Internal geometry

$$L_x = W - 2t_w,\quad L_y = H - 2t_w,\quad L_z = D - t_b - t_{back},\qquad V_{net} = L_xL_yL_z - \sum_i V_{drv,i} - V_{brace}.$$

$V_{drv}$ (magnet + basket) and bracing are removed from the volume (compliance) only; the modal basis remains that of the full rectangle (they are not modelled as scatterers — stated limitation). $t_{back}=0$ for a fully open back.

### 5.2 Closed box: modal Green's function with mutual coupling

Rigid-wall modes $\Psi_{\mathbf n}(\mathbf x) = \cos\frac{n_x\pi x}{L_x}\cos\frac{n_y\pi y}{L_y}\cos\frac{n_z\pi z'}{L_z}$, $\omega_{\mathbf n} = c\pi\sqrt{(n_x/L_x)^2+(n_y/L_y)^2+(n_z/L_z)^2}$, norm $\Lambda_{\mathbf n} = \frac{1}{\varepsilon_{n_x}\varepsilon_{n_y}\varepsilon_{n_z}}$ ($\varepsilon_0=1,\ \varepsilon_{n>0}=2$).

The acoustic transfer impedance from a volume-velocity source $U_j$ (driver $j$'s rear face, disk $D_j$) to the disk-averaged pressure at driver $i$:

$$Z^{cav}_{ij}(\omega) = \frac{\rho_0 c^2}{V_{eff}}\sum_{\mathbf n} \frac{j\omega\,\bar\Psi_{\mathbf n,i}\,\bar\Psi_{\mathbf n,j}}{\Lambda_{\mathbf n}\left(\omega_{\mathbf n}^2 - \omega^2 + 2j\delta_{\mathbf n}\omega\right)},\qquad \bar\Psi_{\mathbf n,i} = \frac{1}{|D_i|}\int_{D_i}\Psi_{\mathbf n}\,dS.$$

- The $\mathbf n = 0$ term is the **lumped compliance** $1/(j\omega C_{ab})$, $C_{ab}=V_{eff}/(\rho_0c^2)$, with its loss $\delta_0$ — so the closed-box resonance of test 1 is a consequence of this sum, not a separate formula.
- Off-diagonal $i\ne j$ terms are the **mutual coupling** between drivers through the shared air (all drivers see one volume, not $V/N$ each).
- Disk averaging (numerical, 2-D Gauss over the disk, 16–64 points) gives each driver's finite-size coupling to each mode, and depends on the driver's $(x,y)$ — layout enters here.
- **Truncation residual**: modes with $\omega_{\mathbf n} > \omega_{trunc}$ ($\omega_{trunc} = 2\,\omega_{switch}$, and at most `maxModes` modes) are replaced by their quasi-static (mass-like) sum: $Z^{res}_{ij} = j\omega M^{res}_{ij}$, where $M^{res}_{ii}$ = (low-frequency radiation mass of a baffled piston of the driver's area, $8\rho_0/(3\pi^2 a)$) minus the static mass already carried by the retained modes, clamped ≥ 0; $M^{res}_{i\ne j}$ = $\rho_0/(2\pi d_{ij})$ minus retained part, clamped. This restores the local near-field air mass a truncated modal sum misses.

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

Between driver apertures $i\ne j$ at centre distance $d_{ij}$: $Z^{fm}_{ij} = \frac{j\omega\rho_0}{2\pi d_{ij}}e^{-jkd_{ij}}\,\frac{2J_1(ka_i)}{ka_i}\frac{2J_1(ka_j)}{ka_j}$ (baffled point-source approximation with piston directivity at grazing incidence). Valid for $d_{ij} \gtrsim 2a$ (true for all standard layouts); the baffle is treated as infinite for this term (edges are a second-order correction to a second-order effect).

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

**Discretization.** Rings in $r$ × azimuthal segments; the azimuthal count per ring is chosen adaptively so the path-length variation across a patch is $<\lambda_{min}/8$ (one segment when the mic is on the axis). The integral is evaluated **in the time domain as a delay histogram**: each patch contributes an impulse $w_i\,\delta(t-R_i/c)/R_i$ for each aperture mode $m$; impulses are written with a band-limited fractional-delay kernel (Kaiser-windowed sinc, 32 taps, at $2\times$ the output rate), then one FFT per $(i,m)$ gives $G_{i,m}(\omega)$ exactly up to the kernel bandwidth. Multiplying by $j\omega\rho_0/(2\pi)$ completes the Rayleigh integral. This is exact (not an interpolation) and costs O(patches × kernel + FFT).

**Mic inside the waveguide** (closer to the cone than the aperture plane): use the interior field of §4.2 instead.

Validity: the Rayleigh integral is exact for a planar velocity distribution in an infinite rigid baffle. The finite baffle is accounted for by §8.4. The aperture plane is planar by construction, so the cone's depth is handled exactly by the waveguide rather than approximately by "Rayleigh with depth".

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

For a slanted cabinet (phase 4) the upper/lower baffle junction is an additional wedge with exterior angle $\pi + $ slant angle.

Normalization: the source strength is that of the free monopole of §8.1, $e^{-jkR}/(4\pi R)$ per unit, so the prefactor above carries an extra $1/(4\pi)$ relative to the bare BTM kernel; it is fixed independently by the GTD (Keller) wedge-coefficient limit in the tests.

Validity: first-order diffraction only. Second-order (edge-to-edge) is included only for rear paths (§8.5). First-order BTM is exact for a single wedge but not for a closed box: the low-frequency limit of a far on-axis baffle step comes out ≈ −7.3 dB instead of the exact −6.0 dB (measured, 0.5 m square face; the missing part is carried by edge-to-edge paths). For close mics the diffracted field is ≈ 20–40 dB below the direct field and the model's accuracy there is irrelevant; for distant mics it matters and is good to within the first-order assumption.

### 8.5 Rear radiation (open / half-open)

The opening patches' volume velocities (§5.5) are point sources on the back face. A mic in front has no line of sight to them: the paths go over the back edge, along a side/top/bottom wall, and over the front edge. **Second-order BTM** (edge-to-edge, Svensson's discrete formulation) computes these; the histogram method keeps cost linear in (edge points)², with edge points ≤ 32 per edge → ≲ 10⁴ contributions per patch group, precomputed per geometry and mic pose. The emission is the patch volume velocity of §5.5 (the port network including its continuum), propagated to the microphone by the same transfer: $p_{rear}(s)=\sum_p U_{patch,p}(s)\,T_p(s)$, one causal expression at every frequency. There is no statistical source and no blend. The diffuse-field share $\tau_o=S_o/(S_o+\sum_w\alpha_wS_w)$ (Kuttruff), which a statistical source would use, is what the continuum should reproduce, because the openings' outside conductance and the walls' absorption divide the interior energy in that ratio. Its agreement is checked in §16 rather than assumed. Result: dipole cancellation at LF and the path-length comb that makes open backs sound open.

### 8.6 Grille cloth

A limp porous sheet with flow resistance $R_g$ (Pa·s/m) and surface mass $m_g$ (kg/m²): normal-incidence transmission $\tau(\omega) = \left[1+\frac{Z_g}{2\rho_0c}\right]^{-1}$, $Z_g = \left(R_g^{-1}+(j\omega m_g)^{-1}\right)^{-1}$. Applied only to contributions reaching field points in front of the grille plane. Typical grille cloth: $R_g\approx 20$–$100$ Pa·s/m → $|\tau|$ within 0.1–0.5 dB of unity. Default off; honestly tiny.

---

## 9. Panels (phase 4)

### 9.1 Plates

Each wall (baffle, top, bottom, sides, back) is a rectangular orthotropic Kirchhoff plate, simply supported or clamped edges (preset; real joints are in between — calibration knob). Material presets: birch ply, poplar ply, MDF, pine (Wood Handbook, USDA FPL-GTR-282, 2021; ply values per EN 789 type tables or manufacturer sheets, with source per value). Flexural rigidities $D_x, D_y, D_{xy}$, surface mass $\rho h$, loss factor $\eta$. Simply supported modes:

$$\omega_{pq}^2 = \frac{\pi^4}{\rho h}\left[D_x\left(\frac{p}{a}\right)^4 + 2(D_{xy})\left(\frac{p}{a}\right)^2\left(\frac{q}{b}\right)^2 + D_y\left(\frac{q}{b}\right)^4\right].$$

The baffle has the driver cutouts (stiffness/mass reduction): handled by a Rayleigh–Ritz correction removing the cutout's mass and an approximate stiffness reduction, documented as approximate.

### 9.2 Fluid–structure coupling

Plate modes couple to cavity modes through overlap integrals $C_{\mathbf n,pq} = \int_{wall}\Psi_{\mathbf n}\,\varphi_{pq}\,dS$ (analytic for cosine × sine). The cavity problem of §5.2 is extended with plate modal coordinates (two-way coupling: plates are loaded by the internal pressure and act as additional volume-velocity sources on the cavity). Panel modes radiate outward; their radiation to the mic uses the Rayleigh integral over each panel (baffled-panel approximation; for side panels, which do not face the mic, plus first-order edge diffraction around the front edges). Panels on the baffle also move the drivers' frames slightly — neglected.

### 9.3 Tolex and grille

Tolex: added surface mass (≈ 0.3–0.6 kg/m², source in constants) and added loss (constrained-layer-free, so small: Δη ≈ 0.002–0.01) on the plates it covers. Its audible effect is expected to be small; the model reports the panel-radiated energy fraction so the user can see that.

---

## 10. Microphone

Output for a field point $\mathbf x_m$ with axis $\hat{\mathbf m}$:

$$s(\omega) = S_{cap}(\omega)\left[\alpha\,\bar p + (1-\alpha)\,\bar g\right],\qquad g = \frac{1}{jk}\hat{\mathbf m}\cdot\nabla p\ \ (\text{§8.2}),$$

- $\alpha\in[0,1]$: polar pattern (1 = omni, 0.5 = cardioid, 0 = figure-8). For a plane wave this gives the textbook $\alpha+(1-\alpha)\cos\theta$; for spherical/near fields it gives the distance-dependent proximity effect automatically.
- Bars: averaging over the diaphragm (disk of radius $r_{cap}$, 7-point quadrature), so a large diaphragm loses HF off axis and in strongly non-uniform near fields — this falls out of evaluating the field at 7 points.
- $S_{cap}(\omega)$: capsule transducer response, a mechanical model of the diaphragm (2nd-order diaphragm resonance $f_d, Q_d$ with peak height $G_d$, a 2nd-order LF corner $f_{lo}$ and a 2nd-order HF rolloff, all applied to the whole capsule output $\alpha\bar p+(1-\alpha)\bar g$; for condensers the resonance is above the band): this is the *microphone's* frequency response, not a cabinet-dependent filter. Presets: "Dynamic cardioid (57-style), generic", "Ribbon figure-8, generic", "Small-diaphragm condenser, generic". Labelled generic in the UI.

Mic placement parameters: speaker index, $x/y$ offset from cone centre, distance $d$ along the baffle normal from the chosen **reference plane** (dust-cap apex, cone rim / aperture plane, or grille/baffle front plane — shown in the UI), tilt angle and tilt azimuth (default: tilted toward cone centre).

---

## 11. IR synthesis

### 11.1 Frequency grid

Output length $N_{out}\in[1024, 8192]$ at host rate $f_s$. Grid: $N_{fft} = 4N_{out}$ (minimum), bins $f_k = kf_s/N_{fft}$, $k=0\ldots N_{fft}/2$. $H(0)=0$ (exact: a sealed box radiates nothing at DC; an open box neither). Nyquist bin: real part only. All sub-models are evaluated at $f_k$ (or on a decimated sub-grid with interpolation where stated: §4.2).

### 11.2 Inverse transform

Every sub-model must be a causal transfer function of $s=j\omega$ (built from resonators, delays, lumped elements, rational or exact functions). Switching between two estimates of the same quantity by a real, frequency-dependent weight $t(\omega)$ is a zero-phase filter and is not allowed: it shows up as pre-onset energy (test 6). Crossovers between numerical methods are done in a parameter that preserves causality (e.g. mode frequency, §5.4).

$h_{long} = \text{IRFFT}_{N_{fft}}\{H\}$ (real, true phase: no minimum-phase conversion).

**Sampling chain (fixed anti-alias response).** The IR is the physical response as a sampled measurement would record it: $H$ is multiplied by a fixed, zero-phase anti-alias response $A(f)$ = 1 for $f \le f_a = \max(20\text{ kHz},\,0.9 f_N)$ and $\tfrac12\bigl(1+\cos\pi\tfrac{f-f_a}{f_N-f_a}\bigr)$ up to Nyquist $f_N$ (constants `kAntiAliasPassbandFraction`, `kAntiAliasMinPassbandHz`). This stands in for the linear-phase decimation filter every measured IR passes through (delta-sigma ADC filters pass to ≈ 0.4535·fs ≈ 0.907·$f_N$). It is identical for every configuration and leaves the audio band (≤ 20 kHz) untouched at every supported rate, so it is not a cabinet EQ. Without it, a response that is still ≈ −44 dB at Nyquist (cone breakup, default cabinet) is cut by a brick wall, and the sinc pre-ringing of the direct-sound onset wraps to the end of the buffer. Measured on the default cabinet at 48 kHz (mic 1 m): tail residual −76 dB, pre-onset −71 dB without $A$; −85 dB and −85 dB with it (test 6 then passes at all four rates). Band-limit pre-ringing is not acausality: the causality checks of individual sub-models whose spectra do not decay at Nyquist ($Z^f$, $T$ per unit modal velocity) are made with the same $A(f)$ applied in the test.

### 11.3 Propagation delay and optional trim

$t_0$ = the shortest acoustic path from any radiating point to the mic divided by $c$. With **trim on** (default), $H$ is multiplied by $e^{+j\omega\tau}$, $\tau = t_0 - G/f_s$, $G$ = 16 samples at 48 kHz (scaled with rate): the onset lands $G$ samples into the IR, so band-limited pre-ringing of the onset is not wrapped to the end of the buffer. $\tau$ may be negative ($t_0 < G/f_s$, e.g. a microphone a few mm from the dust cap): the IR is then delayed. For a microphone inside the waveguide, $t_0$ is the shortest straight distance from the capsule quadrature points to the section floors (radiator and rigid steps; a lower bound) over $c$. $\tau$ is fractional; the trim is a pure delay applied in the frequency domain and is the same for any cabinet geometry (it depends only on the shortest path, which is a physical distance). With **trim off**, the full propagation delay is kept.

### 11.4 Truncation and time-aliasing control

$h = h_{long}[0..N_{out})$ with a half-Hann fade over the last $\min(N_{out}/8, 512)$ samples.

Aliasing check: tail energy $E_{tail} = \sum_{n=N_{fft}/2}^{N_{fft}-1}h_{long}^2$ relative to total. If $> -80$ dB (lightly damped modes in a low-loss box), $N_{fft}$ is doubled (up to $16N_{out}$) and the solve repeated. The diagnostics report the final $N_{fft}$ and the residual. Energy beyond $N_{out}$ that is cut by truncation is also reported (the user picked the IR length).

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
| L1 front path | $Z^f_i(\omega)$, $T_i(\omega)$, interior-field operator | L0, mounting, $t_b$, cutout, edge profile, $t_g$, grid |
| L2 cavity | Mode list, disk/patch-averaged shapes, damping, residual masses, port set | W/H/D, $t_w$, $t_b$, $t_{back}$, layout, lining/fill, back type/opening, $T$, mounting (rear duct) |
| L3 radiation | Aperture/edge/rear delay-histogram spectra $G(\omega)$ | Mic pose & type geometry, layout, aperture radii, baffle W/H, back geometry, grid |
| L4 solve | Per-frequency coupled solve, IFFT, trim, fade, normalization | Everything (cheap: driver electrical, amp, wiring) |

Dragging a mic recomputes L3+L4; dragging cabinet width recomputes L2+L3+L4; changing amp impedance recomputes L4 only.

### 12.2 Budget (target: < 30 ms per regeneration at 48 kHz, $N_{out}=2048$, $N_{fft}=8192$, 4097 bins, single 2.5 GHz core + up to 4 worker threads)

| Stage | Estimate |
|---|---|
| L2 modal sum (≤ ~300 modes below $f_{trunc}$, ≤ 4 drivers, bins below $f_{switch}$) | 3–6 ms |
| L1 waveguide (decimated ×4, $N_b\le24$, $N_s\le32$) | 10–25 ms, only on mounting/cutout/speaker change |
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

---

## 15. Known limitations

1. **Linear only.** No $B\ell(x)$, $C_{ms}(x)$, cone break-up nonlinearity or voice-coil heating. An IR is linear by definition; this is inherent, not an omission.
2. **Axisymmetric cone.** Circumferential ("bell"/rocking) modes are not modelled. They radiate weakly on axis but contribute off axis and at far-off-centre mic positions. Corrugated/ribbed cones are represented by effective material values.
3. **Mic body** does not scatter (a real SM57-size body at 1 cm does).
4. **Box interior is a rigid-walled rectangle** (until panels, phase 4), with magnets, baskets and braces as volume displacement only (not as scatterers).
5. **Single temperature**, still air.
6. **Fully open back** radiates as an aperture in a rigid back plane (§5.5): opening radiation mass ≈ 25 % high.
7. **Front-loaded frame offset**: the aperture plane for front-loaded drivers is treated as baffled by an infinite plane (the frame flange + baffle, offset $t_g$ ignored for the Rayleigh integral; included for diffraction geometry).
8. **Edge diffraction** first order (front), second order (rear); no third order. Consequence: the far-field baffle step of a closed box settles near −7.3 dB instead of −6.0 dB at very low frequency (§8.4); close-mic IRs are unaffected (diffracted field 20–40 dB below direct).
9. **Fitted breakup parameters** are effective values (magnitude-only data is non-unique).
10. **Air-load bookkeeping** ($M_{air,free}$) is an approximation tied to how datasheet $M_{ms}$ was measured.
11. **No room.** Off by default per spec.
12. **Rear duct above cut-on** (front-loaded): plane-wave two-port applied at all frequencies (§5.4); higher duct modes above $1.84c/(2\pi a_{cut})$ are not represented.
13. **Open-back patch resolution** (§5.5, §8.5): the opening is resolved by $P=4\times4$ patches, which is coarse above $f_{open}$. The emission level and phase above $f_{open}$ are accurate only as far as this resolution allows (accuracy, not causality). The former real-weight blend between the patch model and a statistical rear source, which produced pre-onset energy in open and half-open IRs, has been removed (§5.5, §8.5).
14. **Open-back causality status** (§5.4, §5.5; §16 rows 15 and 17). Test 6 and the driver-velocity precursor are met. Two §5.4 statements are not met as worded: the 1 dB step across the crossover (row 15), where the closed box also exceeds 1 dB and the modal reference has a larger step in the same band; and the −80 dB precursor of the inverse line $1/(S^2Z^{cav}_{ii}+R_0)$ (row 17), measured at about −50 dB in $[16,64)$ samples. $R_0$ is not defined in this document. Both checks are tagged `[!shouldfail]` and report their measured values; their bounds were not changed.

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

Additional internal tests: duct mode-matching convergence in $N_s, N_b$; waveguide interpolation error (§4.2); open-back continuity as opening → 0 (→ closed box); $f_{switch}$ crossover continuity and causality (§5.4); FE mesh convergence and rigid-mode frequency; Miki validity flags; reciprocity ($Z^f$ symmetric, $Z^{cav}$ symmetric).

---

## 17. References

- Beranek, L. & Mellow, T. (2012). *Acoustics: Sound Fields and Transducers.* Academic Press. (radiation impedances, end corrections, T/S)
- Small, R. H. (1972–73). Closed-box loudspeaker systems, Parts I–II. *JAES* 20/21.
- Wright, J. R. (1990). An empirical model for loudspeaker motor impedance. *JAES* 38(10).
- Leach, W. M. (2002). Loudspeaker voice-coil inductance losses. *JAES* 50(6). (LR-2 / semi-inductance)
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
