# Metal Detectors: Mathematics and Physics Theory — Learning Knowledge Base

## Summary

A metal detector is a **quasi-static, near-field, magnetic-induction inverse problem**, not a radar. At 3–100 kHz the free-space wavelength is 3–100 km, the coil–target distance is 0.05–0.5 m, and displacement current is negligible everywhere except (marginally) in seawater. Everything follows from three facts:

1. **Geometry taxes you as $1/r^6$.** A coil's dipole field falls as $1/r^3$ on the way down; a small target re-radiates as a dipole, $1/r^3$ on the way back. Doubling depth costs $2^6 = 64\times$ signal ($36.1\ \mathrm{dB}$). This is a *fundamental* limit — no electronics repeal it; they only buy back dB against noise and ground.
2. **A target is (to first order) one or a few RL poles.** Its whole frequency/time signature is largely set by time constant(s) $\tau = L/R$ (size, conductivity $\sigma$, permeability $\mu$, shape, orientation). Measuring phase vs frequency (VLF) or decay vs time (PI) is measuring $\tau$ — the Laplace/Fourier dual of the same pole. That, plus a $3\times3$ polarizability tensor in the advanced literature, is the complete target descriptor at dipole order.
3. **The ground is a distributed target that is usually bigger than the target.** Frequency-dependent complex susceptibility $\chi(\omega)=\chi'-j\chi''$ from superparamagnetic magnetite/maghemite gives a log-frequency / $t^{-1}$ response that can swamp a coin or a low-metal mine. Most commercial "technology" (multi-frequency, ground balance, PI ground subtraction) is, mathematically, **choosing linear combinations of channels in which the ground vector cancels and (most) target vectors do not** — and every such combination has a blind $\tau$ / blind phase where the target cancels too. Patents disclose exactly that linear-algebra idea and, consistently, do *not* disclose the coefficients, weightings, adaptive rules or classifier thresholds actually shipped.

Confidence: foundations, sphere/RL models, soil log-model, polarizability-tensor UXO literature and the named patents are **verified from sources cited per-section (index reads, 2026-12-02)**. Worked numbers labelled *Derivation / computed* are computed in-text from sourced formulae and sourced material constants, so they are checkable without trusting this report. Numbers labelled *Illustrative* are order-of-magnitude teaching values, **not** measurements. An explicit NOT-FOUND list (§11) separates hobbyist lore from sourced fact.

**How to read:** §1–2 physics, §3 ground, §4 coils/noise, §5 VLF, §6 PI, §7 limits of inference (the innovation core), §8 advanced literature, §9 opportunity map (table), §10 learning path, §11 could-not-verify, §12 symbols, §13 patent map, §14 canon, Sources.

---

## 1. Electromagnetics Foundations

### 1.1 Maxwell, quasi-static approximation

Full Maxwell (SI): $\nabla\times\mathbf E=-\partial\mathbf B/\partial t$, $\nabla\times\mathbf H=\mathbf J+\partial\mathbf D/\partial t$, $\mathbf B=\mu\mathbf H$, $\mathbf J=\sigma\mathbf E$, $\mathbf D=\varepsilon\mathbf E$.

*Derivation — why detectors drop $\partial\mathbf D/\partial t$:* the ratio of displacement to conduction current is $\omega\varepsilon/\sigma$.

- Soil, $\sigma=0.01\ \mathrm{S/m}$, $\varepsilon_r\approx10$, $f=15$ kHz: $\omega\varepsilon/\sigma = (2\pi\cdot15000\cdot10\cdot8.854\times10^{-12})/0.01 \approx 8.3\times10^{-4} \ll 1$. Negligible.
- Seawater, $\sigma\approx4\ \mathrm{S/m}$, $\varepsilon_r\approx80$: ratio $\approx 1.7\times10^{-4}$ at 15 kHz. Still negligible for conduction, though seawater's *conductive* loss (below) is not negligible.
- Air/target metal: $\sigma$ huge or the medium is insulating but $r\ll\lambda$: $\lambda=c/f$ = 20 km at 15 kHz, 3 km at 100 kHz, vs $r\le0.5$ m, so retardation phase $kr = 2\pi r/\lambda \le 10^{-3}$ rad. No wave propagation, no radar range equation, no $1/r^2$ power law — fields are the *static* fields of the instantaneous currents (Biot–Savart), oscillating in time.

Quasi-static (eddy-current / magneto-quasistatic) system actually solved:

$$\nabla\times\mathbf E=-\partial\mathbf B/\partial t,\qquad \nabla\times\mathbf H\approx\sigma\mathbf E\ \text{(in conductors)},\qquad \nabla\cdot\mathbf B=0$$

Combining gives the **magnetic diffusion equation** $\nabla^2\mathbf B = \mu\sigma\,\partial\mathbf B/\partial t$ (source: skin-effect treatment giving $\nabla^2 H=\mu\sigma\,\partial H/\partial t$, Unseel, https://unseel.com/physics/skin-effect ). Fields *diffuse*, they do not propagate; the diffusion length is the skin depth. Consequence: phase is not distance/$c$; all phase information is material response ($\tau$, $\chi''$) and geometry sign — which is why phase can be a material ID at all.

Complex material description used throughout: $\mu = \mu_0(\mu'_r - j\mu''_r)$, $\sigma$ real (mostly), susceptibility $\chi = \chi' - j\chi''$ with $e^{+j\omega t}$ convention in this report unless stated. **Warning (verified practical pitfall, not a sourced claim — convention):** vendors and papers mix $e^{j\omega t}$ / $e^{-i\omega t}$, R/X vs I/Q sign, and "phase" measured from TX current, TX voltage, or RX emf ($-d\Phi/dt$ adds 90°). Absolute phase numbers are never comparable across sources without the convention; *differences* and *frequency trends* are.

### 1.2 Coil as magnetic dipole; the $1/r^6$ law

On-axis field of a circular loop radius $a$, $N$ turns, current $I$, at axial distance $z$ (exact, Biot–Savart):

$$B_z(z)=\frac{\mu_0 N I a^2}{2(a^2+z^2)^{3/2}}$$

For $z\gg a$ this is the dipole field $B\approx \mu_0 m/(2\pi z^3)$ with $m=NIA$; off-axis dipole field in general:

$$\mathbf B(\mathbf r)=\frac{\mu_0}{4\pi r^3}\big[3\hat{\mathbf r}(\mathbf m\cdot\hat{\mathbf r})-\mathbf m\big]\quad\Rightarrow\quad |\mathbf B|\propto 1/r^3$$

*Round trip (derivation):* primary field at target $\propto 1/r^3$ → induced dipole moment $m_t \propto B_{primary}$ (linear target, §2) → secondary field back at RX coil $\propto m_t/r^3$. Hence

$$V_{RX}\ \propto\ \frac{1}{r^6}\qquad (r\gg a,\ r\gg \text{target size})$$

Minelab's own form for a mono-loop keeps the finite coil size: signal $\propto 1/(a^2+z^2)^3$, becoming $1/z^6$ beyond $\approx$40 cm for an 11-inch mono, and "an increase in depth of 12% can halve the signal" (check: $1.12^6=1.97$ ✓) — Candy, *Metal Detector Basics and Theory*, via https://manuals.plus/m/336fa8ecc5a0cf29332ad24db9dd41d78d343cf7214d78875875384f6b6c83e5 (index). Same $1/d^6$, "doubling depth makes it 64 times weaker", at https://www.videophysics.com/metal-detector and https://circuit3d.com/how-a-metal-detector-works (index).

*Worked example:* a coin giving 1.0 mV (after preamp, arbitrary units) at 15 cm gives at 30 cm $1.0/64 = 15.6\ \mu$V, at 45 cm $1.0/3^6 = 1.37\ \mu$V, at 60 cm $0.24\ \mu$V. In dB: $-20\log_{10}(64) = -36.1$ dB per doubling. Candy notes deep-target RX signals can be "millions of times weaker than the transmit signal" ($\ge120$ dB TX→RX dynamic range problem, §4.5) — same source as above.

*Implications:* (i) depth claims are logarithmically cheap to inflate and exponentially expensive to earn: +6 dB of real SNR (noise, ground rejection, TX moment) buys only $2^{6/6}$… precisely, depth factor $10^{6/(20\cdot6)}=1.12$, i.e. **+12% depth per +6 dB**. (ii) Near the coil ($z\lesssim a$) the law softens to $(a^2+z^2)^{-3}$ — big coils win at depth, lose surface resolution (§4.6). (iii) Any "2× depth" claim implies 64× signal found somewhere; demand to know where.

### 1.3 Skin depth

For a good conductor, solving the diffusion equation for a half-space gives $J(z)=J_0 e^{-z/\delta}e^{-j z/\delta}$ with

$$\boxed{\ \delta=\sqrt{\frac{2}{\omega\mu\sigma}}=\sqrt{\frac{\rho}{\pi f\mu}}\ }$$

field falls to $1/e$ and rotates 1 rad per $\delta$ (source: https://unseel.com/physics/skin-effect ; formula also https://www.protoflow.ai/tools/skin-depth-calculator , index). Resistivities used (20 °C, $\mu\Omega\cdot$cm, Protoflow table): Ag 1.587, Cu 1.724, Au 2.214, Al 2.653. *Note:* other tables give Au 2.44, Cu 1.68 (e.g. NextPCB calculator page, index) — alloy/temperature differences of ~10% in $\rho$, ~5% in $\delta$. Table below is *computed* from the Protoflow constants via $\delta\propto1/\sqrt f$ anchored at its published 10 kHz row (Ag 634, Cu 661, Au 749, Al 820 µm).

| Material | 5 kHz | 15 kHz | 40 kHz | 100 kHz |
|---|---|---|---|---|
| Silver ($\sigma\approx6.3\times10^7$ S/m) | 897 µm | 518 µm | 317 µm | 200 µm |
| Copper ($5.8\times10^7$) | 935 µm | 540 µm | 331 µm | 209 µm |
| Gold ($4.5\times10^7$) | 1059 µm | 612 µm | 375 µm | 237 µm |
| Aluminium ($3.8\times10^7$) | 1160 µm | 670 µm | 410 µm | 259 µm |
| Seawater ($\sigma\approx4$ S/m, $\mu_r=1$) — *computed* | 3.56 m | 2.06 m | 1.26 m | 0.80 m |
| Soil, conductive part only ($\sigma=0.01$ S/m) — *computed* | 71 m | 41 m | 25 m | 16 m |

Reading: (i) A 1–2 mm coin is *several skin depths thick* at all detector frequencies — eddy currents are a surface sheet; coin response saturates with frequency (§2) and thickness beyond ~$2\delta$ is invisible. (ii) A 0.1 mm gold flake / foil is *thinner* than $\delta$ — volume-limited, weak, fast $\tau$; hence high frequency for small gold. (iii) Ground/seawater "skin depth" in metres means conductive ground does **not** shield by skin effect at VLF; ground trouble is susceptibility (§3) and bulk conductive (salt) quadrature signal, not attenuation. Do not let anyone explain salt-beach problems with "skin depth in the ground". (iv) Ferrous metal: $\mu_r$ of 100–1000 divides $\delta$ by 10–30 (iron at 60 Hz $\delta\approx0.65$ mm vs Al 10.6 mm, Unseel table) — iron's eddy response is a thin, lossy skin on a permeable core; both effects coexist (§2.4).

### 1.4 Eddy currents, Lenz, complex permeability

Faraday: $\mathcal E=-\partial\Phi_B/\partial t$ around any loop in the target; Lenz: the induced current's field opposes the *change*. In circuit language the target loop has $R$ (dissipation → in-phase-with-loss component, heat) and $L$ (stored energy → quadrature component). The ratio $\omega L/R=\omega\tau$ decides which dominates — the entire discrimination story is reading that ratio. Ferromagnetic material adds magnetisation $\mathbf M=\chi\mathbf H$ with $\chi$ complex and field-dependent: $\chi'$ concentrates flux (positive reactive signal, §2.4), $\chi''$ is hysteretic/viscous loss. Superparamagnetism (§3) is the small-grain limit where thermal energy flips single-domain grains with a distribution of relaxation times — formally the same Debye-relaxation mathematics as an RL pole, but with a *log-uniform distribution* of poles, which changes power laws qualitatively.

---

## 2. Target Modelling

### 2.1 Equivalent RL circuit — the single-pole model

Model (source: Svatoš, Vedral & Fexa, *Metal detector excited by frequency-swept signal*, Metrol. Meas. Syst. 18 (2011) 57–68, http://journals.pan.pl/Content/89742/PDF/Journal10178-VolumeXVIII%20Issue1_06%20paper.pdf.pdf ; also Candy's R/X exposition): TX coil (1), target loop (2: $R_t, L_t$), RX coil (3), mutual inductances $M_{12},M_{23},M_{13}$. Eliminating the target current gives an RX transfer function of the form

$$G(\omega) = -\beta\,\frac{j\omega\alpha}{1+j\omega\alpha}\ \ \text{(up to sign/convention)},\qquad \alpha\equiv\tau=\frac{L_t}{R_t},\quad \beta\propto\frac{M_{12}M_{23}}{L_1L_3\text{-terms}}$$

i.e. **$G(\omega)=\beta \times (\text{target spectral function})$, a clean factorisation**: $\beta$ (real, geometry) carries *all* the position/orientation/coupling ($1/r^6$ lives here), and the bracket carries *all* the material/shape/frequency dependence. Svatoš et al. state the response function as a product of a coupling coefficient $\beta$ depending on relative size/position and a response parameter depending on the object (index read of paper). This factorisation is the theoretical basis of target ID (§2.5).

With $H(\omega)=\dfrac{j\omega\tau}{1+j\omega\tau}$:

$$|H|=\frac{\omega\tau}{\sqrt{1+(\omega\tau)^2}},\qquad \angle H = 90^\circ-\arctan(\omega\tau)$$

- $\omega\tau\ll1$ (small/low-$\sigma$/low-$f$): $H\approx j\omega\tau$ — small, *loss-dominated* (detector "R" channel), grows $\propto f$.
- $\omega\tau\gg1$: $H\to1$ — *reactance-dominated* ("X" channel), saturated, frequency-independent.
- Eddy-current lag behind the inducing emf is $\arctan(\omega\tau)$; vendor "target phase" is a convention-dependent rotation of $\angle H$ (often plotted so phase increases monotonically with $\omega\tau$ as $\arctan(\omega\tau)$: $0^\circ$ resistive → $90^\circ$ reactive). The mission's "phase lag $=\arctan(2\pi f\tau)$ style" is this quantity.

*Worked example — illustrative $\tau$ ladder at three frequencies* ($\phi=\arctan(\omega\tau)$):

| Target (illustrative $\tau$) | 5 kHz | 15 kHz | 40 kHz |
|---|---|---|---|
| Foil / tiny gold, $\tau=10\ \mu$s | $\omega\tau=0.31,\ \phi=17^\circ$ | 0.94, $43^\circ$ | 2.5, $68^\circ$ |
| Gold ring / nickel, $\tau=50\ \mu$s | 1.6, $58^\circ$ | 4.7, $78^\circ$ | 12.6, $85^\circ$ |
| Silver coin, $\tau=200\ \mu$s | 6.3, $81^\circ$ | 18.8, $87^\circ$ | 50, $89^\circ$ |

Lesson, quantitatively: at a *single* low frequency the silver coin and the ring are 23° apart; at 40 kHz they are 4° apart (both saturated) while foil separates. No single frequency separates all three — the mathematical (not marketing) reason for multi-frequency (§5.5) and for high-frequency gold machines.

*$\tau$ scaling (derivation):* for a loop/ring of characteristic size $\ell$, $L\sim\mu_0\ell\times(\text{log factor})$, $R\sim\rho\,\ell/A_{eff}$ with $A_{eff}\sim \ell\delta$ in the skin regime or $\ell t$ ($t$ = thickness) in the thin regime. Hence $\tau\sim\mu_0\sigma\ell^2$ (thick, up to logs) or $\mu_0\sigma\ell t$ (thin sheet). **$\tau\propto\sigma\ell^2$ is the key degeneracy** (§7.4): a small silver object and a larger aluminium object can share $\tau$.

*Ring worked example (computed, illustrative geometry):* Cu ring radius 10 mm, wire radius 1 mm: $L\approx\mu_0 r[\ln(8r/a)-2]=1.257\times10^{-6}\cdot0.01\cdot(4.38-2)\approx30$ nH; $R=\rho\cdot2\pi r/(\pi a^2)=1.68\times10^{-8}\cdot0.0628/3.14\times10^{-6}\approx0.34$ mΩ (DC; skin effect raises it at frequency); $\tau=L/R\approx89\ \mu$s — the right order for a ring/coin-class target, showing the model is quantitatively sane, not just qualitative.

### 2.2 Sphere — the exact solution (Wait & Spies)

For a homogeneous sphere radius $R$, $\sigma$, $\mu_r$, in a uniform primary field, Wait & Spies (1969) give the induced dipole moment as a convolution $\mathbf m(t)=\frac{4\pi}{3}R^3\,\chi(t)\otimes\mathbf h_0(t)$, with $\chi(t)$ an infinite sum of exponentials with eigenvalues $\xi_n$ from $\tan\xi_n=(\mu_r-1)\xi_n/(\mu_r-1+\xi_n^2)$ and scale $\beta^2=\mu_0\sigma R^2$ (full formulae: EM GeoSci / UBC GIF, https://1-dot-emgeosci.appspot.com/content/maxwell4_tdem/inductive_sources/sphere/general_formulation.html , index). Points that matter:

- A real target is **multi-pole**: infinitely many exponentials; the single-RL model keeps the slowest dominant mode. Early-time / high-frequency behaviour is the sum of fast modes (surface response $\propto\sqrt t$ onset), late-time is the dominant pole. PI curves are therefore *not* pure exponentials at early time (§6).
- Non-ferrous sphere ($\mu_r=1$): purely eddy response, phase negative in Svatoš's convention, $\to-90^\circ$ at high $f$. Ferrous sphere: positive phase contribution at low $f$ (permeability) crossing to eddy-dominated at high $f$; Svatoš: "only ferromagnetic objects have a positive phase response but if [frequency] is going to infinity the phase goes to $-90^\circ$ for both" — hence ferrous/non-ferrous separation *requires* low-frequency or multi-frequency information (index, Academia figure text of Svatoš et al.).
- Dipole approximation validity: target $\ll$ coil distance (Wait/Hill: sphere radius $\lesssim0.2$–$0.3\times$ depth before surface-field perturbations / higher multipoles matter — Hill & Wait 1973, https://stacks.cdc.gov/view/cdc/8812 ). Shallow, large, or close targets break dipole ID — a *fundamental* reason IDs degrade shallow-and-loud as well as deep, rarely stated.

### 2.3 Thin disks / coins

No elementary closed form; treated in the literature by the sphere solution's structure, by numerical (FEM/BEM) models, and experimentally in Svatoš-style swept measurements. Robust qualitative results (derivable from §2.1 + skin depth): face-on (field $\perp$ disk) maximises loop area → largest $\beta$ and largest effective $\tau$; edge-on collapses the principal eddy loop → $\tau$ and amplitude fall by an order-like factor and the response is dominated by smaller loops (thickness modes). A coin is therefore *two different targets* depending on orientation — polarizability eigenvalues $L_1\gg L_2\approx L_3$ (§8.1) — and a single-coil, single-axis detector samples only one projection $ \hat{\mathbf h}^T\mathbf L\,\hat{\mathbf h}$, which is why tilted coins ID as foil/iron on single-frequency machines. This is geometry, not a firmware bug.

### 2.4 Ferrous targets

Three superposed physics: (1) **permeability**: $\mu_r\gg1$ concentrates flux, RX signal with sign *opposite* to a non-ferrous eddy signal in the reactive channel (Candy: iron produces positive X where non-ferrous eddy X is negative — sign per Minelab convention, manuals.plus source above; circuit3d: "Iron raises the coil's inductance; copper, silver and gold lower it"). (2) **Eddy currents in a high-$\mu$, moderate-$\sigma$ skin** (§1.3) — lossy, fast. (3) **Non-linearity**: B–H saturation and hysteresis make $\mu$ a function of $H$ and history — the target is *not* LTI: it generates harmonics of a CW TX and its PI response depends on TX pulse amplitude/duration. Bottle caps and nails exploit all three plus shape anisotropy (a nail along vs across the field differs as much as two metals). **Magnetic viscosity / superparamagnetism in the target itself** (rust, magnetite inclusions) adds a slow $t^{-1}$-like tail indistinguishable in form from soil (§3) — one reason "iron unmasking" has no clean solution. Any model or ML system assuming LTI ferrous behaviour is wrong in a way that matters; almost all hobby literature assumes it anyway (§11).

### 2.5 Multi-frequency spectral signature and its (approximate) invariance

Because $G(\omega)=\beta\cdot H(\omega;\tau,\mu,\text{shape})$, the *ratio* $G(\omega_1)/G(\omega_2)$ and the *phase* $\angle G$ cancel $\beta$ — distance, and (for a fixed orientation/shape) size-through-coupling, drop out. That is the entire basis of target ID: **ID is an estimate of the spectral shape, not the amplitude.** It is *mostly* independent of distance/size because both enter only through the real scalar $\beta$.

What breaks the invariance (each is a §7 degeneracy):
1. **Orientation**: changes which eigenvalues of $\mathbf L$ are sampled *and* their effective $\tau$'s — spectral shape itself changes (§2.3).
2. **Shape / multi-mode targets**: chains, rings-with-gaps, folded foil, coins-on-edge superpose poles; the spectrum is a sum, not a pole.
3. **Ferrous non-linearity**: spectrum depends on drive level.
4. **Ground coupling**: at depth, measured spectrum = target spectrum + ground vector that does *not* scale with $\beta$; as $\beta\to$ small, ID $\to$ ground ID. ID degradation with depth is thus *additive-vector*, predictable, and (§7) quantifiable — not mysterious "ID shift".
5. **Nearby targets**: dipoles add vectorially per frequency; composite spectrum belongs to no library target ("masking").

### 2.6 Key academic models — who contributes what

| Model / author | Contribution |
|---|---|
| **Wait (1951–; Wait & Spies 1969)** | Exact sphere in uniform field / half-space; dipole-moment + polarizability formalism; the eigenmode sum that PI and VLF both sample. Foundation of EM geophysics treatment. |
| **Das (2004, 2006)** | Systematic detector-specific framework: sphere/target in a *dispersive soil half-space*, frequency and time domain; showed soil can exceed target signal even for weakly magnetic soil (§3). Das, IEEE Trans. Geosci. Remote Sens. 44 (2006) 1444–1452. |
| **Hansen & Baum / Baum SEM (1971–)** | Singularity Expansion Method: late-time scattered response = sum over **complex natural resonances** $s_\alpha$ (poles), which are (in free space) *aspect-independent* and set by shape/material — a minimal target fingerprint. For low-frequency magnetic (MSI) case the poles lie on the negative real axis, i.e. they *are* the decay rates $1/\tau_n$ of §2.2. Sources: Baum, *Identification of Hidden Mines*, URSI 2008, https://ursi.org/proceedings/procGA08/papers/BPS3p2.pdf ; Hanson & Baum, Interaction Note 520 (1996), https://archive.org/download/DTIC_ADA345494/DTIC_ADA345494.pdf ; Wang & Shuley, PIER 27 (2000) 1–18 on SEM aspect-independence and soil perturbation of poles. Caveat Baum himself notes: buried-target poles are perturbed by soil/interface — invariance is approximate in ground, exact only in free space. |
| **Grant & West / Ward / McNeill (geophysics)** | Half-space, low-induction-number and layered-earth EMI theory behind Geonics instruments (§3.4). |
| **Pasion, Billings, Oldenburg et al.** | Dipole **polarizability-tensor inversion** as practical classification: invert multi-static data for $\mathbf L(t)$ or $\mathbf L(\omega)$, classify against libraries (§8.1). |

---

## 3. Soil and Ground Theory

### 3.1 Mineralised soil as complex, dispersive susceptibility

Soil magnetic minerals are overwhelmingly magnetite ($\mathrm{Fe_3O_4}$) and maghemite ($\gamma$-$\mathrm{Fe_2O_3}$), as single-domain / superparamagnetic grains formed by weathering and fire. Model (Néel 1949; Mullins & Tite 1973; Geonics TN-36, McNeill 2013, https://www.geomatrix.co.uk/cms/resources/downloads/tn-36-mag-sus-of-soils-is-complex.pdf ): each grain volume $V$ has relaxation time $\tau=\tau_0\exp(KV/k_BT)$ ($K$ = anisotropy constant); a natural soil has an approximately **log-uniform distribution** of $\tau$ between $\tau_1$ and $\tau_2$ spanning many decades. Summing Debye relaxations over that distribution gives (Das 2006 form, as reproduced in Clark, COMSOL, http://www.comsol.fr/paper/download/194285/clark_abstract.pdf ):

$$\chi(\omega)=\chi_{dc}\left[1-\frac{1}{\ln(\tau_2/\tau_1)}\ln\!\left(\frac{1+j\omega\tau_2}{1+j\omega\tau_1}\right)\right]$$

Consequences (derivation from the log model): over the band $\tau_2^{-1}\ll\omega\ll\tau_1^{-1}$, $\chi'(\omega)$ falls *linearly with $\ln\omega$* and $\chi''\approx$ *constant* $=\frac{\pi}{2}\chi_{dc}/\ln(\tau_2/\tau_1)$-order — a constant-phase, constant-loss ground. Empirically: 43 soil samples (US, Puerto Rico, Iraq, Afghanistan) measured broadband were "consistent with the log model … if one accounts for the noise floor", with metrics for activity and dispersion published — Billings et al., J. Appl. Geophys. (2013), abstract https://www.sciencedirect.com/science/article/abs/pii/S0926985113000141 . Kaho'olawe (Hawaii) volcanic soils were fit with a Cole–Cole model and showed the same physics in the field with EM61-MK2 data (SEG 2008, https://onepetro.org/SEGAM/proceedings-abstract/SEG08/All-SEG08/SEG-2008-1248/94744 ).

*Worked numbers (illustrative, from the model):* take $\chi_{dc}=0.01$ SI (a "hot" soil; quiet soils $10^{-4}$–$10^{-3}$), $\ln(\tau_2/\tau_1)=\ln(10^6)=13.8$. Then $\chi''\approx \chi_{dc}\cdot(\pi/2)/13.8 \approx 0.0011$, and $\chi'$ drops by $\chi_{dc}/\ln(\tau_2/\tau_1)\cdot\ln10 \approx 0.0017$ per decade of frequency. Small numbers — multiplied by the *entire soil volume the coil couples to* (§3.3).

### 3.2 Time domain: viscous remanent magnetisation (VRM)

Fourier dual of the log model: after a step/pulse, magnetisation decays as

$$M(t)\ \propto\ 1/t\qquad\text{(viscous soil)}$$

vs $t^{-5/2}$ for a non-magnetic conductive half-space, and $e^{-t/\tau}$ for a metal target's dominant pole. Source: Cross & Das, Geophysical Prospecting (2012), "viscous magnetic soil decays with $t^{-1}$ … compared with $t^{-5/2}$ … for a non-magnetic soil having finite, frequency-independent electrical conductivity", http://www.terrascan.ca/GP-tdem.pdf ; Kaho'olawe summary: "time-domain response of VRM soil will exhibit a $t^{-1}$ decay … strong enough to mask UXO responses" (SEG source above). **This power-law vs exponential distinction is the only first-principles PI ground/target separator (§6.4)** — and it degrades exactly where it is needed, because at late time $1/t$ decays *slower* than any exponential, so soil wins late; at early time TX recovery/ringing wins. The usable window is the middle.

### 3.3 Ground as a vector in I/Q; why it dwarfs targets

In I/Q (R/X) space the ground is a *vector* $\mathbf G(\omega)=G_X+jG_R$ (per frequency), the target a vector $\mathbf T=\beta H(\omega)$, measurement $\mathbf T+\mathbf G+\mathbf n$. Non-dispersive susceptibility gives $\mathbf G$ almost purely reactive (X); viscosity adds a fixed-ratio R component; conductive/salt ground adds a quadrature (conductivity) component growing $\propto\omega$ in the low-induction-number regime (§3.4). Ground balance (§5.3) is estimating $\angle\mathbf G$ and projecting it away.

*Magnitude (derivation + sourced anchor):* coil couples to a soil hemisphere of radius $\sim a$ (coil radius): volume $\sim\frac23\pi a^3$; for $a=0.14$ m, $\approx5.7\times10^{-3}\ \mathrm{m^3}$ at $\chi\sim10^{-3}$–$10^{-2}$ gives an effective magnetic moment comparable to a *solid magnetite-equivalent* volume of $6$–$60\ \mathrm{cm^3}$ spread at zero depth — vs a 5 g coin at 25 cm taxed by $1/r^6$. Das's time-domain computation/experiment: "Soil signal is found to exceed target signal (due to an aluminium sphere of radius 0.0127 m) in many cases, even for the weakly magnetic Cambodian laterite" (Das, DTIC AD1003957, http://ia802801.us.archive.org/33/items/DTIC_AD1003957/DTIC_AD1003957_djvu.txt ). Candy: deep target signals "millions of times weaker than the transmit signal" (above).

> **On the mission's "60–80+ dB above a deep target":** I found **no source stating that figure as a general constant** (§11). It is *plausible* for hot soil / deep small target (soil/target amplitude ratio $10^3$–$10^4$ = 60–80 dB) and *wrong* as a universal: on quiet sand over a shallow coin the ratio can be <20 dB. Treat 60–80 dB as a scenario, not a law. What is sourced: soil can exceed target (Das), and TX/RX-target dynamic range can reach ~120 dB (Candy).

### 3.4 Conductive ground, salt water, Geonics-type models

Geophysics EMI (Geonics EM31/EM38/EM61) works in McNeill's **low-induction-number** approximation: induction number $B = s/\delta$ ($s$ = coil spacing) $\ll1$ → quadrature response $\propto\sigma$ linearly, in-phase response $\propto\chi$; instruments read apparent conductivity directly in mS/m. TN-30 (McNeill 1996, https://www.geomatrix.co.uk/cms/resources/downloads/why-doesnt-geonics-limited-build-a-multi-frequency-em31-or-em38.pdf ) explains why Geonics stayed single-frequency: resolving layering needs $f$ up to ~MHz so $\delta\lesssim s$ — outside the approximation. Detector coils have $s\sim0.2$ m and (§1.3) soil $\delta\sim$ tens of metres, so hobby detectors are *deep* in the low-induction-number regime for the *conductive* response: salt signal $\propto\sigma\omega$ (per unit geometry), susceptibility signal $\approx$ frequency-flat in X with the log-model R tail. That different $\omega$-scaling — salt $\propto\omega$, ironstone $\approx$ const in X, target $H(\omega;\tau)$ curved — is exactly what multi-frequency ground cancellation exploits (§5.5): three unknown-ish ground/target scalings need $\ge$2–3 frequencies to separate, and the separation is ill-conditioned when scalings nearly align (§7).

Salt water specifically: $\sigma\approx4$ S/m in a half-space *touching* the coil is an enormous quadrature load compared with soil $\sigma\sim0.01$–0.1 S/m — 40–400× the conductive ground vector — which is why single-frequency VLF cannot ground-balance mineral *and* salt simultaneously (two different ground vectors, one balance knob = one projection) and why BBS/FBS/Multi-IQ marketing and Candy's US4942360 both centre on cancelling a *second* ground component (§5.5, §13).

---

## 4. Coil Theory

### 4.1 Inductance, mutual inductance, induction balance

Single-layer air coil: $L\approx\mu_0N^2A/\ell_{eff}$ (geometry factor order unity–log); typical hobby RX/TX $L\sim$ 100 µH–few mH, $N\sim$20–100 (typical ranges — *illustrative*, designs vary; ITMD Ch.5–6 treats design values). Mutual inductance $M=k\sqrt{L_1L_2}$, $k\le1$. **Induction balance (IB):** RX winding geometry (DD overlap, concentric bucking coil, figure-8) is arranged so net TX flux through RX is zero: $\Phi_{RX}=\sum_i \pm M_i I_{TX}=0$. The *residual* — from winding tolerances, housing, cable, temperature drift, nearby ground filling one lobe more than the other — is the detector's zero offset, typically nulled electronically as well. Every target/ground signal is a *perturbation of this null*; null stability (mechanical/thermal) therefore sets a noise floor no DSP can remove after the fact, because drift of the null is indistinguishable from a slow target/ground change except by the motion filter (§5.4). No sourced universal residual figure (e.g. "null to 1 part in $10^5$") was found — §11.

### 4.2 Geometries, mathematically

Field of a coil = superposition of its loops (§1.2). The detector's spatial response to a dipole target at $\mathbf r$ is, by reciprocity, $\propto \mathbf B_{TX}(\mathbf r)\cdot\mathbf L\cdot\mathbf B_{RX}(\mathbf r)$ (field of TX per unit current dotted through target tensor with field of RX per unit current) — the *product* pattern.

- **Mono (PI, same coil TX+RX):** response $\propto B^2\propto (a^2+z^2)^{-3}$ on axis (Candy form, §1.2); broad, deepest per diameter, maximum ground volume.
- **Concentric (coplanar TX outer, RX inner + bucking):** near-cylindrical product pattern, symmetric pinpoint, good null; ground volume large.
- **DD (two D-shaped windings overlapping in a strip):** TX and RX patterns cross only in the overlap blade; product pattern is a narrow blade along the overlap — *less ground volume integrated* (the real DD advantage: smaller $\mathbf G$, not more $\mathbf T$), better in trash (narrower footprint along one axis), worse pinpoint (blade, not spot), and asymmetric coupling to tilted targets.
- **Figure-8 / differential RX:** gradiometric — rejects uniform fields (power-line EMI, distant ground) by subtraction, also rejects deep targets whose field is locally uniform-ish. Same trade as all gradiometers.

### 4.3 Q, resonance, parasitic capacitance, self-resonance

$Q=\omega L/R_{coil}$ (unloaded). VLF TX coils are often resonated with a capacitor ($f_0=1/(2\pi\sqrt{LC})$) to recycle reactive power and cut TX drive current; RX coils may be resonated to boost voltage at $f_0$ by $\sim Q$ at the cost of bandwidth and phase sensitivity to drift — multi-frequency RX generally avoids sharp resonance (it would privilege one frequency). Winding + cable capacitance $C_p$ (tens–hundreds pF, *illustrative*) sets **self-resonant frequency** $f_{SRF}=1/(2\pi\sqrt{LC_p})$; PI coils must have $f_{SRF}$ well above the decay bandwidth or the "target decay" you measure is the coil's own ringing/damping. PI damping: coil + damping resistor $R_d$ decay with $\tau_{coil}=L/(R_{coil}+R_d)$; critical damping is chosen to kill the coil's own transient fastest without wasting TX energy — US8749240 states the coil response time constant as $\tau=L/R_s$ with $R_s$ total series parasitic resistance (https://patents.justia.com/patent/8749240 ). *Worked example (computed):* $L=300\ \mu$H, $R_s=10\ \Omega$ → $\tau_{coil}=30\ \mu$s — i.e. the coil itself occupies the same time window as a foil/small-gold target ($\tau\sim10\ \mu$s); early sampling is a fight against your own coil, which is why low-$C_p$, low-$L$ "fast" coils and active damping exist.

### 4.4 Faraday shielding

A slotted conductive shield (graphite paint / foil with a gap so it is not itself a closed eddy loop) around the windings terminates *electric* fields (capacitive coupling to ground, hand, wet grass — a large false-signal source) while passing magnetic fields. A closed shield would be a shorted turn: it would eat the TX field and appear as a target. The gap is not a manufacturing detail; it is the physics.

### 4.5 Noise budget — Johnson noise, preamp, dynamic range

Coil resistance $R$ generates Johnson–Nyquist noise $S_v=4k_BTR\ \mathrm{V^2/Hz}$, $V_{rms}=\sqrt{4k_BTRB}$ (source: https://rftools.io/blog/johnson-noise-explained/ ; also sensor-engineering notes https://mbolding.github.io/neuroengineering/sensor_engineering_arrays.html ).

*Worked example (computed):* RX coil $R=10\ \Omega$, $T=300$ K: $e_n=\sqrt{4\cdot1.381\times10^{-23}\cdot300\cdot10}=0.41\ \mathrm{nV/\sqrt{Hz}}$. In a post-demodulation noise bandwidth $B=10$ Hz (motion detector, §5.4): $V_n=0.41\sqrt{10}\approx1.3$ nV rms at the coil. A good preamp adds $e_n\sim1$–$3\ \mathrm{nV/\sqrt{Hz}}$ and current noise $i_n$ flowing in the (inductive, possibly resonantly-boosted) source impedance; total input-referred $e_{tot}=\sqrt{4kTR+e_{n,amp}^2+(i_n|Z_s|)^2}$. **Conclusion the numbers force:** at 10 Hz bandwidth the *electronics* noise floor is ~nV — real detectors are almost never Johnson-noise limited in the field; they are **ground-fluctuation limited** (coil motion through inhomogeneous $\mathbf G$) and **EMI limited** (power-line, other detectors, lightning sferics). Johnson noise binds only in shielded/lab conditions, in very wideband PI early-time sampling ($B\sim$100 kHz → coil noise $0.41\sqrt{10^5}\approx130$ nV), and as the *fundamental* floor in §7/§9. Noise figure $F=(SNR_{in}/SNR_{out})$, $NF=10\log_{10}F$, is defined against a source impedance — quoting a detector "noise figure" without stating coil $L,R$ and frequency is meaningless (§11: no vendor publishes a complete RX noise budget; could not verify any).

TX side: dynamic range. TX coil voltage ~volts–tens of volts; deep target ~nV–µV at RX (§1.2, Candy "millions of times weaker"). IB null + preamp gain staging + ADC must span the *residual + ground* (not TX directly, thanks to the null), still routinely >100 dB instantaneous — the honest reason high-end machines moved to direct sampling / high-resolution ADCs and why front-end overload recovery (not sensitivity) often decides performance near iron.

### 4.6 Coil size trade (derivation)

On-axis mono signal from a dipole target at depth $z$: $S\propto a^4/(a^2+z^2)^3 \times m_t$ with $m_t\propto B_{TX}\propto a^2/(a^2+z^2)^{3/2}$ already included in Candy's $(a^2+z^2)^{-3}$ form for fixed TX moment scaling — in practice, for fixed TX current/turns: larger $a$ → field decays slower with $z$ (depth ↑ for large targets whose $m_t$ grows with illuminating volume), but (i) field at a *small shallow* target is spread over area $\propto a^2$ (flux density ↓, small-target sensitivity ↓), (ii) ground volume $\propto a^3$ (§3.3, ground noise ↑), (iii) spatial resolution / trash separation ↓ as footprint $\propto a$, (iv) $L$, $C_p$, weight ↑. Optimum $a\approx z_{target}$ order-of-magnitude — the sourced anchor is again Candy's $(a^2+z^2)^{-3}$ curve for the 11″ mono; the popular rule "coil diameter ≈ depth" is a corollary, not a law.

---

## 5. VLF Signal Processing Math

### 5.1 Phasors and synchronous (lock-in) demodulation — derivation

RX signal at TX frequency: $v(t)=A\cos(\omega t+\phi)+n(t)$. Multiply by in-phase and quadrature references and low-pass (integrate over $N$ cycles):

$$I=\frac{2}{T}\int_0^T v(t)\cos\omega t\,dt = A\cos\phi,\qquad Q=\frac{2}{T}\int_0^T v(t)\sin\omega t\,dt = -A\sin\phi\ \text{(sign per convention)}$$

All components not synchronous with the reference (noise, other frequencies, harmonics if reference is sinusoidal) average toward zero as $1/\sqrt{N}$ for white noise — **lock-in = matched filter for a known-frequency sinusoid** (§7.1), processing gain $10\log_{10}N_{cycles}$-equivalent. Then $A=\sqrt{I^2+Q^2}$, $\phi=\operatorname{atan2}(Q,I)$. Minelab's R/X is the same pair rotated: X = component in-phase with TX *field shape*, R = the loss/history component (Candy, §1 source). US7432715 (Minelab DSP CW detector, https://patents.google.com/patent/US7432715B2/en ) describes the conventional architecture it digitises: nulled search head, TX as reference for synchronous demodulators, demodulated signals low-pass filtered, ground phase tracked — and notes analogue multi-frequency needed a full demodulator chain *per frequency*, the cost DSP removes.

### 5.2 Phase discrimination

Plot targets in the $(X,R)$ plane: each material/$\tau$ is a *ray* from the origin at angle $\theta(\omega\tau)$ (§2.1); amplitude along the ray is $\beta$ (depth/size). Discrimination = angular gates: accept angles in a window, reject ("notch") others. Ferrous rays sit on the opposite-sign X side (§2.4). Because angle is $\beta$-invariant, a nail and a coin differ in angle at all depths *until* noise/ground vector addition rotates the *sum* vector (§2.5.4) — discrimination failure at depth is vector addition, computable in advance from $\mathbf G$ and noise.

### 5.3 Ground balance as rotation/subtraction

Estimate ground angle $\theta_G$ (pump coil over clean ground = measure $\mathbf G$; or track it slowly, §8). Rotate coordinates by $-\theta_G$: $ \begin{pmatrix}I'\\Q'\end{pmatrix}=R(-\theta_G)\begin{pmatrix}I\\Q\end{pmatrix}$; the ground now lies on one axis; high-pass / blank that axis (or subtract $\hat{\mathbf G}$). Residual ground error for angle error $\Delta\theta$ is $|\mathbf G|\sin\Delta\theta\approx|\mathbf G|\Delta\theta$: with $|\mathbf G|/|\mathbf T|=10^3$ (60 dB scenario) you need $\Delta\theta<10^{-3}$ rad ($0.06^\circ$) to push ground residual below the target — **this one line explains ground-balance sensitivity, why tracking balance exists, and why "balance it once" fails in variable ground.** No vendor publishes achieved $\Delta\theta$ (§11).

### 5.4 Motion vs non-motion; recovery speed

A swung coil converts a point target's spatial response into a time pulse of width $\approx$ footprint/swing-speed ($\sim$0.2–0.5 s). *Motion* detectors high-pass the demodulated I/Q (cutoff ~1–5 Hz, *illustrative typical*) to reject DC ground offset and slow ground variation — at the cost of rejecting stationary targets and distorting phase during the filter transient. *Non-motion* (pinpoint) removes the high-pass, keeps DC, and drifts. **Recovery speed** is the step-response settling of the whole chain (demod LPF + motion HPF + audio gating): modelled as cascaded filters with group delay $\tau_g=-d\phi/d\omega$; faster recovery ( wider bandwidth) ⇔ more noise admitted ($V_n\propto\sqrt B$) and less ground rejection. "Reactivity" settings on XP/Minelab machines are, in these terms, user control of filter bandwidth/settling — no vendor publishes the actual filter coefficients (§11, §13).

### 5.5 Multi-frequency fusion — the actual mathematics in the patents

The disclosed core (Candy US4942360, 1990, https://patents.justia.com/patent/4942360 ): transmit $\ge2$ (preferably 3) frequencies <100 kHz; demodulate R and X at each; **form linear combinations of the components across frequencies such that a background whose R/X ratio is frequency-independent cancels.** Ironstone: subtract reactive components across frequencies → ironstone "substantially reduced … effectively nulled". Salt (resistive, different scaling) needs a different combination — with 3 frequencies you can null *two* ground scalings and keep a target channel. In modern notation: measurements $\mathbf y = \mathbf G\mathbf a + \mathbf T\mathbf b + \mathbf n$ with known-ish ground spectral signatures as columns of $\mathbf G$; the detector projects $\mathbf y$ onto the orthogonal complement of the ground subspace, $\mathbf y_\perp=(I-P_G)\mathbf y$. **Every such projection has a null space**: any target whose spectrum lies in the ground subspace is also nulled — Candy's later PI version states this blind-$\tau$ explicitly (§6.4). White's version (Shoemaker US5642050, 1997, PDF https://patentimages.storage.googleapis.com/ce/55/1c/7a14a355b316ce/US5642050.pdf ): evaluate target against a *target model* after subtracting a ground component estimated at 2+ frequencies; Rowan US6879161 extends White's multi-frequency interrogation/discrimination. XP's FMF (Deus II, patent cited by retailers as US7940049B2 — *retailer citation only, not verified against the patent text in this research*, §11) and Garrett's Multi-Flex are marketed as simultaneous multi-frequency; **no mathematical disclosure for XP FMF or Garrett weighting was found in this research** beyond "simultaneous" marketing and program descriptions (e.g. Deus II programs described as "frequency addition" vs "conductive soil subtraction" — retailer/manual text, § Sources). Minelab Multi-IQ: Minelab's own blog says only "simultaneous … more than one frequency transmitted, received AND processed concurrently", a "different group of fundamental frequencies" than BBS/FBS, and faster filtering (https://usa.minelab.com/blog/article/equinox-technologies-part-1 ).

**What patents disclose vs withhold (pattern across all families read):** disclosed — architecture, the cancellation/projection idea, demodulator structure, that coefficients are chosen to null a named ground type. Withheld — the actual coefficient values/weightings vs frequency, how ground signature is estimated and adapted, classifier/ID mapping tables, filter coefficients, noise handling. The DetectorProspector discussion of BBS makes the same point from outside: the expired BBS patent did not enable third-party BBS machines because "the patent does not reveal the exact processing methodology" (forum, low authority — flagged as opinion, https://www.detectorprospector.com/topic/6031-equinox-ground-balance/page/2/?tab=comments ). The widely repeated "FBS transmits 28 frequencies 1.5–100 kHz" is a *marketing* statement quoted on forums from Minelab material; a forum poster notes a patent-era reading of "three" processed frequencies and triangle-wave TX at 3.125/25 kHz fundamentals for BBS (Geotech forum, https://www.geotech1.com/forums/forum/technology/tech-forum/11140-multi-frequency ) — **the count of *processed* frequencies in any shipping Minelab machine is NOT-FOUND / not verified (§11)**. A rectangular/triangle TX indeed *contains* many harmonics; counting harmonics as "frequencies transmitted" is true and vacuous at once.

### 5.6 Target ID mapping and depth degradation

Commercial ID = quantised angle (§5.2) at one frequency, or a fused angle/spectral estimate across frequencies, mapped to a number (e.g. 0–99) by a vendor table calibrated on air tests of standard targets flat under the coil. Degradation with depth follows §5.3/§2.5: measured angle $\hat\theta=\angle(\mathbf T+\mathbf G_{resid}+\mathbf n)$; angular error $\approx |\mathbf G_{resid}+\mathbf n|/|\mathbf T|$ rad for small errors. *Worked example (computed):* target SNR-vector ratio $|\mathbf T|/|\mathbf n_{eff}|=10$ (20 dB) → $\sigma_\theta\approx0.1$ rad $\approx5.7^\circ$ — several ID bins on machines with ~2–3°/bin at mid-scale. At ratio 3 → $19^\circ$: ID is decoration. This is why honest ID depth is roughly half of detection depth, derivable rather than anecdotal.

---

## 6. Pulse Induction Math

### 6.1 TX pulse, flyback, damping

Drive coil with current ramp $I(t)=I_0(1-e^{-t/\tau_{on}})$, $\tau_{on}=L/R_{drive}$ (US8749240 gives this exponential form and $\tau=L/R_s$). Switch off: the inductor insists current continues; voltage flies back to $V\approx I_0 R_d$ (clamped, e.g. by MOSFET avalanche/Zener in Candy US5576624: coil "critically damped and the back EMF … clamped"), current decays $\approx e^{-t/\tau_{coil}}$ (§4.3). Stored energy $\frac12LI_0^2$ per pulse × pulse rate = TX power budget. *Worked example:* $L=300\ \mu$H, $I_0=3$ A → 1.35 mJ/pulse; at 1 kHz repetition → 1.35 W in the coil/damper alone — the battery/heat wall behind "more power = more depth" (§9).

### 6.2 Target decay

After TX field collapse, target eddy currents decay freely: dominant mode $V_{RX}(t)\propto e^{-t/\tau}$ (multi-mode sum at early time, §2.2; SEM: poles on negative real axis, §2.6). Same $\tau$ as VLF: $H(\omega)$ and $e^{-t/\tau}$ are Laplace pairs — **VLF phase and PI decay are the same measurement** in different bases; neither contains information the other lacks *for an ideal single-pole LTI target in white noise*. Real differences are practical: PI's excitation is broadband/high-peak-field (ferrous non-linearity differs), PI has no TX on during RX (no null/dynamic-range problem, §4.5), PI sampling can be placed to dodge ground power laws.

### 6.3 Sampling windows as estimators

A gated integrator over $[t_1,t_2]$ measures $S=\int_{t_1}^{t_2}V_0e^{-t/\tau}dt = V_0\tau(e^{-t_1/\tau}-e^{-t_2/\tau})$. Ratios of two windows cancel $V_0$ (and $\beta$) → estimate $\tau$: e.g. for narrow windows at $t_a,t_b$, $\hat\tau=(t_b-t_a)/\ln(S_a/S_b)$ (log-slope). Error propagation (derivation): $\sigma_\tau/\tau \approx (\tau/(t_b-t_a))\cdot\sqrt{(\sigma_a/S_a)^2+(\sigma_b/S_b)^2}$ — late windows have exponentially falling $S$ but linearly growing leverage; optimal window placement is a Fisher-information calculation (§7.3), not a tradition. Multi-window / full-curve fitting strictly dominates two-window ratios in information terms; two-window is a computational poverty choice that made sense in 1990s analogue PI.

### 6.4 Ground subtraction; power-law vs exponential discrimination

Viscous ground: $V_G(t)\propto t^{-1}$ (§3.2). Target: $e^{-t/\tau}$. A linear combination $S_{late}-k\,S_{early}$ with $k$ chosen from ground-only measurement cancels ground at one ratio — Candy's ground-balanced PI (US5576624, https://patents.justia.com/patent/5576624 ; and bipolar/SNR follow-on application https://patents.justia.com/patent/20020050822 ) states the general form with unusual honesty: choose coefficients so magnetic-soil response cancels; that combination *also* cancels targets of one particular $\tau$; therefore use **at least two different linear combinations** with different blind $\tau$'s so all targets are visible in some channel. Earle US7649356 (White's→Garrett, https://patents.google.com/patent/US7649356B2/en ) covers PI sampling/ground-response handling in the TDI lineage; US8749240 (2014) combines constant-current TX, proportional pulses and **dual sampling + subtractive ground compensation** to separate target adjustment from ground adjustment. White's TDI and Garrett Axiom *product* ground-balance timings: **no primary mathematical disclosure found** (§11) — Axiom/TDI behaviour is documented in manuals/reviews, not in a form that states window times/coefficients; do not cite forum timing numbers as fact.

### 6.5 Why classic PI cannot discriminate ferrous reliably

A single mono coil measures one scalar curve $V(t)$. Ferrous target = permeability response (sign/time-shape overlapping ground VRM) + eddy response (§2.4), non-linear in TX amplitude. Families of (ferrous size/shape/orientation) and (non-ferrous $\tau$, $\beta$) produce *the same scalar curve within noise* — the map from target parameters to one decay curve is many-to-one (§7.4). Classic PI "discrimination" tricks (decay shape, TX pulse-length variation — long pulse energises slow/ferrous modes more, tone breaks) add a second measurement dimension and help at the margins; they do not change the dimension count. Multi-period TX (e.g. US5537041, discriminating TD detector with multi-period rectangular pulses, cited in Sigrist patent survey) is the same idea: vary excitation, watch response change.

### 6.6 Advanced PI classification — AlgoForce as the public case

AlgoForce E1500 (2024, Australian): "Ultra-Fine PI", 1500 Hz fundamental TX, and a **conductive target ID 0–99 shown in pinpoint**, described in its manual (quoted at https://www.detectorprospector.com/topic/25187-algoforce-e1500-and-pi-discrimination/ ) as estimating size/conductivity, explicitly *not* ferrous/non-ferrous discrimination: "both ferrous and non-ferrous are conductive … Ferrous can read anywhere". Fluctuation of ID with small coil moves is offered as a shape/irregularity cue. This is exactly §6.3's $\hat\tau$-plus-amplitude estimate rebranded honestly. No AlgoForce patent mathematics was verified in this research (§11). Minelab SDC/GPX-class ground timings similarly: product literature, not disclosed math.

---

## 7. Estimation, Detection and Information Limits — the core

### 7.1 Matched filter and processing gain

For known signal $s(t)$ in white Gaussian noise, the Neyman–Pearson optimal detector correlates with $s$: output SNR $=E_s/N_0$; no filter does better (standard detection theory; radar formulation: matched filter from likelihood ratio, Neyman–Pearson maximises $P_D$ at fixed $P_{FA}$ — IEEE TechNavigator radar theory, https://technav.ieee.org/topic/radar-theory/ ; ISBM radar chapter, https://www.isbmlibrary.com/books/radar-engineering/chapter/statistical-detection-and-parameter-estimation ). Averaging $N$ independent repeats / correlating over $N$ samples: noise $\downarrow\sqrt N$, **processing gain $=10\log_{10}N$ dB**. *Worked example:* PI at 1 kHz pulse rate averaging 1 s ($N=1000$) gains 30 dB over single-pulse — and costs 1 s of latency / smears a swung target over ~1 m of swing. Chirp/PRBS (coded excitation + correlation) gain is the same $10\log_{10}(BT)$ time-bandwidth product; it buys SNR *without* peak power, at the cost of range/time sidelobes and complexity — and in quasi-statics there is no propagation delay to resolve, so coding gain is purely an averaging/EMI-avoidance device here, unlike radar. Lock-in (§5.1) is the CW matched filter; gated integration (§6.3) is (approximately) the PI one — approximately, because a boxcar gate is the matched filter for a *constant*, not for $e^{-t/\tau}$; the true matched filter weights by the expected decay shape, a small but real and *free* SNR gain most PI designs leave on the table (§9).

### 7.2 Detection theory: threshold, $P_{FA}$, $P_D$, ROC

Hypotheses $H_0$: noise/ground only; $H_1$: + target. For the phase-invariant statistic $U=|z|^2$ (whitened matched-filter output), $P_{FA}=P(U>\gamma|H_0)=e^{-\gamma}$ and $P_D$ follows the non-central $\chi^2$ law with non-centrality $2\rho$, $\rho$ = SNR (ISBM chapter, above). *Worked example (computed):* a detectorist sweeping 8 h at ~1 independent decision per 0.25 s makes $\sim115{,}000$ decisions; to average <1 false beep/hour need $P_{FA}\lesssim3\times10^{-5}$ per decision → $\gamma=\ln(1/P_{FA})\approx10.3$ → required $\rho$ for $P_D=0.9$ is of order $\gamma$+ a few dB, i.e. **operating SNR ≳ 13–15 dB at the decision point**, not 0 dB. Every "it beeps in an air test" demonstration at SNR 3 dB is operating at $P_{FA}$ that would be unusable in the field. ROC curves (the UXO literature's dig-list curves are exactly ROCs: fraction of UXO found vs fraction of clutter dug, §8) are the only honest performance statement; single-number "depth" is not.

### 7.3 Cramér–Rao bounds for phase and $\tau$ (derivations)

Fisher information for a parameter $\theta$ in Gaussian noise: $\mathcal I(\theta)=\frac{1}{\sigma^2}\sum(\partial s/\partial\theta)^2$ (per-sample form); $\mathrm{var}(\hat\theta)\ge1/\mathcal I$ for unbiased estimators (CRLB — standard, sources §7.1).

- **Phase** of a sinusoid, amplitude $A$, $N$ samples, noise $\sigma$ per sample: $\mathrm{var}(\hat\phi)\ge \dfrac{2\sigma^2}{A^2N}=\dfrac{1}{\rho}$ with $\rho=A^2N/(2\sigma^2)$ the total SNR. At $\rho=100$ (20 dB): $\sigma_\phi\ge0.1$ rad $=5.7^\circ$ — matching §5.6's vector argument (two routes, same number: good check).
- **$\tau$ from a decay** $V_0e^{-t/\tau}$ sampled in white noise: $\mathcal I(\tau)\propto (V_0^2/\sigma^2)\sum (t_i^2/\tau^4)e^{-2t_i/\tau}$ — information is concentrated near $t\approx\tau$ (the factor $t^2e^{-2t/\tau}$ peaks at $t=\tau$). Samples at $t\ll\tau$ or $t\gg\tau$ contribute almost nothing to $\hat\tau$. *Design consequence:* a PI whose earliest clean sample is at 50 µs **cannot** estimate $\tau=10\ \mu$s targets' $\tau$ (only their amplitude×$\tau$ product) — small-gold ID on PI is information-starved by construction, and VLF at 40 kHz ($\omega\tau=2.5$) is genuinely better placed for it. Conversely $\tau=500\ \mu$s relic/iron needs late, quiet windows most PIs truncate.

These are *bounds*: real estimators with unknown $V_0$, ground nuisance parameters and non-white noise do worse, by factors that grow as nuisance parameters are added (each ground coefficient you must estimate from the same data consumes Fisher information — the formal version of "ground balance costs depth").

### 7.4 Identifiability — what is separable, what is degenerate (ill-posedness)

Forward map: (depth $z$, size $\ell$, $\sigma$, $\mu$, orientation $\Omega$, shape) → data ($\beta H(\omega)$ at $K$ frequencies, or $V(t)$ at $K$ gates, × coil positions/orientations). Count and structure:

| Combination | Separable? | Why |
|---|---|---|
| $\beta$ (amplitude) vs spectral shape $H$ | Yes, exactly (ratio/phase) | §2.1 factorisation — *if* ground/noise removed |
| $\tau$ (one pole) | Yes, from ≥2 well-placed frequencies/gates | §7.3, information peaks at $\omega\tau\sim1$ / $t\sim\tau$ |
| $\sigma$ vs size $\ell$ separately | **No** (single target, dipole data) | only $\tau\sim\mu\sigma\ell^2$ (and $\beta\sim\ell^3$-ish × coupling) enter; $\beta$ mixes $\ell$ with $z$ |
| Depth $z$ vs size $\ell$ | **No** from a single coil position | amplitude $\propto \ell^3/z^6$-type product; a big deep thing = a small shallow thing. Broken only by *spatial* data: scanning maps the footprint width $\sim z$ (§8 imaging) or multi-coil baselines |
| $\mu$ (ferrous) vs $\sigma$ | Partially | low-$f$ / early-vs-late excitation separates permeability (instantaneous, reactive, sign +) from eddy (lagged); degenerate for rusty/composite targets |
| Orientation vs identity | **No** from single-axis coil | one projection of $\mathbf L$; a tilted coin's projection = a different target's face-on projection. Broken by multi-axis TX/RX (§8) |
| Two overlapping targets vs one odd target | Generally no at one position | dipole fields add; multi-position data + multi-dipole inversion (Song et al. 2011) partially breaks it |
| Target vs ground heterogeneity | Fundamentally entangled | a ground *edge* (soil change, hot rock = a localised $\chi$ anomaly) *is* a target-shaped datum; hot rocks are the degenerate case, not bad luck |

The inverse problem is ill-posed in Hadamard's sense: solutions are non-unique (table above) and unstable ($1/r^6$ means data noise $\to$ huge parameter swings for deep targets). Regularisation in commercial machines = the ID table, discrimination gates and ground assumptions — i.e. **priors, usually unstated**. Stating priors explicitly (Bayesian inversion with a target library, as in UXO work) is the single largest *algorithmic* headroom (§9).

---

## 8. Advanced / Adjacent Research

### 8.1 Polarizability tensor — the complete dipole descriptor

Generalising §2.1: induced moment $\mathbf m = \mathbf L(\omega\ \text{or}\ t)\,\mathbf H_0$ where $\mathbf L$ is a symmetric $3\times3$ tensor; diagonalise → principal polarizabilities $L_1\ge L_2\ge L_3$ along target axes. For a body of revolution (UXO, coin, ring) $L_2=L_3$; the *curves* $L_i(t)$ (or spectra $L_i(\omega)$) are intrinsic — independent of position/orientation once inverted from multi-static data. This is the descriptor classified in: Song et al., IEEE TGRS 49 (2011) 4007 (multi-object non-linear inversion, TEMTADS + MetalMapper data, https://gif.eos.ubc.ca/sites/default/files/LPSongetal_2011.pdf ); Beran et al., Geophysics 78 (2013) E41–E46 (practical classification; MetalMapper = 3 orthogonal TX + 7 RX cubes; other systems TEMTADS, OPTEMA, BUD, MPV; at Camp Beale standard EM61 classification dug 56% of non-UXO to find all UXO vs ~20% for advanced classification — https://www.academia.edu/26698074/practical_strategies_for_classification_of_unexploded_ordnance , index). ESTCP Pole Mountain (MR-201159): MetalMapper + SVM on polarizabilities and library matching vs EM61 PNN on amplitude/decay — Year 1: 984 anomalies (46 TOI), all TOI recovered at 650 digs (604/938 clutter dug) for EM61 processing; MetalMapper methods ranked better (report, https://sepub-prod-0001-124733793621-us-gov-west-1.s3.us-gov-west-1.amazonaws.com/s3fs-public/project_documents%2FMR-201159-DR.pdf ). **Transfer lesson for hobby/prospector machines:** the gain came from *measuring more projections* (multi-static geometry) + *inversion to intrinsic features* + *library/SVM classification* — none of which a single moving coil + angle gate can replicate, and all of which a multi-coil or scan-imaging hobby machine partially could (§9).

### 8.2 Instruments

MetalMapper, TEMTADS (towed array), MPV (man-portable vector, single-position multi-axis — the closest to a hobby form factor), BUD (Berkeley UXO discriminator, handheld), EM61/EM63 (Geonics, single-axis production standard), UltraTEM (marine). Cued mode (detect with a fast sensor, return and stare with a multi-axis sensor) is an admission of §7: classification needs dwell time and geometry diversity that a survey sweep cannot provide.

### 8.3 GPR + EMI fusion; ALIS

ALIS (Tohoku, Sato et al. 2012, http://pdfs.semanticscholar.org/2890/02c61584c0c98b183ab143e363c4af54.pdf ): hand-held EMI (10–50 kHz class) + GPR (1–3 GHz, SAR imaging via camera position tracking); Cambodia field use: eliminated >70% of metal fragments, >80 AP mines found, >137,000 m² cleared (to 2012). GPR sees the *plastic mine body / dielectric shape* EMI cannot; EMI sees metal GPR may miss; fusion breaks degeneracies (§7.4) that neither sensor breaks alone. Also Minehound, HSTAMIDS (dual-sensor military). Cost/weight/soil-moisture sensitivity (GPR dies in conductive wet clay — skin depth at GHz in wet soil is centimetres) explain non-transfer to hobby markets so far: a *commercial*, not fundamental, barrier at the low end (§9).

### 8.4 Arrays, imaging, cancellation, adaptive tracking

Scan imaging (using coil position tracking — IMU/camera/GPS — to form an image/map from many overlapping soundings) converts the depth/size degeneracy into a footprint-width measurement (§7.4) and enables multi-dipole inversion on hobby-class data; ALIS proves the tracking approach at hand-held scale. Active EMI cancellation (adaptive nulling of power-line / known interferers by reference-coil regression) is standard in geophysics EMI and MRI-style gradiometry; published detector-specific results are sparse (**could not verify a peer-reviewed hobby-detector EMI-cancellation result**, §11). Kalman/adaptive ground tracking: estimating $\mathbf G$ as a slowly-varying state with a Kalman filter is the natural formalisation of "tracking ground balance"; I found the *practice* described in manuals/forums but **no published filter formulation with gains/process-noise values for a commercial detector** (§11) — an open, publishable gap.

### 8.5 Machine learning on raw data

Published, with datasets: (i) the UXO statistical classifiers of §8.1 (SVM, probabilistic neural network, library matching on *inverted features* — large labelled ESTCP live-site datasets). (ii) A fully-convolutional-network approach classifying UXO *directly from multicomponent time-domain EMI data* (bypassing inversion), trained on synthetic data + measured noise, validated on UltraTEMA-4 Sequim Bay marine data: calibration grid 21 seeded objects all UXO detected; blind grid 35 objects (17 UXO) all UXO classified with false positives comparable to physics inversion (arXiv preprint, https://arxiv.org/html/2610.38177v1 — **preprint, and its bibliographic details as indexed looked anomalous (2026-dated); treat results as reported-but-unrefereed**, §11). (iii) Hobby-domain ML claims (phone apps, "AI detectors"): **no published dataset or peer-reviewed result found** (§11). Generalisable finding across (i)–(ii): ML on *intrinsic features* generalises across sites; ML on raw data works when training noise/clutter is measured at the deployment site — domain shift (new soil) is the failure mode, exactly as §3 predicts.

### 8.6 Software-defined / direct-sampling detectors

Direct RF sampling of the RX coil + full digital demodulation is the architecture US7432715 points toward and modern Minelab/XP/Garrett flagships embody in product terms; in the *open literature* I found Geotech/ITMD project designs and hobby SDR builds but **no peer-reviewed direct-sampling detector paper with measured noise/ID performance** (§11). The research value is real (raw I/Q access enables everything in §7–8) and the absence of published baselines is itself a finding.

---

## 9. Improvement Opportunity Map

Legend: **F** = fundamental (physics/information), **E** = engineering, **A** = algorithmic/data, **C** = commercial. "Headroom" is quantified only where a source or §7 derivation supports a number; otherwise stated as an experiment.

| Area | Fundamental limit (F) | Where practice sits (evidence) | Headroom / type | Experiment that tests it |
|---|---|---|---|---|
| Coil geometry | $1/r^6$; ground volume $\propto a^3$; single-axis = one projection of $\mathbf L$ (§7.4) | Single moving coil, 1 TX axis, 1–2 RX axes (all hobby); multi-axis only in UXO cued sensors (§8.1) | Multi-axis / multi-coil: breaks orientation degeneracy — **A/E**, potentially the largest classification gain available; depth gain small (F-capped) | 3-axis TX + 3-axis RX head on a position-tracked rig; invert $\mathbf L(t)$ for a coin/nail/ring library at 3 depths; compare ROC vs same electronics single-axis |
| TX waveform | Energy/pulse $\frac12LI_0^2$ × rate = battery/heat; ferrous response is drive-dependent | Sine (VLF), fixed pulses (PI), undisclosed weightings (MF) | Coded (chirp/PRBS) excitation: $10\log_{10}(BT)$ averaging gain at equal peak power — **E/A**; multi-pulse-length PI probes non-linearity — **A** | PRBS-PI prototype vs boxcar PI, same coil/power: measure $P_D$ at fixed $P_{FA}$ (§7.2 protocol) on buried standards |
| Front-end noise / dynamic range | Johnson $ \sqrt{4kTRB}$; CRLB (§7.3) | Field performance is ground/EMI-limited, not Johnson-limited (§4.5 derivation); no vendor publishes a noise budget (§11) | Modest depth: a few dB = ~10% depth (§1.2) — **E**; overload recovery near iron may matter more than noise — **E** | Publish a full noise budget; A/B test low-$e_n$ preamp + fast-recovery front end in iron trash, count masked-target recoveries |
| Ground modelling | Ground subspace projection always has a blind target (§5.5/§6.4); $|\mathbf G|\Delta\theta$ residual (§5.3) | 1–2 ground vectors nulled; $\Delta\theta$ achieved unpublished | Explicit dispersive (log-model, §3.1) ground state estimated continuously (Kalman) instead of a single angle: targets whose spectrum is *curved* vs ground's *log-straight* spectrum survive better — **A**, plausibly several dB of effective ground rejection in hot soil | Implement log-model ground estimator on recorded raw multi-freq data from 3 soil types; measure residual $\mathbf G$ vs single-angle balance |
| Classification | Identifiability table (§7.4) — some pairs *cannot* be separated by any algorithm from the same data | Angle gate + ID table (priors unstated); UXO field uses tensor + library + SVM (§8.1) | Bayesian/library classification with stated priors + uncertainty output ("ID 62 ± wide") instead of a point ID — **A**; no new physics needed | Reprocess recorded sweeps: does posterior-with-uncertainty beat point-ID on dig/no-dig ROC at fixed recovery? |
| Sensor fusion (IMU/GPS/multi-coil) | Footprint width $\sim z$ breaks depth/size degeneracy only with position data (§7.4) | ALIS proves tracked imaging hand-held (§8.3); hobby machines have IMUs (for displays) but no published imaging inversion | Scan-imaging + multi-dipole inversion on hobby data — **A/E**; GPR fusion proven but costly — **C/E** | Phone/IMU-tracked coil + open logger: build anomaly images, fit dipole depth, test depth error vs §7.3 bound |
| Compute-heavy methods | CRLB (§7.3); matched filter is optimal for known shape (§7.1) | Boxcar gates (PI), fixed filters (VLF); full-curve ML only in UXO research (§8.5) | True matched-filter / full-waveform fitting: small real SNR gain (boxcar→matched, ~1–3 dB class, *estimate from §7.1 — measure it*) + principled $\hat\tau$ — **A** | Offline: refit recorded PI decays with matched filter vs gates; report $\sigma_\tau$ vs CRLB |
| Raw-data access | — | Closed firmware/data on all flagships — **C** | An open raw-I/Q detector platform is the enabling step for every **A** item above; its absence is why §8.5(iii) is empty | Build/publish an open direct-sampling detector with a public buried-target dataset (the field's missing ImageNet) |

**Separation summary:** *Cannot be beaten (F):* $1/r^6$; Johnson noise at given $T,R,B$; CRLB at given SNR; projection blind spots for a *fixed* measurement set; the §7.4 degeneracies for a *fixed* sensor geometry. *Beaten with effort/money (E):* null stability, preamp/ADC dynamic range, coil $C_p$/damping, TX energy within battery limits, multi-axis hardware. *Beaten with models/data (A):* ground dispersion modelling, priors/libraries, matched filtering, imaging inversion, ML with site-matched training. *Vendors won't (C):* raw data, published coefficients/noise budgets, per-site tuning, GPR fusion at hobby price.

---

## 10. Learning Path

**Prerequisites in order:** (1) complex numbers & phasors, Euler's formula, atan2; (2) AC circuit theory — impedance, RL/RC transients, resonance, $Q$, transfer functions, Bode plots; (3) EM fields — Biot–Savart, Faraday, inductance/mutual inductance, skin effect (undergraduate EM, e.g. Griffiths *Introduction to Electrodynamics*, chs. 5, 7, 9-selected); (4) signals — Fourier/Laplace, convolution, sampling, FIR/IIR and group delay; (5) estimation/detection — Gaussian noise, likelihood ratio, Fisher information/CRLB (Kay, *Fundamentals of Statistical Signal Processing*, vols I–II, is the standard route); (6) inverse problems — regularisation (any geophysics inversion text; Oldenburg's group papers double as the applied course).

**Reading sequence (annotated):**
1. **Candy (Minelab), *Metal Detector Basics and Theory*** — R/X, depth law, ground; vendor-level, honest about omitting IP. Free PDF via manuals.plus link in Sources. *Level: accessible.*
2. **Moreland & Overton, *Inside the Metal Detector*** — the hobby-engineering canon: magnetics & induction, target responses, coils, IB/VLF/PI/multi-frequency designs with worked circuits. 2nd ed. 2015, 250 pp.; **3rd ed. Dec 2024, 634 pp., ISBN 9780985834234**, ~250% more material, chapters incl. Complex Responses, Coil Performance, Ground-Balanced PI, Advanced PI, Multifrequency (Geotech contents: https://www.geotech1.com/forums/articles/itmd/edition-2/contents-aa/407842-itmd2contentsarticle and 3rd-ed. thread https://www.geotech1.com/forums/forum/technology/technical-books-papers-and-literature/17078-inside-the-metal-detector-3rd-edition ). *Level: technician/engineer.* Geotech forums/patent archive = the open-source community's library.
3. **Svatoš et al. (2011)** — RL + sphere response, swept-frequency measurement. *First paper to read.*
4. **Wait & Spies sphere formulation** (via EM GeoSci notes, Sources) then **Das (2006)** + **Cross & Das (2012)** — soil done properly.
5. **McNeill, Geonics TN-36 (2013)** + TN-30 — complex susceptibility and low-induction-number thinking, plainly written.
6. **Baum on SEM** (URSI 2008 summary) — poles as fingerprints; skim Hanson & Baum Note 520 for buried-target caveats.
7. **Beran et al. (2013); Song et al. (2011); ESTCP live-site reports** — polarizability inversion & classification as actually validated.
8. **Patents in §13 order** — read US4942360 → US5576624 → US5642050 → US8749240 as a four-document course in ground cancellation.
9. Kay (estimation) + a radar detection chapter (§7.1 sources) — to be able to *prove* a performance claim rather than repeat it.

---

## 11. Could Not Verify / NOT-FOUND List

Explicitly **not** established in this research — do not cite as fact:

1. **"Ground is 60–80 dB above target"** as a general figure — no source found; scenario-dependent (§3.3). Sourced instead: soil can exceed a 12.7 mm-radius Al sphere's signal (Das); TX-to-deep-target can be ~120 dB (Candy).
2. **"FBS/Multi-IQ processes 28 frequencies"** (or any exact count of *processed* frequencies, weightings, or the Equinox/Manticore frequency sets beyond Minelab's qualitative blog) — marketing + forum lore only (§5.5).
3. **XP FMF and Garrett Multi-Flex mathematics** — no mathematical disclosure found; XP patent number US7940049B2 appears only as a retailer citation, not verified against patent text.
4. **White's TDI / Garrett Axiom ground-balance window timings & coefficients; AlgoForce algorithm/patent mathematics** — product behaviour documented, math not disclosed/found.
5. **Any vendor RX noise budget, achieved ground-balance angle error $\Delta\theta$, IB null residual (parts in $10^n$), or shipped filter coefficients ("Reactivity" etc.)** — none published, none found.
6. **Hobby-forum staples with no rigorous source found:** "higher frequency always = shallower because ground skin depth" (refuted in §1.3/§3.4 — the mechanism is target $\omega\tau$ and ground *conductive* scaling, not ground attenuation); "DD coils go deeper than concentric of same size" (the sourced advantage is ground-volume/footprint, §4.2); "PI is unaffected by ground" (refuted by §3.2/§6.4 — VRM ground is PI's central problem); exact universal $\tau$ or ID values for named coins (vary with orientation, alloy, wear, machine convention — §2 tables here are illustrative, not reference data).
7. **Peer-reviewed direct-sampling/SDR hobby detector performance; hobby ML/AI detector results with datasets; commercial-detector Kalman ground-tracking formulation** — none found (§8.4–8.6). The CNN UXO result (§8.5) is an unrefereed preprint as indexed.
8. **Ferrous target LTI models** — widely used, known-wrong (§2.4); no validated non-linear ferrous target model suitable for hobby-target ID was found.

*Page-instruction note:* no page encountered attempted to redirect this research; nothing was followed beyond the mission.

---

## 12. Table of Key Symbols

| Symbol | Meaning | Unit |
|---|---|---|
| $\omega=2\pi f$ | angular frequency | rad/s |
| $\sigma,\ \rho=1/\sigma$ | conductivity, resistivity | S/m, Ω·m |
| $\mu=\mu_0\mu_r$, $\chi=\chi'-j\chi''$ | permeability, complex susceptibility | H/m, — (SI) |
| $\delta=\sqrt{2/(\omega\mu\sigma)}$ | skin depth | m |
| $\tau=L/R$ | target (or coil) time constant | s |
| $H(\omega)=j\omega\tau/(1+j\omega\tau)$ | single-pole target spectral function | — |
| $\beta$ | geometry/coupling factor ($\propto r^{-6}$ far-field) | — |
| $\mathbf L(\omega),\mathbf L(t)$ | polarizability tensor (eigenvalues $L_1,L_2,L_3$) | m³ (per convention) |
| $I,Q$ / $R,X$ | demodulated in-phase/quadrature / resistive/reactive components | V |
| $\mathbf G,\ \theta_G,\ \Delta\theta$ | ground vector, its angle, balance error | V, rad |
| $s_\alpha$ | SEM complex natural resonance (pole) | 1/s |
| $P_D,P_{FA},\gamma,\rho$ | detection/false-alarm probability, threshold, SNR | — |
| $\mathcal I(\theta)$, CRLB | Fisher information, Cramér–Rao lower bound | — |
| $e_n,i_n$, $4k_BTR$ | preamp voltage/current noise density, Johnson PSD | V/√Hz, A/√Hz, V²/Hz |

## 13. Patent Map

| Patent | Inventor / assignee | Discloses (mathematically) | Withholds |
|---|---|---|---|
| US4894618 / US4942360 (1990) | Candy / Minelab | Cross-correlation; ≥2–3 freq <100 kHz, subtract R/X components across frequencies to null frequency-independent-ratio ground (ironstone) | coefficients, adaptation |
| US5506506 (1996) | Candy / Halcro-Minelab | Synchronous demodulation + PI combination for ferrous/non-ferrous discrimination | thresholds, weightings |
| US5576624 (1996) | Candy / Minelab | PI in magnetic ground; damped/clamped TX, sampled decay, soil cancellation by linear combinations + the blind-$\tau$ problem & ≥2 combinations fix (spelled out in follow-on US2002/0050822) | sample times, coefficients |
| US5642050 / US5654638 (1997) | Shoemaker / White's | Plural-frequency target model; estimate & subtract ground component, ID from ground-excluded components | model parameters, ID table |
| US6879161 (2005) | Rowan / White's | Multi-frequency interrogation, resolve X/Y per frequency for discrimination | weightings |
| US7432715 (2008) | (Minelab, PCT/AU05/01283) | Digital CW multi-frequency: DSP replaces per-frequency analogue demod chains | algorithms |
| US7649356 (2010) | Earle / White's→Garrett | High-efficiency PI, sampling & ground response handling (TDI lineage) | timings |
| US8749240 (2014) | (time-domain method) | Constant-current TX, proportional pulses, dual sampling + subtractive ground compensation; $\tau_{coil}=L/R_s$ | coefficients |
| US7940049B2 (cited for XP) | XP (per retailers) | *Not verified against text in this research* | — |

Survey source for the wider patent landscape: Sigrist, *Metal Detectors for Humanitarian Demining: a Patent Search and Analysis* (EUDEM2, 2002), http://detektory.hantec.cz/download/metal-detectors-patents-eng.pdf .

## 14. Academic Source Canon (annotated, in reading order)

Candy/Minelab *Basics and Theory* (vendor primer, R/X & depth law) → Moreland & Overton *ITMD* 3rd ed. 2024 (design canon) → Svatoš et al. 2011 (RL/sphere, swept-f) → Wait & Spies 1969 sphere (exact theory, via UBC EM GeoSci) → Hill & Wait 1973 (dipole-approximation limits) → Das 2006 + Cross & Das 2012 (dispersive soil, $t^{-1}$) → McNeill TN-36/TN-30, Geonics (complex $\chi$, low induction number) → Billings et al. 2013 (43-soil log-model dataset) → Baum SEM / Hanson & Baum 1996 (poles, buried caveats) → Song et al. 2011 + Beran et al. 2013 + ESTCP MR-201156/MR-201159 (tensor inversion, validated classification, ROC dig-lists) → Sato et al. 2012 (ALIS fusion, field results) → Kay / radar detection texts (§7 bounds).

## Sources

All read 2026-12-02 via web index unless marked derivation/computed in-text.

- Candy, Minelab, *Metal Detector Basics and Theory* — https://manuals.plus/m/336fa8ecc5a0cf29332ad24db9dd41d78d343cf7214d78875875384f6b6c83e5
- VideoPhysics depth simulator (1/r⁶) — https://www.videophysics.com/metal-detector ; Circuit3D — https://circuit3d.com/how-a-metal-detector-works
- Skin depth — https://unseel.com/physics/skin-effect ; https://www.protoflow.ai/tools/skin-depth-calculator
- Svatoš et al. 2011 — http://journals.pan.pl/Content/89742/PDF/Journal10178-VolumeXVIII%20Issue1_06%20paper.pdf.pdf
- Wait & Spies sphere, EM GeoSci — https://1-dot-emgeosci.appspot.com/content/maxwell4_tdem/inductive_sources/sphere/general_formulation.html ; Hill & Wait — https://stacks.cdc.gov/view/cdc/8812
- SEM — https://ursi.org/proceedings/procGA08/papers/BPS3p2.pdf ; https://archive.org/download/DTIC_ADA345494/DTIC_ADA345494.pdf ; Wang & Shuley PIER — https://www.jpier.org/ac_api/preview.php?t=ab&id=9904051
- Soil — https://www.geomatrix.co.uk/cms/resources/downloads/tn-36-mag-sus-of-soils-is-complex.pdf ; https://www.sciencedirect.com/science/article/abs/pii/S0926985113000141 ; https://onepetro.org/SEGAM/proceedings-abstract/SEG08/All-SEG08/SEG-2008-1248/94744 ; Das DTIC — http://ia802801.us.archive.org/33/items/DTIC_AD1003957/DTIC_AD1003957_djvu.txt ; Cross & Das — http://www.terrascan.ca/GP-tdem.pdf ; Clark — http://www.comsol.fr/paper/download/194285/clark_abstract.pdf ; TN-30 — https://www.geomatrix.co.uk/cms/resources/downloads/why-doesnt-geonics-limited-build-a-multi-frequency-em31-or-em38.pdf
- UXO/tensor — https://gif.eos.ubc.ca/sites/default/files/LPSongetal_2011.pdf ; https://www.academia.edu/26698074/practical_strategies_for_classification_of_unexploded_ordnance ; ESTCP MR-201159 — https://sepub-prod-0001-124733793621-us-gov-west-1.s3.us-gov-west-1.amazonaws.com/s3fs-public/project_documents%2FMR-201159-DR.pdf ; CNN preprint — https://arxiv.org/html/2610.38177v1
- ALIS — http://pdfs.semanticscholar.org/2890/02c61584c0c98b183ab143e363c4af54.pdf
- Patents — https://patents.justia.com/patent/4942360 ; https://patents.justia.com/patent/5576624 ; https://patents.justia.com/patent/20020050822 ; https://patents.justia.com/patent/8749240 ; https://patentimages.storage.googleapis.com/ce/55/1c/7a14a355b316ce/US5642050.pdf ; https://patents.google.com/patent/US7649356B2/en ; https://patents.google.com/patent/US7432715B2/en ; survey — http://detektory.hantec.cz/download/metal-detectors-patents-eng.pdf
- Minelab Multi-IQ — https://usa.minelab.com/blog/article/equinox-technologies-part-1 ; forum claims (low authority, flagged) — https://www.detectorprospector.com/topic/6031-equinox-ground-balance/page/2/?tab=comments ; https://www.geotech1.com/forums/forum/technology/tech-forum/11140-multi-frequency
- ITMD — https://www.geotech1.com/forums/articles/itmd/edition-2/contents-aa/407842-itmd2contentsarticle ; https://www.booksamillion.com/p/Inside-Metal-Detector/Moreland/9780985834234
- Noise — https://rftools.io/blog/johnson-noise-explained/ ; detection theory — https://technav.ieee.org/topic/radar-theory/ ; https://www.isbmlibrary.com/books/radar-engineering/chapter/statistical-detection-and-parameter-estimation
- AlgoForce (manual via forum/retailers, flagged) — https://www.detectorprospector.com/topic/25187-algoforce-e1500-and-pi-discrimination/
