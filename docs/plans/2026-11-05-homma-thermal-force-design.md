# Homma–Hatayama thermal force in GORILLA_APPLETS

**Date:** 2026-11-05
**Branch:** `feat/homma-thermal-force` (GORILLA_APPLETS)
**Benchmark:** `thermal-force-benchmark` (shared with kin6d), cases B01–B07 first

**Scope:** Add the Fokker–Planck test-ion collision operator of Homma &
Hatayama (2014, Contrib. Plasma Phys. 54, 394) to GORILLA_APPLETS. The
background ions follow a Maxwellian distorted by their classical heat flux.
The operator therefore contains the thermal force from parallel and
perpendicular temperature gradients. The thermal force enters the
guiding-centre motion through a gyrophase-resolved collision kick. A new
applet runs the benchmark cases. Existing applets and `stost` are unchanged.

## 1. Independence rule

The benchmark compares independent implementations. The GORILLA side
therefore uses no kin6d results, kernels or systematic findings, and none
from the benchmark repository's full-orbit Monte Carlo. Specifically:

- The coefficient algebra is derived here with Wolfram Language (`math`).
  kin6d and the benchmark Monte Carlo both use FortSym, so we do not.
- The oracle values in the GORILLA unit tests come from our own derivation,
  not from `reference/` or `results/` of the benchmark repository.
- Numerical choices follow from our own convergence scans. One example is
  whether an implicit friction step is needed.
- The benchmark's case files, `docs/conventions.md` (SI units, Itô form,
  `2D = BB^T`) and its physical parameters are used, since they define the
  common problem.

We compare with the other codes only at the end, through the benchmark's
`scripts/compare.py`.

## 2. Model

Test ion `a` (mass `m_a`, charge `q_a`) in background ions `b`
(`m_b`, `q_b`, `n_b`, `T_b(x)`, flow `u_b`). Let `w = v − u_b` and
`x̃ = w / sqrt(2 T_b/m_b)`. The background distribution is Homma's Eq. (1):

    f_b = f_M [1 + (2 m_b/(5 n_b T_b²)) (x̃² − 5/2) q·w]

The heat flux is the classical closure printed below Eq. (1). We implement
all three terms; the perpendicular term is not dropped:

    q = −κ_∥ ∇_∥T_b + κ_∧ b×∇_⊥T_b − κ_⊥ ∇_⊥T_b
    κ_∥ = 3.9 n_b T_b τ_b/m_b,  κ_∧ = 5 n_b T_b/(2 m_b Ω_b),  κ_⊥ = n_b T_b/(m_b Ω_b² τ_b)
    τ_b = 12 π^{3/2} ε0² m_b^{1/2} T_b^{3/2}/(n_b q_b⁴ ln Λ)   (as printed)

At the B07 parameters `Ω_b τ_b = 471`, so `κ_⊥/κ_∧ = 8.5e-4`.

The Fokker–Planck operator is in Itô form with `dv = A dt + B dW` and
`2D = B Bᵀ`. In terms of the Rosenbluth potentials,

    A = Γ (1 + m_a/m_b) ∇_v H,   D = (Γ/2) ∇_v∇_v G,   Γ = q_a² q_b² ln Λ/(4π ε0² m_a²)
    H = ∫ f_b(v')/|v−v'| d³v',  G = ∫ f_b(v')|v−v'| d³v'

Splitting into the Maxwellian part and the part linear in `q` gives
`A = A^(M) + A^(T)` and `D = D^(M) + D^(T)`. These are Homma's Eqs. (2), (5), (6).

## 3. Algebra (step 1)

`DERIVATIONS/homma_hatayama_proofs.wl` (run by hand, about 3 min) does items 1-3 below; `DERIVATIONS/homma_hatayama.wl` (about 6 s, rerun by CTest) does item 4 from the proved kernel functions in `homma_hatayama_common.wl`. Together they:

1. Computes `H` and `G` of Eq. (1) directly. The Maxwellian part is the
   ℓ = 0 Legendre component and the `q` part is ℓ = 1, each a radial integral.
2. Forms `A` and `D` from them and proves that they equal the printed
   Eqs. (2), (5), (6). This includes the prefactors and the factor
   `sqrt(m_b/(2T_b))` in `F^∇T`, which is ambiguous in the scanned PDF.
3. Derives the small-`x̃` Taylor series. The closed forms cancel
   catastrophically there (`Φ/x̃⁵`, `Φ/x̃⁷`), so the kernel switches to the
   series below a threshold that the script chooses. The script writes the
   coefficients as a Fortran include file. A test checks that the include
   file is current.
4. Writes high-precision oracle values (30 digits) for the unit tests:
   - coefficients at `x̃ = 0, 0.1, 0.5, 1, 2, 5, 10` for the B01/B02 gradient
     variants, with the formulas proved in item 2;
   - force moments over test distributions (B03);
   - the gyrophase and Maxwellian averages needed for the B07 analytic
     targets.

## 4. Collision kernel: `SRC/homma_collision_mod.f90`

This is a standalone module. It does not depend on the GORILLA state, the
grid or `constants_mod`, so it can be unit-tested directly.

- **Unit system:** one setup routine takes the physical constants in the
  caller's unit system and precomputes the prefactors. The kernels work in
  `x̃` and the dimensionless heat flux `ĝ = m_b v_tb q/(n_b T_b²)`, where
  `v_tb = sqrt(2T_b/m_b)`. Tests use CODATA SI. GORILLA runs use its CGS
  `constants_mod`; the deviation (~2e-5 relative, from 5-digit constants)
  is declared in result headers.
- `homma_heat_flux(grad_T, b, background) → q`
- `homma_coefficients(v, background, A, D)` returns the Cartesian `A` and
  `D`, Maxwellian plus thermal parts, with an optional split output for
  diagnostics. The sum over several background species is built in;
  electrons are deferred.
- `homma_kick(v, background, dt, xi, dv, ierr)` performs the Euler–Maruyama
  step `dv = A dt + L xi sqrt(dt)`, where `L Lᵀ = 2D` is the Cholesky factor
  of the total `D` and `xi` is a standard normal 3-vector. Splitting off
  `D^(T)` is not possible because it is not positive definite on its own.
  `ierr ≠ 0` reports a non-positive `D` or a negative `f_b` region. Such
  failures are counted and reported, never silently repaired.

Only Euler–Maruyama, as in Homma, is implemented at first. A
higher-order friction step is added only if our own time-step scan (B08)
shows a bias at practical `Δt`.

## 5. Guiding-centre coupling

GORILLA has no gyrophase. A collision step at guiding centre `X` with
`(v_∥, v_⊥)` proceeds as follows:

1. Draw a gyrophase `φ ~ U[0, 2π)` and build
   `v = v_∥ b + v_⊥ (cos φ e₁ + sin φ e₂)`, where `(e₁, e₂, b)` is a local
   orthonormal frame.
2. Evaluate the background at:
   - `collision_background_at = 'gyro_orbit'` (default): the particle
     position `x = X + ρ`, with `ρ = b×v/Ω_a`. To first order this is
     `T_b(X) + ρ·∇T_b`, which is exact for the linear benchmark profiles.
     This is the consistent guiding-centre collision operator: the collision
     operator is evaluated at the particle and gyro-averaged by the random
     phase.
   - `'guiding_centre'` (diagnostic): `X`. This isolates the gyro-averaged
     Eq. (2) thermal force. It drops a drift that is first order in `∇T`
     and as large as the thermal drift itself for low charge states.
3. Apply `homma_kick` to obtain `v' = v + Δv`. Then set
   `v_∥' = v'·b` and `v_⊥' = |v' − v_∥' b|`.
4. Shift the guiding centre by `ΔX = −b×Δv/Ω_a`, keeping the particle
   position fixed. In GORILLA this goes through `displace_by_straight_line`,
   as in the anomalous-transport applet. That routine assumes cylindrical
   coordinates, so version 1 supports `coord_system = 1` only.

The expected value of the step contains the following. Each item is derived
in the Wolfram script and checked by the statistical kick test:

- `⟨Δv_∥⟩ = (⟨A^(M)⟩_φ + ⟨A^(T)⟩_φ)·b Δt`
- `⟨ΔX⟩_th = ⟨F^∇T⟩_φ,⊥ × b/(q_a B) Δt`, the F×B drift of the
  gyro-averaged thermal force
- in `gyro_orbit` mode only, `⟨ΔX⟩_flr = (∂ν/∂T_b) v_⊥²/(2Ω_a²) ∇_⊥T_b Δt`,
  where `A^(M) = −ν(|v|, T_b) v`. Averaging over φ in
  `−b×⟨A^(M)(T_b(X)+ρ·∇T_b, v)⟩/Ω_a` gives this in two lines.
- zero-mean fluctuations `−b×(L xi)/Ω_a sqrt(Δt)`, which give classical
  collisional diffusion without extra modelling.

The deterministic drift formulas are used only as test expectations. The
code always executes the random-phase kick.

## 6. Applet `i_option = 16`: `SRC/thermal_force/`

It reads its own input file, `thermal_force.inp`, with group
`&thermal_force_nml`. Names carry units, in GORILLA's CGS + eV convention.

| entry | meaning |
|---|---|
| `driver` | `'velocity'` (no spatial motion: B04, B05/B06 short time), `'slab'` (uniform `B`, exact streaming `X += v_∥ b Δt`), `'tokamak'` (GORILLA orbit, `grid_kind = 5`) |
| `test_mass_amu`, `test_charge_number` | test ion; sets `particle_mass`, `particle_charge` and `cm_over_e` together |
| `background_mass_amu`, `background_charge_number` | one background ion species, no electrons |
| `density_cm3`, `temperature_ev`, `flow_cm_s(3)` | background at the reference point |
| `grad_temperature_ev_cm(3)` | constant gradient; slab: `(x, y, z)`; tokamak: physical `(R, φ, Z)` components |
| `coulomb_log` | fixed `ln Λ` |
| `heat_flux_model` | `'homma2014'` or `'none'` (Maxwellian operator only) |
| `collision_background_at` | `'gyro_orbit'` (default) or `'guiding_centre'` |
| `test_temperature_ev`, `test_drift_cm_s(3)`, `test_temperature_par_ev` | initial test distribution (B04 uses a drifting bi-Maxwellian) |
| `b_gauss` | slab field strength, `b = e_z` |
| `start_x_cm(3)` | start position |
| `dt_coll_over_tau_s` | fixed collision step, `τ_s` at `v = sqrt(3T_a/m_a)` (conventions.md) |
| `t_end_gyro`, `n_output` | run length in `Ω_a t`, number of output times |
| `n_particles`, `seed` | Monte Carlo size, base seed |
| `boole_control_run` | also run `∇T = 0` with identical random numbers |

**Random numbers.** Each particle has its own generator (xoshiro256** with
splitmix64 seeding from `seed` and the particle index). Results are
therefore independent of OpenMP scheduling, and gradient and control runs
use identical streams. Normals come from Box–Muller.

**Output.** The applet writes time series of `⟨X⟩, ⟨Y⟩, ⟨v_∥⟩, ⟨v⟩` and the
velocity moments of B04, with standard errors and the counts of kernel
failures. A small script converts this to `results/gorilla/<case>.csv` in
the benchmark format, with header metadata (commit, case-file sha256,
deviations, step and particle count).

**Tokamak driver.** It uses `grid_kind = 5` with `R0 = 1e5 cm`, `a = 100 cm`,
`B0 = 1e4 G` and `q0 = 10`. The start is on the outboard midplane, with
`e_z ↔ e_φ`, `e_x ↔ e_R`, `e_y ↔ −e_Z`. The background is
`T_b(R) = T0 + g (R − R_s)`, evaluated analytically, not from the
per-tetrahedron table. The curvature and ∇B drift is
`2T/(Z e B R0) = 0.1/Z m/s` along Z, perpendicular to the screening drift.
A control run subtracts it.

## 7. Tests (CTest, `TESTS/`)

| test | content |
|---|---|
| `homma_derivation_current` | regenerates the Wolfram include file and compares it (only when `math` is available) |
| `test_homma_coefficients.f90` | B01–B03 against our Wolfram oracle (rel. 1e-10 where far from zeros). Also: `∇T → 0` limit, symmetry of `D`, finite-difference identities (`A` is a gradient, `D` is a Hessian), continuity at the series/closed-form switch, positivity of `D` over the benchmark range |
| `test_stost_cartesian.f90` | B01 for the existing `coleff`/`stost` through the Itô conversion `D_∥ = v0³ dpp`, `D_⊥ = v0³ p² dhh`, `A = (v0² fpeff − 2D_⊥/|v|) v̂` |
| `test_homma_kick.f90` | sample mean and covariance of `Δv` equal `A Δt` and `2D Δt` (fixed seed, tolerance from the standard error). Random-phase averages of `ΔX` equal the drifts in §5 |
| `test_thermal_force_applet.py` | small slab run: drift sign, ratio between 300 and 100 eV/m, control subtraction |

## 8. Order of work

1. Wolfram derivation and oracle values (§3)
2. Kernel module and `test_homma_coefficients`, `test_stost_cartesian` (B01–B03)
3. `homma_kick` and `test_homma_kick`
4. Applet skeleton, `velocity` driver (B04–B06)
5. `slab` driver (B07), then the time-step and particle-number scan (B08)
6. `tokamak` driver (B05–B07 in GORILLA geometry; start of B12)
7. Result CSVs, then `compare.py` in the benchmark repository

## 9. Review of the benchmark team's suggestions (2026-11-05)

| item | verdict |
|---|---|
| Eq. (1) rewritten as `f_M[1 + (2m_b/(5n_bT_b²))(x̃²−5/2) q·w]` | equal to Homma's bracket, since `w²/(5v_th²) = 2x̃²/5`. Correct |
| `q ≃ κ_∧ b×∇T` | correct as the dominant ⊥ term. We keep all three closure terms |
| `F^∇T` with `sqrt(m_b/(2T_b))` | dimensionally consistent (`C n/T` and `C q sqrt(m/T)/T²` are forces). Re-proved independently in step 1 |
| `stost` → Cartesian `D_∥, D_⊥, A` | checked by Itô calculus for `|v|` and `λ`. Correct, including `−2D_⊥/|v|`. It is used only in `test_stost_cartesian`; the new operator does not use `stost` |
| B07 step as three deterministic increments | equal to the expectation of our random-phase kick (re-derived for the FLR term, §5). We execute the kick, which also gives classical diffusion, and use the increments as test expectations |
| target table (kin6d / benchmark MC) | not used during development. Our own analytic targets come from step 1; this table is compared only at the end |
| tokamak geometry and namelist | adopted as driver 3. Per our decision, the slab driver comes first |
| explicit-friction bias at 0.05 τ_s | not adopted as an input; our own B08 scan decides |
| `boltzmann_mod.f90:94` sets charge 15 e but leaves `cm_over_e` at Z = 74 | confirmed inconsistent: the pusher uses `cm_over_e`, so orbits see Z = 74. Not touched here; the new applet sets all three. To be raised separately |

## 10. Findings during implementation

- **Second-order gyro-orbit correction (step 3).** With the background on the
  gyro orbit, the mean drift exceeds the first-order target by a relative
  amount proportional to `(∇T)²`: 1.2e-3 for W1+ at 100 eV/m (ρ = 10 mm),
  less for higher charge states. The B07 comparison must allow for it or use
  gradients small enough.
- **Euler–Maruyama heating (step 4).** The explicit friction step makes a
  Maxwellian at `T_b` settle at `T_eff ≈ T_b (1 + 0.5 Δt/τ_s)`: +5.2 %, 2.5 %,
  1.0 %, 0.5 % at `Δt/τ_s` = 0.1, 0.05, 0.02, 0.01 (2e5 ions, 5 τ_s). This is
  the textbook equilibrium-variance bias `νΔt/2` of the explicit step. B08
  decides whether a better friction step is needed; until then `Δt ≤ 0.01 τ_s`.
- **Velocity driver.** It gyrates the Cartesian velocity exactly between
  kicks, so B05/B06 report the mean velocity itself, not a guiding-centre
  equivalent.
- **Slab driver stepping.** Collisions sit on the fixed grid `t_n = n Δt`;
  output times sample the exact free motion in between and never shorten a
  collision step. (A first version cut steps at output times, which made
  dense outputs silently reduce the effective `Δt`.)
- **Homma Figs. 1–4 reproduced** (`EXAMPLES/thermal_force_homma2014`, W3+,
  300 eV/m, 1e4 ions). Paired-difference drift `d⟨X⟩/dt` at Ωt = 700:
  full orbit and guiding centre converge to the same −5.46 m/s as `Δt → 0`;
  the 1.8 % above the first-order target −5.36 m/s grows with time and with
  `(∇T)²` (0.3 % at 100 eV/m): the cloud spreads through `T(x)`.
- **Full orbit as a reference option.** The slab driver has
  `orbit_model = 'full_orbit'` (Homma's model) besides the GORILLA model
  `'guiding_centre'`. It is not GORILLA physics; it serves to check the
  guiding-centre reduction inside one code and to draw Homma's Figs. 1 and 3.
  Both models cost the same per collision step (about 340 ns, dominated by
  the kernel); the full orbit needs `Ω_a Δt ≲ 1`, the guiding centre only
  collision accuracy, and in real geometry the full orbit would also need a
  gyro-resolving pusher.
- **Full orbit with a fixed collision step aliases with the gyration.** For
  `Ω_a Δt ≳ 2` (Homma's 0.05 and 0.15 τ_s are 5.5 and 16.6 rad) the full
  orbit gets a spurious transverse drift of +0.4 to +0.5 m/s (10 %) and an
  `X` drift up to 12 % high. The guiding-centre model, with an independent
  gyrophase per step, is free of it: −5.56 m/s at 0.15 τ_s, −5.46 at 0.02.
  Converged, the full orbit keeps a physical transverse drift of −0.07 m/s
  (friction on the drift velocity, order `ν/Ω_a`) that the guiding-centre
  model does not contain.
- **Initial transient.** All ions start at the same particle position, which
  correlates gyrophase and guiding-centre position. In the full orbit this
  makes `⟨X⟩` run up to 10 µm ahead of the guiding centre for about 2 τ_s,
  and leaves a constant `⟨Y⟩` offset of about −10 µm; afterwards both models
  drift alike. Drift fits must start after the transient (Ωt ≳ 300).
- **B08 convergence campaign** (`EXAMPLES/thermal_force_b08`, 14 min on 8
  cores; drift at 100 eV/m from the paired difference over Ωt = 300–700,
  4 seeds × 1e4 ions per point):
  - Guiding centre, background at X: no measurable Δt dependence up to
    0.15 τ_s (|bias| ≤ 0.05 % per 0.01 τ_s); converged drift within
    0.1–0.3 % of the first-order target.
  - Guiding centre, background on the gyro orbit: first-order bias, the
    drift magnitude grows by 0.21 % (W1+), 0.13 % (W3+), < 0.01 % (W10+) per
    0.01 τ_s; +3 % (W1+), +1.4 % (W3+) at 0.1 τ_s.
  - Converged drifts exceed the first-order targets by 0.6 % (W1+), 0.1 %
    (W3+), 0.2 % (W10+): the cloud drifts and spreads into colder plasma,
    second order in ∇T.
  - Full orbit (reference): converges only for Ω_a Δt ≲ 1; at larger steps
    X errors of 5–60 % and transverse drifts of 10–70 %. For W1+ the window
    Ωt = 300–700 lies inside the initial transient (≈ 2 τ_s = 670/Ω_a): −8 %
    in X, +23 % in Y even at Δt = 0.001 τ_s; over Ωt = 1500–3000 full orbit
    and guiding centre agree (−0.918, −0.916 m/s) and Y vanishes. The
    benchmark's B07 window (Ωt = 100–700) is therefore transient-dominated for
    W1+ in any full-orbit code; the guiding centre has no such transient.
  - B04 relaxation (velocity driver): explicit friction overdamps and heats;
    p∥, p⊥ at 10 τ_s exceed T_b by 0.7 %, 2.5 %, 5 %, 15 %, 33 % at
    Δt/τ_s = 0.01, 0.05, 0.1, 0.25, 0.5; u∥ at 1 τ_s is 4 % low at 0.1 τ_s.
    1 % accuracy needs Δt ≤ 0.01–0.02 τ_s.
  - Statistics: the reported standard errors match the seed-to-seed scatter
    and fall as N^-1/2 (N = 1e3 … 1e6). The paired difference to the
    control run reduces the standard error of the drift by a factor 137,
    i.e. the same precision as about 2e4 times more ions without it.
- **The three models on one footing** (`run_b08.py models`, drift over
  t = 3–7 τ_s, after the transient, relative to the first-order drift with
  collisions at the particle): at Δt = 0.001 τ_s the guiding centre with
  collisions at X+ρ agrees with the full orbit to +0.19 ± 0.13 % (W1+),
  +0.23 ± 0.11 % (W3+), +0.09 ± 0.03 % (W10+). Collisions at X miss
  50 %, 25 %, 9 % of the drift, as the first-order targets predict, at every
  Δt. Both converged models lie 1.3 % above first order for W1+ (cloud drift
  into colder plasma over the longer window), at it for W3+ and W10+.
- **Tokamak driver** (`driver = 'tokamak'`, `EXAMPLES/thermal_force_tokamak`).
  GORILLA is initialised as usual, then the test species (mass, charge,
  `cm_over_e`) is set and the pusher precomputation redone. At a collision the
  field direction comes from the mesh (covariant `h_k`, linear per
  tetrahedron, physical `b = (h_1, h_2/R, h_3)`) and `|B|` from `bmod_func`;
  `homma_gc_step` runs in the local frame `(R, 0, Z)`; the shift
  `(ΔR, ΔX_φ/R, ΔZ)` moves the guiding centre through the mesh with
  `displace_by_straight_line`; GORILLA's `push_within_tetrahedron` integrates
  the orbit in between. Lost ions are counted and frozen.
  - Mesh: R₀ = 1 km with one toroidal field period of `2π/1000`
    (`boole_n_field_periods = .false.`, `n_field_periods_manual = 1000`,
    exact for the axisymmetric field) keeps the tetrahedra at about
    5 × 16 × 5 cm; the full torus with `n2 = 80` gives 80 m long cells.
  - GORILLA's mesh check reports "invalid normal vectors" for the analytic
    circular grid in general (also 30 440 for its own example 8), not caused
    by this setup; the orbits are unaffected.
  - W3+, 100 eV/m: d⟨R⟩/dt = −1.793 ± 0.014 m/s (target −1.788 with
    collisions at X+ρ, slab −1.797), d⟨Z⟩/dt ≈ 0; with
    `boole_collision_shift = .false.` the screening drift vanishes.
- **Collision shift switch** (`boole_collision_shift`, default `.true.`,
  slab and tokamak). `.false.` gives GORILLA's traditional velocity-only
  collisions: the parallel thermal force acts, the perpendicular one and the
  gyro-orbit friction drift do not.
- **Tokamak checks** (`EXAMPLES/thermal_force_tokamak/check_tokamak.py`,
  about 50 s, `run/tokamak_checks.png`):
  1. Collisionless orbits (n = 1e6 cm⁻³, Δt = 1e-6 τ_s): vertical drift
     against `c m (⟨v∥²⟩ + ⟨v⊥²⟩/2)/(q B R)` plus the parallel streaming along
     the tilted field `⟨v∥⟩ r/(q R₀)`, with the sampled moments: 0.999, 0.997,
     0.987 for W1+, W3+, W10+. The remainder is a position offset of about
     1e-6 cm, identical for both GORILLA pushers and halved by 2× mesh
     refinement: GORILLA's mesh discretisation. The drift ∝ m/q confirms the
     species override.
  2. Screening drift W1+, W3+, W10+: tokamak and slab agree with each other
     and within 0.6 % with the targets; with the shift off it vanishes.
  3. Step dependence 0.005–0.15 τ_s: tokamak and slab coincide.
  4. Classical diffusion (∇T = 0): var R, var Z of the tokamak equal var x,
     var y of the slab within the 1 % sampling error (shift conversion).

- **Reuse of existing code (2026-11-16).** Random numbers as in GORILLA's
  other collision operators: one stream per ion from
  `initialise_seed_for_marker(ion, seed)` (results independent of the thread
  count, checked), kicks with `getran` (uniform, zero mean, unit variance; the
  Euler–Maruyama step needs only the first two moments), initial Maxwellians
  from `maxwellian_from_uniforms`; our generator module was deleted. Ion
  placement uses `place_particle_on_grid`, π comes from `constants`. Note: the
  existing `splitmix64_next` uses the constant `0x94D049BB133113EB` where
  SplitMix64 (and its own comment) has `…11EB`; it still mixes well, but
  correcting it would change all applets' random streams and their reference
  outputs, so it is left as is. Not replaceable: the tokamak push loop
  (`push_orbit`). GORILLA's `orbit_timestep_gorilla` does the same push but
  does not report periodic φ crossings, which the toroidal position needs when
  one call spans several field periods (tried: the toroidal spread came out
  24 % low); the anomalous-transport variant is tied to that applet's global
  state. Our loop is built from the existing `push_within_tetrahedron`,
  `initialize_constants_of_motion` and `vperp_func`.
- **Velocity driver splitting (2026-11-16).** Kick-then-rotate over a step
  rotated each kick a full step too long and overestimated the rotation of the
  thermal-force velocity in B06 by about 40 % within a step (found when the new
  seeding changed the random numbers). The driver now uses symmetric (Strang)
  splitting: half a gyration, the kick, the other half. B04 (no gradient, an
  isotropic operator) and the earlier B08 relaxation results are unaffected.

- **Exact guiding-centre step in cylindrical coordinates (2026-11-16).** The
  tokamak driver converted the physical shift linearly to (ΔR, ΔX_φ/R, ΔZ),
  which drops ΔX_φ²/(2R) in R: an inward drift of about D_φφ/R (≈ 1e-7 m/s at
  R₀ = 1 km, ≈ 0.4 % of the screening drift in a realistic tokamak).
  `cylindrical_step` now computes the target point exactly; the test
  `thermal_force_geometry` checks it in Cartesian space to 1e-12.

## 11. Status 2026-11-09 and open questions

Done: steps 1–6 (derivation, kernel, kick, velocity, slab, tokamak drivers),
B01–B08 on the GORILLA side, Homma Figs. 1–4 reproduced. Deliberately last:
conversion to the benchmark CSV format and the comparison with kin6d.

Open:
- **B09–B11** wait for case files from the kin6d side. B10/B11 need, in the
  slab driver: profiles beyond linear T (exponential T, n), binned output
  along s; B11 also absorbing boundaries, a source, background flow and an
  electric field.
- **B12** (toroidal transport, Γ_z = −D_z ∇n_z + n_z V_z). With Homma's
  background (ions at rest, local Braginskii q) the tokamak driver covers the
  classical channel and the impurity's own neoclassical diffusion, but not
  the neoclassical convection: in a torus the diamagnetic particle and heat
  fluxes are not divergence-free (B ∝ 1/R), and the Pfirsch–Schlüter return
  flows u∥(θ), q∥(θ) carry the friction and thermal force that drive it.
  Needed: (0) a decision on the background-flow model, u_i = ω R e_φ +
  K B/n, q_i = q_dia + L B with ω(E_r, p_i'), K, L from a closure
  (Hirshman–Sigmar for the main-ion regime, or NEO/JOREK), to agree with the
  kin6d side; (1) a flux-surface background provider (n_i(ψ), T_i(ψ), flow
  and q from the model; the kernel already accepts any u and q); (2) E_r via
  GORILLA's potential if nonzero; (3) radial flux diagnostics and fits.
  Validity: Homma's distorted Maxwellian is a collisional closure; banana
  regime only as a stress test. Reading: Korving et al. 2024 (benchmark
  repo literature), Helander & Sigmar 2002.
- **Optional:** a semi-implicit friction step to remove the heating bias
  T_eff = T_b (1 + 0.5 Δt/τ_s); a kernel change, ask first.

## 12. B12 status 2026-11-16 (paused)

Paused for the benchmark of B04–B07 (kin6d covers only B01–B07).

Done, uncommitted at the time of writing:
- `background_profile = 'flux'` in the tokamak driver: T_i(s), n_i(s) from
  `profile_data_mod` on the `flux_functions.dat` that GORILLA's analytic field
  writes; at a collision the profiles are expanded linearly about the guiding
  centre (`flux_profile_at`, gradients (dT/ds)(ds/dψ)∇ψ from the mesh). The
  kernel's linear profile has a density gradient. Output: flux label s.
- `EXAMPLES/thermal_force_tokamak_flux` (GORILLA example 8: R₀ = 1.7 m,
  a = 0.5 m, B₀ = 2 T, q = 1.1–3.1; T_i = 50 eV + 100 eV/m (r − 25 cm)).
  Screening drift −0.597 ± 0.011 m/s against the target scaled to the local
  field, −0.588 m/s; checked in `thermal_force_tokamak`.
- `check_flux.py`: mesh study (drift and radial spread converged at the
  example mesh 40×80×40) and the flat-profile diffusion over 75–150 τ_s:
  D_r = 0.210 m²/s with the collision shift, 0.161 m²/s without; classical
  part 0.049 m²/s, neoclassical/classical = 3.3 (textbook 2q² = 5.1 for a
  velocity-independent collision rate).

Open:
- Exact Pfirsch–Schlüter test-particle diffusion for the Homma Maxwellian
  operator (velocity-dependent rates), derived in Wolfram, as the target
  for the ratio; longer runs and a step scan.
- Radial convection V: correct d⟨r⟩/dt for the metric term (spreading alone
  moves ⟨r⟩ by about D/r); in s, d⟨s⟩/dt = V_s + ∂D_ss/∂s.
  `calc_diffusion_coefficient` of the anomalous applet omits this as well.
- `thermal_force_tokamak` takes 11.6 s on one thread; trim if needed.
- B12b: the background-flow model (u_i = ωR e_φ + K B/n, q_i = q_dia + L B).

## 13. Benchmark B04–B07, 2026-11-23 (frozen)

Production run in `../thermal-force-benchmark` (branch `gorilla-thermal-force`,
`scripts/run_gorilla.py`, 13.8 min, 8 threads) at GORILLA_APPLETS `46691fd`:
`results/gorilla/B04–B07.csv`. `compare.py`: B04, B05, B06, B07 all PASS.

- B04 vs kin6d: largest |GORILLA − kin6d| 0.55 of the tolerance (p_par).
- B05/B06 vs Homma Eq. (2): all components within 0.2 ± 0.3 %; the common
  offset is correlated noise (same seeds for all variants).
- B07, 100 eV/m: GORILLA vs kin6d +0.1 to +0.5 % (gc, particle), +0.5 to
  +0.8 % (particle−gc); vs the benchmark full-orbit MC within 0.5 %.
- B07, W3+ 300 eV/m: GORILLA vs MC +0.05 / +0.17 % (gc / particle), but vs
  kin6d +1.6 / +2.1 %; kin6d sits exactly at 3 × its 100 eV/m value. GORILLA
  and the MC both contain the (∇T)² terms (§10); kin6d apparently not.

From here on B04–B07 are frozen: any change of kernel, drivers or inputs
that touches these cases is recorded in this section with its effect.

## 14. B12b: Pfirsch–Schlüter background, 2026-11-30

GORILLA pin moved to 9bdc1fc (GORILLA main: grid_kind 5 axis fan, φ seam);
all tests unchanged.

Input `background_flows = 'pfirsch_schlueter'` (tokamak driver, flux
profiles; default `'none'`). At each collision the background at the guiding
centre gets (Homma et al. 2016, NF 56, 036009, Eqs. 12, 16, 17)
- u = B×∇p/(neB²) − (I/(neB)) dp/dψ (1 − B²/⟨B²⟩) b,
- q∥ = −(5pI/(2eB)) dT/dψ (1 − B²/⟨B²⟩) b, added to the Braginskii q
  (whose κ∧ term is q⊥,dia).

I d/dψ is evaluated as B_φ (e_φ×∇f)·B_p/B_p², so no ψ sign convention enters.
Kernel changes: `homma_ps_background` and the field
`homma_linear_profile_t%heat_flux_add` (zero in B04–B07, results identical).
The control run (∇T = 0) keeps only the ∇n parts. Flow and q∥ are uniform
over the gyro orbit (their variation across ρ is second order).

⟨B²⟩(s) (`thermal_force_flux_average_mod`): one poloidal turn of a field
line per surface (64 start points on the outboard midplane) in GORILLA's
field-line mode, with the fluxtube volume dl/B of `fluxtv_pusher_mod`, as
`fluxtv_mod` does; GORILLA is initialised twice (field lines, then orbits).
Table in `thermal_force_b2_average.dat`. Needs the magnetic axis (grid_kind
2, 4, 5).

Assumptions (Homma 2016 Sec. 2.1), enforced where possible:
- no electric field (assumption 6): stop if eps_Phi ≠ 0, electric noise,
  strong-field terms, or Er.dat ≠ 0;
- axisymmetry: stop for noise, helical or MEPHIT perturbations;
- ⟨B·u⟩ = ⟨B·q⟩ = 0 (assumption 5, no K(ψ)B, L(ψ)B terms): not checkable,
  POSSIBLE SOURCE OF TROUBLE (real plasmas have net parallel flow set by
  viscosity; route "D31" in the session notes would supply K, L);
- Pfirsch–Schlüter regime of the background ions.

Tests: `homma_ps_background` (analytic circular field: ∇·(nu) = 3e-9,
∇·(q∧ + q∥) = 8e-9 relative, ⟨B·u⟩ = ⟨B·q⟩ = 4e-16, Eqs. 28/29 at
R0/a = 2e4 to 3e-5); `thermal_force_ps_background` (⟨B²⟩ against the exact
average within 1 % of 2ε on a 20×40×20 mesh, 0.26 % at 40×80×40; the E-field
stops). 0.6 s.

First look (example 8 profiles, W3+, 2000 ions, not a benchmark): dr/dt of
the paired difference −0.534 ± 0.014 m/s without, −0.748 ± 0.020 m/s with the
PS background over 40–120 τ_s. Over 0–5 τ_s the PS run is less inward
(−0.335 vs −0.584 m/s): the diamagnetic flow adds the outward classical
friction term ∝ C₁p′/p; the neoclassical part builds up over ~60 τ_s
(poloidal averaging of W3+). Magnitude check against Homma Eq. 26: benchmark.
