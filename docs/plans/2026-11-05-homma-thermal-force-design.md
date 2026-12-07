# Homma–Hatayama thermal force in GORILLA_APPLETS

Test ions in background ions whose Maxwellian is distorted by their heat flux:
the Fokker–Planck operator of Homma & Hatayama (2014, Contrib. Plasma Phys. 54,
394). It contains the thermal force from parallel and perpendicular
temperature gradients. The applet `i_option = 16` follows test ions with this
operator in a homogeneous plasma, in a slab and in GORILLA's tokamak geometry,
optionally with the Pfirsch–Schlüter background flows and heat flux of Homma
et al. (2016, Nucl. Fusion 56, 036009). Existing applets and `stost` are
unchanged.

## 1. Model

Test ion `a` (`m_a`, `q_a`) in background ions `b` (`m_b`, `q_b`, `n_b`,
`T_b`, flow `u_b`). With `w = v − u_b` and `x̃ = w/sqrt(2T_b/m_b)` the
background distribution is Homma's Eq. (1):

    f_b = f_M [1 + (2 m_b/(5 n_b T_b²)) (x̃² − 5/2) q·w]

with the classical heat flux printed below it, all three terms:

    q = −κ_∥ ∇_∥T_b + κ_∧ b×∇_⊥T_b − κ_⊥ ∇_⊥T_b
    κ_∥ = 3.9 n_b T_b τ_b/m_b,  κ_∧ = 5 n_b T_b/(2 m_b Ω_b),  κ_⊥ = n_b T_b/(m_b Ω_b² τ_b)
    τ_b = 12 π^{3/2} ε0² m_b^{1/2} T_b^{3/2}/(n_b q_b⁴ ln Λ)

The operator is used in Itô form, `dv = A dt + B dW`, `2D = B Bᵀ`, with

    A = Γ (1 + m_a/m_b) ∇_v H,   D = (Γ/2) ∇_v∇_v G,   Γ = q_a² q_b² ln Λ/(4π ε0² m_a²)

and the Rosenbluth potentials `H`, `G` of `f_b`. `A = A^(M) + A^(T)` and
`D = D^(M) + D^(T)` split into the Maxwellian part and the part linear in `q`
(Homma's Eqs. (2), (5), (6)).

## 2. Derivation: `DERIVATIONS/`

- `homma_hatayama_proofs.wl` (by hand, about 3 min) computes `H` and `G` of
  Eq. (1) (ℓ = 0 and ℓ = 1 Legendre parts), forms `A` and `D`, proves that the
  scalar kernel functions of `homma_hatayama_common.wl` reproduce Eqs. (2),
  (5), (6) including all prefactors, that their small-speed series has
  converged at the switch, and the Maxwellian average of the thermal force.
- `homma_hatayama.wl` (about 6 s) generates from the proved functions
  - `SRC/homma_series_coefficients.inc`: the series in `w = x̃²` used below
    `x̃ = 1/2`, where the closed forms cancel catastrophically;
  - `TESTS/homma_reference_values.inc`: reference values for the unit tests
    (coefficients, thermal-force moments over test distributions, first-order
    drifts of a test Maxwellian), 18 digits.

Wolfram Language is needed only to regenerate these files. The CTest
`homma_derivation_current`, registered only where `math` is found, checks
that the committed files are current.

## 3. Collision kernel: `SRC/homma_collision_mod.f90`

A standalone module, independent of the GORILLA state and of the unit system
(`homma_units_t` carries the two factors in which SI and Gaussian units
differ).

- `homma_heat_flux`: the heat flux above.
- `homma_local_setup`, `homma_coefficients`, `homma_coefficients_split`:
  prefactors and the Cartesian `A`, `D`, summed over background species.
- `homma_kick`: Euler–Maruyama step `dv = A dt + L xi sqrt(dt)`, `L Lᵀ = 2D`
  (Cholesky of the total `D`; `D^(T)` alone is not positive definite).
  `xi` needs zero mean and unit variance only. Failures (`ierr`) are counted
  by the caller, not repaired.
- `homma_linear_profile_t`, `homma_local_at`: background with `T`, `n` linear
  in space and an additional uniform heat flux (`heat_flux_add`).
- `homma_gc_step`: the guiding-centre collision step (§4).
- `homma_ps_background`: Pfirsch–Schlüter flows and heat flux (§7).

The explicit friction step heats: a Maxwellian at `T_b` settles at
`T_eff ≈ T_b (1 + 0.5 Δt/τ_s)`. Steps of `Δt ≤ 0.01–0.02 τ_s` keep this
below 1 %.

## 4. Guiding-centre collision step

GORILLA has no gyrophase. A collision at guiding centre `X` with
`(v_∥, v_⊥)`:

1. Draw a gyrophase `φ ~ U[0, 2π)`, `v = v_∥ b + v_⊥ (cos φ e₁ + sin φ e₂)`.
2. Evaluate the background at the particle `X + ρ`, `ρ = b×v/Ω_a`
   (`collision_background_at = 'gyro_orbit'`, default), or at `X`
   (`'guiding_centre'`).
3. Kick `v' = v + Δv` (`homma_kick`), `v_∥' = v'·b`, `v_⊥' = |v' − v_∥' b|`.
4. Shift the guiding centre by `ΔX = −b×Δv/Ω_a` at fixed particle position.

The mean step contains the parallel friction and thermal force, the F×B drift
`⟨F^∇T⟩_⊥ × b/(q_a B)` of the gyro-averaged thermal force and, with the
background at `X + ρ`, the friction drift `(∂ν/∂T_b) v_⊥²/(2Ω_a²) ∇_⊥T_b`
(`A^(M) = −ν v`). The latter is of the same order as the thermal drift (for
W1+ in H+ as large), so collisions must be evaluated at the particle. The
fluctuating part of `ΔX` gives classical diffusion. Beyond first order in
`∇T`, the spreading cloud samples `T(x)` (relative `(∇T)²` corrections).

`boole_collision_shift = .false.` skips step 4: velocity-only collisions as in
GORILLA's other collision operators (no perpendicular thermal force).

## 5. Applet `i_option = 16`: `SRC/thermal_force/`

Input `thermal_force.inp`, namelist `&thermal_force_nml`
(`thermal_force_settings_mod.f90`, units in the names: CGS, eV, amu).

| entry | meaning |
|---|---|
| `driver` | `'velocity'`, `'slab'`, `'tokamak'` |
| `orbit_model` | slab: `'guiding_centre'` or `'full_orbit'` |
| `boole_collision_shift` | guiding-centre shift on (default) or off |
| `collision_background_at` | `'gyro_orbit'` (default) or `'guiding_centre'` |
| `test_mass_amu`, `test_charge_number` | test ion |
| `background_mass_amu`, `background_charge_number` | one background ion species |
| `density_cm3`, `temperature_ev`, `flow_cm_s`, `grad_temperature_ev_cm` | background (velocity, slab, tokamak `'linear'`) |
| `coulomb_log`, `heat_flux_model` | `ln Λ`; `'homma2014'` or `'none'` |
| `b_gauss` | field of the velocity and slab drivers |
| `test_distribution`, `test_temperature_*_ev`, `test_drift_cm_s` | `'maxwellian'` or `'drifting_bimaxwellian'` |
| `start_x_cm`, `start_distribution` | start point; tokamak: `'point'` or `'poloidal_circle'` |
| `background_profile`, `profile_dir` | tokamak: `'linear'`, `'flux'`, `'flux_frozen'` (§6) |
| `background_flows`, `ps_geometry` | tokamak: Pfirsch–Schlüter background (§7) |
| `dt_coll_over_tau_s` | collision step, `τ_s` at `v = sqrt(3T_b/m_a)` |
| `output_time_unit`, `output_times` | `'tau_s'` or `'gyro'` (`Ω_a t`) |
| `boole_gyration` | velocity driver: gyration between kicks |
| `boole_control_run` | also follow the ions with `∇T = 0` and the same random numbers |
| `n_particles`, `seed` | Monte Carlo size; one random stream per ion |
| `output_file`, `n_trajectories`, `trajectory_dt_gyro`, `trajectory_file` | outputs |

**Drivers.**
- `'velocity'`: homogeneous plasma, Cartesian velocities, kicks with the
  background at `start_x_cm` and exact gyration in between with symmetric
  splitting (half a gyration, the kick, the other half).
- `'slab'`: uniform `B`, linear `T`. Collisions on the fixed grid
  `t_n = n Δt`; output times sample the exact free motion in between.
  `'full_orbit'` (Cartesian kick at the particle, exact helix in between)
  checks the guiding-centre model; it needs `Ω_a Δt ≲ 1`, otherwise kicks and
  gyration alias. All ions start at one point, which correlates gyrophase and
  position for about 2 `τ_s`.
- `'tokamak'`: GORILLA guiding-centre orbits on the tetrahedral mesh,
  cylindrical coordinates (`coord_system = 1`). After `initialize_gorilla` the
  test species (mass, charge, `cm_over_e`) is set and the pusher
  precomputation redone. At a collision, `b` and `|B|` come from the mesh
  (covariant `h_k`, `bmod_func`), `homma_gc_step` runs in the local frame
  `(R, 0, Z)`, and the shift moves the guiding centre with
  `displace_by_straight_line` to the exact target point (`cylindrical_step`;
  the linear map `(ΔR, ΔX_φ/R, ΔZ)` would drop `ΔX_φ²/(2R)`). Between
  collisions `push_within_tetrahedron` integrates the orbit and counts
  periodic φ crossings. Lost ions are counted and frozen.

**Reused GORILLA/APPLETS code.** Random streams per ion
(`initialise_seed_for_marker`), kicks with `getran`, initial Maxwellians from
`maxwellian_from_uniforms`, ion placement with `place_particle_on_grid`,
profiles from `profile_data_mod`, the fluxtube-volume pusher for ⟨B²⟩ (§7).

**Output.** Per output time and run (gradient, control, difference): mean
position (slab, tokamak) or velocity moments (velocity driver) with standard
errors, the flux label `s` and the minor radius `r` (tokamak), kernel failures
and lost ions in the header.

## 6. Flux-surface profiles (tokamak driver)

- `'flux'`: `n_i(s)`, `T_i(s)` from `profile_dir` (`n.dat`, `Ti.dat`,
  `Te.dat`, `Er.dat`) on the `flux_functions.dat` that GORILLA writes, `s`
  from the mesh poloidal flux `A_φ`. At a collision the profiles are expanded
  linearly about the guiding centre, gradients `(d/ds)(ds/dψ) ∇ψ`.
- `'flux_frozen'`: `n_i`, `T_i` and `dn_i/dr`, `dT_i/dr` taken on the start
  surface and used everywhere, the gradients along `∇r`; they then act only
  through the heat flux and the flows. Requires collisions at `X`.
- In both, the gradients are projected perpendicular to `b`. Flux functions
  have no parallel gradient, but on the mesh `∇ψ` and `b` are not exactly
  perpendicular inside a tetrahedron, and `κ_∥/κ_∧ ~ Ω_b τ_b` (about 10⁴)
  would turn the residue into a parallel heat flux as large as the
  diamagnetic one.
- `start_distribution = 'poloidal_circle'`: ions uniform in the poloidal angle
  on the circle about the magnetic axis through `start_x_cm`.

## 7. Pfirsch–Schlüter background (tokamak driver)

`background_flows = 'pfirsch_schlueter'` gives the background ions at the
guiding centre (Homma et al. 2016, Eqs. 12, 16, 17)

    u   = B×∇p/(n e B²) − (I/(n e B)) dp/dψ (1 − B²/⟨B²⟩) b
    q_∥ = −(5 p I/(2 e B)) dT/dψ (1 − B²/⟨B²⟩) b

with `B = I∇φ + ∇φ×∇ψ`; `q_∥` is added to the classical heat flux, whose `κ_∧`
term is the diamagnetic heat flux. `I d/dψ` is evaluated as
`B_φ (e_φ×∇f)·B_p/B_p²`, so the sign convention of `ψ` does not enter. Flow
and `q_∥` are uniform over the gyro orbit (their variation across `ρ` is
second order). The control run (`∇T = 0`) keeps the density-gradient parts.

- `⟨B²⟩(s)` (`thermal_force_flux_average_mod`): one poloidal turn of a field
  line per flux surface (64 start points on the outboard midplane), with the
  fluxtube volume `dl/B` of `fluxtv_pusher_mod` in GORILLA's field-line mode;
  GORILLA is initialised twice (field lines, then orbits). Table in
  `thermal_force_b2_average.dat`. Needs the magnetic axis (`grid_kind` 2, 4, 5).
- `ps_geometry = 'large_aspect_ratio'` replaces `1 − B²/⟨B²⟩` by
  `2 (R − R_axis)/R_axis` (Homma's Eqs. 28, 29).
- `'ps_flow_only'`, `'ps_heat_flux_only'` keep only the flows or only `q_∥`.
- Assumptions (Homma 2016 Sec. 2.1): no electrostatic field (the run stops
  for `eps_Phi ≠ 0`, electric noise, strong-field terms or a nonzero `Er.dat`),
  axisymmetry (stops for noise, helical or MEPHIT perturbations), steady state
  without sources, background ions in the Pfirsch–Schlüter regime, and
  `⟨B·u⟩ = ⟨B·q⟩ = 0`. The last one omits the flux-function parts
  `K(ψ) B/n`, `L(ψ) B` that parallel viscosity sets in a real plasma.

## 8. Tests (`TESTS/`)

| test | content |
|---|---|
| `homma_coefficients` | coefficients and thermal-force moments against `homma_reference_values.inc`; `Σ_j ∂d_ij/∂u_j = 2 a_i`; continuity at the series switch; positivity of `D` |
| `stost_cartesian` | the existing `coleff` in Cartesian form against the Maxwellian reference coefficients |
| `homma_kick` | Cholesky; mean guiding-centre step against the first-order drifts; sample mean and covariance of `Δv` and `ΔX` |
| `homma_ps_background` | analytic circular field: `∇·(n u) = 0`, `∇·(q_∧ + q_∥) = 0`, `⟨B·u⟩ = ⟨B·q_∥⟩ = 0`, Homma's Eqs. 28, 29 at large aspect ratio |
| `homma_derivation_current` | the generated includes are current (only with `math`) |
| `thermal_force_geometry` | `cylindrical_step` against Cartesian geometry |
| `thermal_force_velocity` | equilibrium of a Maxwellian; initial thermal acceleration along and across `b` |
| `thermal_force_slab` | drift of both orbit models against the first-order drifts |
| `thermal_force_tokamak` | drift in a nearly straight torus with and without the collision shift; flux-surface profiles; periodic φ crossings |
| `thermal_force_ps_background` | ⟨B²⟩ against the analytic average; the electric-field stops; `'flux_frozen'` with `'poloidal_circle'` |
