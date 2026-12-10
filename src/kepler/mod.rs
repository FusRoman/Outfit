//! # Universal-variable two-body propagation
//!
//! This module implements the **universal-variable** formulation of the
//! two-body problem. It propagates Cartesian states, optionally with their
//! analytical state transition matrix, and applies a **Lagrange f–g**
//! velocity correction between two position epochs.
//!
//! It provides:
//! - An **orbit classifier** [`OrbitType`](crate::kepler::OrbitType) from the sign of the energy parameter `α`,
//! - A compact container of **universal Kepler inputs** [`UniversalKeplerParams`](crate::kepler::UniversalKeplerParams),
//! - A numerically robust evaluation of the **Stumpff-like functions**
//!   `s0..s3` via [`s_funct`](crate::kepler::s_funct),
//! - **Preliminary estimates** of the universal anomaly ψ for elliptic and
//!   hyperbolic orbits ([`prelim_elliptic`](crate::kepler::prelim_elliptic), [`prelim_hyperbolic`](crate::kepler::prelim_hyperbolic),
//!   dispatched by [`prelim_kepuni`](crate::kepler::UniversalKeplerParams::prelim_kepuni)),
//! - **Universal Kepler solvers** returning ψ and `(s0, s1, s2, s3)`:
//!   Newton–Raphson ([`solve_kepuni`](crate::kepler::solve_kepuni)), Brent–Dekker, or Newton with
//!   Brent–Dekker fallback, selected by [`SolverKind`](crate::kepler::SolverKind),
//! - **State propagation** [`propagate_universal`](crate::kepler::propagate_universal), and its variants returning the
//!   analytical state transition matrix
//!   ([`propagate_universal_with_stm`](crate::kepler::propagate_universal_with_stm),
//!   [`propagate_universal_with_position_partials`](crate::kepler::propagate_universal_with_position_partials)),
//! - A **velocity correction** routine [`velocity_correction`](crate::kepler::velocity_correction) that computes
//!   `(v₂_corrected, f, g)` from two position vectors and an initial velocity.
//!
//! ## Units & Conventions
//! ----------------------
//! - Distance: **AU**
//! - Time: **days**
//! - Velocity: **AU/day**
//! - Gravitational parameter: `μ = GAUSS_GRAV²` (AU³/day²)
//! - Angles: **radians** (normalized with [`principal_angle`](crate::kepler::principal_angle))
//! - Energy parameter: `α = (v₀² − 2μ/r₀) / μ = 2E/μ = −1/a` (1/AU), where `E`
//!   is the specific orbital energy and `a` the semi-major axis. `α < 0` for
//!   ellipses, `α > 0` for hyperbolas.
//! - Radial-velocity proxy: `σ₀ = (r₀ · v₀) / √μ` (AU^½).
//! - Universal anomaly: `ψ` (AU^½).
//!
//! The module uses `nalgebra::Vector3<f64>` for state vectors.
//!
//! ## Mathematical Background
//! --------------------------
//! The Stumpff-like functions are the series
//!
//! ```text
//! s_k(ψ, α) = Σ_{j ≥ 0} α^j ψ^(k+2j) / (k+2j)!
//! ```
//!
//! They satisfy, for any `(ψ, α)`,
//!
//! ```text
//! s₀ = 1 + α s₂        s₁ = ψ + α s₃        ds_k/dψ = s_(k−1)
//! ```
//!
//! The universal Kepler equation for a time of flight `Δt` reads
//!
//! ```text
//! r₀ s₁(ψ, α) + σ₀ s₂(ψ, α) + s₃(ψ, α) = √μ Δt
//! ```
//!
//! Once ψ is known, the propagated distance and the Lagrange coefficients are
//!
//! ```text
//! r₁ = r₀ s₀ + σ₀ s₁ + s₂
//! f  = 1 − s₂ / r₀          g  = Δt − s₃ / √μ = (r₀ s₁ + σ₀ s₂) / √μ
//! ḟ  = −√μ s₁ / (r₀ r₁)     ġ  = 1 − s₂ / r₁
//! ```
//!
//! and `r₁ = f r₀ + g v₀`, `v₁ = ḟ r₀ + ġ v₀`.
//!
//! ## Numerical Strategy
//! ---------------------
//! - [`s_funct`](crate::kepler::s_funct) evaluates `(s0..s3)` either by **power series** when
//!   `|β| = |α ψ²|` is small, or by **half-angle reduction + duplication**
//!   when `|β|` is large, to avoid divergence.
//! - [`prelim_elliptic`](crate::kepler::prelim_elliptic) and [`prelim_hyperbolic`](crate::kepler::prelim_hyperbolic) build initial guesses
//!   for ψ from the classical eccentric/hyperbolic anomalies, with Newton
//!   steps and sign handling from the radial motion (`σ₀`).
//! - [`solve_kepuni`](crate::kepler::solve_kepuni) refines ψ with **Newton–Raphson**, includes sign-change
//!   damping, and rejects obviously unstable configurations.
//! - **Parabolic motion (`α = 0`)** is **not supported**.
//!
//! ## API Overview
//! ---------------
//! - [`OrbitType`](crate::kepler::OrbitType): classify orbit from `α`.
//! - [`UniversalKeplerParams`](crate::kepler::UniversalKeplerParams): bundle of inputs `(dt, r0, sig0, mu, alpha, e0)` and solver choice.
//! - [`s_funct`](crate::kepler::s_funct): compute `(s0, s1, s2, s3)`.
//! - [`principal_angle`](crate::kepler::principal_angle), [`angle_diff`](crate::kepler::angle_diff): angle normalization helpers.
//! - [`prelim_kepuni`](crate::kepler::UniversalKeplerParams::prelim_kepuni): dispatch to [`prelim_elliptic`](crate::kepler::prelim_elliptic) / [`prelim_hyperbolic`](crate::kepler::prelim_hyperbolic) for a ψ guess.
//! - [`solve_kepuni`](crate::kepler::solve_kepuni): Newton–Raphson universal Kepler solver → [`UniversalKeplerSolution`](crate::kepler::UniversalKeplerSolution).
//! - [`velocity_correction`](crate::kepler::velocity_correction): apply f–g to update velocity `(v₂_corrected, f, g)`.
//! - [`propagate_universal`](crate::kepler::propagate_universal): propagate a Cartesian state `(r, v)` between two epochs.
//! - [`propagate_universal_with_stm`](crate::kepler::propagate_universal_with_stm): same propagation, plus the analytical 6×6 state transition matrix `∂(r₁, v₁)/∂(r₀, v₀)`.
//! - [`propagate_universal_with_position_partials`](crate::kepler::propagate_universal_with_position_partials): same propagation, plus the position rows `∂r₁/∂(r₀, v₀)` only.
//!
//! ## Error Handling
//! -----------------
//! - The low-level routines [`prelim_kepuni`](crate::kepler::UniversalKeplerParams::prelim_kepuni) and
//!   [`solve_kepuni`](crate::kepler::solve_kepuni) return `None` for a parabolic orbit (`α = 0`) or
//!   when they do not converge.
//! - [`UniversalKeplerParams::solve`](crate::kepler::UniversalKeplerParams::solve) and the propagation functions
//!   return `Result<…, OutfitError>`; they fail on a parabolic orbit, a
//!   non-converging solver, a zero initial position or a degenerate
//!   propagated distance.
//! - [`velocity_correction`](crate::kepler::velocity_correction) returns `Result<…, OutfitError>` and can fail when:
//!   - the upstream [`eccentricity_control`](crate::orb_elem::eccentricity_control) rejects the orbit (e.g., zero angular momentum,
//!     perihelion/eccentricity bounds), or
//!   - the universal Kepler solver does not converge.
//!
//! ## Testing & Invariants
//! -----------------------
//! The test suite covers:
//! - **Analytical limits:** `α = 0`, `ψ = 0`, symmetry in `ψ`,
//! - **Large |β|** branch consistency,
//! - **Residual checks:** `r₀ s₁ + σ₀ s₂ + s₃ − √μ Δt ≈ 0`,
//! - **Conservation laws** (energy, angular momentum, Lagrange identity) and
//!   round trips of the propagation,
//! - **State transition matrix** against finite differences, composition,
//!   inverse and symplecticity,
//! - **Property-based tests** over wide parameter ranges,
//! - **“Real data”** vectors to guard against regressions.
//!
//! ## Performance Notes
//! --------------------
//! - The routines are allocation-free and deterministic in `f64`.
//! - Tolerances default to `𝒪(ε)` with small safety factors; tune via
//!   [`SolverParams::convergency`](crate::kepler::SolverParams::convergency) when necessary.
//! - For extremely large time steps or highly hyperbolic cases, consider
//!   scaling states and/or tightening tolerances.
//!
//! ## Examples
//! -----------
//! ### Solve universal Kepler for ψ and Stumpff functions
//! ```rust
//! use outfit::kepler::{UniversalKeplerParams, solve_kepuni, UniversalKeplerSolution, SolverType};
//!
//! let params = UniversalKeplerParams {
//!     dt: 0.25,          // days
//!     r0: 1.0,           // AU
//!     sig0: 0.0,         // (r0 · v0) / sqrt(mu), AU^1/2
//!     mu: 0.00029591220828559115, // GAUSS_GRAV^2
//!     alpha: -1.0,       // -1/a: elliptic, a = 1 AU
//!     e0: 0.0,           // r0 = a and sig0 = 0: circular orbit
//!     solver_type: SolverType::default()
//! };
//!
//! let kepler_solution: UniversalKeplerSolution = solve_kepuni(&params)
//!     .expect("converged");
//! // Use (psi, s0..s3) to build f, g or propagate state.
//! ```
//!
//! ### Apply f–g velocity correction between two position epochs
//! ```rust
//! use nalgebra::Vector3;
//! use outfit::kepler::velocity_correction;
//!
//! let x1 = Vector3::new(1.0, 0.0, 0.0);   // r(t1) in AU
//! let x2 = Vector3::new(1.1, 0.0, 0.0);   // r(t2) in AU
//! let v2 = Vector3::new(0.0, 0.017, 0.0); // v(t2) in AU/day
//! let dt = 1.0;                           // t2 - t1 in days
//!
//! let correction = velocity_correction(&x1, &x2, &v2, dt, 5.0, 0.9, 1e-12)?;
//! // correction.velocity is the corrected velocity at t2; correction.f and
//! // correction.g are the Lagrange coefficients.
//! # Ok::<(), outfit::outfit_errors::OutfitError>(())
//! ```
//!
//! ## See also
//! ------------
//! * [`velocity_correction`](crate::kepler::velocity_correction) – Lagrange‑based velocity update.
//! * [`solve_kepuni`](crate::kepler::solve_kepuni) – Universal Kepler solver returning (ψ, s0..s3).
//! * [`prelim_elliptic`](crate::kepler::prelim_elliptic), [`prelim_hyperbolic`](crate::kepler::prelim_hyperbolic), [`prelim_kepuni`](crate::kepler::UniversalKeplerParams::prelim_kepuni) – Initial guesses for ψ.
//! * [`s_funct`](crate::kepler::s_funct) – Stumpff‑like functions and invariants.
//! * [`eccentricity_control`](crate::orb_elem::eccentricity_control) – Eccentricity and energy checks.
//! * [`GAUSS_GRAV`](crate::constants::GAUSS_GRAV), [`DPI`](crate::constants::DPI) – Constants.

mod angles;
mod brent_dekker_solver;
mod initial_state;
mod kepler_equation;
mod lagrange;
mod newton_solver;
mod orbit_type;
mod params;
mod prelim_kepler;
mod propagation;
mod state_transition;
mod stumpff;
#[cfg(test)]
mod test_fixtures;
mod universal_kepler_solution;
mod velocity;

pub use angles::{angle_diff, principal_angle};
pub use newton_solver::{solve_kepuni, solve_kepuni_with_guess};
pub use orbit_type::OrbitType;
pub use params::{SolverKind, SolverParams, SolverType, UniversalKeplerParams};
pub use prelim_kepler::prelim_elliptic::prelim_elliptic;
pub use prelim_kepler::prelim_hyperbolic::prelim_hyperbolic;
pub use prelim_kepler::prelim_parabolic::ParabolicPrelimMethod;
pub use propagation::{propagate_universal, UniversalPropagResult};
pub use state_transition::{
    propagate_universal_with_position_partials, propagate_universal_with_stm,
    UniversalPropagPositionPartialsResult, UniversalPropagStmResult,
};
pub use stumpff::s_funct;
pub use universal_kepler_solution::UniversalKeplerSolution;
pub use velocity::{velocity_correction, velocity_correction_with_guess, VelocityCorrection};
