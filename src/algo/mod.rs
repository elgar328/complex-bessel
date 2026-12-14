//! Internal algorithm modules for Bessel function computation.
//!
//! These modules implement the core numerical routines from Amos Algorithm 644.
//! All functions are `pub(crate)` — they are not part of the public API.
//!
//! # Return value convention
//!
//! Routines that can fail return `Result<_, Error>`: Fortran's negative
//! `NZ`/`NW` sentinels become [`Error::Overflow`](crate::Error::Overflow)
//! (-1) and [`Error::ConvergenceFailure`](crate::Error::ConvergenceFailure)
//! (-2). On success they return `nz: usize`, the number of output components
//! set to zero by underflow (`zuoik`: the number of trailing components it
//! zeroed; `zuni1`/`zuni2`/`zbuni`: `UniOutput` with `nz` and `nlast`), or
//! `()` when no component can underflow (`zasyi`, `zmlri`, `zwrsk`). The
//! upper-interface functions (`zbesj`, `zbesy`, etc.) return the public
//! `Result<(usize, Accuracy), Error>`.
//!
//! One routine keeps a signed count: in `zseri` a negative `nz` means that
//! `|nz|` trailing components underflowed while |z²/4| is too large for the
//! series to finish the rest, which `zbinu` then computes. `zkscl` cannot
//! fail and returns a plain `usize`.
//!
//! # Clippy suppressions
//!
//! Most algorithm modules carry module-level `#![allow(...)]` attributes:
//!
//! - `clippy::excessive_precision` / `clippy::approx_constant` — Fortran DATA
//!   constants are transcribed at full f64 precision for 1:1 traceability against
//!   zbsubs.f. Letting clippy round them would silently break verification.
//! - `clippy::too_many_arguments` — internal functions mirror Fortran subroutine
//!   signatures (often 8–12 parameters). Restructuring would obscure the
//!   correspondence with the reference implementation.

pub(crate) mod constants;

// K function core path
pub(crate) mod bknu;
pub(crate) mod gamln;
pub(crate) mod kscl;
pub(crate) mod s1s2;
pub(crate) mod shch;
pub(crate) mod uchk;

// H function + Wronskian
pub(crate) mod rati;
pub(crate) mod wrsk;

// I, J, Y + analytic continuation
pub(crate) mod acon;
pub(crate) mod asyi;
pub(crate) mod binu;
pub(crate) mod mlri;
pub(crate) mod seri;
pub(crate) mod uoik;

// Region 1 uniform asymptotic
pub(crate) mod uni1;
pub(crate) mod unik;
pub(crate) mod unk1;

// Airy analytic continuation helper
pub(crate) mod acai;

// Region 2 uniform asymptotic + dispatchers
pub(crate) mod buni;
pub(crate) mod bunk;
pub(crate) mod unhj;
pub(crate) mod uni2;
pub(crate) mod unk2;
