//! Pure Rust implementation of complex Bessel functions based on Amos Algorithm 644 (ACM TOMS 644).
//!
//! # Features
//!
//! - **f32 & f64** — all functions accept `Complex<f64>` or `Complex<f32>`
//! - **Complete function set** — J, Y, I, K, H<sup>(1)</sup>, H<sup>(2)</sup>, Ai, Ai′, Bi, Bi′
//! - **Consecutive orders** — `_seq` and `_seq_into` variants evaluate at orders ν, ν+1, …, ν+n−1 in one call
//! - **Exponential scaling** — `_scaled` variants prevent overflow/underflow
//! - **Negative orders** — supports ν < 0 via DLMF reflection formulas (not in Amos)
//! - **`no_std`** — no allocator needed; only the `Vec`-returning `_seq` variants require `std`
//!
//! # Quick start
//!
//! ```
//! use complex_bessel::*; // includes Complex, re-exported from num-complex
//!
//! let z = Complex::new(1.0, 2.0);
//!
//! let j = besselj(0.5, z).unwrap();
//! let k = besselk(1.0, z).unwrap();
//! let h = hankel1(0.0, z).unwrap();
//!
//! // Scaled versions prevent overflow/underflow
//! let k_scaled = besselk_scaled(1.0, z).unwrap();
//!
//! // Airy functions
//! let ai = airy(z).unwrap();
//! let ai_prime = airyprime(z).unwrap();
//! ```
//!
//! # Functions
//!
//! | Function | Description | Scaled variant returns |
//! |----------|-------------|------------------------|
//! | [`besselj`]`(ν, z)`<br>[`besselj_scaled`]`(ν, z)`<br>[`besselj_seq`]`(ν, z, scaling, n)`<br>[`besselj_seq_into`]`(ν, z, scaling, out)` | J<sub>ν</sub>(z), Bessel first kind | exp(−\|Im(z)\|) · J<sub>ν</sub>(z) |
//! | [`bessely`]`(ν, z)`<br>[`bessely_scaled`]`(ν, z)`<br>[`bessely_seq`]`(ν, z, scaling, n)`<br>[`bessely_seq_into`]`(ν, z, scaling, out)` | Y<sub>ν</sub>(z), Bessel second kind | exp(−\|Im(z)\|) · Y<sub>ν</sub>(z) |
//! | [`besseli`]`(ν, z)`<br>[`besseli_scaled`]`(ν, z)`<br>[`besseli_seq`]`(ν, z, scaling, n)`<br>[`besseli_seq_into`]`(ν, z, scaling, out)` | I<sub>ν</sub>(z), modified first kind | exp(−\|Re(z)\|) · I<sub>ν</sub>(z) |
//! | [`besselk`]`(ν, z)`<br>[`besselk_scaled`]`(ν, z)`<br>[`besselk_seq`]`(ν, z, scaling, n)`<br>[`besselk_seq_into`]`(ν, z, scaling, out)` | K<sub>ν</sub>(z), modified second kind | exp(z) · K<sub>ν</sub>(z) |
//! | [`hankel1`]`(ν, z)`<br>[`hankel1_scaled`]`(ν, z)`<br>[`hankel1_seq`]`(ν, z, scaling, n)`<br>[`hankel1_seq_into`]`(ν, z, scaling, out)` | H<sub>ν</sub><sup>(1)</sup>(z), Hankel first kind | exp(−iz) · H<sub>ν</sub><sup>(1)</sup>(z) |
//! | [`hankel2`]`(ν, z)`<br>[`hankel2_scaled`]`(ν, z)`<br>[`hankel2_seq`]`(ν, z, scaling, n)`<br>[`hankel2_seq_into`]`(ν, z, scaling, out)` | H<sub>ν</sub><sup>(2)</sup>(z), Hankel second kind | exp(iz) · H<sub>ν</sub><sup>(2)</sup>(z) |
//! | [`airy`]`(z)`<br>[`airy_scaled`]`(z)`<br>[`airy_raw`]`(z, scaling)` | Ai(z), Airy first kind | exp(ζ) · Ai(z) |
//! | [`airyprime`]`(z)`<br>[`airyprime_scaled`]`(z)`<br>[`airyprime_raw`]`(z, scaling)` | Ai′(z), derivative of Airy first kind | exp(ζ) · Ai′(z) |
//! | [`biry`]`(z)`<br>[`biry_scaled`]`(z)`<br>[`biry_raw`]`(z, scaling)` | Bi(z), Airy second kind | exp(−\|Re(ζ)\|) · Bi(z) |
//! | [`biryprime`]`(z)`<br>[`biryprime_scaled`]`(z)`<br>[`biryprime_raw`]`(z, scaling)` | Bi′(z), derivative of Airy second kind | exp(−\|Re(ζ)\|) · Bi′(z) |
//!
//! where ζ = (2/3) z√z.
//!
//! Functions with a branch cut along the negative real axis (J and I of
//! non-integer order, Y, K, H, and the factor exp(ζ) of the scaled Ai and Ai′)
//! take their values there from above the cut (arg z = π), as in Amos: an
//! imaginary part of −0 is treated like +0.
//!
//! ## Exponential scaling
//!
//! Each `_scaled` variant multiplies the result by an exponential factor that
//! cancels the asymptotic growth (or decay), keeping values in a representable
//! floating-point range. The exact factor is listed in the "Scaled variant
//! returns" column above. Use scaled functions whenever the unscaled result
//! would overflow or underflow.
//!
//! The unscaled values leave the floating-point range once |Re(z)| (I, K) or
//! |Im(z)| (J, Y, H) exceeds about 700 for f64 or about 80 for f32, and the
//! Airy functions do so once |z| exceeds about 100 (f64) or 24 (f32).
//! Growing values then give [`Error::Overflow`]; decaying ones (K, H, Ai)
//! underflow to zero, counted in the `underflow_count` of the sequence
//! functions.
//!
//! # Negative orders
//!
//! All functions accept any real order, including negative values.
//! DLMF reflection formulas are applied automatically:
//!
//! - **J**: J<sub>−ν</sub>(z) = cos(νπ) J<sub>ν</sub>(z) − sin(νπ) Y<sub>ν</sub>(z) (DLMF 10.2.3)
//! - **Y**: Y<sub>−ν</sub>(z) = sin(νπ) J<sub>ν</sub>(z) + cos(νπ) Y<sub>ν</sub>(z) (DLMF 10.2.3)
//! - **I**: I<sub>−ν</sub>(z) = I<sub>ν</sub>(z) + (2/π) sin(νπ) K<sub>ν</sub>(z) (DLMF 10.27.2)
//! - **K**: K<sub>−ν</sub>(z) = K<sub>ν</sub>(z) (DLMF 10.27.3)
//! - **H<sup>(1)</sup>**: H<sup>(1)</sup><sub>−ν</sub>(z) = exp(νπi) H<sup>(1)</sup><sub>ν</sub>(z) (DLMF 10.4.6)
//! - **H<sup>(2)</sup>**: H<sup>(2)</sup><sub>−ν</sub>(z) = exp(−νπi) H<sup>(2)</sup><sub>ν</sub>(z) (DLMF 10.4.6)
//!
//! For integer orders, simplified identities are used (e.g., J<sub>−n</sub>(z) = (−1)<sup>n</sup> J<sub>n</sub>(z)).
//! For half-integer orders, cos(νπ) = 0, so only one function is computed:
//! J<sub>−ν</sub>(z) = −sin(νπ) Y<sub>ν</sub>(z) and Y<sub>−ν</sub>(z) = sin(νπ) J<sub>ν</sub>(z).
//!
//! # Accuracy on the axes
//!
//! Amos's algorithm is accurate normwise: the error is small relative to |f(z)|.
//! On the real and imaginary axes some values combine two real functions of
//! very different size, e.g. H<sup>(1)</sup><sub>ν</sub>(x) = J<sub>ν</sub>(x) + iY<sub>ν</sub>(x)
//! with J ≪ Y for x < ν, and Amos's small component can then be off entirely.
//! The crate recomputes such a component from the two real functions:
//!
//! - H<sup>(1)</sup>, H<sup>(2)</sup> on the positive and negative real axis
//! - Y on the negative real axis (also scaled)
//! - K on the imaginary axis
//! - H<sup>(2)</sup> on the positive and H<sup>(1)</sup> on the negative imaginary axis (also scaled)
//!
//! For Y and H<sup>(2)</sup> on the negative real axis this includes parts for
//! |ν| < x: Re Y<sub>ν</sub>(−x) = cos(νπ) Y<sub>ν</sub>(x) for orders close to a
//! half-integer, and, for |ν| < 18 next to their zeros, parts that are
//! Y<sub>|ν|</sub> alone: Re Y<sub>ν</sub>(−x) for ν ≥ 0, and parts at or close to
//! integer and half-integer orders, e.g. Im H<sup>(2)</sup><sub>n</sub>(−x) =
//! (−1)<sup>n+1</sup> Y<sub>n</sub>(x). J and Y are exactly real on the positive
//! real axis.
//!
//! A remaining limitation: in the other functions, a small component that is
//! a nearly vanishing cos(νπ) or sin(νπ) times one real function, for orders
//! close to an integer or a half-integer, is still only accurate relative to
//! |f(z)|; its relative error grows roughly like ε/|cos(νπ)| (or
//! ε/|sin(νπ)|). An example is Re J<sub>ν</sub>(−x) = cos(νπ) J<sub>ν</sub>(x).
//!
//! Only values exactly on an axis are recomputed. Near an axis (e.g.
//! Im z = 10⁻¹⁰·|z|) the same cancellation remains, becoming weaker the
//! farther z is from the axis, and the parts are accurate only relative to
//! |f(z)|, as in Amos.
//!
//! For f32, J<sub>ν</sub>(x) on the real axis with ν ≳ 10 and 35 ≲ x ≲ 45 errs
//! by up to about 7e-3·|H<sub>ν</sub>(x)|, as in Amos's single-precision CBESJ.
//!
//! # Function variants
//!
//! ## Consecutive orders
//!
//! The `_seq` variants ([`besselj_seq`], [`besselk_seq`], …) compute values at
//! consecutive orders ν, ν+1, …, ν+n−1 in a single call and return
//! a [`BesselResult`] that includes an [`Accuracy`] field.
//! The `_seq_into` variants ([`besselj_seq_into`], [`besselk_seq_into`], …)
//! write the sequence into a caller-provided slice and return a [`SeqInfo`]
//! with [`Accuracy`]; they never allocate.
//! The `_raw` Airy variants ([`airy_raw`], [`biry_raw`], …) similarly return
//! an [`AiryResult`] with [`Accuracy`].
//! All other functions return only the computed value without [`Accuracy`].
//!
//! **[`Accuracy`]:**
//!
//! | Status | Meaning |
//! |--------|---------|
//! | [`Normal`](Accuracy::Normal) | No significant precision loss detected |
//! | [`Reduced`](Accuracy::Reduced) | More than half of significant digits may be lost |
//!
//! [`Reduced`](Accuracy::Reduced) depends only on the arguments: for the Bessel
//! functions, it is returned when the larger of |z| and the largest |order| in
//! the sequence exceeds about 32768 (f64) or 2048 (f32); for the Airy
//! functions, when |z| exceeds about 1024 (f64) or 161 (f32). SciPy's Bessel
//! wrappers also silently discard the equivalent Amos IERR=3 flag by default.
//!
//! To check the accuracy status, use a `_seq`/`_seq_into` function (Bessel) or a
//! `_raw` function (Airy):
//!
//! ```
//! use complex_bessel::*;
//!
//! let z = Complex::new(1.0, 2.0);
//! let mut out = [Complex::new(0.0, 0.0); 1];
//! let info = besselk_seq_into(0.0, z, Scaling::Unscaled, &mut out).unwrap();
//! assert!(matches!(info.status, Accuracy::Normal));
//!
//! let result = airy_raw(z, Scaling::Unscaled).unwrap();
//! assert!(matches!(result.status, Accuracy::Normal));
//! ```
//!
//! # Error handling
//!
//! All functions return `Result<_, Error>`. The four error variants are:
//!
//! | Variant | Cause |
//! |---------|-------|
//! | [`InvalidInput`](Error::InvalidInput) | non-finite z or ν; z = 0 for K and H, for Y unless every order is a negative half-integer, and for J and I if any order is a negative non-integer; n = 0 (`_seq`) or empty `out` (`_seq_into`) |
//! | [`Overflow`](Error::Overflow) | \|z\| or the largest \|order\| too large (or \|z\| too small) for a finite result |
//! | [`TotalPrecisionLoss`](Error::TotalPrecisionLoss) | \|z\| or the largest \|order\| too large for meaningful computation |
//! | [`ConvergenceFailure`](Error::ConvergenceFailure) | internal algorithm did not converge |
//!
//! # Using without `std`
//!
//! Turn off the default `std` feature:
//!
//! ```toml
//! complex-bessel = { version = "0.5", default-features = false }
//! ```
//!
//! All functions except the six `_seq` variants (which return a `Vec`) remain
//! available, and none of them allocate. Math functions then come from `libm`
//! instead of the platform library.

#![warn(missing_docs)]
// Without `std`, the docs still link to the `std`-only `_seq` functions.
#![cfg_attr(not(feature = "std"), allow(rustdoc::broken_intra_doc_links))]
#![no_std]

#[cfg(feature = "std")]
extern crate alloc;
#[cfg(feature = "std")]
extern crate std;

pub(crate) mod airy;
pub(crate) mod algo;
pub(crate) mod axis;
pub(crate) mod besh;
pub(crate) mod besi;
pub(crate) mod besj;
pub(crate) mod besk;
pub(crate) mod besy;
pub(crate) mod machine;
pub(crate) mod types;
pub(crate) mod utils;

pub use machine::BesselFloat;
#[cfg(feature = "std")]
pub use types::BesselResult;
pub use types::{Accuracy, AiryResult, Error, Scaling, SeqInfo};

/// The complex number type of all arguments and results, re-exported from
/// [`num_complex`] so that depending on it directly is optional.
#[doc(no_inline)]
pub use num_complex::Complex;

use types::{AiryDerivative, HankelKind};
use utils::{Workspace, with_workspace};

// ── Helper: integer order detection ──

/// Check if `nu` is a finite integer (of either sign), including those
/// beyond the `i64` range.
#[inline]
fn is_integer<T: BesselFloat>(nu: T) -> bool {
    nu.is_finite() && nu == nu.floor()
}

// ── Element-wise reflection helpers (shared by single-value and _seq) ──

/// J_{-ν}(z) = cos(νπ)·J_ν(z) − sin(νπ)·Y_ν(z)  (DLMF 10.2.3)
#[inline]
fn reflect_j_element<T: BesselFloat>(order: T, j: Complex<T>, y: Complex<T>) -> Complex<T> {
    j * utils::cospi(order) - y * utils::sinpi(order)
}

/// Y_{-ν}(z) = sin(νπ)·J_ν(z) + cos(νπ)·Y_ν(z)  (DLMF 10.2.3)
#[inline]
fn reflect_y_element<T: BesselFloat>(order: T, j: Complex<T>, y: Complex<T>) -> Complex<T> {
    j * utils::sinpi(order) + y * utils::cospi(order)
}

/// I_{-ν}(z) = I_ν(z) + (2/π)·sin(νπ)·K_ν(z)  (DLMF 10.27.2)
/// `k_val` must already have scaling correction applied by the caller.
#[inline]
fn reflect_i_element<T: BesselFloat>(order: T, i_val: Complex<T>, k_val: Complex<T>) -> Complex<T> {
    let pi = T::from_f64(core::f64::consts::PI);
    let two = T::from_f64(2.0);
    utils::mul_add_scalar(k_val, two / pi * utils::sinpi(order), i_val)
}

/// H^(m)_{-ν}(z) = exp(±νπi)·H^(m)_ν(z)  (DLMF 10.4.6/7)
#[inline]
fn reflect_h_element<T: BesselFloat>(order: T, kind: HankelKind, h: Complex<T>) -> Complex<T> {
    let cos_nu_pi = utils::cospi(order);
    let sin_nu_pi = utils::sinpi(order);
    let rotation = match kind {
        HankelKind::First => Complex::new(cos_nu_pi, sin_nu_pi),
        HankelKind::Second => Complex::new(cos_nu_pi, -sin_nu_pi),
    };
    h * rotation
}

/// K for the I reflection formula, in the scaling of I: K itself when
/// unscaled, exp(-|Re z|)·K for `Scaling::Exponential`.
///
/// Amos's scaled K is exp(z)·K, so exp(-|Re z|)·K = exp(z)·K · exp(-i·Im z)
/// · [exp(-2·Re z) if Re z > 0]. For Re z > 0 that route overflows in
/// exp(z)·K although the wanted value is smaller than K, so unscaled K is
/// used instead. For Re z ≤ 0 the scaled K has the size of the wanted value,
/// but Amos's scaled K overflow test can fail where unscaled K succeeds
/// (e.g. ν = 900.3, z = −360, as in the Fortran ZBESK), so unscaled K is the
/// fallback there.
fn zbesk_for_i<T: BesselFloat>(
    z: Complex<T>,
    fnu: T,
    scaling: Scaling,
    y: &mut [Complex<T>],
) -> Result<(usize, Accuracy), Error> {
    if scaling == Scaling::Exponential && z.re <= T::zero() {
        match besk::zbesk(z, fnu, scaling, y) {
            Ok(r) => {
                let (sin_a, cos_a) = (-z.im).sin_cos();
                let rotation = Complex::new(cos_a, sin_a);
                for v in y.iter_mut() {
                    *v = *v * rotation;
                }
                return Ok(r);
            }
            Err(Error::Overflow) => {}
            Err(e) => return Err(e),
        }
    }
    let r = besk::zbesk(z, fnu, Scaling::Unscaled, y)?;
    if scaling == Scaling::Exponential {
        // Two factors exp(-|Re z|/2): exp(-|Re z|) alone is subnormal for
        // |Re z| > ~708 (f64) / ~87 (f32), where K·exp(-|Re z|) can still be
        // a normal number.
        let h = (-z.re.abs() * T::from_f64(0.5)).exp();
        for v in y.iter_mut() {
            *v = *v * h * h;
        }
    }
    Ok(r)
}

/// (-1)^n sign factor for integer order reflection. Integers beyond the
/// `i64` range are even (multiples of 2^11 in f64 and 2^40 in f32).
#[inline]
fn integer_sign<T: BesselFloat>(n: T) -> T {
    if n.to_i64().unwrap_or(0) % 2 == 0 {
        T::one()
    } else {
        -T::one()
    }
}

// ── Internal: compute with given scaling for negative order support ──

#[inline]
fn besselj_value<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
) -> Result<Complex<T>, Error> {
    let zero = T::zero();
    let czero = Complex::new(zero, zero);
    if nu >= zero {
        let mut y = [czero];
        besj::zbesj(z, nu, scaling, &mut y)?;
        return Ok(y[0]);
    }

    let abs_nu = nu.abs();

    // Integer shortcut: J_{-n}(z) = (-1)^n * J_n(z)
    if is_integer(abs_nu) {
        let mut y = [czero];
        besj::zbesj(z, abs_nu, scaling, &mut y)?;
        return Ok(y[0] * integer_sign(abs_nu));
    }

    // J_{−ν}(0) is infinite for non-integer ν. Checked before any Amos call,
    // which would report a huge |ν| as TotalPrecisionLoss first.
    if z == czero {
        return Err(Error::InvalidInput);
    }

    // Half-integer |ν|: cos(νπ) = 0, so J_ν is not needed
    if utils::cospi(abs_nu) == zero {
        let mut y_buf = [czero];
        besy::zbesy(z, abs_nu, scaling, &mut y_buf)?;
        return Ok(reflect_j_element(abs_nu, czero, y_buf[0]));
    }

    // General case: need both J and Y at positive |ν|
    let mut j_buf = [czero];
    let mut y_buf = [czero];
    besj::zbesj(z, abs_nu, scaling, &mut j_buf)?;
    besy::zbesy(z, abs_nu, scaling, &mut y_buf)?;

    Ok(reflect_j_element(abs_nu, j_buf[0], y_buf[0]))
}

#[inline]
fn bessely_value<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
) -> Result<Complex<T>, Error> {
    let zero = T::zero();
    let czero = Complex::new(zero, zero);
    if nu >= zero {
        let mut y = [czero];
        besy::zbesy(z, nu, scaling, &mut y)?;
        return Ok(y[0]);
    }

    let abs_nu = nu.abs();

    // Integer shortcut: Y_{-n}(z) = (-1)^n * Y_n(z)
    if is_integer(abs_nu) {
        let mut y = [czero];
        besy::zbesy(z, abs_nu, scaling, &mut y)?;
        return Ok(y[0] * integer_sign(abs_nu));
    }

    // Half-integer |ν|: cos(νπ) = 0, so Y_ν is not needed (it can overflow,
    // or be undefined at z = 0, where Y_{−ν} = ±J_ν is finite)
    if utils::cospi(abs_nu) == zero {
        let mut j_buf = [czero];
        besj::zbesj(z, abs_nu, scaling, &mut j_buf)?;
        return Ok(reflect_y_element(abs_nu, j_buf[0], czero));
    }

    // Y_{−ν}(0) is infinite here. Checked before J, which would report a
    // huge |ν| as TotalPrecisionLoss first.
    if z == czero {
        return Err(Error::InvalidInput);
    }

    // General case: need both J and Y at positive |ν|
    let mut j_buf = [czero];
    let mut y_buf = [czero];
    besj::zbesj(z, abs_nu, scaling, &mut j_buf)?;
    besy::zbesy(z, abs_nu, scaling, &mut y_buf)?;

    Ok(reflect_y_element(abs_nu, j_buf[0], y_buf[0]))
}

#[inline]
fn besseli_internal<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
) -> Result<Complex<T>, Error> {
    let zero = T::zero();
    let czero = Complex::new(zero, zero);
    if nu >= zero {
        let mut y = [czero];
        besi::zbesi(z, nu, scaling, &mut y)?;
        return Ok(y[0]);
    }

    let abs_nu = nu.abs();

    // Integer shortcut: I_{-n}(z) = I_n(z)
    if is_integer(abs_nu) {
        let mut y = [czero];
        besi::zbesi(z, abs_nu, scaling, &mut y)?;
        return Ok(y[0]);
    }

    // I_{−ν}(0) is infinite for non-integer ν. Checked before I, which would
    // report a huge |ν| as TotalPrecisionLoss first.
    if z == czero {
        return Err(Error::InvalidInput);
    }

    // General case: need both I and K at positive |ν|
    let mut i_buf = [czero];
    let mut k_buf = [czero];
    besi::zbesi(z, abs_nu, scaling, &mut i_buf)?;
    zbesk_for_i(z, abs_nu, scaling, &mut k_buf)?;

    Ok(reflect_i_element(abs_nu, i_buf[0], k_buf[0]))
}

#[inline]
fn besselk_value<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
) -> Result<Complex<T>, Error> {
    // K_{-ν}(z) = K_ν(z) (DLMF 10.27.3)
    let abs_nu = nu.abs();
    let zero = T::zero();
    let mut y = [Complex::new(zero, zero)];
    besk::zbesk(z, abs_nu, scaling, &mut y)?;
    Ok(y[0])
}

#[inline]
fn hankel_value<T: BesselFloat>(
    kind: HankelKind,
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
) -> Result<Complex<T>, Error> {
    let zero = T::zero();
    if nu >= zero {
        let mut y = [Complex::new(zero, zero)];
        besh::zbesh(z, nu, kind, scaling, &mut y)?;
        return Ok(y[0]);
    }

    let abs_nu = nu.abs();
    let mut y = [Complex::new(zero, zero)];
    besh::zbesh(z, abs_nu, kind, scaling, &mut y)?;

    Ok(reflect_h_element(abs_nu, kind, y[0]))
}

// The functions as computed by Amos (with the reflection formulas for ν < 0),
// then with the components on the axes made accurate (see `axis`).

#[inline]
fn besselj_internal<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
) -> Result<Complex<T>, Error> {
    Ok(axis::real_on_positive_axis(
        z,
        besselj_value(nu, z, scaling)?,
    ))
}

#[inline]
fn bessely_internal<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
) -> Result<Complex<T>, Error> {
    let v = axis::real_on_positive_axis(z, bessely_value(nu, z, scaling)?);
    Ok(axis::fix_single(axis::AxisFn::Y, nu, z, scaling, v))
}

#[inline]
fn besselk_internal<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
) -> Result<Complex<T>, Error> {
    let v = besselk_value(nu, z, scaling)?;
    Ok(axis::fix_single(axis::AxisFn::K, nu, z, scaling, v))
}

#[inline]
fn hankel_internal<T: BesselFloat>(
    kind: HankelKind,
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
) -> Result<Complex<T>, Error> {
    let v = hankel_value(kind, nu, z, scaling)?;
    Ok(axis::fix_single(
        axis::AxisFn::Hankel(kind),
        nu,
        z,
        scaling,
        v,
    ))
}

// ── Single-value convenience functions ──

/// Bessel function of the first kind, J<sub>ν</sub>(z).
///
/// Computes a single value of J_ν(z) for complex z and real order ν
/// (any real value, including negative).
///
/// For negative ν, the DLMF 10.2.3 reflection formula is applied:
/// `J_{-ν}(z) = cos(νπ) J_ν(z) - sin(νπ) Y_ν(z)`.
/// For negative integer n, `J_{−n}(z) = (−1)^n J_n(z)`; for half-integer ν,
/// `J_{−ν}(z) = −sin(νπ) Y_ν(z)`.
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, besselj};
///
/// let z = Complex::new(1.0_f64, 0.0);
/// let j0 = besselj(0.0, z).unwrap();
/// assert!((j0.re - 0.7652).abs() < 1e-3); // J_0(1) ≈ 0.7652
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z or ν is not finite (NaN or infinite), or if z = 0 and ν is a negative non-integer.
/// - [`Error::Overflow`] if |z| or |ν| is too large for a finite result, or if |z| is too small and ν is a negative non-integer.
/// - [`Error::TotalPrecisionLoss`] if |z| or |ν| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn besselj<T: BesselFloat>(nu: T, z: Complex<T>) -> Result<Complex<T>, Error> {
    besselj_internal(nu, z, Scaling::Unscaled)
}

/// Bessel function of the second kind, Y<sub>ν</sub>(z).
///
/// Computes a single value of Y_ν(z) for complex z and real order ν
/// (any real value, including negative).
///
/// For negative ν, the DLMF 10.2.3 reflection formula is applied:
/// `Y_{-ν}(z) = sin(νπ) J_ν(z) + cos(νπ) Y_ν(z)`.
/// For negative integer n, `Y_{−n}(z) = (−1)^n Y_n(z)`; for half-integer ν,
/// `Y_{−ν}(z) = sin(νπ) J_ν(z)`.
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, bessely};
///
/// let z = Complex::new(1.0_f64, 0.0);
/// let y0 = bessely(0.0, z).unwrap();
/// assert!((y0.re - 0.0883).abs() < 1e-3); // Y_0(1) ≈ 0.0883
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z or ν is not finite (NaN or infinite), or if z = 0 (except at negative half-integer ν, where Y_ν(0) = 0).
/// - [`Error::Overflow`] if |z| or |ν| is too large for a finite result, or if |z| is too small (except at negative half-integer ν).
/// - [`Error::TotalPrecisionLoss`] if |z| or |ν| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn bessely<T: BesselFloat>(nu: T, z: Complex<T>) -> Result<Complex<T>, Error> {
    bessely_internal(nu, z, Scaling::Unscaled)
}

/// Modified Bessel function of the first kind, I<sub>ν</sub>(z).
///
/// Computes a single value of I_ν(z) for complex z and real order ν
/// (any real value, including negative).
///
/// For negative ν, the DLMF 10.27.2 reflection formula is applied:
/// `I_{-ν}(z) = I_ν(z) + (2/π) sin(νπ) K_ν(z)`.
/// For negative integer n, `I_{−n}(z) = I_n(z)`.
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, besseli};
///
/// let z = Complex::new(1.0_f64, 0.0);
/// let i0 = besseli(0.0, z).unwrap();
/// assert!((i0.re - 1.2661).abs() < 1e-3); // I_0(1) ≈ 1.2661
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z or ν is not finite (NaN or infinite), or if z = 0 and ν is a negative non-integer.
/// - [`Error::Overflow`] if |z| or |ν| is too large for a finite result, or if |z| is too small and ν is a negative non-integer.
/// - [`Error::TotalPrecisionLoss`] if |z| or |ν| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn besseli<T: BesselFloat>(nu: T, z: Complex<T>) -> Result<Complex<T>, Error> {
    besseli_internal(nu, z, Scaling::Unscaled)
}

/// Modified Bessel function of the second kind, K<sub>ν</sub>(z).
///
/// Computes a single value of K_ν(z) for complex z and real order ν
/// (any real value, including negative).
///
/// For negative ν, K_{-ν}(z) = K_ν(z) (DLMF 10.27.3).
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, besselk};
///
/// let z = Complex::new(1.0_f64, 0.0);
/// let k0 = besselk(0.0, z).unwrap();
/// assert!((k0.re - 0.4211).abs() < 1e-3); // K_0(1) ≈ 0.4211
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z or ν is not finite (NaN or infinite), or if z = 0.
/// - [`Error::Overflow`] if |z| or |ν| is too large for a finite result, or if |z| is too small.
/// - [`Error::TotalPrecisionLoss`] if |z| or |ν| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn besselk<T: BesselFloat>(nu: T, z: Complex<T>) -> Result<Complex<T>, Error> {
    besselk_internal(nu, z, Scaling::Unscaled)
}

/// Hankel function of the first kind, H<sub>ν</sub><sup>(1)</sup>(z).
///
/// Computes a single value of H_ν^(1)(z) for complex z and real order ν
/// (any real value, including negative).
///
/// For negative ν, the DLMF 10.4.6 reflection formula is applied:
/// `H^(1)_{-ν}(z) = exp(νπi) H^(1)_ν(z)`.
/// For negative integer n, `H^(1)_{−n}(z) = (−1)^n H^(1)_n(z)`.
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, hankel1};
///
/// let z = Complex::new(1.0_f64, 0.0);
/// let h = hankel1(0.0, z).unwrap();
/// assert!((h.re - 0.7652).abs() < 1e-3); // Re = J_0(1) ≈ 0.7652
/// assert!((h.im - 0.0883).abs() < 1e-3); // Im = Y_0(1) ≈ 0.0883
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z or ν is not finite (NaN or infinite), or if z = 0.
/// - [`Error::Overflow`] if |z| or |ν| is too large for a finite result, or if |z| is too small.
/// - [`Error::TotalPrecisionLoss`] if |z| or |ν| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn hankel1<T: BesselFloat>(nu: T, z: Complex<T>) -> Result<Complex<T>, Error> {
    hankel_internal(HankelKind::First, nu, z, Scaling::Unscaled)
}

/// Hankel function of the second kind, H<sub>ν</sub><sup>(2)</sup>(z).
///
/// Computes a single value of H_ν^(2)(z) for complex z and real order ν
/// (any real value, including negative).
///
/// For negative ν, the DLMF 10.4.6 reflection formula is applied:
/// `H^(2)_{-ν}(z) = exp(-νπi) H^(2)_ν(z)`.
/// For negative integer n, `H^(2)_{−n}(z) = (−1)^n H^(2)_n(z)`.
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, hankel2};
///
/// let z = Complex::new(1.0_f64, 0.0);
/// let h = hankel2(0.0, z).unwrap();
/// assert!((h.re - 0.7652).abs() < 1e-3); // Re = J_0(1) ≈ 0.7652
/// assert!((h.im + 0.0883).abs() < 1e-3); // Im = -Y_0(1) ≈ -0.0883
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z or ν is not finite (NaN or infinite), or if z = 0.
/// - [`Error::Overflow`] if |z| or |ν| is too large for a finite result, or if |z| is too small.
/// - [`Error::TotalPrecisionLoss`] if |z| or |ν| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn hankel2<T: BesselFloat>(nu: T, z: Complex<T>) -> Result<Complex<T>, Error> {
    hankel_internal(HankelKind::Second, nu, z, Scaling::Unscaled)
}

/// Airy function Ai(z).
///
/// Computes the Airy function Ai(z) for complex z.
/// Ai(z) is a solution to the differential equation w′′ − z·w = 0
/// that decays super-exponentially for large positive real z.
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, airy};
///
/// let z = Complex::new(0.0_f64, 0.0);
/// let ai = airy(z).unwrap();
/// assert!((ai.re - 0.3550).abs() < 1e-3); // Ai(0) ≈ 0.3550
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z is not finite (NaN or infinite).
/// - [`Error::Overflow`] if |z| is too large for a finite result.
/// - [`Error::TotalPrecisionLoss`] if |z| is too large for any significant digits (roughly > 10⁶ for f64, > 2.6·10⁴ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn airy<T: BesselFloat>(z: Complex<T>) -> Result<Complex<T>, Error> {
    let (result, _nz, _status) = airy::zairy(z, AiryDerivative::Value, Scaling::Unscaled)?;
    Ok(result)
}

/// Derivative of the Airy function, Ai'(z).
///
/// Computes the derivative of Ai(z) for complex z.
/// Ai'(z) decays super-exponentially for large positive real z, just as Ai(z) does.
/// Satisfies the differential equation Ai′′(z) = z · Ai(z).
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, airyprime};
///
/// let z = Complex::new(0.0_f64, 0.0);
/// let ai_prime = airyprime(z).unwrap();
/// assert!((ai_prime.re + 0.2588).abs() < 1e-3); // Ai'(0) ≈ -0.2588
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z is not finite (NaN or infinite).
/// - [`Error::Overflow`] if |z| is too large for a finite result.
/// - [`Error::TotalPrecisionLoss`] if |z| is too large for any significant digits (roughly > 10⁶ for f64, > 2.6·10⁴ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn airyprime<T: BesselFloat>(z: Complex<T>) -> Result<Complex<T>, Error> {
    let (result, _nz, _status) = airy::zairy(z, AiryDerivative::Derivative, Scaling::Unscaled)?;
    Ok(result)
}

/// Airy function of the second kind, Bi(z).
///
/// Computes the Airy function Bi(z) for complex z.
/// Bi(z) is the solution to w′′ − z·w = 0 that grows super-exponentially
/// for large positive real z.
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, biry};
///
/// let z = Complex::new(0.0_f64, 0.0);
/// let bi = biry(z).unwrap();
/// assert!((bi.re - 0.6149).abs() < 1e-3); // Bi(0) ≈ 0.6149
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z is not finite (NaN or infinite).
/// - [`Error::Overflow`] if |z| is too large for a finite result.
/// - [`Error::TotalPrecisionLoss`] if |z| is too large for any significant digits (roughly > 10⁶ for f64, > 2.6·10⁴ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn biry<T: BesselFloat>(z: Complex<T>) -> Result<Complex<T>, Error> {
    let (result, _status) = airy::zbiry(z, AiryDerivative::Value, Scaling::Unscaled)?;
    Ok(result)
}

/// Derivative of the Airy function of the second kind, Bi'(z).
///
/// Computes the derivative of Bi(z) for complex z.
/// Bi'(z) grows super-exponentially for large positive real z, just as Bi(z) does.
/// Satisfies the differential equation Bi′′(z) = z · Bi(z).
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, biryprime};
///
/// let z = Complex::new(0.0_f64, 0.0);
/// let bi_prime = biryprime(z).unwrap();
/// assert!((bi_prime.re - 0.4483).abs() < 1e-3); // Bi'(0) ≈ 0.4483
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z is not finite (NaN or infinite).
/// - [`Error::Overflow`] if |z| is too large for a finite result.
/// - [`Error::TotalPrecisionLoss`] if |z| is too large for any significant digits (roughly > 10⁶ for f64, > 2.6·10⁴ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn biryprime<T: BesselFloat>(z: Complex<T>) -> Result<Complex<T>, Error> {
    let (result, _status) = airy::zbiry(z, AiryDerivative::Derivative, Scaling::Unscaled)?;
    Ok(result)
}

// ── Scaled single-value functions ──

/// Scaled Bessel function of the first kind, exp(−|Im(z)|) · J<sub>ν</sub>(z).
///
/// The exponential factor cancels the asymptotic growth of J for large imaginary
/// arguments, keeping results in a representable floating-point range.
///
/// Supports negative ν via the same reflection formula as [`besselj`].
///
/// See [crate-level docs](crate#exponential-scaling) for the full scaling table.
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, besselj_scaled};
///
/// let z = Complex::new(0.0_f64, 10.0);
/// let j_s = besselj_scaled(0.0, z).unwrap();
/// assert!((j_s.re - 0.1278).abs() < 1e-3); // exp(-|Im(z)|) * J_0(10i) ≈ 0.1278
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z or ν is not finite (NaN or infinite), or if z = 0 and ν is a negative non-integer.
/// - [`Error::Overflow`] if |z| or |ν| is too large for a finite result, or if |z| is too small and ν is a negative non-integer.
/// - [`Error::TotalPrecisionLoss`] if |z| or |ν| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn besselj_scaled<T: BesselFloat>(nu: T, z: Complex<T>) -> Result<Complex<T>, Error> {
    besselj_internal(nu, z, Scaling::Exponential)
}

/// Scaled Bessel function of the second kind, exp(−|Im(z)|) · Y<sub>ν</sub>(z).
///
/// The exponential factor cancels the asymptotic growth of Y for large imaginary
/// arguments, keeping results in a representable floating-point range.
///
/// Supports negative ν via the same reflection formula as [`bessely`].
///
/// See [crate-level docs](crate#exponential-scaling) for the full scaling table.
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, bessely_scaled};
///
/// let z = Complex::new(0.0_f64, 10.0);
/// let y_s = bessely_scaled(0.0, z).unwrap();
/// assert!((y_s.im - 0.1278).abs() < 1e-3); // exp(-|Im(z)|) * Y_0(10i), Im ≈ 0.1278
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z or ν is not finite (NaN or infinite), or if z = 0 (except at negative half-integer ν, where Y_ν(0) = 0).
/// - [`Error::Overflow`] if |z| or |ν| is too large for a finite result, or if |z| is too small (except at negative half-integer ν).
/// - [`Error::TotalPrecisionLoss`] if |z| or |ν| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn bessely_scaled<T: BesselFloat>(nu: T, z: Complex<T>) -> Result<Complex<T>, Error> {
    bessely_internal(nu, z, Scaling::Exponential)
}

/// Scaled modified Bessel function of the first kind, exp(−|Re(z)|) · I<sub>ν</sub>(z).
///
/// I_ν(z) grows exponentially for large |Re(z)|, so the unscaled value can
/// easily overflow. The scaling factor exp(−|Re(z)|) keeps the result finite.
///
/// Supports negative ν via the same reflection formula as [`besseli`].
///
/// See [crate-level docs](crate#exponential-scaling) for the full scaling table.
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, besseli_scaled};
///
/// let z = Complex::new(10.0_f64, 0.0);
/// let i_s = besseli_scaled(0.0, z).unwrap();
/// assert!((i_s.re - 0.1278).abs() < 1e-3); // exp(-10) * I_0(10) ≈ 0.1278
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z or ν is not finite (NaN or infinite), or if z = 0 and ν is a negative non-integer.
/// - [`Error::Overflow`] if |z| or |ν| is too large for a finite result, or if |z| is too small and ν is a negative non-integer.
/// - [`Error::TotalPrecisionLoss`] if |z| or |ν| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn besseli_scaled<T: BesselFloat>(nu: T, z: Complex<T>) -> Result<Complex<T>, Error> {
    besseli_internal(nu, z, Scaling::Exponential)
}

/// Scaled modified Bessel function of the second kind, exp(z) · K<sub>ν</sub>(z).
///
/// K_ν(z) decays exponentially for large Re(z), so unscaled values can underflow
/// to zero. The scaling factor exp(z) keeps the result in a normal range.
///
/// Supports negative ν via the same reflection formula as [`besselk`].
///
/// See [crate-level docs](crate#exponential-scaling) for the full scaling table.
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, besselk_scaled};
///
/// let z = Complex::new(500.0_f64, 0.0);
///
/// // K_0(500) would underflow to 0, but the scaled version stays finite:
/// let k_s = besselk_scaled(0.0, z).unwrap();
/// assert!((k_s.re - 0.0560).abs() < 1e-3); // exp(500) * K_0(500) ≈ 0.0560
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z or ν is not finite (NaN or infinite), or if z = 0.
/// - [`Error::Overflow`] if |z| or |ν| is too large for a finite result, or if |z| is too small.
/// - [`Error::TotalPrecisionLoss`] if |z| or |ν| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn besselk_scaled<T: BesselFloat>(nu: T, z: Complex<T>) -> Result<Complex<T>, Error> {
    besselk_internal(nu, z, Scaling::Exponential)
}

/// Scaled Hankel function of the first kind, exp(−iz) · H<sub>ν</sub><sup>(1)</sup>(z).
///
/// H^(1) grows exponentially in the lower half-plane;
/// the scaling factor removes this growth, preventing overflow.
///
/// Supports negative ν via the same reflection formula as [`hankel1`].
///
/// See [crate-level docs](crate#exponential-scaling) for the full scaling table.
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, hankel1_scaled};
///
/// let z = Complex::new(1.0_f64, 0.0);
/// let h_s = hankel1_scaled(0.0, z).unwrap();
/// assert!((h_s.re - 0.4877).abs() < 1e-3); // exp(-i) * H^(1)_0(1), Re ≈ 0.4877
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z or ν is not finite (NaN or infinite), or if z = 0.
/// - [`Error::Overflow`] if |z| or |ν| is too large for a finite result, or if |z| is too small.
/// - [`Error::TotalPrecisionLoss`] if |z| or |ν| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn hankel1_scaled<T: BesselFloat>(nu: T, z: Complex<T>) -> Result<Complex<T>, Error> {
    hankel_internal(HankelKind::First, nu, z, Scaling::Exponential)
}

/// Scaled Hankel function of the second kind, exp(iz) · H<sub>ν</sub><sup>(2)</sup>(z).
///
/// H^(2) grows exponentially in the upper half-plane;
/// the scaling factor removes this growth, preventing overflow.
///
/// Supports negative ν via the same reflection formula as [`hankel2`].
///
/// See [crate-level docs](crate#exponential-scaling) for the full scaling table.
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, hankel2_scaled};
///
/// let z = Complex::new(1.0_f64, 0.0);
/// let h_s = hankel2_scaled(0.0, z).unwrap();
/// assert!((h_s.re - 0.4877).abs() < 1e-3); // exp(i) * H^(2)_0(1), Re ≈ 0.4877
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z or ν is not finite (NaN or infinite), or if z = 0.
/// - [`Error::Overflow`] if |z| or |ν| is too large for a finite result, or if |z| is too small.
/// - [`Error::TotalPrecisionLoss`] if |z| or |ν| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn hankel2_scaled<T: BesselFloat>(nu: T, z: Complex<T>) -> Result<Complex<T>, Error> {
    hankel_internal(HankelKind::Second, nu, z, Scaling::Exponential)
}

/// Scaled Airy function, exp(ζ) · Ai(z), where ζ = (2/3) z√z.
///
/// Ai(z) decays super-exponentially for large positive real z.
/// The scaling factor exp(ζ) keeps the result representable.
///
/// See [crate-level docs](crate#exponential-scaling) for the full scaling table.
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, airy_scaled};
///
/// let z = Complex::new(5.0_f64, 0.0);
/// let ai_s = airy_scaled(z).unwrap();
/// assert!((ai_s.re - 0.1870).abs() < 1e-3); // exp(ζ) * Ai(5) ≈ 0.1870
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z is not finite (NaN or infinite).
/// - [`Error::Overflow`] if |z| is too large for a finite result.
/// - [`Error::TotalPrecisionLoss`] if |z| is too large for any significant digits (roughly > 10⁶ for f64, > 2.6·10⁴ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn airy_scaled<T: BesselFloat>(z: Complex<T>) -> Result<Complex<T>, Error> {
    let (result, _nz, _status) = airy::zairy(z, AiryDerivative::Value, Scaling::Exponential)?;
    Ok(result)
}

/// Scaled derivative of the Airy function, exp(ζ) · Ai'(z), where ζ = (2/3) z√z.
///
/// Ai'(z) decays super-exponentially for large positive real z, just as Ai(z) does.
/// The scaling factor exp(ζ) keeps the result representable.
///
/// See [crate-level docs](crate#exponential-scaling) for the full scaling table.
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, airyprime_scaled};
///
/// let z = Complex::new(5.0_f64, 0.0);
/// let ai_s = airyprime_scaled(z).unwrap();
/// assert!((ai_s.re + 0.4270).abs() < 1e-3); // exp(ζ) * Ai'(5) ≈ -0.4270
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z is not finite (NaN or infinite).
/// - [`Error::Overflow`] if |z| is too large for a finite result.
/// - [`Error::TotalPrecisionLoss`] if |z| is too large for any significant digits (roughly > 10⁶ for f64, > 2.6·10⁴ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn airyprime_scaled<T: BesselFloat>(z: Complex<T>) -> Result<Complex<T>, Error> {
    let (result, _nz, _status) = airy::zairy(z, AiryDerivative::Derivative, Scaling::Exponential)?;
    Ok(result)
}

/// Scaled Airy function of the second kind, exp(−|Re(ζ)|) · Bi(z), where ζ = (2/3) z√z.
///
/// Bi(z) grows super-exponentially for large positive real z.
/// The scaling factor exp(−|Re(ζ)|) keeps the result representable.
///
/// See [crate-level docs](crate#exponential-scaling) for the full scaling table.
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, biry_scaled};
///
/// let z = Complex::new(5.0_f64, 0.0);
/// let bi_s = biry_scaled(z).unwrap();
/// assert!((bi_s.re - 0.3811).abs() < 1e-3); // exp(-|Re(ζ)|) * Bi(5) ≈ 0.3811
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z is not finite (NaN or infinite).
/// - [`Error::Overflow`] if |z| is too large for a finite result.
/// - [`Error::TotalPrecisionLoss`] if |z| is too large for any significant digits (roughly > 10⁶ for f64, > 2.6·10⁴ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn biry_scaled<T: BesselFloat>(z: Complex<T>) -> Result<Complex<T>, Error> {
    let (result, _status) = airy::zbiry(z, AiryDerivative::Value, Scaling::Exponential)?;
    Ok(result)
}

/// Scaled derivative of the Airy function of the second kind, exp(−|Re(ζ)|) · Bi'(z), where ζ = (2/3) z√z.
///
/// Bi'(z) grows super-exponentially for large positive real z, just as Bi(z) does.
/// The scaling factor exp(−|Re(ζ)|) keeps the result representable.
///
/// See [crate-level docs](crate#exponential-scaling) for the full scaling table.
///
/// # Example
///
/// ```
/// use complex_bessel::{Complex, biryprime_scaled};
///
/// let z = Complex::new(5.0_f64, 0.0);
/// let bi_s = biryprime_scaled(z).unwrap();
/// assert!((bi_s.re - 0.8319).abs() < 1e-3); // exp(-|Re(ζ)|) * Bi'(5) ≈ 0.8319
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z is not finite (NaN or infinite).
/// - [`Error::Overflow`] if |z| is too large for a finite result.
/// - [`Error::TotalPrecisionLoss`] if |z| is too large for any significant digits (roughly > 10⁶ for f64, > 2.6·10⁴ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn biryprime_scaled<T: BesselFloat>(z: Complex<T>) -> Result<Complex<T>, Error> {
    let (result, _status) = airy::zbiry(z, AiryDerivative::Derivative, Scaling::Exponential)?;
    Ok(result)
}

// ── Airy _raw functions (expose Accuracy) ──

/// Airy function Ai(z) with accuracy status.
///
/// Like [`airy`], but returns an [`AiryResult`] that includes an [`Accuracy`] status:
/// - [`Accuracy::Normal`] — no significant precision loss detected
/// - [`Accuracy::Reduced`] — more than half of significant digits may be lost (|z| very large)
///
/// The `scaling` parameter selects [`Scaling::Unscaled`] or [`Scaling::Exponential`];
/// see [crate-level docs](crate#exponential-scaling) for details.
///
/// # Example
///
/// ```
/// use complex_bessel::*;
///
/// let z = Complex::new(0.0_f64, 0.0);
/// let result = airy_raw(z, Scaling::Unscaled).unwrap();
/// assert!((result.value.re - 0.3550).abs() < 1e-3); // Ai(0) ≈ 0.3550
/// assert!(matches!(result.status, Accuracy::Normal));
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z is not finite (NaN or infinite).
/// - [`Error::Overflow`] if |z| is too large for a finite result.
/// - [`Error::TotalPrecisionLoss`] if |z| is too large for any significant digits (roughly > 10⁶ for f64, > 2.6·10⁴ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn airy_raw<T: BesselFloat>(z: Complex<T>, scaling: Scaling) -> Result<AiryResult<T>, Error> {
    let (value, _nz, status) = airy::zairy(z, AiryDerivative::Value, scaling)?;
    Ok(AiryResult { value, status })
}

/// Derivative of the Airy function Ai'(z) with accuracy status.
///
/// Like [`airyprime`], but returns an [`AiryResult`] that includes an [`Accuracy`] status:
/// - [`Accuracy::Normal`] — no significant precision loss detected
/// - [`Accuracy::Reduced`] — more than half of significant digits may be lost (|z| very large)
///
/// The `scaling` parameter selects [`Scaling::Unscaled`] or [`Scaling::Exponential`];
/// see [crate-level docs](crate#exponential-scaling) for details.
///
/// # Example
///
/// ```
/// use complex_bessel::*;
///
/// let z = Complex::new(0.0_f64, 0.0);
/// let result = airyprime_raw(z, Scaling::Unscaled).unwrap();
/// assert!((result.value.re + 0.2588).abs() < 1e-3); // Ai'(0) ≈ -0.2588
/// assert!(matches!(result.status, Accuracy::Normal));
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z is not finite (NaN or infinite).
/// - [`Error::Overflow`] if |z| is too large for a finite result.
/// - [`Error::TotalPrecisionLoss`] if |z| is too large for any significant digits (roughly > 10⁶ for f64, > 2.6·10⁴ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn airyprime_raw<T: BesselFloat>(
    z: Complex<T>,
    scaling: Scaling,
) -> Result<AiryResult<T>, Error> {
    let (value, _nz, status) = airy::zairy(z, AiryDerivative::Derivative, scaling)?;
    Ok(AiryResult { value, status })
}

/// Airy function of the second kind Bi(z) with accuracy status.
///
/// Like [`biry`], but returns an [`AiryResult`] that includes an [`Accuracy`] status:
/// - [`Accuracy::Normal`] — no significant precision loss detected
/// - [`Accuracy::Reduced`] — more than half of significant digits may be lost (|z| very large)
///
/// The `scaling` parameter selects [`Scaling::Unscaled`] or [`Scaling::Exponential`];
/// see [crate-level docs](crate#exponential-scaling) for details.
///
/// # Example
///
/// ```
/// use complex_bessel::*;
///
/// let z = Complex::new(0.0_f64, 0.0);
/// let result = biry_raw(z, Scaling::Unscaled).unwrap();
/// assert!((result.value.re - 0.6149).abs() < 1e-3); // Bi(0) ≈ 0.6149
/// assert!(matches!(result.status, Accuracy::Normal));
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z is not finite (NaN or infinite).
/// - [`Error::Overflow`] if |z| is too large for a finite result.
/// - [`Error::TotalPrecisionLoss`] if |z| is too large for any significant digits (roughly > 10⁶ for f64, > 2.6·10⁴ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn biry_raw<T: BesselFloat>(z: Complex<T>, scaling: Scaling) -> Result<AiryResult<T>, Error> {
    let (value, status) = airy::zbiry(z, AiryDerivative::Value, scaling)?;
    Ok(AiryResult { value, status })
}

/// Derivative of the Airy function of the second kind Bi'(z) with accuracy status.
///
/// Like [`biryprime`], but returns an [`AiryResult`] that includes an [`Accuracy`] status:
/// - [`Accuracy::Normal`] — no significant precision loss detected
/// - [`Accuracy::Reduced`] — more than half of significant digits may be lost (|z| very large)
///
/// The `scaling` parameter selects [`Scaling::Unscaled`] or [`Scaling::Exponential`];
/// see [crate-level docs](crate#exponential-scaling) for details.
///
/// # Example
///
/// ```
/// use complex_bessel::*;
///
/// let z = Complex::new(0.0_f64, 0.0);
/// let result = biryprime_raw(z, Scaling::Unscaled).unwrap();
/// assert!((result.value.re - 0.4483).abs() < 1e-3); // Bi'(0) ≈ 0.4483
/// assert!(matches!(result.status, Accuracy::Normal));
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if z is not finite (NaN or infinite).
/// - [`Error::Overflow`] if |z| is too large for a finite result.
/// - [`Error::TotalPrecisionLoss`] if |z| is too large for any significant digits (roughly > 10⁶ for f64, > 2.6·10⁴ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
#[inline]
pub fn biryprime_raw<T: BesselFloat>(
    z: Complex<T>,
    scaling: Scaling,
) -> Result<AiryResult<T>, Error> {
    let (value, status) = airy::zbiry(z, AiryDerivative::Derivative, scaling)?;
    Ok(AiryResult { value, status })
}

// ── Sequence functions ──

/// Take the worse of two statuses (Reduced > Normal).
#[inline]
fn worse_status(a: Accuracy, b: Accuracy) -> Accuracy {
    match (a, b) {
        (Accuracy::Reduced, _) | (_, Accuracy::Reduced) => Accuracy::Reduced,
        _ => Accuracy::Normal,
    }
}

/// Underflow count of a reflected sequence: its zero elements. Underflow
/// can be at either end (large |orders| below zero, high orders above), so
/// all of them are counted (Amos also counts the exact zeros at z = 0).
#[inline]
fn recount_underflow<T: BesselFloat>(values: &[Complex<T>]) -> usize {
    let zero = Complex::new(T::zero(), T::zero());
    values.iter().filter(|v| **v == zero).count()
}

/// Compute the number of negative-order elements (before crossing zero).
/// For orders ν, ν+1, …, ν+n−1, this is the count where ν+j < 0.
#[inline]
fn neg_count<T: BesselFloat>(nu: T, n: usize) -> usize {
    if nu >= T::zero() {
        return 0;
    }
    // Number of j in [0,n) with nu + j < 0
    let abs_nu = nu.abs();
    // ceil(|nu|) gives the first j where nu+j >= 0
    let c = abs_nu.ceil();
    let cn = if let Some(v) = c.to_usize() { v } else { n };
    cn.min(n)
}

/// Upper-interface signature shared by the sequence helpers below:
/// `f(start, buf)` fills `buf` with the function at orders start, start+1, ….
type SeqFn<'a, T> = dyn FnMut(T, &mut [Complex<T>]) -> Result<(usize, Accuracy), Error> + 'a;

// ── Negative-order sequences ──
//
// Orders ν, ν+1, …, ν+n−1 with ν < 0 are computed at |order| and reflected.
// Everything happens in `out`; only the secondary function of the non-integer
// reflection formulas (none for half-integer J and Y, where cos(νπ) = 0) and
// Y's K values need a workspace: on the heap for `_seq`, long enough for one
// Amos call per function, or a fixed stack buffer filled in chunks for
// `_seq_into`.

/// Set `out[j]` = f(|ν+j|) when the |orders| form a single lattice: all
/// orders negative (nc == n), or ν an integer whose orders cross zero.
///
/// For a crossing, the orders 0..=max(|ν|, ν+n−1) always fit in `out`
/// (n = nc + number of orders ≥ 0), so one call computes them in place and
/// they are mirrored into position.
fn fill_abs_orders<T: BesselFloat>(
    out: &mut [Complex<T>],
    nu: T,
    nc: usize,
    f: &mut SeqFn<'_, T>,
) -> Result<Accuracy, Error> {
    let n = out.len();
    if nc == n {
        // |orders| = |ν|-(n-1), …, |ν| ascending, then reversed into place
        let start = nu.abs() - T::from_f64((n - 1) as f64);
        let (_, status) = f(start, out)?;
        out.reverse();
        return Ok(status);
    }
    // Integer crossing, e.g. ν=-2, n=5 → orders -2,-1,0,1,2; nc = |ν|
    let pos_n = n - nc; // orders 0, 1, …, pos_n-1
    if pos_n > nc {
        // Largest |order| is positive: compute 0..pos_n into the positive part,
        // then mirror f(nc-j) into out[j]
        let (_, status) = f(T::zero(), &mut out[nc..])?;
        for j in 0..nc {
            out[j] = out[2 * nc - j];
        }
        Ok(status)
    } else {
        // Largest |order| is |ν|: compute 0..=nc, reverse so out[j] = f(nc-j),
        // then mirror f(m) into the positive tail
        let (_, status) = f(T::zero(), &mut out[..=nc])?;
        out[..=nc].reverse();
        for m in 1..pos_n {
            out[nc + m] = out[nc - m];
        }
        Ok(status)
    }
}

/// Set `out[..nc]` = f(|ν+j|) and `out[nc..]` = f(ν+j) for a non-integer ν
/// whose orders cross zero: two lattices, two calls.
fn fill_non_int_crossing<T: BesselFloat>(
    out: &mut [Complex<T>],
    nu: T,
    nc: usize,
    f: &mut SeqFn<'_, T>,
) -> Result<Accuracy, Error> {
    let abs_nu = nu.abs();
    // Negative part: |orders| frac, frac+1, …, |ν| ascending, then reversed
    let frac_neg = abs_nu - abs_nu.floor();
    let (_, status1) = f(frac_neg, &mut out[..nc])?;
    out[..nc].reverse();
    // Positive part: orders ν+nc, …, ν+n-1
    let pos_start = nu + T::from_f64(nc as f64);
    let (_, status2) = f(pos_start, &mut out[nc..])?;
    Ok(worse_status(status1, status2))
}

/// Apply a two-function reflection formula to the negative non-integer orders
/// −(|ν| − j), j = 0, …, len−1, stored in `seg`.
///
/// Their |orders| form the lattice lo, lo+1, …, |ν| with lo = |ν| − (len−1),
/// computed in ascending order and then reversed. `whole` computes one
/// function for the whole lattice into `seg`; `chunked` computes the other
/// into `buf`, `buf.len()` orders at a time. With `chunked_first`, the first
/// chunk is computed before `whole` (to keep the call order of the formula).
/// `combine(|order|, whole, chunked)` returns the reflected value.
fn reflect_lattice<T: BesselFloat>(
    seg: &mut [Complex<T>],
    abs_nu: T,
    chunked_first: bool,
    whole: &mut SeqFn<'_, T>,
    chunked: &mut SeqFn<'_, T>,
    combine: &dyn Fn(T, Complex<T>, Complex<T>) -> Complex<T>,
    buf: &mut [Complex<T>],
) -> Result<Accuracy, Error> {
    let len = seg.len();
    let chunk = buf.len();
    assert!(chunk > 0, "empty workspace");
    // |ν| minus an integer below it stays on the ulp grid of |ν|: exact
    let lo = abs_nu - T::from_f64((len - 1) as f64);
    let mut status = Accuracy::Normal;
    let mut whole_done = false;
    if !chunked_first {
        let (_, s) = whole(lo, seg)?;
        status = s;
        whole_done = true;
    }
    let mut c0 = 0;
    while c0 < len {
        let c1 = (c0 + chunk).min(len);
        // Exact for the same reason as `lo`
        let start = lo + T::from_f64(c0 as f64);
        let (_, s) = chunked(start, &mut buf[..c1 - c0])?;
        status = worse_status(status, s);
        if !whole_done {
            let (_, s) = whole(lo, seg)?;
            status = worse_status(status, s);
            whole_done = true;
        }
        for k in c0..c1 {
            let order = abs_nu - T::from_f64((len - 1 - k) as f64);
            seg[k] = combine(order, seg[k], buf[k - c0]);
        }
        c0 = c1;
    }
    seg.reverse();
    Ok(status)
}

/// Multiply the negative integer orders by (−1)^|order| (J and Y).
fn apply_integer_sign<T: BesselFloat>(out: &mut [Complex<T>], nu: T) {
    for (j, v) in out.iter_mut().enumerate() {
        let order = nu + T::from_f64(j as f64);
        if order < T::zero() {
            *v = *v * integer_sign(order.abs());
        }
    }
}

/// `n = 0` would underflow the `n - 1` order arithmetic of the helpers above.
#[inline]
fn check_nonempty<T>(out: &[T]) -> Result<(), Error> {
    if out.is_empty() {
        Err(Error::InvalidInput)
    } else {
        Ok(())
    }
}

/// K with ν < 0: K_{−ν} = K_ν (even function).
fn besselk_seq_neg<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    out: &mut [Complex<T>],
) -> Result<Accuracy, Error> {
    check_nonempty(out)?;
    let nc = neg_count(nu, out.len());
    let f = &mut |start, buf: &mut [Complex<T>]| besk::zbesk(z, start, scaling, buf);
    let status = if nc == out.len() || is_integer(nu.abs()) {
        fill_abs_orders(out, nu, nc, f)?
    } else {
        fill_non_int_crossing(out, nu, nc, f)?
    };
    Ok(status)
}

/// H with ν < 0: H^(1)_{−ν} = exp(νπi)·H^(1)_ν, H^(2)_{−ν} = exp(−νπi)·H^(2)_ν.
fn hankel_seq_neg<T: BesselFloat>(
    kind: HankelKind,
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    out: &mut [Complex<T>],
) -> Result<Accuracy, Error> {
    check_nonempty(out)?;
    let abs_nu = nu.abs();
    let nc = neg_count(nu, out.len());
    let f = &mut |start, buf: &mut [Complex<T>]| besh::zbesh(z, start, kind, scaling, buf);
    let status = if nc == out.len() || is_integer(abs_nu) {
        fill_abs_orders(out, nu, nc, f)?
    } else {
        fill_non_int_crossing(out, nu, nc, f)?
    };
    // Rotate the negative orders; |ν+j| = |ν| - j exactly
    for (j, v) in out.iter_mut().take(nc).enumerate() {
        let order = abs_nu - T::from_f64(j as f64);
        *v = reflect_h_element(order, kind, *v);
    }
    Ok(status)
}

/// J with ν < 0: J_{−ν} = cos(νπ)·J_ν − sin(νπ)·Y_ν, J_{−n} = (−1)^n·J_n.
fn besselj_seq_neg<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    out: &mut [Complex<T>],
    ws: Workspace<'_, T>,
) -> Result<Accuracy, Error> {
    check_nonempty(out)?;
    let n = out.len();
    let nc = neg_count(nu, n);
    let is_int = is_integer(nu.abs());
    // J_{−ν}(0) is infinite for non-integer ν; see `besselj_value`
    if !is_int && z == Complex::new(T::zero(), T::zero()) {
        return Err(Error::InvalidInput);
    }
    let status = if is_int {
        let f = &mut |start, buf: &mut [Complex<T>]| besj::zbesj(z, start, scaling, buf);
        let status = fill_abs_orders(out, nu, nc, f)?;
        apply_integer_sign(out, nu);
        status
    } else if utils::cospi(nu.abs()) == T::zero() {
        // Half-integer |ν|: cos(νπ) = 0, so the negative orders need only Y
        // (into `out`, its K values for the nc negative orders into the
        // workspace)
        with_workspace(ws, nc, |ws| {
            let abs_nu = nu.abs();
            let czero = Complex::new(T::zero(), T::zero());
            let (neg, pos) = out.split_at_mut(nc);
            let status1 = fill_abs_orders(neg, nu, nc, &mut |start, buf| {
                besy::zbesy_with(z, start, scaling, buf, Workspace::Slice(&mut *ws))
            })?;
            for (j, v) in neg.iter_mut().enumerate() {
                *v = reflect_j_element(abs_nu - T::from_f64(j as f64), czero, *v);
            }
            if pos.is_empty() {
                return Ok(status1);
            }
            let (_, status2) = besj::zbesj(z, nu + T::from_f64(nc as f64), scaling, pos)?;
            Ok(worse_status(status1, status2))
        })?
    } else {
        // J into `out`, Y into one half of the workspace and Y's K values
        // into the other, nc each (J first, as before)
        with_workspace(ws, 2 * nc, |ws| {
            let (neg, pos) = out.split_at_mut(nc);
            let (y_buf, k_buf) = ws.split_at_mut(ws.len() / 2);
            let status1 = reflect_lattice(
                neg,
                nu.abs(),
                false,
                &mut |start, buf| besj::zbesj(z, start, scaling, buf),
                &mut |start, buf| {
                    besy::zbesy_with(z, start, scaling, buf, Workspace::Slice(&mut *k_buf))
                },
                &|order, j, y| reflect_j_element(order, j, y),
                y_buf,
            )?;
            if pos.is_empty() {
                return Ok(status1);
            }
            let (_, status2) = besj::zbesj(z, nu + T::from_f64(nc as f64), scaling, pos)?;
            Ok(worse_status(status1, status2))
        })?
    };
    Ok(status)
}

/// Y with ν < 0: Y_{−ν} = sin(νπ)·J_ν + cos(νπ)·Y_ν, Y_{−n} = (−1)^n·Y_n.
fn bessely_seq_neg<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    out: &mut [Complex<T>],
    ws: Workspace<'_, T>,
) -> Result<Accuracy, Error> {
    check_nonempty(out)?;
    let n = out.len();
    let nc = neg_count(nu, n);
    let is_int = is_integer(nu.abs());
    // Half-integer |ν|: cos(νπ) = 0, so the negative orders need only J
    let half_int = !is_int && utils::cospi(nu.abs()) == T::zero();
    // Y(0) is infinite unless every order is a negative half-integer. Checked
    // before J, which would report a huge |ν| as TotalPrecisionLoss first.
    if z == Complex::new(T::zero(), T::zero()) && !(half_int && nc == n) {
        return Err(Error::InvalidInput);
    }
    // Heap: Y's K values for the call that covers all |orders| (integer ν),
    // or for the n − nc positive orders, and for non-integer ν also Y and its
    // K values for the nc negative orders (two halves of at least nc each)
    let ws_len = if is_int {
        n
    } else if half_int {
        n - nc
    } else {
        (2 * nc).max(n - nc)
    };
    let status = with_workspace(ws, ws_len, |ws| {
        if is_int {
            let f = &mut |start, buf: &mut [Complex<T>]| {
                besy::zbesy_with(z, start, scaling, buf, Workspace::Slice(&mut *ws))
            };
            let status = fill_abs_orders(out, nu, nc, f)?;
            apply_integer_sign(out, nu);
            return Ok(status);
        }
        let (neg, pos) = out.split_at_mut(nc);
        let status1 = if half_int {
            let abs_nu = nu.abs();
            let czero = Complex::new(T::zero(), T::zero());
            let status = fill_abs_orders(neg, nu, nc, &mut |start, buf| {
                besj::zbesj(z, start, scaling, buf)
            })?;
            for (j, v) in neg.iter_mut().enumerate() {
                *v = reflect_y_element(abs_nu - T::from_f64(j as f64), *v, czero);
            }
            status
        } else {
            // J into `out`, Y into one half of the workspace and Y's K values
            // into the other (J first, as before)
            let (y_buf, k_buf) = ws.split_at_mut(ws.len() / 2);
            reflect_lattice(
                neg,
                nu.abs(),
                false,
                &mut |start, buf| besj::zbesj(z, start, scaling, buf),
                &mut |start, buf| {
                    besy::zbesy_with(z, start, scaling, buf, Workspace::Slice(&mut *k_buf))
                },
                &|order, j, y| reflect_y_element(order, j, y),
                y_buf,
            )?
        };
        if pos.is_empty() {
            return Ok(status1);
        }
        let pos_start = nu + T::from_f64(nc as f64);
        let (_, status2) = besy::zbesy_with(z, pos_start, scaling, pos, Workspace::Slice(ws))?;
        Ok(worse_status(status1, status2))
    })?;
    Ok(status)
}

/// I with ν < 0: I_{−ν} = I_ν + (2/π)·sin(νπ)·K_ν, I_{−n} = I_n.
fn besseli_seq_neg<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    out: &mut [Complex<T>],
    ws: Workspace<'_, T>,
) -> Result<Accuracy, Error> {
    check_nonempty(out)?;
    let n = out.len();
    let nc = neg_count(nu, n);
    let is_int = is_integer(nu.abs());
    // I_{−ν}(0) is infinite for non-integer ν; see `besseli_internal`
    if !is_int && z == Complex::new(T::zero(), T::zero()) {
        return Err(Error::InvalidInput);
    }
    let i_fn = &mut |start, buf: &mut [Complex<T>]| besi::zbesi(z, start, scaling, buf);
    let status = if is_int {
        fill_abs_orders(out, nu, nc, i_fn)?
    } else {
        // K into `out` in one call, I into the workspace: Amos's K overflow
        // test uses the last order and length of the call, so splitting K
        // could fail where the whole call succeeds, while I's tests only get
        // more lenient in later chunks. The first I chunk goes first to keep
        // the I-then-K order. I covers the nc negative orders.
        with_workspace(ws, nc, |ws| {
            let (neg, pos) = out.split_at_mut(nc);
            let status1 = reflect_lattice(
                neg,
                nu.abs(),
                true,
                &mut |start, buf| zbesk_for_i(z, start, scaling, buf),
                i_fn,
                &|order, k, i| reflect_i_element(order, i, k),
                ws,
            )?;
            if pos.is_empty() {
                return Ok(status1);
            }
            let (_, status2) = besi::zbesi(z, nu + T::from_f64(nc as f64), scaling, pos)?;
            Ok(worse_status(status1, status2))
        })?
    };
    Ok(status)
}

// ── Shared by `_seq_into` (stack workspace) and `_seq` (heap workspace) ──

/// [`SeqInfo`] of a finished sequence. `amos_nz` is Amos's underflow count
/// where one Amos call computed the whole sequence (ν ≥ 0). Reflected
/// sequences (ν < 0, `None`) count every zero of the returned values, after
/// all post-processing.
fn finish_seq<T: BesselFloat>(
    amos_nz: Option<usize>,
    status: Accuracy,
    out: &[Complex<T>],
) -> SeqInfo {
    SeqInfo {
        underflow_count: amos_nz.unwrap_or_else(|| recount_underflow(out)),
        status,
    }
}

fn besselj_seq_impl<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    out: &mut [Complex<T>],
    ws: Workspace<'_, T>,
) -> Result<SeqInfo, Error> {
    let (amos_nz, status) = if nu < T::zero() {
        (None, besselj_seq_neg(nu, z, scaling, out, ws)?)
    } else {
        let (nz, status) = besj::zbesj(z, nu, scaling, out)?;
        (Some(nz), status)
    };
    for v in out.iter_mut() {
        *v = axis::real_on_positive_axis(z, *v);
    }
    Ok(finish_seq(amos_nz, status, out))
}

fn bessely_seq_impl<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    out: &mut [Complex<T>],
    ws: Workspace<'_, T>,
) -> Result<SeqInfo, Error> {
    let (amos_nz, status) = if nu < T::zero() {
        (None, bessely_seq_neg(nu, z, scaling, out, ws)?)
    } else {
        let (nz, status) = besy::zbesy_with(z, nu, scaling, out, ws)?;
        (Some(nz), status)
    };
    for v in out.iter_mut() {
        *v = axis::real_on_positive_axis(z, *v);
    }
    axis::fix_seq(axis::AxisFn::Y, nu, z, scaling, out);
    Ok(finish_seq(amos_nz, status, out))
}

fn besseli_seq_impl<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    out: &mut [Complex<T>],
    ws: Workspace<'_, T>,
) -> Result<SeqInfo, Error> {
    let (amos_nz, status) = if nu < T::zero() {
        (None, besseli_seq_neg(nu, z, scaling, out, ws)?)
    } else {
        let (nz, status) = besi::zbesi(z, nu, scaling, out)?;
        (Some(nz), status)
    };
    Ok(finish_seq(amos_nz, status, out))
}

fn besselk_seq_impl<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    out: &mut [Complex<T>],
) -> Result<SeqInfo, Error> {
    let (amos_nz, status) = if nu < T::zero() {
        (None, besselk_seq_neg(nu, z, scaling, out)?)
    } else {
        let (nz, status) = besk::zbesk(z, nu, scaling, out)?;
        (Some(nz), status)
    };
    axis::fix_seq(axis::AxisFn::K, nu, z, scaling, out);
    Ok(finish_seq(amos_nz, status, out))
}

fn hankel_seq_impl<T: BesselFloat>(
    kind: HankelKind,
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    out: &mut [Complex<T>],
) -> Result<SeqInfo, Error> {
    let (amos_nz, status) = if nu < T::zero() {
        (None, hankel_seq_neg(kind, nu, z, scaling, out)?)
    } else {
        let (nz, status) = besh::zbesh(z, nu, kind, scaling, out)?;
        (Some(nz), status)
    };
    axis::fix_seq(axis::AxisFn::Hankel(kind), nu, z, scaling, out);
    Ok(finish_seq(amos_nz, status, out))
}

/// Compute J<sub>ν+j</sub>(z) for j = 0, 1, …, n−1 into `out`, where n = `out.len()`.
///
/// Like [`besselj_seq`], but writes into a caller-provided slice instead of
/// allocating, so it also works without an allocator (`no_std`). Returns a
/// [`SeqInfo`] with the underflow count and [`Accuracy`]. If an error is
/// returned, the contents of `out` are unspecified.
///
/// For negative non-integer ν, the Y values of the reflection formula need
/// workspace. This workspace is a 1 KB stack buffer (f64), so long sequences
/// are computed in chunks. That makes them somewhat slower than with
/// [`besselj_seq`], and the last digits can differ from [`besselj_seq`]
/// (within the accuracy of the single-value functions). Close to the overflow
/// limit, one of the two may return an error where the other succeeds.
///
/// The `scaling` parameter selects [`Scaling::Unscaled`] or [`Scaling::Exponential`];
/// see [crate-level docs](crate#exponential-scaling) for details.
///
/// Supports negative ν via the same reflection formula as [`besselj`].
///
/// # Example
///
/// ```
/// use complex_bessel::*;
///
/// let z = Complex::new(1.0_f64, 0.0);
///
/// // J_0(z), J_1(z), J_2(z) in one call
/// let mut out = [Complex::new(0.0, 0.0); 3];
/// let info = besselj_seq_into(0.0, z, Scaling::Unscaled, &mut out).unwrap();
/// assert!((out[0].re - 0.7652).abs() < 1e-3); // J_0(1) ≈ 0.7652
/// assert_eq!(info.status, Accuracy::Normal);
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if `out` is empty, if z or ν is not finite (NaN or infinite), or if z = 0 and ν is a negative non-integer.
/// - [`Error::Overflow`] if |z| or the largest |order| is too large for a finite result, or if |z| is too small and ν is a negative non-integer.
/// - [`Error::TotalPrecisionLoss`] if |z| or the largest |order| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
pub fn besselj_seq_into<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    out: &mut [Complex<T>],
) -> Result<SeqInfo, Error> {
    besselj_seq_impl(nu, z, scaling, out, Workspace::Stack)
}

/// Compute Y<sub>ν+j</sub>(z) for j = 0, 1, …, n−1 into `out`, where n = `out.len()`.
///
/// Like [`bessely_seq`], but writes into a caller-provided slice instead of
/// allocating, so it also works without an allocator (`no_std`). Returns a
/// [`SeqInfo`] with the underflow count and [`Accuracy`]. If an error is
/// returned, the contents of `out` are unspecified.
///
/// The K values that Y is computed from (and, for negative non-integer ν, the
/// second function of the reflection formula) need workspace. This workspace
/// is a 1 KB stack buffer (f64), so long sequences are computed in chunks.
/// That makes them somewhat slower than with [`bessely_seq`], and the last
/// digits can differ from [`bessely_seq`] (within the accuracy of the
/// single-value functions). Close to the overflow limit, one of the two may
/// return an error where the other succeeds.
///
/// The `scaling` parameter selects [`Scaling::Unscaled`] or [`Scaling::Exponential`];
/// see [crate-level docs](crate#exponential-scaling) for details.
///
/// Supports negative ν via the same reflection formula as [`bessely`].
///
/// # Example
///
/// ```
/// use complex_bessel::*;
///
/// let z = Complex::new(1.0_f64, 0.0);
///
/// // Y_0(z), Y_1(z), Y_2(z) in one call
/// let mut out = [Complex::new(0.0, 0.0); 3];
/// let info = bessely_seq_into(0.0, z, Scaling::Unscaled, &mut out).unwrap();
/// assert!((out[0].re - 0.0883).abs() < 1e-3); // Y_0(1) ≈ 0.0883
/// assert_eq!(info.status, Accuracy::Normal);
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if `out` is empty, if z or ν is not finite (NaN or infinite), or if z = 0 (unless every order is a negative half-integer, where Y_ν(0) = 0).
/// - [`Error::Overflow`] if |z| or the largest |order| is too large for a finite result, or if |z| is too small (unless every order is a negative half-integer).
/// - [`Error::TotalPrecisionLoss`] if |z| or the largest |order| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
pub fn bessely_seq_into<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    out: &mut [Complex<T>],
) -> Result<SeqInfo, Error> {
    bessely_seq_impl(nu, z, scaling, out, Workspace::Stack)
}

/// Compute I<sub>ν+j</sub>(z) for j = 0, 1, …, n−1 into `out`, where n = `out.len()`.
///
/// Like [`besseli_seq`], but writes into a caller-provided slice instead of
/// allocating, so it also works without an allocator (`no_std`). Returns a
/// [`SeqInfo`] with the underflow count and [`Accuracy`]. If an error is
/// returned, the contents of `out` are unspecified.
///
/// For negative non-integer ν, the I values of the reflection formula need
/// workspace. This workspace is a 1 KB stack buffer (f64), so long sequences
/// are computed in chunks. That makes them somewhat slower than with
/// [`besseli_seq`], and the last digits can differ from [`besseli_seq`]
/// (within the accuracy of the single-value functions). Close to the overflow
/// limit, one of the two may return an error where the other succeeds.
///
/// The `scaling` parameter selects [`Scaling::Unscaled`] or [`Scaling::Exponential`];
/// see [crate-level docs](crate#exponential-scaling) for details.
///
/// Supports negative ν via the same reflection formula as [`besseli`].
///
/// # Example
///
/// ```
/// use complex_bessel::*;
///
/// let z = Complex::new(1.0_f64, 0.0);
///
/// // I_0(z), I_1(z), I_2(z) in one call
/// let mut out = [Complex::new(0.0, 0.0); 3];
/// let info = besseli_seq_into(0.0, z, Scaling::Unscaled, &mut out).unwrap();
/// assert!((out[0].re - 1.2661).abs() < 1e-3); // I_0(1) ≈ 1.2661
/// assert_eq!(info.status, Accuracy::Normal);
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if `out` is empty, if z or ν is not finite (NaN or infinite), or if z = 0 and ν is a negative non-integer.
/// - [`Error::Overflow`] if |z| or the largest |order| is too large for a finite result, or if |z| is too small and ν is a negative non-integer.
/// - [`Error::TotalPrecisionLoss`] if |z| or the largest |order| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
pub fn besseli_seq_into<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    out: &mut [Complex<T>],
) -> Result<SeqInfo, Error> {
    besseli_seq_impl(nu, z, scaling, out, Workspace::Stack)
}

/// Compute K<sub>ν+j</sub>(z) for j = 0, 1, …, n−1 into `out`, where n = `out.len()`.
///
/// Like [`besselk_seq`], but writes into a caller-provided slice instead of
/// allocating, so it also works without an allocator (`no_std`). Returns a
/// [`SeqInfo`] with the underflow count and [`Accuracy`]. If an error is
/// returned, the contents of `out` are unspecified.
///
/// The `scaling` parameter selects [`Scaling::Unscaled`] or [`Scaling::Exponential`];
/// see [crate-level docs](crate#exponential-scaling) for details.
///
/// Supports negative ν via the same reflection formula as [`besselk`].
///
/// # Example
///
/// ```
/// use complex_bessel::*;
///
/// let z = Complex::new(1.0_f64, 0.0);
///
/// // K_0(z), K_1(z), K_2(z) in one call
/// let mut out = [Complex::new(0.0, 0.0); 3];
/// let info = besselk_seq_into(0.0, z, Scaling::Unscaled, &mut out).unwrap();
/// assert!((out[0].re - 0.4211).abs() < 1e-3); // K_0(1) ≈ 0.4211
/// assert_eq!(info.status, Accuracy::Normal);
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if `out` is empty, if z or ν is not finite (NaN or infinite), or if z = 0.
/// - [`Error::Overflow`] if |z| or the largest |order| is too large for a finite result, or if |z| is too small.
/// - [`Error::TotalPrecisionLoss`] if |z| or the largest |order| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
pub fn besselk_seq_into<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    out: &mut [Complex<T>],
) -> Result<SeqInfo, Error> {
    besselk_seq_impl(nu, z, scaling, out)
}

/// Compute H<sub>ν+j</sub><sup>(1)</sup>(z) for j = 0, 1, …, n−1 into `out`, where n = `out.len()`.
///
/// Like [`hankel1_seq`], but writes into a caller-provided slice instead of
/// allocating, so it also works without an allocator (`no_std`). Returns a
/// [`SeqInfo`] with the underflow count and [`Accuracy`]. If an error is
/// returned, the contents of `out` are unspecified.
///
/// The `scaling` parameter selects [`Scaling::Unscaled`] or [`Scaling::Exponential`];
/// see [crate-level docs](crate#exponential-scaling) for details.
///
/// Supports negative ν via the same reflection formula as [`hankel1`].
///
/// # Example
///
/// ```
/// use complex_bessel::*;
///
/// let z = Complex::new(1.0_f64, 0.0);
///
/// // H^(1)_0(z), H^(1)_1(z) in one call
/// let mut out = [Complex::new(0.0, 0.0); 2];
/// let info = hankel1_seq_into(0.0, z, Scaling::Unscaled, &mut out).unwrap();
/// assert!((out[0].im - 0.0883).abs() < 1e-3); // Im = Y_0(1) ≈ 0.0883
/// assert_eq!(info.status, Accuracy::Normal);
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if `out` is empty, if z or ν is not finite (NaN or infinite), or if z = 0.
/// - [`Error::Overflow`] if |z| or the largest |order| is too large for a finite result, or if |z| is too small.
/// - [`Error::TotalPrecisionLoss`] if |z| or the largest |order| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
pub fn hankel1_seq_into<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    out: &mut [Complex<T>],
) -> Result<SeqInfo, Error> {
    hankel_seq_impl(HankelKind::First, nu, z, scaling, out)
}

/// Compute H<sub>ν+j</sub><sup>(2)</sup>(z) for j = 0, 1, …, n−1 into `out`, where n = `out.len()`.
///
/// Like [`hankel2_seq`], but writes into a caller-provided slice instead of
/// allocating, so it also works without an allocator (`no_std`). Returns a
/// [`SeqInfo`] with the underflow count and [`Accuracy`]. If an error is
/// returned, the contents of `out` are unspecified.
///
/// The `scaling` parameter selects [`Scaling::Unscaled`] or [`Scaling::Exponential`];
/// see [crate-level docs](crate#exponential-scaling) for details.
///
/// Supports negative ν via the same reflection formula as [`hankel2`].
///
/// # Example
///
/// ```
/// use complex_bessel::*;
///
/// let z = Complex::new(1.0_f64, 0.0);
///
/// // H^(2)_0(z), H^(2)_1(z) in one call
/// let mut out = [Complex::new(0.0, 0.0); 2];
/// let info = hankel2_seq_into(0.0, z, Scaling::Unscaled, &mut out).unwrap();
/// assert!((out[0].im + 0.0883).abs() < 1e-3); // Im = -Y_0(1) ≈ -0.0883
/// assert_eq!(info.status, Accuracy::Normal);
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if `out` is empty, if z or ν is not finite (NaN or infinite), or if z = 0.
/// - [`Error::Overflow`] if |z| or the largest |order| is too large for a finite result, or if |z| is too small.
/// - [`Error::TotalPrecisionLoss`] if |z| or the largest |order| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
pub fn hankel2_seq_into<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    out: &mut [Complex<T>],
) -> Result<SeqInfo, Error> {
    hankel_seq_impl(HankelKind::Second, nu, z, scaling, out)
}

// ── Allocating sequence functions ──

/// Allocate the n values and fill them with `f`. Arguments that every
/// function rejects with `InvalidInput` are rejected first, so that a huge n
/// with them does not allocate (or panic in `vec!`) before the error.
#[cfg(feature = "std")]
fn seq_helper<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    n: usize,
    f: impl FnOnce(&mut [Complex<T>]) -> Result<SeqInfo, Error>,
) -> Result<BesselResult<T>, Error> {
    if n == 0 || !nu.is_finite() || !z.re.is_finite() || !z.im.is_finite() {
        return Err(Error::InvalidInput);
    }
    let zero = T::zero();
    let mut values = alloc::vec![Complex::new(zero, zero); n];
    let info = f(&mut values)?;
    Ok(BesselResult {
        values,
        underflow_count: info.underflow_count,
        status: info.status,
    })
}

#[cfg(feature = "std")]
/// Compute J<sub>ν+j</sub>(z) for j = 0, 1, …, n−1 in a single call.
///
/// Allocating version of [`besselj_seq_into`].
///
/// Requires the `std` feature (enabled by default).
///
/// Returns a [`BesselResult`] containing `n` values and an [`Accuracy`]:
/// - [`Accuracy::Normal`] — no significant precision loss detected
/// - [`Accuracy::Reduced`] — more than half of significant digits may be lost (|z| or the largest |order| very large)
///
/// The `scaling` parameter selects [`Scaling::Unscaled`] or [`Scaling::Exponential`];
/// see [crate-level docs](crate#exponential-scaling) for details.
///
/// Supports negative ν via the same reflection formula as [`besselj`].
///
/// # Example
///
/// ```
/// use complex_bessel::*;
///
/// let z = Complex::new(1.0_f64, 0.0);
///
/// // J_0(z), J_1(z), J_2(z) in one call
/// let result = besselj_seq(0.0, z, Scaling::Unscaled, 3).unwrap();
/// assert_eq!(result.values.len(), 3);
/// assert!((result.values[0].re - 0.7652).abs() < 1e-3); // J_0(1) ≈ 0.7652
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if n = 0, if z or ν is not finite (NaN or infinite), or if z = 0 and ν is a negative non-integer.
/// - [`Error::Overflow`] if |z| or the largest |order| is too large for a finite result, or if |z| is too small and ν is a negative non-integer.
/// - [`Error::TotalPrecisionLoss`] if |z| or the largest |order| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
pub fn besselj_seq<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    n: usize,
) -> Result<BesselResult<T>, Error> {
    seq_helper(nu, z, n, |out| {
        besselj_seq_impl(nu, z, scaling, out, Workspace::Heap)
    })
}

#[cfg(feature = "std")]
/// Compute Y<sub>ν+j</sub>(z) for j = 0, 1, …, n−1 in a single call.
///
/// Allocating version of [`bessely_seq_into`].
///
/// Requires the `std` feature (enabled by default).
///
/// Returns a [`BesselResult`] containing `n` values and an [`Accuracy`]:
/// - [`Accuracy::Normal`] — no significant precision loss detected
/// - [`Accuracy::Reduced`] — more than half of significant digits may be lost (|z| or the largest |order| very large)
///
/// The `scaling` parameter selects [`Scaling::Unscaled`] or [`Scaling::Exponential`];
/// see [crate-level docs](crate#exponential-scaling) for details.
///
/// Supports negative ν via the same reflection formula as [`bessely`].
///
/// # Example
///
/// ```
/// use complex_bessel::*;
///
/// let z = Complex::new(1.0_f64, 0.0);
///
/// // Y_0(z), Y_1(z), Y_2(z) in one call
/// let result = bessely_seq(0.0, z, Scaling::Unscaled, 3).unwrap();
/// assert_eq!(result.values.len(), 3);
/// assert!((result.values[0].re - 0.0883).abs() < 1e-3); // Y_0(1) ≈ 0.0883
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if n = 0, if z or ν is not finite (NaN or infinite), or if z = 0 (unless every order is a negative half-integer, where Y_ν(0) = 0).
/// - [`Error::Overflow`] if |z| or the largest |order| is too large for a finite result, or if |z| is too small (unless every order is a negative half-integer).
/// - [`Error::TotalPrecisionLoss`] if |z| or the largest |order| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
pub fn bessely_seq<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    n: usize,
) -> Result<BesselResult<T>, Error> {
    seq_helper(nu, z, n, |out| {
        bessely_seq_impl(nu, z, scaling, out, Workspace::Heap)
    })
}

#[cfg(feature = "std")]
/// Compute I<sub>ν+j</sub>(z) for j = 0, 1, …, n−1 in a single call.
///
/// Allocating version of [`besseli_seq_into`].
///
/// Requires the `std` feature (enabled by default).
///
/// Returns a [`BesselResult`] containing `n` values and an [`Accuracy`]:
/// - [`Accuracy::Normal`] — no significant precision loss detected
/// - [`Accuracy::Reduced`] — more than half of significant digits may be lost (|z| or the largest |order| very large)
///
/// The `scaling` parameter selects [`Scaling::Unscaled`] or [`Scaling::Exponential`];
/// see [crate-level docs](crate#exponential-scaling) for details.
///
/// Supports negative ν via the same reflection formula as [`besseli`].
///
/// # Example
///
/// ```
/// use complex_bessel::*;
///
/// let z = Complex::new(1.0_f64, 0.0);
///
/// // I_0(z), I_1(z), I_2(z) in one call
/// let result = besseli_seq(0.0, z, Scaling::Unscaled, 3).unwrap();
/// assert_eq!(result.values.len(), 3);
/// assert!((result.values[0].re - 1.2661).abs() < 1e-3); // I_0(1) ≈ 1.2661
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if n = 0, if z or ν is not finite (NaN or infinite), or if z = 0 and ν is a negative non-integer.
/// - [`Error::Overflow`] if |z| or the largest |order| is too large for a finite result, or if |z| is too small and ν is a negative non-integer.
/// - [`Error::TotalPrecisionLoss`] if |z| or the largest |order| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
pub fn besseli_seq<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    n: usize,
) -> Result<BesselResult<T>, Error> {
    seq_helper(nu, z, n, |out| {
        besseli_seq_impl(nu, z, scaling, out, Workspace::Heap)
    })
}

#[cfg(feature = "std")]
/// Compute K<sub>ν+j</sub>(z) for j = 0, 1, …, n−1 in a single call.
///
/// Allocating version of [`besselk_seq_into`].
///
/// Requires the `std` feature (enabled by default).
///
/// Returns a [`BesselResult`] containing `n` values and an [`Accuracy`]:
/// - [`Accuracy::Normal`] — no significant precision loss detected
/// - [`Accuracy::Reduced`] — more than half of significant digits may be lost (|z| or the largest |order| very large)
///
/// The `scaling` parameter selects [`Scaling::Unscaled`] or [`Scaling::Exponential`];
/// see [crate-level docs](crate#exponential-scaling) for details.
///
/// Supports negative ν via the same reflection formula as [`besselk`].
///
/// # Example
///
/// ```
/// use complex_bessel::*;
///
/// let z = Complex::new(1.0_f64, 0.0);
///
/// // K_0(z), K_1(z), K_2(z) in one call
/// let result = besselk_seq(0.0, z, Scaling::Unscaled, 3).unwrap();
/// assert_eq!(result.values.len(), 3);
/// assert!((result.values[0].re - 0.4211).abs() < 1e-3); // K_0(1) ≈ 0.4211
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if n = 0, if z or ν is not finite (NaN or infinite), or if z = 0.
/// - [`Error::Overflow`] if |z| or the largest |order| is too large for a finite result, or if |z| is too small.
/// - [`Error::TotalPrecisionLoss`] if |z| or the largest |order| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
pub fn besselk_seq<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    n: usize,
) -> Result<BesselResult<T>, Error> {
    seq_helper(nu, z, n, |out| besselk_seq_impl(nu, z, scaling, out))
}

#[cfg(feature = "std")]
/// Compute H<sub>ν+j</sub><sup>(1)</sup>(z) for j = 0, 1, …, n−1 in a single call.
///
/// Allocating version of [`hankel1_seq_into`].
///
/// Requires the `std` feature (enabled by default).
///
/// Returns a [`BesselResult`] containing `n` values and an [`Accuracy`]:
/// - [`Accuracy::Normal`] — no significant precision loss detected
/// - [`Accuracy::Reduced`] — more than half of significant digits may be lost (|z| or the largest |order| very large)
///
/// The `scaling` parameter selects [`Scaling::Unscaled`] or [`Scaling::Exponential`];
/// see [crate-level docs](crate#exponential-scaling) for details.
///
/// Supports negative ν via the same reflection formula as [`hankel1`].
///
/// # Example
///
/// ```
/// use complex_bessel::*;
///
/// let z = Complex::new(1.0_f64, 0.0);
///
/// // H^(1)_0(z), H^(1)_1(z) in one call
/// let result = hankel1_seq(0.0, z, Scaling::Unscaled, 2).unwrap();
/// assert_eq!(result.values.len(), 2);
/// assert!((result.values[0].im - 0.0883).abs() < 1e-3); // Im = Y_0(1) ≈ 0.0883
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if n = 0, if z or ν is not finite (NaN or infinite), or if z = 0.
/// - [`Error::Overflow`] if |z| or the largest |order| is too large for a finite result, or if |z| is too small.
/// - [`Error::TotalPrecisionLoss`] if |z| or the largest |order| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
pub fn hankel1_seq<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    n: usize,
) -> Result<BesselResult<T>, Error> {
    seq_helper(nu, z, n, |out| {
        hankel_seq_impl(HankelKind::First, nu, z, scaling, out)
    })
}

#[cfg(feature = "std")]
/// Compute H<sub>ν+j</sub><sup>(2)</sup>(z) for j = 0, 1, …, n−1 in a single call.
///
/// Allocating version of [`hankel2_seq_into`].
///
/// Requires the `std` feature (enabled by default).
///
/// Returns a [`BesselResult`] containing `n` values and an [`Accuracy`]:
/// - [`Accuracy::Normal`] — no significant precision loss detected
/// - [`Accuracy::Reduced`] — more than half of significant digits may be lost (|z| or the largest |order| very large)
///
/// The `scaling` parameter selects [`Scaling::Unscaled`] or [`Scaling::Exponential`];
/// see [crate-level docs](crate#exponential-scaling) for details.
///
/// Supports negative ν via the same reflection formula as [`hankel2`].
///
/// # Example
///
/// ```
/// use complex_bessel::*;
///
/// let z = Complex::new(1.0_f64, 0.0);
///
/// // H^(2)_0(z), H^(2)_1(z) in one call
/// let result = hankel2_seq(0.0, z, Scaling::Unscaled, 2).unwrap();
/// assert_eq!(result.values.len(), 2);
/// assert!((result.values[0].im + 0.0883).abs() < 1e-3); // Im = -Y_0(1) ≈ -0.0883
/// ```
///
/// # Errors
///
/// - [`Error::InvalidInput`] if n = 0, if z or ν is not finite (NaN or infinite), or if z = 0.
/// - [`Error::Overflow`] if |z| or the largest |order| is too large for a finite result, or if |z| is too small.
/// - [`Error::TotalPrecisionLoss`] if |z| or the largest |order| is too large for any significant digits (roughly > 10⁹ for f64, > 4·10⁶ for f32).
/// - [`Error::ConvergenceFailure`] if an internal series or recurrence does not converge (rare).
pub fn hankel2_seq<T: BesselFloat>(
    nu: T,
    z: Complex<T>,
    scaling: Scaling,
    n: usize,
) -> Result<BesselResult<T>, Error> {
    seq_helper(nu, z, n, |out| {
        hankel_seq_impl(HankelKind::Second, nu, z, scaling, out)
    })
}

// ── Tests for non-finite input rejection at the public API level ──
// Deliberately gated on test only (not std), so they run in every
// feature configuration.

#[cfg(test)]
mod non_finite_tests {
    use super::*;
    use num_complex::{Complex32, Complex64};

    #[test]
    fn bessel_non_finite_z_returns_invalid_input() {
        let nan = f64::NAN;
        for z in [
            Complex64::new(nan, 0.0),
            Complex64::new(0.0, nan),
            Complex64::new(nan, nan),
            Complex64::new(f64::INFINITY, 0.0),
        ] {
            assert!(matches!(besselj(0.0, z), Err(Error::InvalidInput)));
            assert!(matches!(besselj_scaled(1.0, z), Err(Error::InvalidInput)));
            assert!(matches!(bessely(0.0, z), Err(Error::InvalidInput)));
            assert!(matches!(besseli(0.0, z), Err(Error::InvalidInput)));
            assert!(matches!(besselk(0.0, z), Err(Error::InvalidInput)));
            assert!(matches!(hankel1(0.0, z), Err(Error::InvalidInput)));
            assert!(matches!(hankel2(0.0, z), Err(Error::InvalidInput)));
            // Negative orders exercise the reflection paths in the wrappers
            // (one function for half-integer |ν|, two otherwise).
            assert!(matches!(besselj(-2.5, z), Err(Error::InvalidInput)));
            assert!(matches!(besselj(-2.3, z), Err(Error::InvalidInput)));
            assert!(matches!(besselk(-2.5, z), Err(Error::InvalidInput)));
        }
    }

    #[test]
    fn bessel_non_finite_nu_returns_invalid_input() {
        let z = Complex64::new(1.0, 1.0);
        for nu in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(matches!(besselj(nu, z), Err(Error::InvalidInput)));
            assert!(matches!(bessely(nu, z), Err(Error::InvalidInput)));
            assert!(matches!(besseli(nu, z), Err(Error::InvalidInput)));
            assert!(matches!(besselk(nu, z), Err(Error::InvalidInput)));
            assert!(matches!(hankel1(nu, z), Err(Error::InvalidInput)));
            assert!(matches!(hankel2(nu, z), Err(Error::InvalidInput)));
        }
    }

    #[test]
    fn bessel_non_finite_f32_returns_invalid_input() {
        let z = Complex32::new(1.0, 1.0);
        assert!(matches!(
            besselj(0.0f32, Complex32::new(f32::NAN, 0.0)),
            Err(Error::InvalidInput)
        ));
        assert!(matches!(besselj(f32::NAN, z), Err(Error::InvalidInput)));
    }

    #[test]
    fn airy_non_finite_z_returns_invalid_input() {
        let nan = f64::NAN;
        for z in [
            Complex64::new(nan, 0.0),
            Complex64::new(0.0, nan),
            Complex64::new(f64::INFINITY, 0.0),
        ] {
            assert!(matches!(airy(z), Err(Error::InvalidInput)));
            assert!(matches!(airyprime(z), Err(Error::InvalidInput)));
            assert!(matches!(biry(z), Err(Error::InvalidInput)));
            assert!(matches!(biryprime(z), Err(Error::InvalidInput)));
            assert!(matches!(
                airy_raw(z, Scaling::Unscaled),
                Err(Error::InvalidInput)
            ));
            assert!(matches!(
                biry_raw(z, Scaling::Unscaled),
                Err(Error::InvalidInput)
            ));
        }
    }

    #[test]
    fn finite_overflowing_modulus_keeps_total_precision_loss() {
        // |z| overflows to infinity while both components are finite: this
        // must stay TotalPrecisionLoss (range check), not InvalidInput.
        let z = Complex64::new(1.7e308, 1.7e308);
        assert!(matches!(besselj(0.0, z), Err(Error::TotalPrecisionLoss)));
    }

    #[test]
    fn seq_non_finite_inputs_return_invalid_input() {
        let z_nan = Complex64::new(f64::NAN, 0.0);
        let z = Complex64::new(1.0, 1.0);
        let mut out = [Complex64::new(0.0, 0.0); 3];
        assert!(matches!(
            besselj_seq_into(f64::NAN, z, Scaling::Unscaled, &mut out[..2]),
            Err(Error::InvalidInput)
        ));
        assert!(matches!(
            besselj_seq_into(0.0, z_nan, Scaling::Unscaled, &mut out[..2]),
            Err(Error::InvalidInput)
        ));
        assert!(matches!(
            besselk_seq_into(-2.5, z_nan, Scaling::Unscaled, &mut out),
            Err(Error::InvalidInput)
        ));
    }
}

// ── Scaled vs unscaled consistency ──
//
// Every `_scaled` function is the unscaled one times an elementary factor, so
// the two must agree wherever both are representable. The grid reaches the
// regions where the scaled paths switch to underflow/overflow handling
// (2|Im z| above ELIM for Y, large orders), which a value comparison at
// moderate arguments does not.

/// Both components finite. Tests assert this for every `Ok` value they see,
/// before filters on the norm (which can overflow for finite components).
#[cfg(test)]
fn finite<T: BesselFloat>(v: Complex<T>) -> bool {
    v.re.is_finite() && v.im.is_finite()
}

#[cfg(test)]
mod scaling_tests {
    use super::*;
    use num_complex::Complex64;

    pub(super) type F<T> = fn(T, Complex<T>) -> Result<Complex<T>, Error>;

    pub(super) fn fns<T: BesselFloat>() -> [(&'static str, F<T>, F<T>); 6] {
        [
            ("J", besselj, besselj_scaled),
            ("Y", bessely, bessely_scaled),
            ("I", besseli, besseli_scaled),
            ("K", besselk, besselk_scaled),
            ("H1", hankel1, hankel1_scaled),
            ("H2", hankel2, hankel2_scaled),
        ]
    }

    /// Log of the factor in scaled = exp(c)·unscaled.
    fn log_factor(name: &str, z: Complex64) -> Complex64 {
        let i = Complex64::new(0.0, 1.0);
        match name {
            "J" | "Y" => Complex64::new(-z.im.abs(), 0.0),
            "I" => Complex64::new(-z.re.abs(), 0.0),
            "K" => z,
            "H1" => -i * z,
            _ => i * z,
        }
    }

    /// Compare scaled with exp(c)·unscaled, formed in log space so neither
    /// the factor nor the product overflows. Pairs where either value fails,
    /// has a non-finite norm, or lies below `floor` (underflow handling) are
    /// skipped, except that scaled I must not fail where unscaled I succeeds
    /// and exp(c)·unscaled lies in `inside` (well within the range, clear of
    /// Amos's approximate overflow and underflow tests). Only I is held to
    /// this: the scaled paths of J, Y, K, and H fail in places where the
    /// unscaled ones succeed, as in the Fortran (e.g. ZBESK with KODE = 2 at
    /// ν = 900.3, z = −360), while scaled I with ν < 0 combines I and K in
    /// this crate's reflection formula.
    fn check<T: BesselFloat>(nus: &[f64], radii: &[f64], floor: f64, inside: (f64, f64), tol: f64) {
        let to64 = |v: Complex<T>| Complex64::new(v.re.to_f64().unwrap(), v.im.to_f64().unwrap());
        let ok = |v: Complex64| v.norm().is_finite() && v.norm() > floor;
        let mut compared = 0;
        for (name, unscaled, scaled) in fns::<T>() {
            for &nu in nus {
                for &r in radii {
                    for k in 0..12 {
                        // 12 angles over the full circle, including both axes
                        let th =
                            -core::f64::consts::PI + core::f64::consts::FRAC_PI_6 * f64::from(k);
                        let z = Complex::from_polar(T::from_f64(r), T::from_f64(th));
                        let nu_t = T::from_f64(nu);
                        let (ru, rs) = (unscaled(nu_t, z), scaled(nu_t, z));
                        for v in [&ru, &rs].into_iter().flatten() {
                            assert!(finite(*v), "{name}: nu={nu}, z={z:?}: Ok({v:?})");
                        }
                        let (u, s) = match (ru, rs) {
                            (Ok(u), Ok(s)) => (to64(u), to64(s)),
                            (Ok(u), Err(e)) if name == "I" && ok(to64(u)) => {
                                let u = to64(u);
                                let m = (u.ln() + log_factor(name, to64(z))).exp().norm();
                                assert!(
                                    !(m > inside.0 && m < inside.1),
                                    "{name}: nu={nu}, z={z:?}: scaled failed with {e:?}, \
                                     exp(c)*unscaled has norm {m:e}"
                                );
                                continue;
                            }
                            _ => continue,
                        };
                        if !ok(u) || !ok(s) {
                            continue;
                        }
                        let expected = (u.ln() + log_factor(name, to64(z))).exp();
                        let err = (s - expected).norm() / expected.norm();
                        assert!(
                            err < tol,
                            "{name}: nu={nu}, z={z:?}: scaled={s:?}, exp(c)*unscaled={expected:?}, \
                             rel_err={err:e}"
                        );
                        compared += 1;
                    }
                }
            }
        }
        assert!(compared > 0);
    }

    #[test]
    fn scaled_matches_unscaled_f64() {
        // Radii past ELIM/2 ≈ 350 with orders up to beyond |z|. Observed up to
        // ~6e-13 (large ν and |z|); a lost or mis-scaled term gives O(1).
        // At ν = -800.5 and -900.3 the K term of the reflection formula for
        // I dominates while exp(-2·|Re z|) is below the smallest normal
        // number, and where |ν| is well above |z|, Amos's scaled K overflows
        // (for Re z < 0 its overflow test fails) although exp(-|Re z|)·K
        // does not.
        check::<f64>(
            &[
                -900.3, -800.5, -575.3, -45.7, -0.3, 0.0, 0.3, 2.5, 45.7, 250.0, 575.0, 800.0,
                1200.0,
            ],
            &[0.5, 5.0, 40.0, 200.0, 360.0, 450.0, 600.0],
            1e-290,
            (1e-280, 1e280),
            1e-10,
        );
    }

    #[test]
    fn scaled_matches_unscaled_f32() {
        // ELIM/2 ≈ 40 in f32. Observed up to ~4e-5. ν = -100.5 and -90.3 as
        // ν = -900.3 and -800.5 in f64.
        check::<f32>(
            &[-100.5, -90.3, -25.7, 0.0, 0.3, 2.5, 25.7, 65.0, 90.0, 130.0],
            &[0.5, 5.0, 20.0, 41.0, 50.0, 60.0, 75.0],
            1e-30,
            (1e-30, 1e30),
            1e-3,
        );
    }
}

// ── Airy identities ──
//
// Rules that tie the four Airy functions together over the whole plane: the
// scaling factors, the connection formula giving Bi from Ai at rotated
// arguments, and the Wronskian. Points lie on circles at 25 angles kπ/12,
// formed in f64 so that ±π land on either side of the negative real axis
// (the branch cut of ζ), plus the four exact axis points.

#[cfg(test)]
mod airy_identity_tests {
    use super::*;
    use num_complex::Complex64;

    type AiryFn<T> = fn(Complex<T>) -> Result<Complex<T>, Error>;

    fn circle(r: f64) -> impl Iterator<Item = Complex64> {
        let angles = (-12..=12).map(move |k| {
            let th = core::f64::consts::PI / 12.0 * f64::from(k);
            Complex64::new(r * th.cos(), r * th.sin())
        });
        let axes = [(r, 0.0), (-r, 0.0), (0.0, r), (0.0, -r)];
        angles.chain(axes.into_iter().map(|(x, y)| Complex64::new(x, y)))
    }

    fn to_t<T: BesselFloat>(z: Complex64) -> Complex<T> {
        Complex::new(T::from_f64(z.re), T::from_f64(z.im))
    }

    fn to64<T: BesselFloat>(v: Complex<T>) -> Complex64 {
        Complex64::new(v.re.to_f64().unwrap(), v.im.to_f64().unwrap())
    }

    /// ζ = (2/3) z^(3/2) on the principal branch.
    fn zeta(z: Complex64) -> Complex64 {
        z * z.sqrt() * (2.0 / 3.0)
    }

    /// Scaled = exp(c)·unscaled with c = ζ (Ai, Ai′) or −|Re ζ| (Bi, Bi′),
    /// compared in log space. Where the unscaled value is finite, the scaled
    /// one must exist too.
    fn check_scaled<T: BesselFloat>(radii: &[f64], floor: f64, tol: f64) {
        let pairs: [(&str, AiryFn<T>, AiryFn<T>); 4] = [
            ("Ai", airy, airy_scaled),
            ("Ai'", airyprime, airyprime_scaled),
            ("Bi", biry, biry_scaled),
            ("Bi'", biryprime, biryprime_scaled),
        ];
        let mut compared = 0;
        for (name, unscaled, scaled) in pairs {
            for &r in radii {
                for z in circle(r) {
                    let (ru, rs) = (unscaled(to_t(z)), scaled(to_t(z)));
                    for v in [&ru, &rs].into_iter().flatten() {
                        assert!(finite(*v), "{name}: z={z}: Ok({v:?})");
                    }
                    let Ok(u) = ru else { continue };
                    let u = to64(u);
                    let s = to64(rs.unwrap_or_else(|e| {
                        panic!("{name}: z={z}: unscaled {u} but scaled failed with {e:?}")
                    }));
                    if !(u.norm().is_finite() && u.norm() > floor && s.norm() > floor) {
                        continue;
                    }
                    let c = if name.starts_with("Ai") {
                        zeta(z)
                    } else {
                        Complex64::new(-zeta(z).re.abs(), 0.0)
                    };
                    let expected = (u.ln() + c).exp();
                    let err = (s - expected).norm() / expected.norm();
                    assert!(
                        err < tol,
                        "{name}: z={z}: scaled={s}, exp(c)*unscaled={expected}, rel_err={err:e}"
                    );
                    compared += 1;
                }
            }
        }
        assert!(
            compared > 100 * radii.len(),
            "only {compared} points compared"
        );
    }

    #[test]
    fn airy_scaled_matches_unscaled_f64() {
        // Observed up to ~1e-13; a wrong factor or branch gives O(1).
        // Where |Re ζ| ≥ ALIM (from |z| ≈ 99.8), unscaled ZAIRY rescales by
        // IFLAG and ZBIRY by SFAC. r = 101 reaches IFLAG = 2 on +x, kept by the
        // floor (Ai ≈ 1e-295). IFLAG = 1 (Re ζ ≤ −ALIM) needs r = 106: at
        // r = 101 only arg z = ±2π/3 qualifies, where Ai returns Overflow
        // (Amos's underflow test on the K term).
        check_scaled::<f64>(
            &[0.3, 0.9, 1.5, 5.0, 20.0, 60.0, 90.0, 101.0, 106.0],
            1e-300,
            1e-11,
        );
    }

    #[test]
    fn airy_scaled_matches_unscaled_f32() {
        // Observed up to ~1.2e-5.
        // As in f64 with ALIM ≈ 63.8 (from |z| ≈ 20.9): r = 22 reaches IFLAG = 2,
        // kept by the floor (Ai ≈ 1.7e-31, Ai′ ≈ 8e-31), r = 23 IFLAG = 1.
        check_scaled::<f32>(&[0.3, 0.9, 1.5, 5.0, 12.0, 20.0, 22.0, 23.0], 1e-33, 1e-4);
    }

    /// DLMF 9.2.10–9.2.11 with ω = exp(2πi/3):
    /// Bi(z) = e^{πi/6} Ai(zω) + e^{−πi/6} Ai(zω̄),
    /// Bi′(z) = e^{5πi/6} Ai′(zω) + e^{−5πi/6} Ai′(zω̄).
    /// The error is taken relative to |Bi| + |t1| + |t2|, since the two terms
    /// cancel where Bi is small.
    fn check_connection<T: BesselFloat>(radii: &[f64], tol: f64) {
        let omega = Complex64::from_polar(1.0, 2.0 * core::f64::consts::FRAC_PI_3);
        let cases: [(&str, AiryFn<T>, AiryFn<T>, f64); 2] = [
            ("Bi", biry, airy, core::f64::consts::FRAC_PI_6),
            (
                "Bi'",
                biryprime,
                airyprime,
                5.0 * core::f64::consts::FRAC_PI_6,
            ),
        ];
        let mut compared = 0;
        for (name, bi, ai, phase) in cases {
            for &r in radii {
                for z in circle(r) {
                    let rs = [bi(to_t(z)), ai(to_t(z * omega)), ai(to_t(z * omega.conj()))];
                    for v in rs.iter().flatten() {
                        assert!(finite(*v), "{name}: z={z}: Ok({v:?})");
                    }
                    let [Ok(b), Ok(a1), Ok(a2)] = rs else {
                        continue;
                    };
                    let b = to64(b);
                    let t1 = Complex64::from_polar(1.0, phase) * to64(a1);
                    let t2 = Complex64::from_polar(1.0, -phase) * to64(a2);
                    let scale = b.norm() + t1.norm() + t2.norm();
                    if !scale.is_finite() {
                        continue;
                    }
                    let err = (b - t1 - t2).norm() / scale;
                    assert!(err < tol, "{name}: z={z}: {b} vs {t1} + {t2}, err={err:e}");
                    compared += 1;
                }
            }
        }
        assert!(
            compared > 40 * radii.len(),
            "only {compared} points compared"
        );
    }

    #[test]
    fn biry_matches_connection_formula_f64() {
        // Observed up to ~1.7e-13; a sign or branch error in Bi gives O(1).
        // r = 106 reaches ZBIRY's SFAC and IFLAG = 1 in an Ai term (arg z =
        // ±π/12, ±7π/12, ±3π/4). At r = 101 every point with |Re ζ| ≥ ALIM
        // needs Ai at arg = ±2π/3, which returns Overflow, so it is skipped.
        // IFLAG = 2 terms are too small here to show.
        check_connection::<f64>(
            &[0.3, 0.9, 1.5, 3.0, 8.0, 20.0, 60.0, 95.0, 101.0, 106.0],
            1e-11,
        );
    }

    #[test]
    fn biry_matches_connection_formula_f32() {
        // Observed up to ~7e-6. As in f64, r = 23 reaches SFAC and IFLAG = 1.
        check_connection::<f32>(&[0.3, 0.9, 1.5, 3.0, 8.0, 15.0, 22.0, 23.0], 1e-4);
    }

    /// Ai·Bi′ − Ai′·Bi = f/π with f = 1 (unscaled) or exp(ζ − |Re ζ|)
    /// (scaled). Where Re ζ < 0 the two products cancel to a W about
    /// e^(−2|Re ζ|) times their size (unscaled: the products grow; scaled: W
    /// shrinks), so the error is taken relative to that size: this pins the
    /// derivatives to the values at small |z| and wherever Re ζ > 0, while the
    /// connection formula above checks Bi's branches at every radius.
    fn check_wronskian<T: BesselFloat>(radii: &[f64], tol: f64) {
        for scaling in [Scaling::Unscaled, Scaling::Exponential] {
            let mut compared = 0;
            for &r in radii {
                for z in circle(r) {
                    let zt = to_t::<T>(z);
                    let rs = [
                        airy_raw(zt, scaling),
                        airyprime_raw(zt, scaling),
                        biry_raw(zt, scaling),
                        biryprime_raw(zt, scaling),
                    ];
                    for v in rs.iter().flatten() {
                        assert!(finite(v.value), "{scaling:?} z={z}: Ok({:?})", v.value);
                    }
                    let [Ok(a), Ok(ap), Ok(b), Ok(bp)] = rs else {
                        continue;
                    };
                    let (a, ap, b, bp) =
                        (to64(a.value), to64(ap.value), to64(b.value), to64(bp.value));
                    let f = match scaling {
                        Scaling::Unscaled => Complex64::new(1.0, 0.0),
                        Scaling::Exponential => (zeta(z) - zeta(z).re.abs()).exp(),
                    };
                    let scale = (a * bp).norm() + (ap * b).norm();
                    if !scale.is_finite() {
                        continue;
                    }
                    let w = a * bp - ap * b;
                    let err = (w - f / core::f64::consts::PI).norm() / scale;
                    assert!(err < tol, "{scaling:?} z={z}: W={w}, err={err:e}");
                    compared += 1;
                }
            }
            assert!(
                compared > 20 * radii.len(),
                "only {compared} points compared"
            );
        }
    }

    #[test]
    fn airy_wronskian_f64() {
        // Observed up to ~3e-14 (r = 8).
        // r = 101 reaches ZAIRY's IFLAG = 2 and ZBIRY's SFAC on +x, where W is
        // comparable to the products. No IFLAG = 1 point is compared (at
        // r = 101 only arg ±2π/3 qualifies, where Ai returns Overflow); the
        // scaled and connection tests cover it. At r = 150, past the unscaled
        // overflow limit (|z| ≈ 103), mostly the scaled form is compared.
        check_wronskian::<f64>(
            &[0.3, 0.9, 1.5, 3.0, 8.0, 20.0, 60.0, 95.0, 101.0, 150.0],
            1e-12,
        );
    }

    #[test]
    fn airy_wronskian_f32() {
        // Observed up to ~1.8e-5 (r = 30).
        // r = 30 is past the unscaled overflow limit (|z| ≈ 24). Its IFLAG = 1
        // points (arg ±π/2, ±5π/6) lie where the products cancel, so a factor
        // shared by Ai and Ai′ does not show there.
        check_wronskian::<f32>(&[0.3, 0.9, 1.5, 3.0, 8.0, 15.0, 22.0, 30.0], 1e-4);
    }
}

#[cfg(test)]
mod special_value_tests {
    use super::scaling_tests::fns;
    use super::*;

    type AiryFn<T> = fn(Complex<T>) -> Result<Complex<T>, Error>;
    type AiryRawFn<T> = fn(Complex<T>, Scaling) -> Result<AiryResult<T>, Error>;

    /// As in Amos, a real or imaginary part of −0 must give the same result
    /// as +0: on the negative real axis the functions with a branch cut take
    /// their values from above it, and the Airy functions are entire.
    fn check_signed_zero<T: BesselFloat>() {
        let airy_fns: [(&str, AiryFn<T>); 8] = [
            ("Ai", airy),
            ("Ai'", airyprime),
            ("Bi", biry),
            ("Bi'", biryprime),
            ("Ai scaled", airy_scaled),
            ("Ai' scaled", airyprime_scaled),
            ("Bi scaled", biry_scaled),
            ("Bi' scaled", biryprime_scaled),
        ];
        let raw_fns: [(&str, AiryRawFn<T>); 4] = [
            ("Ai raw", airy_raw),
            ("Ai' raw", airyprime_raw),
            ("Bi raw", biry_raw),
            ("Bi' raw", biryprime_raw),
        ];
        let zero = T::zero();
        // Power series (|z| <= 1) and the K/I paths, up to the overflow limits
        for x in [0.5, 2.0, 5.0, 50.0, 105.0] {
            let x = T::from_f64(x);
            for (plus, minus) in [
                (Complex::new(-x, zero), Complex::new(-x, -zero)),
                (Complex::new(x, zero), Complex::new(x, -zero)),
                (Complex::new(zero, x), Complex::new(-zero, x)),
                (Complex::new(zero, -x), Complex::new(-zero, -x)),
            ] {
                for (name, f) in airy_fns {
                    assert_eq!(f(plus), f(minus), "{name}: {plus:?} vs {minus:?}");
                }
                for (name, f) in raw_fns {
                    for scaling in [Scaling::Unscaled, Scaling::Exponential] {
                        assert_eq!(
                            f(plus, scaling),
                            f(minus, scaling),
                            "{name} {scaling:?}: {plus:?} vs {minus:?}"
                        );
                    }
                }
                for (name, unscaled, scaled) in fns::<T>() {
                    for nu in [0.0, 0.3, 1.0, 2.5, -0.3, -2.5, 90.5] {
                        let nu = T::from_f64(nu);
                        for f in [unscaled, scaled] {
                            assert_eq!(
                                f(nu, plus),
                                f(nu, minus),
                                "{name}: nu={nu:?}, {plus:?} vs {minus:?}"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn signed_zero_matches_positive_zero_f64() {
        check_signed_zero::<f64>();
    }

    #[test]
    fn signed_zero_matches_positive_zero_f32() {
        check_signed_zero::<f32>();
    }

    /// For half-integer |ν|, cos(νπ) = 0, so J_{−ν} = −sin(νπ)·Y_ν and
    /// Y_{−ν} = sin(νπ)·J_ν: the result (or error) is that of the one
    /// remaining function, even where the vanishing one overflows (Y_ν for
    /// large ν and small |z|) or is undefined (Y_ν at z = 0).
    fn check_negative_half_integer<T: BesselFloat>(orders: &[f64]) {
        let zero = T::zero();
        let zs = [
            Complex::new(T::one(), zero),
            Complex::new(T::from_f64(100.0), zero),
            Complex::from_polar(T::from_f64(0.3), T::one()),
            Complex::from_polar(T::from_f64(5.0), T::from_f64(2.0)),
            Complex::new(zero, zero),
        ];
        let pairs: [(&str, scaling_tests::F<T>, scaling_tests::F<T>); 2] = [
            ("unscaled", besselj, bessely),
            ("scaled", besselj_scaled, bessely_scaled),
        ];
        for &a in orders {
            let a = T::from_f64(a);
            let s = utils::sinpi(a);
            for (name, j, y) in pairs {
                for z in zs {
                    assert_eq!(
                        y(-a, z),
                        j(a, z).map(|v| v * s),
                        "Y {name}: nu={:?}, z={z:?}",
                        -a
                    );
                    assert_eq!(
                        j(-a, z),
                        y(a, z).map(|v| -(v * s)),
                        "J {name}: nu={:?}, z={z:?}",
                        -a
                    );
                }
            }
        }
    }

    #[test]
    fn negative_half_integer_needs_one_function_f64() {
        check_negative_half_integer::<f64>(&[0.5, 2.5, 10.5, 150.5, 200.5, 519.5]);
    }

    #[test]
    fn negative_half_integer_needs_one_function_f32() {
        check_negative_half_integer::<f32>(&[0.5, 2.5, 10.5, 30.5, 40.5, 150.5]);
    }

    /// Above FNUL, the uniform expansions (ZUNI2, ZUNK2) evaluate the Airy
    /// function at about (1.5|z|)^(2/3), beyond the Airy functions' own range
    /// limit once |z| exceeds about 7.2e8. Amos leaves the result undefined
    /// there; these values were 0 (or, for Y, missing the K part). The
    /// Wronskians (DLMF 10.5.2, 10.5.5, 10.28.2) rule out a zero or a missing term.
    /// They cannot see a phase error common to ν and ν + 1; against mpmath
    /// the error here is up to ~3e-5, as at smaller |z| (status `Reduced`).
    #[test]
    fn uniform_expansion_beyond_airy_range_f64() {
        use core::f64::consts::{FRAC_PI_2, PI};
        let czero = Complex::new(0.0, 0.0);
        let check =
            |what: &str, nu: f64, z: Complex<f64>, w: Complex<f64>, expected: Complex<f64>| {
                let err = (w - expected).norm() / expected.norm();
                assert!(err < 1e-5, "{what}: nu={nu}, z={z:?}, rel_err={err:e}");
            };
        // Within ~30° of the real axis (H, J, Y) or the imaginary axis (I, K),
        // where ZUNI2 and ZUNK2 are used
        let args = [
            0.0,
            0.3,
            FRAC_PI_2 - 0.3,
            FRAC_PI_2,
            FRAC_PI_2 + 0.3,
            PI - 0.3,
            PI,
            -0.3,
            -FRAC_PI_2,
            -FRAC_PI_2 + 0.3,
        ];
        // ν = 1e5 also takes J and I through ZUNI2 (2|z| < ν²)
        for nu in [86.0, 90.5, 1000.0, 1e5] {
            for r in [7.5e8, 9e8, 1.05e9] {
                for th in args {
                    let z = Complex::from_polar(r, th);
                    // H1·H2 (the scaling factors cancel), from single values and from one call
                    let h1 = |n: f64| hankel1_scaled(n, z).unwrap();
                    let h2 = |n: f64| hankel2_scaled(n, z).unwrap();
                    let expected = Complex::new(0.0, 4.0 / PI) / z;
                    let w = h1(nu) * h2(nu + 1.0) - h1(nu + 1.0) * h2(nu);
                    check("H single", nu, z, w, expected);
                    let (mut s1, mut s2) = ([czero; 2], [czero; 2]);
                    hankel1_seq_into(nu, z, Scaling::Exponential, &mut s1).unwrap();
                    hankel2_seq_into(nu, z, Scaling::Exponential, &mut s2).unwrap();
                    check("H seq", nu, z, s1[0] * s2[1] - s1[1] * s2[0], expected);
                    // I·K for Re z ≥ 0, where the scaling factors leave exp(i Im z)
                    if z.re >= 0.0 {
                        let i = |n: f64| besseli_scaled(n, z).unwrap();
                        let k = |n: f64| besselk_scaled(n, z).unwrap();
                        let w = i(nu) * k(nu + 1.0) + i(nu + 1.0) * k(nu);
                        let expected = Complex::from_polar(1.0, z.im) / z;
                        check("I K", nu, z, w, expected);
                    }
                }
                for x in [r, -r] {
                    let z = Complex::new(x, 0.0);
                    let j = |n: f64| besselj(n, z).unwrap();
                    let y = |n: f64| bessely(n, z).unwrap();
                    let w = j(nu) * y(nu + 1.0) - j(nu + 1.0) * y(nu);
                    check("J Y", nu, z, w, Complex::new(-2.0 / PI, 0.0) / z);
                }
            }
        }
    }

    /// Scaled K and H continued across the imaginary axis (ZACON) combine
    /// K(−z), rescaled by exp(−2z), with I(−z). Fortran rounds the phase of
    /// that rescaling to an ulp of 2·Im z, a relative error of up to eps·|z|.
    /// Half-integer orders have closed forms (DLMF 10.49.12, 10.16.2, 10.39.1);
    /// the points are where the K term is not negligible (near the imaginary
    /// axis for K and I, near the real axis for H). The K sequence (n = 5)
    /// reaches ZACON's second and loop calls and its IUF = 3 recovery.
    fn check_scaled_continuation<T: BesselFloat>(radii: &[f64], tol: f64) {
        use core::f64::consts::PI;
        let to64 = |z: Complex<T>| Complex::new(z.re.to_f64().unwrap(), z.im.to_f64().unwrap());
        // √(2/(πz)) on the principal branch (the reciprocal of z would flip
        // the sign of a zero imaginary part)
        let rt = |z: Complex<f64>| Complex::new((2.0 / PI).sqrt(), 0.0) / z.sqrt();
        // K_{n+1/2}(z)·e^z = √(π/(2z)) Σ_{k=0}^{n} (n+k)!/(k!(n−k)!) (2z)^−k
        let k_half = |n: usize, z: Complex<f64>| {
            let (mut sum, mut term, mut c) = (Complex::new(0.0, 0.0), Complex::new(1.0, 0.0), 1.0);
            for k in 0..=n {
                sum += term * c;
                c *= ((n + k + 1) * (n - k)) as f64 / (k + 1) as f64;
                term /= z * 2.0;
            }
            rt(z) * (PI / 2.0) * sum
        };
        let check =
            |what: &str, z: Complex<T>, v: Complex<T>, expected: Complex<f64>, scale: f64| {
                let err = (to64(v) - expected).norm() / scale;
                assert!(
                    err < tol,
                    "{what}: z={z:?}, value={v:?}, expected={expected:?}, err={err:e}"
                );
            };
        let i = Complex::new(0.0, 1.0);
        let half = T::from_f64(0.5);
        let three_halves = T::from_f64(1.5);
        for &r in radii {
            for d in [1e-3, 1.0, 5.0] {
                // K and I(−1/2) just left of the imaginary axis
                for z in [Complex::new(-d, r), Complex::new(-d, -r)] {
                    let z = Complex::new(T::from_f64(z.re), T::from_f64(z.im));
                    let z64 = to64(z);
                    let k0 = k_half(0, z64);
                    check("K 1/2", z, besselk_scaled(half, z).unwrap(), k0, k0.norm());
                    let k1 = k_half(1, z64);
                    check(
                        "K 3/2",
                        z,
                        besselk_scaled(three_halves, z).unwrap(),
                        k1,
                        k1.norm(),
                    );
                    let mut seq = [Complex::new(T::zero(), T::zero()); 5];
                    besselk_seq_into(half, z, Scaling::Exponential, &mut seq).unwrap();
                    for (n, &v) in seq.iter().enumerate() {
                        let k = k_half(n, z64);
                        check("K seq", z, v, k, k.norm());
                    }
                    // I_{−1/2}(z) = √(2/(πz))·cosh z, scaled by exp(−|Re z|);
                    // relative to √(2/(π|z|)), as cosh z can be small
                    let x = z64.re.abs();
                    let cosh = (Complex::from_polar((z64.re - x).exp(), z64.im)
                        + Complex::from_polar((-z64.re - x).exp(), -z64.im))
                        / 2.0;
                    let ri = rt(z64);
                    check(
                        "I -1/2",
                        z,
                        besseli_scaled(-half, z).unwrap(),
                        ri * cosh,
                        ri.norm(),
                    );
                }
                // H(1) below and H(2) above the real axis, and H(2) on its negative part
                for (z, h2) in [
                    (Complex::new(r, -d), false),
                    (Complex::new(-r, -d), false),
                    (Complex::new(r, d), true),
                    (Complex::new(-r, d), true),
                    (Complex::new(-r, 0.0), true),
                ] {
                    let z = Complex::new(T::from_f64(z.re), T::from_f64(z.im));
                    let z64 = to64(z);
                    let s = rt(z64);
                    let (f, e0, e1): (scaling_tests::F<T>, _, _) = if h2 {
                        (hankel2_scaled, i * s, -s * (1.0 - i / z64))
                    } else {
                        (hankel1_scaled, -i * s, -s * (1.0 + i / z64))
                    };
                    let name = if h2 { "H2" } else { "H1" };
                    check(name, z, f(half, z).unwrap(), e0, e0.norm());
                    check(name, z, f(three_halves, z).unwrap(), e1, e1.norm());
                }
            }
        }
    }

    #[test]
    fn scaled_continuation_phase_f64() {
        // The old error is up to eps·|z|, ~2e-8 at |z| = 1e8
        check_scaled_continuation::<f64>(&[1e2, 1e4, 1e6, 1e8, 1e9], 1e-13);
    }

    #[test]
    fn scaled_continuation_phase_f32() {
        // The old error reaches ~0.2 at |z| = 4e6
        check_scaled_continuation::<f32>(&[1e2, 1e3, 1e4, 1e6, 4e6], 2e-6);
    }

    /// Y_{−ν} = sin(νπ)·J_ν + cos(νπ)·Y_ν next to a half-integer ν: the small
    /// cos(νπ) multiplies the large Y_ν, so it needs full relative accuracy.
    /// Checked by the recurrence Y_{μ−1} + Y_{μ+1} = (2μ/z)·Y_μ on single
    /// values at orders μ = −(k + ½) + d, exact in f64 with their neighbours,
    /// on and off the real axis.
    #[test]
    fn bessely_negative_order_near_half_integer() {
        // Observed up to 2.5e-15; a plain cos(νπ) gives up to 1.2e-3
        // k = 0: μ + 1 is positive, so the recurrence links the reflection to
        // Y of positive order
        for k in [0.0, 1.0, 2.0, 7.0, 20.0] {
            for d in [2f64.powi(-30), -(2f64.powi(-40)), 2f64.powi(-20)] {
                let mu = -(k + 0.5) + d;
                for z in [
                    Complex::new(1e-5, 0.0),
                    Complex::new(0.7, 0.0),
                    Complex::new(0.5, 0.5),
                    Complex::new(-3.0, 0.5),
                    Complex::new(0.0, 2.0),
                ] {
                    let y = |nu: f64| bessely(nu, z).unwrap();
                    let (lo, mid, hi) = (y(mu - 1.0), y(mu), y(mu + 1.0));
                    let rhs = mid * (2.0 * mu) / z;
                    let err = (lo + hi - rhs).norm() / lo.norm().max(hi.norm()).max(rhs.norm());
                    assert!(err < 1e-13, "mu={mu}, z={z}: rel {err:e}");
                }
            }
        }
    }

    /// f32 version of `uniform_expansion_beyond_airy_range_f64`. Amos's
    /// single-precision algorithm keeps few correct digits at this |z| (as
    /// just below this range), so only the magnitudes are checked:
    /// |H(1,2)| ≈ √(2/(π|z|)) and |K| ≈ √(π/(2|z|)) for |z| ≫ ν², which rules
    /// out the former zeros. Half-integer orders avoid the 2·cos(νπ) term that
    /// H(2) picks up across the negative real axis; points on the axes
    /// are exact, as `from_polar` would put them off by ~0.3 in f32. Observed
    /// ratios are within 1%.
    #[test]
    fn uniform_expansion_beyond_airy_range_f32() {
        let polar = Complex::from_polar;
        for r in [3e6_f32, 4e6] {
            // The axes, and 0.3 rad on either side of them
            let points = [
                Complex::new(r, 0.0),
                Complex::new(-r, 0.0),
                Complex::new(0.0, r),
                Complex::new(0.0, -r),
                polar(r, 0.3),
                polar(r, 1.27),
                polar(r, 1.87),
                polar(r, 2.84),
                polar(r, -0.3),
                polar(r, -1.27),
                polar(r, -1.87),
                polar(r, -2.84),
            ];
            for (nu, z) in [35.5_f32, 40.5, 100.5]
                .into_iter()
                .flat_map(|nu| points.map(|z| (nu, z)))
            {
                let s = (z.norm() * core::f32::consts::FRAC_PI_2).sqrt();
                for (name, v) in [
                    ("H1", hankel1_scaled(nu, z).unwrap() * s),
                    ("H2", hankel2_scaled(nu, z).unwrap() * s),
                    (
                        "K",
                        besselk_scaled(nu, z).unwrap() * (s / core::f32::consts::FRAC_PI_2),
                    ),
                ] {
                    // On the negative real axis H(2) is continued from two
                    // terms of equal weight, whose f32 phase noise leaves
                    // even the magnitude off by up to ~2.7
                    if name == "H2" && z.im == 0.0 && z.re < 0.0 {
                        continue;
                    }
                    let m = v.norm();
                    assert!(
                        (0.5..2.0).contains(&m),
                        "{name}: nu={nu}, z={z:?}, ratio={m}"
                    );
                }
            }
        }
    }

    type SeqIntoFn<T> = fn(T, Complex<T>, Scaling, &mut [Complex<T>]) -> Result<SeqInfo, Error>;

    /// At z = 0 a pole gives InvalidInput for every |ν|, also beyond the range
    /// limit, where Amos's J and I report TotalPrecisionLoss before the pole
    /// (in Y or K) is reached. Finite values (J, I at integer orders, Y at
    /// negative half-integers) come from Amos's J or I, so they are Ok, or
    /// TotalPrecisionLoss for |ν| beyond that limit (as ZBESJ for ν ≥ 0).
    fn check_zero_z_poles<T: BesselFloat>(mags: &[f64]) {
        let seq_fns: [(&str, SeqIntoFn<T>); 6] = [
            ("J", besselj_seq_into),
            ("Y", bessely_seq_into),
            ("I", besseli_seq_into),
            ("K", besselk_seq_into),
            ("H1", hankel1_seq_into),
            ("H2", hankel2_seq_into),
        ];
        let z = Complex::new(T::zero(), T::zero());
        let half = T::from_f64(0.5);
        for &m in mags {
            // The float decides the class: e.g. f32 5e6 + 0.3 rounds to 5e6 + 0.5
            for off in [0.0, 0.5, 0.3] {
                let nu = -(T::from_f64(m) + T::from_f64(off));
                let small = m + off <= 1e5;
                for n in [1, 3] {
                    // Classes from the orders ν + j themselves, without the
                    // crate's integer and half-integer tests
                    let orders = (0..n).map(|j| nu + T::from_f64(j as f64));
                    let ji_pole = orders.clone().any(|o| o < T::zero() && o != o.floor());
                    let y_pole = orders
                        .clone()
                        .any(|o| !(o < T::zero() && o - o.floor() == half));
                    let pole = |name: &str| match name {
                        "J" | "I" => ji_pole,
                        "Y" => y_pole,
                        _ => true,
                    };
                    let check = |name: &str, what: &str, r: Result<(), Error>| {
                        let ok = match r {
                            Err(Error::InvalidInput) => pole(name),
                            Ok(()) => !pole(name),
                            Err(Error::TotalPrecisionLoss) => !pole(name) && !small,
                            Err(_) => false,
                        };
                        assert!(ok, "{name} {what}: nu={nu:?}, n={n}: {r:?}");
                    };
                    if n == 1 {
                        for (name, unscaled, scaled) in fns::<T>() {
                            check(name, "single", unscaled(nu, z).map(|_| ()));
                            check(name, "single scaled", scaled(nu, z).map(|_| ()));
                        }
                    }
                    for (name, f) in seq_fns {
                        for scaling in [Scaling::Unscaled, Scaling::Exponential] {
                            let mut out = [z; 3];
                            check(name, "seq", f(nu, z, scaling, &mut out[..n]).map(|_| ()));
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn zero_z_poles_are_invalid_input_f64() {
        // Range limit ≈ 1.07e9; i64 ends at 2^63 ≈ 9.22e18
        check_zero_z_poles::<f64>(&[
            0.5, 1.0, 3.0, 1e5, 1e9, 2e9, 1e10, 1e15, 4.5e15, 1e18, 9.2e18, 9.3e18, 1e19, 1e20,
            1e300,
        ]);
    }

    #[test]
    fn zero_z_poles_are_invalid_input_f32() {
        // Range limit 2^22 ≈ 4.19e6; no fractions left from 2^23 ≈ 8.4e6
        check_zero_z_poles::<f32>(&[
            0.5, 3.0, 1e5, 4e6, 4194304.0, 5e6, 1.6e7, 1e9, 9.3e18, 1e20, 1e38,
        ]);
    }
}

// ── Tests for _seq functions (negative orders, recurrence paths) ──

#[cfg(test)]
mod axis_tests {
    //! Components of values on the real and imaginary axes, against
    //! independent oracles for the real functions of order m = |ν| at x > 0:
    //! power series (J, I), half-integer and integral formulas (Y, K).
    //! Expected values use the |ν|-basis formulas (DLMF, with the reflection
    //! formulas merged in); the signed-ν formulas would cancel for some rows.
    use super::*;
    use crate::algo::gamln::gamln;
    use crate::utils::{cospi, sinpi};

    const PI: f64 = core::f64::consts::PI;

    /// (sign, ln|Γ(t)|) for t not a non-positive integer.
    fn lgamma_sign(t: f64) -> (f64, f64) {
        if t > 0.0 {
            (1.0, gamln(t).unwrap())
        } else {
            let s = sinpi(t);
            (s.signum(), PI.ln() - s.abs().ln() - gamln(1.0 - t).unwrap())
        }
    }

    /// exp(−shift)·Σ_k (∓1)^k (x/2)^{2k+ν} / (k!·Γ(k+ν+1)): J_ν (alternating)
    /// or I_ν, for any real ν that is not a negative integer.
    fn series(nu: f64, x: f64, alternating: bool, shift: f64) -> f64 {
        let lx = (x / 2.0).ln();
        let mut sum = 0.0;
        for k in 0..5000usize {
            let kf = k as f64;
            let (sg, lg) = lgamma_sign(kf + nu + 1.0);
            let lkf = gamln(kf + 1.0).unwrap();
            let mag = ((2.0 * kf + nu) * lx - lkf - lg - shift).exp();
            let term = if alternating && k % 2 == 1 {
                -sg * mag
            } else {
                sg * mag
            };
            sum += term;
            if kf > x && term.abs() <= 1e-18 * sum.abs() {
                return sum;
            }
        }
        panic!("series did not converge: nu={nu}, x={x}");
    }

    fn near_integer(m: f64) -> bool {
        (m - m.round()).abs() < 1e-3
    }

    fn half_integer(m: f64) -> bool {
        (m - 0.5).fract() == 0.0
    }

    /// Y_m(x), if an accurate oracle exists (not for integer or near-integer m).
    fn y_oracle(m: f64, x: f64) -> Option<f64> {
        if half_integer(m) {
            // Y_{n+½} = (−1)^{n+1} J_{−n−½}
            let n = (m - 0.5) as i64;
            let sign = if n % 2 == 0 { -1.0 } else { 1.0 };
            Some(sign * series(-m, x, true, 0.0))
        } else if near_integer(m) || x >= m {
            None
        } else {
            // J_{−m} dominates J_m·cos for x < m: no cancellation
            Some((series(m, x, true, 0.0) * cospi(m) - series(-m, x, true, 0.0)) / sinpi(m))
        }
    }

    /// exp(x)·K_m(x), if an accurate oracle exists.
    fn k_scaled_oracle(m: f64, x: f64) -> Option<f64> {
        if half_integer(m) {
            // K_{n+½}(x)·e^x = √(π/2x)·Σ_k (n+k)!/(k!(n−k)!(2x)^k)
            let n = (m - 0.5) as i64;
            let mut term = 1.0;
            let mut sum = 1.0;
            for k in 1..=n {
                let kf = k as f64;
                term *= ((n + k) as f64) * ((n - k + 1) as f64) / (kf * 2.0 * x);
                sum += term;
            }
            Some((PI / (2.0 * x)).sqrt() * sum)
        } else if x >= 1.0 && m <= 31.0 {
            // e^x·K_ν(x) = ∫₀^∞ exp(−2x·sinh²(t/2))·cosh(νt) dt (trapezoid)
            let h = (0.6 / x.sqrt()).min(0.1);
            let f = |t: f64| (-2.0 * x * (t / 2.0).sinh().powi(2)).exp() * (m * t).cosh();
            let mut sum = f(0.0) / 2.0;
            for k in 1..100_000 {
                let v = f(k as f64 * h);
                sum += v;
                if v <= 1e-18 * sum {
                    break;
                }
            }
            Some(sum * h)
        } else if !near_integer(m) && x < m.max(1.0) / 4.0 {
            // K_m = π/2·(I_{−m} − I_m)/sin(mπ); I_{−m} dominates for small x
            let d = series(-m, x, false, -x) - series(m, x, false, -x);
            Some(PI / 2.0 * d / sinpi(m))
        } else {
            None
        }
    }

    /// Coefficients of (A, B) in the (real, imaginary) parts of `row` at
    /// order ν (written out from the DLMF formulas, independently of
    /// `axis::coefficients`).
    fn coeffs(row: &str, nu: f64) -> ((f64, f64), (f64, f64)) {
        let m = nu.abs();
        let (c, s) = (cospi(m), sinpi(m));
        let (c2, s2) = (cospi(2.0 * m), sinpi(2.0 * m));
        let (ch, sh) = (cospi(m / 2.0), sinpi(m / 2.0));
        let (c3, s3) = (cospi(1.5 * m), sinpi(1.5 * m));
        let neg = nu < 0.0;
        let h = PI / 2.0;
        let t = 2.0 / PI;
        // ((A re, B re), (A im, B im))
        match (row, neg) {
            ("H1+x", false) => ((1.0, 0.0), (0.0, 1.0)),
            ("H1+x", true) => ((c, -s), (s, c)),
            ("H2+x", false) => ((1.0, 0.0), (0.0, -1.0)),
            ("H2+x", true) => ((c, -s), (-s, -c)),
            ("H1-x", false) => ((-c, s), (s, c)),
            ("H1-x", true) => ((-1.0, 0.0), (0.0, 1.0)),
            ("H2-x", false) => ((3.0 * c, -s), (s, -c)),
            ("H2-x", true) => ((c2 + 2.0, -s2), (-s2, -c2)),
            ("Y-x", false) => ((0.0, c), (2.0 * c, -s)),
            ("Y-x", true) => ((s2 / 2.0, c * c), (c * c + 1.0, -s2 / 2.0)),
            ("K+ix", _) => ((-h * sh, -h * ch), (-h * ch, h * sh)),
            ("K-ix", _) => ((-h * sh, -h * ch), (h * ch, -h * sh)),
            ("H2+ix", false) => ((2.0 * ch, t * sh), (2.0 * sh, t * ch)),
            ("H2+ix", true) => ((2.0 * ch, t * s3), (-2.0 * sh, t * c3)),
            ("H1-ix", false) => ((2.0 * ch, t * sh), (-2.0 * sh, -t * ch)),
            ("H1-ix", true) => ((2.0 * ch, t * s3), (2.0 * sh, -t * c3)),
            _ => unreachable!(),
        }
    }

    type F<T> = fn(T, Complex<T>) -> Result<Complex<T>, Error>;

    /// (row, function, z from x, scaled with factor exp(−x)?, I·K basis?)
    type RowCase<T> = (&'static str, F<T>, fn(T) -> Complex<T>, bool, bool);

    fn rows<T: BesselFloat>() -> [RowCase<T>; 13] {
        [
            (
                "H1+x",
                hankel1,
                |x| Complex::new(x, T::zero()),
                false,
                false,
            ),
            (
                "H2+x",
                hankel2,
                |x| Complex::new(x, T::zero()),
                false,
                false,
            ),
            (
                "H1-x",
                hankel1,
                |x| Complex::new(-x, T::zero()),
                false,
                false,
            ),
            (
                "H2-x",
                hankel2,
                |x| Complex::new(-x, T::zero()),
                false,
                false,
            ),
            (
                "Y-x",
                bessely,
                |x| Complex::new(-x, T::zero()),
                false,
                false,
            ),
            (
                "Y-x",
                bessely_scaled,
                |x| Complex::new(-x, T::zero()),
                false,
                false,
            ),
            (
                "K+ix",
                besselk,
                |x| Complex::new(T::zero(), x),
                false,
                false,
            ),
            (
                "K-ix",
                besselk,
                |x| Complex::new(T::zero(), -x),
                false,
                false,
            ),
            (
                "H2+ix",
                hankel2,
                |x| Complex::new(T::zero(), x),
                false,
                true,
            ),
            (
                "H2+ix",
                hankel2_scaled,
                |x| Complex::new(T::zero(), x),
                true,
                true,
            ),
            (
                "H1-ix",
                hankel1,
                |x| Complex::new(T::zero(), -x),
                false,
                true,
            ),
            (
                "H1-ix",
                hankel1_scaled,
                |x| Complex::new(T::zero(), -x),
                true,
                true,
            ),
            // Signed zeros as the real part of the imaginary axis
            (
                "K+ix",
                besselk,
                |x| Complex::new(-T::zero(), x),
                false,
                false,
            ),
        ]
    }

    /// Check every component that has an oracle; returns the number checked.
    fn check_axis<T: BesselFloat>(
        nus: &[f64],
        jy_x: &[f64],
        ik_x: &[f64],
        tol: f64,
        tiny: f64,
    ) -> usize {
        let mut checked = 0;
        for (row, f, zf, scaled, ik) in rows::<T>() {
            for &nu_d in nus {
                let nu = T::from_f64(nu_d);
                let nu_d = nu.to_f64().unwrap();
                let m = nu_d.abs();
                let xs: &[f64] = if ik { ik_x } else { jy_x };
                for &xr in xs {
                    // Values below 1 are fractions of m for the J·Y rows
                    let x_d = if !ik && xr < 1.0 { xr * m } else { xr };
                    let x = T::from_f64(x_d);
                    let x_d = x.to_f64().unwrap();
                    // The J series cancels beyond x ≈ √(m+1)
                    if x_d == 0.0 || (!ik && x_d > (m / 2.0).min((m + 1.0).sqrt())) {
                        continue;
                    }
                    let Ok(v) = f(nu, zf(x)) else { continue };
                    let (a, b) = if ik {
                        let shift = if scaled { x_d } else { 0.0 };
                        let Some(k) = k_scaled_oracle(m, x_d) else {
                            continue;
                        };
                        (series(m, x_d, false, shift), k * (-x_d - shift).exp())
                    } else {
                        (
                            series(m, x_d, true, 0.0),
                            y_oracle(m, x_d).unwrap_or(f64::NAN),
                        )
                    };
                    let ((ar, br), (ai, bi)) = coeffs(row, nu_d);
                    for (got, ca, cb) in [(v.re, ar, br), (v.im, ai, bi)] {
                        let (ta, tb) = (ca * a, if cb == 0.0 { 0.0 } else { cb * b });
                        let expected = ta + tb;
                        // Skip where the two terms cancel (the oracle itself is then
                        // inaccurate), e.g. H2_{1.5}(i) = 0 as K_{3/2}(1) = π·I_{3/2}(1)
                        if !expected.is_finite()
                            || expected.abs() < tiny
                            || expected.abs() > 1e300
                            || expected.abs() < 1e-3 * (ta.abs() + tb.abs())
                        {
                            continue;
                        }
                        let got = got.to_f64().unwrap();
                        let err = ((got - expected) / expected).abs();
                        assert!(
                            err < tol,
                            "{row}: nu={nu_d}, x={x_d}: got {got:e}, expected {expected:e}, rel {err:e}"
                        );
                        checked += 1;
                    }
                }
            }
        }
        checked
    }

    // Includes orders a little away from integers (2.02, 3.97, ...), where
    // the small sin(νπ) coefficients of Y take part
    const NUS: [f64; 41] = [
        0.5, -0.5, 1.5, -1.5, 2.5, -2.5, 5.5, -5.5, 10.5, -10.5, 30.5, -30.5, 90.5, 1.0, -1.0, 2.0,
        -2.0, 10.0, -10.0, 0.3, -0.3, 3.3, -3.3, 10.7, -10.7, 2.000001, -1.999999, 2.500001,
        -2.499999, 1.000001, -0.999999, 20.0, 85.5, 2.02, -2.02, 3.97, -3.97, 10.01, -10.01, 1.49,
        -2.51,
    ];

    #[test]
    fn axis_components_f64() {
        // J·Y rows: x as fractions of m (≤ m/2) and absolute small values
        let jy_x = [1e-10, 1e-5, 1e-2, 0.1, 0.3, 0.5];
        let ik_x = [1e-5, 1e-2, 0.3, 1.0, 5.0, 20.0, 60.0, 200.0, 690.0];
        let n = check_axis::<f64>(&NUS, &jy_x, &ik_x, 1e-11, 1e-280);
        assert!(n > 2000, "only {n} components checked");
    }

    #[test]
    fn axis_components_f32() {
        let nus = [0.5, -0.5, 2.5, -2.5, 5.5, 10.5, 1.0, -2.0, 3.3, -3.3];
        let jy_x = [1e-3, 0.1, 0.4];
        let ik_x = [1e-2, 1.0, 10.0, 40.0];
        let n = check_axis::<f32>(&nus, &jy_x, &ik_x, 1e-4, 1e-28);
        assert!(n > 200, "only {n} components checked");
    }

    /// (I, K) components with |small|/|large| between 1e-3 and 1e-2 are
    /// recomputed: H^(2)_ν(ix) and H^(1)_ν(−ix) next to integer ν > 0 against
    /// α·I_ν(x) + β·K_ν(x) from values on the positive real axis (`coeffs`).
    /// Amos's components there are off by up to ~2e-13. (For ν < 0 the
    /// coefficients take cos(1.5νπ), whose rounding in `coeffs` alone is
    /// larger than that.)
    #[test]
    fn axis_ik_ratio_between_1e3_and_1e2() {
        let mut checked = 0;
        for n in [1.0, 2.0, 5.0, 10.0, 16.0, 20.0] {
            for d in [1e-8, 1e-6, 1e-4, 1e-3, 3e-3] {
                for nu in [n + d, n - d] {
                    for x in [0.5, 2.0, 5.0, 8.2, 15.0, 30.0] {
                        let zp = Complex::new(x, 0.0);
                        let i = besseli(nu, zp).unwrap().re;
                        let k = besselk(nu, zp).unwrap().re;
                        for (row, f, z) in [
                            ("H2+ix", hankel2 as F<f64>, Complex::new(0.0, x)),
                            ("H1-ix", hankel1, Complex::new(0.0, -x)),
                        ] {
                            let v = f(nu, z).unwrap();
                            let ((ar, br), (ai, bi)) = coeffs(row, nu);
                            let (got, a, b) = if v.re.abs() < v.im.abs() {
                                (v.re, ar, br)
                            } else {
                                (v.im, ai, bi)
                            };
                            let ratio = (v.re.abs() / v.im.abs()).min(v.im.abs() / v.re.abs());
                            if !(1e-3..1e-2).contains(&ratio) {
                                continue;
                            }
                            let expected = a * i + b * k;
                            let err = ((got - expected) / expected).abs();
                            assert!(
                                err < 1e-14,
                                "{row}: nu={nu}, x={x}: {v}, expected {expected:e}, rel {err:e}"
                            );
                            checked += 1;
                        }
                    }
                }
            }
        }
        assert!(checked > 200, "only {checked} components checked");
    }

    /// Re Y_ν(−x) for x ≥ |ν| next to half-integer orders is cos(νπ)·Y_ν(x),
    /// with a nearly vanishing cos(νπ). Compared against `bessely` on the
    /// positive real axis (a different Amos path, reflected with cospi for
    /// ν < 0), skipping x next to zeros of Y_ν. Amos's own Re Y_ν(−x) fails
    /// 248 of these f64 checks, with relative errors up to 0.8 (f32: 0.9).
    fn check_y_neg_axis<T: BesselFloat>(
        nus: &[f64],
        deltas: &[f64],
        fracs: &[f64],
        tol: f64,
    ) -> usize {
        let mut checked = 0;
        for &nu0 in nus {
            for &d in deltas {
                for sign in [1.0, -1.0] {
                    let nu = T::from_f64(sign * (nu0 + d));
                    let m = nu.abs().to_f64().unwrap();
                    for &frac in fracs {
                        let x = T::from_f64(m * frac + 0.3);
                        let (Ok(v), Ok(y)) = (
                            bessely(nu, Complex::new(-x, T::zero())),
                            bessely(nu, Complex::new(x, T::zero())),
                        ) else {
                            continue;
                        };
                        let j = besselj(nu, Complex::new(x, T::zero())).unwrap().re;
                        let (y, j) = (y.re.to_f64().unwrap(), j.to_f64().unwrap());
                        if y.abs() < 0.1 * j.abs() {
                            continue;
                        }
                        let expected = cospi(nu).to_f64().unwrap() * y;
                        let err = ((v.re.to_f64().unwrap() - expected) / expected).abs();
                        assert!(
                            err < tol,
                            "nu={nu}, x={x}: Re Y(-x) = {}, expected {expected:e}",
                            v.re
                        );
                        checked += 1;
                    }
                }
            }
        }
        checked
    }

    #[test]
    fn axis_y_neg_beyond_order_f64() {
        let nus = [0.5, 1.5, 4.5, 10.5, 30.5, 70.5];
        let deltas = [1e-13, 1e-10, -1e-7, 1e-5, -3e-4, 1e-3];
        let fracs = [1.0, 1.1, 1.5, 3.0, 8.0];
        let n = check_y_neg_axis::<f64>(&nus, &deltas, &fracs, 1e-11);
        assert!(n > 250, "only {n} values checked");
    }

    #[test]
    fn axis_y_neg_beyond_order_f32() {
        let nus = [0.5, 1.5, 4.5, 10.5];
        let deltas = [3e-6, -3e-5, 3e-4];
        let fracs = [1.0, 1.5, 3.0];
        let n = check_y_neg_axis::<f32>(&nus, &deltas, &fracs, 1e-4);
        assert!(n > 40, "only {n} values checked");
    }

    /// In a sequence the order of element j is exactly ν + j (from ν + nc
    /// for ν < 0, as the sequence computes it), in general not a float. Next
    /// to a half-integer, Re Y_μ(−x) = cos(μπ)·Y_μ(x) with
    /// cos(μπ) = (−1)^p·cos(base·π) needs that exact order: an ulp of μ is a
    /// relative error of ulp/|cos(μπ)| (e.g. 2.8e-9 at order 4.4999999 from
    /// ν = 0.4999999 at −6).
    /// Y_μ(x) comes from the sequence on the positive real axis (the same
    /// orders); x next to zeros of Y_μ is skipped. Returns the number of
    /// checked elements whose order is not a float.
    fn check_y_neg_seq_orders<T: BesselFloat>(nus: &[f64], xs: &[f64], tol: f64) -> usize {
        const N: usize = 30;
        let czero = Complex::new(T::zero(), T::zero());
        let (mut neg, mut pos, mut jpos) = ([czero; N], [czero; N], [czero; N]);
        let mut inexact = 0;
        for &nu in nus {
            let nu = T::from_f64(nu);
            let nc = if nu < T::zero() {
                nu.abs().ceil().to_usize().unwrap()
            } else {
                0
            };
            let base = nu + T::from_f64(nc as f64);
            for &x in xs {
                let x = T::from_f64(x);
                let (zn, zp) = (Complex::new(-x, T::zero()), Complex::new(x, T::zero()));
                bessely_seq_into(nu, zn, Scaling::Unscaled, &mut neg).unwrap();
                bessely_seq_into(nu, zp, Scaling::Unscaled, &mut pos).unwrap();
                besselj_seq_into(nu, zp, Scaling::Unscaled, &mut jpos).unwrap();
                for j in nc..N {
                    let p = j - nc;
                    let (y, jv) = (pos[j].re, jpos[j].re);
                    if y.abs() < T::from_f64(0.1) * jv.abs() {
                        continue;
                    }
                    let sign = if p % 2 == 0 { T::one() } else { -T::one() };
                    let expected = sign * cospi(base) * y;
                    let err = ((neg[j].re - expected) / expected).abs().to_f64().unwrap();
                    assert!(
                        err < tol,
                        "nu={nu}, x={x}, j={j}: Re Y(-x) = {}, expected {expected}, rel {err:e}",
                        neg[j].re
                    );
                    // Whether base + p is a float
                    let pt = T::from_f64(p as f64);
                    let s = base + pt;
                    let bb = s - base;
                    if (base - (s - bb)) + (pt - bb) != T::zero() {
                        inexact += 1;
                    }
                }
            }
        }
        inexact
    }

    #[test]
    fn axis_y_neg_seq_orders_off_the_float_grid() {
        let nus = [0.4999999, 0.50000031, 2.4999997, -2.4999999, -0.50000013];
        let n = check_y_neg_seq_orders::<f64>(&nus, &[0.3, 6.0, 15.0, 40.0], 1e-12);
        assert!(n > 200, "only {n} inexact orders checked");
        let nus = [0.4999, 0.50031, 2.4997, -2.4999, -0.50013];
        let n = check_y_neg_seq_orders::<f32>(&nus, &[2.0, 6.0, 15.0], 1e-4);
        assert!(n > 150, "only {n} inexact orders checked");
    }

    /// As `check_y_neg_seq_orders` for K_μ(ix) = −(π/2)·((s·J + c·Y) +
    /// i(c·J − s·Y)) with (s, c) = (sin, cos)(μπ/2), x < μ: next to an
    /// integer μ one of s, c nearly vanishes. They come from those of base/2
    /// by p quarter turns; J and Y from sequences on the positive real axis.
    fn check_k_imag_seq_orders<T: BesselFloat>(nus: &[f64], xs: &[f64], tol: f64) -> usize {
        const N: usize = 30;
        let czero = Complex::new(T::zero(), T::zero());
        let (mut k, mut ypos, mut jpos) = ([czero; N], [czero; N], [czero; N]);
        let hpi = T::from_f64(PI / 2.0);
        let mut checked = 0;
        for &nu in nus {
            let nu = T::from_f64(nu);
            let nc = if nu < T::zero() {
                nu.abs().ceil().to_usize().unwrap()
            } else {
                0
            };
            let base = nu + T::from_f64(nc as f64);
            let half = base / T::from_f64(2.0);
            let (s0, c0) = (sinpi(half), cospi(half));
            for &x in xs {
                let x = T::from_f64(x);
                let zp = Complex::new(x, T::zero());
                besselk_seq_into(nu, Complex::new(T::zero(), x), Scaling::Unscaled, &mut k)
                    .unwrap();
                bessely_seq_into(nu, zp, Scaling::Unscaled, &mut ypos).unwrap();
                besselj_seq_into(nu, zp, Scaling::Unscaled, &mut jpos).unwrap();
                for j in nc..N {
                    let p = j - nc;
                    let m = base + T::from_f64(p as f64);
                    if x >= m {
                        continue;
                    }
                    let (s, c) = match p % 4 {
                        0 => (s0, c0),
                        1 => (c0, -s0),
                        2 => (-s0, -c0),
                        _ => (-c0, s0),
                    };
                    let (jv, y) = (jpos[j].re, ypos[j].re);
                    let terms = [(s * jv, c * y), (c * jv, -(s * y))];
                    let got = [k[j].re, k[j].im];
                    // The small component, where its two terms do not cancel
                    let (i, (ta, tb)) = if got[0].abs() < got[1].abs() {
                        (0, terms[0])
                    } else {
                        (1, terms[1])
                    };
                    let expected = -hpi * (ta + tb);
                    if got[i].abs() >= T::from_f64(0.1) * got[1 - i].abs()
                        || (ta + tb).abs() < T::from_f64(0.1) * (ta.abs() + tb.abs())
                    {
                        continue;
                    }
                    let err = ((got[i] - expected) / expected).abs().to_f64().unwrap();
                    assert!(
                        err < tol,
                        "nu={nu}, x={x}, j={j}: K(ix) = {}, expected {expected} in part {i}, rel {err:e}",
                        k[j]
                    );
                    checked += 1;
                }
            }
        }
        checked
    }

    #[test]
    fn axis_k_imag_seq_orders_off_the_float_grid() {
        let nus = [1.9999997, 3.00000031, 0.9999997, -2.0000001, -1.00000013];
        let n = check_k_imag_seq_orders::<f64>(&nus, &[0.3, 2.0, 6.0], 1e-12);
        assert!(n > 150, "only {n} components checked");
        let nus = [1.9997, 3.00031, 0.9997, -2.0001, -1.00013];
        let n = check_k_imag_seq_orders::<f32>(&nus, &[2.0, 6.0], 1e-4);
        assert!(n > 100, "only {n} components checked");
    }

    /// Whether the J·Y rule recomputes component k (0 = real, 1 = imaginary)
    /// of `kind` ('Y', or '2' for unscaled H^(2)) at −x for x ≥ |ν|: Y_m
    /// alone (J's coefficient below 1e-3 of Y's) for m < 18, or Re Y(−x)
    /// with coefficients summing below 0.1. The coefficients are those of
    /// J_m and Y_m (DLMF 10.4.6, 10.11.2/5).
    fn neg_axis_selected(kind: char, nu: f64, k: usize) -> bool {
        let m = nu.abs();
        let (c, s) = (cospi(m), sinpi(m));
        let (c2, s2) = (cospi(2.0 * m), sinpi(2.0 * m));
        let (a, b) = match (kind, nu < 0.0, k) {
            ('Y', false, 0) => (0.0, c),
            ('Y', false, _) => (2.0 * c, -s),
            ('Y', true, 0) => (s2 / 2.0, c * c),
            ('Y', true, _) => (c * c + 1.0, -s2 / 2.0),
            ('2', false, 0) => (3.0 * c, -s),
            ('2', false, _) => (s, -c),
            ('2', true, 0) => (c2 + 2.0, -s2),
            ('2', true, _) => (-s2, -c2),
            _ => return false,
        };
        (m < 18.0 && a.abs() < 1e-3 * b.abs()) || (kind == 'Y' && k == 0 && a.abs() + b.abs() < 0.1)
    }

    /// Components of Y(−x) and H^(2)(−x) beyond the order that are Y_m alone
    /// (at or next to integer and half-integer orders, and Re Y(−x) for
    /// ν ≥ 0), next to their zeros: single values and the same element of a
    /// sequence of 45, crossing ν = 0 where the orders allow it exactly,
    /// against α·J_m(x) + β·Y_m(x) from f64 values on the positive real axis
    /// (`coeffs`), with Y_m = Im H^(1)_m(x) as in the recomputation (`bessely`
    /// is off by ~60 units at order 1e-8 here). Errors are in units of
    /// ε·(|α| + |β|)·|H_m(x)|, the error to expect of a normwise accurate
    /// value. Against mpmath, Amos's own components are off by 31 to 1746
    /// units here (f32 up to 13809), except at ν = −1 − 5e-8 and ν = −9 (11.6
    /// and 3.5 units); those mpmath values are checked in complex-bessel-test
    /// (`./run refs`).
    #[test]
    fn axis_neg_next_to_zeros() {
        type Case = (char, f64, f64, usize);
        fn check<T: BesselFloat>(cases: &[Case]) {
            let czero = Complex::new(T::zero(), T::zero());
            let mut buf = [czero; 45];
            for &(kind, nu, x, k) in cases {
                let (tnu, tx) = (T::from_f64(nu), T::from_f64(x));
                let z = Complex::new(-tx, T::zero());
                // Reference in f64 at the arguments as rounded to T
                let (nu_t, x_t) = (tnu.to_f64().unwrap(), tx.to_f64().unwrap());
                let zp = Complex::new(x_t, 0.0);
                let m = nu_t.abs();
                let (jm, ym) = (besselj(m, zp).unwrap().re, hankel1(m, zp).unwrap().im);
                let row = if kind == 'Y' { "Y-x" } else { "H2-x" };
                let ((ar, br), (ai, bi)) = coeffs(row, nu_t);
                let (a, b) = if k == 0 { (ar, br) } else { (ai, bi) };
                let want = a * jm + b * ym;
                let unit = T::epsilon().to_f64().unwrap() * (a.abs() + b.abs()) * jm.hypot(ym);
                // Element j of a sequence from ν0 = ν − j, with the largest
                // j ≤ 20 whose order is exactly ν, so that the sequence crosses
                // ν = 0 where it can (for ν < 0 it does even with j = 0). The
                // order of a negative element is computed as |ν0| − j.
                let exact = |j: usize| {
                    let (jt, nu0) = (T::from_f64(j as f64), tnu - T::from_f64(j as f64));
                    if nu < 0.0 {
                        nu0.abs() - jt == tnu.abs()
                    } else {
                        nu0 + jt == tnu
                    }
                };
                let j = (0..=20).rev().find(|&j| exact(j)).unwrap();
                let nu0 = tnu - T::from_f64(j as f64);
                let (singles, seq) = if kind == 'Y' {
                    let seq = bessely_seq_into(nu0, z, Scaling::Unscaled, &mut buf);
                    let s = [bessely(tnu, z).unwrap(), bessely_scaled(tnu, z).unwrap()];
                    (s, seq)
                } else {
                    let seq = hankel2_seq_into(nu0, z, Scaling::Unscaled, &mut buf);
                    let v = hankel2(tnu, z).unwrap();
                    ([v, v], seq)
                };
                seq.unwrap();
                for v in singles.into_iter().chain([buf[j]]) {
                    let got = if k == 0 { v.re } else { v.im };
                    let units = (got.to_f64().unwrap() - want).abs() / unit;
                    assert!(
                        units < 16.0,
                        "{kind} nu={nu}, x={x}, k={k}: {v}, {units} units"
                    );
                }
            }
        }
        // (function, ν, x, component)
        check::<f64>(&[
            ('Y', 0.5404395744314369, 14.199204647196062, 0),
            ('Y', 5.4579621742598405, 17.955980580074737, 0),
            ('Y', 8.553187617888364, 14.839639619602085, 0),
            ('Y', 10.466204201871951, 20.809512383347556, 0),
            ('Y', 12.541375369126225, 19.383109940166836, 0),
            ('Y', 15.457226611852212, 17.934577879174395, 0),
            ('Y', -1.0000000505613758, 18.058798586324336, 0),
            ('Y', -9.0, 15.361301343580108, 0),
            ('Y', -1e-08, 13.361097489864841, 0),
            ('Y', -14.0, 84.44679697015918, 0),
            ('Y', -16.0002, 100.03440128478886, 0),
            ('Y', 16.5001, 100.74840631508634, 1),
            ('Y', 16.50001, 100.74885123627298, 1),
            ('2', 2.0, 13.209986713986947, 1),
            ('2', 14.0, 84.44679697015918, 1),
            ('2', 17.0, 56.32193676896589, 1),
            ('2', 5.5, 7.293692200815263, 0),
            ('2', 14.5, 85.15744139214142, 0),
            ('2', -5.5, 21.283248938558053, 1),
            ('2', -17.5, 60.27562453458215, 1),
            ('2', 0.0001, 13.360940502860311, 1),
            ('2', -16.5001, 100.74840631508634, 1),
            ('2', 16.5001, 100.74840631508634, 0),
        ]);
        check::<f32>(&[
            ('Y', 0.42830756306648254, 7.750723838806152, 0),
            ('Y', 3.5858168601989746, 8.841499328613281, 0),
            ('Y', 11.286245346069336, 38.86476516723633, 0),
            ('Y', 12.348158836364746, 40.268272399902344, 0),
            ('Y', 17.424158096313477, 53.573184967041016, 0),
            ('Y', -13.999799728393555, 39.09739303588867, 0),
            ('Y', -17.0, 49.711029052734375, 0),
            ('Y', 14.500100135803223, 39.73927688598633, 1),
            ('2', 17.0, 49.711029052734375, 1),
            ('2', 12.0, 39.807090759277344, 1),
            ('2', 16.5, 45.684940338134766, 0),
            ('2', -16.500099182128906, 38.856502532958984, 1),
        ]);
    }

    /// Values on the negative real axis beyond the order with a small
    /// component the rule leaves alone are Amos's, bit for bit (mpmath
    /// errors in units as in `axis_neg_next_to_zeros`, Amos → recomputed):
    /// - Re Y_41(−x) next to a zero of Y_41 (relative errors 5.5e-15 →
    ///   2.2e-13).
    /// - Components whose J coefficient is not small: Im Y(−x) and
    ///   Re Y(−x) for ν < 0 next to their zeros (e.g. Re Y_{−7.9}, 0.1 →
    ///   73 units), with J/Y ratios 3e-3 and 1.3e-3 just above the limit,
    ///   and J alone (Im H^(2)_{16.5}(−x) = J_{16.5}(x)).
    /// - Y alone above order 18 (Im H^(2)_20(−x)), and in H^(1)(−x), where
    ///   Amos's value is as accurate.
    #[test]
    fn axis_neg_keeps_amos() {
        for (kind, nu, x) in [
            ('Y', 41.0f64, 50.623088092303156),
            ('Y', 0.7876708575032857, 29.094981102136426),
            ('Y', 2.000000000007951, 24.27010247905739),
            ('Y', -7.9, 18.043947370535463),
            ('Y', -16.999, 59.607268325147366),
            ('2', -16.0002, 100.03440128478886),
            ('2', 16.5, 99.21561951113041),
            ('2', 20.0, 56.92777653004243),
            ('1', -17.4999, 29.133873186247307),
        ] {
            let z = Complex::new(-x, 0.0);
            let pairs = if kind == 'Y' {
                [
                    (bessely(nu, z), bessely_value(nu, z, Scaling::Unscaled)),
                    (
                        bessely_scaled(nu, z),
                        bessely_value(nu, z, Scaling::Exponential),
                    ),
                ]
            } else {
                let (f, h): (F<f64>, _) = if kind == '1' {
                    (hankel1, HankelKind::First)
                } else {
                    (hankel2, HankelKind::Second)
                };
                let p = (f(nu, z), hankel_value(h, nu, z, Scaling::Unscaled));
                [p, p]
            };
            for (v, r) in pairs {
                let (v, r) = (v.unwrap(), r.unwrap());
                assert_eq!(
                    (v.re.to_bits(), v.im.to_bits()),
                    (r.re.to_bits(), r.im.to_bits()),
                    "{kind} nu={nu}, x={x}"
                );
            }
        }
    }

    /// Re H(ν, x) against `besselj`: a different Amos path (J from zbinu,
    /// H from K(−iz)).
    #[test]
    fn hankel_real_part_matches_besselj() {
        for nu in [1.0, 5.0, 10.0, 30.5, -10.0, -3.3, 90.0, 150.5] {
            for frac in [1e-6, 0.01, 0.3, 0.9] {
                let z = Complex::new(frac * f64::abs(nu), 0.0);
                let j = besselj(nu, z).unwrap().re;
                if j == 0.0 {
                    continue;
                }
                for h in [hankel1(nu, z).unwrap(), hankel2(nu, z).unwrap()] {
                    let err = ((h.re - j) / j).abs();
                    assert!(
                        err < 1e-11,
                        "nu={nu}, x={}: Re H = {:e}, J = {j:e}",
                        z.re,
                        h.re
                    );
                }
            }
        }
    }

    /// J and Y of real order are exactly real on the positive real axis.
    #[test]
    fn bessel_jy_real_on_positive_axis() {
        let mut out = [Complex::new(0.0f64, 0.0); 9];
        for nu in [0.0f64, 0.3, 1.0, 5.5, 120.0, -0.3, -2.0, -7.5, -40.25] {
            for x in [1e-8f64, 0.5, 5.0, 37.0, 1e3, 1e5] {
                let z = Complex::new(x, 0.0);
                for f in [besselj, besselj_scaled, bessely, bessely_scaled] {
                    if let Ok(v) = f(nu, z) {
                        assert_eq!(v.im.to_bits(), 0, "nu={nu}, x={x}: {v}");
                    }
                }
                for s in [Scaling::Unscaled, Scaling::Exponential] {
                    if besselj_seq_into(nu, z, s, &mut out).is_ok() {
                        assert!(
                            out.iter().all(|v| v.im.to_bits() == 0),
                            "J seq nu={nu}, x={x}"
                        );
                    }
                    if bessely_seq_into(nu, z, s, &mut out).is_ok() {
                        assert!(
                            out.iter().all(|v| v.im.to_bits() == 0),
                            "Y seq nu={nu}, x={x}"
                        );
                    }
                }
            }
        }
    }

    /// Values the rule does not select are Amos's own, bit for bit: off the
    /// axes, for the J·Y rows at x ≥ m (except components of Y(−x) and
    /// H^(2)(−x) that `neg_axis_selected`), and where the components are not
    /// far apart in size (ratio ≥ 0.1 for J·Y, ≥ 1e-2 for I·K).
    #[test]
    fn axis_fix_leaves_other_values_alone() {
        type Raw = fn(f64, Complex<f64>, Scaling) -> Result<Complex<f64>, Error>;
        let raw_h1: Raw = |nu, z, s| hankel_value(HankelKind::First, nu, z, s);
        let raw_h2: Raw = |nu, z, s| hankel_value(HankelKind::Second, nu, z, s);
        // (function, Amos's value, scaling, 'H' / '2' (unscaled H^(2)) / 'K' / 'Y')
        let fns: [(F<f64>, Raw, Scaling, char); 7] = [
            (hankel1, raw_h1, Scaling::Unscaled, 'H'),
            (hankel2, raw_h2, Scaling::Unscaled, '2'),
            (hankel1_scaled, raw_h1, Scaling::Exponential, 'H'),
            (hankel2_scaled, raw_h2, Scaling::Exponential, 'H'),
            (besselk, besselk_value, Scaling::Unscaled, 'K'),
            (bessely, bessely_value, Scaling::Unscaled, 'Y'),
            (bessely_scaled, bessely_value, Scaling::Exponential, 'Y'),
        ];
        let tiny = f64::MIN_POSITIVE;
        for (f, raw, scaling, kind) in fns {
            for nu in [0.0, 0.3, 2.0, 5.5, 20.0, -0.3, -2.0, -5.5, -20.0, 90.5] {
                for x in [0.01, 0.7, 1.9, 6.0, 25.0, 100.0] {
                    let zs = [
                        Complex::new(x, 0.0),
                        Complex::new(-x, 0.0),
                        Complex::new(0.0, x),
                        Complex::new(0.0, -x),
                        // Just off the axes
                        Complex::new(x, tiny),
                        Complex::new(-x, -tiny),
                        Complex::new(tiny, x),
                        Complex::new(-tiny, -x),
                        Complex::new(x, x),
                    ];
                    for (iz, z) in zs.into_iter().enumerate() {
                        let (Ok(v), Ok(r)) = (f(nu, z), raw(nu, z, scaling)) else {
                            continue;
                        };
                        let (sr, si) = (r.re.abs(), r.im.abs());
                        let ratio = sr.min(si) / sr.max(si);
                        let imag_axis = z.re == 0.0;
                        // H on the imaginary axis is an I·K row; the rest are J·Y
                        let ik = imag_axis && matches!(kind, 'H' | '2');
                        let selectable = iz < 4
                            && if ik {
                                ratio < 1e-2
                            } else if x < f64::abs(nu) {
                                ratio < 0.1
                            } else {
                                iz == 1
                                    && ratio < 0.1
                                    && neg_axis_selected(kind, nu, usize::from(sr >= si))
                            };
                        // Y is made exactly real on the positive real axis
                        let r = if kind == 'Y' && iz == 0 {
                            Complex::new(r.re, 0.0)
                        } else {
                            r
                        };
                        if !selectable {
                            assert!(
                                v.re.to_bits() == r.re.to_bits()
                                    && v.im.to_bits() == r.im.to_bits(),
                                "nu={nu}, z={z}: {v} vs Amos {r}"
                            );
                        }
                    }
                }
            }
        }
    }

    type SeqF = fn(f64, Complex<f64>, Scaling, &mut [Complex<f64>]) -> Result<SeqInfo, Error>;

    /// `_seq_into` against single values on the axes, across chunk boundaries
    /// and orders crossing zero. Where the small component is clearly
    /// recomputed by both, compare it componentwise; otherwise normwise
    /// (Amos's own seq and single values differ by up to ~2e-13 normwise).
    #[test]
    fn axis_seq_matches_single() {
        // (.., ratio, function for `neg_axis_selected` beyond x = m, or ' ')
        type SeqCase = (SeqF, F<f64>, Scaling, fn(f64) -> Complex<f64>, f64, char);
        let cases: [SeqCase; 9] = [
            (
                hankel1_seq_into,
                hankel1,
                Scaling::Unscaled,
                |x| Complex::new(x, 0.0),
                0.1,
                ' ',
            ),
            (
                hankel2_seq_into,
                hankel2,
                Scaling::Unscaled,
                |x| Complex::new(-x, 0.0),
                0.1,
                '2',
            ),
            (
                bessely_seq_into,
                bessely,
                Scaling::Unscaled,
                |x| Complex::new(-x, 0.0),
                0.1,
                'Y',
            ),
            (
                bessely_seq_into,
                bessely_scaled,
                Scaling::Exponential,
                |x| Complex::new(-x, 0.0),
                0.1,
                'Y',
            ),
            (
                besselk_seq_into,
                besselk,
                Scaling::Unscaled,
                |x| Complex::new(0.0, x),
                0.1,
                ' ',
            ),
            (
                besselk_seq_into,
                besselk,
                Scaling::Unscaled,
                |x| Complex::new(0.0, -x),
                0.1,
                ' ',
            ),
            (
                hankel2_seq_into,
                hankel2,
                Scaling::Unscaled,
                |x| Complex::new(0.0, x),
                1e-2,
                ' ',
            ),
            (
                hankel2_seq_into,
                hankel2_scaled,
                Scaling::Exponential,
                |x| Complex::new(0.0, x),
                1e-2,
                ' ',
            ),
            (
                hankel1_seq_into,
                hankel1_scaled,
                Scaling::Exponential,
                |x| Complex::new(0.0, -x),
                1e-2,
                ' ',
            ),
        ];
        let mut buf = [Complex::new(0.0, 0.0); 70];
        for (seq, single, scaling, zf, ratio, neg) in cases {
            for nu0 in [-7.3, -6.0, -40.5, 0.5, 2.0, 30.5] {
                for n in [1usize, 5, 40, 64, 70] {
                    // Not x = 1: H2_{±1.5}(i) = 0 exactly (K_{3/2}(1) = π·I_{3/2}(1))
                    // 1e-10 also reaches the single-value fallback of `fix_seq`
                    // (a chunk of Y overflows for ν0 = −40.5, n = 64 on −x)
                    for x in [1e-10, 0.01, 1.3, 7.5, 30.0] {
                        let z = zf(x);
                        let out = &mut buf[..n];
                        if seq(nu0, z, scaling, out).is_err() {
                            continue;
                        }
                        for (j, v) in out.iter().enumerate() {
                            let nu = nu0 + j as f64;
                            let Ok(s) = single(nu, z) else { continue };
                            let (sr, si) = (s.re.abs(), s.im.abs());
                            let (small, large) = (sr.min(si), sr.max(si));
                            let jy_ok = ratio == 1e-2
                                || x < nu.abs()
                                || neg_axis_selected(neg, nu, usize::from(sr >= si));
                            if jy_ok && small < 1e-3 * ratio * large && small > 0.0 {
                                let (gs, ss) = if sr < si { (v.re, s.re) } else { (v.im, s.im) };
                                let err = ((gs - ss) / ss).abs();
                                assert!(
                                    err < 1e-12,
                                    "nu={nu}, z={z}, n={n}: seq {v} vs single {s}"
                                );
                            } else if s.norm() > 0.0 {
                                let err = (v - s).norm() / s.norm();
                                assert!(
                                    err < 1e-10,
                                    "nu={nu}, z={z}, n={n}: seq {v} vs single {s}"
                                );
                                // A part recomputed as exactly zero (cos(νπ) = 0 at
                                // half-integers) must be zero in the sequence too
                                if jy_ok && small == 0.0 {
                                    let gs = if sr < si { v.re } else { v.im };
                                    assert!(
                                        gs == 0.0,
                                        "nu={nu}, z={z}, n={n}: seq {v} vs single {s}"
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod seq_tests {
    use super::*;
    use crate::utils::SEQ_WORKSPACE;
    use num_complex::Complex64;

    /// Longest sequence used below; buffers are fixed arrays so that these
    /// tests also run without `std`.
    const MAX_N: usize = 128;

    fn zeros<T: BesselFloat>() -> [Complex<T>; MAX_N] {
        [Complex::new(T::zero(), T::zero()); MAX_N]
    }

    /// Power series path (ZSERI) where the top orders underflow after the
    /// near-underflow scaling was switched on: the lower orders retried after
    /// that must keep the scaling consistent (they came out multiplied by TOL,
    /// and so did every order below them through the recurrence).
    /// Whether a top order underflows is a rounding-level ZUCHK decision on
    /// the real axis, so scan several top orders and require at least one hit.
    #[test]
    fn seq_power_series_underflow_retry_keeps_scaling() {
        fn check<T: BesselFloat>(
            tops: core::ops::Range<i32>,
            ns: &[usize],
            z: Complex<T>,
            tol: f64,
        ) {
            for &n in ns {
                let mut hits = 0;
                for top in tops.clone() {
                    let nu = T::from_f64(f64::from(top) - (n - 1) as f64);
                    let mut buf = zeros::<T>();
                    let values = &mut buf[..n];
                    let info = besselj_seq_into(nu, z, Scaling::Unscaled, values).unwrap();
                    if info.underflow_count == 0 || values[0].norm() == T::zero() {
                        continue;
                    }
                    hits += 1;
                    for (j, &got) in values.iter().enumerate() {
                        if got.norm() == T::zero() {
                            continue;
                        }
                        let order = nu + T::from_f64(j as f64);
                        let single = besselj(order, z).unwrap();
                        let err = ((got - single).norm() / single.norm()).to_f64().unwrap();
                        // Loose bound: the scaled path near underflow differs from the
                        // single value by ~1e-13 (as in Fortran); the bug was a factor of TOL.
                        assert!(
                            err < tol,
                            "n={n} order={:?}: {got:?} vs {single:?}",
                            order.to_f64()
                        );
                    }
                }
                assert!(hits > 0, "n={n}: no case with a partial underflow");
            }
        }
        check(202..219, &[3, 40], Complex64::new(6.5, 0.0), 1e-10);
        check(36..48, &[3, 20], Complex::new(6.5f32, 0.0), 1e-4);
    }

    /// Power series path (ZSERI) with the near-underflow scaling switched on
    /// (top order between e^-ELIM and e^-ALIM) just off the real axis: the
    /// imaginary part, tiny next to the real part, must match the single
    /// value componentwise down to order 0. The scaled coefficient
    /// exp(ak1)/TOL must be formed from exp(Re ak1)/TOL as in the Fortran;
    /// exp(ak1) first rounds its imaginary part into the subnormal range,
    /// and the recurrence carries that error down (f64 errors of 1e-4 to
    /// 1e-3 against ~4e-13 when correct). Elements whose single imaginary
    /// part is below 1e3 times the smallest normal number are skipped.
    #[test]
    fn seq_power_series_near_underflow_keeps_small_component() {
        fn check<T: BesselFloat>(xs: &[f64], ks: &[i32], tol: f64) {
            let floor = T::MACH_TINY * T::from_f64(1e3);
            for &x in xs {
                let mut hits = 0;
                for &k in ks {
                    let z = Complex::new(T::from_f64(x), T::from_f64(x * 10f64.powi(-k)));
                    for top in 10..400 {
                        let Ok(v) = besseli(T::from_f64(f64::from(top)), z) else {
                            continue;
                        };
                        let l = v.norm().ln();
                        if !(l > -T::elim() && l <= -T::alim()) {
                            continue;
                        }
                        hits += 1;
                        let n = (top as usize + 1).min(100);
                        let nu = T::from_f64((top as usize + 1 - n) as f64);
                        let mut buf = zeros::<T>();
                        let values = &mut buf[..n];
                        besseli_seq_into(nu, z, Scaling::Unscaled, values).unwrap();
                        for (j, &got) in values.iter().enumerate() {
                            let single = besseli(nu + T::from_f64(j as f64), z).unwrap();
                            if single.im.abs() <= floor {
                                continue;
                            }
                            let err = ((got.im - single.im) / single.im).abs().to_f64().unwrap();
                            assert!(
                                err < tol,
                                "x={x} k={k} ν={:?} j={j}: {got:?} vs {single:?}",
                                nu.to_f64()
                            );
                        }
                    }
                }
                assert!(hits > 0, "x={x}: no top order in the near-underflow range");
            }
        }
        let xs = [0.1, 0.475, 1.3, 3.0];
        check::<f64>(&xs, &[10, 19], 1e-8);
        // Im z / Re z far below f32 epsilon: Amos's single-precision CBESI
        // itself loses digits in this component (k = 19 gives no correct
        // digit there either), so f32 uses k = 10 with a loose bound
        // (observed ~1e-4; 1e-3 to 10 before).
        check::<f32>(&xs, &[10], 1e-3);
    }

    /// With ν < 0, underflow can be at either end of the sequence: at large
    /// |orders| below zero or at the high orders above it. `underflow_count`
    /// must count every zero, as Amos does for ν ≥ 0 (including z = 0).
    #[test]
    fn seq_neg_underflow_count_counts_all_zeros() {
        fn check<T: BesselFloat>(radii: &[f64]) {
            let mut hits = 0;
            for nu in [-0.5, -3.0, -40.3, -100.0, -127.0] {
                for &r in radii {
                    for deg in [0.0, 60.0, 135.0, -100.0] {
                        let a = f64::to_radians(deg);
                        let z = Complex::new(T::from_f64(r * a.cos()), T::from_f64(r * a.sin()));
                        for s in [Scaling::Unscaled, Scaling::Exponential] {
                            for (name, seq, _, _) in seq_fns::<T>() {
                                let mut out = zeros::<T>();
                                let Ok(info) = seq(T::from_f64(nu), z, s, &mut out) else {
                                    continue;
                                };
                                let count = out.iter().filter(|v| v.norm() == T::zero()).count();
                                assert_eq!(
                                    info.underflow_count, count,
                                    "{name} ν={nu} r={r} {deg}°"
                                );
                                hits += usize::from(count > 0);
                            }
                        }
                    }
                }
            }
            assert!(hits > 0, "no case with underflow");
        }
        check::<f64>(&[0.1, 6.5, 40.0, 700.0]);
        check::<f32>(&[0.1, 6.5, 40.0, 90.0]);

        // Trailing underflow after the orders cross zero (was reported as 0)
        let z = Complex64::new(0.1, 0.0);
        let mut out = zeros::<f64>();
        let info = besselj_seq_into(-0.5, z, Scaling::Unscaled, &mut out).unwrap();
        assert!(out[0].norm() > 0.0 && out[MAX_N - 1].norm() == 0.0);
        assert!(info.underflow_count > 0);

        // z = 0: every order but 0 is zero, counted as for ν ≥ 0
        let z = Complex64::new(0.0, 0.0);
        for nu in [-2.0, 2.0] {
            for seq in [besselj_seq_into::<f64>, besseli_seq_into::<f64>] {
                let mut out = [Complex64::new(0.0, 0.0); 5];
                let info = seq(nu, z, Scaling::Unscaled, &mut out).unwrap();
                let expected = if nu < 0.0 { 4 } else { 5 };
                assert_eq!(info.underflow_count, expected, "ν={nu}");
            }
        }
    }

    /// Above the half-precision threshold of |z| (~32768 for f64, ~2048 for
    /// f32), every path must report `Reduced`: positive ν, the negative
    /// lattices, crossings, and Y's chunked K values (n > SEQ_WORKSPACE).
    #[test]
    fn seq_reports_reduced_accuracy() {
        fn check<T: BesselFloat>(r: f64) {
            let z = Complex::new(T::from_f64(r * 0.6), T::from_f64(r * 0.8));
            for nu in [-80.5, -80.3, -3.0, -2.5, 0.5] {
                for n in [5, 70] {
                    for (name, seq, _, _) in seq_fns::<T>() {
                        let mut out = zeros::<T>();
                        let info =
                            seq(T::from_f64(nu), z, Scaling::Exponential, &mut out[..n]).unwrap();
                        assert_eq!(info.status, Accuracy::Reduced, "{name} ν={nu} n={n}");
                    }
                }
            }
        }
        check::<f64>(4.0e4);
        check::<f32>(3.0e3);
    }

    // ── Range thresholds ──
    //
    // The documented rule: with x the larger of |z| and the largest |order|,
    // a result is `Reduced` once x exceeds sqrt(AA) and `TotalPrecisionLoss`
    // once x exceeds AA (AA = range_limit). The Airy functions apply the same
    // rule to |z| with AA^(2/3).

    #[test]
    fn range_limit_matches_the_documented_values() {
        // Docs: TotalPrecisionLoss "roughly > 10⁹ for f64, > 4·10⁶ for f32",
        // Reduced above ~32768 / ~2048. Pinning AA here keeps the threshold
        // tests below from following a changed constant.
        assert_eq!(crate::utils::range_limit::<f64>(), 1073741823.5);
        assert_eq!(crate::utils::range_limit::<f32>(), 4194304.0);
    }

    /// Every `Ok` must carry the status the rule predicts, with the order or
    /// |z| just above or below sqrt(AA) and the other well below it, and each
    /// function must succeed somewhere on the circle (Y, K, and H overflow at
    /// most angles once the order exceeds |z|).
    #[test]
    fn seq_status_follows_largest_of_z_and_order() {
        fn check<T: BesselFloat>() {
            let s = crate::utils::range_limit::<T>().to_f64().unwrap().sqrt();
            let specs = |frac: f64| {
                let (hi, lo) = (s.ceil() + 1.0 + frac, s.floor() - 1.0 + frac);
                [
                    // order alone: single orders, then sequences whose last
                    // (ν ≥ 0) or first (ν < 0) member crosses
                    (hi, 1, 0.93 * s, true),
                    (lo, 1, 0.93 * s, false),
                    (-hi, 1, 0.93 * s, true),
                    (-lo, 1, 0.93 * s, false),
                    (hi - 3.0, 4, 0.93 * s, true),
                    (lo - 3.0, 4, 0.93 * s, false),
                    (-hi, 4, 0.93 * s, true),
                    (-lo, 4, 0.93 * s, false),
                    // |z| alone
                    (frac, 3, 1.001 * s, true),
                    (frac, 3, 0.999 * s, false),
                    (-frac - 1.0, 3, 1.001 * s, true),
                    (-frac - 1.0, 3, 0.999 * s, false),
                ]
            };
            for (nu, n, r, reduced) in [0.0, 0.3, 0.5].into_iter().flat_map(specs) {
                let expected = if reduced {
                    Accuracy::Reduced
                } else {
                    Accuracy::Normal
                };
                for (name, seq, _, _) in seq_fns::<T>() {
                    let mut oks = 0;
                    for scaling in [Scaling::Unscaled, Scaling::Exponential] {
                        for k in 0..12 {
                            let th = core::f64::consts::FRAC_PI_6 * f64::from(k);
                            let z =
                                Complex::new(T::from_f64(r * th.cos()), T::from_f64(r * th.sin()));
                            let mut out = zeros::<T>();
                            if let Ok(info) = seq(T::from_f64(nu), z, scaling, &mut out[..n]) {
                                assert_eq!(
                                    info.status, expected,
                                    "{name} ν={nu} n={n} |z|={r} θ={th} {scaling:?}"
                                );
                                oks += 1;
                            }
                        }
                    }
                    assert!(oks > 0, "{name} ν={nu} n={n} |z|={r}: no Ok result");
                }
            }
        }
        check::<f64>();
        check::<f32>();
    }

    #[test]
    fn range_limit_gives_total_precision_loss() {
        fn check<T: BesselFloat>() {
            let aa = crate::utils::range_limit::<T>().to_f64().unwrap();
            let unit = Complex::new(T::from_f64(0.6), T::from_f64(0.8));
            let (above, below) = (1.0 + 1e-6, 1.0 - 1e-6);
            let tpl = Err(Error::TotalPrecisionLoss);
            for (name, seq, _, _) in seq_fns::<T>() {
                let mut out = zeros::<T>();
                for scaling in [Scaling::Unscaled, Scaling::Exponential] {
                    let mut run =
                        |nu: f64, z: Complex<T>| seq(T::from_f64(nu), z, scaling, &mut out[..1]);
                    for sign in [1.0, -1.0] {
                        assert_eq!(run(sign * aa * above, unit), tpl, "{name} ν above AA");
                        assert_ne!(run(sign * aa * below, unit), tpl, "{name} ν below AA");
                    }
                    let far = |f: f64| unit * T::from_f64(aa * f);
                    assert_eq!(run(0.3, far(above)), tpl, "{name} |z| above AA");
                    assert_ne!(run(0.3, far(below)), tpl, "{name} |z| below AA");
                }
            }
        }
        check::<f64>();
        check::<f32>();
    }

    #[test]
    fn airy_status_follows_z() {
        type RawFn<T> = fn(Complex<T>, Scaling) -> Result<AiryResult<T>, Error>;
        fn check<T: BesselFloat>() {
            let aa = crate::utils::range_limit::<T>()
                .to_f64()
                .unwrap()
                .powf(2.0 / 3.0);
            let fns: [(&str, RawFn<T>); 4] = [
                ("Ai", airy_raw),
                ("Ai'", airyprime_raw),
                ("Bi", biry_raw),
                ("Bi'", biryprime_raw),
            ];
            let at = |r: f64, k: i32| {
                let th = core::f64::consts::FRAC_PI_6 * f64::from(k);
                Complex::new(T::from_f64(r * th.cos()), T::from_f64(r * th.sin()))
            };
            for (name, f) in fns {
                for (r, expected) in [
                    (1.001 * aa.sqrt(), Accuracy::Reduced),
                    (0.999 * aa.sqrt(), Accuracy::Normal),
                ] {
                    let mut oks = 0;
                    for scaling in [Scaling::Unscaled, Scaling::Exponential] {
                        for k in 0..12 {
                            if let Ok(v) = f(at(r, k), scaling) {
                                assert_eq!(v.status, expected, "{name} |z|={r} k={k} {scaling:?}");
                                oks += 1;
                            }
                        }
                    }
                    assert!(oks > 0, "{name} |z|={r}: no Ok result");
                }
                for k in 0..12 {
                    let tpl = Err(Error::TotalPrecisionLoss);
                    let s = Scaling::Exponential;
                    assert_eq!(f(at(aa * (1.0 + 1e-6), k), s), tpl, "{name} k={k} above");
                    assert_ne!(f(at(aa * (1.0 - 1e-6), k), s), tpl, "{name} k={k} below");
                }
            }
        }
        check::<f64>();
        check::<f32>();
    }

    // ── Edge: empty output ──

    #[test]
    fn seq_into_empty_output_is_invalid_input() {
        let z = Complex64::new(1.5, 0.5);
        let s = Scaling::Unscaled;
        // Non-integer and integer ν take different code paths
        for nu in [-1.5, -2.0, 1.5] {
            for (name, seq, _, _) in seq_fns::<f64>() {
                assert_eq!(seq(nu, z, s, &mut []), Err(Error::InvalidInput), "{name}");
            }
        }
    }

    // ── Seq/single consistency over a grid of regions ──
    //
    // Every element of a `_seq` result must match the single-value function at
    // the same order. The grid spans negative and positive orders, small to
    // near-overflow |z|, all four quadrants, and long sequences, so it reaches
    // the recurrence, rescaling, and analytic-continuation paths that only run
    // for n > 1.

    type SeqIntoFn<T> = fn(T, Complex<T>, Scaling, &mut [Complex<T>]) -> Result<SeqInfo, Error>;
    type SingleFn<T> = fn(T, Complex<T>) -> Result<Complex<T>, Error>;
    /// (name, seq, single unscaled, single scaled)
    type SeqCase<T> = (&'static str, SeqIntoFn<T>, SingleFn<T>, SingleFn<T>);

    fn seq_fns<T: BesselFloat>() -> [SeqCase<T>; 6] {
        [
            ("J", besselj_seq_into, besselj, besselj_scaled),
            ("Y", bessely_seq_into, bessely, bessely_scaled),
            ("I", besseli_seq_into, besseli, besseli_scaled),
            ("K", besselk_seq_into, besselk, besselk_scaled),
            ("H1", hankel1_seq_into, hankel1, hankel1_scaled),
            ("H2", hankel2_seq_into, hankel2, hankel2_scaled),
        ]
    }

    /// Compare seq[j] with single(ν+j) for every (ν, |z|, arg z) on the grid.
    /// A sequence may fail as a whole only if some of its orders fail on their
    /// own (e.g. orders below the requested range must not cause an error),
    /// with one exception kept from the Fortran: K tests order max(last
    /// order, n), up to one order above the last for orders starting below 1,
    /// so such K, H, and Y sequences can report `Overflow` just below the
    /// limit (e.g. K from ν = 0.5 at z = 0.05 with n = 97). The converse does
    /// not hold either: Amos's overflow tests depend on the orders and length
    /// of the call, so a single value can report `Overflow` where a sequence
    /// that contains it succeeds (as in the Fortran, e.g. f32 K at ν = 10.5
    /// alone vs. from ν = 7.5 with n = 9, z = 90·e^{-2.6i}). Elements whose
    /// single value is an error, has a non-finite norm, or lies below 1e3
    /// times the smallest normal number are skipped.
    fn check_seq_grid<T: BesselFloat>(
        nus: &[f64],
        radii: &[f64],
        args: &[f64],
        n: usize,
        tol: f64,
    ) {
        let floor = T::MACH_TINY * T::from_f64(1e3);
        for (name, seq, single, single_scaled) in seq_fns::<T>() {
            for scaling in [Scaling::Unscaled, Scaling::Exponential] {
                let single = if scaling == Scaling::Unscaled {
                    single
                } else {
                    single_scaled
                };
                for &nu in nus {
                    for &r in radii {
                        for &th in args {
                            let nu_t = T::from_f64(nu);
                            let z = Complex::from_polar(T::from_f64(r), T::from_f64(th));
                            let mut buf = zeros::<T>();
                            let values = &mut buf[..n];
                            match seq(nu_t, z, scaling, values) {
                                Ok(_) => assert!(
                                    values.iter().all(|&v| finite(v)),
                                    "{name} {scaling:?}: nu={nu}, z={z:?}, n={n}: {values:?}"
                                ),
                                Err(e) => {
                                    let some_order_fails = (0..n)
                                        .any(|j| single(nu_t + T::from_f64(j as f64), z).is_err());
                                    assert!(
                                        some_order_fails,
                                        "{name} {scaling:?}: nu={nu}, z={z:?}, n={n}: seq \
                                         failed with {e:?} but every single value succeeds"
                                    );
                                    continue;
                                }
                            }
                            for (j, &w) in values.iter().enumerate() {
                                let order = nu_t + T::from_f64(j as f64);
                                let Ok(v) = single(order, z) else {
                                    continue;
                                };
                                assert!(
                                    finite(v),
                                    "{name} {scaling:?}: order={order:?}, z={z:?}: Ok({v:?})"
                                );
                                if !(v.norm() > floor && v.norm().is_finite()) {
                                    continue;
                                }
                                let err = ((w - v).norm() / v.norm()).to_f64().unwrap();
                                assert!(
                                    err < tol,
                                    "{name} {scaling:?}: nu={nu}, z={z:?}, n={n}, j={j}: \
                                     seq={w:?}, single={v:?}, rel_err={err:e}"
                                );
                            }
                        }
                    }
                }
            }
        }
    }

    /// Angles covering all four quadrants, the real and imaginary axes, and
    /// both sides of the |Im z| = √3·|Re z| region boundary.
    const ARGS: [f64; 8] = [
        0.0,
        0.5,
        1.2,
        core::f64::consts::FRAC_PI_2,
        2.2,
        3.0,
        -1.0,
        -2.6,
    ];

    /// Recurrence paths in f64. The seq values come from recurrence while the
    /// single values come from direct expansions, so their ~1e-14 errors do not
    /// cancel (observed up to ~6e-12 for n = 100); a misplaced or mis-scaled
    /// element gives O(1e-3) error or worse.
    const TOL_GRID_F64: f64 = 1e-10;

    #[test]
    fn seq_matches_single_grid_f64() {
        // Orders: all-negative / crossing (integer and not), small, and beyond
        // FNUL (≈ 86) so the uniform expansions recur. Radii include values near
        // the ELIM/ALIM scaling thresholds (≈ 665–700) and beyond, where low
        // orders overflow but ν = -200 does not. ν = 575 at |z| = 360 reaches
        // scaled Y with 2|Im z| > ELIM, where the K term still dominates. -0.0
        // is an edge case of the sign dispatch; n = 1 is the one-element
        // lattice edge case. For n = 9, ν = -3 / -4 / -7 cover an integer
        // crossing whose largest |order| is positive / both / negative. At
        // ν = -900.3, |z| = 330 / 360, scaled I needs K where Amos's scaled K
        // overflows.
        for n in [1, 9] {
            check_seq_grid::<f64>(
                &[
                    -900.3, -200.5, -200.0, -20.0, -12.3, -7.0, -5.3, -4.0, -3.0, -2.5, -0.0, 0.0,
                    0.4, 13.5, 46.2, 81.7, 121.3, 575.0,
                ],
                &[
                    0.3, 3.0, 17.0, 45.0, 120.0, 330.0, 360.0, 666.0, 698.0, 705.0, 709.0,
                ],
                &ARGS,
                n,
                TOL_GRID_F64,
            );
        }
    }

    #[test]
    fn seq_matches_single_grid_f64_long() {
        // n = 100 with small ν: ν + n − 1 exceeds FNUL while ν itself does not.
        // Negative non-integer ν spans several stack chunks of the secondary
        // function (all negative, and crossing zero with more negative orders
        // than a chunk holds).
        check_seq_grid::<f64>(
            &[-80.3, -40.3, 0.5, 3.3],
            &[2.2, 25.0, 90.0],
            &ARGS,
            100,
            TOL_GRID_F64,
        );
    }

    /// f32 hits the scaling thresholds at |values| ≈ 1e28, so moderate |z|
    /// exercises the rescaling branches. Observed up to ~1.4e-4 on this grid;
    /// misplaced or mis-scaled elements give O(1) error or worse. (Off this grid,
    /// near the turning point ν ≈ |z| ≈ FNUL, Amos's single-precision algorithm
    /// itself loses up to ~2e-2, so random points would need a looser bound.)
    const TOL_GRID_F32: f64 = 1e-3;

    #[test]
    fn seq_matches_single_grid_f32() {
        // At |z| = 90, low orders overflow but ν = -60 does not. ν = 70 at
        // |z| = 45 reaches scaled Y with 2|Im z| > ELIM (K term dominant).
        // ν = -100.5 at |z| = 50 as ν = -900.3 at |z| = 360 in f64.
        check_seq_grid::<f32>(
            &[
                -100.5, -60.0, -25.5, -9.0, -4.6, -0.0, 0.0, 0.4, 7.5, 21.2, 29.9, 46.3, 70.0,
            ],
            &[0.3, 3.0, 17.0, 45.0, 50.0, 70.0, 90.0],
            &ARGS,
            9,
            TOL_GRID_F32,
        );
    }

    // ── Three-term recurrence across ν = 0 ──
    //
    // Negative orders come from reflection formulas shared by the single-value
    // and `_seq` functions, so comparing the two cannot catch an error in a
    // formula. The recurrence can: across ν = 0 it links reflected values to
    // directly computed ones. Every scaling factor is independent of the order,
    // so scaled values satisfy the same recurrence.

    /// Check C(ν-1) + s·C(ν+1) = t·(2ν/z)·C(ν) on consecutive `_seq` elements,
    /// with (s, t) = (1, 1) for J, Y, H1, H2, (-1, 1) for I, and (-1, -1) for K
    /// (DLMF 10.6.1, 10.29.1). The residual is relative to the largest term.
    fn check_recurrence_grid<T: BesselFloat>(
        nus: &[f64],
        radii: &[f64],
        args: &[f64],
        n: usize,
        tol: f64,
    ) {
        for (name, seq, _, _) in seq_fns::<T>() {
            let (s, t) = match name {
                "I" => (-1.0, 1.0),
                "K" => (-1.0, -1.0),
                _ => (1.0, 1.0),
            };
            let (s, t) = (T::from_f64(s), T::from_f64(t));
            for scaling in [Scaling::Unscaled, Scaling::Exponential] {
                for &nu in nus {
                    for &r in radii {
                        for &th in args {
                            let nu_t = T::from_f64(nu);
                            let z = Complex::from_polar(T::from_f64(r), T::from_f64(th));
                            let mut buf = zeros::<T>();
                            let values = &mut buf[..n];
                            if seq(nu_t, z, scaling, values).is_err() {
                                continue;
                            }
                            assert!(
                                values.iter().all(|&v| finite(v)),
                                "{name} {scaling:?}: nu={nu}, z={z:?}, n={n}: {values:?}"
                            );
                            for (j, w) in values.windows(3).enumerate() {
                                // Underflowed (zeroed) elements or ones with a non-finite
                                // norm break the recurrence
                                if w.iter()
                                    .any(|v| v.norm() == T::zero() || !v.norm().is_finite())
                                {
                                    continue;
                                }
                                let order = nu_t + T::from_f64((j + 1) as f64);
                                let lhs = w[0] + w[2] * s;
                                let rhs = w[1] * (z.inv() * (T::from_f64(2.0) * order * t));
                                let mag = w[0].norm().max(w[2].norm()).max(rhs.norm());
                                let err = ((lhs - rhs).norm() / mag).to_f64().unwrap();
                                assert!(
                                    err < tol,
                                    "{name} {scaling:?}: nu={nu}, z={z:?}, order={:?}: \
                                     recurrence residual {err:e}",
                                    order.to_f64()
                                );
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn seq_recurrence_across_zero_f64() {
        // Non-integer (generic and half-integer) and integer orders crossing
        // zero, plus all-negative sequences.
        check_recurrence_grid::<f64>(
            &[-12.3, -5.3, -4.0, -3.7, -2.5, -0.3],
            &[0.3, 3.0, 17.0, 45.0],
            &ARGS,
            9,
            1e-11, // observed up to ~1.3e-13
        );
    }

    #[test]
    fn seq_recurrence_across_zero_f32() {
        check_recurrence_grid::<f32>(
            &[-12.3, -5.3, -4.0, -3.7, -2.5, -0.3],
            &[0.3, 3.0, 17.0, 45.0],
            &ARGS,
            9,
            1e-4, // observed up to ~1e-5
        );
    }

    // ── Chunked workspace ──
    //
    // Y's K values and the secondary function of the negative non-integer
    // reflection formulas go to a workspace, in chunks of its length (Y, and
    // I with non-integer ν < 0) or of half of it (J and Y with non-integer
    // ν < 0, except half-integer ν, which need one function). A workspace
    // that covers the whole
    // sequence (as `_seq` allocates) gives one Amos call per function, so
    // compare short workspaces against it. Amos's tests depend on the orders
    // and length of each call, so a chunked sequence may fail only where some
    // single value fails, as above.

    type ImplFn<T> = for<'a> fn(
        T,
        Complex<T>,
        Scaling,
        &mut [Complex<T>],
        Workspace<'a, T>,
    ) -> Result<SeqInfo, Error>;

    /// (name, implementation, single unscaled, single scaled)
    type ImplCase<T> = (&'static str, ImplFn<T>, SingleFn<T>, SingleFn<T>);

    fn impl_fns<T: BesselFloat>() -> [ImplCase<T>; 3] {
        [
            ("J", besselj_seq_impl, besselj, besselj_scaled),
            ("Y", bessely_seq_impl, bessely, bessely_scaled),
            ("I", besseli_seq_impl, besseli, besseli_scaled),
        ]
    }

    /// Bitwise equality (exact through the lossless conversion to f64).
    fn same_bits<T: BesselFloat>(x: Complex<T>, y: Complex<T>) -> bool {
        let bits = |v: T| v.to_f64().unwrap().to_bits();
        bits(x.re) == bits(y.re) && bits(x.im) == bits(y.im)
    }

    fn check_chunk_invariance<T: BesselFloat>(
        nus: &[f64],
        radii: &[f64],
        ns: &[usize],
        ws_len: usize,
        tol: f64,
    ) {
        let floor = T::MACH_TINY * T::from_f64(1e3);
        let czero = Complex::new(T::zero(), T::zero());
        for (name, f, single, single_scaled) in impl_fns::<T>() {
            for scaling in [Scaling::Unscaled, Scaling::Exponential] {
                let single = if scaling == Scaling::Unscaled {
                    single
                } else {
                    single_scaled
                };
                for &nu in nus {
                    for &r in radii {
                        for &th in &ARGS {
                            for &n in ns {
                                let nu_t = T::from_f64(nu);
                                let z = Complex::from_polar(T::from_f64(r), T::from_f64(th));
                                let (mut a, mut b) = (zeros::<T>(), zeros::<T>());
                                let (a, b) = (&mut a[..n], &mut b[..n]);
                                let mut ws_whole = [czero; 2 * MAX_N];
                                let mut ws_short = [czero; 2 * MAX_N];
                                let whole = f(nu_t, z, scaling, a, Workspace::Slice(&mut ws_whole));
                                let chunked = f(
                                    nu_t,
                                    z,
                                    scaling,
                                    b,
                                    Workspace::Slice(&mut ws_short[..ws_len]),
                                );
                                for (r, v) in [(&whole, &*a), (&chunked, &*b)] {
                                    assert!(
                                        r.is_err() || v.iter().all(|&x| finite(x)),
                                        "{name} {scaling:?} ws={ws_len}: nu={nu}, z={z:?}, \
                                         n={n}: {v:?}"
                                    );
                                }
                                let some_single_fails = || {
                                    (0..n).any(|j| single(nu_t + T::from_f64(j as f64), z).is_err())
                                };
                                let (info_a, info_b) = match (whole, chunked) {
                                    (Ok(ia), Ok(ib)) => (ia, ib),
                                    (Ok(_), Err(e)) => {
                                        assert!(
                                            some_single_fails(),
                                            "{name} {scaling:?} ws={ws_len}: nu={nu}, z={z:?}, \
                                             n={n}: chunked failed with {e:?}, whole call and \
                                             every single value succeed"
                                        );
                                        continue;
                                    }
                                    // Chunks can pass Amos's tests where the whole call
                                    // fails (e.g. K's test of max(last order, n)); the
                                    // values must then match the single values.
                                    (Err(_), Ok(_)) => {
                                        for (j, &y) in b.iter().enumerate() {
                                            let order = nu_t + T::from_f64(j as f64);
                                            let Ok(v) = single(order, z) else {
                                                continue;
                                            };
                                            assert!(
                                                finite(v),
                                                "{name} {scaling:?}: order={order:?}, z={z:?}: \
                                                 Ok({v:?})"
                                            );
                                            if !(v.norm() > floor && v.norm().is_finite()) {
                                                continue;
                                            }
                                            let err = ((y - v).norm() / v.norm()).to_f64().unwrap();
                                            assert!(
                                                err < tol,
                                                "{name} {scaling:?} ws={ws_len}: nu={nu}, \
                                                 z={z:?}, n={n}, j={j}: chunked={y:?}, \
                                                 single={v:?}"
                                            );
                                        }
                                        continue;
                                    }
                                    (Err(_), Err(_)) => continue,
                                };
                                if 2 * n <= ws_len {
                                    // One chunk: the same calls as the whole sequence
                                    assert_eq!(
                                        info_a, info_b,
                                        "{name} {scaling:?} ws={ws_len}: nu={nu}, n={n}"
                                    );
                                    for (&x, &y) in a.iter().zip(b.iter()) {
                                        assert!(
                                            same_bits(x, y),
                                            "{name} {scaling:?} ws={ws_len}: nu={nu}, z={z:?}, \
                                             n={n}: {x:?} vs {y:?}"
                                        );
                                    }
                                    continue;
                                }
                                // The underflow count is decided per call, so only the
                                // status must match
                                assert_eq!(
                                    info_a.status, info_b.status,
                                    "{name} {scaling:?} ws={ws_len}: nu={nu}, n={n}"
                                );
                                for (j, (&x, &y)) in a.iter().zip(b.iter()).enumerate() {
                                    if !(x.norm() > floor && x.norm().is_finite()) {
                                        continue;
                                    }
                                    let err = ((x - y).norm() / x.norm()).to_f64().unwrap();
                                    assert!(
                                        err < tol,
                                        "{name} {scaling:?} ws={ws_len}: nu={nu}, z={z:?}, \
                                         n={n}, j={j}: whole={x:?}, chunked={y:?}, \
                                         rel_err={err:e}"
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /// Workspace lengths: chunks of 1, 2, 7 orders for J and Y with non-integer,
    /// non-half-integer ν < 0 (half the workspace) and of 2, 4, 14 otherwise,
    /// and the stack workspace.
    const WS_LENS: [usize; 4] = [2, 4, 14, SEQ_WORKSPACE];

    #[test]
    fn seq_chunk_size_invariance_f64() {
        // Negative non-integer ν (all negative, and crossing zero) chunk the
        // secondary function; positive ν and negative integer ν (both mirror
        // branches of a crossing: n = 100 from −40 and from −70) chunk the K
        // values inside Y. Radii reach the ELIM/ALIM thresholds. With the
        // stack workspace, n = 32 and 33 end at a chunk boundary or one past it
        // for J and Y with non-integer ν < 0, and n = 9 is a single chunk.
        let nus = [
            -80.3, -70.0, -40.5, -40.3, -40.0, -12.3, -0.7, 0.4, 3.3, 81.7,
        ];
        let radii = [0.3, 3.0, 17.0, 45.0, 120.0, 666.0, 698.0, 705.0];
        let ns = [9, 32, 33, 65, 100];
        for ws_len in WS_LENS {
            check_chunk_invariance::<f64>(&nus, &radii, &ns, ws_len, TOL_CHUNK_F64);
        }
    }

    #[test]
    fn seq_chunk_size_invariance_f32() {
        // Thresholds sit at |z| ≈ 34–100 in f32; z = 90·e^{-2.6i} is where K's
        // overflow test depends on the call (see `check_seq_grid`).
        let nus = [-70.0, -40.3, -40.0, -15.5, -4.6, 0.4, 7.5, 29.9];
        let radii = [3.0, 17.0, 34.0, 45.0, 70.0, 90.0, 100.0];
        let ns = [9, 32, 33, 65, 100];
        for ws_len in WS_LENS {
            check_chunk_invariance::<f32>(&nus, &radii, &ns, ws_len, TOL_CHUNK_F32);
        }
    }

    /// Chunks restart Amos's algorithms, so their values differ from the whole
    /// call as single values do, plus where Amos's own error is largest: on
    /// these grids up to ~1.4e-9 in f64 (Y near |z| = 705 on the real axis,
    /// where both differ from mpmath by ~3e-9) and ~3.9e-3 in f32 (near the
    /// turning point). Off the grids, cancellation in the reflection formulas
    /// can reach ~1.3e-8 (J, ν = −250.7, z = 698, where |J| ≈ 5e-7 comes from
    /// J and Y terms ≈ 3e-2); the whole call itself shifts by ~3e-9 there with
    /// n. A misplaced or mis-scaled chunk gives O(1) error.
    const TOL_CHUNK_F64: f64 = 1e-8;
    const TOL_CHUNK_F32: f64 = 2e-2;

    // ── Output buffer contents ──

    #[test]
    fn seq_into_ignores_initial_out_contents() {
        // Every path must overwrite `out`; NaN left behind would show up
        let z_list = [Complex64::new(1.5, 0.5), Complex64::new(-30.0, 20.0)];
        for (name, seq, _, _) in seq_fns::<f64>() {
            for nu in [-40.3, -7.0, -2.5, 0.4, 3.0] {
                for z in z_list {
                    for n in [1, 9, 40] {
                        let mut a = [Complex64::new(0.0, 0.0); 40];
                        let mut b = [Complex64::new(f64::NAN, f64::NAN); 40];
                        for scaling in [Scaling::Unscaled, Scaling::Exponential] {
                            let ra = seq(nu, z, scaling, &mut a[..n]);
                            let rb = seq(nu, z, scaling, &mut b[..n]);
                            assert_eq!(ra, rb, "{name}: nu={nu}, z={z:?}, n={n}");
                            if ra.is_err() {
                                continue;
                            }
                            for (&x, &y) in a[..n].iter().zip(b[..n].iter()) {
                                assert!(
                                    same_bits(x, y),
                                    "{name}: nu={nu}, z={z:?}, n={n}: {x:?} vs {y:?}"
                                );
                            }
                        }
                    }
                }
            }
        }
    }
}

// ── Allocating `_seq` wrappers ──

#[cfg(all(test, feature = "std"))]
mod seq_vec_tests {
    use super::*;
    use num_complex::Complex64;

    /// Non-finite arguments are rejected before the n values are allocated:
    /// with n = usize::MAX, allocating first would panic in `vec!`.
    #[test]
    fn seq_rejects_non_finite_arguments_before_allocating() {
        fn check<T: BesselFloat>() {
            type Seq<T> = fn(T, Complex<T>, Scaling, usize) -> Result<BesselResult<T>, Error>;
            let fns: [Seq<T>; 6] = [
                besselj_seq,
                bessely_seq,
                besseli_seq,
                besselk_seq,
                hankel1_seq,
                hankel2_seq,
            ];
            let one = T::one();
            let bad = [T::nan(), T::infinity(), T::neg_infinity()];
            let mut args = alloc::vec::Vec::new();
            for &b in &bad {
                // ν < 0 for −∞ also covers the negative-order workspaces
                args.push((b, Complex::new(one, one)));
                args.push((one, Complex::new(b, one)));
                args.push((-one - one / (one + one), Complex::new(one, b)));
            }
            for f in fns {
                for &(nu, z) in &args {
                    for scaling in [Scaling::Unscaled, Scaling::Exponential] {
                        assert_eq!(
                            f(nu, z, scaling, usize::MAX).err(),
                            Some(Error::InvalidInput),
                            "nu={nu:?} z={z:?}"
                        );
                    }
                }
            }
        }
        check::<f64>();
        check::<f32>();
    }

    /// `_seq` gives every function a heap workspace long enough for one Amos
    /// call (as in 0.4), unlike the stack chunks of `_seq_into`: it must match
    /// a workspace of 2n, which holds every function whole. The reference
    /// workspace starts as NaN, so a read of an unwritten element would show.
    /// Half-integers above FNUL (≈ 85) are needed to see a short K workspace
    /// in J: below it, K's recurrence makes chunked K bit-exact. The longer
    /// sequences span several stack chunks.
    #[test]
    fn seq_computes_each_function_in_one_call() {
        type Seq = fn(f64, Complex64, Scaling, usize) -> Result<BesselResult<f64>, Error>;
        type Impl = for<'a> fn(
            f64,
            Complex64,
            Scaling,
            &mut [Complex64],
            Workspace<'a, f64>,
        ) -> Result<SeqInfo, Error>;
        let fns: [(&str, Seq, Impl); 3] = [
            ("J", besselj_seq, besselj_seq_impl),
            ("Y", bessely_seq, bessely_seq_impl),
            ("I", besseli_seq, besseli_seq_impl),
        ];
        const N: usize = 128;
        // Integer, half-integer, and other ν: all orders negative, or crossing
        let nus = [
            0.4, -2.0, -30.0, -0.5, -2.5, -40.5, -90.5, -127.5, -200.5, -0.3, -2.7, -45.3, -127.6,
        ];
        let zs = [
            Complex64::new(0.4, 0.1),
            Complex64::from_polar(17.0, -1.0),
            Complex64::from_polar(25.0, 0.5),
            Complex64::from_polar(45.0, 3.0),
            Complex64::new(-30.0, 0.0),
        ];
        for (name, seq, imp) in fns {
            for nu in nus {
                for z in zs {
                    for n in [1, 2, 5, 40, N] {
                        for scaling in [Scaling::Unscaled, Scaling::Exponential] {
                            let r = seq(nu, z, scaling, n);
                            let mut out = [Complex64::new(0.0, 0.0); N];
                            let mut ws = [Complex64::new(f64::NAN, f64::NAN); 2 * N];
                            let info = imp(
                                nu,
                                z,
                                scaling,
                                &mut out[..n],
                                Workspace::Slice(&mut ws[..2 * n]),
                            );
                            let ctx = alloc::format!("{name} {scaling:?}: nu={nu}, z={z:?}, n={n}");
                            let (r, info) = match (r, info) {
                                (Ok(r), Ok(info)) => (r, info),
                                (r, info) => {
                                    assert_eq!(r.err(), info.err(), "{ctx}");
                                    continue;
                                }
                            };
                            assert_eq!(
                                (r.underflow_count, r.status),
                                (info.underflow_count, info.status),
                                "{ctx}"
                            );
                            for (j, (x, y)) in r.values.iter().zip(out.iter()).enumerate() {
                                assert!(
                                    x.re.to_bits() == y.re.to_bits()
                                        && x.im.to_bits() == y.im.to_bits(),
                                    "{ctx}, j={j}: {x:?} vs {y:?}"
                                );
                            }
                        }
                    }
                }
            }
        }
    }

    /// f32 Y from ν = −4194304.5 with n = 4194307 crosses zero: Y(0) at the
    /// positive orders is infinite, while the negative orders (from J) are
    /// beyond f32's range limit 2^22. The pole must win, as in
    /// `zero_z_poles_are_invalid_input_f32` (~33 MB per buffer).
    #[test]
    fn zero_z_y_crossing_beyond_range_is_invalid_input() {
        let nu = -4_194_304.5_f32;
        let z = Complex::new(0.0_f32, 0.0);
        let n = 4_194_307;
        assert_eq!(
            bessely_seq(nu, z, Scaling::Unscaled, n).err(),
            Some(Error::InvalidInput)
        );
        let mut out = alloc::vec![z; n];
        assert_eq!(
            bessely_seq_into(nu, z, Scaling::Unscaled, &mut out),
            Err(Error::InvalidInput)
        );
    }

    type SeqPair<T> = (
        &'static str,
        fn(T, Complex<T>, Scaling, usize) -> Result<BesselResult<T>, Error>,
        fn(T, Complex<T>, Scaling, &mut [Complex<T>]) -> Result<SeqInfo, Error>,
    );

    /// These sequences are short enough for one workspace chunk, so `_seq`
    /// and `_seq_into` make the same Amos calls and agree bit for bit,
    /// signed zeros included. The z on the four half-axes go through the
    /// axis post-processing.
    fn check_seq_matches_seq_into<T: BesselFloat>() {
        let pairs: [SeqPair<T>; 6] = [
            ("J", besselj_seq, besselj_seq_into),
            ("Y", bessely_seq, bessely_seq_into),
            ("I", besseli_seq, besseli_seq_into),
            ("K", besselk_seq, besselk_seq_into),
            ("H1", hankel1_seq, hankel1_seq_into),
            ("H2", hankel2_seq, hankel2_seq_into),
        ];
        let c = |re: f64, im: f64| Complex::new(T::from_f64(re), T::from_f64(im));
        let bits = |v: &Complex<T>| {
            let b = |x: T| x.to_f64().unwrap().to_bits();
            (b(v.re), b(v.im))
        };
        let zs = [
            c(1.5, -0.5),
            c(2.5, 0.0),
            c(-2.5, 0.0),
            c(0.0, 2.5),
            c(0.0, -2.5),
        ];
        // ν < 0 takes each negative-order path: non-integer, integer, and
        // half-integer, each with all orders negative (n = 1, and n = 6 for
        // non-integer and half-integer) and crossing zero (n = 6)
        for (name, seq, seq_into) in pairs {
            for nu in [-5.3, -2.3, -2.0, -2.5, -6.5, 0.0, 1.7] {
                let nu = T::from_f64(nu);
                for z in zs {
                    for scaling in [Scaling::Unscaled, Scaling::Exponential] {
                        for n in [0, 1, 6] {
                            let ctx =
                                alloc::format!("{name}: nu={nu:?}, z={z:?}, {scaling:?}, n={n}");
                            let mut out = [c(0.0, 0.0); 6];
                            let expected = seq_into(nu, z, scaling, &mut out[..n]);
                            match seq(nu, z, scaling, n) {
                                Ok(r) => {
                                    let info = expected.expect(&ctx);
                                    assert!(
                                        r.values.iter().map(bits).eq(out[..n].iter().map(bits))
                                            && r.values.iter().all(|&v| finite(v)),
                                        "{ctx}: {:?} vs {:?}",
                                        r.values,
                                        &out[..n]
                                    );
                                    assert_eq!(r.underflow_count, info.underflow_count, "{ctx}");
                                    assert_eq!(r.status, info.status, "{ctx}");
                                }
                                Err(e) => {
                                    // Every point is in range, so only n = 0 may fail
                                    assert_eq!(n, 0, "{ctx}: {e:?}");
                                    assert_eq!(Err(e), expected, "{ctx}");
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn seq_matches_seq_into_f64() {
        check_seq_matches_seq_into::<f64>();
    }

    #[test]
    fn seq_matches_seq_into_f32() {
        check_seq_matches_seq_into::<f32>();
    }
}
