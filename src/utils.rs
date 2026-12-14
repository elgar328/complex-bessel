//! Numeric helpers shared by the algorithm modules: overflow-safe complex
//! absolute value (Amos ZABS) and division (Smith's algorithm, plus the
//! Fortran ZDIV form used by `zasyi`), complex FMA, scaled exponential,
//! `sinpi`/`cospi`, the sequence workspace, and the argument and range
//! checks of the upper interfaces.

use num_complex::Complex;

use crate::machine::{BesselFloat, Sealed};
use crate::types::{Accuracy, Error};

/// Length of the stack workspace of the `_seq_into` functions (1 KB for f64).
///
/// Y needs its K values next to the I values in the output, and the
/// non-integer reflection formulas need a second function next to the first.
/// `_seq_into` puts those in this buffer, in chunks of its length (Y, and I
/// with non-integer ν < 0) or of half of it (J and Y with non-integer ν < 0,
/// whose reflection formulas also need Y's own K values). For half-integer
/// ν < 0, J and Y need only one function (Y's K values in whole chunks).
pub(crate) const SEQ_WORKSPACE: usize = 64;

/// Source of the workspace for a sequence computation.
pub(crate) enum Workspace<'a, T: BesselFloat> {
    /// A `SEQ_WORKSPACE` array on the stack; long sequences go in chunks.
    Stack,
    /// A heap buffer long enough that every function is one Amos call.
    #[cfg(feature = "std")]
    Heap,
    /// A given buffer (part of an outer workspace, or a length chosen by
    /// tests); its length sets the chunk size.
    Slice(&'a mut [Complex<T>]),
}

/// Run `f` with the workspace described by `ws`; `len` is the length a heap
/// buffer needs for one Amos call per function.
#[inline]
#[cfg_attr(not(feature = "std"), allow(unused_variables))]
pub(crate) fn with_workspace<T: BesselFloat, R>(
    ws: Workspace<'_, T>,
    len: usize,
    f: impl FnOnce(&mut [Complex<T>]) -> R,
) -> R {
    match ws {
        Workspace::Stack => with_stack_workspace(f),
        #[cfg(feature = "std")]
        Workspace::Heap => f(&mut alloc::vec![Complex::new(T::zero(), T::zero()); len]),
        Workspace::Slice(buf) => f(buf),
    }
}

/// Run `f` with a `SEQ_WORKSPACE` array. Out of line, so that the array takes
/// stack space only while `Workspace::Stack` is in use, not in every frame
/// that inlines [`with_workspace`].
#[inline(never)]
fn with_stack_workspace<T: BesselFloat, R>(f: impl FnOnce(&mut [Complex<T>]) -> R) -> R {
    let czero = Complex::new(T::zero(), T::zero());
    f(&mut [czero; SEQ_WORKSPACE])
}

/// Fused multiply-add for Complex: `s * a + b`.
///
/// Uses hardware FMA (std) or plain arithmetic (no_std) via
/// [`Sealed::fma`], avoiding the slow software FMA in libm
/// that `num_complex::Complex::mul_add` would invoke under `no_std`.
#[inline]
pub(crate) fn mul_add<T: BesselFloat>(s: Complex<T>, a: Complex<T>, b: Complex<T>) -> Complex<T> {
    // (s.re + s.im*i)(a.re + a.im*i) + (b.re + b.im*i)
    // re = s.re*a.re - s.im*a.im + b.re
    // im = s.re*a.im + s.im*a.re + b.im
    Complex::new(
        Sealed::fma(s.re, a.re, b.re) - s.im * a.im,
        Sealed::fma(s.re, a.im, Sealed::fma(s.im, a.re, b.im)),
    )
}

/// Fused multiply-add for Complex × scalar: `s * a + b`.
///
/// More efficient than full complex `mul_add` — no cross-term multiplications.
/// Uses hardware FMA (std) or plain arithmetic (no_std) via [`Sealed::fma`].
#[inline]
pub(crate) fn mul_add_scalar<T: BesselFloat>(s: Complex<T>, a: T, b: Complex<T>) -> Complex<T> {
    Complex::new(s.re.fma(a, b.re), s.im.fma(a, b.im))
}

/// Multiply a complex number by i: (a+bi)·i = -b+ai.
#[inline]
pub(crate) fn mul_i<T: BesselFloat>(c: Complex<T>) -> Complex<T> {
    Complex::new(-c.im, c.re)
}

/// Multiply a complex number by -i: (a+bi)·(-i) = b-ai.
#[inline]
pub(crate) fn mul_neg_i<T: BesselFloat>(c: Complex<T>) -> Complex<T> {
    Complex::new(c.im, -c.re)
}

/// `exp(w)·s` with the scale applied to the modulus first, as the Fortran does
/// (`STR = DEXP(WR)*S; WR = STR*DCOS(WI); WI = STR*DSIN(WI)`).
///
/// Near underflow `s` is 1/tol, and `exp(w)` computed first would round its
/// smaller component into the subnormal range before the scale lifts it.
#[inline]
pub(crate) fn exp_scaled<T: BesselFloat>(w: Complex<T>, s: T) -> Complex<T> {
    let a = w.re.exp() * s;
    Complex::new(a * w.im.cos(), a * w.im.sin())
}

/// Overflow-safe complex absolute value.
///
/// Computes `|z| = sqrt(re² + im²)` without intermediate overflow by
/// factoring out the larger component:
///   `max * sqrt(1 + (min/max)²)`
///
/// Equivalent to Fortran ZABS in TOMS 644.
#[inline]
pub(crate) fn zabs<T: BesselFloat>(z: Complex<T>) -> T {
    let u = z.re.abs();
    let v = z.im.abs();
    let s = u + v;
    if s == T::zero() {
        return T::zero();
    }
    if u > v {
        let q = v / u;
        u * (T::one() + q * q).sqrt()
    } else {
        let q = u / v;
        v * (T::one() + q * q).sqrt()
    }
}

/// Overflow-safe complex division `a / b` (Smith's algorithm).
///
/// Divides through by the larger component of `b`, so intermediates stay
/// bounded. Replaces Fortran ZDIV, which scales by `1/|b|` (a square root and
/// three roundings) and errs by up to ~3 ulp versus ~1 ulp here. In ZUNHJ and
/// ZUNIK the quotient feeds `ln((1+w)/z)`, whose difference from `w` cancels
/// near the turning point; the extra ulps were amplified enough to make f32
/// results several times less accurate than Amos's single-precision CBSUBS,
/// which uses native complex division at these sites.
///
/// Kept out of line: inlined into large callers such as `zbknu`, its two
/// branches slowed them more than a call costs (scaled Airy by ~10%).
#[inline(never)]
pub(crate) fn zdiv<T: BesselFloat>(a: Complex<T>, b: Complex<T>) -> Complex<T> {
    if b.re.abs() >= b.im.abs() {
        let r = b.im / b.re;
        let d = b.re + b.im * r;
        Complex::new((a.re + a.im * r) / d, (a.im - a.re * r) / d)
    } else {
        let r = b.re / b.im;
        let d = b.re * r + b.im;
        Complex::new((a.re * r + a.im) / d, (a.im * r - a.re) / d)
    }
}

/// Complex division `a / b` as in Fortran ZDIV, which scales `b` by `1/|b|`.
///
/// Less accurate than [`zdiv`] (~3 ulp instead of ~1), but its division and
/// square root involve only `b`. Where a loop carries `a` and computes `b`
/// independently (the ZASYI term loop), the loop-carried path is then
/// multiplications only; [`zdiv`] would put a division on it, which made J,
/// I, and Bi up to ~25% slower.
#[inline]
pub(crate) fn zdiv_by_norm<T: BesselFloat>(a: Complex<T>, b: Complex<T>) -> Complex<T> {
    let bm = T::one() / zabs(b);
    let cc = b.re * bm;
    let cd = b.im * bm;
    Complex::new((a.re * cc + a.im * cd) * bm, (a.im * cc - a.re * cd) * bm)
}

/// Overflow-safe reciprocal: `rz = 2 / z`.
///
/// Computes `2/z` without intermediate overflow by factoring out the
/// magnitude. Equivalent to the `RZ` computation in Fortran ZBKNU,
/// ZSERI, ZASYI, etc.
#[inline]
pub(crate) fn reciprocal_z<T: BesselFloat>(z: Complex<T>) -> Complex<T> {
    let one = T::one();
    let raz = one / zabs(z);
    let str = z.re * raz;
    let sti = -z.im * raz;
    Complex::new((str + str) * raz, (sti + sti) * raz)
}

/// Compute sin(π·x) with exact values at half-integers.
///
/// Reduces the argument modulo 2 first, so `sinpi(n)` is exactly 0 for
/// any integer `n`, and `sinpi(n + 0.5)` is exactly ±1. This avoids the
/// rounding errors of `(x * PI).sin()` when x is an integer
/// (e.g. `sin(PI)` = 1.22e-16 instead of 0).
///
/// Algorithm follows scipy/xsf: reduce to [0, 0.5], use symmetry.
#[inline]
pub(crate) fn sinpi<T: BesselFloat>(x: T) -> T {
    let zero = T::zero();
    let one = T::one();
    let two = T::from_f64(2.0);
    let half = T::from_f64(0.5);
    let one_half = T::from_f64(1.5);
    let pi = T::from_f64(core::f64::consts::PI);

    // sinpi is odd: sinpi(-x) = -sinpi(x)
    let (ax, sign) = if x < zero { (-x, -one) } else { (x, one) };

    // Reduce to [0, 2): r = ax mod 2
    let r = ax % two;

    // Exact special values
    if r == zero || r == one {
        return zero;
    }
    if r == half {
        return sign;
    }
    if r == one_half {
        return -sign;
    }

    // Use symmetry to reduce to [0, 0.5]
    let s = if r < half {
        (r * pi).sin()
    } else if r < one {
        ((one - r) * pi).sin()
    } else if r < one_half {
        -((r - one) * pi).sin()
    } else {
        -((two - r) * pi).sin()
    };

    sign * s
}

/// Compute cos(π·x) with exact values at integers and half-integers.
///
/// Reduces the argument modulo 2 first, so `cospi(n + 0.5)` is exactly 0
/// for any integer `n`, and `cospi(n)` is exactly ±1. This avoids the
/// catastrophic rounding errors of `(x * PI).cos()` when x is a
/// half-integer (e.g. `cos(1.5 * PI)` = −1.837e-16 instead of 0).
///
/// Next to a half-integer it evaluates sin(π·d) of the exact distance d,
/// so it keeps full relative accuracy there too (as scipy/xsf's cospi
/// does, with sin(π(r − 0.5)) or sin(π(r − 1.5)) for r = |x| mod 2).
#[inline]
pub(crate) fn cospi<T: BesselFloat>(x: T) -> T {
    let zero = T::zero();
    let one = T::one();
    let two = T::from_f64(2.0);
    let half = T::from_f64(0.5);
    let one_half = T::from_f64(1.5);
    let pi = T::from_f64(core::f64::consts::PI);

    // cospi is even: cospi(-x) = cospi(x)
    let ax = x.abs();

    // Reduce to [0, 2): r = ax mod 2
    let r = ax % two;

    // Exact special values
    if r == zero {
        return one;
    }
    if r == half || r == one_half {
        return zero;
    }
    if r == one {
        return -one;
    }

    // Reduce to an argument d in [0, 0.25] around the nearest multiple of
    // 0.5 (the differences are exact by Sterbenz's lemma), and use sin(πd)
    // next to the zeros at 0.5 and 1.5: cos(rπ) near rπ = π/2 would carry the
    // rounding of rπ, a relative error of about ε/|cos(rπ)|.
    let quarter = T::from_f64(0.25);
    let three_quarters = T::from_f64(0.75);
    let five_quarters = T::from_f64(1.25);
    let seven_quarters = T::from_f64(1.75);
    if r < quarter {
        (r * pi).cos()
    } else if r < half {
        ((half - r) * pi).sin()
    } else if r < three_quarters {
        -((r - half) * pi).sin()
    } else if r < one {
        -((one - r) * pi).cos()
    } else if r < five_quarters {
        -((r - one) * pi).cos()
    } else if r < one_half {
        -((one_half - r) * pi).sin()
    } else if r < seven_quarters {
        ((r - one_half) * pi).sin()
    } else {
        ((two - r) * pi).cos()
    }
}

/// Argument checks of the Bessel upper interfaces (Fortran IERR=1): n ≥ 1,
/// ν ≥ 0, finite z and ν. K, H and Y also reject z = 0 themselves.
///
/// Non-finite values must not get further: NaN passes every ordered
/// comparison, then panics at `to_i32()` deep in the algorithm chain.
#[inline]
pub(crate) fn check_args<T: BesselFloat>(z: Complex<T>, fnu: T, n: usize) -> Result<(), Error> {
    if n < 1 || fnu < T::zero() || !z.re.is_finite() || !z.im.is_finite() || !fnu.is_finite() {
        return Err(Error::InvalidInput);
    }
    Ok(())
}

/// Range limit AA = min(0.5/TOL, I1MACH(9)·0.5) of the upper interfaces, with
/// I1MACH(9) = 2^31 − 1, so the cap is 2^30 − 0.5. The Airy functions test
/// |z| against AA^(2/3).
#[inline]
pub(crate) fn range_limit<T: BesselFloat>() -> T {
    (T::from_f64(0.5) / T::tol()).min(T::from_f64(1073741823.5))
}

/// Range test of the upper interfaces: `x` (|z|, or the larger of |z| and the
/// highest order) above `aa` loses all significant digits (IERR=4), above
/// sqrt(aa) more than half of them (IERR=3).
#[inline]
pub(crate) fn range_accuracy<T: BesselFloat>(x: T, aa: T) -> Result<Accuracy, Error> {
    if x > aa {
        Err(Error::TotalPrecisionLoss)
    } else if x > aa.sqrt() {
        Ok(Accuracy::Reduced)
    } else {
        Ok(Accuracy::Normal)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_complex::Complex64;

    // ── zabs tests ──

    #[test]
    fn zabs_zero() {
        assert_eq!(zabs(Complex64::new(0.0, 0.0)), 0.0);
    }

    #[test]
    fn zabs_real_only() {
        let z = Complex64::new(3.0, 0.0);
        assert!((zabs(z) - 3.0).abs() < 1e-15);

        let z = Complex64::new(-5.0, 0.0);
        assert!((zabs(z) - 5.0).abs() < 1e-15);
    }

    #[test]
    fn zabs_imag_only() {
        let z = Complex64::new(0.0, 4.0);
        assert!((zabs(z) - 4.0).abs() < 1e-15);
    }

    #[test]
    fn zabs_3_4_triangle() {
        let z = Complex64::new(3.0, 4.0);
        assert!((zabs(z) - 5.0).abs() < 1e-15);
    }

    #[test]
    fn zabs_large_values_no_overflow() {
        // Values near sqrt(f64::MAX) would overflow with naive re²+im²
        let big = 1.0e154;
        let z = Complex64::new(big, big);
        let result = zabs(z);
        let expected = big * 2.0_f64.sqrt();
        assert!((result - expected).abs() / expected < 1e-15);
    }

    #[test]
    fn zabs_tiny_values_no_underflow() {
        let tiny = 1.0e-308;
        let z = Complex64::new(tiny, tiny);
        let result = zabs(z);
        assert!(result > 0.0);
        let expected = tiny * 2.0_f64.sqrt();
        assert!((result - expected).abs() / expected < 1e-15);
    }

    #[test]
    fn zabs_asymmetric() {
        // |1 + i| = sqrt(2)
        let z = Complex64::new(1.0, 1.0);
        let expected = 2.0_f64.sqrt();
        assert!((zabs(z) - expected).abs() < 1e-15);
    }

    // ── zdiv tests ──

    #[test]
    fn zdiv_simple() {
        // (1+0i) / (1+0i) = 1+0i
        let a = Complex64::new(1.0, 0.0);
        let b = Complex64::new(1.0, 0.0);
        let c = zdiv(a, b);
        assert!((c.re - 1.0).abs() < 1e-15);
        assert!(c.im.abs() < 1e-15);
    }

    #[test]
    fn zdiv_i_div_i() {
        // i / i = 1
        let a = Complex64::new(0.0, 1.0);
        let b = Complex64::new(0.0, 1.0);
        let c = zdiv(a, b);
        assert!((c.re - 1.0).abs() < 1e-15);
        assert!(c.im.abs() < 1e-15);
    }

    #[test]
    fn zdiv_known_result() {
        // (3+4i) / (1+2i) = (11/5 - 2/5 i)
        let a = Complex64::new(3.0, 4.0);
        let b = Complex64::new(1.0, 2.0);
        let c = zdiv(a, b);
        assert!((c.re - 2.2).abs() < 1e-14);
        assert!((c.im - (-0.4)).abs() < 1e-14);
    }

    #[test]
    fn zdiv_inverse() {
        // a / b * b ≈ a
        let a = Complex64::new(1.23456789, -9.87654321);
        let b = Complex64::new(0.314159, 2.71829);
        let c = zdiv(a, b);
        // Multiply back: c * b
        let recovered = Complex64::new(c.re * b.re - c.im * b.im, c.re * b.im + c.im * b.re);
        assert!((recovered.re - a.re).abs() < 1e-13);
        assert!((recovered.im - a.im).abs() < 1e-13);
    }

    #[test]
    fn zdiv_f32_within_two_ulp() {
        // Normwise error against the f64 quotient, over sign/magnitude combos
        // (including near-zero components and ratios far from 1)
        let vals: [f32; 12] = [
            -3.7, -1.0, -0.31, -1e-3, 0.0, 2e-3, 0.27, 0.9, 1.0, 1.7, 12.5, 1e4,
        ];
        for &ar in &vals {
            for &ai in &vals {
                for &br in &vals {
                    for &bi in &vals {
                        if br == 0.0 && bi == 0.0 {
                            continue;
                        }
                        let q = zdiv(Complex::new(ar, ai), Complex::new(br, bi));
                        let exact = Complex64::new(ar.into(), ai.into())
                            / Complex64::new(br.into(), bi.into());
                        if exact.norm() == 0.0 {
                            continue;
                        }
                        let err = (Complex64::new(q.re.into(), q.im.into()) - exact).norm()
                            / exact.norm();
                        assert!(
                            err < 2.0 * f64::from(f32::EPSILON),
                            "({ar},{ai})/({br},{bi}): {q:?} vs {exact:?}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn zdiv_large_denominator_no_overflow() {
        let a = Complex64::new(1.0, 1.0);
        let b = Complex64::new(1.0e200, 1.0e200);
        let c = zdiv(a, b);
        // Expected: (1+i)/(1e200+1e200i) = 1/1e200
        let expected_re = 1.0e-200;
        assert!((c.re - expected_re).abs() / expected_re < 1e-14);
        assert!(c.im.abs() < 1e-214);
    }

    #[test]
    fn zdiv_by_norm_matches_zdiv() {
        // Agrees with the Smith quotient to a few ulp, including operands
        // whose products would overflow without scaling
        let vals = [
            -3.7e200, -1.0, -0.31, -1e-3, 0.0, 2e-3, 0.27, 1.7, 12.5, 4e-200,
        ];
        for &ar in &vals {
            for &ai in &vals {
                for &br in &vals {
                    for &bi in &vals {
                        if br == 0.0 && bi == 0.0 {
                            continue;
                        }
                        let (a, b) = (Complex64::new(ar, ai), Complex64::new(br, bi));
                        let (q, s) = (zdiv_by_norm(a, b), zdiv(a, b));
                        if s.norm() == 0.0 || !s.norm().is_normal() {
                            continue;
                        }
                        let err = (q - s).norm() / s.norm();
                        assert!(err < 8.0 * f64::EPSILON, "{a}/{b}: {q} vs {s}");
                    }
                }
            }
        }
    }

    // ── f32 tests ──

    #[test]
    fn zabs_f32() {
        use num_complex::Complex32;
        let z = Complex32::new(3.0, 4.0);
        assert!((zabs(z) - 5.0).abs() < 1e-6);
    }

    #[test]
    fn zdiv_f32() {
        use num_complex::Complex32;
        let a = Complex32::new(3.0, 4.0);
        let b = Complex32::new(1.0, 2.0);
        let c = zdiv(a, b);
        assert!((c.re - 2.2).abs() < 1e-5);
        assert!((c.im - (-0.4)).abs() < 1e-5);
    }

    // ── sinpi tests ──

    #[test]
    fn sinpi_integers_are_zero() {
        for n in -5..=5 {
            let x = n as f64;
            assert_eq!(sinpi(x), 0.0, "sinpi({x}) should be exactly 0");
        }
    }

    #[test]
    fn sinpi_half_integers() {
        // sinpi(0.5) = 1, sinpi(1.5) = -1, sinpi(2.5) = 1, ...
        assert_eq!(sinpi(0.5_f64), 1.0);
        assert_eq!(sinpi(1.5_f64), -1.0);
        assert_eq!(sinpi(2.5_f64), 1.0);
        assert_eq!(sinpi(-0.5_f64), -1.0);
        assert_eq!(sinpi(-1.5_f64), 1.0);
    }

    #[test]
    fn sinpi_quarter() {
        let val = sinpi(0.25_f64);
        let expected = core::f64::consts::FRAC_1_SQRT_2;
        assert!((val - expected).abs() < 1e-15);
    }

    #[test]
    fn sinpi_general_values() {
        // sinpi(1/6) = sin(π/6) = 0.5
        let val = sinpi(1.0_f64 / 6.0);
        assert!((val - 0.5).abs() < 1e-15);

        // sinpi(1/3) = sin(π/3) = sqrt(3)/2
        let val = sinpi(1.0_f64 / 3.0);
        assert!((val - 3.0_f64.sqrt() / 2.0).abs() < 1e-15);
    }

    #[test]
    fn sinpi_large_argument() {
        // Large integer: sinpi(1e15) = 0
        assert_eq!(sinpi(1e15_f64), 0.0);
        // Large half-integer: sinpi(1e15 + 0.5) = ±1
        assert!(sinpi(1e15_f64 + 0.5).abs() == 1.0);
    }

    #[test]
    fn sinpi_f32() {
        assert_eq!(sinpi(0.0_f32), 0.0);
        assert_eq!(sinpi(0.5_f32), 1.0);
        assert_eq!(sinpi(1.0_f32), 0.0);
        assert_eq!(sinpi(1.5_f32), -1.0);
    }

    // ── cospi tests ──

    #[test]
    fn cospi_integers() {
        // cospi(0) = 1, cospi(1) = -1, cospi(2) = 1, ...
        assert_eq!(cospi(0.0_f64), 1.0);
        assert_eq!(cospi(1.0_f64), -1.0);
        assert_eq!(cospi(2.0_f64), 1.0);
        assert_eq!(cospi(-1.0_f64), -1.0);
        assert_eq!(cospi(-2.0_f64), 1.0);
    }

    #[test]
    fn cospi_half_integers_are_zero() {
        for n in -5..=5 {
            let x = n as f64 + 0.5;
            assert_eq!(cospi(x), 0.0, "cospi({x}) should be exactly 0");
        }
    }

    #[test]
    fn cospi_quarter() {
        let val = cospi(0.25_f64);
        let expected = core::f64::consts::FRAC_1_SQRT_2;
        assert!((val - expected).abs() < 1e-15);
    }

    #[test]
    fn cospi_general_values() {
        // cospi(1/3) = cos(π/3) = 0.5
        let val = cospi(1.0_f64 / 3.0);
        assert!((val - 0.5).abs() < 1e-15);

        // cospi(1/6) = cos(π/6) = sqrt(3)/2
        let val = cospi(1.0_f64 / 6.0);
        assert!((val - 3.0_f64.sqrt() / 2.0).abs() < 1e-15);
    }

    #[test]
    fn cospi_large_argument() {
        // Large even integer: cospi(1e15) = ±1 (1e15 is even)
        assert!(cospi(1e15_f64).abs() == 1.0);
        // Large half-integer: cospi(1e15 + 0.5) = 0
        assert_eq!(cospi(1e15_f64 + 0.5), 0.0);
    }

    #[test]
    fn cospi_f32() {
        assert_eq!(cospi(0.0_f32), 1.0);
        assert_eq!(cospi(0.5_f32), 0.0);
        assert_eq!(cospi(1.0_f32), -1.0);
        assert_eq!(cospi(1.5_f32), 0.0);
    }

    /// Next to its zeros cospi keeps full relative accuracy, and sinpi next
    /// to its zeros: cospi(k + 0.5 ± d) = ∓(−1)^k sin(πd) and
    /// sinpi(k ± d) = ±(−1)^k sin(πd), for d an exact distance.
    #[test]
    fn cospi_sinpi_relative_accuracy_near_zeros() {
        let rel = |got: f64, expected: f64| ((got - expected) / expected).abs();
        for d in [1e-12, 1e-8, 1e-4, 0.1] {
            for k in [0.0f64, 1.0, 2.0, 7.0, -1.0, -4.0] {
                let sign = if (k as i64).rem_euclid(2) == 0 {
                    1.0
                } else {
                    -1.0
                };
                for s in [1.0, -1.0] {
                    // Distances actually represented, so the references are exact
                    let x = k + 0.5 + s * d;
                    let dx = (x - (k + 0.5)).abs();
                    let expected = -s * sign * (core::f64::consts::PI * dx).sin();
                    let err = rel(cospi(x), expected);
                    assert!(err <= 2.0 * f64::EPSILON, "cospi({x:e}): rel {err:e}");
                    let y = k + s * d;
                    let dy = (y - k).abs();
                    let expected = s * sign * (core::f64::consts::PI * dy).sin();
                    let err = rel(sinpi(y), expected);
                    assert!(err <= 2.0 * f64::EPSILON, "sinpi({y:e}): rel {err:e}");
                }
            }
        }
    }
}
