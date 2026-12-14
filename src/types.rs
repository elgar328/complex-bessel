//! Core types for Bessel and Airy function computation.

#[cfg(feature = "std")]
use alloc::vec::Vec;
use core::fmt;

use num_complex::Complex;

/// Status of the computation result.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Accuracy {
    /// No significant precision loss detected during computation.
    Normal,
    /// Result computed but may have lost more than half of significant digits.
    ///
    /// Triggered when:
    /// - Bessel functions: the larger of |z| and the largest |order| exceeds
    ///   ~32768 (f64) or ~2048 (f32)
    /// - Airy functions: |z| exceeds ~1024 (f64) or ~161 (f32)
    Reduced,
}

/// Result of an Airy function computation, returned by `_raw` functions
/// (e.g., [`airy_raw`](crate::airy_raw)).
///
/// Simplified convenience functions (`airy`, `biry`, …) do not expose
/// this type; they return only the computed value and discard the status.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct AiryResult<T> {
    /// Computed function value.
    pub value: Complex<T>,
    /// Accuracy of the computation result.
    ///
    /// See [`Accuracy`] for possible values and their meaning.
    pub status: Accuracy,
}

/// Result of a sequence computation into a caller-provided slice, returned by
/// `_seq_into` functions (e.g., [`besselk_seq_into`](crate::besselk_seq_into)).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub struct SeqInfo {
    /// Number of components set to zero due to underflow.
    pub underflow_count: usize,
    /// Accuracy of the computation result.
    ///
    /// See [`Accuracy`] for possible values and their meaning.
    pub status: Accuracy,
}

/// Result of a sequence computation, returned by `_seq` functions
/// (e.g., [`besselk_seq`](crate::besselk_seq)).
///
/// Single-value convenience functions (`besselj`, `besselk`, …) do not expose
/// this type; they return only the computed value and discard the status.
///
/// Requires the `std` feature (enabled by default).
#[cfg(feature = "std")]
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct BesselResult<T> {
    /// Computed function values for orders ν, ν+1, ..., ν+n-1.
    pub values: Vec<Complex<T>>,
    /// Number of components set to zero due to underflow.
    pub underflow_count: usize,
    /// Accuracy of the computation result.
    ///
    /// See [`Accuracy`] for possible values and their meaning.
    pub status: Accuracy,
}

/// Scaling option for Bessel and Airy function computation.
///
/// When [`Exponential`](Scaling::Exponential) is selected, the result is
/// multiplied by an exponential factor to prevent overflow or underflow.
/// The factor depends on the function type:
/// - J, Y: exp(−|Im(z)|)
/// - I: exp(−|Re(z)|)
/// - K: exp(z)
/// - H<sup>(1)</sup>: exp(−iz)
/// - H<sup>(2)</sup>: exp(iz)
/// - Ai, Ai′: exp(ζ)
/// - Bi, Bi′: exp(−|Re(ζ)|)
///
/// where ζ = (2/3) · z · √z.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Scaling {
    /// No scaling applied.
    Unscaled,
    /// Exponential scaling to prevent overflow/underflow.
    Exponential,
}

/// Kind of Hankel function.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum HankelKind {
    /// H^(1), Hankel function of the first kind.
    First,
    /// H^(2), Hankel function of the second kind.
    Second,
}

/// Selects I or K function path in uniform asymptotic expansion.
///
/// Controls the prefactor (1/sqrt(2π) vs sqrt(π/2)) and whether the
/// asymptotic sum uses straight or alternating signs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum IkFlag {
    /// I function (Fortran ikflg=1): straight sum, sqrt(1/2π) prefactor.
    I,
    /// K function (Fortran ikflg=2): alternating sum, sqrt(π/2) prefactor.
    K,
}

/// Controls whether the full asymptotic sum is computed or only phi/zeta.
///
/// When only the leading-order overflow/underflow test is needed (e.g. in
/// ZUOIK), the expensive sum computation can be skipped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum SumOption {
    /// Compute all parameters including the asymptotic sum (Fortran ipmtr=0).
    Full,
    /// Compute phi/zeta only, skip the sum (Fortran ipmtr=1, for overflow pre-check).
    SkipSum,
}

/// Selects Airy function value or its derivative.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum AiryDerivative {
    /// Ai(z) or Bi(z).
    Value,
    /// Ai'(z) or Bi'(z).
    Derivative,
}

/// Unrecoverable error during Bessel or Airy function computation.
///
/// Returned as the `Err` variant of all public functions. For computations
/// that succeed but with reduced accuracy, see [`Accuracy`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Error {
    /// Invalid input: non-finite z or ν; z = 0 for K and H, for Y unless
    /// every order is a negative half-integer, and for J and I if any order is
    /// a negative non-integer; n = 0 or an empty `out` in sequence functions.
    InvalidInput,
    /// Overflow: |z| or the largest |order| too large, or |z| too small.
    ///
    /// Below |z| ≈ 2·10⁻³⁰⁵ (f64) or 10⁻³⁵ (f32), K and H, Y unless every order
    /// is a negative half-integer, and J and I if any order is a negative
    /// non-integer return `Overflow` even where the value itself is finite
    /// (Amos's limit for K).
    Overflow,
    /// |z| or the largest |order| too large for meaningful computation.
    TotalPrecisionLoss,
    /// Algorithm did not meet termination criteria.
    ConvergenceFailure,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::InvalidInput => {
                write!(
                    f,
                    "invalid input: non-finite argument, z = 0 where the function is infinite, or empty sequence"
                )
            }
            Error::Overflow => {
                write!(f, "overflow: result magnitude exceeds representable range")
            }
            Error::TotalPrecisionLoss => {
                write!(f, "total precision loss: no significant digits remain")
            }
            Error::ConvergenceFailure => {
                write!(
                    f,
                    "convergence failure: algorithm did not meet termination criteria"
                )
            }
        }
    }
}

impl core::error::Error for Error {}

/// Doctests for `#[non_exhaustive]` on the public result and error types.
///
/// Matching `Error` or `Accuracy` needs a wildcard arm:
///
/// ```compile_fail,E0004
/// use complex_bessel::Error;
/// fn code(e: Error) -> u8 {
///     match e {
///         Error::InvalidInput => 1,
///         Error::Overflow => 2,
///         Error::TotalPrecisionLoss => 3,
///         Error::ConvergenceFailure => 4,
///     }
/// }
/// ```
///
/// ```compile_fail,E0004
/// use complex_bessel::Accuracy;
/// fn code(a: Accuracy) -> u8 {
///     match a {
///         Accuracy::Normal => 0,
///         Accuracy::Reduced => 1,
///     }
/// }
/// ```
///
/// Control:
///
/// ```
/// # #![allow(unreachable_patterns)]
/// use complex_bessel::{Accuracy, Error};
/// fn code(e: Error, a: Accuracy) -> u8 {
///     let e = match e {
///         Error::InvalidInput => 1,
///         Error::Overflow => 2,
///         Error::TotalPrecisionLoss => 3,
///         Error::ConvergenceFailure => 4,
///         _ => 5,
///     };
///     let a = match a {
///         Accuracy::Normal => 0,
///         Accuracy::Reduced => 1,
///         _ => 2,
///     };
///     e + a
/// }
/// assert_eq!(code(Error::Overflow, Accuracy::Reduced), 3);
/// ```
///
/// The result structs can be neither built by a literal nor destructured
/// without `..`:
///
/// ```compile_fail,E0639
/// use complex_bessel::{Accuracy, SeqInfo};
/// let _ = SeqInfo { underflow_count: 0, status: Accuracy::Normal };
/// ```
///
/// ```compile_fail,E0638
/// use complex_bessel::SeqInfo;
/// fn parts(info: SeqInfo) -> usize {
///     let SeqInfo { underflow_count, status: _ } = info;
///     underflow_count
/// }
/// ```
///
/// ```compile_fail,E0638
/// use complex_bessel::AiryResult;
/// fn parts(r: AiryResult<f64>) -> f64 {
///     let AiryResult { value, status: _ } = r;
///     value.re
/// }
/// ```
///
/// Control:
///
/// ```
/// use complex_bessel::{AiryResult, Complex, Scaling, SeqInfo, airy_raw, besselk_seq_into};
/// let z = Complex::new(1.0_f64, 0.5);
/// let mut out = [Complex::new(0.0, 0.0); 3];
/// let SeqInfo { underflow_count, .. } = besselk_seq_into(0.0, z, Scaling::Unscaled, &mut out)
///     .unwrap();
/// let AiryResult { value, .. } = airy_raw(z, Scaling::Unscaled).unwrap();
/// assert_eq!(underflow_count, 0);
/// assert!(value.re.is_finite());
/// ```
#[cfg(doctest)]
pub struct NonExhaustiveDoctests;

/// Doctests for `#[non_exhaustive]` on `BesselResult` (std only, so the
/// compile_fail case cannot pass for lack of the type).
///
/// ```compile_fail,E0638
/// use complex_bessel::BesselResult;
/// fn parts(r: BesselResult<f64>) -> usize {
///     let BesselResult { values, underflow_count: _, status: _ } = r;
///     values.len()
/// }
/// ```
///
/// Control:
///
/// ```
/// use complex_bessel::{BesselResult, Complex, Scaling, besselk_seq};
/// let BesselResult { values, .. } =
///     besselk_seq(0.0, Complex::new(1.0_f64, 0.5), Scaling::Unscaled, 3).unwrap();
/// assert_eq!(values.len(), 3);
/// ```
#[cfg(all(doctest, feature = "std"))]
pub struct NonExhaustiveStdDoctests;

#[cfg(test)]
mod tests {
    use super::*;
    use core::fmt::Write;

    /// Fixed-size text buffer, so the test also runs without an allocator.
    struct Buf {
        bytes: [u8; 128],
        len: usize,
    }

    impl Buf {
        fn text(&self) -> &str {
            core::str::from_utf8(&self.bytes[..self.len]).unwrap()
        }
    }

    impl Write for Buf {
        fn write_str(&mut self, s: &str) -> fmt::Result {
            let end = self.len + s.len();
            let dst = self.bytes.get_mut(self.len..end).ok_or(fmt::Error)?;
            dst.copy_from_slice(s.as_bytes());
            self.len = end;
            Ok(())
        }
    }

    /// Position in `ALL`. A new variant fails to compile here, as a reminder
    /// to add it to `ALL` too; nothing checks that `ALL` was extended.
    fn index(e: Error) -> usize {
        match e {
            Error::InvalidInput => 0,
            Error::Overflow => 1,
            Error::TotalPrecisionLoss => 2,
            Error::ConvergenceFailure => 3,
        }
    }

    const ALL: [Error; 4] = [
        Error::InvalidInput,
        Error::Overflow,
        Error::TotalPrecisionLoss,
        Error::ConvergenceFailure,
    ];

    #[test]
    fn error_messages_are_nonempty_and_distinct() {
        let mut bufs: [Buf; ALL.len()] = core::array::from_fn(|_| Buf {
            bytes: [0; 128],
            len: 0,
        });
        for (i, (e, buf)) in ALL.into_iter().zip(&mut bufs).enumerate() {
            assert_eq!(index(e), i);
            write!(buf, "{e}").unwrap();
            assert!(buf.len > 0, "{e:?}: empty message");
            let err: &dyn core::error::Error = &e;
            assert!(err.source().is_none(), "{e:?}");
        }
        for (i, a) in bufs.iter().enumerate() {
            for b in &bufs[i + 1..] {
                assert_ne!(a.text(), b.text());
            }
        }
    }
}
