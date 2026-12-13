//! K Bessel function upper interface.
//!
//! Translation of Fortran ZBESK from TOMS 644 (zbsubs.f lines 894-1176).
//! Dispatches to `zbknu` (right half-plane), `zacon` (left half-plane),
//! and `zbunk` (large order uniform asymptotics).

use num_complex::Complex;

use crate::algo::acon::zacon;
use crate::algo::bknu::zbknu;
use crate::algo::bunk::zbunk;
use crate::algo::uoik::zuoik;
use crate::machine::BesselFloat;
use crate::types::{Accuracy, Error, IkFlag, Scaling};
use crate::utils::{check_args, range_accuracy, range_limit, zabs};

/// Compute K_{ν+j}(z) for j = 0, 1, ..., n-1 into the provided slice.
///
/// This is the main entry point for K Bessel function computation,
/// equivalent to Fortran ZBESK in TOMS 644.
///
/// # Parameters
/// - `z`: complex argument (z ≠ 0)
/// - `fnu`: starting order ν ≥ 0
/// - `scaling`: `Unscaled` = K_ν(z), `Exponential` = e^z · K_ν(z)
/// - `y`: output slice of length n ≥ 1; results are written here
///
/// # Returns
/// `(nz, status)` where `nz` is the underflow count and `status`
/// indicates precision quality.
///
/// # Errors
/// - `InvalidInput`: non-finite z or ν, z = 0, ν < 0, or n < 1
/// - `Overflow`: |z| too small or result magnitude overflow
/// - `TotalPrecisionLoss`: complete loss of significance
/// - `ConvergenceFailure`: algorithm did not converge
#[inline]
pub(crate) fn zbesk<T: BesselFloat>(
    z: Complex<T>,
    fnu: T,
    scaling: Scaling,
    y: &mut [Complex<T>],
) -> Result<(usize, Accuracy), Error> {
    let n = y.len();
    let zero = T::zero();
    let czero = Complex::new(zero, zero);

    // ── Input validation (Fortran IERR=1) ──
    check_args(z, fnu, n)?;
    if z == czero {
        return Err(Error::InvalidInput);
    }

    // ── Machine constants ──
    let tol = T::tol();
    let elim = T::elim();
    let alim = T::alim();
    let fnul = T::fnul();

    let az = zabs(z);
    let fn_val = fnu + T::from_f64(n as f64 - 1.0); // FN = FNU + N - 1

    // ── Range check: total (IERR=4) or partial (IERR=3) precision loss ──
    let status = range_accuracy(az.max(fn_val), range_limit())?;

    // ── Underflow limit: |z| too small ──
    let ufl = T::MACH_TINY * T::from_f64(1.0e3);
    if az < ufl {
        return Err(Error::Overflow);
    }

    // ── Dispatch based on FNU and z ──
    let mut nn = n;
    let mut nz: usize = 0;

    // Fortran tests FNU (the lowest order), not FN: ZBUNK starts its
    // uniform expansion at FNU, which is only accurate for FNU > FNUL.
    if fnu > fnul {
        // ── Large order path: uniform asymptotics (ZBUNK) ──
        // Fortran ZBESK label 80-90 (zbsubs.f lines 1149-1159)
        let mr = if z.re >= zero {
            0i32
        } else if z.im < zero {
            -1i32
        } else {
            1i32
        };
        let nw = zbunk(z, fnu, scaling, mr, &mut y[..nn], tol, elim, alim);
        if nw < 0 {
            return if nw == -1 {
                Err(Error::Overflow)
            } else {
                Err(Error::ConvergenceFailure)
            };
        }
        nz += nw as usize;
        return Ok((nz, status));
    }

    // ── Small-to-moderate order path ──
    // Fortran: check for overflow when FN > 1 and |z| is tiny
    let rl = T::rl();

    if fn_val > T::one() {
        if fn_val > T::from_f64(2.0) {
            // FN > 2: ZUOIK overflow/underflow pre-check (Fortran lines 89-95)
            // zuoik zeros the buffer; y[..nn] will be overwritten by actual computation later.
            let nuf = zuoik(z, fnu, scaling, IkFlag::K, &mut y[..nn], tol, elim, alim);
            if nuf < 0 {
                return Err(Error::Overflow);
            }
            nz += nuf as usize;
            nn -= nuf as usize;
            if nn == 0 {
                // Fortran label 100: ZUOIK tests K at -z for Re(z) < 0; K(-z)
                // underflowing means I(-z), and so the continuation, overflows
                // (IERR=2)
                if z.re < zero {
                    return Err(Error::Overflow);
                }
                // All members underflowed; y is already zeroed by zuoik.
                return Ok((nz, status));
            }
        } else if az <= tol {
            // 1 < FN <= 2: check for overflow, -FN * ln(0.5 * |z|) > ELIM
            let half = T::from_f64(0.5);
            let aln = -(fn_val * (half * az).ln());
            if aln > elim {
                return Err(Error::Overflow);
            }
        }
    }

    // ── Main computation dispatch ──
    if z.re >= zero {
        // Right half-plane: direct ZBKNU
        let nw = zbknu(z, fnu, scaling, &mut y[..nn], tol, elim, alim)?;
        nz += nw;
    } else {
        // Left half-plane: analytic continuation (ZACON).
        // Fortran label 70: any underflow reported by ZUOIK means overflow here.
        if nz != 0 {
            return Err(Error::Overflow);
        }
        let mr = if z.im < T::zero() { -1i32 } else { 1i32 };
        let nw = zacon(z, fnu, scaling, mr, &mut y[..nn], rl, fnul, tol, elim, alim)?;
        nz += nw;
    }

    Ok((nz, status))
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_complex::Complex64;

    #[test]
    fn besk_z_zero_returns_error() {
        let z = Complex64::new(0.0, 0.0);
        let mut buf = [Complex64::new(0.0, 0.0)];
        assert!(matches!(
            zbesk(z, 0.0, Scaling::Unscaled, &mut buf),
            Err(Error::InvalidInput)
        ));
    }

    #[test]
    fn besk_negative_order_returns_error() {
        let z = Complex64::new(1.0, 0.0);
        let mut buf = [Complex64::new(0.0, 0.0)];
        assert!(matches!(
            zbesk(z, -1.0, Scaling::Unscaled, &mut buf),
            Err(Error::InvalidInput)
        ));
    }

    #[test]
    fn besk_n_zero_returns_error() {
        let z = Complex64::new(1.0, 0.0);
        let mut buf: [Complex64; 0] = [];
        assert!(matches!(
            zbesk(z, 0.0, Scaling::Unscaled, &mut buf),
            Err(Error::InvalidInput)
        ));
    }

    #[test]
    fn besk_non_finite_inputs_return_invalid_input() {
        let nan = f64::NAN;
        let inf = f64::INFINITY;
        let mut buf = [Complex64::new(0.0, 0.0)];
        for z in [
            Complex64::new(nan, 0.0),
            Complex64::new(0.0, nan),
            Complex64::new(nan, nan),
            Complex64::new(inf, 0.0),
        ] {
            assert!(matches!(
                zbesk(z, 1.0, Scaling::Unscaled, &mut buf),
                Err(Error::InvalidInput)
            ));
        }
        let z = Complex64::new(1.0, 1.0);
        for fnu in [nan, inf] {
            assert!(matches!(
                zbesk(z, fnu, Scaling::Unscaled, &mut buf),
                Err(Error::InvalidInput)
            ));
        }
    }
}
