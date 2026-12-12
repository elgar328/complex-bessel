//! Sequences into caller-provided buffers with the `_seq_into` functions.
//!
//! They never allocate, so they also work without the `std` feature
//! (`default-features = false`); this example uses `std` only to print.

use complex_bessel::*;
use num_complex::Complex;

fn main() {
    let z = Complex::new(1.0_f64, 2.0);

    // -- J_0(z), J_1(z), …, J_4(z) into an array on the stack --
    println!("=== J_0..J_4 into a stack array ===");
    let mut j = [Complex::new(0.0, 0.0); 5];
    let info = besselj_seq_into(0.0, z, Scaling::Unscaled, &mut j).unwrap();
    for (k, v) in j.iter().enumerate() {
        println!("  J_{k}({z}) = {v}");
    }
    // Number of values that underflowed to zero, and the accuracy status
    println!("  underflow_count: {}", info.underflow_count);
    println!("  status: {:?}", info.status);

    // -- The slice length sets n: use part of a larger buffer --
    println!("\n=== Y_0.5..Y_3.5 in the first 4 elements of a 64-element buffer ===");
    let mut buf = [Complex::new(0.0, 0.0); 64];
    let n = 4;
    bessely_seq_into(0.5, z, Scaling::Unscaled, &mut buf[..n]).unwrap();
    for (k, v) in buf[..n].iter().enumerate() {
        println!("  Y_{}({z}) = {v}", 0.5 + k as f64);
    }

    // -- Reuse one buffer for many z: no allocation inside the loop --
    // K decays like exp(-x); the scaled exp(z)·K shrinks only like 1/sqrt(x),
    // so it stays representable where K itself underflows (x > ~700).
    println!("\n=== exp(z)·K_0..K_2 for several z, one buffer ===");
    let mut k = [Complex::new(0.0, 0.0); 3];
    for x in [1.0, 10.0, 100.0] {
        let zx = Complex::new(x, 0.0);
        besselk_seq_into(0.0, zx, Scaling::Exponential, &mut k).unwrap();
        println!("  x = {x:>5}: {:.6} {:.6} {:.6}", k[0].re, k[1].re, k[2].re);
    }
}
