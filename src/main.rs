use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Zero};
use std::env;

/// Integer square root (floor) via Newton's method.
fn isqrt(n: &BigInt) -> BigInt {
    assert!(*n >= BigInt::zero());
    if *n <= BigInt::one() { return n.clone(); }
    let mut x0 = n.clone() >> (n.bits() / 2); // rough guess ~ sqrt
    let two = BigInt::from(2u32);
    loop {
        let x1 = (&x0 + (n / &x0)) / &two;
        if x1 >= x0 { return x0; }
        x0 = x1;
    }
}

/// Compute ceil(n / 14.181647...) + 2 (small safety).
fn chud_terms_for_digits(d: usize) -> usize {
    let per_term = 14.181_647_462_725_477_f64;
    ( (d as f64) / per_term ).ceil() as usize + 2
}

/// Returns pi as a rational number multiplied by 10^n (rounded to nearest),
/// i.e. integer corresponding to floor(pi*10^n + 0.5).
#[no_mangle]
#[inline(never)]
pub fn pi_times_10n_rounded(n: usize) -> num_bigint::BigInt {
    // Series constants
    let a = BigInt::from(13_591_409u64);
    let b = BigInt::from(545_140_134u64);
    let c = BigInt::from(640_320u64);

    // Number of terms
    let terms = chud_terms_for_digits(n + 10); // extra guard

    // S = sum_{k=0}^{terms-1} (-1)^k * Ck * (a + b*k) / c^(3k)
    // with C0=1 and
    // C_{k+1} = Ck * prod(6k+1..6k+6) / ( prod(3k+1..3k+3) * (k+1)^3 )
    let mut s = BigRational::zero();

    let mut ck = BigRational::one();
    let mut pow_c3 = BigInt::one(); // c^(3k)
    let c3 = &c * &c * &c;

    for k in 0..terms {
        // term_k = Ck * (a + b*k) / c^(3k)
        let ak = &a + &b * BigInt::from(k as u64);
        let term = &ck * BigRational::new(ak, pow_c3.clone());
        if k % 2 == 0 { s += &term; } else { s -= &term; }

        // prepare next Ck and pow_c3
        let k_u = k as u64;
        // numerator: (6k+1)...(6k+6)
        let sixk = 6 * k_u;
        let num = (sixk + 1)..=(sixk + 6);
        let mut num_big = BigInt::one();
        for v in num { num_big *= BigInt::from(v); }
        // denominator: (3k+1)(3k+2)(3k+3)*(k+1)^3
        let three_k = 3 * k_u;
        let den_list = [
            three_k + 1, three_k + 2, three_k + 3,
            k_u + 1, k_u + 1, k_u + 1,
        ];
        let mut den_big = BigInt::one();
        for v in den_list { den_big *= BigInt::from(v); }
        ck *= BigRational::new(num_big, den_big);

        pow_c3 *= &c3;
    }

    // pi = 426880 * sqrt(10005) / s
    // compute sqrt(10005) as fixed-point with D extra digits
    let d_guard = 10usize;
    let d_total = n + d_guard;
    let ten = BigInt::from(10u32);
    let scale = ten.pow(d_total as u32);

    let n_under_sqrt = BigInt::from(10_005u32) * &scale * &scale;
    let sqrt_scaled = isqrt(&n_under_sqrt); // ~ floor(sqrt(10005)*scale)

    // rational: (426880 * sqrt_scaled / scale) / s
    let const_426880 = BigInt::from(426_880u32);
    let num = const_426880 * sqrt_scaled;    // numerator (scaled)
    let den = scale;                         // denominator (scale)

    // R = (num/den) / s = (num/den) * (s.den / s.num)
    let s_num = s.numer().clone();
    let s_den = s.denom().clone();

    // pi as rational = (num * s_den) / (den * s_num)
    let rat_num = num * s_den;
    let rat_den = den * s_num;

    // We want round(pi * 10^n) = round( (rat_num/rat_den) * 10^n )
    let scale_out = ten.pow(n as u32);
    let scaled_num = rat_num * scale_out;

    // Round to nearest: (x + d/2) / d for positive numbers (pi>0)
    let half_den = &rat_den >> 1; // floor(den/2)
    let rounded = (scaled_num + &half_den + (&rat_den & BigInt::one())) / &rat_den;
    // The + (den&1) trick adjusts for halves to round-ties-up; you can omit if not needed.

    rounded
}

fn format_with_decimal(x: &BigInt, n: usize) -> String {
    if n == 0 { return x.to_string(); }
    let s = x.to_string();
    if s.len() <= n {
        let pad = "0".repeat(n + 1 - s.len());
        let merged = format!("{pad}{s}");
        let split = merged.len() - n;
        return format!("{}.{}", &merged[..split], &merged[split..]);
    }
    let split = s.len() - n;
    format!("{}.{}", &s[..split], &s[split..])
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() != 2 {
        eprintln!("Usage: {} <n_decimales>", args[0]);
        std::process::exit(1);
    }
    let n: usize = args[1].parse().expect("n doit être un entier ≥ 0");

    let rounded = pi_times_10n_rounded(n);
    let out = format_with_decimal(&rounded, n);
    println!("{out}");
}

