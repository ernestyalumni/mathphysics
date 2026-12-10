// Exact finite traces. Natural numbers are little-endian base 2^32.
// Eigenvalues are scaled by common area powers, which cancel from ratios and costs.
use std::cmp::Ordering;
use std::ops::{Add, Mul, Sub};

#[derive(Clone, Debug, Eq, PartialEq)]
struct Nat(Vec<u32>);

impl Nat {
    fn small(n: u32) -> Self {
        if n == 0 {
            Self(vec![])
        } else {
            Self(vec![n])
        }
    }

    fn normalized(mut limbs: Vec<u32>) -> Self {
        while limbs.last() == Some(&0) {
            limbs.pop();
        }
        Self(limbs)
    }

    fn pow(&self, mut exponent: u32) -> Self {
        let mut product = Self::small(1);
        let mut base = self.clone();
        while exponent > 0 {
            if exponent % 2 == 1 {
                product = &product * &base;
            }
            exponent /= 2;
            if exponent > 0 {
                base = &base * &base;
            }
        }
        product
    }
}

impl Ord for Nat {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0
            .len()
            .cmp(&other.0.len())
            .then_with(|| self.0.iter().rev().cmp(other.0.iter().rev()))
    }
}
impl PartialOrd for Nat {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Add for &Nat {
    type Output = Nat;
    fn add(self, other: Self) -> Nat {
        let mut out = Vec::new();
        let mut carry = 0u64;
        for i in 0..self.0.len().max(other.0.len()) {
            let sum = carry
                + u64::from(*self.0.get(i).unwrap_or(&0))
                + u64::from(*other.0.get(i).unwrap_or(&0));
            out.push(sum as u32);
            carry = sum >> 32;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        Nat(out)
    }
}
impl Sub for &Nat {
    type Output = Nat;
    fn sub(self, other: Self) -> Nat {
        assert!(self >= other);
        let mut out = Vec::new();
        let mut borrow = 0i64;
        for (i, &word) in self.0.iter().enumerate() {
            let d = i64::from(word) - i64::from(*other.0.get(i).unwrap_or(&0)) - borrow;
            out.push(d as u32);
            borrow = i64::from(d < 0);
        }
        assert_eq!(borrow, 0);
        Nat::normalized(out)
    }
}
impl Mul for &Nat {
    type Output = Nat;
    fn mul(self, other: Self) -> Nat {
        let mut out = vec![0; self.0.len() + other.0.len()];
        for (i, &a) in self.0.iter().enumerate() {
            let mut carry = 0u64;
            for (j, &b) in other.0.iter().enumerate() {
                // At most (2^32-1)^2 + 2(2^32-1) = 2^64-1.
                let sum = u64::from(a) * u64::from(b) + u64::from(out[i + j]) + carry;
                out[i + j] = sum as u32;
                carry = sum >> 32;
            }
            out[i + other.0.len()] = carry as u32;
        }
        Nat::normalized(out)
    }
}

fn p(base: u32, exp: u32) -> Nat {
    Nat::small(base).pow(exp)
}
type Sectors = fn(u32, u32) -> (Nat, Nat);

fn z2(x: u32, y: u32) -> (Nat, Nat) {
    (p(8, x * y), p(5, x * y))
}

fn three_lines(x: u32, y: u32) -> (Nat, Nat) {
    let area = x * y;
    let mut sums = [Nat::small(0), Nat::small(0)];
    for state in 0u32..8 {
        let count = state.count_ones();
        let rotated = ((state << 1) | (state >> 2)) & 7;
        let neighbors = (state & rotated).count_ones();
        let parity = (count % 2) as usize;
        sums[parity] = &sums[parity] + &p(2, (6 - count - neighbors) * area);
    }
    let [even, odd] = sums;
    (even, odd)
}

fn spectral_mixture(x: u32, y: u32) -> (Nat, Nat) {
    let a = x * y;
    (
        &(&p(10, a) + &p(4, a)) + &p(2, a),
        &p(5, a) + &(&Nat::small(2) * &p(3, a)),
    )
}

fn slice_multiplicities(x: u32, y: u32) -> (Nat, Nat) {
    let a = x * y;
    (
        &p(2, 3 * a) + &p(2, a + x + y),
        &p(2, 2 * a) + &p(2, 2 * x + 2 * y),
    )
}

fn check_plane(name: &str, model: Sectors, rank_one: bool) {
    let two = Nat::small(2);
    let mut checks = 0;
    let mut equalities = 0;
    for n in [2, 3] {
        let d = 2 * n * n;
        let (vac, flux) = model(n, 2 * n);
        let (vv, ff) = model(2 * n, 2 * n);
        let den = &vv + &ff;
        let total_sq = (&vac + &flux).pow(2);
        let num = &total_sq - &den; // eta = exp(kappa)-1 = num/den.
        assert!(num > Nat::small(0) && &num * &Nat::small(19) < den);
        assert!(flux < vac && &vac.pow(2) * &den <= &vv * &total_sq);
        assert!(&(&two * &flux) * &den.pow(3) <= &(&vac * &num) * &(&den.pow(2) + &num.pow(2)));
        if rank_one {
            // The smaller root of eta*(1+r^2)=2r is exactly the seed ratio.
            assert_eq!(
                &num * &(&vac.pow(2) + &flux.pow(2)),
                &(&two * &den) * &(&vac * &flux)
            );
        }
        let pairs = [
            (n, 2 * n),
            (n, 2 * n + 1),
            (n + 1, 2 * n),
            (n + 1, 2 * n + 1),
            (2 * n - 1, 2 * n + 1),
            (2 * n, 2 * n),
            (2 * n + 1, 2 * n + 3),
            (3 * n + 1, 4 * n - 1),
            (n, 7 * n + 1),
            (5 * n + 1, 2 * n),
        ];
        for (x, y) in pairs {
            let (v, f) = model(x, y);
            assert_eq!((v.clone(), f.clone()), model(y, x));
            let a = x * y;
            let (left, right) = if rank_one {
                (&f.pow(d) * &vac.pow(a), &v.pow(d) * &flux.pow(a))
            } else {
                // eta/2 < r_*. Proving rho^d <= (eta/2)^a suffices.
                (&f.pow(d) * &(&two * &den).pow(a), &v.pow(d) * &num.pow(a))
            };
            if rank_one {
                assert_eq!(left, right);
                equalities += 1;
            } else {
                assert!(left < right, "{} n={} ({},{})", name, n, x, y);
            }
            checks += 1;
        }
    }
    println!(
        "{name}: {checks} oriented boxes, {checks} exchange checks, {equalities} sharp equalities"
    );
}

fn surface(x: [u32; 4]) -> Nat {
    let mut z = p(2, x.iter().product());
    for (i, a) in x.iter().enumerate() {
        for b in &x[i + 1..] {
            z = &z + &(&Nat::small(2) * &p(3, a * b));
        }
    }
    z
}

fn slices(x: [u32; 4]) -> Nat {
    let volume: u32 = x.iter().product();
    x.iter()
        .fold(Nat::small(0), |sum, side| &sum + &p(2, volume / side))
}

fn cost_ratio(z: fn([u32; 4]) -> Nat, mut x: [u32; 4]) -> (Nat, Nat) {
    let numerator = z(x).pow(2);
    x[0] *= 2;
    (numerator, z(x))
}

fn main() {
    check_plane("two-dimensional Z2", z2, true);
    check_plane("three interacting lines", three_lines, false);
    check_plane("unequal sector spectra", spectral_mixture, false);
    check_plane("slice multiplicities", slice_multiplicities, false);
    let (u, v) = cost_ratio(surface, [2, 4, 2, 4]);
    let (s, t) = cost_ratio(surface, [2, 4, 3, 4]);
    assert!(s > t && &u * &t > &s * &v);
    println!("integer surface (R=2,D=3): strict transverse decrease");
    for (n, d) in [(2, 4), (4, 8)] {
        let (u, v) = cost_ratio(slices, [n, 2 * n, 2, d]);
        let (s, t) = cost_ratio(slices, [n, 2 * n, 3, d]);
        assert!(&s.pow(2) * &v.pow(3) > &t.pow(2) * &u.pow(3));
        if n == 4 {
            assert!(&(&u - &v) * &p(2, 126) < v);
        }
        println!("slice sum n={n}, d={d}: 2*p(3) > 3*p(2)");
    }
    // Fractional-weight witness, n=2: exact seed tests.
    let (a, b) = (5638923u128, 5593856u128); // exp(kappa)
    assert_eq!(a * 4096u128.pow(2) * 65553, b * 4113u128.pow(2) * 65536);
    let y = a - b;
    assert!(0 < y && 19 * y < b);
    assert!(257u128.pow(2) * b <= 65537 * a); // h <= kappa
    assert!(2 * b.pow(3) < 4112 * y * (b.pow(2) + y.pow(2))); // floor
    println!("fractional constant: both seed comparisons hold, U(5,11) < 13 log 2");
}
