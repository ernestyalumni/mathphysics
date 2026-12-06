// Exact field derivatives on a four-state periodic transfer model.
// The integer transfer has row sum 32; this scalar cancels in the cost.
type Mat = [[i128; 4]; 4];

fn mul(a: &Mat, b: &Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..4).map(|k| a[i][k] * b[k][j]).sum()))
}

fn trace(a: &Mat) -> i128 {
    (0..4).map(|i| a[i][i]).sum()
}

fn character(s: usize, mask: usize) -> i128 {
    if (s & mask).count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}

fn kernel(b: i128) -> Mat {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let g = i ^ j;
            let numerator = 32 + 8 * character(g, 1) + b * (character(g, 2) + character(g, 3));
            assert!(numerator > 0 && numerator % 4 == 0);
            numerator / 4
        })
    })
}

// For the field weight exp(lambda*A), the single-step derivatives use
// A^2=1. Carry the value and both derivatives around the full periodic circle.
fn inserted_trace(n: u32, b: i128) -> (i128, i128) {
    let k = kernel(b);
    let dk: Mat = std::array::from_fn(|i| std::array::from_fn(|j| character(i, 1) * k[i][j]));
    let mut v: Mat = std::array::from_fn(|i| std::array::from_fn(|j| i128::from(i == j)));
    let mut d = [[0; 4]; 4];
    let mut dd = [[0; 4]; 4];
    for _ in 0..n {
        let vk = mul(&v, &k);
        let vd = mul(&v, &dk);
        let d1 = mul(&d, &k);
        let cross = mul(&d, &dk);
        let d2 = mul(&dd, &k);
        dd =
            std::array::from_fn(|i| std::array::from_fn(|j| d2[i][j] + 2 * cross[i][j] + vk[i][j]));
        d = std::array::from_fn(|i| std::array::from_fn(|j| d1[i][j] + vd[i][j]));
        v = vk;
    }
    assert_eq!(trace(&d), 0);
    (trace(&v), trace(&dd))
}

// Independent diagonal computation, including the k=0 terms of both orientations.
fn spectral_trace(n: u32, b: i128) -> (i128, i128) {
    let z = 32_i128.pow(n) + 8_i128.pow(n) + 2 * b.pow(n);
    let dd = i128::from(n)
        * (0..n)
            .map(|k| {
                32_i128.pow(n - k) * 8_i128.pow(k)
                    + 8_i128.pow(n - k) * 32_i128.pow(k)
                    + 2 * b.pow(n)
            })
            .sum::<i128>();
    (z, dd)
}

fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a.abs()
}

fn main() {
    println!("t  b       kappa_second_exact             kappa_second");
    for t in 2..=6 {
        for b in [2, 16] {
            let (z, dd) = inserted_trace(t, b);
            let (z2, dd2) = inserted_trace(2 * t, b);
            assert_eq!((z, dd), spectral_trace(t, b));
            assert_eq!((z2, dd2), spectral_trace(2 * t, b));
            let num = 2 * dd * z2 - dd2 * z;
            let den = z * z2;
            let g = gcd(num, den);
            println!(
                "{t}  {b}/32    {}/{}  {:.10}",
                num / g,
                den / g,
                num as f64 / den as f64
            );
            if t == 4 {
                assert_eq!(num > 0, b == 16);
            }
        }
    }
}
