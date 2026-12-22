//! YM-GLUE1s: certified scalar inputs of YM-GLUE1, Theorem 2 (J < 1/4) and Theorem 3 (inequality (1) on a cover of [0, .8975]^2).
//! Usage:
//!   ym_glue1s_certify selftest
//!   ym_glue1s_certify point <u_s> <u_t> <l_1> <l_s> <l_t> <N> <M>           (all in units 1/1000; rate (1/2) log 3)
//!   ym_glue1s_certify green <beta_num> <beta_den> <N> <M>
//!   ym_glue1s_certify search <eps2_num> <eps2_den> <roots> <N> <M> [<ratio>]  (double precision, exploratory; writes a cell list)
//!   ym_glue1s_certify check <cells> <eps2_num> <eps2_den> <N> <M>           (certified)
//!   ym_glue1s_certify volumes <cells> <eps2_num> <eps2_den> <N> <M>         (certified: every even L >= the printed L_0)
//! exp(-theta0) = sqrt(eps2). The rate (1/2) log 3 is eps2 = 1/3.
//!
//! All certified numbers are intervals [lo, hi]/2^50 with i128 endpoints. Sums are exact, products, quotients and square roots are
//! rounded outward by integer floor and ceiling. The certified path contains no floating-point operation; `as f64` occurs only in printing.
//! The release profile has overflow-checks on, so an overflow stops the program (scaling uses `* ONE`, not a shift, for this reason).
//!
//! The zone integral of a function f of s = cos a + cos b that increases in s is bounded with the distribution function
//! F(s) = |{(a, b) in [0, pi]^2 : cos a + cos b <= s}| / pi^2, itself bounded below by a count of N x N cells.

const BITS: u32 = 50;
const ONE: i128 = 1 << BITS;

#[derive(Clone, Copy, Debug)]
struct Iv {
    lo: i128,
    hi: i128,
}

fn floor_shift(x: i128) -> i128 {
    x >> BITS
}
fn ceil_shift(x: i128) -> i128 {
    -((-x) >> BITS)
}
/// floor(a 2^50 / b) and ceil(a 2^50 / b) for b > 0.
fn floor_div(a: i128, b: i128) -> i128 {
    (a * ONE).div_euclid(b)
}
fn ceil_div(a: i128, b: i128) -> i128 {
    -(-a * ONE).div_euclid(b)
}

impl Iv {
    fn int(n: i128) -> Iv {
        Iv { lo: n * ONE, hi: n * ONE }
    }
    fn raw(x: i128) -> Iv {
        Iv { lo: x, hi: x }
    }
    fn ratio(n: i128, d: i128) -> Iv {
        assert!(d > 0);
        Iv { lo: floor_div(n, d), hi: ceil_div(n, d) }
    }
    fn neg(self) -> Iv {
        Iv { lo: -self.hi, hi: -self.lo }
    }
    fn add(self, o: Iv) -> Iv {
        Iv { lo: self.lo + o.lo, hi: self.hi + o.hi }
    }
    fn sub(self, o: Iv) -> Iv {
        self.add(o.neg())
    }
    fn mul(self, o: Iv) -> Iv {
        let p = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi];
        Iv { lo: floor_shift(*p.iter().min().unwrap()), hi: ceil_shift(*p.iter().max().unwrap()) }
    }
    fn times(self, n: i128) -> Iv {
        self.mul(Iv::int(n))
    }
    fn over(self, n: i128) -> Iv {
        self.div(Iv::int(n))
    }
    fn div(self, o: Iv) -> Iv {
        assert!(o.lo > 0, "divisor must be positive");
        let lo = floor_div(self.lo, if self.lo >= 0 { o.hi } else { o.lo });
        let hi = ceil_div(self.hi, if self.hi >= 0 { o.lo } else { o.hi });
        Iv { lo, hi }
    }
    fn sqrt(self) -> Iv {
        assert!(self.lo >= 0);
        let root = |x: i128| {
            let r = x.isqrt();
            assert!(r * r <= x && x < (r + 1) * (r + 1));
            r
        };
        let (l, h) = (self.lo * ONE, self.hi * ONE);
        let (a, b) = (root(l), root(h));
        Iv { lo: a, hi: if b * b == h { b } else { b + 1 } }
    }
    fn square(self) -> Iv {
        let p = self.mul(self);
        Iv { lo: p.lo.max(0), hi: p.hi }
    }
    fn hull(self, o: Iv) -> Iv {
        Iv { lo: self.lo.min(o.lo), hi: self.hi.max(o.hi) }
    }
    fn positive_part(self) -> Iv {
        Iv { lo: self.lo.max(0), hi: self.hi.max(0) }
    }
    fn show(self) -> String {
        format!("[{:.12}, {:.12}]", self.lo as f64 / ONE as f64, self.hi as f64 / ONE as f64)
    }
}

/// atan on [0, 1/4] by the alternating series: consecutive partial sums enclose the value.
fn atan_small(x: Iv) -> Iv {
    let (x2, mut power, mut sum) = (x.square(), x, x);
    let mut last = sum;
    for j in 1..=22i128 {
        power = power.mul(x2);
        let term = power.over(2 * j + 1);
        last = sum;
        sum = if j % 2 == 1 { sum.sub(term) } else { sum.add(term) };
    }
    sum.hull(last)
}

fn atan(x: Iv, pi: Iv) -> Iv {
    assert!(x.lo >= 0);
    if x.hi > ONE {
        if x.lo > 0 {
            return pi.over(2).sub(atan_reduced(Iv::int(1).div(x)));
        }
        return Iv { lo: 0, hi: pi.hi }; // not reached in the certified range
    }
    atan_reduced(x)
}

/// Two halvings, atan x = 2 atan(x / (1 + sqrt(1 + x^2))), for 0 <= x <= 1 (up to rounding).
fn atan_reduced(x: Iv) -> Iv {
    let half = |y: Iv| y.div(Iv::int(1).add(Iv::int(1).add(y.square()).sqrt()));
    atan_small(half(half(x))).times(4)
}

/// Machin: pi = 16 atan(1/5) - 4 atan(1/239).
fn pi() -> Iv {
    atan_small(Iv::ratio(1, 5)).times(16).sub(atan_small(Iv::ratio(1, 239)).times(4))
}

/// cos on [0, pi/2]: Taylor polynomial of degree 28 with the Lagrange remainder.
fn cosine(x: Iv) -> Iv {
    let x2 = x.square();
    let (mut term, mut sum) = (Iv::int(1), Iv::int(1));
    for j in 1..=14i128 {
        term = term.mul(x2).over((2 * j - 1) * (2 * j));
        sum = if j % 2 == 1 { sum.sub(term) } else { sum.add(term) };
    }
    let rest = term.mul(x2).over(29 * 30).hi;
    Iv { lo: sum.lo - rest, hi: sum.hi + rest }
}

/// Grid points s_j = -2 + 4 j / M and lower bounds of F(s_j), as integers count_j with F(s_j) >= count_j / N^2.
struct Zone {
    n: i128,
    m: usize,
    count: Vec<i128>,
}

impl Zone {
    fn new(n: usize, m: usize) -> Zone {
        assert!(n % 2 == 0 && m.is_power_of_two() && m >= 8);
        let pi = pi();
        // upper bounds of cos(i pi / n), i = 0 .. n
        let mut c = vec![0i128; n + 1];
        for i in 0..=n / 2 {
            let v = cosine(pi.times(i as i128).over(n as i128));
            c[i] = v.hi;
            c[n - i] = -v.lo;
        }
        assert!(c.windows(2).all(|w| w[0] > w[1]), "cosine table must decrease");
        let step = 4 * ONE / m as i128;
        let count = (0..=m)
            .map(|j| {
                // the cell [i, i+1] x [k, k+1] lies in the sublevel set if its largest value, at the lower corner, is <= s
                let s = -2 * ONE + step * j as i128;
                let (mut k, mut total) = (n, 0i128); // k = least index with c_i + c_k <= s
                for i in 0..n {
                    while k > 0 && c[i] + c[k - 1] <= s {
                        k -= 1;
                    }
                    total += (n - k) as i128;
                }
                total
            })
            .collect();
        Zone { n: n as i128, m, count }
    }
    fn s(&self, j: usize) -> i128 {
        -2 * ONE + 4 * ONE / self.m as i128 * j as i128
    }
    /// Upper bound of the integral of an increasing f over s <= s_last, from upper bounds f(s_j) for j = 1 .. last.
    /// `mass` is an upper bound of F(s_last).
    fn upper_sum(&self, last: usize, mass: Iv, f: impl Fn(i128) -> i128) -> i128 {
        let mut h = f(self.s(1));
        let mut lost = 0i128; // sum of count_j (h_{j+1} - h_j), rounded down
        for j in 1..last {
            let next = f(self.s(j + 1)).max(h);
            lost += (self.count[j] * (next - h)).div_euclid(self.n * self.n);
            h = next;
        }
        Iv::raw(h).mul(mass).hi - lost
    }
}

/// J(beta) of Theorem 2: the integral of 1/sqrt(A (A + 4 beta)), A = (4 - 2 s)/c, c = 4 k^2 + 2 k, plus the tail 2 - s < delta.
fn green(beta: Iv, zone: &Zone) -> Iv {
    let pi = pi();
    let k = Iv::int(1).div(beta);
    let c = k.square().times(4).add(k.times(2));
    let f = |s: i128| {
        let a = Iv::raw(4 * ONE - 2 * s).div(c);
        Iv::int(1).div(a.mul(a.add(beta.times(4))).sqrt()).hi
    };
    // delta = 1/256: s_last = 2 - delta
    let last = zone.m - zone.m / 1024;
    assert!(zone.m >= 1024 && zone.s(last) == 2 * ONE - ONE / 256);
    let delta = Iv::ratio(1, 256);
    let mirror = zone.m - last; // F(s_last) = 1 - F(-s_last)
    let mass = Iv { lo: 0, hi: ONE - floor_div(zone.count[mirror], zone.n * zone.n) };
    let body = zone.upper_sum(last, mass, f);
    // tail: 2 - s >= kappa rho^2 / 2 with kappa = 1 - pi^2 delta / 24, so rho^2 <= 2 delta / kappa and the tail is
    // at most sqrt(c / (8 beta)) sqrt(delta) / (pi kappa)
    let kappa = Iv::int(1).sub(pi.square().mul(delta).over(24));
    let tail = c.div(beta.times(8)).sqrt().mul(delta.sqrt()).div(pi.mul(kappa));
    println!("  body <= {:.9}, tail <= {:.9}", body as f64 / ONE as f64, tail.hi as f64 / ONE as f64);
    Iv { lo: 0, hi: body + tail.hi }
}

/// I_2(x)/I_1(x) from r_n = 1/(2 (n+1)/x + r_{n+1}), r_n = I_{n+1}/I_n in [0, 1].
fn bessel_ratio(x: Iv) -> Iv {
    let mut r = Iv { lo: 0, hi: ONE };
    for n in (1..=80i128).rev() {
        r = Iv::int(1).div(Iv::int(2 * (n + 1)).div(x).add(r));
    }
    r
}

/// c(zeta; u, m) = c0 + cu u + cm m, linear in u and m at fixed zeta.
struct Constant {
    c0: Iv,
    cu: Iv,
    cm: Iv,
}

fn infrared_constant(k: Iv, zeta: Iv) -> Constant {
    let zk = zeta.mul(k);
    let zk2 = zk.square();
    let k0 = k.add(zk2.mul(k).times(12));
    let kap = zk2.times(4);
    let b0 = Iv::int(1).add(zk2.times(16));
    let lam = zeta.square().mul(k).times(4);
    assert!(b0.sub(lam).lo > 0);
    let c0 = k0.square().add(kap.square()).times(4).add(k0.mul(lam).add(kap.mul(b0.add(kap).add(lam))).sub(zk.mul(k0).times(4)).times(2));
    let cu = k0.mul(kap).times(8).add(k0.mul(b0.add(kap)).sub(zk.mul(kap).times(4)).times(2)).sub(zk.mul(b0).times(2)).sub(zk2.mul(zk).times(8));
    let cm = b0.add(lam).square().sub(Iv::int(1)).add(zk2.square().times(16)).add(kap.mul(b0.add(lam)).times(2)).add(kap.times(4));
    Constant { c0, cu, cm }
}

impl Constant {
    fn at_quarter(&self, u: Iv) -> Iv {
        self.c0.add(self.cu.mul(u)).add(self.cm.over(4))
    }
}

/// Upper bound of min(b_1, b_2) at the point s of the zone, for constants c_s, c_t given as points.
fn channel(s: i128, l: &[Iv; 3], cs: Iv, ct: Iv, eps: Iv, pi: Iv) -> i128 {
    let e = ct.mul(Iv::raw(4 * ONE - 2 * s)).div(cs);
    let a = l[0].add(l[1].mul(Iv::raw(s)).over(2));
    let tanh = Iv::int(1).sub(eps).div(Iv::int(1).add(eps));
    let b1 = ct.mul(a.add(l[2].mul(eps)).positive_part()).div(e.add(Iv::int(4)).mul(tanh)).hi;
    if e.lo <= 0 {
        return b1;
    }
    let sinh = e.add(e.square().over(4)).sqrt();
    let cosh = Iv::int(1).add(e.over(2));
    let b2 = if a.hi >= l[2].lo {
        // a >= l_t up to rounding; b_2 increases in a, so a may be replaced by the larger point max(a, l_t)
        let decay = Iv::int(1).div(cosh.add(sinh));
        Iv::raw(a.hi.max(l[2].hi)).add(l[2].mul(decay)).div(sinh.times(2))
    } else if a.hi + l[2].hi <= 0 {
        Iv::int(0)
    } else if a.lo + l[2].lo > 0 {
        let tau = l[2].add(a).div(l[2].sub(a)).sqrt();
        let first = a.add(l[2].mul(cosh)).div(sinh).mul(atan(e.add(Iv::int(4)).div(e).sqrt().mul(tau), pi));
        first.sub(l[2].mul(atan(tau, pi))).div(pi)
    } else {
        return b1;
    };
    b1.min(ct.mul(b2).hi)
}

/// One line of the cell list: the square [i, i+1] x [j, j+1] in units of .8975/(roots 2^level), weights in units 1/1000, zeta in units 1/1000.
#[derive(Clone, Copy, Debug)]
struct Cell {
    level: u32,
    i: i128,
    j: i128,
    l: [i128; 3],
    zeta: [i128; 2],
}

const TOP: (i128, i128) = (359, 400); // .8975

/// Data of one cell that do not depend on the volume: the weights, a lower bound of the left side, upper bounds of c_s, c_t and of max (dc/dm)/c.
fn prepare(cell: &Cell, roots: i128, k: Iv) -> ([Iv; 3], i128, [Iv; 2], i128) {
    let parts = TOP.1 * (roots << cell.level);
    let corner = |i: i128| Iv::ratio(TOP.0 * i, parts);
    let l = cell.l.map(|x| Iv::ratio(x, 1000));
    assert!(cell.l[0] > 0 && cell.l[1] >= 0 && cell.l[2] >= 0);
    let left = l[0].add(l[1].mul(corner(cell.i).square())).add(l[2].mul(corner(cell.j).square())).over(4);
    let (mut c, mut slope) = ([Iv::int(0); 2], 0i128);
    for d in 0..2 {
        let constant = infrared_constant(k, Iv::ratio(cell.zeta[d], 1000));
        assert!(constant.cu.lo > 0, "c must increase in u");
        assert!(constant.cm.lo > 0);
        let v = constant.at_quarter(corner([cell.i, cell.j][d] + 1));
        assert!(v.lo > 0);
        c[d] = Iv::raw(v.hi);
        slope = slope.max(constant.cm.div(v).hi);
    }
    (l, left.lo, c, slope)
}

/// (lower bound of the left side, upper bound of B, upper bound of max (dc/dm)/c) for one cell.
fn evaluate(cell: &Cell, roots: i128, eps: Iv, k: Iv, zone: &Zone, pi: Iv) -> (i128, i128, i128) {
    let (l, left, c, slope) = prepare(cell, roots, k);
    (left, zone.upper_sum(zone.m, Iv::int(1), |s| channel(s, &l, c[0], c[1], eps, pi)), slope)
}

/// Number of momenta (a, b) in ((2 pi/L) Z_L)^2 with cos a + cos b <= s_j, bounded below, for even L and j = 0 .. m.
fn momentum_counts(l: usize, m: usize, pi: Iv) -> Vec<i128> {
    let half = l / 2;
    let mut c = vec![0i128; half + 1];
    for i in 0..=half / 2 {
        let v = cosine(pi.times(i as i128).over(half as i128));
        c[i] = v.hi;
        c[half - i] = -v.lo;
    }
    if half % 2 == 0 {
        c[half / 2] = 0; // cos(pi/2)
    }
    assert!(c.windows(2).all(|w| w[0] > w[1]));
    let step = 4 * ONE / m as i128;
    (0..=m)
        .map(|j| {
            let s = -2 * ONE + step * j as i128;
            let (mut k, mut total) = (half + 1, 0i128); // k = least index with c_i + c_k <= s
            for i in 0..=half {
                while k > 0 && c[i] + c[k - 1] <= s {
                    k -= 1;
                }
                let columns = if k == 0 { l } else if k > half { 0 } else { l - 2 * k + 1 };
                total += (columns * if i == 0 || i == half { 1 } else { 2 }) as i128;
            }
            total
        })
        .collect()
}

/// Inequality (1) with the mean over the momenta of the L x L torus in place of the zone integral, for all even L >= L_0.
/// Large L: the counting fraction satisfies F_L(s) >= F(s) - 2/L, so the mean exceeds the bound of the integral by at most (2/L) h_M.
fn volumes(path: &str, eps2: Iv, n: usize, m: usize) {
    let (roots, cells) = read_cells(path);
    let (k, eps, pi, zone) = (Iv::ratio(5000, 11949), eps2.sqrt(), pi(), Zone::new(n, m));
    let range = bessel_ratio(Iv::ratio(6 * 11949, 5000)).hi < Iv::ratio(TOP.0, TOP.1).lo;
    let cover = tiles(roots, &cells);
    let (mut data, mut slope_ok, mut from) = (Vec::new(), true, 4i128);
    for cell in &cells {
        let (l, left, c, rho) = prepare(cell, roots, k);
        slope_ok &= l[0].lo >= Iv::raw(rho).mul(Iv::raw(left + 1)).hi; // B < left is what is proved, so l_1 >= rho left suffices
        let mut h: Vec<i128> = (1..=m).map(|j| channel(zone.s(j), &l, c[0], c[1], eps, pi)).collect();
        for j in 1..m {
            h[j] = h[j].max(h[j - 1]);
        }
        let lost: i128 = (1..m).map(|j| zone.count[j] * (h[j] - h[j - 1])).sum();
        let margin = left - (h[m - 1] - lost.div_euclid(zone.n * zone.n));
        assert!(margin > 0, "the cell fails already in the limit");
        // every L with (2/L) h_M < margin
        from = from.max(2 * h[m - 1] / margin + 1);
        data.push((left, h));
    }
    let top = from + from % 2;
    println!("volumes {path}: exp(-theta0) in {}, N = {n}, M = {m}, cells {}, tiling {cover}, r < .8975 {range}, l_1 >= rho left {slope_ok}", eps.show(), cells.len());
    println!("  all even L >= {top}: by F_L >= F - 2/L");
    let passes = |size: usize| -> bool {
        let count = momentum_counts(size, m, pi);
        let sites = (size * size) as i128;
        assert!(count[m] == sites);
        data.iter().all(|(left, h)| {
            let lost: i128 = (1..m).map(|j| count[j] * (h[j] - h[j - 1])).sum();
            *left > h[m - 1] - lost.div_euclid(sites)
        })
    };
    let sizes: Vec<usize> = (4..top as usize).step_by(2).collect();
    let results: Vec<bool> = std::thread::scope(|scope| {
        let (sizes, passes) = (&sizes, &passes);
        let work: Vec<_> = (0..2).map(|t| scope.spawn(move || sizes.iter().skip(t).step_by(2).map(|&s| passes(s)).collect::<Vec<_>>())).collect();
        let parts: Vec<Vec<bool>> = work.into_iter().map(|w| w.join().unwrap()).collect();
        (0..sizes.len()).map(|i| parts[i % 2][i / 2]).collect()
    });
    let failed: Vec<usize> = sizes.iter().zip(&results).filter(|(_, ok)| !**ok).map(|(s, _)| *s).collect();
    let least = failed.last().map_or(4, |s| s + 2);
    println!("  direct check of even L from 4 to {}: failed for {failed:?}", top - 2);
    println!("  VERDICT: {}", if cover && range && slope_ok { format!("CERTIFIED for every even L >= {least}") } else { "NOT CERTIFIED".into() });
}

fn read_cells(path: &str) -> (i128, Vec<Cell>) {
    let text = std::fs::read_to_string(path).unwrap();
    let mut roots = 0;
    let mut cells = Vec::new();
    for line in text.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()) {
        let v: Vec<i128> = line.split_whitespace().map(|x| x.parse().unwrap()).collect();
        if v.len() == 1 {
            roots = v[0];
        } else {
            cells.push(Cell { level: v[0] as u32, i: v[1], j: v[2], l: [v[3], v[4], v[5]], zeta: [v[6], v[7]] });
        }
    }
    (roots, cells)
}

/// The cells tile the square: marked on the finest grid, every small square exactly once.
fn tiles(roots: i128, cells: &[Cell]) -> bool {
    let finest = cells.iter().map(|c| c.level).max().unwrap();
    let side = (roots << finest) as usize;
    let mut mark = vec![0u8; side * side];
    for c in cells {
        let w = 1usize << (finest - c.level);
        for x in 0..w {
            for y in 0..w {
                mark[(c.i as usize * w + x) * side + c.j as usize * w + y] += 1;
            }
        }
    }
    mark.iter().all(|&m| m == 1)
}

fn check(path: &str, eps2: Iv, n: usize, m: usize) {
    let (roots, cells) = read_cells(path);
    let (k, eps, pi, zone) = (Iv::ratio(5000, 11949), eps2.sqrt(), pi(), Zone::new(n, m));
    let r = bessel_ratio(Iv::ratio(6 * 11949, 5000));
    let range = r.hi < Iv::ratio(TOP.0, TOP.1).lo;
    let cover = tiles(roots, &cells);
    let results: Vec<(i128, i128, i128)> = std::thread::scope(|scope| {
        let (zone, cells) = (&zone, &cells);
        let half: Vec<_> = (0..2)
            .map(|t| scope.spawn(move || cells.iter().skip(t).step_by(2).map(|c| evaluate(c, roots, eps, k, zone, pi)).collect::<Vec<_>>()))
            .collect();
        let parts: Vec<Vec<_>> = half.into_iter().map(|h| h.join().unwrap()).collect();
        (0..cells.len()).map(|i| parts[i % 2][i / 2]).collect()
    });
    let (mut failed, mut failed_m, mut worst, mut slope, mut factor) = (0, 0, (f64::INFINITY, 0), 0i128, 0f64);
    for (i, (left, right, rho)) in results.iter().enumerate() {
        failed += usize::from(left <= right);
        // persistence for m > 1/4: l_1 >= rho B
        let l1 = Iv::ratio(cells[i].l[0], 1000);
        failed_m += usize::from(l1.lo < Iv::raw(*rho).mul(Iv::raw(*right)).hi);
        let ratio = *left as f64 / *right as f64;
        if ratio < worst.0 {
            worst = (ratio, i);
        }
        slope = slope.max(*rho);
        factor = factor.max(*right as f64 / l1.lo as f64);
    }
    println!("check {path}: exp(-theta0) in {}, N = {n}, M = {m}", eps.show());
    println!("  r = I_2/I_1(6 beta) in {}; r < .8975: {range}", r.show());
    let gap = (0..=m).map(|j| zone.n * zone.n - zone.count[j] - zone.count[m - j]).max().unwrap();
    println!("  largest 1 - F(s) - F(-s) of the lower bounds: {:.2e} (exact value 0)", gap as f64 / (zone.n * zone.n) as f64);
    println!("  cells {}, levels up to {}, exact tiling of [0, .8975]^2: {cover}", cells.len(), cells.iter().map(|c| c.level).max().unwrap());
    println!("  cells with left <= right: {failed}; cells with l_1 < rho B: {failed_m}; largest rho {:.5}, largest B/l_1 {factor:.4}", slope as f64 / ONE as f64);
    println!("  least left/right {:.6} at {:?}", worst.0, cells[worst.1]);
    println!("  VERDICT: {}", if range && cover && failed == 0 && failed_m == 0 { "CERTIFIED" } else { "NOT CERTIFIED" });
}

// ---------------------------------------------------------------- double-precision search (exploratory, not part of the certificate)

struct Search {
    f: Vec<f64>, // F(s_j)
    eps: f64,
    k: f64,
}

impl Search {
    fn constant(&self, u: f64) -> (f64, i128) {
        let best = |z: i128| {
            let c = infrared_constant(Iv::raw((self.k * ONE as f64) as i128), Iv::ratio(z, 1000));
            c.at_quarter(Iv::raw((u * ONE as f64) as i128)).hi as f64 / ONE as f64
        };
        (0..=200).map(|z| (best(z), z)).min_by(|a, b| a.0.total_cmp(&b.0)).unwrap()
    }
    fn channel(&self, s: f64, l: &[f64; 3], cs: f64, ct: f64) -> f64 {
        let (e, a) = (ct / cs * (4.0 - 2.0 * s), l[0] + l[1] * s / 2.0);
        let b1 = ct * (a + l[2] * self.eps).max(0.0) * (1.0 + self.eps) / ((1.0 - self.eps) * (e + 4.0));
        if e <= 0.0 {
            return b1;
        }
        let (sinh, cosh) = ((e + e * e / 4.0).sqrt(), 1.0 + e / 2.0);
        let b2 = if a >= l[2] {
            (a + l[2] / (cosh + sinh)) / (2.0 * sinh)
        } else if a + l[2] <= 0.0 {
            0.0
        } else {
            let tau = ((l[2] + a) / (l[2] - a)).sqrt();
            ((a + l[2] * cosh) / sinh * (((e + 4.0) / e).sqrt() * tau).atan() - l[2] * tau.atan()) / std::f64::consts::PI
        };
        b1.min(ct * b2)
    }
    /// step = 1: the upper sum of the certificate; step > 1: the trapezoidal rule on a coarser grid.
    fn upper(&self, l: &[f64; 3], cs: f64, ct: f64, step: usize) -> f64 {
        let m = self.f.len() - 1;
        let s = |j: usize| -2.0 + 4.0 * j as f64 / m as f64;
        let mut before = self.channel(-2.0, l, cs, ct);
        let mut total = 0.0;
        for j in (step..=m).step_by(step) {
            let v = self.channel(s(j), l, cs, ct);
            total += if step == 1 { v } else { 0.5 * (v + before) } * (self.f[j] - self.f[j - step]);
            before = v;
        }
        total
    }
    fn ratio(&self, l: &[f64; 3], low: [f64; 2], c: [f64; 2], step: usize) -> f64 {
        (l[0] + l[1] * low[0] * low[0] + l[2] * low[1] * low[1]) / 4.0 / self.upper(l, c[0], c[1], step)
    }
    fn optimize(&self, low: [f64; 2], c: [f64; 2]) -> [f64; 3] {
        let mut best = (0.0, [0.0; 3]);
        for start in [[0.4, 0.4, 0.2], [0.8, 0.1, 0.1], [0.375, 0.2, 0.4]] {
            let (mut l, mut step) = (start, 0.1);
            let mut r = self.ratio(&l, low, c, 32);
            while step > 0.002 {
                let mut improved = false;
                for i in 0..3 {
                    for d in [step, -step] {
                        let mut t = l;
                        t[i] = (t[i] + d).clamp(if i == 0 { 0.1 } else { 0.0 }, 1.0);
                        let v = self.ratio(&t, low, c, 32);
                        if v > r + 1e-9 {
                            (r, l, improved) = (v, t, true);
                        }
                    }
                }
                if !improved {
                    step *= 0.5;
                }
            }
            if r > best.0 {
                best = (r, l);
            }
        }
        best.1.map(|x| (x * 1000.0).round() / 1000.0)
    }
}

/// Interval functions against the standard library at 200000 arguments; the certified path does not use the standard library.
fn selftest() {
    let (p, mut worst) = (pi(), [0f64; 4]);
    let mut state = 88172645463325252u64;
    let value = |v: Iv| (v.lo as f64 / ONE as f64, (v.hi - v.lo) as f64 / ONE as f64);
    for _ in 0..200000 {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let raw = (state >> 14) as i128; // uniform in [0, 1) at scale 2^50
        let x = raw as f64 / ONE as f64;
        let (big, wide) = (Iv::raw(raw * 60), Iv::raw(raw * 3 / 2));
        for (i, (v, exact)) in [
            (atan(big, p), (60.0 * x).atan()),
            (cosine(wide), (wide.lo as f64 / ONE as f64).cos()),
            (big.sqrt(), (60.0 * x).sqrt()),
            (Iv::int(1).div(Iv::raw(raw + ONE / 100)), 1.0 / (x + 0.01)),
        ]
        .into_iter()
        .enumerate()
        {
            let (lo, width) = value(v);
            worst[i] = worst[i].max((lo + 0.5 * width - exact).abs() + width);
        }
    }
    println!("selftest: pi {}, I_2/I_1(6 beta) {}", p.show(), bessel_ratio(Iv::ratio(6 * 11949, 5000)).show());
    println!("  largest |middle - std| + width: atan {:.1e}, cos {:.1e}, sqrt {:.1e}, 1/x {:.1e}", worst[0], worst[1], worst[2], worst[3]);
}

fn search(eps2: (i128, i128), roots: i128, n: usize, m: usize, accept: f64) {
    let zone = Zone::new(n, m);
    let work = Search { f: zone.count.iter().map(|&c| c as f64 / (zone.n * zone.n) as f64).collect(), eps: (eps2.0 as f64 / eps2.1 as f64).sqrt(), k: 5000.0 / 11949.0 };
    println!("# YM-GLUE1s cell list, exp(-2 theta0) = {}/{}. First number: roots per side.", eps2.0, eps2.1);
    println!("# Each line: level i j l1 ls lt zeta_s zeta_t; cell [i, i+1] x [j, j+1] in units .8975/(roots 2^level), (u_s, u_t); weights and zeta in units 1/1000.");
    println!("{roots}");
    let mut stack: Vec<(u32, i128, i128)> = (0..roots * roots).map(|x| (0, x / roots, x % roots)).collect();
    while let Some((level, i, j)) = stack.pop() {
        let h = 0.8975 / (roots << level) as f64;
        let low = [i as f64 * h, j as f64 * h];
        let (cs, ct) = (work.constant(low[0] + h), work.constant(low[1] + h));
        let l = work.optimize(low, [cs.0, ct.0]);
        let r = work.ratio(&l, low, [cs.0, ct.0], 1);
        if r > accept {
            let w = l.map(|x| (x * 1000.0).round() as i128);
            println!("{level} {i} {j} {} {} {} {} {}", w[0], w[1], w[2], cs.1, ct.1);
        } else if level < 7 {
            stack.extend([(0, 0), (0, 1), (1, 0), (1, 1)].map(|(x, y)| (level + 1, 2 * i + x, 2 * j + y)));
        } else {
            println!("# NOT EXCLUDED level {level} at u = {low:?}, ratio {r}");
            return;
        }
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let int = |i: usize| a[i].parse::<i128>().unwrap();
    match a.first().map(String::as_str) {
        Some("selftest") => selftest(),
        Some("point") => {
            let (k, zone, l) = (Iv::ratio(5000, 11949), Zone::new(int(6) as usize, int(7) as usize), [3, 4, 5].map(|i| Iv::ratio(int(i), 1000)));
            let c = [1, 2].map(|i| (0..=200).map(|z| infrared_constant(k, Iv::ratio(z, 1000)).at_quarter(Iv::ratio(int(i), 1000)).hi).min().unwrap());
            let b = zone.upper_sum(zone.m, Iv::int(1), |s| channel(s, &l, Iv::raw(c[0]), Iv::raw(c[1]), Iv::ratio(1, 3).sqrt(), pi()));
            println!("point: c_s {:.6} c_t {:.6} B <= {:.6}", c[0] as f64 / ONE as f64, c[1] as f64 / ONE as f64, b as f64 / ONE as f64);
        }
        Some("green") => {
            let j = green(Iv::ratio(int(1), int(2)), &Zone::new(int(3) as usize, int(4) as usize));
            println!("J({}/{}) <= {:.9} (N = {}, M = {}); J < 1/4: {}", int(1), int(2), j.hi as f64 / ONE as f64, int(3), int(4), if j.hi < ONE / 4 { "CERTIFIED" } else { "NOT CERTIFIED" });
        }
        Some("search") => search((int(1), int(2)), int(3), int(4) as usize, int(5) as usize, a.get(6).map_or(1.0002, |x| x.parse().unwrap())),
        Some("volumes") => volumes(&a[1], Iv::ratio(int(2), int(3)), int(4) as usize, int(5) as usize),
        Some("check") => check(&a[1], Iv::ratio(int(2), int(3)), int(4) as usize, int(5) as usize),
        _ => eprintln!("usage: ym_glue1s_certify bessel | green | search | check"),
    }
}
