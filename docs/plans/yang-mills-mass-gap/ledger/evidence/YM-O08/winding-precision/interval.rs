use super::{Lattice, Quaternion};
use std::fs::{File, OpenOptions};
use std::io::{BufWriter, Write};

#[derive(Clone, Copy)]
struct Interval {
    lo: f64,
    hi: f64,
}
impl Interval {
    fn point(x: f64) -> Self {
        assert!(x.is_finite());
        Self { lo: x, hi: x }
    }
    fn add(self, b: Self) -> Self {
        Self {
            lo: (self.lo + b.lo).next_down(),
            hi: (self.hi + b.hi).next_up(),
        }
    }
    fn sub(self, b: Self) -> Self {
        Self {
            lo: (self.lo - b.hi).next_down(),
            hi: (self.hi - b.lo).next_up(),
        }
    }
    fn neg(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
    fn mul(self, b: Self) -> Self {
        let corners = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        assert!(corners.iter().all(|x| x.is_finite()));
        let lo = corners
            .into_iter()
            .fold(f64::INFINITY, f64::min)
            .next_down();
        let hi = corners
            .into_iter()
            .fold(f64::NEG_INFINITY, f64::max)
            .next_up();
        Self { lo, hi }
    }
}
#[derive(Clone, Copy)]
struct Complex {
    re: Interval,
    im: Interval,
}
impl Complex {
    fn from(re: f64, im: f64) -> Self {
        Self {
            re: Interval::point(re),
            im: Interval::point(im),
        }
    }
    fn add(self, b: Self) -> Self {
        Self {
            re: self.re.add(b.re),
            im: self.im.add(b.im),
        }
    }
    fn sub(self, b: Self) -> Self {
        Self {
            re: self.re.sub(b.re),
            im: self.im.sub(b.im),
        }
    }
    fn conj(self) -> Self {
        Self {
            re: self.re,
            im: self.im.neg(),
        }
    }
    fn mul(self, b: Self) -> Self {
        Self {
            re: self.re.mul(b.re).sub(self.im.mul(b.im)),
            im: self.re.mul(b.im).add(self.im.mul(b.re)),
        }
    }
}
// First row (alpha,beta) of [[alpha,beta],[-conj(beta),conj(alpha)]].
// This algebra applies to arbitrary real 4-tuples, including rounded links.
#[derive(Clone, Copy)]
struct Spinor {
    alpha: Complex,
    beta: Complex,
}
impl Spinor {
    fn from(q: [f64; 4]) -> Self {
        Self {
            alpha: Complex::from(q[0], q[3]),
            beta: Complex::from(q[2], q[1]),
        }
    }
    fn mul(self, b: Self) -> Self {
        Self {
            alpha: self.alpha.mul(b.alpha).sub(self.beta.mul(b.beta.conj())),
            beta: self.alpha.mul(b.beta).add(self.beta.mul(b.alpha.conj())),
        }
    }
}
fn paths(field: &Lattice, t: usize, axis: usize) -> Vec<Vec<Quaternion>> {
    // Independent lexicographic coordinate construction. The observer uses neighbor().
    let l = field.torus.side_lengths()[0];
    let mut lines = Vec::with_capacity(l * l);
    let other: Vec<_> = (0..3).filter(|&j| j != axis).collect();
    for u in 0..l {
        for v in 0..l {
            let mut xyz = [0, 0, 0, t];
            xyz[other[0]] = u;
            xyz[other[1]] = v;
            let mut links = Vec::with_capacity(l);
            for along in 0..l {
                xyz[axis] = along;
                let site = field.torus.site_index(&xyz);
                links.push(field.links[field.torus.link_index(site, axis)]);
            }
            lines.push(links);
        }
    }
    lines
}
fn enclose(lines: &[Vec<Quaternion>]) -> Interval {
    let mut sum = Interval::point(0.);
    for line in lines {
        let mut spin = Spinor::from([1., 0., 0., 0.]);
        for link in line {
            spin = spin.mul(Spinor::from(link.a));
        }
        sum = sum.add(spin.alpha.re);
    }
    assert!(sum.lo.is_finite() && sum.hi.is_finite() && sum.lo <= sum.hi);
    sum
}
// Mirror the floating-point iteration order for recording the production margin.
// bits comes from the original, unmodified winding_bits function itself.
fn native_sum(field: &Lattice, t: usize, axis: usize) -> f64 {
    let grid = &field.torus;
    let l = grid.side_lengths()[0];
    let mut sum = 0.0;
    for u in 0..l {
        for v in 0..l {
            let mut xyz = [0, 0, 0, t];
            xyz[(axis + 1) % 3] = u;
            xyz[(axis + 2) % 3] = v;
            let mut site = grid.site_index(&xyz);
            let mut line = Quaternion::IDENTITY;
            for _ in 0..l {
                line = line.mul(field.links[grid.link_index(site, axis)]);
                site = grid.neighbor(site, axis, true);
            }
            sum += line.a[0];
        }
    }
    sum
}
fn sign(x: f64) -> i8 {
    if x > 0. {
        1
    } else if x < 0. {
        -1
    } else {
        0
    }
}
pub struct Audit {
    out: BufWriter<File>,
}
impl Audit {
    pub fn new() -> Self {
        let file = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open("margins.tsv")
            .unwrap();
        let mut out = BufWriter::new(file);
        writeln!(
            out,
            "sweep\ttime\taxis\tlower_bits\tupper_bits\tfloat_bits\tfloat_sign\tcode_sign\tstatus"
        )
        .unwrap();
        Self { out }
    }
    pub fn record(&mut self, field: &Lattice, sweep: usize, bits: &[Option<u8>]) {
        for (time, code) in bits.iter().enumerate() {
            for axis in 0..3 {
                let lines = paths(field, time, axis);
                let x = enclose(&lines);
                let float = native_sum(field, time, axis);
                assert!(float.is_finite());
                let float_sign = sign(float);
                let code_sign = code.map(|z| if (z >> axis) & 1 == 1 { -1 } else { 1 });
                let strict = if x.lo > 0. {
                    1
                } else if x.hi < 0. {
                    -1
                } else {
                    0
                };
                let status = if code_sign.is_some_and(|s| s != float_sign) {
                    "code-mismatch"
                } else if strict == 0 {
                    "unresolved"
                } else if float_sign != strict {
                    "sign-mismatch"
                } else if code.is_none() {
                    "slice-tie"
                } else {
                    "certified"
                };
                writeln!(
                    self.out,
                    "{}\t{}\t{}\t{:016x}\t{:016x}\t{:016x}\t{}\t{}\t{}",
                    sweep,
                    time,
                    axis,
                    x.lo.to_bits(),
                    x.hi.to_bits(),
                    float.to_bits(),
                    float_sign,
                    code_sign.map_or(String::from("NA"), |z| z.to_string()),
                    status
                )
                .unwrap();
                if status != "certified" {
                    let mut f = OpenOptions::new()
                        .write(true)
                        .create_new(true)
                        .open(format!("exception-{}-{}-{}.tsv", sweep, time, axis))
                        .unwrap();
                    for (i, path) in lines.iter().enumerate() {
                        for (j, link) in path.iter().enumerate() {
                            writeln!(
                                f,
                                "{i}\t{j}\t{:016x}\t{:016x}\t{:016x}\t{:016x}",
                                link.a[0].to_bits(),
                                link.a[1].to_bits(),
                                link.a[2].to_bits(),
                                link.a[3].to_bits()
                            )
                            .unwrap();
                        }
                    }
                }
            }
        }
        self.out.flush().unwrap();
    }
}
pub fn controls() {
    use std::io::BufRead;
    for line in std::io::stdin().lock().lines() {
        let line = line.unwrap();
        let mut words = line.split_whitespace();
        let op = words.next().unwrap();
        let read = |s: &str| f64::from_bits(u64::from_str_radix(s, 16).unwrap());
        let x = if op == "sum" {
            let m: usize = words.next().unwrap().parse().unwrap();
            let l: usize = words.next().unwrap().parse().unwrap();
            let mut lines = Vec::new();
            for _ in 0..m {
                let mut links = Vec::new();
                for _ in 0..l {
                    let q = std::array::from_fn(|_| read(words.next().unwrap()));
                    links.push(Quaternion { a: q });
                }
                lines.push(links);
            }
            enclose(&lines)
        } else {
            let a = Interval::point(read(words.next().unwrap()));
            let b = Interval::point(read(words.next().unwrap()));
            match op {
                "add" => a.add(b),
                "sub" => a.sub(b),
                "mul" => a.mul(b),
                _ => panic!("unknown operation"),
            }
        };
        assert_eq!(words.next(), None);
        println!("{:016x}\t{:016x}", x.lo.to_bits(), x.hi.to_bits());
    }
}
