// Exact normalized Haar sums for the Heisenberg group over F_3.
const ORDER: usize = 27;
type Weight = u128;
type Density = [Weight; ORDER];

struct Group {
    mul: [[usize; ORDER]; ORDER],
    inv: [usize; ORDER],
}

impl Group {
    // The element (a,b,c) has index 9a+3b+c. The center has indices 0,1,2.
    fn new() -> Self {
        let mut mul = [[0; ORDER]; ORDER];
        let mut inv = [0; ORDER];
        for (g, row) in mul.iter_mut().enumerate() {
            let (a, b, c) = (g / 9, g / 3 % 3, g % 3);
            for (h, entry) in row.iter_mut().enumerate() {
                let (x, y, z) = (h / 9, h / 3 % 3, h % 3);
                *entry = 9 * ((a + x) % 3) + 3 * ((b + y) % 3) + (c + z + a * y) % 3;
                if *entry == 0 {
                    inv[g] = h;
                }
            }
        }
        Self { mul, inv }
    }

    fn conjugate(&self, g: usize, h: usize) -> usize {
        self.mul[self.mul[g][h]][self.inv[g]]
    }

    fn convolve(&self, f: &Density, w: &Density) -> Density {
        let mut result = [0; ORDER];
        for g in 0..ORDER {
            for h in 0..ORDER {
                result[self.mul[g][h]] += f[g] * w[h];
            }
        }
        result.map(|x| divide(x, 27))
    }

    // The handle integral after gluing all faces to one face.
    fn handle(&self, density: &Density) -> [Weight; 3] {
        let mut twists = [0; 3];
        for g in 0..ORDER {
            for h in 0..ORDER {
                let commutator = self.mul[self.conjugate(g, h)][self.inv[h]];
                for (k, sum) in twists.iter_mut().enumerate() {
                    *sum += density[self.mul[k][commutator]];
                }
            }
        }
        twists.map(|x| divide(x, 27 * 27))
    }

    // All 27^4 independent link assignments, before any gauge fixing, on 1 x 2.
    fn links_one_by_two(&self, w: &Density) -> [Weight; 3] {
        let mut twists = [0; 3];
        for u in 0..ORDER {
            for v in 0..ORDER {
                for s in 0..ORDER {
                    let first = self.mul[u][self.conjugate(s, self.inv[v])];
                    for t in 0..ORDER {
                        let second = self.mul[v][self.conjugate(t, self.inv[u])];
                        for (k, sum) in twists.iter_mut().enumerate() {
                            *sum += w[self.mul[k][first]] * w[second];
                        }
                    }
                }
            }
        }
        twists.map(|x| divide(x, 27_u128.pow(4)))
    }

    // On 2 x 2, keep one marked plaquette and glue the three others.
    // Twice the normalized real character is 2,-1,-1 on the center, zero elsewhere.
    fn plaquette_numerator(&self, w: &Density, three_faces: &Density) -> Weight {
        let mut positive = 0;
        let mut negative = 0;
        for g in 0..ORDER {
            for h in 0..ORDER {
                let comm = self.mul[self.conjugate(g, h)][self.inv[h]];
                positive += 2 * w[0] * three_faces[comm];
                for z in [1, 2] {
                    negative += w[z] * three_faces[self.mul[self.inv[z]][comm]];
                }
            }
        }
        positive - negative
    }
}

fn divide(x: Weight, d: Weight) -> Weight {
    assert_eq!(x % d, 0);
    x / d
}

fn main() {
    let group = Group::new();
    let w: Density =
        std::array::from_fn(|g| 38 + 9 * Weight::from(g < 3) + 27 * Weight::from(g == 0));
    let links = group.links_one_by_two(&w);
    println!("1 x 2 full link integral: {links:?}");

    let mut sectors = Vec::new();
    let mut density = w;
    for area in 1..=16 {
        let twists = group.handle(&density);
        if area == 2 {
            assert_eq!(links, twists);
        }
        assert_eq!(twists[1], twists[2]);
        assert!(0 < twists[1] && twists[1] < twists[0]);
        let vacuum = divide(twists[0] + 2 * twists[1], 3);
        let charged = divide(twists[0] - twists[1], 3);
        assert_eq!(vacuum, 40_u128.pow(area) + 8 * 2_u128.pow(area));
        assert_eq!(charged, 1);
        sectors.push([vacuum, charged, charged]);
        if [1, 2, 4, 8, 16].contains(&area) {
            println!("area {area:2}: twists {twists:?}, sectors [{vacuum}, {charged}, {charged}]");
        }
        if area < 16 {
            density = group.convolve(&density, &w);
        }
    }

    // Start at 1 x 2, double once to 2 x 2 and then to 2 x 4.
    let [a0, a1, a2] = sectors[1];
    let [b0, b1, b2] = sectors[3];
    let (charged, za, zb) = (a1 + a2, a0 + a1 + a2, b0 + b1 + b2);
    let y_num = za.pow(2) - zb; // y = y_num/zb
    assert!(0 < y_num && 19 * y_num < zb); // 0 < kappa < y < 1/19
    assert!(b0 < a0.pow(2) && b0 * za.pow(2) >= a0.pow(2) * zb);
    assert!(charged * zb <= a0 * y_num);
    assert!(2 * charged * a0 * zb <= y_num * (a0.pow(2) + charged.pow(2)));
    let next_vacuum = sectors[7][0];
    let top = 40_u128.pow(2); // top vacuum contribution at area 2
    assert!(next_vacuum < a0.pow(4)); // rho_1(2 x 4) > rho_1(1 x 2)^4
    assert!(next_vacuum >= top.pow(4));
    assert!(a0.pow(2) * zb <= top.pow(2) * za.pow(2)); // (a0/top)^2 <= exp(kappa)
                                                       // Therefore rho_1(2 x 4)/rho_1(1 x 2)^4 <= (a0/top)^4 <= exp(2 kappa).
                                                       // For S the quotient has the additional factor 1/8.
    println!(
        "area 2 seed: exp(kappa)={}/{zb}, exp(kappa_vac)={}/{b0}",
        za.pow(2),
        a0.pow(2)
    );
    println!(
        "charged fourth-power quotient: {}/{next_vacuum} > 1, at most exp(2 kappa)",
        a0.pow(4)
    );

    let two_faces = group.convolve(&w, &w);
    let three_faces = group.convolve(&two_faces, &w);
    let wilson_num = group.plaquette_numerator(&w, &three_faces);
    let wilson_den = 2 * 27_u128.pow(3) * zb;
    // The two winding lines divide the torus into cylinders of two faces each.
    // Only central boundary holonomies survive the two character insertions.
    assert_eq!(two_faces[1], two_faces[2]);
    let poly_num = 3 * (two_faces[0].pow(2) - two_faces[1].pow(2));
    let poly_den = 27_u128.pow(2) * zb;
    assert!(wilson_num > 0 && poly_num > 0);
    assert!(wilson_num.pow(2) * poly_den <= 9 * poly_num * wilson_den.pow(2));
    assert!(poly_num * top.pow(2) <= poly_den * charged * (a0 + top));
    println!(
        "2 x 2: W(1 x 1)={wilson_num}/{wilson_den}, conjugate winding pair={poly_num}/{poly_den}"
    );
    println!("checked W^2 <= 9 C and C <= h(1+h) S");
    println!("ALL CHECKS PASSED");
}
