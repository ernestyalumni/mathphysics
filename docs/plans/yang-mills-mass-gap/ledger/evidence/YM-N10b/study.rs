use std::{
    collections::BTreeMap,
    env, fs,
    io::{BufRead, BufReader},
    path::Path,
};
const BETA: f64 = 2.3467;
const EDGE: [f64; 9] = [0., 0.0625, 0.125, 0.25, 0.40, 0.55, 0.70, 0.85, 1.0];
const MARGIN: f64 = 0.05119485 - 0.0224747583;
const PANELS: usize = 32;
const BURN: usize = 3000;
type Draws = BTreeMap<(String, usize, usize), f64>;

fn avg(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len() as f64
}
fn cov(x: &[f64], y: &[f64]) -> f64 {
    assert_eq!(x.len(), y.len());
    let (a, b) = (avg(x), avg(y));
    x.iter().zip(y).map(|(u, v)| (u - a) * (v - b)).sum::<f64>() / (x.len() - 1) as f64
}
fn draws(file: &str) -> Draws {
    let mut result = Draws::new();
    for line in fs::read_to_string(file).unwrap().lines().skip(1) {
        let c: Vec<_> = line.split_whitespace().collect();
        let j = c[1].parse::<usize>().unwrap();
        let p = c[2].parse::<usize>().unwrap();
        let i = c[3].parse::<u64>().unwrap();
        assert!(
            j < 8
                && i < 1u64 << 52
                && ((c[0] == "pilot" && p < 3) || (c[0] == "confirm" && p < PANELS))
        );
        let z = EDGE[j] + (EDGE[j + 1] - EDGE[j]) * (i as f64 + 0.5) / (1u64 << 52) as f64;
        assert!(result.insert((c[0].to_owned(), j, p), z).is_none());
    }
    assert_eq!(result.len(), 8 * (3 + PANELS));
    result
}
#[derive(Clone)]
struct Job {
    stage: String,
    j: usize,
    p: usize,
    s: usize,
    r: usize,
    device: String,
    z: f64,
    seed: usize,
    n: usize,
}
impl Job {
    fn name(&self) -> String {
        format!(
            "{}-j{}-p{:02}-s{}-r{}",
            self.stage, self.j, self.p, self.s, self.r
        )
    }
    fn print(&self) {
        println!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.17}\t{}\t{}\t{}",
            self.name(),
            self.stage,
            self.j,
            self.p,
            self.s,
            self.r,
            self.device,
            self.z,
            self.seed,
            BURN,
            self.n
        );
    }
}
fn jobs(ds: &Draws, stage: &str, n: [usize; 8], desktop_panels: usize) -> Vec<Job> {
    let mut result = Vec::new();
    let strata: Vec<usize> = if stage == "pilot" {
        std::iter::once(8).chain(0..8).collect()
    } else {
        (0..8).collect()
    };
    for j in strata {
        let len = if j == 8 {
            1
        } else if stage == "pilot" {
            3
        } else {
            PANELS
        };
        for p in 0..len {
            let z = if j == 8 {
                0.01
            } else {
                ds[&(stage.to_owned(), j, p)]
            };
            for s in 0..2 {
                let reps: Vec<usize> = if stage == "pilot" {
                    vec![0, 1]
                } else {
                    vec![(j + p + s) % 2]
                };
                for r in reps {
                    let desktop = if stage == "pilot" {
                        r == (j + p + s) % 2
                    } else {
                        p < desktop_panels
                    };
                    let seed = if stage == "pilot" {
                        2_073_000_000 + 1000 * j + 100 * p + 10 * s + r
                    } else {
                        2_074_000_000 + 10000 * j + 100 * p + s
                    };
                    result.push(Job {
                        stage: stage.into(),
                        j,
                        p,
                        s,
                        r,
                        device: if desktop { "desktop" } else { "laptop" }.into(),
                        z: if s == 0 { -z } else { z },
                        seed,
                        n: if stage == "pilot" { 20000 } else { n[j] },
                    });
                }
            }
        }
    }
    result
}
fn manifest(js: &[Job]) {
    println!("name\tstage\tstratum\tpanel\tsign\tstart\tdevice\tz\tseed\tburn\tmeasured");
    for job in js {
        job.print();
    }
}
#[derive(Clone, Copy, Default)]
struct Chain {
    plain: f64,
    integrated: f64,
    v1000: f64,
    half: f64,
}
fn read(root: &Path, job: &Job) -> Chain {
    let file = root.join(&job.device).join(format!("{}.tsv", job.name()));
    let mut lines =
        BufReader::new(fs::File::open(&file).unwrap_or_else(|e| panic!("{file:?}: {e}"))).lines();
    let header = lines.next().unwrap().unwrap();
    let field = |key: &str| {
        header
            .split_ascii_whitespace()
            .find_map(|x| x.strip_prefix(key))
            .unwrap()
            .to_owned()
    };
    assert!(header.starts_with("# twist_node sides=[12, 12, 12, 6] beta=2.3467 axes=012 "));
    assert!((field("z=").parse::<f64>().unwrap() - job.z).abs() < 1e-15);
    assert_eq!(field("seed="), job.seed.to_string());
    assert_eq!(field("replica="), job.r.to_string());
    assert_eq!(field("burn="), "3000");
    assert_eq!(field("meas="), job.n.to_string());
    assert!(header.ends_with("overrelax=1 block=100 stack=432"));
    assert_eq!(lines.next().unwrap().unwrap(), "block\tplain\tintegrated");
    let mut p = Vec::new();
    let mut i = Vec::new();
    for j in 0..job.n / 100 {
        let line = lines.next().unwrap().unwrap();
        let row: Vec<_> = line.split_ascii_whitespace().collect();
        assert_eq!(row.len(), 3);
        assert_eq!(row[0].parse::<usize>().unwrap(), j);
        let x = row[1].parse::<f64>().unwrap();
        let y = row[2].parse::<f64>().unwrap();
        assert!(x.is_finite() && y.is_finite() && x.abs() <= 432.000001 && y.abs() <= 432.000001);
        p.push(x);
        i.push(y);
    }
    assert!(lines
        .next()
        .unwrap()
        .unwrap()
        .starts_with("# done seconds="));
    assert!(lines.next().is_none());
    let batches = i.chunks_exact(10).map(avg).collect::<Vec<_>>();
    Chain {
        plain: avg(&p),
        integrated: avg(&i),
        v1000: 1000. * cov(&batches, &batches),
        half: avg(&i[i.len() / 2..]) - avg(&i[..i.len() / 2]),
    }
}
#[derive(Clone, Copy)]
struct Pilot {
    v: [f64; 8],
    shape: f64,
}
fn estimate_pilot(root: &Path, ds: &Draws) -> Pilot {
    let mut data = BTreeMap::new();
    for j in jobs(ds, "pilot", [20000; 8], 0) {
        data.insert((j.j, j.p, j.s, j.r), read(root, &j));
    }
    let mut v = [0.0; 8];
    let mut shape_sum = 0.;
    for j in 0..9 {
        let panel_count = if j == 8 { 1 } else { 3 };
        let mut vs = [0.; 2];
        let mut g = [Vec::new(), Vec::new()];
        let mut start_delta = [0.; 2];
        let mut half_delta = [0.; 2];
        for p in 0..panel_count {
            for r in 0..2 {
                let mut e = 0.;
                for (s, val) in vs.iter_mut().enumerate() {
                    let a = data[&(j, p, s, r)];
                    *val += a.v1000 / (2 * panel_count) as f64;
                    start_delta[s] +=
                        if r == 0 { a.integrated } else { -a.integrated } / panel_count as f64;
                    half_delta[s] += a.half / (2 * panel_count) as f64;
                    e += a.integrated;
                }
                g[r].push(e);
            }
        }
        println!("pilot_j{j}\tmeans_g_hot_cold={:.8},{:.8}\tsigma_minus_plus={:.8},{:.8}\thot_minus_cold_by_sign={:.8},{:.8}\thalf_differences={:.8},{:.8}",avg(&g[0]),avg(&g[1]),vs[0].sqrt(),vs[1].sqrt(),start_delta[0],start_delta[1],half_delta[0],half_delta[1]);
        if j < 8 {
            v[j] = vs[0] + vs[1];
            let cv = cov(&g[0], &g[1]);
            shape_sum += (EDGE[j + 1] - EDGE[j]).powi(2) * cv.max(0.);
            println!("shape_cov_j{j}\t{cv:.10}");
        }
    }
    Pilot {
        v,
        shape: (1.5 * BETA * (shape_sum / PANELS as f64).sqrt()).max(0.003),
    }
}
#[derive(Clone, Copy)]
struct Plan {
    n: [usize; 8],
    panels: usize,
    stat_se: f64,
    sec_a: f64,
    sec_b: f64,
    total: usize,
}
fn choose(p: &Pilot, speed: [f64; 2], seconds: f64) -> Option<Plan> {
    let weights: [f64; 8] = std::array::from_fn(|j| (EDGE[j + 1] - EDGE[j]) * p.v[j].sqrt());
    let sum = weights.iter().sum::<f64>();
    let panels =
        ((PANELS as f64 * speed[0] / (speed[0] + speed[1])).round() as usize).clamp(1, PANELS - 1);
    for budget in (100_000..=70_000_000).step_by(100_000) {
        let n: [usize; 8] = std::array::from_fn(|j| {
            ((budget as f64 * weights[j] / (sum * 2. * PANELS as f64 * 100.)).ceil() as usize * 100)
                .max(5000)
        });
        let var = (1.1 * BETA).powi(2)
            * (0..8)
                .map(|j| (EDGE[j + 1] - EDGE[j]).powi(2) * p.v[j] / (PANELS * n[j]) as f64)
                .sum::<f64>()
            + p.shape.powi(2);
        let per = 2 * (n.iter().sum::<usize>() + 8 * BURN);
        let sec_a = (per * panels) as f64 / speed[0];
        let sec_b = (per * (PANELS - panels)) as f64 / speed[1];
        let total = 2 * PANELS * n.iter().sum::<usize>();
        if total <= 70_000_000
            && MARGIN / var.sqrt() >= 2.04 + 0.842
            && sec_a <= seconds
            && sec_b <= seconds
        {
            return Some(Plan {
                n,
                panels,
                stat_se: var.sqrt(),
                sec_a,
                sec_b,
                total,
            });
        }
    }
    None
}
fn d6_ok(file: &str) -> bool {
    let mut map = BTreeMap::new();
    for s in fs::read_to_string(file).unwrap().lines().skip(1) {
        let a: Vec<_> = s.split_whitespace().collect();
        map.insert(
            a[0].to_owned(),
            (a[1].parse::<f64>().unwrap(), a[2].parse::<f64>().unwrap()),
        );
    }
    let high = ["g_int_z001", "g_int_z003", "g_int_z006", "g_int_z009"]
        .iter()
        .any(|key| {
            let (v, se) = map[*key];
            v > 0.138 + 3. * (se * se + 0.023_f64.powi(2)).sqrt()
        });
    let (diff, se) = map["L_minus_P"];
    !high && map["minimum_ess_fraction"].0 >= 0.5 && diff.abs() <= 0.001 + 2. * se
}
fn confirmation(root: &Path, js: Vec<Job>, desktop: usize) {
    let mut panels = [[0.; 4]; PANELS];
    let mut start = [[0.; 2]; 2];
    for job in js {
        let c = read(root, &job);
        let w = BETA * (EDGE[job.j + 1] - EDGE[job.j]);
        panels[job.p][0] += w * c.integrated;
        panels[job.p][1] += w * c.plain;
        panels[job.p][2] += w * c.half;
        start[job.r][job.s] += w * c.integrated * 2. / PANELS as f64;
    }
    for (i, p) in panels.iter().enumerate() {
        println!("panel_{i}\t{:.10}\t{:.10}\t{:.10}", p[0], p[1], p[2]);
    }
    let mut result = Vec::new();
    for (i, name) in ["integrated", "plain", "half_difference"]
        .iter()
        .enumerate()
    {
        let xs = panels.iter().map(|a| a[i]).collect::<Vec<_>>();
        let m = avg(&xs);
        let se = (cov(&xs, &xs) / PANELS as f64).sqrt();
        println!(
            "{name}\t{m:.10}\t{se:.10}\t[{:.10},{:.10}]",
            m - 2.04 * se,
            m + 2.04 * se
        );
        result.push((m, se));
        if i == 0 {
            println!(
                "desktop_mean\t{:.10}\tlaptop_mean\t{:.10}",
                avg(&xs[..desktop]),
                avg(&xs[desktop..])
            );
        }
    }
    let (m, se) = result[0];
    let lo = m - 2.04 * se;
    let hi = m + 2.04 * se;
    println!(
        "one_minus_r\t{:.10}\t[{:.10},{:.10}]",
        1. - (-m).exp(),
        1. - (-lo).exp(),
        1. - (-hi).exp()
    );
    println!(
        "hot_minus_cold_by_sign\t{:.10}\t{:.10}",
        start[0][0] - start[1][0],
        start[0][1] - start[1][1]
    );
    println!(
        "decision\t{}",
        if lo > 0.0224747583 {
            "exclude_seed_on_box"
        } else if hi < 0.0224747583 {
            "meets_single_necessary_condition"
        } else {
            "inconclusive"
        }
    );
}
fn coefficient(d: usize, t: f64) -> f64 {
    let mut term = (t / 2.).powi(d as i32 - 1) / (1..=d).map(|n| n as f64).product::<f64>();
    let mut s = term;
    for k in 1..50 {
        term *= t * t / (4. * k as f64 * (k + d) as f64);
        s += term;
    }
    s
}
fn torus(beta: f64, faces: i32, t: f64) -> (f64, f64) {
    let (mut z, mut deriv) = (0., 0.);
    for d in 1..24 {
        let w = coefficient(d, beta).powi(faces - 1);
        let down = if d == 1 {
            0.
        } else {
            (d - 1) as f64 * coefficient(d - 1, t)
        };
        z += w * coefficient(d, t);
        deriv += w * ((d + 1) as f64 * coefficient(d + 1, t) + down) / (2 * d) as f64;
    }
    (z, deriv / z)
}
fn control(ds: &Draws) {
    for (beta, faces) in [(2., 4), (4., 8)] {
        let exact = (torus(beta, faces, beta).0 / torus(beta, faces, -beta).0).ln();
        let g = |z: f64| beta * (torus(beta, faces, beta * z).1 + torus(beta, faces, -beta * z).1);
        let quad = (0..2048).map(|i| g((i as f64 + 0.5) / 2048.)).sum::<f64>() / 2048.;
        assert!((quad - exact).abs() < 1e-7);
        let vals = (0..PANELS)
            .map(|p| {
                (0..8)
                    .map(|j| (EDGE[j + 1] - EDGE[j]) * g(ds[&("confirm".into(), j, p)]))
                    .sum::<f64>()
            })
            .collect::<Vec<_>>();
        let se = (cov(&vals, &vals) / PANELS as f64).sqrt();
        println!("torus_beta_{beta}_faces_{faces}\texact={exact:.10}\tdense={quad:.10}\trandomized={:.10}\tse={se:.10}",avg(&vals));
    }
    let ok = Pilot {
        v: [100.; 8],
        shape: 0.003,
    };
    let bad = Pilot {
        v: ok.v,
        shape: 0.012,
    };
    assert!(choose(&ok, [5000., 5000.], 50000.).is_some());
    assert!(choose(&ok, [5000., 5000.], 10.).is_none());
    assert!(choose(&bad, [5000., 5000.], 50000.).is_none());
    println!("synthetic_power_time_and_shape_gates\tpass");
}
fn main() {
    let a: Vec<_> = env::args().collect();
    let ds = draws(&a[2]);
    match a[1].as_str() {
        "pilot-jobs" => manifest(&jobs(&ds, "pilot", [20000; 8], 0)),
        "control" => control(&ds),
        "gate" => {
            let pilot = estimate_pilot(Path::new(&a[3]), &ds);
            let success = d6_ok(&a[4]);
            let speed = [
                a[5].parse::<f64>().unwrap() * 0.90,
                a[6].parse::<f64>().unwrap() * 0.90,
            ];
            let available = a[7].parse::<f64>().unwrap() - 900.;
            println!("D6_pass\t{success}\nshape_se\t{:.10}\nspeed_discounted\t{:.4}\t{:.4}\nseconds_available_after_reserve\t{available:.2}",pilot.shape,speed[0],speed[1]);
            println!(
                "K_undiscounted\t{:.8}",
                BETA * 2_f64.sqrt()
                    * (0..8)
                        .map(|j| (EDGE[j + 1] - EDGE[j]) * pilot.v[j].sqrt())
                        .sum::<f64>()
            );
            if let Some(s) = choose(&pilot, speed, available).filter(|_| success) {
                println!("decision\tGO\nretained_updates\t{}\nprojected_SE\t{:.10}\ndesktop_panels\t{}\ndiscounted_seconds\t{:.2}\t{:.2}\nlengths\t{}",s.total,s.stat_se,s.panels,s.sec_a,s.sec_b,s.n.map(|n|n.to_string()).join(","));
            } else {
                println!("decision\tNO_GO");
            }
        }
        "confirm-jobs" | "confirm-analysis" => {
            let r = fs::read_to_string(&a[3]).unwrap();
            let kv: BTreeMap<_, _> = r.lines().filter_map(|l| l.split_once('\t')).collect();
            assert_eq!(kv["decision"], "GO");
            let n: [usize; 8] = kv["lengths"]
                .split(',')
                .map(|x| x.parse::<usize>().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            let d = kv["desktop_panels"].parse::<usize>().unwrap();
            let js = jobs(&ds, "confirm", n, d);
            if a[1] == "confirm-jobs" {
                manifest(&js)
            } else {
                confirmation(Path::new(&a[4]), js, d)
            }
        }
        _ => panic!("expected control, pilot-jobs, gate, confirm-jobs, or confirm-analysis"),
    }
}
