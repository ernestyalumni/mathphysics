use num_rational::Ratio;
type Fraction = Ratio<i128>;

// For this ten-site graph the integer minors and their cross products fit in i128.
fn determinant(mut a: Vec<Vec<i128>>) -> i128 {
    let n = a.len();
    let mut previous = 1;
    for i in 0..n - 1 {
        let pivot = a[i][i];
        assert!(pivot > 0);
        for j in i + 1..n {
            for k in i + 1..n {
                let cross = a[j][k] * pivot - a[j][i] * a[i][k];
                assert_eq!(cross % previous, 0);
                a[j][k] = cross / previous;
            }
        }
        previous = pivot;
    }
    a[n - 1][n - 1]
}

fn variance(axis: Option<usize>) -> Fraction {
    let mut l = vec![vec![0; 10]; 10];
    let mut bond = |x: usize, y: usize, sign: i128| {
        l[x][x] += 1;
        l[y][y] += 1;
        l[x][y] -= sign;
        l[y][x] -= sign;
    };
    for col in 0..5 {
        bond(col, col + 5, 1);
        if col < 4 {
            bond(col, col + 1, 1);
            // On the bottom rail Ad(i),Ad(j) fix axes 0,1 respectively.
            let negative = axis.is_some_and(|a| a != col % 2);
            bond(col + 5, col + 6, if negative { -1 } else { 1 });
        }
    }
    if axis.is_none() {
        // Ground site 9 to remove the constant zero mode, away from both charges.
        l.pop();
        for row in &mut l {
            row.pop();
        }
    }
    let before = determinant(l.clone());
    // Matrix determinant lemma with d = e_0 - e_4.
    l[0][0] += 1;
    l[4][4] += 1;
    l[0][4] -= 1;
    l[4][0] -= 1;
    Fraction::new(determinant(l) - before, before)
}

pub fn evaluate() {
    let free = variance(None) * 3;
    let field = [0, 1, 2].map(|a| variance(Some(a)));
    let rho: Fraction = field.iter().sum();
    println!(
        "ladder free={} axes={},{},{} field={} gain={}/kappa",
        free,
        field[0],
        field[1],
        field[2],
        rho,
        (free - rho) / 2
    );
}
