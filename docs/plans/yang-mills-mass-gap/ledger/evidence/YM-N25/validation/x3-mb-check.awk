# Independent check (not registered) of the MB parts of `dispersion_fit predict template 6 1.17 1.32 1.80`:
# free lattice relation 4 sinh^2(E/2) = 4 sinh^2(r/2) + sum 4 sin^2(pi k / L), all momenta summed directly; L = 12, tau = 6.
function sinh(x) { return (exp(x) - exp(-x)) / 2 }
function asinh(x) { return log(x + sqrt(x * x + 1)) }
function elat(r, s) { return 2 * asinh(sqrt(4 * sinh(r / 2) ^ 2 + s) / 2) }
BEGIN {
  pi = 3.14159265358979323846; L = 12; tau = 6; m0 = 1.17; et = 1.32; me = 1.80; NMAX = 60
  tow2 = 0; star = 0; heavy = 0
  for (a = 0; a < L; a++) for (b = 0; b < L; b++) for (c = 0; c < L; c++) {
    s = 4 * sin(pi * a / L) ^ 2 + 4 * sin(pi * b / L) ^ 2 + 4 * sin(pi * c / L) ^ 2
    if (a + b + c > 0) tow2 += 5 * exp(-tau * elat(me, s))
    star += exp(-tau * elat(0.95 * me, s))
    heavy += 8 * exp(-tau * elat(1.25 * me, s))
  }
  cc = 2 * pi / 3
  sigma = (cc + sqrt(cc * cc + 4 * L * L * et * et)) / (2 * L * L)
  for (n = 0; n <= NMAX; n++) p[n] = 0
  p[0] = 1
  for (col = 0; col < 2; col++) for (k = 1; k <= NMAX; k++) for (n = k; n <= NMAX; n++) p[n] += p[n - k]
  str = 0
  for (q1 = 0; q1 < L; q1++) for (q2 = 0; q2 < L; q2++) {
    s = 4 * sin(pi * q1 / L) ^ 2 + 4 * sin(pi * q2 / L) ^ 2
    for (x = 0; x <= NMAX; x++) for (y = 0; y <= NMAX - x; y++) {
      if (x + y == 0) continue
      ng = sqrt(et * et + 4 * pi * sigma * (x + y) + (2 * pi * (x - y) / L) ^ 2)
      lo = et + 2 * pi * (x + y) / L
      r = (ng < lo) ? ng : lo
      str += 3 * p[x] * p[y] * exp(-tau * elat(r, s))
    }
  }
  printf "MB 2++ moving %.6e\nMB 0++* (= 0-+) %.6e\nMB 8 heavier %.6e\nMB excited strings %.6e\n", tow2, star, heavy, str
}
