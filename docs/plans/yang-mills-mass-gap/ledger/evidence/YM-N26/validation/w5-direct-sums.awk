# YM-N26 validation W5: every model part of `dispersion_fit predict <template> <n> <m0> <ET> <mE>` recomputed
# independently by summing over all L^3 (or L^2) momenta directly, for any side L (written for L = 14 and 16).
# Usage: awk -v L=14 -v tau=7 -v m0=1.1315 -v et=1.534720 -v me=1.8959 -f w5-direct-sums.awk
# Continuum parts (M0, MA): E^2 = rest^2 + sum_a (2 pi fold(k_a) / L)^2, fold(k) = min(k, L - k).
# MB parts: the free lattice relation 4 sinh^2(E/2) = 4 sinh^2(rest/2) + sum_a 4 sin^2(pi k_a / L).
# Strings: Nambu-Goto with (sigma L)^2 - (2 pi / 3) sigma = ET^2, levels N + N' <= 60, two-color partitions.
function fold(k) { return (k < L - k) ? k : L - k }
function sinh(x) { return (exp(x) - exp(-x)) / 2 }
function asinh(x) { return log(x + sqrt(x * x + 1)) }
function elat(r, s) { return 2 * asinh(sqrt(4 * sinh(r / 2) ^ 2 + s) / 2) }
function pc(k) { return (2 * pi * fold(k) / L) ^ 2 }
function pl(k) { return 4 * sin(pi * k / L) ^ 2 }
BEGIN {
  if (L == "" || tau == "" || m0 == "" || et == "" || me == "") { print "set L, tau, m0, et, me with -v"; exit 1 }
  pi = 3.14159265358979323846; NMAX = 60
  c = 2 * pi / 3
  sigma = (c + sqrt(c * c + 4 * L * L * et * et)) / (2 * L * L)
  for (n = 0; n <= NMAX; n++) p[n] = 0
  p[0] = 1
  for (col = 0; col < 2; col++) for (k = 1; k <= NMAX; k++) for (n = k; n <= NMAX; n++) p[n] += p[n - k]
  g0 = 0; tow2 = 0; star = 0; ps = 0; btow2 = 0; bstar = 0; bheavy = 0
  for (a = 0; a < L; a++) for (b = 0; b < L; b++) for (cc = 0; cc < L; cc++) {
    pp = pc(a) + pc(b) + pc(cc)
    s = pl(a) + pl(b) + pl(cc)
    g0 += exp(-tau * sqrt(m0 * m0 + pp))
    if (a + b + cc > 0) { tow2 += 5 * exp(-tau * sqrt(me * me + pp)); btow2 += 5 * exp(-tau * elat(me, s)) }
    star += exp(-tau * sqrt((1.05 * me) ^ 2 + pp))
    ps += exp(-tau * sqrt((1.10 * me) ^ 2 + pp))
    bstar += exp(-tau * elat(0.95 * me, s))
    bheavy += 8 * exp(-tau * elat(1.25 * me, s))
  }
  tor = 0; str = 0; bstr = 0
  for (q1 = 0; q1 < L; q1++) for (q2 = 0; q2 < L; q2++) {
    pp = pc(q1) + pc(q2)
    s = pl(q1) + pl(q2)
    tor += 3 * exp(-tau * sqrt(et * et + pp))
    for (x = 0; x <= NMAX; x++) for (y = 0; y <= NMAX - x; y++) {
      if (x + y == 0) continue
      ng = sqrt(et * et + 4 * pi * sigma * (x + y) + (2 * pi * (x - y) / L) ^ 2)
      free = et + 2 * pi * (x + y) / L
      str += 3 * p[x] * p[y] * exp(-tau * sqrt(ng * ng + pp))
      bstr += 3 * p[x] * p[y] * exp(-tau * elat((ng < free) ? ng : free, s))
    }
  }
  d2 = sqrt(2 * (L * sigma) ^ 2 - c * sigma)
  d3 = sqrt(3 * (L * sigma) ^ 2 - c * sigma)
  two = 0; three = 0; btwo = 0; bthree = 0
  for (k1 = 0; k1 < L; k1++) for (k2 = 0; k2 < L; k2++) {
    # two-flux: momenta (k1, -k1, k2); three-flux: (k1, k2, k3) with k1 + k2 + k3 = 0 mod L
    two += 3 * exp(-tau * sqrt(d2 * d2 + pc(k1) + pc((L - k1) % L) + pc(k2)))
    btwo += 3 * exp(-tau * elat(d2, pl(k1) + pl((L - k1) % L) + pl(k2)))
    k3 = (2 * L - k1 - k2) % L
    three += exp(-tau * sqrt(d3 * d3 + pc(k1) + pc(k2) + pc(k3)))
    bthree += exp(-tau * elat(d3, pl(k1) + pl(k2) + pl(k3)))
  }
  printf "L = %d, tau = %s, sigma = %.10f\n", L, tau, sigma
  printf "0++ band %.6e\ntorelon band %.6e\nE++ at rest %.6e\n2++ at rest (3) %.6e\n", g0, tor, 2 * exp(-tau * me), 3 * exp(-tau * me)
  printf "MA 2++ moving %.6e\nMA 0++* %.6e\nMA 0-+ %.6e\nMA excited strings %.6e\nMA two-flux %.6e\nMA three-flux %.6e\n", tow2, star, ps, str, two, three
  printf "MB 2++ moving %.6e\nMB 0++* (= 0-+) %.6e\nMB 8 heavier %.6e\nMB excited strings %.6e\nMB two-flux %.6e\nMB three-flux %.6e\n", btow2, bstar, bheavy, bstr, btwo, bthree
}
