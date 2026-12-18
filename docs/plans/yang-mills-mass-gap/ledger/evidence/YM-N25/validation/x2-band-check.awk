# Independent check (not registered) of the band and glueball-tower parts of `dispersion_fit predict template 6 1.17 1.32 1.80`
# (continuum dispersion), summing over all 1728 (or 144) momenta directly; L = 12, tau = 6.
function fold(k) { return (k < L - k) ? k : L - k }
BEGIN {
  pi = 3.14159265358979323846; L = 12; tau = 6; m0 = 1.17; et = 1.32; me = 1.80
  g0 = 0; tow2 = 0; star = 0; ps = 0
  for (a = 0; a < L; a++) for (b = 0; b < L; b++) for (c = 0; c < L; c++) {
    pp = (2 * pi * fold(a) / L) ^ 2 + (2 * pi * fold(b) / L) ^ 2 + (2 * pi * fold(c) / L) ^ 2
    g0 += exp(-tau * sqrt(m0 * m0 + pp))
    if (a + b + c > 0) tow2 += 5 * exp(-tau * sqrt(me * me + pp))
    star += exp(-tau * sqrt((1.05 * me) ^ 2 + pp))
    ps += exp(-tau * sqrt((1.10 * me) ^ 2 + pp))
  }
  tor = 0
  for (a = 0; a < L; a++) for (b = 0; b < L; b++) tor += 3 * exp(-tau * sqrt(et * et + (2 * pi * fold(a) / L) ^ 2 + (2 * pi * fold(b) / L) ^ 2))
  printf "0++ band %.6e\ntorelon band %.6e\nE++ at rest %.6e\n2++ at rest (3) %.6e\n2++ moving %.6e\n0++* %.6e\n0-+ %.6e\n", g0, tor, 2 * exp(-tau * me), 3 * exp(-tau * me), tow2, star, ps
}
