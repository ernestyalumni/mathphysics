# Independent check (not registered) of two model parts of `dispersion_fit predict` at E_T = 1.32, L = 12, tau = 6:
# excited Nambu-Goto strings with the continuum transverse tower (MA), and the two-flux diagonal strings (MA).
BEGIN {
  pi = 3.14159265358979323846; L = 12; tau = 6; et = 1.32; NMAX = 60
  c = 2 * pi / 3
  sigma = (c + sqrt(c * c + 4 * L * L * et * et)) / (2 * L * L)
  # partitions into two colors
  for (n = 0; n <= NMAX; n++) p[n] = 0
  p[0] = 1
  for (col = 0; col < 2; col++) for (k = 1; k <= NMAX; k++) for (n = k; n <= NMAX; n++) p[n] += p[n - k]
  strings = 0
  for (q1 = 0; q1 < L; q1++) for (q2 = 0; q2 < L; q2++) {
    f1 = (q1 < L - q1) ? q1 : L - q1; f2 = (q2 < L - q2) ? q2 : L - q2
    pp = (2 * pi * f1 / L) ^ 2 + (2 * pi * f2 / L) ^ 2
    for (a = 0; a <= NMAX; a++) for (b = 0; b <= NMAX - a; b++) {
      if (a + b == 0) continue
      r2 = et * et + 4 * pi * sigma * (a + b) + (2 * pi * (a - b) / L) ^ 2
      strings += 3 * p[a] * p[b] * exp(-tau * sqrt(r2 + pp))
    }
  }
  d2 = sqrt(2 * (L * sigma) ^ 2 - c * sigma)
  two = 0
  for (k1 = 0; k1 < L; k1++) for (k3 = 0; k3 < L; k3++) {
    f1 = (k1 < L - k1) ? k1 : L - k1; f3 = (k3 < L - k3) ? k3 : L - k3
    two += 3 * exp(-tau * sqrt(d2 * d2 + 2 * (2 * pi * f1 / L) ^ 2 + (2 * pi * f3 / L) ^ 2))
  }
  printf "sigma = %.10f\nexcited strings g(6) part = %.6e\ntwo-flux g(6) part = %.6e\n", sigma, strings, two
}
