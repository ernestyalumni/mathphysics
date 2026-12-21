# YM-SUSY5r. Registration of the exact checks

Written and committed before `susy5r_checks.rs` was compiled. Exact
rational arithmetic (checked 128-bit integers, overflow aborts), standard
library only, one core, `nice -n 19`, address cap 524288 KiB, expected run
time under one second. No random input and no floating point.

Pass rule: every check below holds exactly, and every negative control
fails in the stated way. A failed check is reported as such and is not
rerun with a changed statement without a dated note here.

- **A. Spin-two weight (SUSY3 section 2).** The full projection \(\Pi\)
  (normalized antisymmetrization, then removal of trace and three-form) is
  applied to each basis tensor, and the massive spin-two projector supplies
  the polarization sum. Six timelike momenta, not only along one axis.
  - A1: \(\sum_{I,Q}|D_I|^2=(3K+s+K^2/s)/2\).
  - A2: on transverse traceless tensors \(\Pi\) removes nothing.
  - A3: \(W/(s\omega^4)=2+y-y^2/2\in[2,5/2]\), \(y=s/\omega^2\).
  - A4: \(\Pi\) kills \(k_\alpha(k_\beta k_\gamma-sg_{\beta\gamma})\).
  - A5: the weight of \(T\) itself is
    \(\tfrac73s^2+2sK+\tfrac23K^2\ge\tfrac23\omega^4\).
  - A6 (control): for the non-traceless amplitude
    \(k_\beta k_\gamma-sg_{\beta\gamma}\) the raw curl is not zero.
- **B. Free two-particle densities.** Back-to-back massless pairs at rest,
  averaged with the 14-point rule that is exact through degree 5.
  - B1: scalar, traceless part equals \(c_S\) times the spin-two projector,
    \(c_S=\tfrac{8}{15}\omega^4\).
  - B2: Maxwell, polarization-summed, \(c_M=\tfrac{32}{5}\omega^4\), so
    \(c_M/c_S=12\).
  - B3 (control): the same average with the cube points removed is not
    isotropic.
- **C. Exponents of the iteration (SUSY2 section 2, SUSY4).** For
  \(\alpha\in\{5/4,3/2,2,3,4\}\), \(p=\alpha/(1+\alpha)\).
  - C1: \(4p/(2p-1)=4\alpha/(\alpha-1)\) and
    \(8p/(2p-1)=8\alpha/(\alpha-1)\).
  - C2: with \(\kappa=4\alpha/(\alpha-1)\), \(\lambda=8\alpha/(\alpha-1)+1\)
    the nonlinear exponents of \(L\) and \(2^n\) are \(0\) and negative, and
    a finite integer \(N\) makes both tail exponents negative.
  - C3: \(\alpha=3/2\) gives \(\kappa=12\) and the threshold \(24\) for
    \(\lambda\).
  - C4 (control): at \(\alpha=1\) the exponent of \(2^n\) is \(8p>0\) plus
    nothing proportional to \(\lambda\), so no \(\lambda\) closes.
- **D. Block weights (SUSY5 section 2).** For \(0\le n,k\le40\),
  \(0\le l\le2\), \(0\le m\le4\).
  - D1: \((1+n)^l(1+\max(n,k))^m\le(1+k)^{l+m}(1+|n-k|)^{l+m}\).
  - D2 (control): with \((1+k)^l\) in place of \((1+k)^{l+m}\) the
    inequality fails for some \(m>0\).
- **E. Measure form (SUSY4).** Atomic measures at \(2^{-j}\), \(0\le j\le20\).
  - E1: \(M(2^{-j})\le\varepsilon4^{-j}\) for all \(j\) implies
    \(\rho_2((0,2^{-j}])\le4\varepsilon2^{-j}\), tested on the extremal
    choice of atoms.
  - E2: \(M(u)\le u\,\rho_2((0,u])\).

**Note, December 21, 05:53 UTC.** The first run (source at 1c7a8999b)
aborted on its own guard \(s>0\) before any check was evaluated: the sample
momentum \((7,2,3,6)/5\) is null, an input error of the reviewer. It was
replaced by \((8,2,3,6)/5\). No statement or pass rule changed.
