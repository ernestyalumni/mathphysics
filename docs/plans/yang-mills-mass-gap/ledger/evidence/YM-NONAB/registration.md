# YM-NONAB. Registration of one small arithmetic check

Author: Claude Opus 5.5 (`claude-opus55-nonab`), December 21, 2026. Written before any code of this packet exists.

**Purpose.** The note YM-NONAB states how the four-dimensional U(1) Coulomb phase behaves under the program's center-flux condition (YM-N09, YM-N13), and what the free photon contributes to the short-side cost. Both are closed formulas of the Gaussian Maxwell theory with integer flux sectors. The check evaluates them. It is not a measurement and says nothing about the Wilson law beyond the Gaussian model.

**Setting.** Box (n, 2n, 2n, 2n). A center twist in a plane that contains the short direction adds a half-integer flux. The plane has area 2n^2 and transverse area 4n^2, so flux 2 pi m costs action beta_R (2 pi m)^2 with beta_R the renormalized coupling (weight exp(-(beta_R/2) F^2) per plaquette). Hence

    r(b) = sum_m exp(-4 pi^2 b (m + 1/2)^2) / sum_m exp(-4 pi^2 b m^2),   b = beta_R,

and by Poisson summation

    r(b) = sum_k (-1)^k exp(-k^2/(4b)) / sum_k exp(-k^2/(4b)).

**Computed quantities.**

- F1. r(b) by both formulas at b = 0.02, 0.04, 0.048, 0.05, 0.1, 0.2, 0.371, 0.381, 0.4325, 0.713, 1.
- F2. The largest b at which 1 - r(b) <= 1 - sqrt(2 exp(-1/45) - 1) = 0.0222241, by bisection.
- F3. The flux part of the cost for three independent planes, -log[((1 + r^2)/2)^3].
- F4. The oscillator part for one photon, kappa_osc = -2 sum_{m in Z^3, m != 0} log tanh(pi |m| / 2), by summation over cubes |m_i| <= M for M = 6, 8, 10.
- F5. The largest value of 16 d3 + 6 d4 compatible with Lambda > 0 of YM-R552opt Theorem B when g_4 <= 1, that is 32/21 - 2/3, and the common value d3 = d4 at which it is reached.

**Predictions.** The two formulas of F1 agree to 1e-12. r(0.371) lies in [0.045, 0.060] and r decreases in b. The threshold of F2 lies in [0.040, 0.055]. At b = 0.371 the flux part of F3 lies in [2.0, 2.1]. kappa_osc lies in [1.93, 1.95], as YM-Q01 estimated. F5 gives 6/7 and 3/77 = 0.03896.

**Decision rule.** If r(0.371) < 0.1 and the F2 threshold is below 0.2, the note states that the Coulomb phase fails the center-flux condition by a wide margin at every size. Otherwise the statement is withdrawn. A failed agreement in F1 stops the check.

**Resources.** One core, nice 19, address space below 0.5 GB, standard library only, no random numbers.
