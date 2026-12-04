# Thermal errors in one Wilson spectral basis

**Kernel-checked.** Fix a finite original Wilson quadrature and the particular normalized spectral basis used for its rectangle test. Let $u$ be the complete excited weight at the full period. The following bounds now use the original periodic observations and exactly the same elementary coordinates as the coherent-sum estimate.

| Vacuum entry | Original comparison | Upper bound for squared error |
|---|---|---|
| Single-source diagonal entry | Periodic mean of the same source | $u$ times the real periodic pair with that source on both banks |
| Ordered pair of ground columns with $t$ intervening steps | Periodic two-source moment at $t$ | $u$ times the real chronological reflected four-source moment |

The fit equalities of `native_mean_error` and `native_pair_error` express the full period as twice an integral half-period made from the source widths and reflecting arcs. These estimates require an even period. The source of duration $d$ acquires a factor $c^d$ when the one-step kernel is multiplied by $c$. Every such factor cancels in the original trace ratios. In the pair, the covariance uses the chronological tour with the second source adjointed first. The distinguished label may occupy any basis position whose normalized eigenvalue is one. The R43 spectral margin and the R46 bounds can therefore be used with the very same basis and complete excited mass.

**Conjectured application.** The estimates hold for each fitted geometry before a limit. Convergence of the reflected observables and a vanishing full thermal weight are needed to make the errors disappear. The former has matched source results in R44. The latter is conditional on the rectangle estimate from R43. A uniform bare-trajectory seed remains open.

From the plan directory run `python3 ledger/evidence/YM-R46/verify.py <built-pinned-checkout>`. The offline Lean 4.32 replay checks 97 declarations from the pinned Wilson and finite-matrix developments. [Kernel receipt](../ledger/evidence/YM-R46/lean-audit.txt).
