# A linear winding test for the original Wilson starting box

**Kernel-checked finite theorem.** For the center difference table of R61 let each of its three coordinate signs have the same mean $r$. This follows for the equilibrium Wilson observable from spatial permutation symmetry on the cubic slice. Any nonzero bit shift flips at least one coordinate. Write $v_x=\sqrt{p_x}$ and $w_x=v_{x\oplus d}$. The coordinate sign $f$ has mean $r$ under $v^2$ and $-r$ under $w^2$. Cauchy–Schwarz on $f(v-w)$ and $v+w$ gives $4r^2\le4(1-\langle v,w\rangle^2)$. Averaging over all shifts, with the zero shift contributing one, gives $P_c\le1-7r^2/8$. Consequently the short-side seed requires $|r|\le0.158482545\ldots$ using the [compact full-link binning composition](../ledger/evidence/YM-O08-binning/README.md) and the paper flip and null-tie steps discussed in R49 and R61. Averaging the three measured correlations estimates $r$ directly. The proof requires equality of the true means; individual sampled directions can differ. [Seven-shift proof](../ledger/evidence/YM-R62/SevenShifts.lean) · [Nine-declaration audit](../ledger/evidence/YM-R62/lean-audit.txt).

**Exploratory statistics.** Earlier single-direction data motivated this witness. Twelve new independent Markov chains on the primary $n=4,\ \beta=2.4$ cell gave $r=0.181254$, standard error $0.003789$, and 95% Student interval $[0.172914,0.189594]$. The three direction means were $0.180176,0.179565,0.184021$. Hot starts exceeded cold starts by $0.009616$. The interval lies above the necessary threshold and reproduces the R61 flag with a linear observable on separate random streams. Both tests concern one finite box. A larger starting length is allowed by the continuum criterion. [Preregistration](../ledger/evidence/YM-R62/design.md) · [Reduction](../ledger/evidence/YM-R62/reduce.py).

## Registered neighboring couplings

Both $n=4$ neighboring cells had 12 complete chains and use individual,
exploratory 95% Student intervals. At $\beta=2.35$, the mean was 0.111823
(SE 0.001586), interval [0.108333, 0.115313], direction means
(0.113525, 0.108032, 0.113912), and hot-minus-cold −0.000610. The cell did not flag.
At $\beta=2.50$, the mean was 0.318339 (SE 0.005182), interval
[0.306933, 0.329746], direction means (0.324239, 0.315369, 0.315409),
and hot-minus-cold −0.005792. The cell flagged. These intervals have no
simultaneous coverage claim.
