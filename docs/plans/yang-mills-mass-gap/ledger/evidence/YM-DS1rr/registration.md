# YM-DS1rr registration: independent exact recheck of the Z2 hereditary plaquette certificate

Reviewer: Claude Opus 5.5, tracker name `claude-opus55-rrev`. Reviewed commit `ec8c7217` (note `notes/YM-DS1r-exact-hereditary-control.md`; registration `f982b011`; checker `68c6e47d`). Committed before my program exists. I have read the reviewed note, its registration and its output file (for the weights and the per-row sums, which the comparison needs); I have not read the checker `hereditary.cpp` and will read it only after my run.

## Model, from the definitions of YM-DS1 (E1, E2, E6) and YM-W4 (E4)

Four-dimensional Z2 gauge theory with weight $\exp(\beta\sum_p\sigma_p)$ at $e^{2\beta}=47/40$. Gauge W4F: the fifteen period-two link classes of YM-W4 E4 are fixed to $+1$; a class is $4(x_0+2x_1+4x_2+8x_3)+\mu$ (this reading reproduces the class list of the output: the missing indices 0–3, 12, 14, 22, 23, 25, 39, 41, 49, 53, 56, 62). Blocks: the free links $B_p$ of every plaquette $p$, weight one each, six per link. For a free link $k$ and a plaquette $p\not\ni k$ the hereditary coefficient is the maximum over nonempty $Q\subseteq B_p$ of $\sup W_1^{d_w}/w_k$ between the laws of $\sigma_Q$ given two boundaries that differ only at $k$; $d_w=\sum_{i\in Q}w_i[\sigma_i\ne\sigma'_i]$. The law of $\sigma_Q$ has the exponent $\beta(s\prod_{i\in Q}y_i+\sum_ih_iy_i)$: $s=+1$ if $Q=B_p$ and $s=\pm1$ otherwise; $h_i$ is the sum of the five other plaquette signs of $i$. Each such sign is $+1$ when the other three links of that plaquette are fixed, is flipped by $k$ when the plaquette contains $k$, and is otherwise treated as a free sign (a superset of the boundary data).

## Method, chosen to differ from the reviewed checker where I can

- Lattice: periodic side eight (the reviewed note uses side four); every class represented by its link nearest the center.
- Geometry checks: 49 free classes; six plaquettes and eighteen partner incidences per link; free-partner histogram $10{:}1,11{:}6,12{:}5,13{:}13,14{:}11,15{:}13$ per class; the number of pairs $(k,p)$ with a free partner of $k$ in $p$, total and per row, against 2604 and the row counts of the reviewed output; and the two structural facts the field model uses (the other plaquettes of an active link meet the central plaquette only in that link and contain no other link of $B_p$; $k$ lies in at most one other plaquette of each active link), asserted for every case.
- Exact arithmetic with my own fixed-width unsigned integers (512 bits, standard library). Weights $47^{(M+E)/2}40^{(M-E)/2}$, $M=5|Q|+1$; integer supplies $A_yZ'-A'_yZ$.
- $W_1$ by successive shortest paths on the weighted hypercube with exact flows, then an **exact dual certificate**: potentials from a final Bellman–Ford on the residual graph, checked feasible, and the dual value checked equal to the primal cost. So each value is the exact $W_1$, not only an upper bound. A failed dual check is reported and the primal (feasible) cost is still used as an upper bound.
- Each block coefficient rounded up to a multiple of $10^{-12}$ (the reviewed checker uses $10^{-10}$), summed per row, compared with $6\cdot10^{12}$.
- All $2604$ pairs and all combinations of the boundary data, with a cache keyed by the sorted triples (field before, field after, weight) and the central sign.
- Bit widths asserted at run time: every weight below $2^{117}$, every normalizer below $2^{121}$, every supply below $2^{242}$, every cost below $2^{300}$.

## Decision rule and predictions

PASS of the certificate if every row sum is below $6\cdot10^{12}$ (in units of $10^{-12}$) and every transport is feasible; the dual checks decide whether the values are exact. Agreement with the reviewed output: for each row, my sum divided by 100 is at most the reviewed upper sum and exceeds it by no more than the number of blocks of that row times one unit of $10^{-10}$ in the other direction.

Predictions: all geometry checks pass; every dual check closes (the values are exact optima); the maximum row ratio is $0.98720942\ldots$ at class 13, equal to the reviewed $59232565708/6\times10^{10}$ to within its rounding ($\le62\times10^{-10}$); all rows agree in the sense above. Run time below ten minutes on one core.
