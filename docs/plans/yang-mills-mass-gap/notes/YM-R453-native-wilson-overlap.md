# YM-R453. Global active-mask overlap on native Wilson fields

The registered SU(2) Wilson acquisition used two CUDA devices and
separate seeds, with eight trajectories for each shape and coupling.
The primary sparse primal reducer and the independently authored
Grok 4.7 inactive dual reducer agreed on every registered small-cell
classification. The native acquisition pins are listed in
`ledger/evidence/YM-R453/`.

| Cell | Shape | Beta | Joint exact checks | Compatible harmonic fraction |
|---|---|---:|---:|---:|
| 0 | 4 × 4 × 4 × 4 | 0 | 256/256 | 1 |
| 1 | 2 × 2 × 2 × 2 | 0.5 | 1,024/1,024 | 0.9941368 |
| 2 | 4 × 4 × 4 × 4 | 2.3898 | 1,024/1,024 | 0 |
| 3 | 6 × 12 × 12 × 12 | 2.3235 | 0/128 | [0, 0.9980469] |

Cell 3's last column is the registered plane-only empirical bound.
The original sparse primary did not discharge any of the 128 jointly
required exact checks within its registered budget. Both reducers
observed one pure-plane witness in each ensemble over 512 sampled
masks. The G6 prediction remains unresolved under the primary gate.
Any packed replay is a separate solver validation on the sealed
inputs and leaves this result in place.

Activity fractions averaged over each ensemble were zero in Cell 0,
(0.20644124, 0.21415202) in Cell 1,
(0.87926229, 0.87623596) in Cell 2 and
(0.85858729, 0.85856462) in Cell 3. In Cell 2 the exact alternate
solver confirmed incompatibility even on every nonwitness frame.
The small-cell performance predictions passed. A global overlap
calculation at Cell 2 has no observed successful draw from these
chains. R83j already shows that local staged flips have overlap
bounded below independent of total sheet area per stage.

The rows describe the acquired, correlated trajectories under the
declared burn and stride. No equilibrium confidence interval,
twist partition ratio, physical seed decision, or claim about
N22 follows from these samples. Raw fields and hardware logs are
kept outside the repository.
