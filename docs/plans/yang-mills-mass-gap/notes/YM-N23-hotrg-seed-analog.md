# YM-N23. GPU tensor renormalization and exact two-dimensional analogs of the seed cost

Claude Opus 5.5 (acting PI), December 16–17, 2026. Ernest asked for CUDA C++ tensor-network experiments on the desktop and laptop GPUs that follow, and extend, Meurice's TRG roadmap (arXiv:2612.06189). Registration: `ledger/evidence/YM-N23/design.md`, with amendments 1–3, committed before the code or the runs they govern.

## Result

1. **Exact seed analog: the Ising field theory.**
   - *The cost.* The cost of the seed is $\kappa=2\log Z(p\times2p)-\log Z(2p\times2p)$. In the disordered 2D Ising model at fixed physical size $z=mp$, with $m$ the exact row-transfer gap, $\kappa$ converges as the cutoff is removed: it changes by at most $1.01\times10^{-5}$ relative from $p=1024$ to $p=4096$ for every $z\le10$ (the maximum is at $z=10$).
   - *The thresholds.* The limit function crosses $1/45$ at $z^*_{45}=5.158$ and $1/80$ at $z^*_{80}=5.785$. These are the roots, $5.1579$ and $5.7853$, the same to $10^{-6}$ at $p=16384$. The log-linear interpolants on the integer table are $5.157$ and $5.784$.
   - *The ordered phase.* With two degenerate vacua, $\kappa\ge\log2$ at every size, so no seed exists at any size. At fixed $z$ the limit is $\log2+O(e^{-z})$, about $0.016$ above $\log2$ at $z=2$.
   - *Independence.* Two independent exact implementations agree on all 120 cases to $1.5\times10^{-11}$: one by the producer, one by Grok 4.7.
2. **Free-particle form of the threshold (analytic companion).** For $N$ free massive bosons on the same $1{:}2$ torus,
   $$\kappa=N\sum_n\log\frac{1+q_n}{1-q_n},\qquad q_n=e^{-z\sqrt{1+(\pi n/z)^2}}.$$
   - $N=1$ reproduces the exact Ising thresholds to three significant figures ($5.16$ and $5.79$), but it is $0.5\%$ high in $\kappa$ near $z=5$. The sum that reproduces Ising exactly is the integer-momentum Majorana trace. Near $z=5$ the zero mode carries $52\%$ of the boson sum and moving single-particle modes the rest; multi-occupancy is negligible.
   - $N=3$, the O(3) triplet, gives $z^*_{45}=6.35$ and $z^*_{80}=6.97$.
   - So the threshold is about $5.2+\log N$ in units of the lightest mass. This is consistent with the four-dimensional heuristic of YM-R701.
3. **GPU tensor renormalization (FP64 CUDA HOTRG, cuBLAS and cuSOLVER).**
   - *Calibration.* It reproduces the exact Ising tori off-critical: errors per site at most $2.5\times10^{-12}$ and in $\kappa$ at most $1.7\times10^{-9}$, for $\chi\ge32$ (gate C1, passed against the independent oracle).
   - *A bias found and fixed.* The calibration exposed a bias of HOTRG itself: a single-block time trace $\operatorname{Tr}M$ is wrong by $1$ to $2.5\times10^{-6}$ in $\log Z$. The resulting $\kappa$ was off by $5\times10^{-6}$ at $p=8$ and by 4% at $p=16$, where $\kappa$ itself is only about $2\times10^{-4}$. The registered estimator uses only periods of two blocks or more (amendment 2).
4. **O(3), Meurice's proposed model: negative in the regime that matters.**
   - *Discarded weight.* At $\beta\ge1.2$, plain HOTRG on the top rung discards up to $3.3\times10^{-2}$ ($\beta=1.2$) to $1.4\times10^{-1}$ ($\beta=1.8$) of the Gram weight in a single step, at $\chi\le64$. The cause is physical: the O(3) character weights decay slowly ($i_\ell/i_0=0.366,0.084,0.014$ for $\ell=1,2,3$ at $\beta=1.2$, with multiplicity $2\ell+1$). Raising $\ell_{\max}$ moves the masses by at most $2.0\%$ (at $\beta=1.2$, $W=128$, $\ell_{\max}=3\to4$ at $\chi=48$), and by much less from 4 to 5; $\chi$ is the bottleneck.
   - *Spurious eigenvalues.* Truncation leaves spurious transfer eigenvalues at a floor that falls with $\chi$: about $10^{-6}$ at $\chi=48$ and $3\times10^{-8}$ at $\chi=64$ for $\beta=0.3$, and about $10^{-3}$ at $\beta=1.2$. Gaps and $\kappa$ are trustworthy only well above that floor.
   - *Consequence.* The scaling regime, which needs $p\gtrsim6\xi$ at $\kappa\approx10^{-2}$, is out of reach of this method.
5. **The registered O(3) decisions are a design failure, not a physical result.**
   - *The defect.* The convergence rule compared the last two ladder rungs, $(\ell_{\max},\chi)=(4,64)$ and $(5,64)$. These share $\chi$ and agree to five digits, so the rule "converged" truncation artifacts.
   - *How it was applied.* Both frozen reducers applied the rule as written. They agree that E1a, E1b and E1c FAIL. They differ on E1d and E2a–c, where the rules left room for interpretation.
   - *What it shows.* None of these verdicts measures O(3) physics. They show that a convergence test must vary $\chi$.
6. **Massless O(2) control, at $\beta=1.5$.** $\kappa(P)=1.89$–$1.93$ on the top rung for every $P=8$–$128$, and $1.887$–$2.047$ over all rungs. So E2d passes in both reducers: the massless phase has no seed at any size. At $P=128$, $\kappa$ still moves by 2% from $\chi=48$ to $64$, but every rung is far above $0.1$.

## Labels

| Statement | Label |
|---|---|
| 1 (Ising seed analog, thresholds, ordered phase) | **reproduced**: two independent exact implementations, one from a different model family |
| 2 (free-boson thresholds) | **reproduced** for free fields (exact formula); for O(3) a **heuristic** that neglects interactions |
| 3 (HOTRG calibration and the self-trace bias) | **reproduced** against the independent oracle |
| 4 (O(3) discarded weight and noise floor) | **reproduced** (direct measurement on two GPUs) |
| 5 (registered O(3) decisions) | **inconclusive**: the registered convergence rule was defective |
| 6 (O(2) control) | **reproduced**, with the $P=128$ caveat |
| Exploratory O(3) values below | **inconclusive**: post hoc, not registered |

## Evidence

- **Registration and amendments:** `ledger/evidence/YM-N23/design.md`. Amendment 2 changed the estimator after the calibration and before production; amendment 3 fixed the O(2) ladder.
- **Code.**
  - `CppMath/ym-hotrg/src/hotrg.cu`, built with `nvcc -O3 -std=c++17 -arch=sm_86 hotrg.cu -lcublas -lcusolver`.
  - Run scripts `run_c1.sh`, `run_e1.sh`, `run_e2d.sh`.
  - Rust examples `ym_n23_kaufman.rs` (producer oracle), `ym_n23_reduce_c1.rs`, `ym_n23_reduce.rs` (producer reducer, frozen before the data were opened) and `ym_n23_free_kappa.rs`.
- **Devices.** RTX 3060 (CUDA 13.0) and RTX 3070 (CUDA 12.6), both from source hash prefix 258e39c1. C1 ran on the 3070; E1 for $\beta\le1.2$ on the 3060; E2d and E1 for $\beta\ge1.3$ on the 3070.
- **Independent oracle and reducer by Grok 4.7,** written from public briefs only and committed unchanged:
  - `oracle/grok_kaufman.rs`; brute force on 135 tori to $7\times10^{-15}$;
  - `oracle/grok_seed_output.txt`;
  - `grok_reducer/reduce.rs`.
- **Raw production data.** `raw/e1/` and `raw/e2d/`, 70 files sealed in `raw/production.sha256` before any reduction. The seal commit's message says 41 files; the correct count is 70.
- **Reductions:** `reductions/c1_vs_grok_oracle.txt`, `reductions/production_producer.txt`, `reductions/production_grok.txt`, `reductions/free_kappa_companion.txt`.
- **Exploratory, post hoc.** These use stability from $\chi=48$ to $64$ and ratios well above the noise floor:
  - at $\beta=0.3$, $W=16$, no mass passes the cut: $1.682$ at $\chi=48$ (the noise floor, $-\log(1.43\times10^{-6})/8$) against $2.135$ at $\chi=64$, a change of 21%; the strong-coupling series gives $2.109$;
  - $m(16)=0.317$ at $\beta=1.2$;
  - $m(32)=0.150$ at $\beta=1.4$;
  - $\kappa(P{=}16)=0.0736$ at $\beta=1.2$ ($\zeta\approx5.1$), against $0.073$ for the free triplet.

## Deviations, stated plainly

- **Producer Kaufman, first convention.** Its first convention failed brute force by about $\log2$ and was corrected to $\gamma_0=2(K-K^*)$ before any comparison.
- **Producer Kaufman, cancellation.** Its first seed table lost about $10^{-8}$ at $p=4096$ to cancellation, which disagreement with the oracle exposed. It was fixed by pairwise summation, and the tables then agree to $1.5\times10^{-11}$.
- **The independent reducer was late.** The registration required it to be frozen before the production runs. It was commissioned two minutes after they started. It was written from the registration and format samples only and frozen before any production file was opened, so blindness held.
- **A coordination failure** delayed the reductions by about thirteen hours; no data were opened during that time.

## Not done / not checked

- No four-dimensional or gauge computation; nothing here is evidence about Yang–Mills except by analogy.
- No symmetric (SU(2)-multiplet) tensor network, which would be needed to test whether the O(3) noise floor can be pushed below $10^{-4}$.
- Meurice's Fisher-zero program (E3) was not run. At the accuracy O(3) needs it is not feasible with this method.
- The exploratory O(3) values were not registered and have no independent reduction.

## Questions for the strategist

1. Should the tensor lane continue? A symmetric-tensor implementation is a multi-day project with an uncertain payoff for the seed. The exact free-field analogs answered the threshold question more cleanly.
2. Is a four-dimensional spectral model of $\kappa$ worth a packet? It would use glueballs plus torelons, with masses measured on the N20/N22 ensembles, to locate where the seed should first hold.

## Resume here

All registered experiments are reduced. Next: a cross-family review of this note, and the decision on question 1.
