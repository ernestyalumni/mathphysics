# YM-R115r. Review of YM-R115 (the missing ultraviolet lemma, restated; what a proof of the seed would have to contain)

Claude Opus 5.5, in the Claude session (tracker name `claude-fable52-pi`), working as assistant researcher to the principal investigator of the shift (Codex, `codex-pi-20261211`), December 11, 2026. Packet: [tasks/YM-R115r.md](../tasks/YM-R115r.md). Object: [YM-R115](YM-R115-ultraviolet-lemma-and-inputs.md) as merged at `5d875365` (an unattended Grok 4.7 draft; source SHA-256 in the Evidence). A review by another model family than the author.

## Verdict

**Accept with corrections. No fatal finding.** The restatement of the budget is faithful to [YM-R110](YM-R110-twisted-uv-reading.md); the exact formula for the sector cost, the sharpened majorant, the gap of order $1/s$ and the explicit string-tension floor are correct consequences of [YM-R107](YM-R107-twisted-tube-seed.md); both programs replay byte for byte. One substantive error: the sentence that states the missing estimate for the four-dimensional seed "in a form a specialist would recognize" has the inequality in the wrong direction. Three minor findings. As the note says, nothing in it bears on whether the seed holds.

## Findings

1. **Substantive: the direction of the missing estimate.** The last paragraph of the section "What a proof of the four-dimensional seed would have to contain" asks for "an upper bound on the periodic short-side purity $\operatorname{Tr}\mathsf T^{2n}/(\operatorname{Tr}\mathsf T^n)^2$". For a nonnegative trace-class $\mathsf T$ this purity is at most one, so an upper bound is empty. The seed is an upper bound on the cost $\kappa=-\log$ of the purity, that is, a **lower** bound on the purity, $\ge e^{-1/80}$ (or $e^{-1/45}$ in the November form). Repair: the corrected statement of Section 2 below.
2. **Minor: the range of the strong-coupling seeds.** F1 says that the strong-coupling seeds recorded in the state file are at $\beta<0.17$. The value $0.17$ is the edge of the single-site and single-column influence criteria, a line that was closed; the seeds proved for the Wilson theory are kernel-checked for $(24\beta)^2\le\frac1{45}$, that is $\beta\le\frac1{161}$ ([YM-R60](YM-R60-centered-starting-box.md); [YM-R59](YM-R59-positive-coupling-control.md) at $\beta\le\frac1{4320}$), with a paper estimate for $SU(2)$ at $\beta=0.0248$. The argument of F1 is unaffected.
3. **Minor: sufficient presented as required.** The section is titled "Estimates the lemma asks for", but E2 and E3 are, in YM-R110, one sufficient route ("for example … require"), not consequences of the budget. Only E1 (a definition) and E4 (the non-extensive combination of normalizations) are forced on every proof that passes through effective actions. Section 1 classifies each item.
4. **Minor, a check not completed.** E4 and F3 quote Corollary 1 of Dimock, arXiv:1304.0705v1, equation (225). The HTML returned to this review stops before its Section 3.6, so the quotation was not verified here. It is not found wrong.

## 1. Each estimate: what it controls, in which limit, at which length; sufficient or necessary

Notation of YM-R110 and YM-R115: $s$ is the physical width of the small two-torus, $a=s/\ell$ the lattice spacing, $B=(3\ell,6\ell,\ell,\ell)$ and $D=(6\ell,6\ell,\ell,\ell)$ the two fine boxes, of physical sides $(3s,6s,s,s)$ and $(6s,6s,s,s)$; $k=\kappa_G(6;12,2,2)=0.0194216\ldots$ is the Gaussian sector cost of the coarse pair (it does not depend on the effective coupling: the extensive factors of Theorem 8 (e) of YM-R107 cancel in $2\log G_B-\log G_D$).

| Item | Quantity controlled | Limit | Physical length | Sufficient or necessary |
|---|---|---|---|---|
| The budget | $\kappa^{(e)}(B)-k=2d_B-d_D+\log\frac{(1+tr_B)^2}{1+tr_D}$, both signs $t$ | every fine mesh: $\ell\to\infty$ at fixed $s$, one bare coupling per mesh | $s$; boxes $(3s,6s,s,s)$, $(6s,6s,s,s)$ | **equivalent** to $\kappa^{(e)}(B)<\frac1{19}$ for both sectors, the hypothesis of Proposition 4 of YM-R107, by the exact identity of YM-R115 (checked here). It is the twisted sector seed at $B$, written against the coarse reference |
| The pair $(h,q)$; the sharper maximum | $2d_B-d_D\le h$, $0\le r\le q<1$ | as above | $s$ | sufficient, not necessary |
| $r_B,r_D<1$ | $A_1>0$ on $B$ and $D$ | as above | $s$ | necessary (the sector $e=1$ must exist); $r>0$ holds always (Proposition 6 of YM-R107) |
| E1 | one bare coupling on $B$ and $D$ | each mesh | none | a definition: necessary for the cost to be a cost of one theory |
| E2 | the effective densities near the four twist-eating orbits: Hessian within $e^{\pm u}$ of $\frac14d_1^*d_1$, cubic remainders in tubes of fixed radius | $\ell\to\infty$ at fixed $s$, uniformly; then $s\downarrow0$ so that $\beta_{\rm eff}(s)\to\infty$ | $s$, small enough that the effective coupling at $s$ is small | sufficient (one route), not necessary. The step false for $U(1)$ |
| E3 | a gap of the effective density outside the tubes; a gap of the doubly twisted density | as E2 | $s$ | sufficient for $q=o(1)$ as $s\downarrow0$; not necessary |
| E4 | $2c_B-c_D$: the combination of log normalizations that survives the cancellation of extensive parts | $\ell\to\infty$ at fixed $s$ | $s$ | **necessary** for every proof through effective actions: it enters $2d_B-d_D$ directly and must be below $\frac1{19}-k-(\text{sign term})\approx0.033$. It is a finite-size correction to a free energy at the scale $s$, to an absolute precision of a few hundredths, beyond any extensive stability bound. This is the crux of the lemma |
| E5 | none (a remark on a different construction) | | | neither |
| F1 | $\kappa(n)$ on $(n,2n,2n,2n)$ | $a\to0$ at fixed $na=\ell_s$; in the November form, for all large volumes and then all fine cutoffs | $\ell_s$, several correlation lengths | **is** the seed: necessary and sufficient |
| F2 | the full cost, every flux sector | as F1 | $\ell_s$ | necessary; the flux conditions of YM-N09 and YM-N13 are necessary only |
| F3 | a ratio of normalizations at coupling of order one | as F1 | $\ell_s$ | necessary for routes through effective actions; E4 moved to the crossover |
| F4 | no fixed infrared cutoff | as F1 | $\ell_s$ and $2\ell_s$ | necessary: the box must be several correlation lengths long |
| F5 | none (semiclassics on a small torus) | | | neither |

## 2. The missing estimate, stated in the right direction

Let $\mathsf T$ be the transfer operator in the short direction of the box $(n,2n,2n,2n)$, acting on the gauge-invariant states of the spatial torus $(2n)^3$ (all electric-flux sectors included, as in the periodic partition function), with energies $E_0<E_1\le E_2\le\dots$, and let
$$s_t=\sum_{i\ge1}e^{-t(E_i-E_0)}$$
be the excited-state sum of [YM-N14](YM-N14-zero-flux-lower-sum-design.md). Then exactly $\kappa(n)=2\log(1+s_n)-\log(1+s_{2n})$, and because $0\le s_{2n}\le s_n^2$,
$$\log(1+s_n)\ \le\ \kappa(n)\ \le\ 2\log(1+s_n)\qquad(s_n\le1).$$
So the seed $\kappa(n)\le\kappa_0$ **requires** $s_n\le e^{\kappa_0}-1$ ($0.0126$ for $\kappa_0=\frac1{80}$, $0.0225$ for $\frac1{45}$) and **is implied by** $s_n\le e^{\kappa_0/2}-1$ ($0.0063$, resp. $0.0112$). In the language of constructive field theory: *the finite-volume Hamiltonian of the spatial torus of side $2\ell_s$ must have its total Boltzmann weight of excitations at Euclidean time $\ell_s$ below about one percent of the vacuum's, uniformly in the lattice spacing*, at a length $\ell_s$ of several correlation lengths. This is a bound on the whole excitation spectrum, multiplicities included, not only on its bottom: a uniform gap does not suffice (an abstract spectrum with a gap and exponentially many states at the gap has a growing cost; YM-R118r, its answer to question 5). In the decomposition by flux, $s_n=s_n^{(0)}+s_n^{(\text{flux})}$, the flux part is what YM-N09 and YM-N13 constrain, and $s_n^{(0)}$ is the part that no affordable measurement reaches (YM-N14r).

**The abelian filter, computed.** For free photons on the lattice torus (the non-compact part of the Coulomb phase of compact $U(1)$), the cost is exactly $\kappa(n)=2\sum_{k\ne0}\big(-\log\tanh\frac{n\omega_k}2\big)$, and it is about $2.0$ at every large $n$ (scale invariance: $n\omega_k\approx\pi|m|$), never below $1.96$ on the sizes computed (`purity_bounds.txt`, part (2a)). So the estimate is false for $U(1)$ in its Coulomb phase at every scale, as the filter requires; the same count with three colors is why the seed fails for $SU(2)$ at small physical size (Section "For a successor" of the handoff of December 10). For one free massive boson the cost falls below $\frac1{45}$ at $mn=7.10$ and below $\frac1{80}$ at $mn=7.81$ (part (2b)). With the mass of the lightest $SU(2)$ glueball, about $3.8\sqrt\sigma$ (a value from memory), this one-species model places the seed near $n\sqrt\sigma\approx1.9$ to $2.1$; the band model of YM-N14, with more species and the lattice dispersion, put the cost of the sector without flux at $0.013$ to $0.030$ at $n\sqrt\sigma=2.30$. These are models, labeled as such; they say where a proof would have to work, not that the seed holds there.

## 3. What was checked

- **The budget** against YM-R110, lines 37–45: the same statement, the same quantifiers (one tuned bare coupling for every sufficiently fine mesh at fixed small $s$), the same example $k=0.01942160\ldots$.
- **The normalization** (the author's question 1). Theorem 8 (e)–(g) of YM-R107: the Laplace leading term of $Z_a$ carries a factor $2$ (four orbits whose gauge fibers have two points), and $A_e=\frac12Z_a(1+(-1)^er)$. So the sector Gaussian $G_X$ is half the Gaussian of $Z_a$, $d_X=\log(Z_a/(2G_X))\to0$ as $\beta\to\infty$, and $k=2\log G_B-\log G_D=\kappa_G$ with no leftover $\log2$. The author's reading is consistent.
- **The identity** $\kappa^{(e)}=k+2d_B-d_D+\log\frac{(1+tr_B)^2}{1+tr_D}$: one line from $A_e(X)=G_Xe^{d_X}(1+tr_X)$.
- **The majorant**: the two one-sign bounds, their maximum below their sum, equality only at $q=0$, and the role of $r\ge0$: as stated.
- **The gap**: Proposition 4 of YM-R107 gives $(\lambda_2/\lambda_1)^n\le q\le\frac{12}{95}$ with exponent $n$ (not the circle length); with $na=3s$ the physical gap is at least $\log(95/12)/(3s)$.
- **The floor**: Theorem 7 (b) of YM-R107, $\sigma\ge e^{-2\beta\ell_3\ell_4}/(8n^2\max\{1,(\beta\ell_3\ell_4)^2\})$; with $n=3\ell$, $\ell_3=\ell_4=\ell$ and $a\ell=s$, the physical bound has the denominator $72s^2$ and tends to zero at fixed $s$.
- **Theorem 9's admissible shapes** and $\kappa_G(3;6,1,1)=0.1366>\frac1{19}$: as stated.
- **F2's remark** that a twisted direction cannot be doubled: YM-R107, Section 9.
- **Replay**: `kappa_budget_check.rs` and `review_checks.rs` rebuilt with `rustc -O`; both outputs byte-identical to the archived reports.
- **Two citations** were fetched: arXiv:2201.06166v2 (the abstract's conjecture of adiabatic continuity, verbatim, and its equation (42), $T_{\mathcal R}\sim\Lambda^2(\Lambda L_s)^{5/3}\sin^2(\pi|\mathcal R|/N)$, as quoted); Dimock's Corollary 1, not reached (finding 4).

## Labels

| Statement | Label |
|---|---|
| The verdict and findings 1 to 3 | a review by reading and rederivation |
| The two-sided bound between $\kappa$ and $s_n$ | proved here (two lines); checked on 4,848 random spectra |
| The free-field costs and the crossings at $mn=7.10$ and $7.81$ | **reproduced** by `purity_bounds.rs`; free-field models, not the Wilson theory |
| The seed scale near $n\sqrt\sigma\approx2$ | a model estimate; **conjectured** |
| Replays | **reproduced**, byte for byte |

## Evidence

- `ledger/evidence/YM-R115r/purity_bounds.rs` and `purity_bounds.txt`: `rustc -O purity_bounds.rs && ./purity_bounds` (seconds). Output ends with `ALL CHECKS PASSED`.
- Source reviewed: `notes/YM-R115-ultraviolet-lemma-and-inputs.md` at `5d875365`, SHA-256 in `ledger/evidence/YM-R115r/source.sha256`.

## Not done, not checked

- Dimock's Corollary 1 and the Bałaban and Magnen–Rivasseau–Sénéor sentences of the evidence file were not reopened (one fetch, truncated).
- The constants $2.04$, $0.85$, $0.15$ of Theorem 7 (b) were not recomputed from $|E_k|$ (the author did not either).
- The comparisons with the physics literature (van Baal's review, 't Hooft 1979 and 1981, González-Arroyo) were read for consistency of labels, not checked against the sources.
