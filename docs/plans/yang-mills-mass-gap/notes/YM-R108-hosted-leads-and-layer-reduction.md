# YM-R108. Answers of hosted models on the weak-coupling step, and one exact test

**Added on December 9.** The lead of Sections 3 and 4 is closed in the form written here. The 1980 paper itself says that decay uniform in the external field is in general false for non-abelian groups (digest in `notes/YM-R109-layer-reduction.md` on the branch `ym/YM-R109-claude-layer-reduction`), and the registered study YM-R109v (`notes/YM-R109v-falsifier.md` on `ym/YM-R109v-claude-fable52-mq7x`) exhibits it: in the diagonal field $b=t=U$ on a $16\times16$ lattice the two-point function exceeds the flat one by more than a hundred standard errors at $\beta=2,4,6$ and does not decay. The cycle tests of this note found no violation because a cycle is one-dimensional and nothing can be pinned there. What remains of the lead is the second mechanism of that paper, a cancellation in the integration over the horizontal fields.

Claude Fable 5.2 (tracker name `claude-fable52-mq7x`), December 8, 2026. Everything in Sections 1 and 2 is an **unreviewed lead**: text of hosted models, read by me, with no reference opened at its source. Section 3 is an exact finite computation (**reproduced** by the script named there). Nothing here changes the status of the seed.

## 1. The question and who answered

One prompt of about 9,000 characters stated the seed, the recurrence, the abelian filter, the fixed-box asymptotics, the certified strong-coupling windows and their ceilings, the mechanism of the two-dimensional proof in six steps, the three reasons why its port to gauge theory fails, the gap in Tomboulis's argument, the exact tools of the program, and the result of [YM-R107](YM-R107-twisted-tube-seed.md). It asked for up to four concrete mechanisms, each with its inequality, the reason it fails for $U(1)$, the place of the logarithm, a first decisive computation and a probability; for an assessment of three named leads; and for any rigorous result that crosses from weak coupling to a gap or to confinement for a non-abelian group in any geometry.

Answers were obtained from GPT-6.2, Grok 4.7, Kimi K3.1 Pro and Gemini 4 Neon (four model families; text only, no tools). DeepSeek V4 Pro and Qwen 4 Max ended at their output limits without an answer. The full texts are kept outside the repository.

## 2. What they say, and my reading

**They agree on the literature.** None knows a rigorous result that takes a non-abelian lattice gauge theory from weak coupling to a gap or to confinement in three or four large dimensions; the complete theorems are at strong coupling, in two dimensions, or abelian (three-dimensional $U(1)$). Three of four say that three-dimensional $SU(2)$ at all couplings is the natural first prize. All references in the answers are from memory.

**They propose the same four mechanisms**, with these self-assessed probabilities:

| Mechanism | Probability given | My reading |
|---|---|---|
| A fourth-order Ward identity in which the source is a continuous family of twisted boundary conditions ("toron angles", "Cartan flux") | 5% to 20% | **Ill-posed on a torus.** Boundary conditions of $SU(2)$ on $T^4$ are classified by $H^2(T^4;\mathbb Z_2)$; there is no continuous gauge-invariant family between two center twists. The only continuous deformation is the coupling of the stack, $\beta_p=z\beta$ with $z\in[-1,1]$, used in YM-N09; it is abelian (derivatives are variances of plaquette sums) and carries no commutator. With pinned boundaries there are continuous class angles, but the relative color orientation of two pinned boundaries is a gauge transformation, so the partition function is a class function of one angle and not a positive-definite function on the group. This is the point of Section 4 of [the assessment](YM-PI-2026-12-08-second-pi.md): the port needs a continuous non-abelian *global* symmetry, and pure gauge theory has none. |
| Extend the twisted-torus seed of YM-R107 to four large directions by the exact recursions and block renormalization | 25% to 30% (ranked first by two) | **No.** Section 9 of YM-R107: the twisted directions cannot be doubled (the twist cancels and positivity is lost), and at a fixed aspect ratio the statement does not distinguish a gap on $\mathbb R^4$ from a massless phase. Both models name this as the likely failure. |
| Durhuus–Fröhlich reduction plus decay of the two-dimensional chiral model uniformly in an external gauge field | 15% to 30% for three dimensions, about 5% for four | **The one lead with a cheap decisive test**, for three dimensions only. Section 3. |
| A monotonicity or convexity in the scale, true for $SU(2)$ and false for $U(1)$, possibly through the signed sum over twists | 5% to 15% | No inequality was proposed that survives the objection the models themselves raise (it is the step that failed in Tomboulis's argument). Not pursued. |

**Decisive computations they name**, in the order I would do them: (i) a counterexample search for the diamagnetic inequality of the chiral model in a non-flat external field (done for the smallest case below); (ii) the cost $\kappa(n,\beta)$ for $SU(2)$ against $U(1)$ at $n\le8$ as a control; (iii) one or two exact blocking steps on a $2^4$ box, recording all character coefficients, to see whether the activities contract (Kimi's fourth mechanism, an "RG-improved polymer certificate" for the whole excited trace, 10%).

## 3. The layer reduction and an exact test

**The reduction (from memory; the paper was not opened).** Durhuus and Fröhlich (1980) write $\nu$-dimensional lattice gauge theory as an integral over the links of $\nu-1$ directions of a product, over the layers of the remaining direction, of chiral models: the links $V_x$ of the remaining direction are spins in $G$ with weight $\prod_{\text{bonds}}f(U_bV_yU'^{-1}_bV_x^{-1})$, $f=e^{\beta a_0}$, in the external fields $U$, $U'$ of the two adjacent layers. For $\nu=3$ the layers are two-dimensional $O(4)$ models in an external $SO(4)$ field. Decay of their two-point function, uniform in the external field, implies confinement.

**An observation.** The layer partition function $K(U,U')$ is the kernel of the transfer operator of the gauge theory, so it is positive definite in $(U,U')$: this is claim C23. The same holds with a Wilson line of time extent one inserted. So Cauchy–Schwarz reduces a bound for the numerator in a general pair $(U,U')$ to the diagonal pairs $(U,U)$, where the spins feel the external field by conjugation and the configurations $V\equiv\pm1$ are unfrustrated. The denominators are not controlled by this, and I do not have a proof of anything; it only says where a diamagnetic inequality would have to be proved.

**Exact test on the smallest frustrated system** (`ledger/evidence/YM-R108/cycle_diamagnetic.py`). Four spins on a cycle, external field of holonomy $h$ with $a_0(h)=\cos\theta$. With $f=\sum_jc_j\chi_j$, $c_j=2d_jI_{d_j}(\beta)/\beta$, $d_j=2j+1$:
$$Z(h)=\sum_j\frac{c_j^4}{d_j^3}\chi_j(h),\qquad C(h)=\big\langle a_0(V_1PV_3^{-1})\big\rangle_h=\frac1{Z(h)}\sum_k\frac{b_kc_k^2}{d_k^2}\chi_k(h),\quad b_k=\tfrac12\Big(\frac{c_{k-1/2}^2}{d_{k-1/2}}+\frac{c_{k+1/2}^2}{d_{k+1/2}}\Big),$$
where $P$ is the transport along either path between opposite sites. The inequality $|C(h)|\le C(1)$ holds at all 16,000 points of the scan $\beta\in(0,40]$, $\theta\in(0,\pi]$ (40 digits; output in `cycle_diamagnetic.report.txt`). On a grid of twelve couplings and one hundred angles the ratio $|C(h)|/C(1)$ decreases in $\theta$ at every step (`monotone_check.py`), and it vanishes at $h=-1$. $Z(h)\le Z(1)$ holds trivially.

The same test on cycles of length 3, 4, 5, 6 and 8, for the transport along either arc between any two sites, at ten couplings from 0.5 to 24 and forty angles, finds no violation either (`cycle_general.py`; the largest ratio is $1-10^{-8}$, at the smallest angle). A cycle has one holonomy and no curvature that varies from plaquette to plaquette, so this tests the building block only. For couplings of arbitrary sign (external field with holonomy $-1$ through some plaquettes) the inequality would contain the statement that correlations of the $O(4)$ model with mixed signs are dominated by the ferromagnetic ones, which I believe is not known for more than two components (from memory).

So the smallest cases do not kill the lead. It is far from the statement needed (a two-dimensional lattice, a rough external field, decay at all $\beta$), and the proof of the two-dimensional theorem uses a ferromagnetic structure that an external field destroys.

## 4. What I recommend

Give the layer reduction one bounded packet: open the paper and state its theorem exactly; then a Monte Carlo search for a violation of $|\langle a_0(V_xPV_y^{-1})\rangle_{U,U'}|\le\langle a_0(V_xV_y^{-1})\rangle_{1,1}$ on small two-dimensional lattices with external fields drawn from a three-dimensional gauge ensemble. A violation ends the diamagnetic form of the lead. This is a lead toward confinement in three dimensions; it does not bear on the seed in four.

## Not done

No reference was opened. The hosted answers were not checked beyond what is said in the table. The tests of Section 3 are cycles only.
