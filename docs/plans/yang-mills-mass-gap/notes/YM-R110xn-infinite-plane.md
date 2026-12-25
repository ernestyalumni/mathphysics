# YM-R110xn: the state on the infinite long plane, and the decay of its correlations

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026. This continues [YM-R110xk](YM-R110xk-clustering-statement.md) and YM-R110xm, where one long side was a circle of finite length. Here both long sides go to infinity. It is Proposition 3 of [YM-R110t](YM-R110t-continuum-limit.md) for one copy, with the decay of correlations.

## Result

Take SU(2) lattice gauge theory on $\mathbb Z^2\times(\mathbb Z_l)^2$ with the twist of the small-torus theorem in the plane of the two small directions. On a box $(x,y,l,l)$ **the state adds the two classes of twist in the plane of the two long directions**, a (no twist there) and b (one more unit of twist there):
$$\omega_{x,y}(F)=\frac{\int_{\rm a}F\,e^{-\beta I}+\int_{\rm b}F\,e^{-\beta I}}{Z_{\rm a}+Z_{\rm b}} .$$
Read along either long direction, the sum keeps the states without electric flux through the other one. Nothing is claimed for class a or class b alone. One inequality between the partition functions of two boxes, `OneBox l β`, gives a unique translation-invariant probability measure on the fields. It is the limit of the states on the boxes $(x,y,l,l)$ with the error $3a\,e^{-\frac{13}{40}\min(x,y)/l}$, and its correlations decay like $ab\,e^{-1.3\,r/l}$ in both long directions (`box_plane`). For explicit lattices at weak coupling the inequality holds, so there the conclusion has no open hypothesis (`weak_plane`, Section 5). For all lattices of the small-torus theorem it holds if the histories exist (`theorem3_of_history`).

Nothing here is about $\mathbb R^4$. The gap is the one of Theorem 1: it comes from the twist and is not dynamical.

## Labels

- **Proved in Lean** (Lean 4.32.0 with Mathlib; axioms `propext`, `Classical.choice`, `Quot.sound`): everything in Sections 1, 2, 3 and 5, except where a hypothesis is named. `box_plane` needs Mathlib only. The proofs of `weak_plane` and `theorem3` also use the library of the patched November source, compiled by the same kernel.
- **Not a Lean theorem yet**: `Theorem3`. It has the same single hypothesis as `Theorem1`, the existence of the histories (`HypothesisS sheetGroup`), which waits for the big build.
- **Conjectured** (paper proof): Proposition 3 of YM-R110t for more than one copy, checked in Section 4.
- *Readers.* The session that ordered the packet has read the statement page, the main files and this note, and compared the committed files with the compiled ones. It wrote and compiled `XnCheck.lean`: `weak_plane` in elementary terms, for functions of one link, and the axioms of all main theorems. It belongs to the same model family. `claude-mac-b` (same family) has read the statement page, `InfiniteMain`, `InfiniteFinal`, `XnCheck` and this note, not the proofs line by line. Nobody else has read the files.

## Evidence

### 1. The statement

`InfinitePage.lean` (109 lines, no proof) continues `OnePage.lean` and `ClusterPage.lean`. Files: `ledger/evidence/YM-R110xn/lean/`.

- A function $F$ is a function of a field on $\mathbb Z^4$. A field on a box is read as a field that is periodic in all four directions (`unwrap`). So the same $F$ is a function on every box, and nothing has to be unrolled in the two long directions separately.
- `On u v F`: $F$ depends only on the links with both ends in the rectangle $0\le z_0\le u$, $0\le z_1\le v$ of the long plane, at any place of the small torus. No gauge invariance and no continuity is asked, only that $F$ is measurable and bounded.
- `OneBox l β`: for both sectors $\varepsilon=\pm1$ of electric flux, $A_\varepsilon(3l,6l)>0$ and $A_\varepsilon(3l,6l)^2\le e^{.0084}A_\varepsilon(6l,6l)$. This is one inequality on one box. It is what the proof of the small-torus theorem gives on each of its lattices.
- `PlaneState l β μ`: $\mu$ is a probability measure on the fields, it is invariant under the translations of the long plane, and for $|F|\le a$ on a rectangle $u\times v$
$$\Big|\omega_{x,y}(F)-\int F\,d\mu\Big|\le3a\,e^{-\frac{13}{40}\min(x,y)/l}\qquad\text{for }\min(x,y)\ge\max(6l,4u,4v).$$
  The two sides go to infinity independently of each other.
- `Decorrelates l μ w`: if there are $r$ steps between the rectangle of $F$ and the moved rectangle of $G$, in one of the two long directions, and the rectangles have at most the thickness $w$ in this direction, then
$$\Big|\int F\cdot(G\circ\tau)\,d\mu-\int F\,d\mu\int G\,d\mu\Big|\le ab\,e^{-1.3\,r/l}.$$
  In the other direction the rectangles may have any size, and the bound does not depend on it.

| Lean name | Statement | Hypotheses |
|---|---|---|
| `box_plane` | for $l\ne0$, $\beta\ge0$: `OneBox l β` gives a measure $\mu$ with `PlaneState l β μ` and `Decorrelates l μ w` for all $w$ | none (it proves `BoxPlane`) |
| `weak_plane` | the same conclusion on explicit lattices at weak coupling (Section 5) | none |
| `PlaneState.unique` | there is only one such measure | `OneBox l β` |
| `PlaneState.periodic` | almost every field has the period $l$ in the two small directions, so $\mu$ is a measure on the fields on $\mathbb Z^2\times(\mathbb Z_l)^2$ | `OneBox l β` |
| `theorem1_of_box` | `Theorem1box → Theorem1` | none |
| `theorem3` | `Theorem1box → Theorem3` | none |
| `theorem3_of_history` | `HypothesisS sheetGroup → Theorem3` | none |

`Theorem1box` is `Theorem1` with the last clause `∀ N, OneBox (P * d N) (β N)`; `Theorem3` is `Theorem1` with the last clause "for all $N$ there is $\mu$ with `PlaneState` and `Decorrelates` for all $w$". The other clauses are the same, word for word.

`box_plane` is a statement about one lattice. No renormalization group is in it, and no file of the November source is imported for it. It uses only the part $\varepsilon=1$ of `OneBox`; the page asks for both sectors because `theorem1_of_box` needs both.

### 2. The proof

1. *A function of several slices, uniformly in the circle* (`InfiniteChain`, `InfiniteLinks`, `InfiniteWindow`). Let $\lambda_j$ be the eigenvalues of the even part $T_0$ of the transfer matrix on the circle $y$, $\lambda$ the largest one, and $\mathrm{exc}(t)=\sum_{j\ne\mathrm{top}}(\lambda_j/\lambda)^t$. For every function $F$ of the slices $0,\dots,w$ there is a number $g$ with
$$|\omega_{x,y}(F)-g|\le a\,\big(\mathrm{exc}(x-w)+\mathrm{exc}(x)\big)\qquad(x\ge w+2).$$
   The constants do not depend on $y$ or on $F$, and no gap is assumed (`window_bound`). Reason: $|\langle e_j,S_Fe_j\rangle|\le a\langle|e_j|,T^w|e_j|\rangle\le a\lambda^w$, because $|e_j|$ is even.
2. *Exchange of the two long directions* (`InfiniteBox`, `state_turn`). The state on the box $(x,y)$ of $F$ is the state on the box $(y,x)$ of the turned function. So step 1 holds in both directions.
3. *Numbers* (`InfiniteNum`, `plane_limit`). Let $M=2^k\cdot3l$ and $2M\le\min(x,y)\le4M$. One goes from $(x,y)$ to $(2M,2M)$ and then along the squares $(2M,2M),(4M,4M),\dots$. On a circle between $2M$ and $4M$ the excited members at the time $M$ are at most $\frac{11}{24}Q^{2^k}$, on the circle $2M$ at most $\frac9{40}Q^{2^k}$, with $Q=\frac{12}5\cdot.0084\le e^{-3.9}\le\frac1{49}$. The steps cost $.934+.46+.73\le3$ times $aQ^{2^k}$, and $Q^{2^k}\le e^{-\frac{13}{40}\min(x,y)/l}$.
4. *Translations* (`InfiniteShift`, `state_move`). On a finite box the state does not change under translations, exactly, as long as the moved rectangle does not reach the stack of flipped plaquettes of the other direction. In class b the slice that passes the stack gets a center transformation.
5. *The measure* (`InfiniteMeasure`). The states on the boxes $(n,n)$, moved by about $n/8$ in both directions, are probability measures on a compact space. A limit along an ultrafilter has the right integrals for continuous $F$. The error bound of step 3 depends on $F$ only through $a$, so it extends to all measurable $F$.
6. *The decay* (`InfiniteDecay`). `GapClusters` (proved in YM-R110xm) gives the decay on every circle $y\ge6l$ with a constant that does not depend on $y$; it passes to the limit. The exchange of the directions gives the second long direction.

### 3. The points that the task asked to settle

- *The insertion in direction 2.* A function of one slice of direction 1 is a function of a window of $w_2+1$ slices of direction 2. The lemma for windows that I expected to need from the other packet is `WindowBound l β w` of `InfiniteWindow.lean`. It turned out to be shorter to prove it here, for all $w$, because it needs no gap (step 1). **No lemma is missing.** From YM-R110xm only `gapClusters` is used, for the decay with $w\ge1$. Without it, `box_plane_slice` gives the state and the decay for $w=0$.
- *Where the functions live.* On $\mathbb Z^4$, with the measure on the periodic fields (see Section 1).
- *Positivity of the kernel.* Not needed, neither for the limit nor for the decay. Only $K\ge0$ and the symmetry are used.

### 4. Proposition 3 of YM-R110t, checked

I found **no error**. Recomputed by hand for $K$ copies with $u=KQ^{2^i}\le\frac1{10}$: with $s\le.457\,Q^{2^j}$ and $s\le.2251\,Q^{2^j}$ for one copy (Proposition 2) the three steps cost at most $.98\,u$, $.47\,u$ and $.83\,u$, together $2.28\,u\le3u$.

Two remarks. (1) The first sentence of its proof, the strict positivity of the kernel, is true but not needed: take for $\Omega$ an eigenvector of the largest eigenvalue of $T_0$ and use step 1 above. (2) The Lean proof is for one copy. For $K$ copies the same proof works with the product kernel; this is not done in Lean.

### 5. Lattices on which the hypothesis holds

`OneBox` could be a condition that no lattice satisfies. Then `box_plane` would say nothing. So I checked it on explicit lattices (`InfinitePlain.lean`, `InfiniteExample.lean`).

**`weak_plane`** (proved in Lean, three standard axioms, **no open hypothesis**). For all $C$ and $q$ there is $b_1$ such that for all $b\ge b_1$, at the coupling $\beta=b/36$, and for all $l$ with
$$100\,\big((\log b)^2+1\big)\le l\le C(\log b)^q$$
there is a measure $\mu$ with `PlaneState l β μ` and `Decorrelates l μ w` for all $w$. By `exists_plane` such lattices exist with $\beta$ and $l$ as large as one likes.

*Proof.* The estimates of Section 6 of the small-torus text (`Laplace.core`) hold for every density with a list of properties (`Dens`), not only for the densities of the histories. The Wilson weight itself has them. Put all transports and loops of the source to zero and `direct = 1`, `linear = 1/32`. If no plaquette is larger than the threshold $t$, the action of the source is then the Wilson action. If one is larger, it is smaller than the Wilson action by at least $\frac{15}{32}bt^2=\frac{15}{32}m^2$ with $m=e^{(\log\log b)^2}$, and only $m^{1/5}$ is needed. So the three integrals over the sectors are partition functions of the boxes, and `OneBox` follows as on the coarsest lattice of a history. $\square$

What this is: the step $N=0$ of Theorem 3, without any renormalization step. In Lean it is the first theorem of this line without an open hypothesis, and it shows that the steps from Section 6 of the text to the infinite plane fit together. On paper [YM-R107](YM-R107-twisted-tube-seed.md) (Theorem 8 with Proposition 4) already gives the gap on a fixed small torus for $\beta\ge\beta_0(\ell)$. New here are the range of $\ell$, which may grow like any power of $\log\beta$, the state on the infinite plane, and the decay in both long directions. What it is not: a statement about the limit of the lattice spacing. The coupling is so weak that the small torus is much smaller than the correlation length of the theory. For $N\ge1$ the histories are needed.

## Not done

- Nothing about $\mathbb R^4$ or $\mathbb Z^4$: the two small directions stay a torus of side $l$ with a twist.
- The gap $1.3/l$ is the one of Theorem 1. In physical units it is the inverse of the side of the small torus, and it comes from the twist.
- Nothing about the limit of the lattice spacing. For this the statement is needed for functions at a fixed physical distance, for all $N$ at the same time (Section 3 of YM-R110t); `Theorem3` gives the state for each $N$ separately, with constants that do not depend on $N$.
- The limit of the states in class a alone. The measure here is the limit of the sum of both classes (`state` in `ClusterPage.lean`). Class a alone also contains the states with electric flux through the long circle. One would have to show that they die out, that is $x\,\Delta E(y)\to\infty$ when both sides grow. A string tension would give this.
- Proposition 3 of YM-R110t for $K$ copies in Lean (Section 4).

## Questions

None.
