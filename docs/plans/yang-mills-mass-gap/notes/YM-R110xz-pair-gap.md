# YM-R110xz: the gap for the group with one pair of signs per copy: the Lean text, not compiled yet

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026. Notation of [YM-R110x](YM-R110x-small-torus-theorem.md) ("the text") and [YM-R110xy](YM-R110xy-pair-group.md). $C$ is a finite abelian group, $K=|C|$ is the number of copies of SU(2), and $G_C$ is `pairGroup C`.

## Result

The Lean files that lead from the existence of the histories to the gap for $G_C$ are **written, but not compiled**. So this packet has no checked theorem yet. If the files compile, they give the following statements.

1. **Coarsest lattice, every cover.** Let $(\delta,s)$ be a cover of the cube with $n$ sites per side, with components $p\in P$ and one sheet in the directions 3 and 4. Let $F$ be a density with the properties of Section 6 of the text, at a coupling $b$ where all errors are at most $\eta\le10^{-6}$. If all components have class a, the integral of $F$ over the sector is
$$2^{|P|}\,e^{E}\,c_0^{3Kn^4}\,\frac{\text{Gaussian integral of the averaged action}}{\text{Gaussian integral of the gauge directions}}\quad\text{at the coupling }\frac{b}{2K},$$
up to $e^{\pm30\eta}$ and, from above, up to a part $X$ with large plaquettes. If one component has class b, only $X$ is left.
2. **A rough lower bound for every cover.** The integral in 1 is at least $e^{E-B}$, where $B$ depends only on $K$, $b$, $n$ and the constants of the first stage, and $X$ is at most $10^{-9}$ times the integral. This includes the trivial cover, where every copy is a component. So for a large bar the error $14P^4e^{-b/2}$ of the sectors is at most $10^{-8}$ times the probability of the sector, for every cover and every depth.
3. **The two rectangular covers.** For $C=\mathbb Z_{6q_0}\times\mathbb Z_{6q_1}$ the $2q_0q_1$ boxes $(3n,6n)$ weigh at most $(2e^{.00405})^{q_0q_1}$ times the $q_0q_1$ boxes $(6n,6n)$. If one of them has class b, the factor is $10^{-9}$.
4. **Finest lattice.** For every selected history of $G_C$ with a large bar and a short period, and for every depth $N$, at the SU(2) coupling $\beta_N/K$:
$$Z_a(3l,6l)^2\le2e^{.0041}Z_a(6l,6l),\qquad Z_b(3l,6l)\le Z_a(3l,6l)/1000 .$$
From this follow the gap (`pair_gap`) and the inequality `OneBox` (`pair_box`).
5. **The small-torus theorem for $K=36q_0q_1$ copies**: hypothesis (S) for $G_C$ implies `Theorem1K K`, the statement `Theorem1box` of YM-R110xn with $K$ in place of 36.

**A general lemma or a copy?** The old theorems cannot be used through one general lemma as they stand: the density, the rows and the lift are typed for the old group, and the numbers 36, 72, 6 and 5 of that group stand in the statements. But the proofs use the group only through four facts: the change of variables to the covering boxes, the plaquette as a mean over the copies, the averaged action as a quadratic form, and the gauge transformations. So everything without a group is imported, the density and the list of small errors are now stated for every gauge group and every $K$, and only the lift and the statements about sectors are ported.

## Labels

- **Written, not compiled**: all 13 files (2587 lines) in `ledger/evidence/YM-R110xz/lean/`. Names and signatures were checked by reading, and the ported proofs were compared line by line with their compiled originals. This found no error in the mathematics. The new parts (listed in the README) have no original and were only read again. Nothing here is proved in Lean before the files have compiled with the three axioms `propext`, `Classical.choice`, `Quot.sound`.
- **Used and proved in Lean elsewhere**: the group and its sector formulas (YM-R110xy), the lemmas without a group (YM-R110x), `sectors_keep` for every gauge group (YM-R110x), the step from one box to the gap (YM-R110xh, YM-R110xn).
- Nothing here is about $\mathbb R^4$. The gap comes from the twist of the small torus.

## Evidence

*What changes against the group of the text.*

- The Gaussian quotient factorizes over the components, because the momenta do not know the component. So the old bound for two boxes $(3n,6n)$ against one box $(6n,6n)$ can be used as it is, to the power $q_0q_1$.
- One component of class b is enough for a large plaquette. In the old group both components had class b, so there $Z_b^2$ was compared with $Z_a^2$. Here the finest lattice has $Z_bZ_a^{2q_0q_1-1}$ against $Z_a^{2q_0q_1}$, and the bound for $Z_b$ is linear and much better than needed.
- The first inequality of 4 needs a root of order $q_0q_1$. The error $10^{-8}$ is absorbed before the root is taken: $(1+10^{-8})/(1-10^{-8})\le e^{.00005}\le(e^{.00005})^{q_0q_1}$.

*What had to be corrected in the order for this packet.*

- Not only 36 and 72 depend on the number of copies. The factor 5 in "a field without large plaquettes is near a flat field" comes from $18t^2\le(5t)^2$ and becomes $K$ (from $\frac K2t^2\le(Kt)^2$). The factor 15552 in a radius becomes $7K^3$. The bound 6 for the number of sheets becomes $K$, because the cover is arbitrary.
- The common factor of the weights depends on the number of components of the group. It is at least $e^{-4\log|\Gamma|\,n^4}$, and the constant 28 of the old file becomes $4\log|\Gamma|$.
- `Color.lean` is not free of the group. Its second half is about the old group and needed a port (`PairColor.lean`).
- In `Theorem1K` the clause $(b+13\log d_N)/K\le\beta_N$ is true for $K\ge36$, but it becomes weak when $K$ grows. The coupling of every copy grows like the one of SU(2). So the files also have `Theorem1S` with $b/K+\frac{13}{36}\log d_N\le\beta_N$.

## Not done

- No file has been compiled. The first one to compile is `PairHypothesis.lean`: hypothesis (S) for $G_C$ in one line from `pairGroup_simple`. If it fails, the port has no use.
- The string tension of YM-R110xv.
- Nobody but the author has read the files.

## Questions

None.
