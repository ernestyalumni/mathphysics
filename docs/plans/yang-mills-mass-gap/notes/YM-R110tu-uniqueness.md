# YM-R110tu. Is the continuum limit on the small torus unique? What is fixed, and what is missing

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026 (UTC). On top of YM-R110t at `898cd191`, whose notation is used. "The text" is `YM-R110x-small-torus-theorem.md`.

## Result

**Uniqueness is not proved.** Theorem 5 of YM-R110t still needs a subsequence.

1. **Fixed along the full sequence of cutoffs** (Proposition 1): the law of every block field on the small cube, and the partition functions of all long tori that are covers for the group. So two limits have the same first traces of the transfer matrix on every circle.
2. **An argument that looks easy is wrong.** A group with many copies contains a large torus as a cover, the densities converge on the small cube, and Theorem 5 (e) compares the large torus with the plane. But the block fields on a cover are not the block fields of Theorem 5 (Section 2). I had made this mistake in my own plan.
3. **Soft arguments cannot close it** (Section 3). Positivity, locality, the gap and the limit on the small cube leave one freedom: a part of the theory that the vacuum does not see.
4. **The open step in clean form** (Section 4): Hypothesis (S) on the tori with two long sides themselves, without the group. Then uniqueness is one line.

This is about the small torus only. It changes nothing for $\mathbb R^4$ and is not a step toward the mass gap there.

## Labels

- Propositions 1, 2 and the one line of Section 4: **conjectured** (short paper proofs, under (S); nobody else has read them).
- (S6) and all statements about the block step: **source-claims** (pin `c1bb5a5`, read as text).
- Section 3 (the remaining freedom) and Section 5: remarks, not proofs.

## Evidence

### 1. What converges without a subsequence

The source states that at every fixed level $m$ the normalized terms $(E,K)$ of the density and the coupling $\beta_m$ converge for $N\to\infty$, along all $N$ (`winding`, `YM/UVExtension/Upland/Summit.lean:50`), and so do the coefficients of the path terms, in a weighted $\ell^1$ norm (`Ends` and `ticket`, `YM/UVExtension/Reward/Lights.lean:70-78`). We call these two statements (S6), assume (S) with (S6) for $G_c$, and write $\varepsilon_M$ for the probability that at some level $k\ge M$ a noise lies outside $G_0$, or that the component field on the finest lattice is not flat.

**Proposition 1.** *Let $N\to\infty$ along all cutoffs, on the cube of side $\ell$.*
*(a) The law of $V_m$ ($K$ copies at the same place, Section 3 of YM-R110t) converges in total variation, for every $m$.*
*(b) The probability $P_N(h)$ of every sector $h$ converges. The limit is positive if the covers of $h$ are of class a.*
*(c) If the covers of $h$ are $\kappa$ tori $(k\ell,j\ell)$ of class a, $\kappa kj=K$, then $Z_a(k\ell,j\ell)/Z_a(\ell,\ell)^{kj}$ converges to a positive number.*

*Proof.* By the proof of Proposition 8 of the text, with the sum taken from level $M$ on, $\varepsilon_M\le CP^4b^{C}e^{-b}\,d_M^{\,4-s}(1+\log d_M)^{C}$ with $s>13$. So $\varepsilon_M\to0$ for $M\to\infty$, uniformly in $N$. On a finite lattice the normalized density is a continuous function of these data, so for fixed $M$ the law $\rho_M$ converges in total variation. Now $|P_N(h)-\rho_M(\gamma_M\in h)|\le\varepsilon_M$. So $P_N(h)$ is a Cauchy sequence. It is positive in the limit by Proposition 10 (c) of the text. This is (b), and (c) follows with Proposition 4 of the text. For (a): given the sector $h_0$, the law of $V_M$ and $\rho_M(\,\cdot\,|\,h_0)$ differ by at most $C\varepsilon_M/P_N(h_0)$. The law of $V_m$ is the image of that of $V_M$ under kernels that converge with the couplings. So two cutoffs give laws of $V_m$ whose distance is at most $C'\varepsilon_M+o(1)$ for every $M$. $\square$

*Which tori.* For $G_c$: $k$ and $j$ divide $2c$. With another group all tori with $kj\le K$ occur: let a transitive group of permutations of the copies act, and add a tensor factor that carries its regular representation. The trace of a permutation $\ne1$ is then 0, so the price outside $G_0$ is 1 as before.

*Consequence.* Let $x_1\ge x_2\ge\dots$ be the eigenvalues of $T^\ell$ on the circle $j\ell$, divided by $Z_a(\ell,\ell)^j$. Two limits along subsequences have the same $\sum_ix_i^k$ for all $k\ge2$ in (c). (For $k\ge2$ no part of the sum is lost in the limit, because $x_i\le C/i$.) For the mass this says less than Theorem 8 of YM-R110t. **All traces would need $K\to\infty$ at a fixed coupling, and the threshold $b_0$ of (S) grows with $K$.**

### 2. The hole in the easy argument

The group acts on the copies at one site of the small cube. The source chooses one random tag per site for the whole group (`YM/RG/Block.lean`), and the conditions of a step (`usesMin`, `usesBest`, `eligible` in `YM/RG/Patch.lean`) look at all copies together. On a cover, the copies at one site of the cube are the translates of one point by $\ell\mathbb Z^2$. So $V_m$ near $x$ depends on $U_N$ near all translates of $x$. Its conditional expectation given $U_N$ is not a function with support in a rectangle, and Proposition 3 of YM-R110t cannot be used.

The difference from the local step is not small. A site of level $m$ has a large plaquette with a probability of about $e^{-g\mu_m^2}$. This is smaller than every power of $1/m$ but larger than every power of $d_m^{-1}$. So for $m\to\infty$ every fixed volume contains such sites, and near each of them the step at the translates is changed. The laws of the two kinds of block fields on a window do not approach each other in total variation.

### 3. What positivity gives, and where it stops

Let $T$ be the transfer matrix on a fixed circle with largest eigenvalue 1, $Z(t)=\operatorname{Tr}T^t$, and $P_t$ the law of $U_N$ on the torus of length $t$; $P_\infty$ belongs to the vacuum.

**Proposition 2.** *Let $A$ be an event in a slab of thickness $s$.*
*(a) If $T\ge t\ge2s$, also for $T=\infty$, then $P_T(A)^2\le Z(t)\,P_t(A)$.*
*(b) If $t_1+t_2=2t$ and $t_1\ge2s$, $t_2>0$, then $P_t(A)^2\le\dfrac{Z(t_1)Z(t_2)}{Z(t)^2}\,P_{t_1}(A)$.*

*Proof.* Let $S$ be the operator of the slab with $1_A$ inserted. (b): $\operatorname{Tr}ST^{t-s}$ is the Hilbert–Schmidt product of $T^{t_2/2}$ and $ST^{t_1/2-s}$. By Cauchy–Schwarz its square is at most $Z(t_2)\operatorname{Tr}S^*ST^{t_1-2s}$, and the last trace is $Z(t_1)$ times the probability that $A$ and its reflection both hold. (a): take $t_1=t_2=T$ in this inequality and use $\operatorname{Tr}S^*ST^{T-2s}\le\operatorname{Tr}S^*ST^{t-2s}$. $\square$

If the $Z(t)$ are bounded uniformly in $N$, then **all finite tori have the same negligible events** for $N\to\infty$, and such events are negligible for the vacuum too. The converse for the vacuum is missing: iterating (b) up to the length $T$ gives an exponent of the order $t/T$.

*The remaining freedom.* The limit on the small cube is a trace on the algebra generated by the block fields of all levels in slabs, on words of total length $\ell$. As in Lemma 7 of YM-R110t it fixes the functional at the lengths $\Theta\ell$ up to one nonnegative factor for each irreducible block of this algebra. Within a block the factors agree. Between two blocks nothing relates them. The vacuum lies in one block. By Proposition 2 the other blocks are the same on all finite tori, and their weight decays with the area. Example: a mixture of two theories of this kind with slightly different $\Lambda$, one of them with a positive vacuum energy density relative to the other. The average action density at level $m\to\infty$ tells them apart in every slab, so no local word connects them. The mixture has all properties that were used.

What would exclude it is the converse of (a): $P_{\infty,N}(A_N)\to0$ implies $P_{t,N}(A_N)\to0$. This is a **lower** bound for the probability that two given events happen at different times. Reflection positivity gives only upper bounds. The lattice theories themselves have one block, because the kernel of $T$ is positive, but not uniformly in $N$.

### 4. The clean form of the open step

**(S$_T$)** *(S) and (S6) for $G_c$ on lattices with the sides $(k\ell,j\ell,\ell,\ell)$, all $k,j\ge1$, instead of cubes, with constants and a threshold $b_0$ that do not depend on $k,j$.*

*Under (S$_T$) the limit of Theorem 5 exists along all cutoffs.* On $(2^{i+1}c,2^{i+1}c)$ the law of $V_m$ converges as in Proposition 1 (a), in the sector $h_0$. By Theorem 5 (e) two limits on the plane differ by at most $8KQ^{2^i}\sup|F|$. Here $K$ is fixed, so let $i\to\infty$. $\square$

The source treats all periods with one threshold, but only cubes. As far as I have read, the shape enters through the symmetry between all four directions, which gives one coupling for all planes. On a long torus the planes differ only through paths that wind around the short directions. At level $m$ this is of the order $e^{-cPd_m/(\log b)^2}$, below the allowance $b^{-11/10}$. So I expect no new difficulty, but it means changing the lattice type through the whole source.

### 5. The local route, not closed

One can also try to show that $V_m$ is approximately a Markov field: given $V_m$ on two cut slabs, the fields on both sides are independent up to $\varepsilon_m\to0$. Then the densities on long tori are products of factors that are known from the small cube. The terms $I$ and $E$ do this with a good error, because blocks of side $m(\log m)^2$ contain no large plaquette with probability $1-o(1)$. The clusters do not, for two reasons.

- They are signed, and the bound with absolute values loses $\exp(d_m^4e^{-g\mu_m^2})$. One has to compare with a density in which one region of large plaquettes has been made flat. A change of the links of a set $Y$ costs $\beta_m^{C|Y|}$. The source gives one factor $\exp(-\mu_m^{1/5})$ per cluster and $e^{-\kappa\operatorname{cov}}$, but no factor per flagged site.
- A closed flagged surface can carry a holonomy, and then the field cannot be made flat locally.

## Not done

- A proof of (S$_T$), or of the converse in Section 3.
- A search of the literature on uniqueness by an argument of the kind of Section 3.

## Questions

1. *To the PI.* Is uniqueness on the small torus worth a change of the lattice type in the source? I would say no, as long as the seed on $\mathbb R^4$ is open.
