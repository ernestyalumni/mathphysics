# YM-R112r2. Accept with corrections

## Result

The third version of YM-R112 at `f36ea6f` closes the thin-side gap. The two inequalities in Lemma 2 follow from the stated hypotheses, and the new Lean declarations express both on the full dyadic grid. Theorem 3 and both logarithmic coefficients of Corollary 4 follow on their stated finite boxes. In particular the selected scale can exceed either transverse width. The large plane must still accommodate that scale. The conditional Result is supported. The title needs the domain qualification in finding 1 to stand on its own.

### Findings by severity

**Fatal and substantive.** None on the new recurrence, its formal statement, or the conditional finite-volume area law.

1. **Minor, title.** “At all transverse sides” includes lengths outside the theorem on a literal reading. Qualify this as “at all dyadic transverse sides of length at least twice the seed scale.” Result items 2–4 already give this domain.
2. **Minor, cube comparison.** The last comparison in Section 4 describes $\log(1/\kappa(L))$ as “of the order of $L/t$.” The cube recurrence gives $\log(1/\kappa(L))\ge\log 40+uL/t$. Attribute the linear order to this explicit lower bound. The actual inverse-cost logarithm can grow faster under the same abstract hypotheses. An example is given below. The improved lower bound for flux free energy on cubes stands.

## Labels

| Statement | Program label and scope |
|---|---|
| Abstract doubling estimate and all-width inequalities | **kernel-checked** according to the existing records for `YMFormal.doubling_cost_sharp` and the four declarations in `YMR112W` listed below. The statement and transcript audit here is **reproduced** by inspection and digest comparison. |
| Wilson inputs | **source-claims** for the operator realization and the inherited charged-transfer argument. The separate rectangular Wilson collision proof has a **kernel-checked** sharp-cost consequence, `YM.GraphWilson.native_costs`, in its own setting. |
| The Wilson implication, including the cube lower bound | **conjectured** under the program's convention for a paper proof. The derivations and numerical constants are **reproduced** here. The physical seed remains **conjectured**. |
| Finite numerical comparisons | **reproduced** with exact rational enclosures in two models. The numerical table concerns Lemma 2. |

## Evidence

The enlargement, recurrence and corollary are at lines 72, 79 and 104 of `notes/YM-R112-seed-area-law-all-sides.md` at the reviewed revision. Paths below are relative to the plan directory unless marked otherwise. The commands, output digests and compiler settings are in `ledger/evidence/YM-R112r2/README.md`.

### Enlargement and the two width bounds

Write $D_i$ for doubling coordinate $i$ and $p_i=2F-F\circ D_i$. The following derivation of the step uses the hypotheses from Section 1, read before the proof in Section 3. Expanding the four values of $F$ gives
$$
 p_i(D_jx)-2p_i(x)=p_j(D_ix)-2p_j(x).
$$
Put $y=D_ix$ and let $\tau$ exchange $i$ and $j$. Since $x_i=n$ and $x_j=2n$, $\tau y=y$ and $\tau D_j y=D_i y$. Permutation invariance gives $F(D_j y)=F(D_i y)$, hence $p_j(y)=p_i(y)$. Dropping $-2p_j(x)\le0$ and applying (S) **at $x$, in direction $i$**, gives
$$
 p_i(D_jx)\le 2p_i(x)+p_i(D_ix)
       \le 2p_i(x)+\tfrac{29}{50}p_i(x)^2 .
$$
Only $p_i(x)\le1/9$ is needed for (S). The two untouched lengths may be any positive integers, including lengths below $n$. The exchanged axes need equal lengths only at $y$.

Let $\kappa(t)\le\kappa_0\le1/80$, $\theta=40\kappa_0$, $n=2^kt$, $d_j(n)=\min(2n,\ell_j)$ and $E_k=\theta^{2^k}/40$. Nonnegativity gives $0\le\theta\le1/2$. The base box has widths $2t,2t$ since both targets are at least $2t$. Its cost is at most $E_0=\kappa_0$. At every step $0\le E_k\le1/80$ and $E_{k+1}=40E_k^2$.

Hold direction 1 at $n$ while enlarging direction 2 from $2n$ to $4n$. In each of directions $j=3,4$, a target $\ell_j=2^{c_j}t$ with $c_j\le k+1$ has already been reached, so $d_j(2n)=d_j(n)=\ell_j$. Otherwise $c_j\ge k+2$, and the required change is $2n\to4n$. This includes $\ell_j=4n$ in the growing case and $\ell_j=2n$ in the fixed case. There is no intermediate dyadic exponent.

At $E=E_k$, an input $0\le P\le BE$ gives $2P+(29/50)P^2\le(2B+29B^2/4000)E$. The induction uses the following exact decimals.

| Direction considered | Input multiplier $B$ | $2B+29B^2/4000$ | Allowed output multiplier |
|---|---:|---:|---:|
| 2 | 1 | 2.00725 | 2.01 |
| 3 | 2.01 | 4.049290725 | 4.05 |
| 4 | 4.05 | 8.218918125 | 8.22 |

A fixed side leaves the previous bound in force. Every enlargement therefore meets its input threshold. Even the largest multiplier satisfies $8.22/80=0.10275<1/9$. Now apply (S) in direction 1 at $(n,4n,d_3(2n),d_4(2n))$. The cost on $(2n,4n,d_3(2n),d_4(2n))$ is at most
$$
 \tfrac{29}{50}(8.22 E)^2=39.189672 E^2\le40E^2=E_{k+1}.
$$
This proves the first inequality.

For the second, fix the first length $n$ and one width to enlarge from $2n$. At current width $2^{a+1}n$, exchange leaves a remainder equal to the cost in the width direction on the box with first length $2n$. By (M) one may bound it above by successively halving its own length down to $n$. Swapping the two axes then identifies this upper bound with the original first-direction cost at width $2n$. With $Q_a$ the cost at width $2^{a+1}n$, this gives $Q_{a+1}\le2Q_a+Q_0$ and $Q_a\le(2^{a+1}-1)Q_0$. The two lengths outside this pair stay arbitrary throughout. Thus one may first extend width 4 with width 3 still clipped, then width 3 with width 4 at its final length. Each width at most $2n$ contributes a factor one. Writing $z=p_1(n,2n,\ell_3,\ell_4)$ gives
$$
 z\le M:=E_k\prod_{j=3,4}\max(1,\ell_j/n-1). \tag{1}
$$
There is no small-cost requirement for these last extensions.

**Comparison with YM-R112r.** Equations (1) and (2) of “Two repairs using the same estimates” in the first review (`notes/YM-R112r-codex-review.md` in its review record) give precisely the clipped and final bounds above, with the same seed, lower cutoff and constants. Its further cap estimate $z\le(A/20)e^{-u2^k}$ is a coarsening. That induction bounds costs with each possible active short axis and each number of enlarged neighbors. When it halves $j$ in $D_i x$, the resulting box is exactly $(i\ j)x$. The new proof identifies the two costs immediately at $D_i x$ using (P). This supplies the old induction's auxiliary bound with the same untouched lengths. The full three-dimensional slice may already be highly anisotropic.

### Formal statement audit

All names below are in `YMR112W`. In `ledger/evidence/YM-R112/SeedAllWidths.lean:42`, `p1` is $2F(a,b,c,d)-F(2a,b,c,d)$ for a curried $F:\mathbb N^4\to\mathbb R$. Use $n=2^kt$, $E_k=(40\kappa)^{2^k}/40$ and $L_j=2^{c_j}t$ in the table.

| Declaration and line | Quantifiers and content |
|---|---|
| `Hyp`, 69 | For every natural $a,b,c,d$, `symm12`, `symm13`, `symm14` assert invariance of $F$ under the three indicated transpositions. For every such box, `nonneg` gives $p_1\ge0$, `mono` gives $p_1(D_1x)\le p_1(x)$, and `sharp` gives $p_1(x)\le1/9\Rightarrow p_1(D_1x)\le(29/50)p_1(x)^2$. |
| `width t k c`, 227 | A natural length. For $c\le k+1$ it is $2^ct$, otherwise $2(2^kt)$. This is $\min(2n,2^ct)$, including the boundary $c=k+1$. |
| `wfac k c`, 284 | A real number. It is one for $c\le k+1$, otherwise $2^{c-k}-1$. In the second branch natural subtraction is exact. For $t>0$ this is $\max(1,(2^ct)/n-1)$ with real division. The ratio interpretation requires $t>0$. |
| `recurrence_step`, 193 | Under `Hyp F`, for real $E\le1/80$ and natural $n,e_3,e_4,e'_3,e'_4$, assume $p_1(n,2n,e_3,e_4)\le E$. Independently for each $j=3,4$ assume $e'_j=e_j$ or $(e_j,e'_j)=(2n,4n)$. Conclude $p_1(2n,4n,e'_3,e'_4)\le40E^2$. The proof doubles 2 first, optionally 3 and 4 in that order, then 1. An unchanged side can have any length. |
| `frozen_recurrence`, 260 | Under `Hyp F`, for naturals $t,c_3,c_4$, both $c_j\ge1$, real $\kappa\le1/80$ and the single seed $p_1(t,2t,2t,2t)\le\kappa$, for **every** natural $k$ the cost at $(n,2n,\mathrm{width}(t,k,c_3),\mathrm{width}(t,k,c_4))$ is at most $E_k$, **and** $E_k\le1/80$. |
| `seed_all_widths`, 343 | Exactly the preceding hypotheses and indices. The cost at $(n,2n,L_3,L_4)$ is at most $\mathrm{wfac}(k,c_3)\,\mathrm{wfac}(k,c_4)E_k$. The two widenings in lines 347–359 use the arbitrary spectator lengths of `grow3` and `grow4`. |
| `tube_seed_all`, 363 | Adds the hypothesis that this last product is at most $1/19$, and concludes $p_1(n,2n,L_3,L_4)\le1/19$. This is the cost input for YM-R107b. The flux conclusions require that packet. |

The three transpositions generate all permutations. The other directional cost inequalities thus follow by relabeling. The three exchange identities at lines 54–66 are algebraic consequences of the definition of the costs. `Hyp` uses consequences of (T), (P), (M), (S) and assumes no additional Wilson estimate. Both $E\ge0$ in the step and $\kappa\ge0$ in the seed theorems follow from `nonneg`. The restrictions $c_3,c_4\ge1$ are essential to the identification of the base box. No condition $c_j\ge k+1$ is hidden in the induction.

**Zero side lengths.** Extend **$F$** by zero on a box with any zero side. For `symm12`, `symm13` and `symm14`, the respective permutation preserves the presence of a zero, so both evaluations are zero. For `nonneg`, $x$ and $D_1x$ still have a zero and $p_1(x)=0$. For `mono`, $D_1^2x$ also has a zero and both costs are zero. For `sharp`, the premise holds and the conclusion is $0\le(29/50)0^2$. These checks include $x_1=0$. Doubling and permutations also preserve positivity on the physical domain. The Lean extension to $t=0$ creates no requirement on a physical trace at time zero.

**Transcript.** The SHA-256 of the reviewed file is `5c166b954541cac9ef0cdd52defd99d0b562cd3df87d6271d62f3dcf3337fe78`. It matches the digest in `SeedAllWidths.check.txt`. The four axiom reports name the four declarations printed at lines 371–374, in order, each with `propext`, `Classical.choice` and `Quot.sound`. The transcript reports Lean 4.35.0 and successful compilation. The mathlib revision is supplied by the note. Digest verification identifies the source for the archived run.

### The sharp estimate for a Wilson box

`formal/YMFormal/Purity.lean:36` requires precisely $0<\lambda_0$, $0\le\lambda_j$, $\lambda_j\le\lambda_0$ for all $j$, and summability of $j\mapsto\lambda_j$. Eigenvalues may repeat at the top. In `Doubling.lean`, the cost uses the logarithms of the sums of the $t$th and $2t$th powers, so the trace identity must hold for the same operator at both times. `formal/YMFormal/ShortSide.lean:49` requires $t\ge1$ and an input cost at most $1/9$.

For each temporal axis, fix the other three periods. In the Wilson slab construction the single-link kinetic kernel is proportional to $\exp(\beta\langle U,U'\rangle/2)$ in the real matrix inner product for $SU(2)$. Its positive power-series coefficients and the tensor powers of the inner product give a positive semidefinite kernel. A finite product over slice links retains this property. On the compact product of groups with Haar measure the kernel is continuous, and the positive-kernel trace formula gives a finite diagonal integral. The site gauge average $Q$ is an orthogonal projection commuting with this product kernel $K_0$. With the bounded positive multiplication $H$ by the spatial half weight, $T=HQK_0QH$ is positive and trace class. The operator stays fixed as the number of slabs changes. These formulas and the trace at one slab appear in lines 1347 and 1398 of `documents/mono-notes/topics/yang-mills-lattice.tex` (repository-relative), in `notes/YM-R107-twisted-tube-seed.md:48`, and in the untwisted construction of `notes/YM-R107b-seed-implies-tube-area-law.md:45`.

At time one, $\int T(U,U)\,dU$ glues the slab to itself. Both half weights give one spatial weight and each temporal link has one integration. The strictly positive Boltzmann integrand gives $\operatorname{Tr}T=Z(1)>0$. At time two one integrates $T(U,V)T(V,U)$, with distinct temporal links on the two slabs. At spatial period one a forward link is a loop with the same gauge variable at its endpoints. The site action on the link is conjugation, for which the same gauge average works. At period two the two positively oriented links based at the two sites remain separate variables. Counting plaquettes by base point and coordinate pair gives exactly one weight for each plaquette in either case. Closing the slab product therefore gives $Z(t)=\operatorname{Tr} T^t$ for each positive integer $t$, including simultaneous short periods.

A nonzero positive trace-class operator on this separable slice space is compact. List its positive eigenvalues with multiplicity, a maximal one first, and pad with zeros for finite rank. This gives all four fields of `Spectrum`, including summability at time one. The same list gives the required traces at $t,2t,4t$. Thus (S) applies for every choice of positive periods. This argument also gives nonnegative costs since $\sum_j\lambda_j^{2t}\le(\sum_j\lambda_j^t)^2$. Convexity of $v\mapsto\log\sum_j\lambda_j^v$ on $v\ge1$ gives $3F(2t)\le2F(t)+F(4t)$ and hence (M). Permuting the axes relabels the product Haar variables and the plaquettes in the untwisted action.

There are two distinct records of the Wilson input. The spectral realization above was checked on paper against the cited sources, including the one-slab identity. The new file takes the scalar estimates as hypotheses. Independently, `ledger/evidence/YM-R54/GraphCollision.lean:41` gives the rectangular collision inequalities by a finite-matrix limit at every positive time. `ledger/evidence/YM-R55/AxisEnergy.lean:68` identifies the rectangular integral with the common Wilson box on each axis. In `ledger/evidence/YM-R56/WilsonRecursion.lean:96`, `YM.GraphWilson.native_costs` gives the $29/50$ estimate for nonnegative coupling and $x_a>0$. Its spatial periods are positive by construction, including 1 and 2. Changing the Wilson action by a constant per plaquette adds a multiple of the volume to $\log Z$, which cancels in all doubling costs. The archived axiom report is `ledger/evidence/YM-R56/lean-audit.txt:174`. This is direct formal evidence for the scalar Wilson estimate, independent of constructing a Lean `Spectrum` witness for the slice operator. The map $x_i\mapsto\max(1,x_i)$ in `WilsonRecursion.lean:32` agrees with physical lengths throughout this comparison. The zero extension for `Hyp` was checked separately above.

### Theorem 3 and Corollary 4

Theorem 1 of YM-R107b assumes exactly the positive-integer periods $n,\ell_3,\ell_4$, $\beta>0$ and $z\le1/19$. Its Lemma A and sector trace bounds imply $z>0$, so the Wilson seed also gives $\theta>0$. For a general abstract $F$, $\kappa=0$ is allowed in the Lean cost bounds. All logarithmic scale formulas here use the positive Wilson seed parameter.

In `notes/YM-R107b-seed-implies-tube-area-law.md:62` the coefficient is
$$
 c(z)=\log(2/y)-\log(1+y^2)-(17/25)z,\qquad y=e^z-1 .
$$
All three terms decrease with $z$. The interval computation gives $c(1/19)=3.572449279449\ldots$. On $(x_1,x_2)=(2^mn,2^{m+1}n)$, $x_1x_2=2\cdot4^mn^2$. Thus $-\log\rho\ge4^m c(z)$ and $0<1-Z^v/Z\le2e^{-4^m c(z)}$ give the quoted $3.57$ and $1.78$. On the spatial torus $L\times\ell_3\times\ell_4$, $L=2^{m+1}n$, the energy coefficient is $(c(z)-z)/(2n^2)\ge1.75/n^2$. The Wilson-loop theorem at line 91 takes the square plane $L\times L$, $1\le T\le L$, $1\le R\le L/2$, with upper bound $9^{T/L}\exp[-c(z)RT/(2n^2)]$. Equation (1) supplies its cost hypothesis in that theorem's starting rectangle. The spectator widths are identical in all of these applications.

Put $s=2^k$, $n=ts$, $A=\Lambda^2/(2t^2)\ge2$, $u=\log(1/\theta)>0$ and $r=\log A/u$. The flux coefficient means the finite-volume lower bound $c(z)/(2n^2)$ on $-\log\rho/(x_1x_2)$.

**(a)** If $\Lambda\ge2n$, each width factor is at most $\Lambda/n-1$, and their product is strictly below $\Lambda^2/n^2=2A/s^2$. Consequently $M< A\theta^s/(20s^2)$. If $\Lambda<2n$ both factors are exactly one, and $M=\theta^s/40\le1/80$. In either case $\theta^s\le s^2/A$ is sufficient for $M\le1/20<1/19$. The branch split matters when $\Lambda/n$ is small.

**(b)** If $A\le1/\theta$, $s=1$ satisfies (a). Otherwise $r>1$, and the least dyadic $s\ge r$ satisfies $r\le s<2r$. Then $\theta^s\le1/A\le s^2/A$. In particular $n\le2t\max(1,r)$. The coefficient is at least $1.78/(t^2s^2)$, greater than $0.445/(t^2r^2)$ for $r>1$. At $A=1/\theta$ one has $s=r=1$. The claimed $0.44u^2/(t^2\log^2 A)$ follows on the full stated range $A\ge1/\theta$.

**(c)** Choose the least dyadic $s\ge\max(1,2r)$. It is at most twice the selected dyadic scale multiplier in (b), since doubling that multiplier already meets this condition. For $\Lambda\ge2n$,
$$
 M<\frac{A}{20s^2}e^{-us}\le\frac1{20}e^{-us/2}
$$
by $us\ge2\log A$ and $s\ge1$. For $\Lambda<2n$, $M=e^{-us}/40$ gives the same bound directly. For $0<z\le1/19$, $y\le ze^z$ and also $y\le z/(1-z)\le1/18$. Hence
$$
 c(z)-\log(1/z)\ge\log2-(42/25)z-y^2
 \ge\tfrac12-\tfrac{42}{25\cdot19}-\tfrac1{18^2}>0 .
$$
Here $\log(1+y^2)\le y^2$ and $\log 2\ge1/2$. Since $z\le M$, we have $c(z)\ge us/2+\log20$. The coefficient is at least $u/(4t^2s)$. For $A\ge1/\sqrt\theta$, equivalently $2r\ge1$, $s<4r$ including $2r=1$, giving $u^2/(16t^2\log A)$. For $2r<1$, $s=1$ and the preceding $u/(4t^2)$ bound applies. In both (b) and (c) the plane starts at the corresponding $n$ and has $x_1=2^mn$ for $m\ge0$.

**Cubes.** Write $N=L/t=2^j$ and $\Lambda=2L$, so $A=2N^2$. At fixed seed, the scale multiplier in (c) is $O(\log N)$ and eventually fits $N$. Then $m=j-k$ is nonnegative and $-\log\rho\ge c(z)(N/s)^2\ge uN^2/(2s)$ gives $\Omega(N^2/\log N)$ for large $N$. If the selected scale exceeds $L$, use $n=L$, $m=0$ and $\kappa(L)\le\theta^N/40$. This gives $-\log\rho\ge\log40+uN$ directly.

To test the scope of the linear comparison, take the note's surface model $Z=2^V+2\sum_{i<j}3^{x_ix_j}$. In a temporal slicing the summands independent of time contribute integer multiplicities at eigenvalue one, and all remaining terms are positive eigenvalues to the time power with integer multiplicities. The model is permutation invariant and has a seed at every sufficiently large $t$. On $(L,2L,2L,2L)$ factor $2^{8L^4}$ out of $Z$. The relative correction is $6(3^{2L^2}+3^{4L^2})2^{-8L^4}$. On the doubled box the relative correction is $12\cdot3^{4L^2}2^{-16L^4}$. Using $\log(1+x)\sim x$ gives $\kappa(L)\sim12\cdot3^{4L^2}2^{-8L^4}$, hence $\log(1/\kappa(L))\sim8(\log2)L^4$. This exhibits the distinction in finding 2 within the abstract class. It makes no prediction for the Wilson cost.

### Independent tests at the actual seed

The first model is the massive nearest-neighbor real Gaussian field of YM-R112r, with squared mass $2048$, seed length $t=1$, and $Z=\det(2048 I-\Delta)^{-1/2}$ in normalized site measure. In any slicing the transfer is $HCH$, with $C$ Gaussian convolution and $H$ the spatial half weight. Its positive Fourier multiplier and the Hilbert–Schmidt operator $C^{1/2}H$ give a positive trace-class transfer. Closing the slice integral gives the determinant above. We evaluate $e^{2p_1}=\det(2048 I-\Delta_{D_1x})/\det(2048 I-\Delta_x)^2$ as a rational. Three axes are diagonalized in $\mathbb Z[\sqrt2]$. In the fourth, with $v_1=2+2048+\lambda_\perp$, the cycle determinant at length $h$ is $v_h-2$, where $v_{2h}=v_h^2-2$. This follows by multiplying over the $h$th roots of unity, or by writing $v_h=w^h+w^{-h}$ with $w+w^{-1}=v_1$. Conjugate modes give integer products. The determinant code also matches 256 four-axis Fourier evaluations, four earlier strip evaluations, and two position-space eliminations.

The second model is the gas in YM-R112 Section 6 with one-link weight $q=1/102$ and $t=2$. In any slicing with time $n$, the factors indexed by spatial axes are a positive constant to the $n$th power. Absorb this constant into the tensor product of $V/n$ copies of $\operatorname{diag}(1,q)$ by multiplying the tensor product by that scalar. Its time-$n$ trace is the symmetric gas partition function. At $(n,2n,a,b)$ its cost is $2nab\log[(1+q^n)^2/(1+q^{2n})]$. Both models satisfy the full trace and permutation hypotheses.

In each model $\kappa_0$ is the **actual** cost at $(t,2t,2t,2t)$, respectively approximately $0.00778212571$ and $0.0123017779$. In particular the gas seed is close to the $0.0125$ threshold. The test encloses each logarithm of a positive rational $v>1$ by rational sums for $2\operatorname{atanh}((v-1)/(v+1))$. It takes twelve positive terms and bounds the tail by a geometric series. A strict comparison uses an upper endpoint for the measured cost and a lower endpoint computed from the seed for the right side. At the seed itself, equality of the two exact expressions is checked algebraically. All decimals in the table are for display.

The third column lists ordered width pairs. Each listed order was computed separately. $P_d$ is the cost at the clipped widths and $z$ is the cost at the final widths. Thus the two comparisons in each row are $P_d\le E_k$ and $z\le M$.

| Model | $n$ | $(\ell_3,\ell_4)$ | $P_d$ | $E_k$ | $z$ | $M$ |
|---|---:|---|---:|---:|---:|---:|
| Gaussian | 1 | (2,16), (16,2) | 7.78212571e-03 | 7.78212571e-03 | 6.22569763e-02 | 1.16731886e-01 |
| Gaussian | 1 | (2,2) | 7.78212571e-03 | 7.78212571e-03 | 7.78212571e-03 | 7.78212571e-03 |
| Gaussian | 2 | (2,16), (16,2) | 1.51403678e-05 | 2.42245923e-03 | 6.05614711e-05 | 1.69572146e-02 |
| Gaussian | 2 | (2,2) | 7.57019463e-06 | 2.42245923e-03 | 7.57019463e-06 | 2.42245923e-03 |
| Gaussian | 4 | (2,16), (16,2) | 1.43270295e-11 | 2.34732348e-04 | 2.86540589e-11 | 7.04197044e-04 |
| Gaussian | 4 | (2,2) | 3.58177431e-12 | 2.34732348e-04 | 3.58177431e-12 | 2.34732348e-04 |
| Gas | 2 | (4,32), (32,4) | 1.23017779e-02 | 1.23017779e-02 | 9.84142233e-02 | 1.84526669e-01 |
| Gas | 2 | (4,4) | 1.23017779e-02 | 1.23017779e-02 | 1.23017779e-02 | 1.23017779e-02 |
| Gas | 2 | (32,32) | 1.23017779e-02 | 1.23017779e-02 | 7.87313787e-01 | 2.76790003e+00 |
| Gas | 4 | (4,32), (32,4) | 4.73008854e-06 | 6.05334960e-03 | 1.89203542e-05 | 4.23734472e-02 |
| Gas | 4 | (4,4) | 2.36504427e-06 | 6.05334960e-03 | 2.36504427e-06 | 6.05334960e-03 |
| Gas | 4 | (32,32) | 9.46017708e-06 | 6.05334960e-03 | 1.51362833e-04 | 2.96614130e-01 |
| Gas | 8 | (4,32), (32,4) | 1.74794828e-13 | 1.46572165e-03 | 3.49589656e-13 | 4.39716496e-03 |
| Gas | 8 | (4,4) | 4.36987070e-14 | 1.46572165e-03 | 4.36987070e-14 | 1.46572165e-03 |
| Gas | 8 | (32,32) | 6.99179312e-13 | 1.46572165e-03 | 2.79671725e-12 | 1.31914949e-02 |
| Gas | 16 | (4,32), (32,4) | 5.96742811e-29 | 8.59335986e-05 | 5.96742811e-29 | 8.59335986e-05 |
| Gas | 16 | (4,4) | 7.45928513e-30 | 8.59335986e-05 | 7.45928513e-30 | 8.59335986e-05 |
| Gas | 16 | (32,32) | 4.77394248e-28 | 8.59335986e-05 | 4.77394248e-28 | 8.59335986e-05 |
| Gas | 32 | (4,32), (32,4) | 8.69389604e-61 | 2.95383334e-07 | 8.69389604e-61 | 2.95383334e-07 |
| Gas | 32 | (4,4) | 1.08673701e-61 | 2.95383334e-07 | 1.08673701e-61 | 2.95383334e-07 |
| Gas | 32 | (32,32) | 6.95511684e-60 | 2.95383334e-07 | 6.95511684e-60 | 2.95383334e-07 |

All 58 comparisons passed in 29 ordered cases. Nine were seed identities and 49 were strict. The Gaussian pair $(2,16)$ illustrates the change from the first version. Its final cost exceeds $1/19$ at $n=1$. At $n=2$, even with $\ell_3=2<2n$, the certified upper bound is $0.0169573$ rounded upward, already below $1/19$. The mixed-width gas cases test the boundary $\ell_j=2n$ and then cross it as the scale grows. Separately, the author's Lemma 1 Rust output and the YM-R107b interval constants replayed byte for byte. The rational scale check covered both sides of $\Lambda=2n$, $r=1$ and $2r=1$, including equality.

## Not done / not checked

The delicate point in applying the sharp estimate at the smallest periods is the time-one diagonal trace. The positive-kernel formula and the indexed plaquette count above discharge that condition. The weakest link in the **physical application** is the inherited charged-transfer estimate for Wilson loops. I checked its box, loop ranges and coefficient against YM-R107b and used its charged-sector identity as a source claim. The neutral scalar sharp estimate has independent Wilson-specific formal evidence. The abstract recurrence has a matching archived transcript. This review did not run Lean or independently reconstruct the author's build environment.

The numerical tests concern two exactly computable models. The Wilson seed on a running-coupling trajectory, a coefficient uniform in infinite transverse volume, a matching upper bound or optimality of the logarithmic loss, and lengths off the stated dyadic grid remain outside this result.
