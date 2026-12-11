# YM-R117r. Independent review of the finite-center tube theorem

**Verdict — accept with corrections.** Both asserted bounds hold for charged
sectors. Each fails for the vacuum, which the quantifiers in Result 1 and 2
include. The disputed sum-of-squares estimate is valid. It gives the
two-sector floor even for the **sum** of the charged sectors. All flux
estimates below concern a finite periodic lattice at fixed coupling.

The Wilson action supplies the two transfer representations, strictly positive
twisted integrals and occupied sectors at $\beta>0$. The small rectangle cost
is a hypothesis. A conjugate pair of fundamental Polyakov loops gives the
Wilson-loop bound below. Averaging the **deficits** of all twists permits the
wide-torus induction with the constants of YM-R118, conditional on its seed.

## Labels

| Statement | Truth label and scope |
|---|---|
| Finite-volume Wilson construction, corrected bounds, static-charge argument and wide-torus extension | **conjectured**, paper derivations under the program's truth standard |
| Abstract two-function inequality with both `TwoDir` hypotheses | **kernel-checked**, `YMR107.area_law_at` as recorded in the existing receipt. The present review read the declaration and proof. |
| YM-R117 integer replay, including the negative twist, independent three-sector gauge test, and scalar comparisons for the wide-torus step | **reproduced**, commands and receipts in `ledger/evidence/YM-R117r/README.md` |
| The numerical enclosures for $c(1/19)$ and $c(1/45)$ | **reproduced**, the interval program matched `ledger/evidence/YM-R107/seed_constants_interval.report.txt` byte for byte, including lines 1–5 |

## Findings and repairs

| Severity | Finding | Repair |
|---|---|---|
| Fatal | None to the intended charged-sector bounds. | Retain their hypotheses, with the domain corrections below. |
| Substantive | Items 1 and 2, lines 9–12 of YM-R117, include $e=0$. At the vacuum $\rho_0=1$ contradicts both claimed upper bounds. | Quantify over $e\ne0$. State the separate vacuum **cost** estimate. |
| Substantive | Lines 70 and 127 lose a factor approaching two at the initial rectangle. Concentration of the charged weight in one sector is already covered by the two-sector calculation. | Use $H\le S^2$ in the total comparison as well as the vacuum comparison. Apply the iteration to the charged sum. |
| Substantive for application | The abstract draft leaves the Wilson hypotheses open. Its sector hypotheses alone specify neither a loop insertion nor transverse transfer operators. | Use the Wilson action and the oriented center sheet as below. For YM-R118, transport each twist separately and average on returning to flux. |
| Minor | The endpoint $\kappa=0$ makes $\log(1/y)$ undefined. Some enumerated doublings fall outside the small-cost gate despite the wording at line 145. | Treat zero mass before taking logarithms. Distinguish ungated algebra checks from applications of the theorem. For example, the $1\times1$ to $2\times1$ doubling has $e^\kappa=45^2/891=25/11$. |
| Minor | The upper bound described in line 76 of YM-R117 concerns the twist **deficit**. | Write $1-Z^{(k)}/Z$ and use its exact Fourier expression below. |
| Minor | Line 36 calls the one-link weight in YM-R107b, Lemma A, a heat kernel. | Use the Wilson plaquette exponential and its character expansion. |

## The Wilson sectors and the oriented sheet

Fix $G=SU(N)$, $N\ge2$, normalized product Haar measure, a periodic
hypercubic lattice and $w(g)=\exp[(\beta/N)\operatorname{Re}\operatorname{tr}g]$,
$\beta>0$. Put $z=\omega I$ with $\omega=\exp(2\pi i/N)$. On the stack of
oriented $12$ plaquettes at a fixed pair $(x_1,x_2)$, one per transverse
site, replace $w(U_p)$ by $w(z^kU_p)$. The resulting integral $Z^{(k)}$
is **strictly positive** for each $k$, since its integrand is positive at
every link configuration. The stack in two dimensions is one plaquette.

Choose direction 1 as time. On the slice-link Hilbert space let $\Pi$ average
over site gauge transformations, $K_0$ be the tensor product of one-link
convolutions by $w$, and $M$ multiply by the square root of the product of
spatial plaquette weights. The timelike plaquettes give the one-link kernels
in temporal gauge. Integrating the intervening time links averages their
endpoints over the site gauge transformations, hence
$T=M\Pi K_0\Pi M$ and $Z=\operatorname{Tr}T^{L_1}$.
Equivalently restrict to $\operatorname{ran}\Pi$. The convolution multiplier
on an irreducible representation $r$ is $\widehat w_r/d_r$ in the convention
$w=\sum_r\widehat w_r\chi_r$. Expanding the exponential in tensor powers
of the fundamental and its dual gives nonnegative multiplicities and
strictly positive coefficients for every irreducible. Indeed the exterior
powers of the fundamental occur in tensor powers, and their highest weights
generate all dominant weights. The expansion converges with
$\sum_r d_r\widehat w_r=w(1)<\infty$. Thus one-link convolution is
positive and trace class (multiplicity $d_r^2$), $K_0$ commutes with
$\Pi$, and $T$ is nonnegative and trace class. On gauge-invariant functions
its quadratic form is strictly positive on each nonzero vector, since $M$
is positive and invertible and $K_0$ has positive Fourier multipliers.

Multiply all positively oriented direction-2 links across one periodic cut
of the slice by $z$. The induced pullback $C$ is a unitary with $C^N=1$.
The center factors cancel in spatial plaquettes and between adjacent slices
when both slices are changed. Thus $[C,T]=0$. A single insertion of $C^k$
in the time trace changes only the links across the gluing seam and inserts
precisely the indicated stack. Choose the sign of the cut generator to agree
with its plaquette orientation. With $P_e=N^{-1}\sum_k\omega^{-ke}C^k$,

$$
A_e=\operatorname{Tr}(P_eT^{L_1})
=\operatorname{Tr}_{P_e\mathcal H}\!\left[(T|_{P_e\mathcal H})^{L_1}\right],
\qquad
Z^{(k)}=\operatorname{Tr}(C^kT^{L_1})=\sum_e\omega^{ke}A_e .
$$

Here $\mathcal H$ can be taken gauge invariant. Each $P_e\mathcal H$ is
nonzero. For instance, a normalized trace of a winding fundamental line,
raised to the power $e$ (or its conjugate with the opposite cut convention),
has charge $e$, is continuous, and is nonzero near the identity. The constant
function treats $e=0$. Strict positivity of the quadratic form now gives
$A_e>0$ on **every** finite box. At $\beta=0$ the charged weights vanish.

Complex conjugation of slice wave functions commutes with the real transfer
kernel and the cut pullback. It interchanges $P_e$ and $P_{-e}$, proving
$A_e=A_{-e}$ including multiplicities. For Wilson $SU(N)$ the change of
links $U\mapsto\bar U$ also gives $Z^{(k)}=Z^{(-k)}$ directly.
Exchanging axes 1 and 2 reverses the oriented plane. The identification
before charge conjugation is $Z^{(k)}(x,y)=Z^{(-k)}(y,x)$ and
$A_e(x,y)=A_{-e}(y,x)$. Choosing the opposite cut in the second slicing
absorbs that sign. Either convention gives symmetric numerical weights and a
positive trace representation separately in both large directions.

For a compact group with cyclic center the same construction works with a
continuous, real, inversion-even central weight, pointwise nonnegative, with
nonnegative character coefficients. Finiteness of the one-link trace is
understood (it equals $w(1)$ for a continuous positive-type weight).
Strict positivity of $w$ suffices for strictly positive twisted integrals.
Weights with zeros give a positive twist exactly when the twisted integrand
is positive on a set of positive Haar measure. Strictly positive character
coefficients and $w>0$ give occupation of all central characters: each
occurs in an irreducible by decomposing the regular representation under
the finite center, and its winding character gives a slice vector.
With merely nonnegative coefficients some sectors can be empty.
Pointwise positivity controls the integrals. Positivity of the character
coefficients controls the kinetic quadratic form. The signed example below
separates these two properties.

For each nonzero positive sector trace, its powers give $b_e\le a_e^2$
and the sharp scalar contraction $p_i(D_ix)\le(29/50)p_i(x)^2$ whenever
$p_i(x)\le1/9$ (YM-R107, Lemma 3). Together with exchange this gives
`TwoDir` for Wilson. The same argument applies to $Z$ in every direction.
The cost bounds $1/19$ at one rectangle and $1/80$ at the wide-torus seed
are additional assumptions. Isotropy gives the permutation symmetry used
for the latter argument.

## The rectangle

Fix one doubling. Write $a_e=A_e(x)$, $b_e=A_e(D_i x)$,
$Z_a=\sum a_e>0$, $Z_b=\sum b_e>0$, $u=Z_b/Z_a^2=e^{-\kappa}$,
$y=e^\kappa-1$ and assume $0\le\kappa\le1/19$. Assume nonnegative
weights, $b_e\le a_e^2$ and nonnegative real Fourier twists at $x$.
Fourier inversion and the triangle inequality give $a_e\le a_0$, hence
$a_0>0$. Set $\rho_e=a_e/a_0$ and $S=\sum_{e\ne0}\rho_e$. Then

$$
u\le\frac{\sum a_e^2}{Z_a^2}\le\frac{a_0}{Z_a}=\frac1{1+S}.
$$

Consequently $0\le S\le y<1/18$ (use $e^v<1/(1-v)$ for $0<v<1$).
With $H=\sum_{e\ne0}\rho_e^2$ the difference $S^2-H$ is the sum of the
ordered cross terms $\rho_e\rho_f$ for distinct charged indices. In
particular subtracting $H$ permits the lower comparison

$$
\frac{b_0}{a_0^2}\ge u(1+S)^2-H\ge u(1+S)^2-S^2
=u+uS(2-yS)\ge u.
$$

This proves the vacuum comparison in YM-R117, lines 58–68. Keeping $H$ one
line earlier in the total comparison gives $(1+S)^2\le(1+y)(1+H)
\le(1+y)(1+S^2)$, hence $2S\le y(1+S^2)$. In particular

$$
\rho_e\le S\le \frac{y}{1+\sqrt{1-y^2}}\le\frac y2(1+y^2),
\qquad e\ne0.
$$

The small quadratic root $s_-$ follows from $S<1$. Since $s_-\le y$
and $2s_-=y(1+s_-^2)$, it also satisfies the last bound. Substituting
$S\le y$ directly into $2S\le y(1+S^2)$ gives the same familiar estimate.
For $\kappa=0$ only the vacuum is occupied and $b_0=a_0^2$.
A logarithmic floor uses $\kappa>0$, or a separate zero-sector convention.

The small root is sharp uniformly over the abstract class: for even $N$
take rank-one traces only in sectors $0,N/2$, with ratio $s$ small enough at the
rectangle. Then $b_e=a_e^2$, the twists are positive, $H=S^2$ and
$y=2s/(1+s^2)$. For strictly occupied sectors this extremum is approached
by adding arbitrarily small conjugation-symmetric exponential weights. For
odd $N$, conjugate pairs give $H\le S^2/2$ and hence the stronger
$2S+(1-y)S^2/2\le y$. In particular the possibility of concentration at a
self-conjugate charge does not cost a factor of two in the uniform floor.

## Dyadic propagation and the Lean hypotheses

Keep the transverse sides fixed. For $D_i$ doubling a large side write
$p_i(F)=2F-F\circ D_i$. Let $A_*=\sum_{e\ne0}A_e$, $F_0=\log A_0$,
$B_j=(2^jn,2^{j+1}n)$ and $s_j=S(B_j)$. The same argument works for
one charged sector. The sharp trace estimate and vacuum exchange give
`TwoDir` for $F_0$. Under the weaker abstract hypotheses in YM-R117 this
is assumed. The charged inequality $A_*(D_ix)\le A_*(x)^2$ follows by
summing the sector inequalities and retaining the cross terms on the right.

Put $t=2^jn$, $k_j=p_1(F_0)(t,2t)$. The rectangle estimate gives
$k_0\le\kappa$. By `YMR107.iterate` (lines 126–152),
$0\le k_j\le(5/12)((12/5)k_0)^{2^j}\le k_0\le1/19$.
By exchange at the square and contraction on the vacuum,
$p_2(F_0)(2t,2t)\le(29/50)k_j^2$ (`square_cost_le`, lines 86–93).
Twice using the charged square bound gives $A_*(2t,4t)\le A_*(t,2t)^4$.
For the vacuum the exact double application gives
$A_0(2t,4t)=A_0(t,2t)^4\exp[-2k_j-p_2(F_0)(2t,2t)]$. Thus

$$
s_{j+1}\le \exp[2k_j+(29/50)k_j^2]\,s_j^4
\le \exp[(51/25)\kappa]\,s_j^4 .
$$

This derivation also covers a charged weight that becomes zero. Summing
$1+4+\cdots+4^{m-1}$ bounds the total exponent loss by
$(17/25)\kappa(4^m-1)$. Consequently for $\kappa>0$

$$
\rho_e(B_m)\le s_m\le e^{-4^m c(\kappa)},\qquad
c(\kappa)=\log(2/y)-\log(1+y^2)-(17/25)\kappa,\qquad e\ne0 .
$$

This recovers $c(1/19)>3.57$ and $c(1/45)>4.47$, with the same
decreasing $c$ as in YM-R107b. Replacing the initial bound by the small
root improves it further. The weaker bound of YM-R117 follows by using
$s_0\le y$ instead. Its estimate $933/475$ also follows from $y<1/18$,
$\log18>2$, and $(17/25)/19=17/475$. Positivity at the initial
rectangle is enough for the Fourier comparison. At a zero initial charged weight,
the square inequalities propagate zero through both doublings.

**Scope of the existing formal result.** In `TwoDirectionAt.lean`,
lines 42–47, `TwoDir` includes symmetry, two nonnegative costs and
both small-cost contractions. Lines 269–274 of `YMR107.area_law_at`
require this structure for **both arguments**. Nonnegative charged costs
alone do not instantiate it. Lines 157–178 explain why the weaker paper
argument works: after subtraction of the two box identities the two charged
costs occur with a plus sign. In the draft's notation $q=(12/5)\kappa$
does meet $(12/5)k_0\le q\le12/95$, so `kappa_le_of_iter`, lines
181–188, applies to the vacuum alone at every scale. Its use in the draft
requires no new vacuum induction. The weakened two-function statement has
no separate kernel check. In Wilson
theory every $A_e$ is a symmetric trace in both directions. So is $A_*$
by taking the direct sum of the charged blocks, with integer multiplicity
one for each block. Thus one can apply the actual formal inequality on paper
to $(\log A_0,\log A_*)$ with $k=0$, $q=(12/5)\kappa$,
$v=\log(2/y)-\log(1+y^2)$, or to the corresponding individual pairs.
Values on zero side lengths may be assigned arbitrarily. Each hypothesis is
only imposed on positive sides.

## Scope of the negative-twist example

With $\gamma=(1,1,2,1)$ the diagonal operator
$T_y=\operatorname{diag}(\gamma_e^y)$ and
$C=\operatorname{diag}(1,i,-1,-i)$ realize the sector traces at every
$x$. The other slicing gives the same weights. Every sector cost vanishes,
so the contraction holds. At $(2,4)$ the twists in order are
$(259,-255,255,-255)$, and at $(4,4)$ the total is $65539$.
Thus $1<e^\kappa=67081/65539<21/20$, yet $\rho_2=256$,
$S=258$ and $\rho_2(B_j)=256^{4^j}$. The step that fails is vacuum
dominance: the near-pure total trace is concentrated at $e=2$. The vacuum
cost comparison itself still holds, with $b_0/a_0^2=1$.

This is an element of the abstract trace class after deleting the twist
hypothesis. It even has a two-dimensional **signed** plaquette realization:
on $\mathbb Z_4$, take $w(g)=\sum_e\gamma_e i^{eg}$, with values
$(5,-1,1,-1)$ in cyclic order. With normalized Haar measure the Fourier
eigenvalues are $\gamma_e$, and integration over every link on a torus
forces the same plaquette character everywhere. This gives exactly
$A_e=\gamma_e^{xy}$. The negative weights exclude a positive Boltzmann
measure, in particular Wilson theory. Positive Fourier coefficients alone
cannot ensure nonnegative twists.

Nonnegative twists are sufficient, and stronger than needed. The total
trace square always gives $\max a_e/Z_a\ge u>1/2$ at this gate. The
unique majority index is self-conjugate. For odd $N$ it must be zero even
without a twist sign. For even $N$, if it were $N/2$, its contribution to
$Z^{(1)}$ would be $-a_{N/2}$ and the remaining terms have smaller total
modulus. Thus even $Z^{(1)}\ge0$ suffices under charge conjugation here.

## Fundamental Wilson rectangles and flux energies

On the square $L\times L$ take $L=2^{m+1}n$, $t=L/2$ and keep the
transverse sides fixed. Normalize the fundamental trace by $N$. First use
direction 1 as time. Denote the ordinary transfer operator on all flux
sectors by $\mathcal T$. Let $\mathcal T_Q$ act with static color spaces
$\mathbb C^N\otimes\overline{\mathbb C^N}$ at the two endpoints of the
spatial segment. In $\mathcal T_Q$ the gauge integral inserts the endpoint
representations $D(V_0)\otimes\overline{D(V_R)}$. It is the orthogonal
projection onto joint gauge invariants. Compression of $K_0\otimes I$ by
this projection, sandwiched by $M$, gives $\mathcal T_Q\ge0$. The open spatial
line defines an operator $B$ of multiplication by its matrix entries
with $B^*B=N I$ by unitarity. Time-link integration with those two
endpoint indices gives, for the rectangle and the normalized winding
traces $P$ at its endpoints,

$$
\langle W\rangle
=\frac{\|\mathcal T_Q^{T/2}B\,\mathcal T^{(L-T)/2}\|_2^2}{NZ},
\qquad
C_P:=\langle \overline{P(0)}P(R)\rangle
=\frac{\operatorname{Tr}\mathcal T_Q^L}{N^2 Z}.
$$

Here the integer $T$ in the exponents is the time extent of the loop.
The first identity contracts the open line at
the two ends of the static time interval. Closing the two color indices
independently for the full time circle yields the second identity. Schatten
Hölder with exponents $2L/T,\infty,2L/(L-T)$ gives
$0\le\langle W\rangle\le(N^2 C_P)^{T/L}$, including $T=L$ with the
last norm an operator norm. This is the color normalization of YM-R107,
Theorem 10, lines 168–173.

Use direction 2 as time for $C_P$. Write $T_e$ for the flux blocks on the
slice of length $L$, $\lambda_e=\|T_e\|$,
$\lambda_*=\max_{e\ne0}\lambda_e$, $A_e(t)=\operatorname{Tr}T_e^t$.
Multiplication by $P$ has norm at most one and maps $e$ to $e+1$ modulo
$N$, with its adjoint reversing the shift. The two-line trace is a sum
of positive terms
$\operatorname{Tr}(T_e^{L-R}P^*T_{e+1}^R P)$, each bounded by
$A_e(L-R)\lambda_{e+1}^R$. The vacuum purity gives

$$
1\le h:=A_0(t)/\lambda_0^t\le e^{k_m}\le e^\kappa,\qquad
(\lambda_*/\lambda_0)^t\le X:=h S(B_m)<1.
$$

Indeed $\operatorname{Tr}T_0^{2t}\le\lambda_0^t A_0(t)$,
$\lambda_e^t\le A_e(t)$, and $S(B_m)\le e^{-4^mc(\kappa)}$
at the gate. For $R\le t$ divide the trace by $Z\ge\lambda_0^L$.
The $e=0$ term is at most $h X^{R/t}$ because
$A_0(L-R)/\lambda_0^{L-R}\le h$. For the sum over $e\ne0$,
$\lambda_{e+1}\le\lambda_0$ and
$\sum_{e\ne0}A_e(L-R)\le\lambda_*^{t-R}A_*(t)$. This bounds the
sum by $X^{2-R/t}\le X^{R/t}$. In particular the charged-to-charged
transitions have all been included. We obtain for $1\le R\le L/2$,
$1\le T\le L$

$$
\langle W(R\times T)\rangle
\le C_N^{T/L}S(B_m)^{2RT/L^2}
\le C_N^{T/L}\exp[-c(\kappa)RT/(2n^2)],
\qquad C_N=N^2 e^{1/19}(1+e^{1/19})<9N^2/4 .
$$

Here $(1+h)X^{R/t}\le(1+h)h S(B_m)^{R/t}$.
For each charge $\epsilon_e(L)=\log(\lambda_0/\lambda_e)$ satisfies
$\rho_e(B_m)\ge e^{-\kappa}e^{-t\epsilon_e(L)}$, so
$\epsilon_e(L)\ge(c(\kappa)-\kappa)L/(2n^2)$ for $e\ne0$.
The rectangle estimates supply the small charged weight and the vacuum
purity. The static-charge and winding-line identities are additional
information from the gauge theory.

## The wide-torus induction

Use the second version of YM-R118, Section 1, lines 47–68, and Theorem 2,
lines 89–123 (source fingerprint in the evidence README). Let
$d_k=1-Z^{(k)}/Z$, $\delta_k=-\log(1-d_k)$, and let an overbar here
denote the uniform average over **all** $N$ twists, including $k=0$.

| Input of YM-R118 | Finite-center replacement |
|---|---|
| (A), strict vortex deficit | For $\beta>0$ and $k\ne0$, $0<Z^{(k)}<Z$. The upper inequality follows from $A_1>0$ and $1-\cos(2\pi k/N)>0$. Thus $0<d_k<1$, with $d_0=0$. Individual charged ratios are strictly between zero and one by strict twist positivity and Fourier inversion. $S<1$ is required only where the small-cost estimate or the induction supplies it. |
| (B), initial rectangle | Both $S$ and every charged ratio are bounded by $y(1+y^2)/2$. At $\kappa\le1/200$ this is less than $1/300$. |
| (F), doubling the plane | $S(2n,4n)\le e^{(51/25)\kappa}S(n,2n)^4$ and the same holds individually. This implies the required $68/25$ version and the factor $1.02$ at $\kappa\le1/200$. |
| (W), Wilson loop and energy | The preceding section supplies $C_N^{T/L}S^{2RT/L^2}$ and $\rho_e\ge e^{-\kappa-t\epsilon_e}$. This uses the fundamental representation and the action. (W) is used in Theorem 3 of YM-R118, after the induction of Theorem 2. |
| Transverse twisted trace | For $j=3,4$, the entire stack consists of spatial $12$ plaquettes repeated in each $j$-slice. Their modified square-root weights form $M_k>0$. Time links still give $\Pi K_0\Pi$. Thus $Z^{(k)}=\operatorname{Tr}[(M_k\Pi K_0\Pi M_k)^{x_j}]$, with the same $29/50$ contraction and $1/9$ gate for each twist. Exchanging axes 3 and 4 preserves the stack. |

The two numerical bounds in (B) and (F) at $1/200$ follow, for example,
from $e^v\le1/(1-v)$ for $0\le v<1$. The corrected rectangle and
dyadic arguments alone give (B) and (F). The action gives strict (A),
the loop insertions in (W), and the transverse twisted traces.

**The conversion required between steps.** The binary scalar identity
$S=\tanh(\delta_k/2)$ does not hold for general $N$. Even $S<1$ can
fail away from the gate: $a_0=1$, $a_e=s$ for $e\ne0$ gives positive
twists and $S>1$ whenever $1/(N-1)<s<1$. For
$N=3$ both nonidentity twists have
$Z^{(k)}/Z=(1-S/2)/(1+S)$. For composite $N$ a nonprimitive twist can
even give zero coefficient to some charged sectors. For even $N$ the
order-two twist gives the binary identity for the ratio of odd to even
mass, which need not control the nonzero even charges. Averaging the
Fourier identity gives an exact replacement:

$$
d_k=\frac{\sum_{e\ne0}(1-\cos(2\pi ke/N))\rho_e}{1+S},
\qquad \bar d=\frac{S}{1+S},\qquad 0\le d_k\le\frac{2S}{1+S}.
$$

Thus $1-Z^{(k)}/Z\le2e^{-4^m c(\kappa)}$ in the tube for every twist.
When $S<1$, the bound $-\log(1-d)\le d/(1-\max_k d_k)$ yields

$$
\max_k\delta_k\le\frac{2S}{1-S},\qquad
\bar\delta\le\frac{S}{1-S}.
$$

Conversely $\bar d\le\bar\delta$, so $\bar\delta\le E<1$ implies
$S\le E/(1-E)$. This last conversion needs the **mean** bound to keep
the constants below. The transverse trace estimate applies to each
$Z^{(k)}$. Applying it to an average of partition functions would require
a separate trace argument.

**Closure on the grid of Theorem 2.** Assume its periodic seed
$p_1(t,2t,2t,2t)\le1/80$. Put $s=2^j$,
$n_j=8st$, $w_j=32s^2t$, $r=R_j=100^{-s^2}/3$ and
$I_j=\{2^it:1\le i\le2j+6\}$. The cost estimates (C1)–(C3)
concern only $\log Z$. The four-dimensional trace, permutation symmetry
and scalar contraction established above give the hypotheses of YM-R112,
Lemmas 1 and 2 (own-side monotonicity follows from convexity of the log
trace). In its Lemma 2 use $\theta\le1/2$. On $I_j^2$ its bound for the
short-side cost at $n_j$ is $(8s-1)^2 2^{-8s}/40$, at most
$49/10240<1/200$: the ratio under $s\mapsto2s$ is at most
$(15/7)^2 2^{-8s}<1$. This is (C1).

For either active transverse direction at plane $(n_{j+1},2n_{j+1})$,
permute the side of length $w_j$ to the first axis, and start it at
$n_{j+1}=16st$ instead. The other transverse side is at most $8w_j$
even in (C3). YM-R112, Lemma 2 then bounds the initial cost by
$(16s-1)2^{-16s}/40\le2^{-15s}<1/9$. Doubling the first side until
it reaches $w_j=2s\,n_{j+1}$ raises this bound to the power $2s$,
since the own-side contraction coefficient is below one. Therefore
both active costs are at most $2^{-30s^2}\le R_j^2$, proving (C2)
and (C3).

At $j=0$, (C1) and (B) give $S\le1/300=R_0$ on the entire initial
grid. Suppose $S\le r$ on $I_j^2$. On doubling the plane at the old
widths we have $S'\le1.02r^4$ by (F). At this new plane the above
conversion gives $\max_k\delta_k\le2.05r^4$ and
$\bar\delta\le1.03r^4$ throughout $I_j^2$, since $r\le1/300$.

Write $x=r^2\le1/90000$. In either transverse direction YM-R118,
Lemma 1, propagates each $\delta_k$ from widths $w_j,2w_j$ to
$4w_j,8w_j$. If the old pointwise maximum is $M$ and the old mean is
at most $D$, uniformly on the relevant grid, and $x+M\le1/9$, the
enlarged grid satisfies

$$
M'\le4\{M+0.3(x+M)^2\},\qquad
D'\le4\{D+0.3(x+M)^2\}.
$$

For the mean inequality first apply Lemma 1 with its actual input
$\delta_k(2w_j)$ for each $k$ and use $x+M$ only for the quadratic
error. Then average at fixed widths. The old widths are already covered
by the same upper bounds. The lemma follows for each twist from
$\delta_k(D_i b)=2\delta_k(b)+p_i^{(k)}(b)-p_i(b)$, nonnegativity
of $\delta_k$, and the sharp contraction for $p_i^{(k)}$. Its quadratic
error coefficient is $3/10$.

Initially $M\le2.05x^2$, hence $x+M\le1.001x$. After extending the
third side, $M'\le4(2.05+0.3\cdot1.001^2)x^2<9.41x^2$, giving
$x+M'\le1.001x$ for extension of the fourth side. Both gates hold.
After the two extensions the mean is bounded uniformly by

$$
\bar\delta\le [16\cdot1.03+(4.8+1.2)1.001^2]r^4<23r^4 .
$$

Consequently $S\le23r^4/(1-23r^4)<24r^4<27r^4=R_{j+1}$ on
$I_{j+1}^2$. Thus the finite-center conclusion on the full grid is

$$
 S(n_j,2n_j,a,b)\le\tfrac13\,100^{-4^j},\qquad
 a,b\in I_j,\ j\ge0 .
$$

The coefficient of the plane area in $-\log S$ is at least
$\log(100)/(128t^2)>1/(28t^2)$. The integer checks in `wide_step.rs`
reproduce the bounds for the maximum and the mean. YM-R117 by itself lacks the Fourier
conversion and the transverse argument. With these repairs the open
physical input is the seed. The vector of twists and its mean have no
kernel check here.

## Evidence

The object reviewed is `notes/YM-R117-center-zn.md` at `1bdbd66` and its
companion task and evidence. Source comparisons included YM-R107, Lemmas
1–3 and Theorem 10, YM-R107b, Lemma A and Theorems 1–2, YM-R112, Lemmas
1–2, `TwoDirectionAt.lean` and its prior receipt, and YM-R118, Lemma 1
and Theorem 2. File paths in this section are relative to the program
directory. Exact commands and digests are in `ledger/evidence/YM-R117r/README.md`.

**Original replay.** The 12,152 bytes of `zn_tube.rs` standard output
matched the deposited transcript by `cmp`. This includes the $N=4$ sign
failure, the twelve $\mathbb Z_3$ tori and ten doubling checks. On a
two-dimensional torus link orthogonality equates neighboring character
indices, so with normalized Haar measure $(5,2,2)$ gives
$A_e=(3,1,1)_e^{\,V}$ for area $V$. The original unnormalized link sums
multiply by $3^{2V}$, explaining $(27,9,9)_e^{\,V}$ on every torus.
A single shifted plaquette inserts its character once. A winding-line value
bin is a different observable, as the failed square tests show.

**Independent exact test with positive vacuum cost.** Use the nonabelian
Heisenberg group of order 27 with center $\mathbb Z_3$ in two dimensions.
For triples in $\mathbb F_3^3$ the product is
$(a,b,c)(x,y,z)=(a+x,b+y,c+z+ay)$. The real plaquette weight is
$w=38+9\,\mathbf1_{\rm center}+27\,\mathbf1_{\rm identity}$.
Normalized convolution is the sum of 38 times the Haar projection, the
center projection and the identity. Of the nine one-dimensional characters
of the abelianization, the trivial one has multiplier 40 and the other
eight have multiplier 2. The two degree-three representations have the
two nonzero central charges and multiplier one (the cyclic shift and
diagonal clock on three basis states give these irreducibles, and
$9+2\cdot3^2=27$). Gluing the faces by Haar convolution leaves a handle
integral over two holonomies $g,h$, with density $w^{*V}(z^k[g,h])$.
Schur orthogonality gives
$\int\chi_r([g,h])\,dg\,dh=1/d_r$, canceling the $d_r$ in the
convolution density. The predicted sectors are therefore

$$
(A_0,A_1,A_2)=(40^V+8\cdot2^V,\ 1,\ 1).
$$

The oracle in `heisenberg_torus.rs` computed each twist by group
multiplication, convolution and summation over the handle, and recovered
the predicted sectors for every $V=1,\ldots,16$. At $1\times2$ a direct
sum over all $27^4$ link assignments independently gave
$(Z^{(0)},Z^{(1)},Z^{(2)})=(1634,1631,1631)$. The rectangle has
$e^\kappa=2669956/2560130$, $0<\kappa<1/19$, and
$e^{k_0}=2663424/2560128>1$. The test checked $k_0\le\kappa$ and
$2S\le y(1+S^2)$ by integer comparison. At the first dyadic step

$$
\frac{\rho_1(2,4)}{\rho_1(1,2)^4}
=\frac{7093827403776}{6553600002048}>1.
$$

Thus deleting the propagation loss really fails here. With
$h=A_0(1,2)/40^2$, the check $h^2\le e^\kappa$ and
$A_0(2,4)\ge(40^2)^4$ bound that quotient by $e^{2\kappa}$,
within the stated budget. For $S$ it is a factor eight smaller.
On the $2\times2$ torus the oracle also checked both Wilson-loop
comparisons for one plaquette in the three-dimensional charge-one
representation. The squared loop expectation was bounded by nine times the
conjugate winding-pair expectation, which in turn obeyed the sector estimate
$C_P\le h(1+h)S$.

## Not done / not checked

The Wilson applications and the induction with a vector of twists are
paper results. The prior Lean receipt was inspected without a new build.
The exact tests concern finite gauge groups, including one loop geometry.
The four-dimensional seed, a continuum limit, a mass gap and a literature
priority claim remain outside this review.
