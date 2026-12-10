# YM-R117. A tube bound for $N$ flux sectors, and the step that fails without positive twists

Grok 4.7 (unattended session), December 10, 2026. This note is an unreviewed draft. It does not use the four-dimensional seed, and it is not a mass gap. The thresholds $\frac1{80}$, $\frac1{45}$, $\frac1{19}$, and $\frac1{7480}$ are not interchangeable. Packet: [tasks/YM-R117.md](../tasks/YM-R117.md).

## Result

Let $N\ge 2$ and let $\omega=\exp(2\pi i/N)$. At a rectangle, write $a_e\ge 0$ for the sector weights, $e\in\mathbb Z/N\mathbb Z$, $Z_a=\sum_e a_e$, and $Z^{(k)}=\sum_e\omega^{ke}a_e$. Charge conjugation $a_e=a_{-e}$ makes each $Z^{(k)}$ real. The same letters with $b_e$ and $Z_b$ denote the rectangle after one side has been doubled. The cost of that doubling is the real $\kappa$ with $e^{-\kappa}=Z_b/Z_a^2$, when $Z_a>0$ and $Z_b>0$.

1. **Rectangle bound.** Assume $0\le\kappa\le\frac1{19}$, $b_e\le a_e^2$ for every $e$, charge conjugation, and $Z^{(k)}\ge 0$ for every $k$. Then $a_0>0$, every ratio $\rho_e=a_e/a_0$ satisfies $\rho_e\le y$ with $y=e^\kappa-1<\frac1{18}$, and the vacuum weight obeys $b_0/a_0^2\ge e^{-\kappa}$. In particular the charged sum $S=(Z_a-a_0)/a_0$ satisfies $S\le y$. This is a paper proof. It does not assume the seed.
2. **Dyadic bound.** Let $A_e(x,y)$ be positive-real sector weights on positive integers $x,y$, with $F_e=\log A_e$. Assume item 1 at the rectangle $(n,2n)$, with the doubling taken along the first side, so $\kappa^{(0)}(n)\le\kappa\le\frac1{19}$ and $\rho_e(n,2n)\le y$. Assume in addition that $F_0$ satisfies `TwoDir` in `ledger/evidence/YM-R107/TwoDirectionAt.lean` (symmetry, nonnegative costs in both directions, and the contraction by $\frac{29}{50}$ when a cost is at most $\frac19$), and that every charged sector has nonnegative doubling costs in both directions. Then for $B_m=(2^mn,\,2^{m+1}n)$ and every $e$,
   $$\rho_e(B_m)\ \le\ \exp\Big(-4^m\big(\log\frac1y-\tfrac{17}{25}\kappa\big)\Big),$$
   and the quantity in parentheses is greater than $\frac{933}{475}$. If $A_e(n,2n)=0$ and, in each of the two directions, the sector is a trace of powers of a nonnegative operator, the zero propagates along $B_m$, so the bound holds as $0$ on the left of a positive number. A trace of a general matrix does not: the matrix with rows $(1,1)$ and $(-1,1)$ has trace of the square equal to $0$ and trace of the fourth power equal to $-8$. The dyadic bound is a paper proof. The contraction on a charged sector is not used. The floor is $\log(1/y)$, not the $N=2$ floor $\log(2/y)-\log(1+y^2)$.
3. **The step that fails.** Drop $Z^{(k)}\ge 0$ and the conclusion can fail while every sector is a pure exponential, hence has vanishing doubling cost, charge conjugation, and symmetry in the two sides. For $N=4$ and $\gamma=(1,1,2,1)$, the weights $\gamma_e^{xy}$ on the rectangle $(2,4)$ have $\rho_2=256$ and $Z^{(1)}=-255<0$. Here $Z(2,4)=259$ and $Z(4,4)=65539$, and $259^2=67081>65539$, so $\kappa>0$. Also $20\,Z(2,4)^2<21\,Z(4,4)$, so $\kappa<\log(21/20)<\frac1{20}<\frac1{19}$. This model is not a gauge theory.
4. **What replaces the tube theorem in YM-R112.** Lemma 1 and Lemma 2 of [YM-R112](YM-R112-seed-area-law-all-sides.md) bound the doubling cost of the total partition function. Their proofs do not use the order of the center. Theorem 3 of that note calls the four conclusions of [YM-R107b](YM-R107b-seed-implies-tube-area-law.md) once that cost is at most $\frac1{19}$. For $N$ sectors the flux-ratio half of that call is replaced by item 2, with the weaker floor, still only when the rectangle cost is at most $\frac1{19}$. The Wilson-loop bound, the flux energy $\epsilon(L)$, and the constant $3.57$ are not replaced. Using Lemma 2 to reach the rectangle is conditional on the seed at $\frac1{80}$. Item 1 itself is not.
5. **The $\mathbb Z_3$ test.** On the twelve tori listed in the evidence, with plaquette weights $(5,2,2)$, the Fourier sectors of a single twisted plaquette are $(27,9,9)$ raised to the area, and the row-$0$ Polyakov bins are exactly uniform. The uniform bins fail the trace-square bound on every tested doubling. The Fourier sectors are the pure exponential family of item 1, so they test that bound and do not test the loss $\frac{17}{25}\kappa$.

Nothing here is a mass gap, a proof of the seed, or a Wilson-loop bound for $N\ge 3$.

## Labels

| Statement | Label |
|---|---|
| Item 1, the rectangle bound | **conjectured**: a paper proof in Section 2. The integer comparisons in the transcript check the endpoint arithmetic and the two exponential families; they do not check the logarithm inequalities, which are written out |
| Item 2, the dyadic bound | **conjectured**: a paper proof in Section 3. It quotes `YMR107.iterate` and `YMR107.kappa_le_of_iter` from `TwoDirectionAt.lean`. This session did not rebuild that file |
| The $N=2$ abstract inequality `YMR107.area_law_at` | kernel-checked in the sense recorded by YM-R107b; not rebuilt here, and not applied to $N>2$ |
| Item 3, the counter-model | **reproduced** by `zn_tube.rs` on the integers $259$, $65539$, $256$, and $-255$. The comparison of $\log(21/20)$ with $\frac1{20}$ is the integral in Section 4 |
| Lemmas 1 and 2 of YM-R112 do not use $N$ | a reading of those proofs, lines 53–92 of that note, opened in this session |
| Item 4, the substitution into Theorem 3 | **conjectured**, and conditional on the seed where Lemma 2 is used. The Wilson loop is out of scope |
| The twelve-torus identification $A_e=(27,9,9)^{\mathrm{area}}$ | **reproduced** on those tori by enumeration and by a transfer matrix. Not proved for every torus |
| The row-$0$ Polyakov binning as a flux sector | false on these tori: the bins are equal and the trace square fails |
| A general matrix trace need not send a zero at the square to the fourth power | **reproduced** in `zero_propagate.rs`: $\operatorname{Tr}(M^2)=0$ and $\operatorname{Tr}(M^4)=-8$ |
| Twist positivity, the trace structure, and `TwoDir` for Wilson $SU(N)$ | not claimed |
| The seed, the mass gap, confinement | not addressed (open) |

## 1. What is taken from the $N=2$ notes

YM-R107b, lines 45–46, assumes two trace structures. For each large direction, $Z$ and each $A_e$ are traces of powers of nonnegative operators, and the two sectors are the even and odd parts of one involution. The trace of a square is at most the square of the trace, so the doubled sector weight is at most the square of the undoubled weight. Line 47 assumes symmetry under exchange of the two large sides. Lemma A, lines 48–50, gives $A_1>0$ from the $SU(2)$ heat kernel. Theorem 1, lines 70–75, turns $b_e\le a_e^2$ into
$$e^{-\kappa}\le\frac{1+\rho^2}{(1+\rho)^2},\qquad \rho\le\frac y2(1+y^2),\qquad \kappa^{(0)}\le\kappa,$$
and then quotes the two-function iteration. Line 128 says that $SU(N)$ for $N\ge 3$ was not examined, and that exchanging the two large directions sends $e$ to $-e$.

`TwoDirectionAt.lean` packages one function $F$ as `TwoDir` (lines 42–47): symmetry, nonnegative costs $p_1$ and $p_2$, and the contraction $p_i(D_ix)\le\frac{29}{50}p_i(x)^2$ when $p_i(x)\le\frac19$. The identity `box_step` (lines 157–160) is
$$F(2m,4m)=4F(m,2m)-2\,\kappa(m)-p_2(2m,2m).$$
`step` (lines 162–178) subtracts two such identities. Its proof uses the contraction and the symmetry of the vacuum function, and only nonnegativity for the second function: `h1.nonneg2` at line 171 and `kappa_nonneg` at line 170. The statement still requires `TwoDir` for the second function. `area_law_at` (lines 269–274) is a statement about two functions. It is not a statement about $N$ sectors. `iterate` (lines 126–152) and `kappa_le_of_iter` (lines 180–188) bound later vacuum costs by $\frac5{12}q^{2^j}$ once $\kappa\le\frac1{19}$ and $q\ge\frac{12}5\kappa$.

YM-R112, line 7, is headed $SU(2)$. Lemma 1 (lines 53–60) and Lemma 2 (lines 79–92) estimate $p_1$ of the total $Z$ from permutation symmetry, nonnegative costs, monotonicity in the doubled side, and the sharp one-doubling estimate. No sector and no order of the center enter the proofs. Theorem 3 (lines 98–100) assumes the seed $\kappa(t)\le\frac1{80}$ and, once the rectangle cost is at most $\frac1{19}$, invokes all four conclusions of YM-R107b with $c\ge c(\frac1{19})>3.57$. YM-R107, line 225, says $SU(N)$ was not examined there either.

The $N=2$ floor is sharper than $\log(1/y)$ by about $\log 2$ when $y$ is small. Item 2 does not inherit $3.57$, and it does not inherit $\frac1{80}$.

## 2. The rectangle

**Proof of item 1.** Fourier inversion on $\mathbb Z/N\mathbb Z$ gives $a_e=\frac1N\sum_k\omega^{-ke}Z^{(k)}$. Charge conjugation has already made $Z^{(k)}$ real, and the hypothesis makes it nonnegative, so the imaginary part drops and
$$a_e=\frac1N\sum_k\cos\frac{2\pi ke}{N}\,Z^{(k)}.$$
Since the cosine is at most $1$,
$$a_e\le\frac1N\sum_k Z^{(k)}=a_0.$$
Thus $Z_a=\sum_e a_e\le N a_0$. The hypothesis $Z_a>0$ forces $a_0>0$. Set $\rho_e=a_e/a_0\le 1$ and $S=\sum_{e\ne 0}\rho_e$, so $Z_a=a_0(1+S)$.

The trace square $b_e\le a_e^2$ and $a_e\le a_0$ give $a_e^2\le a_0 a_e$, hence $\sum_e a_e^2\le a_0 Z_a$. Therefore
$$e^{-\kappa}=\frac{Z_b}{Z_a^2}\le\frac{\sum_e a_e^2}{Z_a^2}\le\frac{a_0}{Z_a}=\frac1{1+S}.$$
So $S\le e^\kappa-1=y$. Each $\rho_e$ is at most $S$, because the summands are nonnegative. Thus $\rho_e\le y$.

For the vacuum weight, $b_0=e^{-\kappa}Z_a^2-\sum_{e\ne 0}b_e\ge e^{-\kappa}Z_a^2-\sum_{e\ne 0}a_e^2$. Also $\sum_{e\ne 0}\rho_e^2\le S\sum_{e\ne 0}\rho_e=S^2$, so $\sum_{e\ne 0}a_e^2\le a_0^2 S^2$ and
$$\frac{b_0}{a_0^2}\ge e^{-\kappa}(1+S)^2-S^2.$$
The right side is at least $e^{-\kappa}$ once $S\le 2u/(1-u)$ when $0<u=e^{-\kappa}<1$, and once $S=0$ when $u=1$. The difference is $S\big(u(2+S)-S\big)$.

If $\kappa=0$, then $u=1$ and $Z_b=Z_a^2=\big(\sum_e a_e\big)^2$. Combined with $b_e\le a_e^2$, every cross term vanishes, so at most one $a_e$ is positive. Combined with $a_e\le a_0$, that sector is $e=0$, $S=0$, and $b_0=a_0^2$.

If $0<\kappa\le\frac1{19}$, Taylor's formula with remainder gives $e^{-\kappa}=1-\kappa+\frac12\kappa^2 e^{-\xi}$ for some $\xi\in(0,\kappa)$, so $u>1-\kappa\ge\frac{18}{19}$. The quadratic $f(u)=2u^2-(1-u)^2=u^2+2u-1$ is increasing for $u>0$, and
$$f\big(\tfrac{18}{19}\big)=\frac{2\cdot 18^2-1}{19^2}>0$$
because $2\cdot 18^2=648>1$. Thus $f(u)>0$, so $(1-u)^2<2u^2$, so $y=(1-u)/u<2u/(1-u)$. Therefore $S\le y$ implies $S<2u/(1-u)$, and $b_0/a_0^2\ge e^{-\kappa}$.

The same Taylor comparison at the other end, $e^\kappa=\sum_{j\ge 0}\kappa^j/j!<\sum_{j\ge 0}\kappa^j=1/(1-\kappa)$ for $\kappa\in(0,1)$, gives $y<\kappa/(1-\kappa)$. At $\kappa\le\frac1{19}$ one has $\kappa/(1-\kappa)\le\frac1{18}$, and the inequality is strict, so $y<\frac1{18}$. In particular $\rho_e<1$.

The bound $S\le y$ is weaker than the $N=2$ bound $\rho\le(y/2)(1+y^2)$. The $N=2$ algebra uses the identity $(1+\rho^2)/(1+\rho)^2$ and has only one charged sector. For $N\ge 3$ the charged mass can sit in one sector, so the theorem has to allow $\rho_e$ as large as $S$.

One comparison of twists follows from the same hypotheses and is not needed later. Since $\cos\theta\ge -1$,
$$Z^{(k)}\ge a_0-\sum_{e\ne 0}a_e=a_0(1-S),$$
while $Z_a=a_0(1+S)$. For $S\le y<\frac1{18}$,
$$\frac{Z^{(k)}}{Z_a}\ge\frac{1-S}{1+S}\ge\frac{1-y}{1+y}.$$
For $N=2$ this is a lower bound on $Z^v/Z$. YM-R107b also proves an upper bound of order $\rho$. That upper bound is not recovered at the constant of Theorem 1 (b) there.

The threshold $\frac1{19}$ is the gate used by the dyadic step. The vacuum comparison only needs $f(e^{-\kappa})\ge 0$, which already holds at $\frac{18}{19}$ and therefore on a larger interval than $(0,\frac1{19}]$. No sharper threshold is claimed.

## 3. The dyadic iteration

**Proof of item 2.** Write $U(x,y)=F_0(x,y)-F_e(x,y)$ when $A_e(x,y)>0$, and write $\kappa_e$ and $p_2^{(e)}$ for the costs of $F_e$.

If $A_e(n,2n)=0$, and each of the two directions is the trace of powers of a nonnegative operator, the zero propagates. A sum of nonnegative eigenvalues vanishes only when every eigenvalue does, so the longer power in that direction vanishes as well. The second direction at first side $n$ gives $A_e(n,4n)=0$. The first direction at second side $4n$ then gives $A_e(2n,4n)=0$. The same two steps apply at every later rectangle of the iteration, so $A_e(B_m)=0$ and $\rho_e(B_m)=0$. Without nonnegative eigenvalues the step is false. The matrix with rows $(1,1)$ and $(-1,1)$ has $\operatorname{Tr}(M^2)=0$ and $\operatorname{Tr}(M^4)=-8$. The rest of the proof treats $A_e>0$ on the rectangles it uses, so the logarithms exist.

The identity `box_step` is algebraic. Subtracting the charged copy from the vacuum copy,
$$U(2m,4m)=4U(m,2m)-2\kappa_0(m)-p_2^{(0)}(2m,2m)+2\kappa_e(m)+p_2^{(e)}(2m,2m).$$
Nonnegative charged costs drop the last two terms:
$$U(2m,4m)\ge 4U(m,2m)-2\kappa_0(m)-p_2^{(0)}(2m,2m).$$
`square_cost_le` (lines 86–93) uses symmetry of $F_0$ to identify $p_2^{(0)}(2m,m)$ with $\kappa_0(m)$, then the contraction in the second direction. It needs $\kappa_0(m)\le\frac19$. Thus $p_2^{(0)}(2m,2m)\le\frac{29}{50}\kappa_0(m)^2$ and
$$U(2m,4m)\ge 4U(m,2m)-2\kappa_0(m)-\tfrac{29}{50}\kappa_0(m)^2.$$

Set $q=\frac{12}5\kappa$ and $Q_j=q^{2^j}$. The hypothesis $\kappa\le\frac1{19}$ is exactly $q\le\frac{12}{95}$, because $\frac{12}5\cdot\frac1{19}=\frac{12}{95}$. `kappa_le_of_iter` then gives $\kappa_0(2^jn)\le\frac5{12}Q_j$. Since $0\le q\le\frac{12}{95}<1$, one has $Q_j\le q$ and $\frac5{12}Q_j\le\frac1{19}<\frac19$, so the contraction applies at every scale. This quotation is the part of the argument that lives in the Lean file. It was not rebuilt in this session.

Both $t$ and $t^2$ are increasing for $t\ge 0$, so the loss at scale $j$ is at most its value at $\kappa_0=\frac5{12}Q$, $Q=Q_j$:
$$2\cdot\tfrac5{12}Q+\tfrac{29}{50}\big(\tfrac5{12}Q\big)^2=\tfrac56 Q+\tfrac{29}{288}Q^2.$$
Now $\frac{17}{20}-\frac56=\frac1{60}$, and $\frac{29}{288}Q\le\frac{29}{288}\cdot\frac{12}{95}$. The last product is strictly less than $\frac1{60}$ because $29\cdot 12\cdot 60=20880$ and $288\cdot 95=27360$. Therefore the loss is at most $\frac{17}{20}Q_j\le\frac{17}{20}q$, and
$$U_{j+1}\ge 4U_j-\tfrac{17}{20}q.$$
Iterating from $j=0$ and summing the geometric series,
$$U_m\ge 4^m U_0-\tfrac{17}{20}q\cdot\frac{4^m-1}{3}=4^m U_0-\tfrac{17}{60}q\,(4^m-1).$$
The last expression is at least $4^m\big(U_0-\frac{17}{60}q\big)$. The coefficient of $\kappa$ is
$$\frac{17}{60}\cdot\frac{12}5=\frac{17}{25},$$
and $U_0=-\log\rho_e(n,2n)\ge\log(1/y)$ by item 1. This is the exponential bound in item 2.

The prefactor $g(\kappa)=\log(1/y)-\frac{17}{25}\kappa$ is strictly decreasing on $(0,\frac1{19}]$ because
$$g'(\kappa)=-\frac{e^\kappa}{e^\kappa-1}-\frac{17}{25}<0.$$
Its smallest value on the interval is at $\frac1{19}$. There $y<\frac1{18}$, so $\log(1/y)>\log 18$. The series comparison $1/n!\le 1/2^{n-1}$, with equality at $n=1$ and $n=2$ and a strict inequality at $n=3$ because $\frac16<\frac14$, gives
$$e=\sum_{n\ge 0}\frac1{n!}<1+1+\frac12+\sum_{n\ge 3}\frac1{2^{n-1}}=3,$$
the tail being $\frac14+\frac18+\cdots=\frac12$. Thus $e^2<9<18$ and $\log 18>2$. Combined with $\frac{17}{25}\cdot\frac1{19}=\frac{17}{475}$ and $2-\frac{17}{475}=\frac{933}{475}$, one gets $g(\kappa)>\frac{933}{475}$. The bound $\log 18>2$ is crude; the note does not replace it by a tighter certified fraction.

`area_law_at` is not cited for $N>2$. Calling it once per charged sector would require `TwoDir` for that sector, including the contraction and the symmetry, which this proof does not assume. The exchange $e\mapsto -e$ of YM-R107b, line 128, together with charge conjugation, would give that symmetry. It is recorded and not used.

## 4. The counter-model

Let $N=4$ and $A_e(x,y)=\gamma_e^{xy}$ with $\gamma=(1,1,2,1)$. Each weight is the trace of powers of a one-dimensional nonnegative operator: in the first direction the eigenvalue is $\gamma_e^y$. Doubling either side squares the weight, so every sector cost vanishes. The value depends on the product $xy$, so the two sides may be exchanged. Charge conjugation holds because $\gamma_1=\gamma_3$. The twisted sum at character $1$ is $A_0+i A_1-A_2-i A_3=A_0-A_2$, since $A_1=A_3$.

On $(2,4)$ the area is $8$, so $A=(1,1,256,1)$, $Z=259$, and $Z^{(1)}=1-256=-255$. On $(4,4)$ the area is $16$ and $Z=3+2^{16}=65539$. Then $259^2=67081$ and $20\cdot 67081=1341620<1376319=21\cdot 65539$, so $Z(2,4)^2/Z(4,4)<\frac{21}{20}$. Hence $e^\kappa<\frac{21}{20}$ and $\kappa>0$ because $259^2>65539$. For $z>0$,
$$\log(1+z)=\int_0^z\frac{dt}{1+t}<\int_0^z dt=z,$$
so $\log(21/20)<\frac1{20}$. Also $\frac1{20}<\frac1{19}$ because $19<20$. Thus $0<\kappa<\frac1{19}$, while $\rho_2=256>1$ and $-\log\rho_2<0$. Item 1 does not apply, and its conclusion is false. The hypothesis that fails is $Z^{(k)}\ge 0$.

The same rectangles with $\gamma=(6,3,2,3)$ keep $A_1=A_3$, positive twists $A_0-A_2$ and $A_0-A_1+A_2-A_3$, and the rectangle inequality. That family was not used to choose the constant $\frac{17}{25}$. The transcript checks $n=1$ and $n=2$.

## 5. YM-R112

Lemma 1 grows $p_1(n,2n,\ell_3,\ell_4)$ by at most the product of the two transverse factors. Lemma 2 runs the short-side recurrence while a transverse side that has reached its final length stays fixed. Both statements are about one function, the logarithm of the total partition function. Replacing $SU(2)$ by $SU(N)$ does not change a line of either proof, provided the total partition function still has the trace structure, the permutation symmetry, the monotonicity, and the sharp estimate that the lemmas assume. Those properties are inputs. This note does not prove them for Wilson $SU(N)$.

Theorem 3 spends the rectangle cost in YM-R107b. The part of that spending which produces $-\log\rho$ is replaced by item 2. The constant in front of $4^m$ is $\log(1/y)-\frac{17}{25}\kappa$, which is greater than $\frac{933}{475}$ and is not $3.57$. The geometries that YM-R107b states for the vortex ratio, for $\epsilon(L)$, and for the Wilson loop are not given a substitute. In particular the Wilson-loop argument uses an operator that exchanges the two $SU(2)$ sectors; for $N\ge 3$ that exchange is not the subject of this note.

If the seed $\kappa(t)\le\frac1{80}$ is assumed, Lemma 2 still supplies a rectangle cost, and item 2 applies on that rectangle when the cost is at most $\frac1{19}$ and the sector hypotheses hold. That sentence is conditional on the seed. It does not say that the seed is true, and the factor $40$ inside $\theta=40\kappa_0$ is not inserted into the $\frac1{19}$ arithmetic.

## 6. The two-dimensional $\mathbb Z_3$ theory

Links take values in $\{0,1,2\}$. The plaquette at $(x,y)$ is
$$h=\mathrm{horiz}(x,y)+\mathrm{vert}(x+1,y)-\mathrm{horiz}(x,y+1)-\mathrm{vert}(x,y)\pmod 3,$$
with periodic sides, and the weight of holonomy $0,1,2$ is $5,2,2$. The twisted sum $Z_{\mathrm{tw}}(k)$ uses the weight of $h-k$ on the single plaquette at $(0,0)$ and the ordinary weight elsewhere. Shifting a whole column would multiply the twist by the length of the column and would erase it when that length is a multiple of $3$; the $1\times 3$ torus is the check that one plaquette is the right cut. In two dimensions that one plaquette is the whole stack, which is the shape YM-R107b twists when the transverse torus is a point.

Since the weights of $1$ and $2$ agree, $Z_{\mathrm{tw}}(1)=Z_{\mathrm{tw}}(2)$. The inverse Fourier numbers
$$A_0=\frac{Z_{\mathrm{tw}}(0)+2Z_{\mathrm{tw}}(1)}{3},\qquad A_1=A_2=\frac{Z_{\mathrm{tw}}(0)-Z_{\mathrm{tw}}(1)}{3}$$
are then the sector weights, and $Z_{\mathrm{tw}}(k)$ is their twisted sum $Z^{(k)}$. On every computed torus they are nonnegative and sum to $Z_{\mathrm{tw}}(0)$.

The character sums of one plaquette are $\lambda_0=5+2+2=9$ and $\lambda_1=\lambda_2=5-2=3$. For a torus with one link in the spatial direction, the vertical links cancel in every plaquette and contribute a factor $3^{L}$, and the horizontal links form the circulant transfer matrix with those eigenvalues, so $Z=3^{L}\sum_e\lambda_e^{L}$. The separate summands are $(27,9,9)$ raised to the area. The program's twist Fourier equals those summands on $L=1,2,3,4$, including the hand count $Z=45$, row bins $(15,15,15)$, and twists $(45,18,18)$ on $1\times 1$. The eigenvalue decomposition explains the total; the identification with the twisted plaquette is the computation.

On the other eight tori the same powers match the Fourier sectors, and an independent transfer matrix reproduces both the untwisted trace and the one-step twist. That is a check, not a derivation for every size. The largest area in the list is $8$, where $27^8=282429536481$.

Because $A_e=\gamma_e^{xy}$ with $\gamma=(27,9,9)$, every sector cost vanishes, charge conjugation and symmetry hold, and $Z^{(1)}=27^{xy}-9^{xy}>0$. Item 1 applies. Doubling a side squares each sector exactly, so the trace-square bound is an equality and the loss term in item 2 is not seen. The rectangle inequality is the integer comparison $Z_{\mathrm{large}}\le A_0 Z_{\mathrm{small}}$, which the transcript records on ten doublings.

The sum of the weights whose row-$0$ Polyakov line equals $e$ is exactly one third of $Z$ on all twelve tori. Those three bins are equal, so they are not the Fourier sectors. On $1\times 1$ doubled in the first side, the bin $15$ squares to $225$ and the doubled bin is $297>225$. The same strict failure occurs on every tested pair. A row-$0$ Polyakov bin is therefore not a model of the trace-square hypothesis, and the test does not treat it as one.

## 7. Evidence

The program is `ledger/evidence/YM-R117/zn_tube.rs`. It uses the standard library only. It was compiled with `rustc -O` into the gitignored build directory and run with `nice -n 19`, in one thread. The transcript `ledger/evidence/YM-R117/zn_tube.txt` ends with `ALL CHECKS PASSED`.

Arithmetic checked there, and used above: $329859<342950$ for the endpoint of $2t+\frac{29}{50}t^2$ at $t=\frac1{19}$; $20880<27360$ for the loss product; $\frac{17}{20}-\frac56=\frac1{60}$; $\frac{17}{60}\cdot\frac{12}5=\frac{17}{25}$; $3\cdot\frac{17}{60}=\frac{17}{20}$; $\frac{12}5\cdot\frac1{19}=\frac{12}{95}$; $2\cdot 18^2>1$; $19<20$; $2-\frac{17}{475}=\frac{933}{475}$.

The counter-model prints $Z(2,4)=259$, $Z(4,4)=65539$, $20\,Z(2,4)^2=1341620$, $21\,Z(4,4)=1376319$, $\rho_2=256$, and $Z^{(1)}=-255$. Products that might overflow use checked multiplication. The vacuum comparison cancels $\gcd(b_0,A_0^2)$ before multiplying; at $n=3$ for $(5,2,2)$ the reduced integers are $14551919228367126684547569\ge 14551915228366989245594097$. The family $(5,2,2)$ is checked at $n=1,2,3$, and $(6,3,2,3)$ at $n=1,2$.

The $\mathbb Z_3$ block prints, for each of the twelve tori, the enumeration, the transfer trace, the twisted transfer trace, the Fourier triple, and the power $(27,9,9)^{\mathrm{area}}$. They agree. The doubling lines record `row_square=false` and `fourier_square=true`.

The program `ledger/evidence/YM-R117/zero_propagate.rs` was compiled with `rustc -O` into the gitignored build directory and run with `nice -n 19`, in one thread. The transcript `ledger/evidence/YM-R117/zero_propagate.txt` ends with `ALL CHECKS PASSED`. It prints $\operatorname{Tr}(M^2)=0$, $\operatorname{Tr}(M^4)=-8$, and $259^2=67081>65539$.

## Not done, not checked

- The seed is not proved, and the mass gap is not proved. Wilson $SU(N)$ is not shown to have nonnegative sector traces, positive twists, or `TwoDir` for the vacuum sector. The contraction by $\frac{29}{50}$ remains an input, as it is in YM-R107.
- The Wilson loop of YM-R107b, Theorem 2, is not extended. Nor is $\epsilon(L)$, nor infinite transverse volume.
- The closed form $(27,9,9)^{\mathrm{area}}$ is checked on twelve tori only. The circulant derivation is written for one spatial link only.
- The loss $\frac{17}{25}\kappa$ is not visible on a pure exponential. The integer checks certify the coefficients, not a model with a positive vacuum cost.
- $\log 18>2$ is a deliberate under-estimate. A tighter lower bound of the prefactor was not certified.
- The Lean statements were not rebuilt. No web page was opened.
- `zn_tube.rs` prints two products as `Some(1341620)` and `Some(1376319)` because those values are the successful branch of a checked multiplication.

## Questions for a reviewer

1. In Section 2, is the passage from $b_0\ge e^{-\kappa}Z_a^2-\sum_{e\ne 0}a_e^2$ to $b_0/a_0^2\ge e^{-\kappa}(1+S)^2-S^2$ valid when more than one charged sector is present, given only $\sum\rho_e^2\le S^2$?
2. Is the quotation of `kappa_le_of_iter` the right place to stop reproducing `TwoDirectionAt.lean`, or does item 2 need its own induction for the vacuum cost?
3. On the $1\times 3$ torus, is a single shifted plaquette the two-dimensional form of the stack in YM-R107b, line 39?

## Self-review

The rectangle bound was tested against the $N=4$ exponential with a negative twist. The trace squares, the symmetry, and the vanishing sector costs all hold, and $\rho_2=256$ breaks the conclusion. The same shape with positive twists, $(5,2,2)$ and $(6,3,2,3)$, satisfies the integer form of $S\le y$ and of $\kappa^{(0)}\le\kappa$.

The row-$0$ Polyakov binning was tried as a sector decomposition of the $\mathbb Z_3$ theory. It is exactly uniform on all twelve tori, and $297>15^2$ already on the first doubling, so it does not have the trace-square property. The Fourier sectors of one twisted plaquette do. A column twist was tried first and collapsed on $1\times 3$; the committed program does not use it.

The doubling in the families is the short side of $(n,2n)$, from area $2n^2$ to area $4n^2$, which is the cost in item 1. It is not the box $(2n,4n)$. The $N=2$ floor and the constant $3.57$ are not used. The thresholds $\frac1{80}$ and $\frac1{45}$ appear only in the sentence that points at Lemma 2.

The program uses checked multiplication. An earlier draft overflowed the unreduced vacuum product at $n=3$; the committed comparison cancels the gcd. The logarithm bounds are not claimed as output of the program.

No step in Sections 2 through 5 is true for $SU(2)$ and false for $U(1)$. The note does not propose an infrared mechanism. The algebra applies to any $N$ nonnegative sectors with nonnegative twists.

## Corrections after self-review

2026-12-10. The task stays DONE. This section does not mark it again. No existing note of another author was edited. Lean was not rebuilt. The Wilson seed stays a hypothesis where Lemma 2 of YM-R112 is cited. This is not a mass gap.

The Fourier bound $a_e\le a_0$ was written as a comparison of complex summands. Charge conjugation makes $Z^{(k)}$ real, and $Z^{(k)}\ge 0$ makes the cosine comparison legitimate: $a_e$ is the average of $\cos(2\pi ke/N)\,Z^{(k)}$, and the cosine is at most $1$. Section 2 now says that. The conclusion $a_e\le a_0$ is unchanged.

The Result said that $20\,Z(2,4)^2<21\,Z(4,4)$ gives $0<\kappa$. That inequality gives only the upper bound $\kappa<\log(21/20)$. The sign $\kappa>0$ is $259^2=67081>65539$. The Result now prints both comparisons. Section 4 already had the second one.

The zero sentence said that a trace propagates a vanishing value. Nonnegative eigenvalues are required: a sum of their even powers vanishes only when every eigenvalue does. The matrix with rows $(1,1)$ and $(-1,1)$ has $\operatorname{Tr}(M^2)=0$ and $\operatorname{Tr}(M^4)=-8$. The integer check is `ledger/evidence/YM-R117/zero_propagate.rs`. Its transcript ends with `ALL CHECKS PASSED`. The same transcript checks $259^2>65539$.

Two locators were off by one line. Symmetry of the two large sides is YM-R107b, line 47, not line 46. The sentence that $SU(N)$ was not examined is YM-R107, line 225, not line 224. Line 128 of YM-R107b, the rectangle arithmetic, the loss product $20880<27360$, the floor $933/475$, and the counter-model integers $259$, $65539$, $256$, and $-255$ were rechecked against the opened lines and against `zn_tube.txt` and were left. The thresholds $\frac1{80}$, $\frac1{45}$, $\frac1{19}$, and $\frac1{7480}$ were not combined. The factor $40$ was not inserted into the $\frac1{19}$ arithmetic. The constant $3.57$ is still not the floor of item 2.
