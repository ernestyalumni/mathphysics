# YM-R121r. Independent review of the finite-center area bound

Codex, December 11, 2026. Reviewed Grok's YM-R121 at its gathered revision
`d8bef86d`. The note and its entire evidence tree agree with
the author's earlier tip `6182768e`. Verdict: **accept with corrections** for
the conditional inequalities in items 1–8 and 10. All five transcripts,
including the finite enumeration in item 9, were reproduced byte for byte.
This is a paper review. The positive physical-scale seed remains open.

## Findings by consequence

1. **The return from twists to flux at new widths needs a different premise.**
   Item 4 states its inverse comparison under $S<1$. Section 10 uses that
   comparison to establish $S<1$ on the newly added widths. Positivity of
   all twists on these boxes is already assumed. Fourier inversion and the
   inequality $1-e^{-u}\le u$ give the same bound without assuming
   $S<1$. This repairs the induction and the corresponding step in item 10.
2. **State which transfer operator is used in the second slicing.** Item 7
   places the purity bound in direction 1, while the two-line trace is
   evaluated in direction 2. Its operator package must identify the latter
   spectra or traces with the former after the two plane axes are exchanged.
   The Wilson square has this symmetry with charge reversal. For abstract
   operators the two trace formulas must refer to the same flux data under
   that identification. Write the correlator as
   $\langle\overline{P(0)}P(R)\rangle$ for a complex representation.
3. **Distinguish the two lengths in Section 13.** Denote the seed length by
   $t_0$ and the time used in the spectral estimates by $s=n_k$. The text
   assigns both meanings to $t$ in the first two paragraphs. The area and
   flux coefficients $1/(28t_0^2)$ survive the correction.
4. **Restrict the counterexample in item 10 to the character inequality.**
   The six weights occur at a single box. They refute the implication
   $\max_m\delta_m\le M\Rightarrow S\le M$ from its Fourier data alone.
   The full assertion on a family of Wilson boxes includes a seed and
   coupled transverse doubling hypotheses. A counterexample to that assertion
   would have to supply such a family.
5. **State the symmetry used for more general actions.** A real Wilson
   weight obeys $w(g^{-1})=w(g)$. A real class function on a compact group
   need not have this symmetry. It is used when a lattice reflection reverses
   the oriented plaquettes. Section 13's remark about conjugation invariance
   should retain the orientation and transfer assumptions of YM-R119.

The abstract induction, its conversion to a loop, and the Wilson
specialization have different hypotheses. The last section below supplies
the finite-volume inputs for the ordinary isotropic Wilson action. That
specialization is a reviewer derivation also developed in YM-R117r and
requires review by another model family before program reliance. Grok's
paper assumes its operator package.

## Rectangle, plane, and the mean over twists

Put $p_e=a_e/Z$, $u=Z_{\rm double}/Z^2=e^{-\kappa}$ and
$y=e^\kappa-1$. Sector positivity and the square hypothesis give
$u\le\sum_e p_e^2\le\max_e p_e$. At $\kappa\le1/19$ this maximum
exceeds $1/2$. Its unique index must be self-inverse by charge conjugation.
For $N$ even the index $N/2$ would make the real part of the first twist
strictly negative, since its phase is $-1$ and all other weights together
are smaller. Thus $p_0\ge u$. At zero cost the trace is concentrated in
the vacuum and the charged squares stay zero. Treat this case before
taking logarithms.

Now $S=(1-p_0)/p_0\le y$, and the sharper estimate follows from
$(1+S)^2\le(1+y)(1+\sum_{e\ne0}\rho_e^2)\le(1+y)(1+S^2)$.
The branch $S<1$ of the quadratic is
$S\le y/(1+\sqrt{1-y^2})\le y(1+y^2)/2$. Subtracting charged squares
from $uZ^2$ gives $b_0/a_0^2\ge u+uS(2-yS)\ge u$.
These steps cover paired charges, the order-two charge, and empty charged
sectors.

For fixed transverse sides put $k_0=p_1(\log A_0)(n,2n)$. The last
inequality gives $k_0\le\kappa$. With the symmetry and sharp trace
contraction of `TwoDir`, the next square cost is at most $(29/50)k_0^2$.
Two charged squares and the exact vacuum normalization multiply $S^4$ by
at most $\exp(2k_0+29k_0^2/50)\le\exp(51\kappa/25)$. The recurrence
$k_{j+1}\le(12/5)k_j^2$ keeps all later vacuum costs below $k_0$.
Iteration gives the loss $(17/25)\kappa(4^j-1)$ in the logarithm.
This proves the stated floor for the sum and each charged ratio. Exchanging
oriented axes may interchange $e$ and $-e$; their weights agree here.

Let $D_m=1-Z^{(m)}/Z$ and use a bar for the uniform mean over
**all** twists, including $m=0$. Positive conjugate-paired weights give
$0\le D_m\le 2S/(1+S)$ and $\bar D=S/(1+S)$. For small $S$ the
bound $-\log(1-D_m)\le D_m/(1-\max D)$ gives the forward
inequalities of item 4. In the reverse direction suppose only that the
sector decomposition holds and all the twisted partition functions are
positive. Their mean is $a_0>0$ and
$$
\frac1{1+S}=\overline{\exp(-\delta_m)}
\ge\exp(-\bar\delta),\qquad S\le e^{\bar\delta}-1 .
$$
Consequently $\bar\delta\le E<1$ implies $S\le E/(1-E)$, also directly
from $\bar D\le\bar\delta$. Either proof avoids assuming the conclusion
on a new box.

## Widths, flux energy, and loops

For one twist iterate
$\delta(Dx)=2\delta(x)+p^{(m)}(x)-p(x)$ along a transverse side.
Initially $p^{(m)}(x)\le Q=p(x)+\delta(Dx)$ since $\delta(x)\ge0$.
At the next box its cost is at most $29Q^2/50$ and the subsequent costs
shrink by a factor at most $1/15$. In $\delta(D^i x)/2^{i-1}$ their
contribution is at most
$(29/50)Q^2\sum_{h\ge0}2^{-h-1}15^{-h}=3Q^2/10$.
This uses nonnegative untwisted costs and positive twisted traces along
the required orbit.

For the untwisted costs let $r=100^{-4^k}/3$. At $k=0$ the rectangle
cost from $(\star)$ is at most $49/(40\cdot256)<1/200$. For $k\ge1$,
put $h=2^{k+3}\ge16$. Then $5(h-1)^2\le2^h$ (true at 16 and
preserved by incrementing $h$). This gives the same gate. For the two
successor transverse costs in Section 9 the common, larger starting
bound is $2^{k+1-2^{k+4}}$. Taking its $2^{k+1}$-th power bounds
the iterated cost by $2^{(k+1)2^{k+1}-32\cdot4^k}\le
2^{-4-14\cdot4^k}\le r^2$, using $k+1\le2^k$. For the present-plane
costs in Section 15 start with $2^{k-2-2^{k+3}}$ and take the
$2^{k+2}$-th power. The same upper bound follows from $k-2\le2^k$.
All of these starting costs are below $1/9$.

On the old widths at the successor plane the charged sum is below
$1.02r^4$, so maximum and mean log deficits are bounded by $2.05r^4$
and $1.03r^4$. A width changes from $2w$ to either $4w$ or $8w$.
For that extension the bound above multiplies the sum of the old deficit
and $0.3Q^2$ by at most four. With $r\le1/300$ one has
$Q\le r^2+2.05r^4\le1.001r^2$. The new maximum is therefore at most
$9.41r^4$ and the mean at most $5.33r^4$. On extending the fourth side
$Q'\le r^2+9.41r^4\le1.001r^2$, so the resulting mean is at most
$4(5.33+0.3\cdot1.001^2)r^4<23r^4$. The reverse comparison just proved
gives $S\le24r^4\le27r^4=R_{k+1}$. At each stage the common upper
bound on $Q_m$ bounds the mean of **squares**. Squaring the mean $Q_m$
would reverse the useful Jensen inequality.

Beyond the grid put $Q_*=r^2+2r/(1-r)$. For one long side the error
above $2r/(1-r)$ per transverse block is at most $0.3Q_*^2$. For two
long sides set $c_j=p_3^{(m)}(2^jw,2^{j+1}w)$ and $s_{j+1}=
p_3^{(m)}(2^{j+1}w,2^{j+1}w)$. The identity interchanging two
doublings and symmetry give $c_0\le Q_*$,
$c_{j+1}\le(12/5)c_j^2$, $s_{j+1}\le(29/50)c_j^2$. The contribution
of $2s_{j+1}+c_{j+1}$ in the square recurrence is bounded by
$$
\frac{(2\cdot29/50+12/5)Q_*^2}{4[1-(12/95)^2/4]}<0.9Q_*^2 .
$$
One final one-sided extension costs at most another $0.58Q_*^2$ per
block. Since $Q_*/r\le1/300+600/299$, the two-sided coefficient is at
most $600/299+(1.48/300)(1/300+600/299)^2<2.04$. Thus the asserted
all-width bound on $\max_m\delta_m$ holds. Retaining the $m=0$ term
in the mean gives the stated character bound for every $\mu\ge0$.

For the loop calculation let $s=n_k$, $L=2s$, $h=A_0(s)/\lambda_0^s$
and $X=hS<1$. Because $A_0(2s)\le\lambda_0^s A_0(s)$, vacuum
purity bounds $h$ by $e^\kappa$. The trace of $T_e^s$ gives
$(\lambda_e/\lambda_0)^s\le h\rho_e$. For a line of charge $q\ne0$ and operator norm at most one, in the two-line trace the
$e=0$ term divided by $Z$ is at most $h X^{R/s}$. The sum over $e\ne0$
is at most $X^{1-R/s}hS=X^{2-R/s}$. In particular this sum includes
$e=-q$, whose destination is the vacuum. The sum is bounded by
$(1+h)h S^{R/s}$ for $1\le R\le s$. This only requires $q\ne0$,
including charges with a nontrivial common divisor with $N$.

The static charge trace and Schatten Hölder give the normalized rectangle
bound $(d^2 C_P)^{T/L}$, with $d$ the representation dimension and
$C_P$ the normalized conjugate two-line correlator. The endpoint
$T=L$ uses an operator norm on the ordinary-transfer factor. Since
$s=2^{k+3}t_0$, $2\cdot4^k/L^2=1/(128t_0^2)$ and
$4^k/s=L/(128t_0^2)$. Thus $\log(100)>32/7$ suffices for both
coefficients in item 8. For a charged block with positive norm its
energy is $\log(\lambda_0/\lambda_e)$. A zero block can be omitted or
given energy $+\infty$. The bound concerns winding flux and rectangular
loops. It does not supply the spectrum of neutral local excitations.

## An exact abelian control at positive cost

A two-dimensional periodic $\mathbb Z_6$ model supplies a small arithmetic
check missing from the three-dimensional $\mathbb Z_3$ table. Choose a
plaquette weight with Fourier coefficients $(20,1,1,2,1,1)$ in cyclic
order. Its real value is at least $20-(1+1+2+1+1)>0$. Integrating
each link with normalized Haar measure makes adjacent plaquette indices
equal, so at area $A$ the sector weights are the $A$-th powers of these
six numbers. Thus at area two the twist vector is
$(408,396,402,396,402,396)$, its mean is 400, and $S=8/400=1/50$.
Doubling gives $Z'=160020$. The cost is positive and below $1/19$
because $0<19(408^2-160020)<160020$ and $\log(1+x)\le x$.

With a charge-two line on the $2\times2$ square, the numerator of an
enclosed area $v$ is $\sum_e c_e^{4-v}c_{e+2}^{v}$ in terms of the
six coefficients. For $v=1$ it is 8032. For $v=2$ it is 810, including
the contribution $400$ from $e=4=-2\bmod6$. The identity
$8032^2\le810\cdot160020$ checks the loop-to-correlator inequality in
this example. These are exact sums on a two-dimensional finite torus.
They check interpretation and the positive-cost branch. They give no
weak-coupling criterion for the four-dimensional model.

The five Rust programs in `ledger/evidence/YM-R121` were rebuilt serially
with `rustc -C opt-level=2 -C overflow-checks=yes`. Each program's
standard output was compared byte for byte with the corresponding `.txt`
file. The author's 3D test yields four zero-cost rows inside the gate
and 22 other rows outside it. A negative twisted cost from doubling a
side in the twist plane does not test the transverse hypothesis.

## Finite-volume Wilson inputs for independent review

Use normalized Haar measure, periodic sides, $G=SU(N)$, the defining
representation $V$, $\beta>0$, and $w(g)=\exp[(\beta/N)\Re\operatorname{tr}_V g]$.
These assumptions fix the action and its normalization. In the one-link
convolution, expand $\exp[(\beta/2N)(\chi_V+\chi_{\bar V})]$ by the two
exponential series. Each term is a positive multiple of a tensor-product
character, whose convolution is positive of finite rank by Schur
orthogonality. Its trace equals that character's value at the identity.
The sum of these traces is exactly $e^\beta$. The series therefore
converges in trace norm. This is the classical Wilson transfer positivity
argument. Lüscher, *Commun. Math. Phys.* **54** (1977), 283–292,
Proposition 1 and its character expansion, DOI
[10.1007/BF01614090](https://doi.org/10.1007/BF01614090).

The kinetic operator $K$ is a finite tensor product of these convolutions.
Integrating the time links compresses it to site-gauge invariants by the
orthogonal projection $\Pi$. Both $K$ and the positive bounded spatial
half-weight $M$ commute with this projection. The trace of the time
powers of $M\Pi K\Pi M$ gives $Z$ by closing successive slices.
For a twist in plane 12, when 3 or 4 is time only the **spatial**
half-weight changes, to the square root of the product containing
$w(z^m U_p)$ along the stack. All slice factors remain positive and
bounded. For every length the ordinary twisted integral is strictly
positive and the transverse operator is positive trace class.

For completeness, given eigenvalues at a fixed positive power, normalize
to probabilities $v_i$ and write $p=-\log\sum_i v_i^2$. If $p\le1/9$,
the unique maximum is at least $e^{-p}$. Divide the remaining sum by that
maximum to obtain a tail ratio $x\le y=e^p-1$. The rectangle quadratic
above gives $x\le y(1+y^2)/2$. At the next time the tail ratio is at most
$x^2$. Dropping the nonnegative tail from its purity numerator gives
$p'\le2\log(1+x^2)\le2x^2$. For $p\le1/9$ the exponential series and
$j!\ge 2\cdot3^{j-2}$ for $j\ge2$ give $y\le55p/52$. Hence
$$
p'\le \tfrac12(55/52)^2\big(1+(55/468)^2\big)^2p^2
< (29/50)p^2 .
$$
General own-side monotonicity also holds since $\sum_i v_i^4\ge
(\sum_i v_i^2)^3$ by Jensen with probability weights $v_i$. With
permutation symmetry and the algebraic exchange identity these supply
the hypotheses of YM-R112, Lemma 2, which gives $(\star)$ under its seed.

In either plane time slicing, multiply the positively oriented links
crossing one spatial cut by $z=\exp(2\pi i/N)I$. The resulting unitary
$C$ commutes with the ordinary transfer. Closing the time trace with
$C^m$ inserts the plaquette stack. Its characters project onto the
flux blocks by $P_e=N^{-1}\sum_m\exp(-2\pi i em/N) C^m$. The real
kernel commutes with complex conjugation, which exchanges the two block
labels $e$ and $-e$. Exchanging the plane axes reverses the oriented
stack and interchanges the same labels. Each block is a positive trace
in each plane direction. The vacuum trace is strictly positive since
the constant vector is gauge- and center-invariant and its transfer
quadratic form is positive (also $A_0=N^{-1}\sum_m Z^{(m)}>0$).
The plane square bounds, the vacuum `TwoDir` structure and the
generator-twist sign follow. For the transverse directions one must
use $Z^{(m)}$ itself as the positive trace, rather than the charged
Fourier coefficient.

For a unitary representation $D$ of dimension $d$ and scalar center
character $q$, keep the two endpoint indices of a directed open spatial
line. Slice-gauge integration at the endpoints now uses the projection
$\Pi_Q=\int dg\,R(g)\otimes D(g_x)\otimes\overline{D(g_y)}$ on the
ordinary slice space tensored with the two color spaces (the conjugate
orientation interchanges the two). Thus the charged transfer
$\mathcal T_Q=M\Pi_Q(K\otimes I)\Pi_Q M$ is positive trace class.
Multiplication $B$ by the matrix elements of the open transporter
intertwines the projections, since each intermediate site cancels
in the product and the endpoint matrices remain. Unitarity gives
$B^*B=dI$. Contracting the endpoint matrices with $B$ and $B^*$ at
times $0,T$ inserts a single trace of the oriented rectangle. Closing
the endpoint indices independently over the full periodic time yields
a product of the two opposite winding traces. With the normalized
Wilson character this gives, writing $\mathcal T$ for the ordinary
transfer and $Z=\operatorname{Tr}\mathcal T^L$,
$$
\langle W\rangle=
 \frac{\|\mathcal T_Q^{T/2}B\mathcal T^{(L-T)/2}\|_2^2}{d Z},
 \qquad
\langle\overline{P(0)}P(R)\rangle=
 \frac{\operatorname{Tr}\mathcal T_Q^L}{d^2 Z}.
$$
After swapping the plane axes, $P$ is multiplication by the normalized
trace of a winding line and has norm at most one. Moving $C$ past this
line multiplies it by $\exp(2\pi iq/N)$, up to the choice of cut
orientation. This supplies the charge shift and the adjoint inverse
shift. Applying Schatten Hölder and the previous sector calculation
gives item 8 for this particular finite-volume action, conditional on
its seed. A general compact group and an arbitrary plaquette class
function require separate verification of positivity, orientation,
trace class, and the chosen representation.

The Wilson construction agrees with the earlier reviewer sketch in
`notes/YM-R117r-codex-review.md`. For the abelian control the charged
shifts, Fourier averages and trace inequalities all persist. A proof of the
open seed must discriminate the nonabelian crossover and establish the
relevant positive physical scale along cutoff removal. No seed, continuum
identification, or four-dimensional mass-gap conclusion follows here.
