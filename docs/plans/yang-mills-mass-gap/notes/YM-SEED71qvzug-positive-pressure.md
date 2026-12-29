# YM-SEED71qvzug. Comparing powered traces from positive directions only

## Result

Take the same Wilson transfer T, sector, positive trial v,
\(\lambda,L,\mu\) and invariant stationary transition P as
SEED71qvzue. Write
\[
             M_r=\operatorname{Tr}P^r,\qquad F_r=\log M_r .
\]
Let B be a self-adjoint positive semidefinite Markov operator
on the same slice. Assume \(B^p\) trace class for the p below.
For \(d=1\) or 2 and a real \(h\ge d\), suppose
\[
 \boxed{\quad
          \langle f,Bf\rangle\ge
                      \langle f,P^d f\rangle^{h/d}
       \quad\text{for nonnegative unit }f .\quad}                 \tag{1}
\]
It suffices to test normalized rows of positive integer powers
of P, and §2 gives a version with errors at a finite list of
lags. There is no hypothesis on the signed eigenfunctions of P.

Let \(0<\delta\le1/2,\ \delta m\ge8\) and \(p\ge2\) real
with \(ph\le (1-\delta)m\). Then
\[
 \boxed{\displaystyle
 F_m\le \log\operatorname{Tr}B^p+
           2F_1(1-\delta/2)^{\lfloor\delta p/16\rfloor}.}          \tag{2}
\]
The same comparison applies directly to **complete** conditional
resampling when the discarded variables satisfy a conditional
entropy estimate. Only the trace requires an upper estimate.
In particular, \(p\) can be asymptotic to \(m/h\), even starting
with extensive vacuum-normalized pressure.

## Labels

**Conjectured** pending independent paper review. **Source-claims**
for the Wilson input, trial and thermal implications. This is a
paper result. It gives no measured value.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvzp-pair-heat SEED71qvzsa-uniform-vacuum \
         SEED71qvzuc-moving-cut-residual SEED71qvzue-positive-bridge
do
    git show 4a5177231:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. From one insertion to the whole cycle

Let \(r\ge2\) be even. The continuous density \(P^{r/2}(x,y)\)
with respect to \(\mu\) on the quotient is positive. Apply (1)
to its normalized rows and integrate with weights
\(\|P^{r/2}(x,\cdot)\|^2/M_r\) against \(\mu\). The weights
integrate to one. Jensen for exponent \(h/d\ge1\) gives
\[
    \frac{\operatorname{Tr}(P^r B)}{M_r}\ge
                          (M_{r+d}/M_r)^{h/d}.
\]
Both traces are ordinary Hilbert–Schmidt pairings. Set
\(J_r=\log\operatorname{Tr}(P^rB),\ D_r=F_r-F_{r+d}\) for
the decrement (use D also at real lags). Then
\[
 F_r-\frac hd D_r\le J_r
   \le\frac{p-1}p F_{r+r/(p-1)}
                       +\frac1p \log\operatorname{Tr} B^p.         \tag{3}
\]
The upper estimate is trace Hölder. It allows B and P
to be noncommuting.

Use \(G=\log\operatorname{Tr}B^p\). There is nothing to prove
if \(F_m\le G\). Otherwise for even \(2\le r\le m\), (3)
gives
\[
  (p-1)(F_r-F_{r+t})+(F_r-G)\le(ph/d)D_r,\qquad
                                      t=r/(p-1).                   \tag{4}
\]
Both terms on the left are nonnegative. F is decreasing and
convex by the power sum and Hölder. Thus
\[
  F_r-F_{r+t}\ge (t/d)D_{r+t},\qquad
             D_{2\lceil(r+t)/2\rceil}\le (ph/r)D_r.
\]
The latter is the gain from keeping the first term on the left
of (4). Dropping it at every step would require a much earlier
starting lag for the same error.

Start at \(r_0=2\lceil(1-\delta/2)m/2\rceil\) and successively
take \(r_{i+1}=2\lceil(r_i+r_i/(p-1))/2\rceil\). The increment is
at most \(4m/p\) while \(r_i\le m\), since \(p\le m\).
Consequently \(r_i\le m\) through
\(k=\lfloor\delta p/16\rfloor\), by \(\delta m\ge8\). On
this portion
\[
     ph/r_i\le1-\delta/2,\qquad
     D_{r_0}\le d F_1/(r_0-1)\le2dF_1/m.
\]
Apply the second term of (4) at \(r_k\), using
\(F_m-G\le F_{r_k}-G\), to prove (2).

### 2. Variants and the physical target

It suffices that each tested \(r_i\) have a possibly different
\(B_i\) with the same positivity and trace hypotheses and
\[
 \log\operatorname{Tr}(P^{r_i}B_i)
      \ge F_{r_i}-(h/d)D_{r_i}-\eta_i .
\]
Take \(G=\max_{i\le k}(\log\operatorname{Tr}B_i^p+p\eta_i)\).
Then (4) and the proof hold unchanged. In particular a positive
residual price in log units is amplified by p. One may also
aggregate the errors of individual directions before (3).

The true count in the chosen sector satisfies
\[
              S_m\le L^m (\exp F_m-1)
\]
by SEED71qvzue §1. With the exact vacuum, \(F_1\le12\beta N\)
from the lower kernel bound and trace at most one. With a trial
pointwise within \(e^{\pm\epsilon}\) of a multiple of the vacuum,
\(d(x)\ge\lambda e^{-2\epsilon}\) in the notation of that note.
Consequently the bound on \(F_1\) increases by at most
\(2\epsilon\). Take \(L^m=1+o(1)\) with such a trial, for example
as in SEED71qvzsa, or take the exact vacuum.
On \(m\ge\beta\to\infty\) one can take
\[
 p=\lfloor(1-\delta)m/h\rfloor,\qquad
 \delta\downarrow0,\qquad \delta^2m/(h\log m)\to\infty
\]
whenever \(h\log m=o(m)\). The additive term in (2) then tends
to zero. A sufficient upper target for the trace is
\(1.0328+o(1)\), or \(1.0164+o(1)\) if using the even sector,
by SEED71qvzue §3.

### 3. Full conditional resampling

Use the observation \(Z_s\), lift \(M_s\) and Gram operators
\(\Gamma_s\) of SEED71qvzue §§1–2. In this section write
\(n(s)=\|M_s f\|^2\), and use \(M_s\) for the lift only.
At each s retain a variable O from the latent probability space.
It may include independent random seeds. Let \(R_s\) be ordinary
conditional expectation onto O. The operator
\[
        B=\int_l^u w(s) M_s^* R_s M_s\,ds                           \tag{5}
\]
is a positive semidefinite Markov contraction. Assume measurable
kernels, and use one of the intervals and densities below.
It is trace class since \(B\preceq\Gamma_l\). Indeed,
if \(p(z\mid x)\) is the ambient observation density at l
conditional on input x, then
\[
 \int p(z\mid x)^2\,\mu(dx)\big/\int p(z\mid x)\,\mu(dx)
 \le\sup_{|a|\le\sqrt{3N}}\phi_{\sigma^2}(z-a),
 \qquad \sigma^2=l(1-l)/\beta ,
\]
where \(\phi_{\sigma^2}\) has independent Gaussian entries of
variance \(\sigma^2\). Its translated supremum is integrable in z,
which proves Hilbert–Schmidt integrability of \(W_l\).

Take \(g=M_s f\) for a smooth nonnegative unit input. Suppose
the mean conditional entropy satisfies
\[
        E\operatorname{Ent}(g^2\mid O)
                    \le A(s)(-n'(s)),                             \tag{6}
\]
with entropy \(E[H\log H]-EH\log EH\) in each conditional law.
Then
\[
       \log\langle g,R_s g\rangle
                 \ge\log n(s)+A(s)(\log n(s))'.                  \tag{7}
\]
Indeed tilt the latent probability by \(g^2/n\). Replace its
conditional laws given O by the original conditionals, keeping
the tilted O marginal. The relative entropy from the tilt to
this replacement is exactly the left side of (6) divided by n.
Their affinity, bounded below by the exponential of minus half
that entropy by Jensen, is
\[
 n^{-1} E\left[(R_s g)\sqrt{R_s(g^2)}\right]
              \le \sqrt{\langle g,R_sg\rangle/n}.
\]

The sign of g matters in this step. The same proof with
\(|g|\) on the right of the affinity formula gives no control
of the projection of a signed g.

For fixed positive \(A(s)\) set
\[
   I=\int_l^u A^{-1}ds,\quad 0<I<\infty,\qquad
   w(s)=\frac{\exp(-\int_s^u A^{-1})}{A(s)(1-e^{-I})}.
\]
Log Jensen and integration of (7) as in SEED71qvzue §5 imply
(1) with
\[
 \begin{array}{c|c|c}
 (l,u)&d&h\\ \hline
 (1/2,1)&2&1+(1-e^{-I})^{-1}\\
 (c,1/2),\quad 0<c<1/2 &1&(1-e^{-I})^{-1}.
 \end{array}                                                       \tag{8}
\]
Indeed \((Aw)'=w\), so only the two endpoint logs remain.
In the later interval use \(n(1/2)^2\le n(1)\), and in
the earlier interval \(n(c)\le1\). Smooth nonnegative inputs
are dense among nonnegative functions, and in particular the
rows used in §1 are smooth. Increases in h preserve (1).
A simpler sufficient choice on the later interval is \(w=2\)
with \(h=2+2\sup A\) when finite. Then the coefficient
\((h-2)/2+s-1/2\) used in SEED71qvzue (5) is at least A.

For example, conditionally on \((X,Y)\) only Gaussian noise
remains in \(Z_s\). The Gaussian entropy inequality of
SEED71qvzuc gives (6) with \(A(s)=2s(1-s)\) by the gradient
identity (3) of SEED71qvzue.
In the earlier interval this gives
\(h=(1-\sqrt{c/(1-c)})^{-1}\). One can even let
\(c=m^{-2}\) in the finite-box argument and take \(p/m\to1\)
with correction in (2) tending to zero. This does not bound
the trace of B uniformly as c tends to zero.

### 4. Why positive directions require a trace argument

On two states with uniform stationary law let R project onto
constants and take \(P=R+x(I-R)\) and \(B=R\), \(0<x<1\).
For a nonnegative unit vector put \(z=\langle f,R f\rangle\),
so \(1/2\le z\le1\). At \(x=1/4,\ d=1,\ h=2\),
\[
       \langle f,P f\rangle^2=(z+(1-z)/4)^2\le z
\]
by convexity and the two endpoints. Thus (1) holds but B
has no excited eigenvalue at all. It would be incorrect to
infer either the eigenvalue comparison of SEED71qvzue or
even \(F_m\le\log\operatorname{Tr}B^{m/2}\) at a finite m
from (1). The error in (2) accommodates this phenomenon.
This example is independent of the Wilson family.

## Not done

**GAP.** The retained positive trace can itself have a large
excited count. Neither the time comparison nor the single
conditional entropy estimate proves the required bound on
this count at the physical returns. The continuous unit
interval in (5) is a probability integral, with no claim
about its finite quadrature cost.
