# YM-SEED71qvzue. A positive Markov comparison for the powered thermal trace

## Result

Use the fundamental SU(2) Wilson transfer T on the spatial cube
of side \(2m\) at \(\beta>0\). Use the physical sector, optionally
restricted to the even part under a fixed spatial half translation.
Let \(u_i=\lambda_i(T)/\lambda\), \(\lambda=\|T\|\).
Put \(S_m=\sum_{i>1} u_i^m\) in the chosen sector, counting multiplicity.

Use any smooth positive invariant trial v, including the Perron
vector. Let P be its reversible aligned transition on this sector,
\(\xi_i\) its decreasing eigenvalues, and \(L=\sup(Tv/v)/\ell\)
for \(0<\ell\le\lambda\). For every real \(h\ge2\), a family of
**positive Markov** transitions \(B_h\) on the same stationary
slice satisfies
\[
 \begin{gathered}
     0\preceq B_h\preceq P,\qquad
     \langle f,B_h f\rangle\ \ge\ \|P f\|^h
                       \quad(\|f\|=1),\\
     \xi_i^{h+r}\ \le\ \lambda_i(P^{r/2}B_h P^{r/2})
                     \ \le\ \xi_i^{1+r}\qquad(r\ge0).              \tag{1}
 \end{gathered}
\]
The first two statements are on the invariant subspace. In
particular, if \(p\ge1,\ p(h+r)\le m\), then
\[
 \boxed{\displaystyle
 S_m\le L^m\left[\operatorname{Tr}
                 (P^{r/2}B_hP^{r/2})^p-1\right].}                 \tag{2}
\]

Here the operators in (1) keep *which* latent observations are
visible to the original slice. The ambient operator may have
infinite heat trace, even on the invariant subspace. Formula (2)
works in particular at \(r=0\) with independent bridge times in
each occurrence of \(B_h\). There is no term involving a shorter
thermal pressure. For the exact vacuum one can use the sharper
collision test (7) instead.

## Labels

**Conjectured** pending independent paper review. **Source-claims**
for the Wilson transfer, the thermal threshold and the preceding
Gaussian bridge facts. This is a paper calculation. It does not
estimate the physical trace on the right of (2).

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvzn-diagonal-sectors SEED71qvzo-mixed-transverse-entropy \
         SEED71qvzp-pair-heat SEED71qvzr-observed-heat \
         SEED71qvzs-midpoint-return SEED71qvzsa-uniform-vacuum \
         SEED71qvzuc-moving-cut-residual
do
    git show 0698a67eb:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The observations

Use the notation of SEED71qvzp §1. On raw spatial links with
probability Haar dx, take
\[
 \begin{split}
  D(x,y)&=a(x)e^{-\beta|x-y|^2/2}a(y),\qquad T=D\Pi,\qquad d=Tv/v,\\
  P f&=D(v f)/(dv),\qquad
  \mu(dx)=d(x)v(x)^2\,dx/\langle v,Tv\rangle,\\
  \rho(dx\,dy)&=v(x)D(x,y)v(y)\,dx\,dy/\langle v,Tv\rangle .
 \end{split}
\]
Here a is the magnetic half weight, and \(\Pi\) the compact
group average. We view the invariant subspace as functions on
the quotient, with probability given by the image of \(\mu\).
One raw representative can always be sampled by the compact
group average on an orbit. These conventions apply also to
non-equivariant choices of update kernels. On the subspace P
is self-adjoint, trace class and positive semidefinite, with
simple eigenvalue one and \(u_i\le L\xi_i\) by min–max under
the congruence \(d^{-1/2} T d^{-1/2}\). All \(\xi_i\) on this
subspace are positive by strict positivity of the Fourier transform
of the ambient Gaussian, applied to the finite signed measure
with density \(av f\).

Take \(N=(2m)^3\), \((X,Y)\sim\rho\), independent standard
Gaussian \(G\) in dimension \(12N\), and
\[
    Z_s=(1-s)X+sY+\sqrt{s(1-s)/\beta}\,G,\quad
    \nu_s=\operatorname{law}(Z_s),\quad
    W_s f=E[f(X)\mid Z_s=\cdot],\quad 0<s<1.
\]
Let \(J_s\) be an isometry taking \(g\) to \(g(Z_s)\)
on any probability space supporting this observation law.
Write \(M_s=J_s W_s,\ \Gamma_s=M_s^*M_s\), where adjoints
include the projection back to the input sector. Thus \(M_s\)
and its adjoint are probability kernels in their respective
directions. Additional latent variables or a different realization
of the observation are allowed.

For any initially smooth invariant f write
\(n(s)=\|M_s f\|^2\). SEED71qvzp (3)–(4) and the endpoint
argument of SEED71qvzuc give
\[
 \begin{split}
  \Gamma_0=I,\qquad \Gamma_{1/2}=P,\qquad
  \Gamma_1=P^2,\qquad
  -n'(s)=\beta^{-1}\int|\nabla W_s f|^2\,d\nu_s .                  \tag{3}
 \end{split}
\]
In particular the ratio defining \(W_s f\) uses the kernel
\(a(x)v(x)\exp(-\beta|z-x|^2/(2s))\). At \(s\uparrow1\)
it is continuous at \(z=Y\) and bounded for bounded f, with
value \(P f(Y)\). The derivative in (3) follows by differentiating
the two Gaussian convolutions and integrating by parts inside
the open interval. Endpoint integration is by the fundamental
theorem on compact inner intervals followed by monotonicity.
For nonzero f the endpoint \(n(1)>0\), so this also applies
to the logarithm of n. The resulting operator inequalities
extend from smooth functions by density.

### 2. A family of returns

Use any measurable family of nonnegative self-adjoint generators
\(\mathcal L_s\) for conservative reversible Markov semigroups
in the latent probability spaces. Require \(M_s f\) to be
in the form domain and
\[
               \|\mathcal L_s^{1/2}M_s f\|^2\le -n'(s).           \tag{4}
\]
It suffices to check smooth invariant inputs. Require measurable
matrix elements for the chosen times, working on standard Borel
spaces with probability kernels. Set
\[
 \begin{split}
      a_h(s)&=(h-2)/2+s-1/2,\qquad
      B_h=2\int_{1/2}^1 M_s^* e^{-a_h(s)\mathcal L_s} M_s\,ds .
                                                                    \tag{5}
 \end{split}
\]
Start with a quotient input, sample the observation and latent
coordinates by the stationary conditional laws, run the latent
Markov transition, then draw a quotient input by the reverse
observation channel. Draw s uniformly on the indicated interval.
This describes (5) as a positive kernel with row masses one.
It is also positive semidefinite and bounded above by
\(2\int_{1/2}^1\Gamma_s\,ds\preceq P\). Thus it is trace class.
There is no requirement of equivariance beyond the input
compression. For instance, on a latent space with a fixed
spatial pattern the return still projects onto the requested
sector.

For a unit input, apply scalar Jensen to the spectral measure
in \(M_s f/\sqrt{n(s)}\). Using (4) gives
\[
 \log\langle M_s f,e^{-a_h(s)\mathcal L_s}M_s f\rangle
 \ \ge\ \log n(s)+a_h(s)(\log n(s))'.
\]
Apply log concavity to the average in (5). The last expression
is a derivative since \(a_h'=1\). This proves
\[
   \log\langle f,B_h f\rangle
      \ge(h-1)\log \langle f,P^2f\rangle
                       -(h-2)\log\langle f,P f\rangle
      \ge (h/2)\log\langle f,P^2 f\rangle.                         \tag{6}
\]
The last step uses Cauchy–Schwarz. This is a scalar inequality
for every direction. No order comparison \(B_h\succeq P^h\)
is needed.

For the i-th lower bound, a unit vector from the first i modes
of P has \(\|P^{r/2}f\|^2\ge\xi_i^r\). After applying \(P^{r/2}\)
and normalizing, it stays in this subspace and the quotient for
\(B_h\) is at least \(\xi_i^h\). The upper bound follows from
\(B_h\preceq P\). This proves (1). Use \(u_i\le L\xi_i\)
for \(i>1\) and the exact unit eigenvalue at the top to get (2).
For integer r and p one can use
\(\operatorname{Tr}(P^r B_h)^p\) by cycling the factors. The
trace of a product of at least two Hilbert–Schmidt transition
kernels uses ordinary stationary integration around the cycle.
All terms in that integration are nonnegative.

### 3. Thresholds and the sign of the comparison

Let \(A=P^{r/2}B_hP^{r/2}\) and
\(K(C)=2\log\operatorname{Tr}C-\log\operatorname{Tr}C^2\).
For an exact vacuum write \(U=T/\lambda\). Then
\[
            K(A^p)\le\log2\quad\Longrightarrow\quad
                   K(U^m)\le K(A^p).                              \tag{7}
\]
All operators in (7) use the same sector. Indeed, the largest
eigenvalue of \(A^p\) is one. Its total excited sum is at most
one since \(\operatorname{Tr}A^{2p}\le\operatorname{Tr}A^p\).
On this set, writing the individual excited weights as x and
their two sums as S and Q, the derivative of K in coordinate
x has sign
\(1+Q-x(1+S)\ge(1-x)^2\).
Use (1) and finite truncations followed by the trace limit.
At fixed r, p and generators, increasing h decreases \(A\) in
positive semidefinite order. Thus \(K(A^p)\) is nonincreasing
from any time with \(K(A^p)\le\log 2\), while the comparison
to m requires \(p(h+r)\le m\).

With a general trial, (2) always applies. For example, for
\(L^m=1+o(1)\) as in SEED71qvzsa, sufficient eventual conditions
are
\[
 \limsup\operatorname{Tr}A^p\le
 \begin{cases}
    1.0328&\text{in the physical sector},\\
    1.0164&\text{in the sector even under a half translation}.
 \end{cases}
\]
Indeed the physical excited sum is at most twice the even sum
by SEED71qvzn, and \(2\log(1.0328)<.0648\). This is within
SEED71qvzo (7) with slack. Success at the required native
returns and the other continuum hypotheses would still be needed.

### 4. Examples of generators

The stationary latent space can be the observation itself, with
the gradient generator of \(\beta^{-1}\int|\nabla g|^2d\nu_s\).
Another choice uses the compact pair and the Gaussian above.
With the definitions of SEED71qvzp (6), take
\(\mathcal L_s=H_{\rho,\gamma}/\beta+4\gamma_*\mathcal N_G\),
\(0<\gamma_*=\min(\gamma,1-\gamma)\). The tangent projection
calculation there gives (4).

For a different example use hidden independent variables
\(Y_i\) given a retained variable O. Write \(E_i\) for the
projection averaging \(Y_i\) at fixed O and all other variables.
Suppose \(Z_s\) splits into blocks, the i-th a function of
\((O,Y_i)\) with conditional Poincaré constant at most \(C_s\)
for the ambient gradient. Then
\[
                \mathcal L_s=(\beta C_s)^{-1}\sum_i(I-E_i)
\]
works, by applying the conditional inequalities and summing
squared partial gradients. The exponential at time t keeps
each block independently with probability \(e^{-t/(\beta C_s)}\),
otherwise resampling from its conditional law. One choice is
to retain \((X,Y)\) and resample the separate Gaussian variables
at each link, with \(C_s=s(1-s)/\beta\).
One can also use the single-block sum on the observation space
itself by compressing the generator to that space. Its exponential
uses a new posterior latent draw at each individual update.
These are generally different transitions.

The number of blocks matters. Consider keeping \((X,Y)\) and
using a **single** projection onto all retained variables with
rate \(1/[s(1-s)]\). The no-update branch on \(1/2\le s\le3/4\)
implies
\[
        B_h\succeq \tfrac12 e^{-3h} P^2 ,
\]
since \(\Gamma_s\succeq P^2\). For the exact vacuum in the
ordinary physical sector and \(h=O(m)\), even the trace at
\(p=1,\ r=0\) thus diverges on \(\log m\asymp\beta\to\infty\),
by SEED71qvzq (2) at length two. A gap of the unresolved
projection alone gives inadequate control here.

### 5. Choice of time profile

The same calculation uses an arbitrary probability density
\(w(s)>0\) on \(1/2<s<1\), \(W(s)=\int_{1/2}^s w\). Replace
\(2\,ds\) in (5) by \(w\,ds\) and the latent time by
\[
              \theta(s)=[h-2+W(s)]/w(s).
\]
Indeed the right side of Jensen integrates to the boundary terms
of \((h-2+W)\log n\). This also works on \(c<s<1/2\) for
\(0<c<1/2\), \(h\ge1\), with
\[
  W(s)=\int_c^s w,\qquad
  \theta(s)=[h-1+W(s)]/w(s),\qquad
  \log\langle f,B_h f\rangle\ge h\log\langle f,P f\rangle.         \tag{8}
\]
Here use \(n(c)\le1\). The upper order is now \(B_h\preceq
\Gamma_c\), still trace class. At fixed c the posterior input
density relative to \(\mu\) is bounded by \(C\exp(C|z|)\)
since the input space is compact and v is positive. This is
square integrable against the output law. The lower eigenvalue
bound in (1), (2) and (7) hold unchanged by (8) and min–max.

For a prescribed positive cost \(A(s)\), with
\(0<I=\int_l^u A^{-1}ds<\infty\) on either interval,
choose
\[
  w(s)=\frac{\exp(-\int_s^u A^{-1})}{A(s)(1-e^{-I})}.
\]
This gives \(\theta=A\) with
\(h=1+(1-e^{-I})^{-1}\) on the later interval and
\(h=(1-e^{-I})^{-1}\) on the earlier one. The time cost
increases linearly in h with a fixed density. For example the
profile \(A(s)=2s(1-s)\) on \([c,1/2]\) gives
\(h=(1-\sqrt{c/(1-c)})^{-1}\). This choice does not extend
the finite-trace argument to \(c=0\).

All these variants concern actual time-dependent probability
kernels. Positivity of a generator difference in form order
is not used to compare two semigroups in operator order.

## Not done

**GAP.** A small powered return at the physical time is unproved.
Replacing an exponential by full conditional resampling also
requires an argument. A projection may annihilate a signed
direction, and (6) does not directly apply to it. The trace and
group projection must use the original dependence on the trial,
pins and box.
