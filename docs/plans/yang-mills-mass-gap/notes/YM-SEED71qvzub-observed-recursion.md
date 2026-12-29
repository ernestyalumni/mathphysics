# YM-SEED71qvzub. A recursion from observed opposite cuts

## Result

Use the fundamental SU(2) Wilson transfer \(T=T_{\mathcal G}\) of
SEED71qvzu (1), with all site gauges and optionally the even projection
under a half translation. Fix the spatial side \(2m\), \(N=(2m)^3\),
and one coupling. Keep these fixed as the time exponent t varies. Write
\[
 \lambda=\|T\|,\qquad u_i=\lambda_i/\lambda,\qquad
 M_t=\sum_i u_i^t=1+S_t^{\mathcal G},\qquad p_i=u_i^t/M_t .
\]
Use a smooth strictly positive invariant trial v, with
\(L=\sup(Tv/v)/\ell,\ 0<\ell\le\lambda\). The Perron trial gives
\(L=1\) with \(\ell=\lambda\). SEED71qvzp §4 gives a short-cylinder
choice with \(m\log L=o(1)\) for \(m\ge\beta\to\infty\).

For even \(t\ge2\) start with the two actual opposite cuts of the
period-t ring. Independently from each cut take \(k\ge0\) integer steps of the same
trial transition \(P_v f=T(vf)/(Tv)\). Denote the output pair law
by Q and use the **product of the actual output marginals**
\(Q_1\otimes Q_2\). For \(r>1\) let
\[
 I_r(t,k)=\frac{1}{r-1}\log\int
       \left(\frac{dQ}{d(Q_1\otimes Q_2)}\right)^r d(Q_1\otimes Q_2).
\]
This is the Rényi divergence to this particular product. At order two
it equals \(\log(1+\chi^2)\) for the observed pair.

With \(\theta=r/(2r-1)\), \(d=4k\), the main bound is
\[
 \boxed{\displaystyle
    \log M_{t+d}\le d\log L+\theta\log M_t+(1-\theta)I_r(t,k).}       \tag{1}
\]
It also holds with \(d=4k+1\) for odd \(t\ge3\) using a Gaussian
midpoint and the extra channel of §2. Thus the estimate can start
from a large trace bound. An input at short t can grow like the
number \((2m/t)^3\) of spatial patches of side t. The input must
be small near the target aspect.

For example, on the schedule of §3 with \(r=2,\ c=11/10\), a uniform
upper bound \(I_2(t,k)\le .008(m/t)^3\) in the full physical sector,
or \(.004(m/t)^3\) in the even sector, suffices asymptotically for the
thermal implication of SEED71qvzo. Section 3 allows much larger
coefficients on the earlier stages. Section 4 gives a Gaussian
calibration and a near-critical failure of orders above two. The
Wilson information bounds remain open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the
transfer convention, trial availability, thermal implication and
free lattice dispersion. This is a paper calculation.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvzu-two-cut-window SEED71qvzp-pair-heat SEED71qvzl-short-cylinder SEED71qvzn-diagonal-sectors SEED71qvzo-mixed-transverse-entropy SEED71qvzt-seven-spin R13-boundary-information
do
    git show 6d62e02e0:"$N/YM-$f.md" | grep -n '^#'
done
~~~

R13 uses a positive half-transfer amplitude and information at the
original cuts. SEED71qvzu (B) bounds a feature error from the trial
channel. Here the conditional mean of the positive amplitude gives
a lower bound at a **longer** power of T. The product reference for
the upper bound can be chosen after the trial steps.

### 1. The positive amplitude

Let \(t=2h\) and write \(Z_t=\operatorname{Tr}T^t\). Against raw
probability Haar at each endpoint the joint law has density
\(T^h(x,y)^2/Z_t\) and marginal \(T^t(x,x)/Z_t\). The projection is
included on both arcs as in SEED71qvzu (1). The kernel stays positive
because each projection averages positive kernels.

For the auxiliary independent reference use
\[
 d_v=Tv/v,\qquad \pi_v=d_v v^2/\langle v,Tv\rangle,\qquad
 w_i=\psi_i/\sqrt{\pi_v},
\]
with real Haar-orthonormal eigenfunctions \(\psi_i\) for the positive
eigenvalues of T. The transition \(P_v\) is reversible for \(\pi_v\).
After conjugation to Haar its operator is \(d_v^{-1/2}T d_v^{-1/2}\).
It is positive semidefinite and, as in SEED71qvzu (3),
\[
 \langle w_i,P_v w_i\rangle_{\pi_v}
 \ge \lambda_i\langle\psi_i,d_v^{-1/2}\psi_i\rangle^2
 \ge u_i/L.                                                         \tag{2}
\]
Only \(d_v\le\lambda L\) was used.

Let H be the nonnegative square root of the true input density
relative to \(\pi_v\otimes\pi_v\). As an integral kernel on this
reference,
\[
 H(x,y)=\frac{T^h(x,y)}{\sqrt{Z_t\pi_v(x)\pi_v(y)}}
       =\sum_i\sqrt{p_i}\,w_i(x)w_i(y),\qquad
        \|H\|_{\rm op}=M_t^{-1/2}.
\]
Apply the same independent channels under the reference as under
the actual law. Let U be the reference conditional mean of H given
the two outputs. As a kernel this is \(P_v^k H P_v^k\). Thus
\(\|U\|_{\rm op}\le M_t^{-1/2}\). Its squared Hilbert–Schmidt norm is
\[
 \begin{split}
 \|U\|_{\rm HS}^2
 &=\sum_{i,j}\sqrt{p_i p_j}
             \langle w_i,P_v^{2k}w_j\rangle_{\pi_v}^{\,2}\\
 &\ge\sum_i p_i (u_i/L)^{4k}
     =L^{-4k} M_{t+4k}/M_t.                                         \tag{3}
 \end{split}
\]
Use the diagonal terms and spectral Jensen in (2). Finite spectral
truncations converge in Hilbert–Schmidt norm, and the summands are
nonnegative. The actual output law has density
\(Y=E_{\rm ref}[H^2\mid\text{outputs}]\) against the reference outputs.
In particular \(0\le U^2\le Y\) pointwise, with the square here taken
on the scalar kernel value.

Let \(\sigma,\tau\) be the marginal output densities against \(\pi_v\).
On the product \(P=Q_1\otimes Q_2\) set
\[
        g=U/\sqrt{\sigma\tau},\qquad y=Y/(\sigma\tau).
\]
The densities are positive. Changing reference leaves the second
moment unchanged and the first moment has the bound
\[
 E_P g^2=\|U\|_{\rm HS}^2,\qquad
 E_P g=\langle\sqrt\sigma,U\sqrt\tau\rangle_{\pi_v}
               \le M_t^{-1/2},\qquad g^2\le y.                     \tag{4}
\]
The two square roots have unit norm by normalization of the individual
marginals. This step also works for other positive product references.

Hölder with exponents \((2r-1)/(2r-2)\) and \(2r-1\) gives
\[
 L^{-d}M_{t+d}/M_t
 \le E_P g^2
 \le (E_P g)^{(2r-2)/(2r-1)}(E_P y^r)^{1/(2r-1)}.
\]
Taking logarithms proves (1). As a separate bounded test,
\(g^2-g\le(y-1)_+\) gives
\[
 M_{t+d}\le L^d\left[\sqrt{M_t}+M_t\,\operatorname{TV}(Q,P)\right].
\]
The multiplier of TV can be costly at large \(M_t\).

### 2. Odd input periods

For \(t=2h+1\), write \(T=S^*S\) with \(S=J_{\mathcal G}a_0\),
where \(a_0\) is multiplication by the Wilson magnetic half weight.
Here \(J_{\mathcal G}=J\Pi_{\mathcal G}\) and
\(J(z,x)=c_\beta e^{-\beta|z-x|^2}\) with
\(\int J(z,x)^2 dz=1\) in the ambient \(12N\) coordinates. Thus
\(J^*J(x,y)=e^{-\beta|x-y|^2/2}\). All gauge and optional translation
actions are orthogonal, so the convolution commutes with the
projection. The true opposite experiment uses a raw cut and the
Gaussian midpoint on the opposite step. Its joint density is
\((T^h S^*)(x,z)^2/Z_t\) against Haar times Lebesgue. Integrating
over z gives the raw diagonal and restores the original normalization.

Use the independent input reference
\(\pi_v\otimes \rho_v\), \(\rho_v=(Sv)^2/\langle v,Tv\rangle\).
From z first draw a raw y with density \(S(z,y)v(y)/(Sv)(z)\).
Under the reference this has marginal \(\pi_v\). Then take k
independent trial transitions on each raw side. These are the two
outputs used in \(I_r(t,k)\) for odd t.

The input square-root kernel has the same operator norm as before
and the expansion \(\sum_i\sqrt{p_i} w_i\otimes\widetilde w_i\),
where \(\widetilde w_i=(S\psi_i)/\sqrt{\lambda_i\rho_v}\).
Taking the reference conditional expectation given the first raw y
sends \(\widetilde w_i\) to \(\sqrt{\lambda_i/d_v(y)}w_i(y)\), by
\(S^*S=T\). The resulting kernel equals
\[
          \frac{T^{h+1}(x,y)}
            {\sqrt{Z_t\pi_v(x)\pi_v(y)d_v(y)}} .
\]
Since its numerator is positive, this is at least the kernel obtained
by replacing \(d_v(y)\) by \(\lambda L\), namely
\(\sum_i\sqrt{p_i u_i/L}\,w_i\otimes w_i\). Both kernels are
pointwise nonnegative and the remaining channels preserve the
inequality. Applying (3) to the smaller one yields
\(\|U\|_{\rm HS}^2\ge L^{-(4k+1)}M_{t+4k+1}/M_t\).
All reference conditional averages contract the operator norm by
acting separately on the two sides. This proves (4) and (1) for
the odd case as stated.

### 3. Finite schedules and the physical scale

Use even periods \(t_0<\cdots<t_n=2\lfloor m/2\rfloor\) with
\(t_{i+1}-t_i=4k_i\), \(k_i\ge1\). Set \(I_i=I_r(t_i,k_i)\).
Monotonicity of \(M_t\) and iteration of (1) give the finite estimate
\[
 \boxed{\displaystyle
 \log M_m\le\theta^n\log M_{t_0}
         +m\log L+(1-\theta)\sum_{i=0}^{n-1}\theta^{n-1-i}I_i .}     \tag{5}
\]
One can use the smaller weighted sum of \(4k_i\log L\) in place
of \(m\log L\).

For a concrete schedule use \(r=2,\ \theta=2/3,\ 1<c\le11/10\).
Starting at \(t_n\), work backward by replacing t with
\[
                 t-4\left\lfloor(1-1/c)t/4\right\rfloor
\]
until the next replacement would be below \(m^{1/4}\).
For sufficiently large m the decrements are positive, the successive
forward ratios are at most c, and \(m^{1/4}\le t_0<c m^{1/4}\).
Hence \(c^n\ge t_n/t_0\). For \(m\ge\beta\to\infty\), SEED71qvzl (5)
gives \(\log M_{t_0}\le\log M_1\le12N\log\beta\), since
\(\operatorname{Tr}T\le1\) and \(\lambda\ge\beta^{-12N}\).
The initial term in (5) tends to zero. Indeed
\(\theta^n\le(t_0/t_n)^\alpha\) with
\(\alpha=\log(3/2)/\log c>4\) since \((11/10)^4<3/2\).
Use \(m\log L=o(1)\) below.

At distance \(j=n-1-i\) from the last step,
\(m/t_i\le(m/t_n)c^{j+1}\). Thus if \(p>0\), \(\theta c^p<1\),
and \(I_i\le A(m/t_i)^p\) uniformly on the schedule, then
\[
             \limsup\log M_m\le
             \frac{(1-\theta)A c^p}{1-\theta c^p}.                   \tag{6}
\]
For \(p=3\), \((m/t)^3=N/(8t^3)\) is the spatial area of the cut
measured in units of \(t^3\), up to the factor eight. If a bound
is quoted as \(A_{\rm area}N/t^3\), use \(A=8A_{\rm area}\).
At \(c=11/10\) the coefficient of A in (6) is
\(c^3/(3-2c^3)<4\). Thus the constants in the Result give
\(\limsup\log M_m\le .032\) or \(.016\) respectively.
These are strictly below \(\log(1.0328)\) and \(\log(1.0164)\).
Use SEED71qvzn (2) to double the even-sector bound on \(S_m\)
when necessary, then \(K_m\le2\log(1+S_m)<.0648\) with a limiting
margin in the full problem.

For a piecewise estimate let the last J steps satisfy \(I_i\le B\),
and the earlier ones satisfy \(I_i\le A(m/t_i)^p\). The upper bound
in (6) becomes
\[
           B(1-\theta^J)+
           \frac{(1-\theta)A c^p(\theta c^p)^J}{1-\theta c^p}.       \tag{7}
\]
For example \(p=3,\ c=11/10,\ A=1,\ B=.015,\ J=80\) suffice
for the even-sector test. Indeed \(\theta c^3<.89\) and
\(.89^{10}<1/3\), so the right side is below \(.015+4/3^8<.016\).
These are analytic thresholds. No Wilson data enter.
One may also use a summable majorant in j for the weighted terms
of (5) and estimate their limiting values separately.

For the source normalization of SEED71qvzt §7, a fixed physical
comparison size gives \(\log m/\beta\to3\pi^2/11\). The above schedule
therefore fits the running regime. All the shorter times use exactly
the same spatial side, trial, and coupling at that cutoff. They are
auxiliary traces and observation laws. The schedule does not require
the issued periods themselves to form a geometric sequence.

### 4. Gaussian calibration and near-critical modes

Consider a stationary scalar Gaussian Markov step with unit variance
and correlation \(e^{-E}\), \(E>0\). Use the true stationary trial,
so \(L=1\). The normalized eigenvalues are \(e^{-jE}\) by the Hermite
generating function. For even t set \(z=e^{-tE/2}\), \(q=e^{-2kE}\).
Relative to the product of standard normals, the two-cut ring has
density proportional to the square of the relative Gaussian transition
kernel of correlation z. Completing the square gives equal variances
\((1+z^2)/(1-z^2)\) and covariance \(2z/(1-z^2)\).
After the two trial channels the equal variances and correlation are
\[
           v=1+\frac{2z^2q}{1-z^2},\qquad
           \rho=\frac{2zq}{1-z^2+2z^2q}.
\]
After standardizing by the **observed** marginal variances, the two
Gaussian principal variances are \(1\pm\rho\). Direct integration
against the product of standard normals gives
\[
 I_r=-\tfrac12\log(1-\rho^2)
       -\frac{1}{2(r-1)}\log(1-(r-1)^2\rho^2)
       \quad\text{if }(r-1)|\rho|<1,                              \tag{8}
\]
and infinity otherwise. Indeed the two quadratic coefficients after
raising the density ratio to r are \(r/(1\pm\rho)-(r-1)\).
In particular \(I_2=-\log(1-\rho^2)\). With the unadjusted
stationary product reference the second moment is infinite as soon as
\(v(1+\rho)\ge2\), even at some strictly positive E.

For \(x=tE\downarrow0\) and bounded \(k/t\),
\[
              1-\rho^2=x^2(1/4+2k/t)+O(x^3).
\]
This follows from \(1-\rho=(1-z)(1+z-2zq)/(1-z^2+2z^2q)\).
Consequently the order-two cost diverges as \(2\log(1/x)+O(1)\),
and each fixed order above two fails eventually. In particular,
the terminal stages cannot remain small if a product mode has
\(mE\to0\). The statement concerns the Gaussian family. No comparison
to an interacting Wilson mode has been assumed.

Here is a positive check at the same aspect. Take the single real
nearest-neighbor free scalar of R13, with mass times target period
equal to 8. There is one real oscillator per spatial eigenvalue
including multiplicities. With \(n\in[-m,m-1]^3\cap\mathbb Z^3\),
the one-step energies satisfy
\[
 m E_{n,m}=2m\,\operatorname{asinh}
    \sqrt{(4/m)^2+\sum_{i=1}^3\sin^2(\pi n_i/(2m))}
          \ \longrightarrow\ E_n^*=\sqrt{64+\pi^2|n|^2}.
\]
The Gaussian product information is the sum of (8). Since
\(\rho\le2z/(1+z^2)=\operatorname{sech}(tE/2)\), each cost at
order two is at most
\[
         2\log\coth(tE/2)
            =4\sum_{j\ge1,\ j\ {\rm odd}}e^{-jtE}/j .              \tag{9}
\]
For \(m\ge4\) one has \(m E_{n,m}\ge2+\|n\|_\infty/2\) by the
sine and inverse hyperbolic sine bounds of R13. Thus writing
\(x=t/m\in(0,1]\), the full sum is bounded by \(C x^{-3}\)
uniformly in m. Indeed the cube shells with \(\|n\|_\infty=a>0\)
have \(24a^2+2\) points. The summed exponential at parameter \(jx\)
is bounded by \(C(jx)^{-3}\), using \(e^{-2jx}\) for \(jx\ge1\).
This proves area scaling in this control and supplies a summable
majorant for (5). The initial \(\log M_{t_0}\) is also at most
\(C(m/t_0)^3\) by the same sum over all occupation numbers.

For an explicit limiting bound take \(c=201/200\). At each fixed
distance i from the last step, \(t/m\to x=c^{-(i+1)}\), since rounding
costs at most four per step. By the preceding majorant the limit of
the upper bound (9) can use the infinite list \(E_n^*\).
We give the constants for this last comparison. Put
\(F(x)=\sum_{n\in\mathbb Z^3}e^{-x E_n^*}\). For \(0<x\le1\),
\[
                    F(x)\le16x^{-7/2}e^{-8x}.                      \tag{10}
\]
To verify this, insert the elementary Gaussian integral
\[
 e^{-x\sqrt y}=\frac{x}{2\sqrt\pi}\int_0^\infty
        u^{-3/2}\exp[-uy-x^2/(4u)]\,du .
\]
Summing the spatial Gaussian by its Fourier series gives
\(\sum_n e^{-\pi^2|n|^2u}=(\pi u)^{-3/2}\sum_j e^{-|j|^2/u}\).
For \(R_j=\sqrt{x^2+4|j|^2}\) substitute \(u=R_j e^v/16\)
in the resulting positive integral. This yields
\[
 F(x)=\sum_j \frac{256x}{\pi^2 R_j^2}
       \int_0^\infty \cosh(2v)e^{-8R_j\cosh v}\,dv .
\]
The integral at \(z=8R_j\) is at most
\(\sqrt{\pi/(2z)}e^{-z}(1+15/(8z)+105/(128z^2))\).
Indeed putting \(s=\cosh v\) and integrating twice by parts
gives \(z^2/3\) times the integral of
\((s^2-1)^{3/2}e^{-zs}\) from one to infinity. Expand the factor
\((1+(s-1)/2)^{3/2}\) through degree two with its upper Taylor
bound and use the three gamma integrals.

For \(j\ne0\), \(R_j-x\ge(\sqrt5-1)|j|\ge(6/5)|j|\).
The image sum after removing \(e^{-8x}\) is at most
\(\coth(24/(5\sqrt3))^3<1.04\), using
\(|j|\ge\|j\|_1/\sqrt3\). Hence (10) follows from \(R_j\ge x\)
and
\[
      \frac{64}{\pi^{3/2}}(1+15/64+105/8192)\,1.04<16.
\]
Using \(E_n^*\ge8\), the sum of (9) is bounded by
\[
        \frac{4F(x)}{1-e^{-16x}}
          \le65x^{-9/2}e^{-8x}\le65 e^{-8}x^{-25/2}.
\]
The last two steps use concavity of \(1-e^{-16x}\) and
\(1-x\le-\log x\). Sum this limiting bound with the weights
of (5), justified by the uniform area majorant. It gives
\[
 \limsup\log M_m
       \le65 e^{-8}\frac{c^{25/2}}{3-2c^{25/2}}<.029
                 \qquad(c=201/200).
\]
For example \(c^{25/2}<1.07,\ e^8>2900\) suffice, by the exponential
series. This proves that the observed recursion passes the full
thermal threshold in this free example at a fixed positive mass.

### 5. One bounded likelihood test at each step

The upper part of (1) admits an alternative costing only a bounded
statistic under the actual joint output Q. With \(g,y,P\) as in (4),
for \(b>0\) put
\[
    J_b=E_Q(1-b/\sqrt y)_+,\qquad 0\le J_b\le1 .
\]
Define the integrand as zero at \(y=0\). From
\(g^2\le bg+(y-b\sqrt y)_+\), which follows by maximizing the
convex difference at the two endpoints of \([0,\sqrt y]\), one has
\[
                  M_{t+d}\le L^d(b\sqrt{M_t}+M_t J_b).             \tag{11}
\]
This holds in both parity cases. Let \(U\ge\log M_t\) be any available
deterministic upper and C the intended information allowance in (1).
Choose
\[
 a=\frac{2r-2}{2r-1},\qquad
 b=a\exp\left(\frac{U/2+(r-1)C}{2r-1}\right).
\]
It is sufficient to verify
\[
              J_b\le\frac{\exp[(1-\theta)(C-U)]}{2r-1}.             \tag{12}
\]
Substitution in (11) gives the next upper \(d\log L+\theta U+(1-\theta)C\).
The original test \(I_r\le C\) implies (12) via
\[
        (1-b/\sqrt y)_+
       \le \frac{a^{2r-2}}{2r-1}\, b^{-(2r-2)} y^{r-1}.
\]
Here \(z^{2r-2}(1-z)\) on \([0,1]\) is maximized at \(z=a\).
The test uses a bounded integrand but still requires the actual
likelihood, and its permitted expectation may be extremely small.

The improvement can be strict for positive transfers. Fix \(t=2h\)
and \(0<4k<t\). On n uniform labels take the input pair law to
be the independent law with probability \(1-\epsilon\) and identical
labels with probability \(\epsilon\), for fixed \(0<\epsilon<1\).
Its density relative to the independent law is
\(1-\epsilon+\epsilon n1_{x=y}\). The pointwise square root defines a
positive kernel with constant eigenvalue
\[
 A_n=\sqrt{1-\epsilon}+B_n,\qquad
 B_n=\big[\sqrt{1-\epsilon+\epsilon n}-\sqrt{1-\epsilon}\big]/n .
\]
All remaining eigenvalues equal \(B_n\). Its positive operator
hth root is pointwise strictly positive. This root is T and the
period-t experiment is the chosen pair law.

With Perron trial and \(u=(B_n/A_n)^{1/h}\) the observed pair has
the same mixture form with \(\alpha=\epsilon u^{2k}\). Thus
\(\alpha\to0\) but \(I_2=\log(1+(n-1)\alpha^2)\to\infty\), since
\(u^h\) is asymptotic to \(\sqrt{\epsilon/[(1-\epsilon)n]}\).
Also \(M_t=A_n^{-2}\) stays bounded, so fix a common finite U.
Then \(J_b\to (1-b)_+\), which meets (12) strictly at \(r=2\)
for every fixed \(C>0\). Indeed with \(x=e^{(U-C)/6}\) use
\(1\le(2x+x^{-2})/3\) and \(b=(2/3)e^{C/2}x\).
This comparison concerns the transfer identities alone.

For a separate signed condition at the longer period see the parallel
derivation

~~~sh
git show 17e800ca7:"$N/YM-forward-typical-cut-recursion.md"
~~~

In the even case with the Perron trial, \(g^2 dP\) in (4) equals
\(M_{t+4k}/M_t\) times the true two-cut law at \(t+4k\).
Indeed after returning to Haar the operator U in §1 has kernel
\(T^{h+2k}/(\lambda^{2k}\sqrt{Z_t})\). Thus the bound
\(g^2 y^{-1/2}\le g\), integrated and followed by Jensen on the
normalized longer-ring law, gives
\[
     \log M_{t+4k}
       \le \tfrac12 \log M_t+
           \tfrac12 E_{t+4k}^{\rm opp}\log y .
\]
This uses a signed log ratio at the output, with its mean under
a different law. By SEED71qvzsa §4 at 5c77968b3, replacing y by the
trial output ratio costs at most \(4k e^{-150\beta N}\) on the right
for that particular trial. A one-sided supersolution estimate alone
does not supply this uniform comparison.

## Not done

**GAP.** The recursion requires control of information for the true
observed law on each contributing scale. A few selected modes or an
order estimate for the number of patches do not give the required
coefficient or the terminal bounds. The Gaussian calculation supplies
no Wilson estimate. The physical comparison, ordered returns and
continuum reconstruction requirements of the original program remain.
