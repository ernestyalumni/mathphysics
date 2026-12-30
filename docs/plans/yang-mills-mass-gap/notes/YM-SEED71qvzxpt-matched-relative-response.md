# YM-SEED71qvzxpt. Relative response densities at matched physical sizes

## Result

Use PS, with even m, \(V=(2m)^3,\ W=mV\), and common real coupling t. Fix \(0<c<C\). At each large R choose any m with
\(cR\le\log m\le CR\). Derivatives keep these periods fixed. For **every fixed** \(N>0\), uniformly on \(R\le t\le2R\),
\[
 \boxed{\quad
 \frac{|(\log S_m)'|+|(\log\zeta)'|+
       \|V_0'\|_2+\|\Psi'\|_2}{W}
                  \le C_N R^{-N} .\quad}                           \tag{1}
\]
Here \(S_m=\sum_{i>1}(\lambda_i/\lambda_1)^m\), \(\zeta=1-Z_{2m}/Z_m^2\), and \(V_0,\Psi\) are the normalized one-copy and odd two-copy amplitudes of PS. For \(S_m\le s_*<1\) the same holds for the full normalized excited amplitude \(V_e\). There is no inverse mismatch-probability multiplier. The ordinary and odd partition functions have no complex zeros within \(R^N/W\) of each such real t at sufficiently large R.

**Conjectured**, conditional on **Source-claims** PS and OO §3, including OM, ON, OP and their cited hypotheses. We use the common approximation to the values of the ordinary pressure without differentiating its error. The conclusion controls densities. Since W grows exponentially in R, (1) leaves open the absolute count on this same family. It also gives no derivative with respect to a changing box.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only b9e052a16 "$N" | grep -E 'YM-SEED71qvzx(om-|oo-|ow-|ps-)'
~~~

## 1. A common real pressure and its slopes

Write
\[
  g=\log Z_m,\quad G=\log\operatorname{Tr}[(\bigwedge^2 T)^m],
  \quad a=2g-G=\log(2/\zeta),\quad
  \ell=m\log\Lambda,\quad \Lambda=\lambda_1(T).
\]
For any fixed \(\alpha>0\), take a multiple of four \(A\asymp R^\alpha\) and hold it fixed on \([R/2,3R]\). Use OO with fixed order J large enough for this exponent. The same A is admissible throughout by allowing one log power. The secant argument of OO §3 gives, with \(L=\log R\),
\[
  \left|g/W-P(t)\right|+\left|\ell/W-P(t)\right|
                      \le C_\alpha L/A^4,\qquad
  P(t)=C_0-\tfrac92\log t-
       \sum_{\substack{j\ge2\\2j-2\le J}}t^{1-j}c_j(A).             \tag{2}
\]
Indeed the comparison on \([A/2,A]^4\) extends in each period separately with at most a factor three in the density error. For the second term send the time period to infinity with the spatial periods fixed. Here \(C_0\) is independent of the box and coupling.

One has \(|P''|\le C_\alpha/R^2\). The oscillation of \(g/W\) is bounded by PS §3, hence so is the oscillation of P. In the variable \(u=t/R\), after subtracting the value at 1, these functions P lie in the **fixed** finite-dimensional span of \(\log u,\ u^{1-j}-1\) on \([1/2,3]\). The uniform norm controls the second derivative in u by norm equivalence. No limit of the coefficients is required.

The function \(G/(2W)\) satisfies the same value estimate since \(a\le C m\) by OW and \(m/W=1/V\). Both \(g/W,\ell/W\) are convex, the latter as a long-time limit of ordinary log pressures. PS (1) bounds the second derivative of \(G/(2W)\) below by \(-C/R^2\). For any of these three pressure functions f, apply the two secant tests to \(f(t)+C t^2/(2R^2)\) with step
\(h=R\sqrt L/A^2\). The value error divided by h and the secant error of the smooth comparison yield
\[
 \sup_{3R/4\le t\le 5R/2}|f'(t)-P'(t)|
                       \le C_\alpha\sqrt L/(R A^2).                 \tag{3}
\]
Thus both \(a'\) and \(g'-\ell'\), divided by W, are \(O_N(R^{-N})\) for any fixed N by taking a sufficiently large fixed \(\alpha\). This controls \((\log S_m)'=(1+1/S_m)(g'-\ell')\) when \(S_m\) is bounded below.

## 2. Removing the small-excitation denominator on the real axis

Set \(x=\log S_m\). On \(S_m\le1/2\), PS (13) shows that \(x+C_1g\) has second derivative at least \(-C_2W/R^2\). There \(-C m\le x\le0\) by OW. Consequently \((x+C_1g)/W\) is within \(C_\alpha L/A^4\) of \(C_1P\).

For the upper derivative estimate at a point with \(S_m<1/2\), take the right secant of length h if the full interval stays in this region. Otherwise stop at the first point \(t_+\) with \(S_m=1/2\). There \(|x'(t_+)|/W\le C_\alpha\sqrt L/(R A^2)\) by (3). The lower curvature bound gives
\[
 x'(t)\le x'(t_+)+C_1(g'(t_+)-g'(t))+C_2 Wh/R^2 .
\]
Use (3) and the bound on \(P''\) to control the right side. The left secant or first left boundary gives the lower estimate. This proves the scalar part of (1) even across arbitrarily many crossings.

## 3. Moving the two amplitudes without paying for a rare event

For positive magnetic and electric couplings \(s,v\) use
\[
 T(s,v)=M_s D_v M_s,\qquad g(s,v),G(s,v),a(s,v)
\]
with both copies at these same prices. The univariate functions denote the isotropic diagonal. The expectation of the electric score computes \(\partial_v G\), by PS (7). The electric proof of PS (5) only uses monotonicity of the full ordinary integral in the selected electric couplings. Thus for \(v\ge s\ge1\)
\[
      \partial_v G(s,v)\le C(W+a(s,v))/v .
\]
Where \(G(s,v)>G(s,s)\), the ordinary partition can only decrease, so \(a(s,v)\le a(s,s)\le C m\). Integrate from the last equality on that component. This gives
\[
             G(s,v)-G(s,s)\le C W\log(v/s).                       \tag{4}
\]
No hypothesis on the anisotropic odd floor has entered.

Let \(z=s+\mathrm i y,\ v=|z|\). Continue the **isotropic** transfer using the holomorphic link kernels. The scalar series in PS proves
\[
              |d_n(z)|\le e^{v-s}d_n(v)
\]
by taking termwise absolute values. Write \(B=D_v^{1/2}M_s\). Up to unitary magnetic phases on the outside, \(T(z)=B^* J_z B\) with \(J_z\) a diagonal electric operator of norm at most \(e^{3V(v-s)}\), also after site projection. Take exterior squares and apply Schatten Hölder first to the power and then to the two B factors. With \(\mathcal A(z)=(\bigwedge^2 T(z))^{m/2}\) this gives
\[
 \begin{split}
 \|\mathcal A(z)\|_2
    &\le\|\bigwedge^2 T(z)\|_{m}^{m/2}
     \le e^{3W(v-s)}\|\bigwedge^2 B\|_{2m}^{m}
      = e^{3W(v-s)+G(s,v)/2}\\
    &\le e^{G(s)/2+C W y^2/s}.                                   \tag{5}
 \end{split}
\]
The norm subscripts are Schatten indices. The last step uses (4) and \(v-s\le y^2/(2s)\). For \(\mathcal B(z)=T(z)^{m/2}\) the same estimate holds with g in place of G, directly by ordinary monotonicity. The transfers are holomorphic in Hilbert–Schmidt norm on compact neighborhoods by the bounded-volume integral kernel or the factorial bounds of PS. The exterior powers and traces used here are holomorphic as well.

For \(F=G,g\) respectively, multiply the corresponding amplitude by
\[
             \exp\{-F(t)/2-F'(t)(z-t)/2\}.
\]
Call the resulting operator \(U(z)\). At the real center it has norm one, and its derivative there is the derivative of the corresponding real normalized amplitude. On a disk \(|z-t|\le d=R^P/W\), with P now any fixed positive exponent, (3) gives
\[
 F(s)-F(t)-F'(t)(s-t)
        \le C_\alpha W\big(d^2/R^2+d\sqrt L/(R A^2)\big).
\]
Choose \(\alpha>P+1\). Both this bound and \(W d^2/R\) tend to zero. By (5), \(\sup\|U(z)\|_2\le2\) there. Cauchy's inequality proves (1) for the field derivatives by taking \(P=N\). For \(V_e\) on \(S_m\le s_*\), PS §6.3 gives the result using the compression and the separated top eigenvalue of \(V_0\).

At almost every t the normalized sorted vector \((\sqrt{q_i})_{i>1}\) of PS §5 has speed at most \(C_N W/R^N\) **on the entire interval**. For \(S_m\le1/2\) use PS (11). Else the sorted spectrum of \(V_0\) has speed bounded by \(\|V_0'\|_2\) by the Hilbert–Schmidt singular-value inequality, and the tail to be normalized has norm at least \(1/\sqrt3\). This extension concerns weights. A nearly degenerate top state can make its spectral projection much harder to follow.

## 4. Complex neighborhoods and higher derivatives

The centered scalar \(D(z)=\operatorname{Tr}(U(z)^2)\) is holomorphic, has modulus at most four on the disk, and equals one at t. Cauchy coefficient bounds give \(|D(z)-1|\le4r/(1-r)\) for \(|z-t|\le rd,\ 0<r<1\). On \(r=1/16\) the analytic square root through one is separated from zero. The exponential centering is nonzero. Taking \(P=N+1\) therefore gives the claimed zero-free radius for both partition functions, including the small difference
\[
    \operatorname{Tr}[(\bigwedge^2 T(z))^m]
      =\tfrac12\big((\operatorname{Tr}[T(z)^m])^2-\operatorname{Tr}[T(z)^{2m}]\big).
\]
Here the left side is the trace of the powered operator. In this disk \(U(z)/\sqrt{D(z)}\) continues the normalized amplitude. It and \(\log D(z)\) are uniformly bounded there. Hence for fixed \(k\ge1\) the amplitude derivatives of order k are \(O_{N,k}((W/R^N)^k)\). The same is true for derivatives of a, since for \(k\ge2\) the affine centerings disappear and for \(k=1\) one has (3).

In the region \(S_m\le s_*<1\) this higher derivative conclusion also holds for \(\log S_m\) and \(V_e\). Here are details to avoid division by a small tail. On a fixed smaller disk of radius \(c_{s_*}d\) the two normalized amplitudes differ from their central values by \(O(c_{s_*})\) in Hilbert–Schmidt norm. Use the spectral separation in PS §6.3 and a circular resolvent contour of radius one third of that separation around the central top eigenvalue of \(V_0\). The Neumann series gives a holomorphic rank-one projection \(P_1(z)\) with uniformly small change in operator norm. Set
\[
    C(z)=(P_1(z)\otimes I)\Psi(z)(P_1(z)\otimes I),
                 \qquad \Theta(z)=4\operatorname{Tr}(C(z)^2).
\]
Then \(\Theta(t)=\theta\ge2/3\) and its change is uniformly small by Hilbert–Schmidt Cauchy. Contract the first copy of \(2C(z)/\sqrt{\Theta(z)}\) against a fixed unit top vector at t on both sides, and divide by the matrix element of \(P_1(z)\) against that vector. This bounded holomorphic operator equals \(V_e\) for real arguments near t by PS §6.3.

Finally \(p_1(z)=\operatorname{Tr}(P_1(z)V_0(z)^2)\) stays close to its central value at least \(1/(1+s_*)\). On the real line \(\theta\zeta=2p_1(1-p_1)\), so
\[
                 \log S_m=\log\theta-a-2\log p_1 .
\]
The bounded local logs of \(\Theta,p_1\), together with the result for a, give the claimed derivative estimates. In particular this provides an independent verification of the small-excitation slope in §2 using the fields. This last argument uses a fixed amplitude separation only at the center, with no assumption on excited multiplicities.

## 5. Scale of the remaining question

Since \(W=mV\), the error permitted in the logarithmic response in (1) still exceeds a constant by an exponential factor in the physical regime. Even a putative \(O(1)\) contribution to \(\log S_m\) from a single low level could matter to the threshold while being invisible in the density estimates. To use signed response for the absolute test one needs a reference value and much tighter control of its integrated change, or an independent estimate of the actual low spectrum.

## 6. A version with fewer pressure inputs

For **each fixed \(0<N<14/13\)** the same assertions, including the disks and the field estimates, use just the pressure comparison of OL §§3–5 in place of OO and its higher-order chart inputs. Keep PS and its dependencies. Choose \(0<\delta<1/26\) with \(N<1+2\delta\). At each t the OL width is \(A(t)=4\lceil t^\delta/4\rceil\). Equations (8)–(9) there and the time secant in §5 there give both values in (2) with error \(O_\delta(L/R^{4\delta})\) and with
\[
        P(t)=-3\log\mathcal V+\tfrac92\log(2\pi/t)
                        -3\langle\omega\rangle
\]
in OL notation. This function is independent of the rounded width. Thus (3) uses \(h=R^{1-2\delta}\sqrt L\) and gives error \(O_\delta(R^{-1-2\delta}\sqrt L)\). For the complex disk take any fixed exponent strictly between N and \(1+2\delta\). The product of this real slope error and W times the radius tends to zero, as required in §3. The fixed shrinkages of §4 still leave radius at least \(R^N/W\). This verifies the smaller range separately from the arbitrary-order argument.

## 7. A sharper vertical complex estimate

The PI supplied the following refinement of (5). For \(s\ge1,\ |y|\le1/s\) the last penalty in (5) can be taken to be \(C W y^2/s^2\). In fact
\[
  d_n(z)=b_n z^{n-1}\int_0^2 e^{-z u}[u(2-u)]^{n-1/2}du
\]
with \(b_n>0\) independent of z. Substitute \(u=1+x\) and expand the exponential. The even moments are beta integrals with consecutive ratio \((j+1/2)/(j+n+1)\) at powers \(2j,2j+2\), giving the PS series after matching the leading coefficient. Under the probability on u at real s in this integral, take an independent copy \(u'\). The squared modulus of its characteristic function is \(E\cos(y(u-u'))\). The bound \(\cos x\le1-x^2/2+x^4/24\), bounded support and \(\log x\le x-1\) give
\[
 \log |d_n(s+\mathrm i y)/d_n(s)|
   \le \tfrac12 y^2((n-1)/s^2-\operatorname{Var}u)+C y^4
   =-\tfrac12 y^2(\log d_n)''(s)+C y^4
   \le e_n(s)y^2/s^2+C y^4 .
\]
If \(y^2/s^2\le1/2\), take \(v=s(1+2y^2/s^2)\) in PS (4), so \(1-s/v\ge y^2/s^2\). Thus
\[
             |d_n(s+\mathrm i y)|\le d_n(v)\exp(C y^2/s^2)
\]
using \(y^4\le y^2/s^2\). Repeat the factorization in §3 with this v and apply (4). For \(y^2/s^2>1/2\) in the stated strip, s is bounded and (5) suffices. This improves the vertical penalty without modifying the real pressure input.
