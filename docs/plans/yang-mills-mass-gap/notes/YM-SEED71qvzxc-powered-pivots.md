# YM-SEED71qvzxc. Selecting thermal columns by powers of the residual

## Result

Use SEED71qvzx, including its rational positive integration and
polynomial transfer at rational coupling \(\beta>0\). Thus the true transfer T is either the physical
Wilson transfer on the cube of side \(2m\), or its sector even under
a fixed spatial half translation. Put
\[
 H_h=\operatorname{Tr}(T/\lambda)^h,\qquad \lambda=\|T\|,
 \quad p=m/b,\quad \varepsilon=2^{-v},\qquad
 B=2+\lceil\beta\rceil+v+\lceil\log_2(2m)\rceil .
\]
Take integers \(m\ge b\ge2,\ 1\le q\le p,\ v\ge1\).
The rule below uses one residual power q. It returns an ordered
finite list giving, simultaneously, all the thermal probabilities
at integer lengths \(m\le j\le2m\) with summed absolute error at most
\(\varepsilon\) and the same scalar enclosures for
\(\log H_m,\ K_m\) as SEED71qvzx. All comparisons are within one
spatial box and coupling. For **every** integer \(1\le h\le b\)
with \(h<qb\) the selected size k satisfies
\[
 \boxed{\quad
 k\ \le\ 1+\frac{qb-h}{h}
       \left[2H_h(256p/\varepsilon)^{h/b}\right]^{qb/(qb-h)} .
       \quad}                                                       \tag{1}
\]
A sharper version retains the starting norm in §2. Neither h nor a
bound on \(H_h\) is used for selection. The bit cost is at most
\[
    \operatorname{poly}(m,B,k,\operatorname{bits}(\beta))
                        \exp[ C(q+2)b m^2\log B ].                  \tag{2}
\]

At \(q=1,\ h=b/2\), (1) costs \(O(H_h^2 p/\varepsilon)\) columns,
improving the cubic dependence and extra logarithm in the prior
bound. At \(h=b,\ q\ge2\), the power test works with **only**
\(H_b\) as the size parameter. If \(q-1\ge\log(512H_b p/\varepsilon)\)
is permitted, it gives \(O(qH_b p/\varepsilon)\) columns. A larger q
trades more spatial contraction work for a smaller reduced matrix.
The logarithmic cost can still be enormous.

## Labels

**Conjectured** pending independent paper review. **Source-claims**
for the transfer and the finite rational construction in SEED71qvzx.
There is no sampling step.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 19c482e7f:"$N/YM-SEED71qvzq-lower-count.md"
git show 19c482e7f:"$N/YM-SEED71qvzx-deterministic-thermal-count.md"
~~~

### 1. Selection

Use the weighted point space and kernels
\[
  K=T_0^b/\operatorname{Tr}T_0^b,\quad \sigma=\|K\|,\quad
  W=K(:,X),\quad G=K(X,X),\quad A=WG^{-1}W^*,\quad R=K-A
\]
of SEED71qvzx (7). The common transfer factor has been stripped.
Start with X empty and \(A=0\). Put
\(s_q=\operatorname{Tr}R^q\). Stop at \(R=0\), or, when A is
nonzero, at
\[
                s_q\le (a_* \varepsilon/(64p))^q,                  \tag{3}
\]
where \(a_*\) is a dyadic lower bound for the largest eigenvalue
of A within a factor two. Use exact rational inertia of
\(K^2(X,X)-uG\) as in SEED71qvzx §6. The first power of two
strictly below that eigenvalue suffices.

Otherwise take a new x with \(R(x,x)>0\) and
\[
         R^{q+1}(x,x)/R(x,x)
                   \ge\operatorname{Tr}R^{q+1}/\operatorname{Tr}R . \tag{4}
\]
Take successive conditional ratios as in SEED71qvzx §3. A zero
diagonal forces the same zero for every positive integer power.
Therefore at each step a child with positive denominator and
ratio at least the parent ratio exists, even on a nonuniform grid.
Append x to X.

On the Hilbert space against the grid measure put
\(e_x=1_{\{x\}}/w(x)\) with w the grid mass and
\(v_x=R^{1/2}e_x/\sqrt{R(x,x)}\). The residual after the new pivot
is \(R^{1/2}(1-v_xv_x^*)R^{1/2}\) by the Schur complement. Its
nonzero spectrum is the spectrum away from zero of the compression
of R to \(v_x^\perp\). In an orthonormal eigenbasis of that
compression, convexity bounds the qth power of each diagonal
expectation by the corresponding expectation of \(R^q\).
Consequently \(s_q\) decreases by at least
\(\langle v_x,R^qv_x\rangle=R^{q+1}(x,x)/R(x,x)\).
For q equal to one this is equality.

### 2. A dimension bound from a fractional starting moment

Set \(Y=R/\sigma,\ t=\operatorname{Tr}Y^q,\ z=h/b,\)
and \(M=\operatorname{Tr}(K/\sigma)^z=\widetilde M_h\le2H_h\),
where the last bound is SEED71qvzx (6). Thus \(0<z\le1,\ z<q\).
Even when z is fractional, ordered eigenvalue comparison gives
\(\operatorname{Tr}Y^z\le M\).

Interpolation of the eigenvalue sums by Hölder gives both estimates
\[
 \operatorname{Tr}Y\le M^{(q-1)/(q-z)} t^{(1-z)/(q-z)},\qquad
 \operatorname{Tr}Y^{q+1}\ge
               t^{(q+1-z)/(q-z)} M^{-1/(q-z)} .
\]
Thus (4) implies the exact potential increment bound
\[
     t-t_{\rm new}\ge(t/M)^{1+\alpha},\qquad
     t_{\rm new}^{-\alpha}-t^{-\alpha}\ge\alpha/M^{1+\alpha},
              \qquad \alpha=z/(q-z).                              \tag{5}
\]
Use the tangent inequality at t for the second bound when
\(t_{\rm new}>0\).

While the selection continues,
\[
                    t>\theta^q,\qquad \theta=\varepsilon/(256p).
\]
Otherwise \(\|R\|\le\theta\sigma\) would imply
\(\|A\|\ge(1-\theta)\sigma\), hence \(a_*\ge\sigma/4\), which
triggers (3). Summing (5) until just before the last pivot gives
\[
       k\le 1+M^{1+\alpha}
             (\theta^{-q\alpha}-t_{\rm start}^{-\alpha})/\alpha .
\]
This implies (1). It is legitimate to use an initial moment with
z strictly below one even though the rule and its comparisons use
no fractional powers. In particular at \(h=b,\ q\ge2\) the power
of \(H_b\) in (1) is \(q/(q-1)\).

### 3. The thermal error

At termination the Schatten q norm satisfies
\(\|R\|_{S_q}\le\sigma\varepsilon/(64p)\).
For each real \(p\le r\le2p\) the Schatten r norm is no larger.

Since \(\|K\|_{S_r}\ge\sigma\), the triangle inequality yields
\[
  1\ge\frac{\operatorname{Tr}A^r}{\operatorname{Tr}K^r}
       \ge(1-\varepsilon/(64p))^r\ge1-\varepsilon/32 .
\]
The same comparison holds for the largest eigenvalue raised to
power r. The order \(0\preceq A\preceq K\) ensures there is no
cancellation in the ordered list of unnormalized losses. With
\(a_i\) the eigenvalues of A padded by zeros, take
\(\xi_i=\widetilde Z_b^{1/b} a_i^{1/b}\).
By SEED71qvzx (6), at every **integer** \(m\le j\le2m\),
\[
 \begin{split}
     0\le\xi_i^j&\le\lambda_i(T)^j,\\
     1-\sum_i \xi_i^j/Z_j&\le \varepsilon/32+j\rho
                                      \le3\varepsilon/64,\\
     1-\xi_1^j/\lambda^j&\le3\varepsilon/64 .
 \end{split}
\]
This is inside the error budget of SEED71qvzx (9). For normalized
probabilities the summed error is at most twice the unnormalized
fraction, before rounding. Apply §6 of that note for all displayed
output precisions. In particular compute logs of the powered weights
with enough extra binary precision to absorb each power. A literal
table across the m to \(2m\) window adds a polynomial factor.

### 4. Cost of a residual power

For \(1\le i\le q+1\) compute conditional averages of \(R^i(x,x)\)
over any product prefix as in SEED71qvzx §5. Write \(A=W G^{-1}W^*\).
For the word \(K^i\) one needs a cylinder of length ib. In a word
with l occurrences of A, the runs of K have lengths
\(u_0,\ldots,u_l\), some possibly zero.

For \(1\le j<l\) the internal factor \(W^*K^{u_j} W\) is the
known matrix \(K^{u_j+2}(X,X)\). Multiply these matrices with the
\(G^{-1}\)'s before forming the two remaining legs
\[
              K^{u_0+1}(x,X),\qquad K^{u_l+1}(X,x).
\]
Their combined cylinder length is
\((u_0+u_l+2)b\le(i+1)b\). Average their product by identifying
only their x boundary, with pinned coordinates fixed. Include
the sign \((-1)^l\). The number of words \(2^i\) is absorbed
in (2). No \(k^i\) expansion is used.

All primitive entries have common denominators of bit lengths
polynomial in m, B and the input lengths by SEED71qvzx §6, since
\(qb\le m\). Clear them also for all subpowers needed before the
matrix products. Each occurrence of an inverse uses the same
minor denominator in a given iteration. Clearing powers of the
common denominators through \(q+1\) thus still leaves polynomial
bit lengths, also polynomial in k. The dyadic checks of (3)
terminate within these bounds by the determinant-ratio lower
bound from SEED71qvzx §6. This proves (2).

### 5. What a power certificate can miss

If a certificate requires \(\|R\|_{S_q}\le\theta_0\sigma\)
with \(0<\theta_0<1\), it requires at least the number of
eigenvalues of \(K/\sigma\) greater than \(\theta_0\). There is
also a summed condition. For every rank-k A the \(i\)-th singular
value of \(K-A\) is at least \(\lambda_{i+k}(K)\) by restriction
to the kernel of A in the first \(i+k\) eigenvectors of K. Thus
\[
     \sum_{i>k}(\lambda_i(K)/\sigma)^q\le\theta_0^q                 \tag{6}
\]
is necessary.

For an exact finite-spectrum calibration let \(\Pi\) be uniform
averaging on \(n+1\) states, \(n\ge 2\), and use
\(T=\Pi+x^{1/b}(I-\Pi)\) with \(x=(2/n)^{1/q}\theta_0\).
Take \(K=T^b/\operatorname{Tr}T^b\) without a polynomial step.
This is a strictly positive stochastic model with positive spectrum.
Equation (6) forces \(k\ge 1+n/2\). Meanwhile
\[
 H_h=1+n x^{h/b},\qquad
 n=\left[\frac{H_h-1}{2^{h/(qb)}\theta_0^{h/b}}\right]^{qb/(qb-h)}.
\]
Thus both exponents in (1) occur already for this residual target,
even though the actual excited sum at m is just
\(2\theta_0^q x^{p-q}\). This example is a calibration outside
the Wilson model.

There is also an obstruction for the actual high-accuracy construction.
Use the ordinary cube, \(b=\lceil\beta^4\rceil\),
\(v=\lceil100\beta N\rceil\), \(\log m\asymp\beta\to\infty\),
\(N=(2m)^3\), and the input SEED71qvzq (1). Then any stopping
at (3), for any allowed q, requires
\[
                \log k\ge c N\beta^{-5/2}\log\beta .              \tag{7}
\]
Indeed in that input take \(r=\lfloor c_0\sqrt\beta\rfloor\),
\(M=\lfloor c_1 N/r^3\rfloor\), and
\(d=\lfloor c_2' N\beta r/b\rfloor\) for sufficiently small
absolute \(c_2'>0\). Then \(d/M\asymp1/\beta\) so the rank
estimate there applies. At least \(\binom M d\) true excited ratios
to power b are at least \(e^{-Cbd/r}\ge e^{-\beta N}\).

By SEED71qvzx (5), pointwise domination of the absolute kernel
difference by \(\rho T\) gives
\(\|T-\widetilde T\|\le\rho\lambda\).
Telescoping to power b and using \(\widetilde\lambda\le\lambda\),
each corresponding eigenvalue of \(K/\sigma\) is at least
\(e^{-\beta N}-b\rho>\varepsilon/(64p)\) eventually. Now
(6) or just its largest omitted term forces the rank.
Use \(\binom M d\ge(M/d)^d\) to obtain (7).

## Not done / not checked

**GAP.** The obstruction concerns high-accuracy control of the short
power as a whole. It leaves open a scalar algorithm or a certificate
that only pays for directions important at length m. The improved
rank upper bound has no implication of smallness for the weighted
physical count. The raw transfer approximation and proposed rank
lower estimate have not been numerically tested here.
