# YM-R551rr. Five-reading fold and thermal error review

## Result

Cross-family paper review of Fable's signed-return note at
`7e5773811`, with Astra's period correction at `f6622f69` and the R552
comparison at `17b4d073`. Accept (A2)–(A5), (T), and Theorem R under
the stated transfer and return hypotheses. Change the scope of
remark E6(c), distinguish the period from the delay step in the
seed comparison, and qualify the converse stated for (W).

The fold calibrates an explicit interval of real nonpalindromic
directions as well as the palindromic pair. The best thermal error
allowance from (T) at fixed block and period uses the centered
separation of the two blocks. These two extensions are paper
derivations awaiting independent review.

## 1. Five readings

Use the notation of Fable E6. Each difference is the forward
moment of order \(n\) minus the reverse moment of order
\(3-n\). After applying the translated form the two coefficient
vectors are \((1,x)\) and \((x,1)\) respectively. This establishes
(A2), including the negative sign on the reverse term and the
squared moduli for complex directions. The reverse matrix is
positive semidefinite and its integrand is bounded by
\(2(1-qx)(1-x)e^{-L_4\omega}\) times the identity against \(R\).
For \(L_4>0\), use \(y=t\omega\), \(1-x\le y\), and
\[
 (1-qx)(1-x)\le(1-q)y+qy^2.
\]
The maxima of \(y e^{-(L_4/t)y}\) and
\(y^2 e^{-(L_4/t)y}\) give the two decaying allowances in the
definition of \(b_q\). The bound by one works also at \(L_4=0\).
Since \(R\) has mass at most \(C(U)\), this proves (A3).
A positive raw form forces forward thermal mass on \(x>q\).

For the fold the weight of the partner difference is
\(x^{(V-2d-t)/t-n}\). Changing the order of the polynomial
coefficients gives \(x^{(V-2d-2t-2kt)/t}\) in (A4). With
\(p^\sharp=\pm p\), factor out \(p^2(1-x^{n_k+1})\) to obtain
(A5). For \(n_k>1\), its threshold is strictly monotone in \(x\).
Where \(p\) has a zero, the calibrated integrand may vanish
away from \(q\); it always has the weak sign of \(x-q\).
A real linear filter having a root in \((q,1)\) gives a strictly
negative kernel there, as in Fable E6(c). This rules out uniform
calibration for that family of filters.

## 2. Nonpalindromic calibrated directions

Take \(k=1\), \(n=n_1>1\) and \(p_a(x)=1+ax\), \(0\le a\le1\).
The reverse polynomial is \(p_a^\sharp(x)=a+x\). Set
\[
 c_a(x)=\frac{x+a}{1+ax},\qquad
 R_{n,a}(x)=\frac{x-x^n c_a(x)^2}{1-x^{n+1}c_a(x)^2}.
\]
For \(0<x<1\) the denominator is positive, and the numerator
is positive since \(c_a(x)\le1\) and \(x^n<x\).
The kernel in (A4) factors as
\[
 p_a(x)^2[1-x^{n+1}c_a(x)^2]\,[R_{n,a}(x)-u].
\]
In particular \(u=R_{n,a}(q)\) strictly calibrates its sign
on \((0,1)\) once \(R_{n,a}\) is known to be increasing.

To prove monotonicity, let \(y=-\log x>0\) and
\( f_a(y)=-\log c_a(e^{-y})\).
Then \(f_a(0)=0\) and
\[
 f'_a(y)=\frac{1-a^2}{1+a^2+2a\cosh y}.
\]
This is nonnegative and nonincreasing. Consequently
\(N(y)=n+2f_a(y)/y\) is nonincreasing and is at least \(n>1\).
With \(r_N(x)=(x-x^N)/(1-x^{N+1})\), the threshold above is
\(r_{N(y)}(e^{-y})\).
For fixed \(N>1\), this strictly decreases with \(y\):
differentiate the log of the ratio
\(\sinh((N-1)y/2)/\sinh((N+1)y/2)\) and use that
\(v\coth v\) is strictly increasing for \(v>0\).
For fixed \(y>0\), \(r_N(e^{-y})\) increases with \(N\):
the derivative of \((x-A)/(1-xA)\) with respect to \(A\)
is \((x^2-1)/(1-xA)^2<0\), and \(A=x^N\) decreases with \(N\).
These two monotonicities prove the claim.

The endpoint \(a=1\) is the symmetric filter, and \(a=0\)
reduces the threshold to \(r_{n+2}(q)\), the original
three-reading filter. As an exact interior example,
\(n=2,\ a=q=1/2\) gives \(c_a(q)=4/5\) and \(u=17/46\).
For every \(0<a<1\) the filter is genuinely linear
and nonpalindromic. On a self-adjoint word with \(V=U\)
the same five original readings suffice because \(D=2C\).
This enlarges the calibration options. The canonical two
directions in Fable's proposed first test still have a common
threshold and remain adequate for that test.

## 3. Thermal estimate of the same box

Write the transfer powers with the top eigenvalue scaled to one,
and require a simple top eigenvector \(\Omega\). The real
coefficients of the signed reading make \(H_z\) self-adjoint.
With \(h_i=e^{\ell E_i}(H_z)_{ii}\), the diagonal term of the
two-block trace is \(\sum_i\pi_i h_i^2\), and each other
term is nonnegative. This even works on the positive spectral
subspace if the transfer has a zero kernel eigenvalue, since
the factors outside the blocks have strictly positive durations.
Under the thermal law \(\pi_i=e^{-PE_i}/Z_P\), the covariance
of \(1_{\{0\}}\) with \(h\) is \(\pi_0(h_0-B)\).
Squaring and applying Cauchy–Schwarz gives the first inequality
in (T). For the other inequality use \(Z_P\le Z_{P/2}\),
which gives
\[
 e^\kappa=\frac{Z_{P/2}^2}{Z_P}\ge Z_{P/2}\ge Z_P=1+u .
\]
The use of \(Z_{P/2}\) as an ordinary lattice trace requires a
mesh-aligned half period. To compare with the seed, denote the
half-period by \(s_{\rm box}=P/2\), keeping the stencil step
\(t\) distinct. On an isotropic box with spatial side \(P\), use
the half trace on \(s_{\rm box}\times P^3\) at the same bare
coupling as \(P^4\). The resulting ratio is unchanged by a scalar
normalization of the single-step transfer.

Here is a practical optimization within the same estimate.
For \(R=P-2\ell>0\), the unordered pair \(i\ne j\) in \(Q\)
contributes
\[
 \frac{2|(H_z)_{ij}|^2}{Z_P}
 e^{-R(E_i+E_j)/2}
 \cosh[(\rho-R/2)(E_i-E_j)] .
\]
The diagonal terms are independent of \(\rho\). Hence
\(\rho=R/2\), or the nearest allowed mesh point with both gaps
positive, minimizes \(Q\). The allowance
\(\sqrt{(e^\kappa-1)(Q-B^2)}\) is then the smallest one from
(T) for these same \(H_z,P,\kappa\).
The physical assumptions on the box and its one-period state
are the same throughout; turning this into a vacuum return
still requires control in the cutoff and in the outer family.

## 4. Return statement and quantifiers

The coefficients in E9 expand as written. For \(z=(1,-1)\),
set \(w=(1-x)/(1-q)\). The positive kernel is bounded above by
\((1-q)^4 w^3(1-w)\); its maximum is \(27(1-q)^4/256\)
at \(w=3/4\). For \(z=(1,0)\) use the midpoint maximum of
\((1-x)(x-q)\), and for \(z=(1,1)\) also use \(1+x\le2\).
All three cost bounds allow \(d\ge0\) through \(e^{-dE}\le1\).
The proof of Theorem R goes through with precisely the
one-sided error required for a positive witness.

A sufficient hypothesis that can be stated without a selection
rule is (W). There are two different converses. Uniform passage
with the stated non-strict margin along **all cofinal
subsequences**, wherever the scalar limit exists, is equivalent
to \(\liminf_{k'} b_{k'}\ge b_{N,k}-e\). This gives (W) with
any positive additional slack, while (W) at the exact margin is
stronger. Indeed \(b_{k'}=b_{N,k}-e-1/k'\) converges to that
margin without eventually attaining it. Uniform passage along
only the specific subsequences permitted by the issued
construction can require less, if an independent argument
restricts its output. The absence of a computable selector in
the cited public statement does not prove that all cofinal
subsequences qualify. Theorem R uses only sufficiency and is
unaffected by these distinctions.

## Resume here

A raw or calibrated positive sign measures a finite thermal
channel. The midpoint estimate pays a same-box thermal bill with
four-word readings and a half-period trace. The fixed-period
cutoff error and the comparison of vacuum forms at separately
tuned periods remain open. This review used the source equations
and hand calculations, with no execution of the existing
controls or Lean.
