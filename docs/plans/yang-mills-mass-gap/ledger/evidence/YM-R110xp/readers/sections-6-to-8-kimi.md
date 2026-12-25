# Referee answer to `3-sections-6-to-8.md` — Kimi K3.1 Pro

I read the requested packet independently and did not read the existing answer from another model. Formula (3), Proposition 4, Lemma 5, Proposition 3 and Proposition 8 are used as inputs where the prompt instructs; this report does not independently certify their proofs.

## 1. Lemma 9(i): **GAP in the written geometry; the numerical constants are CORRECT**

The sentence

> “The stacks are not met.”

requires an explicit tree-rectangle enumeration. The assertion is consistent, but the displayed text does not exhibit the contractions needed to prove it or the two counts.

For a nonwrapping link in direction \(\mu\), the tree loop decomposes into at most \(3\Lambda\) unit rectangles, one for each paired transverse tree edge. Its \(\mu\)-sides satisfy \(x_\mu\le L_\mu-2\). For a wrapping link, first shift the closed \(\mu\)-line to the origin: each of at most \(3\Lambda\) transverse steps uses at most \(L_\mu\le\Lambda\) plaquettes, giving the additional \(3\Lambda^2\), besides the initial at most \(3\Lambda\). In a \((\mu,\nu)\)-rectangle, choose the transverse coordinates among \(0,\ldots,x_\nu-1\). They exclude \(L_\nu-1\), while a nonwrapping \(\mu\)-side excludes \(L_\mu-1\). Thus the last-coordinate stacks can indeed be avoided. Some version of this argument must be added to make the proof self-contained.

Conditional on these counts, every constant checks. Put \(\eta=\Lambda\delta\). Then
\[
\delta^2=\sum_p|1-\varepsilon_pU_p|^2=2S_z,
\]
and Cauchy–Schwarz on a path contracted across \(n\) plaquettes gives the stated \(\sqrt n\,\delta\) bound. Since \(\Lambda\ge2\),
\[
\sqrt{3\Lambda}\,\delta\le\sqrt{3/2}\,\eta=1.22474\ldots\,\eta<1.23\eta,
\]
\[
\sqrt{3\Lambda+3\Lambda^2}\,\delta
\le\sqrt{3+3/\Lambda}\,\eta\le\sqrt{4.5}\,\eta
=2.12132\ldots\,\eta<2.13\eta.
\]
The full plaquette commutator loop has at most \(\Lambda^2\) plaquettes, so its error is at most \(\eta\).

For the quaternion estimates, set
\[
r=\sqrt{1-\eta^2/4}\ge\sqrt{15}/4=0.9682458\ldots
\qquad(\eta\le\tfrac12).
\]
The negative \((3,4)\) commutator gives
\(|\omega_3\times\omega_4|\ge r\). Hence \(|\omega_3|,|\omega_4|\) and the sine of their angle are at least \(r>.96\). In the chosen frame, \(y,y_2\ge r\), so
\[
|\Omega_3-e_1|,\ |\Omega_4-e_2|
\le\sqrt{2(1-r)}
\le\frac{\eta}{\sqrt{2(1+r)}}
\le .5042\,\eta<.51\,\eta.
\]
For \(\mu=1,2\), the positive commutators give
\[
|\omega_\mu\times e_1|\le\frac{\eta}{2r}
\le.5164\,\eta<.52\,\eta.
\]
Since \(|y_1|\le\eta/2\) and \(y_2\ge r\),
\[
|\omega_\mu\times e_2|
\le\frac1r\left(\frac\eta2+\frac\eta2(.52\eta)\right)
\le.6507\,\eta<.67\,\eta.
\]
Therefore
\[
|\omega_\mu|^2
\le|\omega_\mu\times e_1|^2+|\omega_\mu\times e_2|^2
\le(.52^2+.67^2)\eta^2,
\]
so \(|\omega_\mu|\le.8481\eta<.85\eta\). Choosing \(s_\mu=\pm1\) according to the scalar part and using \(|\omega_\mu|\le.425\) gives
\[
|\Omega_\mu-s_\mu|
\le\sqrt{\frac{2}{1+\sqrt{1-.425^2}}}\,|\omega_\mu|
<.88\eta.
\]
In class b this yields the contradiction
\[
.96<r\le|\omega_1\times\omega_2|
\le|\omega_1||\omega_2|\le(.85\cdot\tfrac12)^2=.180625<.19.
\]
Thus \(\eta>1/2\), and \(S_b=\eta^2/(2\Lambda^2)>1/(8\Lambda^2)\).

Finally, in class a and \(\eta\le1/2\),
\[
\Delta\le(2.13+.88)\eta=3.01\eta,
\qquad
S_a=\frac{\eta^2}{2\Lambda^2}
\ge\frac{\Delta^2}{2(3.01)^2\Lambda^2}
\ge\frac{\Delta^2}{19\Lambda^2}
\ge\frac{\Delta^2}{32\Lambda^2}.
\]
If \(\eta>1/2\), then \(\Delta\le2\) implies
\(S_a>1/(8\Lambda^2)\ge\Delta^2/(32\Lambda^2)\). The final \(32\) and \(8\) are correct.

## 2. Lemma 9(ii): **CORRECT**

On nonwrapping tree links both flat fields equal \(1\), hence
\[
|\tau_x-\tau_{x+\mu}|\le\delta.
\]
The nonwrapping tree connects every \(x\) to \(0\) by at most \(4\Lambda\) edges, so
\[
|\tau_x-\tau_0|\le4\Lambda\delta.
\]
Multiplying around a closing axis, rather than estimating only its final link, gives with \(t=\tau_0\)
\[
|t\bar\Omega_\mu t^{-1}-\bar\Omega'_\mu|
\le L_\mu\delta\le\Lambda\delta.
\]
For \(\mu=1,2\), unequal central signs would have distance \(2\), contradicting \(\Lambda\delta<2\). Thus all four holonomies agree and \(\bar U=\bar U'\).

For \(j=1,2\), if \(\omega\) is the vector part of \(t\),
\[
|t e_jt^{-1}-e_j|=2|\omega\times e_j|\le\Lambda\delta.
\]
Consequently
\[
|\omega|^2\le|\omega\times e_1|^2+|\omega\times e_2|^2
\le(\Lambda\delta)^2/2.
\]
For one sign,
\[
|t\mp1|\le\sqrt2|\omega|\le\Lambda\delta,
\]
and therefore for every \(x\)
\[
|\tau_x\mp1|\le4\Lambda\delta+\Lambda\delta=5\Lambda\delta.
\]
Both the constant \(5\) and the condition \(\Lambda\delta<2\) are correctly used.

## 3. Formula (7): **CORRECT**

Exact flatness requires \([\Omega_3,\Omega_4]=-1\) and commuting holonomies in the other planes. After the stated global rotation this forces \(\Omega_3=e_1\), \(\Omega_4=e_2\), while \(\Omega_1,\Omega_2\) commute with both and are therefore central: \(\Omega_1=s_1\), \(\Omega_2=s_2\), \(s_j=\pm1\). These are exactly four fields. Their central holonomies distinguish them under periodic gauge transformations.

Formula (7) uses boundedness and gauge invariance of \(\Psi\), invariance of \(dU\) under each fixed gauge transformation, normalized Haar measure \(d\tau\), and bounded measurability of \(h\). For each fixed flat field, substituting \(V=U^\tau\) gives
\[
\int dU\,\Psi(U)\int d\tau\,h([U^\tau\bar U^{-1}])
=\int d\tau\int dV\,\Psi(V)h([V\bar U^{-1}])
=\int\Psi(V)h([V\bar U^{-1}])\,dV.
\]
The four terms are then summed explicitly. There is no missing factor \(4\), \(2\), or \(1/2\). The later upper/lower comparison additionally uses \(\Psi\ge0\); gauge invariance of \(A\) permits estimating it in a convenient gauge.

## 4. Proposition 10: **CORRECT**, using the cited sector reduction as an input

### (i)–(iii)

There are \(6V\) plaquettes, so when none is large,
\[
\Sigma\le6Vt_0^2.
\]
The cubic/quartic and loop terms are respectively \(O(Vbt_0^3)\) and \(O(V\mu^\theta t_0^2)\), and are dominated by \(b\lambda\Sigma/2\). At a large plaquette,
\[
b\phi(\operatorname{chord}U_p)
\ge b\lambda't_0^2=\lambda'\mu^2.
\]
Also \(Vb^{-11/10}\to0\) and \(Vw\to0\). The total Haar mass is \(1\), and the factors from \(E\) and \(g\) are uniformly bounded once \(Vw\le1\); the quoted bounds \(8e^{-\lambda'\mu^2}\) and \(Z_{\rm tot}\le8\) are safe.

Using the cited identity \(\sum_p\operatorname{chord}^2=S_z/18\) gives
\[
S_z\le18\Sigma\le108Vt_0^2=108P^4t_0^2.
\]
For class b, Lemma 9 at \(\Lambda=6P\) requires \(S_b\ge1/(288P^2)\), incompatible with the preceding bound once
\[
108P^4t_0^2<\frac1{288P^2}
\iff 31104P^6\mu^2<b,
\]
which holds for large \(b\). Thus class b has only the large-plaquette contribution.

### (iv): radii, gauge factors and \(c_0\)-powers

Lemma 9 and \(S_a\le108P^4t_0^2\) give
\[
\Delta^2\le32(6P)^2(108P^4t_0^2)
=124416P^6t_0^2,
\]
so \(\Delta<352.73P^3t_0<r_0=360P^3t_0\). The remaining margin covers the asymptotically negligible change from quaternion distance to the coordinates \(w\).

For \(\xi_0\),
\[
|D\xi_0|^2=\langle D\xi_0,w\rangle
\le|D\xi_0|\,|w|,
\]
hence \(|D\xi_0|\le|w|\). Since \(D^*D\ge4/\Lambda^2\),
\[
|\xi_0|\le\frac\Lambda2|D\xi_0|\le\frac\Lambda2|w|.
\]
In the largest case \(X=D\), \(|X|=36P^4\), \(\Lambda=6P\), and therefore
\[
\|\xi_0\|\le|\xi_0|
\le3P\sqrt{432P^4}\,(1.1r_0)
=68.589\ldots P^3r_0.
\]
Thus a fixed \(C_1\ge2195\) already gives \(\|\xi_0\|\le r_1/32\). The power \(P^3\) in \(r_1/r_0\) is correct.

The factor \(2\) is also correct. The lower estimate for \(A\) retains two regions, near \(\tau=+1\) and \(\tau=-1\), which have the same gauge action. The upper estimate has only one contributing flat field and these same two regions. The right side of (7) has four flat-field integrals, so the ratio has net factor \(4/2=2\). Site-dependent central signs acting trivially on every link must be constant on each connected torus. For two \(B\)-tori the corresponding count is \(16/4=4=2^2\), exactly the factor in \(\mathcal G_B^2\).

If \(n=|X|\), there are \(4n\) SU(2) link variables and \(n\) SU(2) gauge variables. Hence
\[
dU=c_0^{4n}(1+O(nr^2))\,dw,
\qquad
 d\tau=c_0^n(1+O(nr^2))\,d\xi.
\]
Combining the four flat fields and two gauge signs gives
\[
\frac{4c_0^{4n}T_X}{2c_0^nO_X}
=2c_0^{3n}\frac{T_X}{O_X}=\mathcal G_X.
\]
There is no error in the powers of \(c_0\).

### Formula (5): no independent error term is missing

The displayed terms have the following origins:

1. \(|E|\le Vb^{-11/10}\) gives the first term.
2. The loop contribution gives \(V\mu^\theta t_0^2\).
3. Nonlinear quadratic/path terms and the nonlinear gauge change give \(bVr_1^3\). The cubic/quartic contribution \(Vbt_0^3\) is dominated by it because \(t_0\le Cr_1\).
4. On the lower-bound ball, the Gaussian exponent is of order
   \[
   \beta r^2/\Lambda^2\asymp bt_0^2/P^2=\mu^2/P^2,
   \]
   giving \(V\exp(-\mu^2/(CP^2))\).

The coordinate Jacobians contribute \(O(Vr_1^2)\), which is dominated by \(bVr_1^3\) because \(br_1\to\infty\). The gauge-Gaussian tail has exponent of order \(P^8\mu^2\), stronger than the displayed tail. The large-plaquette error is handled separately in (i), (iii) and (v), so it does not belong in (5), which concerns the sector without large plaquettes. Finally,
\[
bVr_1^3=C bP^4(P^6t_0)^3
=CP^{22}\mu^3b^{-1/2},
\]
as claimed.

### (v)

If \(n=|X|\), the Gaussian estimates give
\[
T_X\ge(\pi/(C\beta))^{6n},
\qquad
O_X\le(\pi\Lambda^4/(16\beta))^{3n/2}.
\]
Thus
\[
\frac{T_X}{O_X}
\ge\exp\left[-\frac{9n}{2}\log\beta+O(n\log\Lambda)\right].
\]
Since \(n\le36P^4\), the factor \(2c_0^{3n}\) and the fixed sector constant \(c'\) are absorbed into \(\exp(-CP^4\log b)\). For every fixed \(\lambda'>0\), \(\lambda'\mu^2\) eventually dominates \(P^4\log b\), so the large-plaquette terms are negligible. Parts (a)–(c) follow uniformly in \(N\), given the stated uniformity of the sector reduction.

## 5. The numbers 570, 676, 704 for \(\log b\): **CORRECT as necessary thresholds**

The word “only if” is essential. These are lower bounds on how large \(b\) must be, not sufficient thresholds for the proof.

Put \(x=\log b\), use the smallest allowed \(P=100(x^2+1)\), and define
\[
A(x)=162P^4x=1.62\times10^{10}x(x^2+1)^4,
\qquad \mu^2=e^{2(\log x)^2}.
\]
For \(s\in\{1,16,32\}\), the comparison \(A<\mu^2/s\) is equivalent to
\[
F_s(x):=2(\log x)^2-\log s-\log A(x)>0,
\]
where
\[
\log A(x)=\log(1.62\times10^{10})+\log x+4\log(x^2+1).
\]
The large equality roots are
\[
\begin{array}{c|c|c}
s&x_*&\text{printed approximation}\\ \hline
1&572.956753996&570\\
16&676.200778498&676\\
32&704.095689532&704
\end{array}
\]
Thus the printed numbers are reasonable coarse approximations; the strict inequalities begin just beyond the roots, not at the rounded integers themselves.

The direction of the \(\lambda'\)-bounds is correct for these **necessary** conditions. If \(\lambda'\le1/s\), then \(\lambda'\mu^2\le\mu^2/s\). Consequently \(A<\lambda'\mu^2\) is impossible unless \(A<\mu^2/s\), which requires \(x>x_*\). A smaller actual \(\lambda'\) can only increase the required \(b\). No lower bound on \(\lambda'\) is needed for this “must be above” statement; such a lower bound would be needed only to claim sufficiency, which the text does not claim. In particular \(676.2008/\log10=293.6703\), so the quoted necessary consequence \(b>10^{293}\) is valid.

For completeness, the crude main term with constant \(1\) is
\[
R(x)=P^{22}\mu^3b^{-1/2},
\qquad
\log R=22\log P+3(\log x)^2-x/2.
\]
Its large equality root is \(x=1115.574793648\), so “about \(1100\)” is also a reasonable necessary-threshold approximation.

## 6. Lemma 11: **CORRECT**

### Formula (6) and the two products

The site factors and factors \(2\) cancel. On \(D\), the even-\(k_1\) momenta are those used on \(B\), so
\[
2\log\mathcal G_B-\log\mathcal G_D-\log2
=-\frac12\sum_{p\in D}(-1)^{k_1}\log F(p).
\]
Also \(K\) is \(4\times4\), hence
\[
F=\frac{\det K}{w^2}=w^2\det(K/w).
\]
Since \(M(0)=1\) implies \(\lambda\le1\),
\[
K=d^*Md+vv^*\ge\lambda(d^*d+vv^*)=\lambda w.
\]

For \(M=1\), \(F=w^2\). With \(n=3\ell\) and
\(w=2\cosh\omega-2\cos p_1\), the root-of-unity factorization gives
\[
\prod_{k_1\ \mathrm{even}}w=2\cosh n\omega-2,
\qquad
\prod_{k_1\ \mathrm{odd}}w=2\cosh n\omega+2.
\]
Their contribution to (6) is therefore
\[
\log\frac{2\cosh n\omega+2}{2\cosh n\omega-2}
=2\log\coth(n\omega/2)
=2\log\frac{1+e^{-n\omega}}{1-e^{-n\omega}}.
\]
Furthermore \(\omega=|q|+O(|q|^3)\), so \(n\omega\to3|x|\), and \(n\omega\ge c|x|\). Because the summand is \(O(e^{-c|x|})\), dominated convergence gives the stated lattice sum.

### Value of \(\kappa_\infty\)

Write
\[
Q=m_2^2+9m_3^2+9m_4^2,
\qquad 3|x|=\pi\sqrt Q.
\]
Expanding the logarithm,
\[
2\log\frac{1+e^{-3|x|}}{1-e^{-3|x|}}
=4\sum_{\substack{j\ge1\\j\ \mathrm{odd}}}\frac{e^{-\pi j\sqrt Q}}j.
\]
Direct evaluation by integer shells, with \((m_3,m_4)\) not both even, gives
\[
4\sum_{Q\le54}e^{-\pi\sqrt Q}
=0.003362794460182\ldots.
\]
For example, the shell multiplicities at \(Q=9,10,13,18\) are \(4,8,8,12\), and their \(j=1\) contributions are respectively
\[
0.00129119228112,\quad
0.00155100470232,\quad
0.000385319577588,\quad
0.0000781056778851.
\]
Bounding the number of lattice points in radial annuli gives a \(j=1\), \(Q>54\) tail below \(5\times10^{-9}\); all \(j\ge3\) together are below \(10^{-11}\). Direct summation gives the more precise value
\[
\boxed{\kappa_\infty=0.0033627978213\ldots=0.0033628\ldots}.
\]

### The disc estimate for \(g\)

On \(|z|\le c\sqrt{w(p)}\), analyticity gives
\[
|d(p_1+z,q)|^2\le Cw(p)
\]
and
\[
|w(p_1+z,q)-w(p)|
\le C(|z|\sqrt w+|z|^2)\le Cc\,w(p).
\]
For sufficiently small fixed \(c\), the last quantity is at most \(w(p)/2\), proving the stated lower bound on the disc.

For small \(w\), \(M(0)=1\) and analyticity imply \(|M-1|=O(\sqrt w)\) on the disc. Thus
\[
K/w=I+d^*(M-1)d/w=I+O(\sqrt w),
\]
so \(\det(K/w)=1+O(\sqrt w)\) and \(|g|\le C\sqrt w\). For \(w\) bounded below, compactness and the real-axis bound \(\det(K/w)\ge\lambda^4\) allow one to shrink the disc so that the real part stays at least \(\lambda^4/2\). The principal logarithm is then analytic and bounded, while \(\sqrt w\) is bounded below, so again \(|g|\le C\sqrt w\).

### Ninth difference and convergence

Periodicity and \((-1)^{k_1-1}=-(-1)^{k_1}\) give
\[
\sum_{k_1}(-1)^{k_1}\Delta f=-2\sum_{k_1}(-1)^{k_1}f.
\]
Iterating nine times yields
\[
\sum_p(-1)^{k_1}g(p)
=-2^{-9}\sum_p(-1)^{k_1}\Delta^9g(p).
\]
When \(20h\le c\sqrt w\), Cauchy’s estimate on the analytic disc gives
\[
|\Delta^9g|\le C\sqrt w\,(h/\sqrt w)^9.
\]
In the complementary regime, \(|g|\le C\sqrt w\) and Lipschitz continuity of \(\sqrt w\) give \(|\Delta^9g|\le Ch\); since \(h/\sqrt w\) is bounded below there, the same displayed bound follows. Consequently
\[
\left|\sum_p(-1)^{k_1}g(p)\right|
\le Ch^9\sum_p w(p)^{-4}
\le\frac C\ell\sum_p|\ell p|^{-8}.
\]
The points \(\ell p\) lie in \((\pi/3)\mathbb Z^4\), the twist excludes \(0\), and
\(\sum_{y\in(\pi/3)\mathbb Z^4,\ |y|\ge\pi}|y|^{-8}<\infty\) in four dimensions. The general-\(M\) correction is therefore uniformly \(O(1/\ell)\).

## 7. Section 8: **CORRECT**

Proposition 10(c) gives \(P_0(h)\ge e^{-CP^4\log b}\) for \(h=h_B,h_D\). Therefore the Proposition 8 error satisfies
\[
\frac{CP^4b^{216}e^{-b}}{P_0(h)}
\le CP^4b^{216}\exp(-b+CP^4\log b)\to0
\]
uniformly in \(N\). The sector ratios and Lemma 11 at coarse short side \(P\) then give
\[
k=\kappa_\infty+o(1),\qquad r\to0
\]
uniformly in \(N\). Lemma 5’s hypothesis holds eventually because
\(2e^{-k}\to1.9932857>1\). For either sign \(\tau=(-1)^e\), its bound has the same limit:
\[
\kappa^{(e)}
\le-\log(2e^{-\kappa_\infty}-1)+o(1).
\]
Using \(\kappa_\infty=0.0033627978213\ldots\),
\[
2e^{-\kappa_\infty}-1=0.9932857001\ldots,
\]
and
\[
-\log(2e^{-\kappa_\infty}-1)=0.00673694222\ldots.
\]
The margin to \(.007\) is \(0.00026305778\ldots\), so the uniform \(o(1)\) terms can be made small enough for all large admissible \(b\), both \(e\), and all \(N\). Thus \(\kappa^{(e)}\le.007<1/19\).

Proposition 3 then gives
\[
(\lambda_2^{(e)}/\lambda_1^{(e)})^{3\ell}
\le\frac{12}{5}(.007)=.0168.
\]
Hence on every \(L_2\ge6\ell\),
\[
\log\frac{\lambda_1^{(e)}}{\lambda_2^{(e)}}
\ge\frac{-\log(.0168)}{3\ell}
=\frac{1.36212546419\ldots}{\ell}
>\frac{1.3}{\ell}.
\]
The numerical conclusion of Section 8 is correct. This checks the lattice argument only; it is not a verification of a continuum-limit claim.
