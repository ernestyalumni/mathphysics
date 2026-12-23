# YM-GLUE6or. Independent paper review of antipodal separator odds

**Verdict: ACCEPT** GLUE6o §§1–5 at `9ed3014dc`, as a finite Wilson comparison-cost obstruction. Independent same-model-family paper review. The strict lower bound on the GLUE6j odds is correct for the specified pins and masks. No calculation using sampled configurations or hardware was needed.

## 1. Reachability and integration

Use the regular, nonwrapping cell geometry of GLUE6l. In the band of cell time 1 put the four cells \(t-u,t-v,t-x-u,t-x-v\) before the start \(t\). Its first four free neighbor choices can indeed be \(-x,-u,-v,0\), all at maximum cell distance one from \(t\). At the fourth child the parent, the preceding three siblings, and those four band pins constitute exactly the eight pins in GLUE6o (2). All are in \(B(0)\). The child \(C=0\) and its neighbor \(Y=t-x\) are free, leaving 72 free neighbors at that row. The separate GLUE6l last-child construction gives the singleton. The test support can be sufficiently distant on a fitting torus.

The source link \(D=U_t(b)\), \(b=(1,0,0,0)\), lies in \(C\). The marked hidden links are at \(h=(2,-1,0,0)\) in \(Y\), strictly inside the site box with coordinates from \(-2\) through 3. The marked separator links \(V,W_u,W_v\) are at time 3 and \(J_u,J_v\) are at spatial \(x=-2\), so they are on the outer layer and not in any of the eight holes. The four negative pins are distinct links in the specified holes.

I checked the six plaquette incidences at each of \(D,X,T,R_k\) for \(k=u,v\). The retained and eliminated terms are as follows.

- The two negative transverse squares of \(D\) cancel using anchors \(b-k,b-k+t\) in pinned cells. Its negative \(x\) square is the shared \(D\cdot X\) term using pins at \(h-t\). The three positive spatial squares remain.
- The negative transverse squares of \(X\) cancel using \(h-k,h-k+x\). The negative time square is the same \(D\cdot X\). The positive time square uses the pin at \(h+x\) and yields \(V\cdot(T^{-1}X)\).
- The negative \(x,u,v\) squares of \(T\) are all aligned and give \(3\operatorname{Re}T\). The negative transverse squares read the two transverse links of the staple and its time link, rather than the negative spatial links prescribed at the same anchors. Its positive \(x\) square was just counted; the other two integrate through \(W_k\).
- For each \(R_k\), the positive time and negative \(x\) terms integrate through \(W_k,J_k\). The negative time and other negative transverse terms have signs \(+,-\) and cancel. The positive \(x\) and other positive transverse squares remain.

The four integrations over \(W_k,J_k\) are in distinct marked plaquettes. Every additional incident plaquette has all anchors at time at least 3 or at spatial \(x\le-2\), respectively. Even with the other 72 neighbors free, it has no source or hidden link and is omitted by the same GLUE6j local action. The analogous extra incidences at \(V\) are omitted too. This check is necessary for enlarging the free mask beyond GLUE6l.

The three surviving positive spatial squares of the hidden triple have scalar part invariant under simultaneous left multiplication of the three outgoing links at \(h\). Changing \(R_k=X R'_k\) preserves conditional Haar and removes \(X\) from these squares. Together with the incidence count this gives precisely (3), with no additional marked-link dependence in \(F\) except the three positive spatial squares of \(D\). Integrating \(V,T,X\) leaves a constant times \(F\). Under the resulting law the field for \(D\) given all other retained variables has length at most \(3\beta\). Monotonicity of \(A\) gives \(|ED|\le d\).

## 2. Harmonic estimates

I independently checked the strict margins used in (4). Writing \(z=\beta^2/4\), the GLUE6l numerator truncated through order 3 at \(z=1.427\) exceeds .784. The denominator through order 4 at \(z=1.428\), plus the geometric tail starting at order 5 with ratio at most \(1.428/42\), is less than 1.906. Consequently
\[
 a>\frac{1.1949(.784)}{1.906}>.49.
\]
The normalized series weights satisfy \(d/r=E[(4+2j)^{-1}]\), \(2Ej=rd\) at \(r=3\beta\). Jensen gives \(d(4+rd)\ge r\); at \(d=1/\sqrt2\) the left side is strictly smaller than \(r>7\). The variance identity \(1-d^2-3d/r=A'(r)>0\) excludes \(d\ge .82\) since \(r<7.2\). As \(d^2(1-d^2)\) decreases on this interval,
\[
 c^2 B\ge a^4d^2(1-d^2)>(.49)^4(.82)^2(1-.82^2)>1/80,
 \qquad B>1-.82^2>.57^2 .
\]

Integrating \(V\) first gives independent conditional tilts for \(X,T\); the subsequent conditional law for \(V\) is a tilt about \(T^{-1}X\). The centered tilt is inversion invariant and central, so the convolution law is translated by \(D\) with three central factors. Axial Haar sine orthogonality, the Bessel series difference \(I_j-I_{j+2}=2(j+1)I_{j+1}/r\), and averaging over the independent axial direction prove (5). The normalized coefficients multiply under convolution, regardless of order of the central factors.

In the tail accounting, \(.82\beta<1.96\) implies \(\rho_2(\beta)<.18\). The lower bound on \(d\) gives \(\rho_2(3\beta)<.61\), hence \(\kappa<.019764<.020\). For all \(j\ge3\) the coefficient bound in the source follows by termwise comparing the Bessel series for consecutive orders, starting from \(\rho_2(\beta)<.18\). Without even skipping alternating degrees, explicit upper bounds for the three tails in (6) are
\[
\begin{split}
 \|l-4cs\|_2^2
 &\le \frac{(.011664)^2}{1-(.1125)^2}<(.013)^2,\\
 \|g-1\|_2^2
 &<(.060)^2 + \frac{(.0013122)^2}{1-(.108)^2}
 <(.061)^2,\\
 \|g-1\|_\infty
 &<.18+\frac{.006561}{1-.1296}<.20.
\end{split}
\]
These also suffice for the absolute convergence used in the normalization.

## 3. Opposite reference inputs and the signed covariance

The change from Haar \(V\) to the equal reference pair \(\pm w\) keeps the full Wilson source weight and precisely the same conditional source channel. Its new normalized law of \((D,\sigma)\) is (7). The actual sign marginal need not be fair. Under this law the GLUE6j arbitrary-prior estimate gives \(|\operatorname{Cov}_w(s,\sigma)|\le R\sqrt{\operatorname{Var}_w(s)}\), because \(\operatorname{Var}_w(\sigma)\le1\). It applies to the whole separator random variable, of which the sign is a measurable function.

Normalization and Jensen give \(\int M=1\), \(\|M-1\|_2<.061\), and \(\|M-1\|_\infty<.20\). Thus \(\int M^3<1.02\). Since \(U_2(s)=4s^2-1\), the second moment along \(D\) under density \(g(D\cdot w)\) is \((1+3\kappa)/4\), and in each of its three orthogonal directions it is \((1-\kappa)/4\). Taking the fixed trial center \(m\cdot w\) bounds \(\int M\operatorname{Var}_w(s)\le(1+3\kappa)B/4\). Cauchy with factors \(M^{3/2}\) and \(M^{1/2}\sqrt{\operatorname{Var}_w(s)}\) yields (8) since \(1.02\,(1.06)/4<(.521)^2\).

For (9) the marginal expectations are \(E_w s=E_\pi sg/M\), \(E_w\sigma=E_\pi l/M\), and \(E_w s\sigma=E_\pi sl/M\). Multiplying the covariance by \(M^2\) gives exactly the independent-copy representation in the source. For its linear odd part the explicitly contracted polynomial is
\[
 4c\big(E_{g(s')}s^2-E_{g(s')}ss'\big)
 =c[(1-\kappa)+4\kappa p^2-(1+3\kappa)p]
 =c(1-p)[1-\kappa(4p+1)].
\]
The axial odd residual has no degree-one projection. Rotational invariance therefore makes its Haar inner product with \(s-s'\) zero for *any* two axes \(D,D'\). With \(g(s')-1\) inserted its absolute contribution is bounded by \(2(.013)(.061)\) using Cauchy on the common Haar variable, with no independence of \(s,s'\) needed. Now \(E(1-p)=B\) and the bracket is at least \(1-5\kappa>.90\). Consequently
\[
 .521 R>\mathcal I/\sqrt B
 >.111(.90)-2(.013)(.061)/.57>.097,
 \qquad 30(.097)^2>(.521)^2.
\]
In particular \(q/(1+q)>1/30\) and \(q>1/29\). Continuous strictly positive finite-dimensional kernels give the stated open pin neighborhood. The witness is normalized at every pin assignment; the proof never substitutes a chosen source prior for the actual source weight in GLUE6j.

## 4. Mask-budget consequence

For the dense row there are no old pins outside \(B(C)\). Hence for each child all the outside-parent-box neighbors are available, and each edge between two free siblings contributes exactly once to the sum of child sizes. The equality with \(H(N)\) in GLUE6n follows. The full count \(5240\) and deletion bound \(79\) per removed vertex give \(H(N)\ge4608=64\cdot72\). A budget forced to dominate the pointwise odds has \(72b_M>72/29\) for unit weights and \(H(N)b_M/72>64/29\) for neighbor-count weights. The strict row criterion fails in each case. For the singleton only the conservative \(H(N)=45\) criterion is excluded by this bound. The actual number of child neighbors can be smaller because its history may contain far pins. The unit-weight singleton threshold is not excluded by the lower bound alone.

The distinction between an arbitrary separator prior and the stationary Wilson prior is essential. GLUE6n's actual budget is a disseminated moment or joint path-product estimate. The open pin neighborhood gives neither its required probability nor a moment lower bound sufficient to fail that estimate. The witnessed dense row can occur near the start of the band, so a specified scheme exempting a bounded initial segment might avoid it. The comparison is at fixed coupling and fixed cell width, with the indicated reveal order. No conclusion about all orders, the moment hypothesis, the native gap, or the running continuum family follows.

Reviewed source dependencies were GLUE6j (49c0cffc9), GLUE6l (be7fc7425) and GLUE6n (3d4feb5d4). All checks above were analytic. No hardware run or new numerical evidence.
