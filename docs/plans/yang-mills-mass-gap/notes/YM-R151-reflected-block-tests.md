# YM-R151 | Reflected Wilson blocks and a comparison at fixed times

## Result

Assume the frequent finite Wilson bound of YM-R149. A single error estimate applies to the full law on a time interval, including its spatial and temporal links. It permits marks of growing height and requires no ground vector in the tests. A centered comparison at **two** fixed delays on a dense complex span would give a simple vacuum and a spectral bound in a specified target chamber. A difference comparison at **three** delays gives the bound off the fixed space. Neither comparison is supplied for physical words here.

## Labels

**conjectured** for the paper argument. **source-claims** for the descriptions of the November source interfaces. The only formal input cited here is the conditional finite partition estimate in the earlier packets. These readings do not verify the continuum construction.

## Evidence

### 1. Geometry and a bound on the full path

Use one regulator from the seed set of YM-R149, so \(512\le m=LM\le n\), \(L\) a fixed positive integer, \(\beta\ge0\) and \(50Z(m,2m)^2\le53 Z(2m,2m)\). The first argument of \(Z\) is time and the second the common spatial side. All boxes use the same coupling. The identification of their closed integrals and the integral-operator traces is the paper argument of YM-R149 §1. On the target cube of side \(2n\) write \(W,\Omega\) for the transfer normalized by its norm and its unit positive leading vector. The derivation in YM-R149 §§1–2 gives, with \(q=99/100\),
\[
 \sum_{i\ne o}\lambda_i^n\le\delta=(425/6796)q^{n/m},\qquad
 0\le W|_{\Omega^\perp}\le q^{1/m} I,\qquad
 Z'=\operatorname{Tr}W^{2n}\in[1,1+\delta^2].                         \tag{1}
\]
Only these inequalities and the kernel representation are used below.

Write \(w(x,y,u)\) for the strictly positive integrand of \(W(x,y)\) before averaging the time links \(u\). Both spatial half weights are included and the factor \(1/\|T\|\) occurs once per step. Take product Haar throughout. Time reversal acts by \(x\leftrightarrow y,\ u\mapsto u^{-1}\) at every edge. The mixed plaquette becomes a cyclic permutation of the inverse of the original plaquette, preserving the real trace price. Thus the reversal preserves the weights and measures. The stationary chain with initial law \(\Omega(x)^2\,dx\) and transition
\[
  w(x,y,u)\frac{\Omega(y)}{\Omega(x)}\,dy\,du
\]
is normalized and reversible with this reversal. Denote its expectations by \(\mathbf E_*\) and the periodic ones by \(\mathbf E_{\rm per}\).

On a consecutive interval of \(h\) steps, \(0\le h\le n\), let \(P_h,P_h^*\) be the two path laws, including both endpoints. In the integral of the product of its \(h\) weights the remaining factors are, respectively, \(W^{2n-h}(y,x)/Z'\) and \(\Omega(y)\Omega(x)\) with endpoints \(x,y\). In the convention of the integral of the absolute density difference one has
\[
 \|P_h-P_h^*\|_1
 \le \frac{\delta^{\,2-h/n}+\delta^2}{Z'}=:\tau_h.                   \tag{2}
\]
Indeed \(R=W^{2n-h}-|\Omega\rangle\langle\Omega|\) is a positive semidefinite operator, with trace bounded by \(\delta^{\,2-h/n}\) by (1). It has continuous kernel. The pointwise inequality \(|R(y,x)|\le\sqrt{R(y,y)R(x,x)}\) follows by testing positivity on shrinking neighborhoods, using full support. The integral of the diagonal equals the trace by splitting the power into two nonempty Hilbert–Schmidt factors and subtracting the leading projection. After integrating the interior of the path, with \(a(x)=\sqrt{R(x,x)}\), the absolute remainder costs at most
\(\langle a,W^h a\rangle\le\|a\|_2^2=\operatorname{Tr} R\).
For \(h=0\) take the single diagonal integral. The normalization costs \((Z'-1)/Z'\), proving (2). This is a comparison of the periodic law and the stationary chain. It does not compare the endpoints to a product law.

### 2. The two finite estimates

Let \(F\) be a bounded complex Borel function of the entire forward block of \(a\) steps. Make the left block by looking backward from time zero with reversed links, and conjugate its value. The right block starts at step \(D\ge0\) and looks forward. Write \(C_F(D)\) for the real part of this periodic pair and set
\[
 G_F(D)=C_F(D)-|\mathbf E_{\rm per}F|^2,\qquad
 J_F(D)=C_F(D)-C_F(D+k)
\]
for an integer increment \(k>0\). Each mark uses its own block only. An endpoint can be shared when \(D=0\). Take \(h=2a+D+k\) for the centered comparison and \(h=2a+D+2k\) for the difference comparison. Require \(h\le n\). In either case all readings use the same function, coupling and box.

First suppose \(|F|\le A\). Put \(g(x)=\mathbf E_*[F\mid X_0=x]\), \(v=g\Omega\). In the stationary chain the pair is \(\langle v,W^D v\rangle\) by conditional independence and reversal, also at \(D=0\). Its mean is \(\langle\Omega,v\rangle\). Thus \(G_F^*(D)\) is the quadratic form of \(W^D\) on the nonleading part of \(v\), and \(J_F^*(D)\) is that of \(W^D(I-W^k)\) on \(v\). Write \(H_F\) for either of these statistics with the indicated periodic or stationary superscript. By (1),
\[
 0\le H_F^*(D+k)\le q^{k/m}H_F^*(D).
\]
By (2) the error in each pair is at most \(A^2\tau_h\) and in a mean at most \(A\tau_h\). Hence the error in the centered quantity is at most \(3A^2\tau_h\), and in the difference at most \(2A^2\tau_h\).

More generally let \(F\) be square integrable on the periodic block and use a bounded substitute \(U\) on that same block with \(|U|\le A\). Define
\[
 e=\|F-U\|_{2,\rm per}(\|F\|_{2,\rm per}+\|U\|_{2,\rm per}),\qquad
 B=2e+3A^2\tau_h.
\]
In the periodic law all single-block marginals, including reversed ones, agree. Cauchy–Schwarz bounds each pair change by \(e\) and the change of squared mean by \(e\). Thus, with \(H_F\) now periodic,
\[
 H_F(D+k)\le q^{k/m} H_F(D)+(1+q^{k/m})B.                            \tag{3}
\]
The only stationary comparisons are for \(U\). No tail change of measure is invoked for the unbounded mark. No lower bound on a periodic centered reading is assumed.

### 3. A target comparison with room for error

Let \(\mathscr H\) have a nonnegative self-adjoint generator \(A_0\), a unit vacuum \(\omega\) satisfying \(A_0\omega=0\), and a dense complex linear test subspace \(\mathcal D\). For \(v\in\mathcal D\) write \(C_v(s)=\langle v,e^{-sA_0}v\rangle\), and choose one of
\[
 H_v(s)=C_v(s)-|\langle\omega,v\rangle|^2,\qquad
 H_v(s)=C_v(s)-C_v(s+t).
\]
Use the corresponding statistic in (3). Fix target delays \(d\ge0,\ t>0\), using the same \(t\) for the increment and the comparison step to share the middle reading. For a different fixed positive increment the two differences would still use the same positive filter. That variant generally takes four readings. Suppose \(a_0,b_0\ge0\) satisfy \(0<c=a_0 q^{t/L}+b_0<1\).

For **each** \(v\) and **every** \(\epsilon>0\), suppose there is a seed regulator with the geometry above, \(D/M\) within \(\epsilon\) of \(d\), \(k/M\) within \(\epsilon\) of \(t\), and one block test satisfying
\[
 B\le\epsilon,\qquad H_F(D)\le a_0 H_v(d)+\epsilon,\qquad
 H_v(d+t)\le H_F(D+k)+b_0 H_v(d)+\epsilon.                            \tag{4}
\]
Then \(H_v(d+t)\le c H_v(d)\) for all tests, by substitution in (3) and passage to zero error. This also covers a zero denominator. The regulator can depend on the test and the accuracy. Only the two readings within a comparison must be simultaneous, including the common middle time in the three-time form. The names of time units in (4) must be justified by the application. Approximation of numerical delays alone does not match the words. If \(d=0\), (4) requires comparisons with the actual target at zero, including any contact term. One sufficient choice is to set \(D=0\) and verify those comparisons there. Inferring them solely from \(D/M\to0\) would be invalid. For \(d>0\) this particular issue disappears.

The conclusion for the centered statistic is
\[
 \ker A_0=\mathbb C\omega,\qquad
 \operatorname{spec} A_0\subset\{0\}\cup[-\log(c)/t,\infty).
\]
For the difference statistic the same spectral inclusion holds with no simplicity claim. Indeed write \(Y=e^{-tA_0}\). Apply the quadratic form bound to the dense tests after the bounded filter \(e^{-dA_0/2}(I-|\omega\rangle\langle\omega|)\) or \(e^{-dA_0/2}(I-Y)^{1/2}\), respectively. Their images are dense in the corresponding orthogonal complements, since the closures of the ranges of self-adjoint operators are the complements of their kernels. Thus \(Y\le c I\) there. This generalizes the YM-R105 arguments on paper. Its centered formal comparison with the full fixed projection at zero initial delay does not give the single-vacuum conclusion here with a general initial delay. Scalar tests on generators without all complex linear combinations need not suffice.

For exact limits take \(a_0=1,b_0=0\), which gives the original rate \(\log(100/99)/L\). Even \(a_0=2,b_0=1/4,t=100L\) suffice, since \(q^{100}<e^{-1}<3/8\) by \(1+1+1/2+1/6=8/3<e\). At this tolerance the rate is smaller. A fixed absolute error on every unit test does not generally imply (4), especially for the difference form on near-zero energies.

### 4. Sufficient height and tail hypotheses

If \(m=LM\to\infty,\ n/m\to\infty\) and the required readings and fits hold eventually while the seed holds frequently, any of the following supplies arbitrarily small \(B\) on the same regulators.

* Take \(U=F\) if \(A^2\delta^{2-h/n}\to0\). For \(h=O(M)\) it suffices that \(\log^+ A=o(n/m)\), since \(2-h/n\to2\). With \(2n=PM\) this covers \(A\le C M^p\) at fixed \(p\ge0\) provided \(\log M=o(P)\). This growth condition is an example only. In particular it is not the order of limits of the November return, which refines the mesh at fixed physical period before increasing that period.
* As before take \(U=F\) when the stated product tends to zero, even if the unscaled second moment grows. For example if \(h\le n\) and \(A\le q^{-n/(3m)}\), then \(A^2\delta^{2-h/n}\le (425/6796)q^{n/(3m)}\).
* Alternatively, assume eventual uniform integrability of the periodic squares, separately for each fixed block family. This first bounds the norms eventually. Choose the truncation height large at fixed accuracy so that the periodic residual of the radial clip is small, then choose the regulator. Both choices concern the full block law. A bound on its second moment alone is not the uniform integrability hypothesis.

* A growing substitute is also allowed. It suffices that \(A^2\delta^{2-h/n}\to0\) and \(\|F-U\|_{2,\rm per}(\|F\|_{2,\rm per}+A)\to0\). This follows from the definition of \(B\) and \(\tau_h\le2\delta^{2-h/n}\). It allows some diverging second moments. If a family depends on a requested tolerance, first fix that family and tolerance. For each required witness both the accuracy and the chosen family's eventual estimates must hold at the same regulator.

The same logic works after restricting to a common subfamily carrying the inputs. It is insufficient to have a separate frequent set for each of the inequalities within a single comparison.

### 5. Conditional consequence for one mixture

Suppose the centered test holds on a dense span in an unselected chamber. For each word \(w\) under comparison explicitly require the same chamber and vector \(v_w\) in the two identities
\[
 m(w)=\langle\omega,v_w\rangle,\qquad C_w(s)=\langle v_w,e^{-sA_0}v_w\rangle .
\]
If a character mixture has a probability law of full support, continuous means \(m_i(w)\) with average \(m(w)\), and fixed-delay pair barycenters \(C_w(s)=\int C_{w,i}(s)\,d\mu(i)\) with \(C_{w,i}(s)\ge |m_i(w)|^2\), then
\[
 0\le\int|m_i(w)-m(w)|^2\,d\mu(i)\le C_w(s)-|m(w)|^2\longrightarrow0 .
\]
The limit uses the centered conclusion on the whole chamber. Thus every such mean agrees at every character. In the special case of the character space of a unital complex algebra of operators on the unselected fixed space, that space is now a line. Its unital algebra consists of scalars, so any bijective parametrization of its characters has a single point. This says nothing about unrelated returns.

The compatibility just imposed matters. On a one-dimensional target with \(A_0=0\) and \(v_w=\omega\), the pair is one. Two equally likely labels with means \(+1,-1\) and pairs one have that same pair barycenter but mean zero. The variance fails to vanish if this unrelated zero is used for \(m(w)\). Also, simplicity of the leading eigenvalue at each finite regulator by itself does not imply simplicity on an arbitrarily given target. A second fixed unit vector orthogonal to \(\omega\) would contradict the centered conclusion for \(c<1\). A genuine nontrivial mixture retaining distinct means must violate one of the hypotheses of the comparison.

Under only the difference conclusion, suppose each character has a corresponding dense family of test vectors and at each multiple of \(t\) the pair barycenter and continuity in the character hold. The same band then passes to every character as in YM-R106. For clarity, the differences \(D_j(i)=C_{w,i}(jt)-C_{w,i}((j+1)t)\) are nonnegative and log convex. Their averages are bounded by \(c^j\int D_0\,d\mu\). Positive spectral mass in the open band at some vector would force a ratio \(D_{j+1}>cD_j\) at some \(j\), by the spectral integral. This persists with positive margins on an open set, where log convexity gives a larger exponential lower rate for all subsequent differences. That contradicts the average bound. Testing a total family excludes the band on the whole space. At this last step a total family of individual words suffices. The use of a dense complex subspace above concerns the earlier quadratic form comparison.

The source interfaces inspected are the November pin c1bb5a5566b2bad9d593980d470439f815895317, under lean/YM. Phase/Mixture.lean lines 25–58 define the fixed subspace and compression algebra, lines 65–93 the resolution, its support, bijection and word evaluations, and lines 113–122 the barycenter. OS/Dynamics.lean lines 57–61 and Euclid/Words.lean lines 80–82 and 119 give the plant translation and separated reflected grammar. EveryPhase/Extension.lean lines 60–72 include the word barycenters. These are interface readings. They do not check the premises of (4). For the same finite Wilson conventions see the normalization derivation in YM-R149 §1.

## Not done / not checked

GAP: no frequent physical seed or calibrated delay and word comparison for an actual dense family. In particular a renormalized continuum observable need not have the spatial or temporal support, growth or control of approximation used here. No assertion about the rate of any given source schedule, nontriviality of the target, equivalence of limits, or a physical mass gap.

## Resume here

At a fixed source pin determine the exact order of limits and growth of the reflected word heights relative to the exterior trace. If height control fails, seek a bounded substitute using the periodic residual in (3). Do not replace a test on the dense span by checks on a fixed finite list.
