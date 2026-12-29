# YM-SEED71qvza. A separated fourth moment sets the scale on a full radius interval

## Result

Take the SU(2) source, mixed table and order of SEED71qvy §1. A smooth annulus gives a unique calibration on **every** sufficiently far ultraviolet interval \([e^{-2a},e^{-a}]\), with an explicit target depending on a. Fix a before the ordered returns. The derivative estimate needs only the separated two-point asymptotic. Both delayed observables in SEED71qvy can then be reserved for testing. The actual radius, onset of the estimate and thermal comparison remain unknown.

This construction addresses a transfer issue with the second-moment convention in entry 215 of the local mathematics archive. On the four-dimensional trace the analogous moment ratio with a short-distance exclusion is asymptotic to a constant times the **square of the exclusion radius**. The leading term contains no infrared scale.

## Labels

**Conjectured** pending independent review. **Source-claims** for November inputs and for theorem descriptions in the local archive. An author-side reader checked the moment and slope argument and suggested the spectral interpretation. No lattice run, code validation or formal replay.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 880eedd93:"$N/YM-SEED71qvy-native-scale.md" | grep -nE '^#|PhaseBound'
git show 880eedd93:"$N/YM-SEED71qvw-reciprocal-tensors.md" | grep -n '^#'
git show 880eedd93:"$N/YM-R102-trace-infrared-moment.md" | grep -n '^#'
~~~

### 1. Interfaces of the spin results

At local openai/math pin 0364b3e06d1c3b91010358658966a9ae79491f15 the following statements concern different mathematical objects.

* Entry 215, O(3). In the October 4 paper *The canonical massive continuum limit of the two-dimensional O(3) model*, build/sections/introduction.tex lines 7–21 and 27–87 define site spins on the periodic square lattice, take its thermodynamic limit, and use the susceptibility and the second spatial moment divided by four times that susceptibility to fix the field and length units. The paper states convergence through all large real couplings for this model.
* Entry 215, O(4). In the October 5 paper *Exact mass asymptotics for the two-dimensional O(4) lattice model*, build/sections/01-introduction.tex lines 13–58 specify nearest-neighbor site spins on the three-sphere with a scalar dot-product interaction. The stated gap uses the full transfer on the periodic thermodynamic state in two dimensions. In original time steps the claimed leading equivalent is \(32e^{\pi/4-1/2}\sqrt\beta\,e^{-\pi\beta}\).
* The stated formal scope in lean/docs/215.md is exponential decay of spin correlations on **finite free** subgraphs of the square lattice for \(n\ge3\), uniformly in nonnegative bond strengths bounded by a given positive \(\beta\). See lean/ComparatorChallenges/ClassicalON.lean and the solution theorem in lean/OAI/Probability/ClassicalON/Main.lean named by its manifest.

The native Wilson variables live on links and interact through plaquettes. Identifying the three-sphere with SU(2) accounts for the one-coordinate measure only. A transfer gap would also need the appropriate comparison with a trace. For example take a positive matrix with top eigenvalue one and \(\lfloor e^{m\gamma}\rfloor\) further eigenvalues \(e^{-\gamma}\), at fixed \(\gamma>0\). Its gap is fixed but \(2\log\operatorname{Tr}T^m-\log\operatorname{Tr}T^{2m}\to2\log 2\). This illustrates the multiplicity issue only. The family has no prescribed Wilson geometry.

### 2. The ultraviolet price of low moments

Use coordinates in one fixed source unit. Put \(C(x)=\operatorname{Re} T_0(0,x)\) for the native **uncentered** Ward trace paired with its reflected adjoint as in SEED71qvy. By its (1), with \(A=9/\pi^4\),
\[
   \lim_{t\downarrow0}\sup_{\omega\in S^3}
    |t^8\log^2(1/t)\,C(t\omega)-A|=0 .                               \tag{1}
\]
This uses the phase estimate on separated shapes and needs no purity assertion at a fixed positive distance.

For fixed \(0<r_0<\infty\), write \(I_j(\epsilon)=
 \int_{\epsilon<|x|<r_0}|x|^j C(x)\,d^4x\). For \(j=0,2\),
\[
 I_j(\epsilon)\sim\frac{2\pi^2 A}{4-j}
       \frac{\epsilon^{j-4}}{\log^2(1/\epsilon)},\qquad
 \frac{I_2(\epsilon)}{8I_0(\epsilon)}\sim\frac{\epsilon^2}{4}.          \tag{2}
\]
Use (1) on a fixed small ball with arbitrary relative tolerance and integrate radially. Differentiating the displayed equivalent in the lower endpoint gives the negative leading integrand to relative error tending to zero. The rest contributes a bounded term. This is an exclusion in the continuum after the limits. It establishes no lattice estimate with \(\epsilon\) equated to a mesh step. Subtracting a fixed constant from C preserves (1)–(2).

Entry 282, *Scale and conformal symmetry in four-dimensional operational quantum field theory*, build/sections/02-foundations.tex lines 69–83 and 164–172, uses finite scaling support and exact dilation covariance of vacuum distributions. If those homogeneous laws held for a finite decomposition of this **separated Euclidean** pair, its value at a fixed nonzero shape scaled by r would be a finite sum of real powers of r. Combine equal powers. The leading nonzero power times \(r^8\log^2(1/r)\) cannot tend to positive finite A at unit distance. This excludes that identification of the two-point laws and makes no claim about the theorem on its own hypotheses.

### 3. A smooth annulus

Take a smooth nonincreasing \(\chi\) on the nonnegative line, one up through 1 and zero from 2 on. For \(0<r<1/2\) define
\[
 \begin{split}
 W(r)&=\int |x|^4\chi(|x|/r)\,C(x)\,d^4x,\\
 G(r)&=\int |x|^4[\chi(|x|/r)-\chi(|x|/r^2)]\,C(x)\,d^4x .
 \end{split}
\]
The inner radius in physical dimensions is the outer radius squared divided by the chosen source unit. W is an improper integral of the separated function, used only to calculate the asymptotics. No extension through coincident points is needed for G.

Let \(L=\log(1/r)\), \(C_*=\pi^2 A=9/\pi^2\) and use a dot for the derivative with respect to \(\log r\). Then
\[
        L G(r)\to C_*,\qquad
        L^2\dot G(r)\to C_*,\qquad
        \frac{\dot G(r)}{G(r)^2}\to C_*^{-1}.                        \tag{3}
\]
The radial integral for W up to r uses \(\int_0^r dt/(t\log^2(1/t))=1/L\).
The shell from r to \(2r\) adds \(O(L^{-2})\). Thus \(W(r)\sim 2 C_*/L\). Its derivative uses only this last shell. Differentiation on compact positive radius intervals acts on the cutoff and gives
\[
 \dot W(r)=\int_1^2 -\chi'(u)
      \int_{S^3}(ru)^8 C(ru\omega)\,d\omega\,du
           \sim 2 C_*/L^2 .
\]
The sphere area is \(2\pi^2\) and the integral of \(-\chi'\) is one. Now use \(G(r)=W(r)-W(r^2)\) and \(\dot G(r)=\dot W(r)-2\dot W(r^2)\). This avoids differentiating an asymptotic remainder. Integrating the last ratio of (3) on a bounded log interval shows for fixed \(c>0\) that
\[
             \frac1{G(r)}-\frac1{G(cr)}
                    \to \frac{\log c}{C_*}.                      \tag{4}
\]
An arbitrary constant subtraction in C changes G and its dot derivative by \(O(r^8)\). Equation (4) gives no rate of change of the bare coupling.

### 4. Unique roots on the issued family

For a positive integer a set
\[
   \mathcal J_a=[e^{-2a},e^{-a}],\qquad
             g_a=\frac{3C_*}{4a}.
\]
For all sufficiently large a the endpoint values of G are strictly on either side of \(g_a\) by (3), and throughout \(\mathcal J_a\),
\(\dot G\ge C_*/(8a^2)\).
Thus there is exactly one root \(\rho_a\) of \(G=g_a\) there. Also
\[
    \log(1/\rho_a)/a\to4/3,\qquad
       \rho_{a+1}/\rho_a\to e^{-4/3}.
\]
For the second claim integrate \(\dot G/G^2\) between the two roots in log radius. The reciprocal target difference is exactly \(4/(3C_*)\), and the integrand converges uniformly there to \(1/C_*\) by (3).

**Freeze a first.** With mesh denominator J and finite period P as in SEED71qvy §1, put
\[
  G_{N,p}(r)=J^{-4}\sum_{x}
     |x/J|^4[\chi(|x/J|/r)-\chi(|x/J|/r^2)]\,
                    \operatorname{Re} T_{N,p}(0,x).
\]
Use centered-box integer coordinates. Restrict to offsets with \(e^{-4a}\le|x/J|\le 2e^{-a}\). The reading is the same lifted native trace pair on the periodic Wilson field, at integer offset x, with the adjoint at the origin. Use the actual stencil conventions of SEED71qvy §1. Take the left mark with time reflection and adjoint in its local coordinates. Eventually these supports and their finite stencils fit.

The weights and their log-radius derivatives are continuous on a common separated compact support and vary uniformly continuously with position and radius. They have bounded absolute Riemann sums there. At each sufficiently large returned period the inner compact convergence and ordinary Riemann sums give uniform convergence of both readings to their finite-period integrals. Then outer compact convergence gives G and \(\dot G\) uniformly. Consequently for eventual periods and then eventual mesh indices, the endpoint bracket holds and \(\dot G_{N,p}\ge C_*/(16a^2)\) on the full interval. There is exactly one finite root \(\rho_{a,N,p}\) there and
\[
 \left|\log\frac{\rho_{a,N,p}}{\rho_a}\right|
 \le\frac{8a^2}{C_*}\,
       \sup_{r\in\mathcal J_a}|G_{N,p}(r)-G(r)| .                   \tag{5}
\]
An approximate finite root in the same interval with absolute value residual b costs at most a further \(16a^2 b/C_*\) in log radius. No derivative of the lattice field is required.

In SEED71qvy (9) substitute this finite root and use \(\rho_a\) in (10). The original \(F_0\) is positive on the sufficiently small bracket by its (3) and \(A_0>0\). The four-point error bound and uniform convergence used there need only a fixed compact bracket away from zero. Thus both delayed readings are held out of the calibration. The fixed-multiple equivalence of SEED71qvy §5 uses only the two positive finite bracket endpoints. All attachment and growth assumptions there remain in force.

For each fixed block multiplier b the same rejection at sufficiently large a follows from the polynomial delay tail versus the thermal exponential of SEED71qvy (10), fixing the delay multiplier before taking a large. This permits a larger b chosen after a is fixed. An affirmative test still needs a thermal estimate on this family, or a sufficient certificate such as all eight inequalities in SEED71qvw (3).

### 5. A spectral interpretation

Use the extra selected spectral representation in R102. Push its positive centered trace two-point measure forward by energy E and write the result as \(\nu\). The centered scalar Euclidean reading at distance t is \(C_c(t)=\int e^{-tE}d\nu(E)\). No assumption on a mixed spectral representation is necessary. In W, replacing C by \(C_c\) costs \(O(\sqrt r+r^8)\) by the explicit phase comparison of SEED71qvy §1 and the fixed subtraction.

For \(X=1/r\) apply positivity and polar integration to obtain
\[
 W(r)=2\pi^2\int E^{-8} B(E/X)\,d\nu(E)+O(\sqrt r+r^8),
 \qquad
 B(z)=\int_0^\infty y^7 e^{-y}\chi(y/z)\,dy.
\]
Use the continuous limit of the product at zero. Since \(B(z)\le C z^8\) for \(z\le1\) and \(0\le7!-B(z)\le C z^7e^{-z}\) for \(z>1\), replacing B by \(7!\mathbf1_{E>X}\) costs at most
\(C X^{-8} C_c(1/X)=O((\log X)^{-2})\).
Consequently
\[
  \int_{E>X} E^{-8}\,d\nu(E)\sim\frac{A}{7!\log X},\qquad
  G(r)=2\pi^2\,7!\int_{1/r<E\le1/r^2} E^{-8}\,d\nu(E)
                               +O(L^{-2}).                           \tag{6}
\]
The second statement follows by subtracting the two cutoff formulas before substituting a leading equivalent. These are ultraviolet weights. They give no lower bound on the support of positive energies.

## Not done / not checked

**GAP:** No explicit onset a, no control of an a varying with the cutoff, no transfer to a different action and no proof of a thermal seed. The archive and November proofs have not been replayed here.

## Resume here

For an existing native return, enclose the separated annulus together with its cutoff derivative to isolate a finite crossing. Reserve the delayed observable shapes for rejection tests. Acceptance still concerns the complete four-dimensional transfer trace.
