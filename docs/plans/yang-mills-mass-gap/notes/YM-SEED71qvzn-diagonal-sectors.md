# YM-SEED71qvzn. A diagonal cut and an upper test in one translation sector

## Result

Use the periodic isotropic four-dimensional fundamental SU(2) Wilson action at one coupling \(\beta\ge0\), with probability Haar and face weight \(e^{-\beta(1-\operatorname{Re}U_f)}\). Keep one spatial length \(L=2m\) and the two other spatial lengths fixed, each at least three. Let T be the raw-slice Wilson transfer, R unit translation in the direction of length L. All powers below act on the same spatial slice. If \(h\mid m\), then
\[
              \operatorname{Tr}(T^h R^h)
                    \ \ge\ \sqrt{\operatorname{Tr}T^{2h}} .           \tag{1}
\]
At \(h=m\) let \(P_+=(I+R^m)/2\). Write \(K^{+}\) for the cost \(2\log\operatorname{Tr}P_+T^m-\log\operatorname{Tr}P_+T^{2m}\). Then
\[
 K_m\le 2\log(2e^{K^{+}/2}-1),\qquad
 S_m\le 2S_m^+ .                                                     \tag{2}
\]
Here \(S_m\) is the sum of the excited ratios to the m-th power, and \(S_m^+\) restricts this sum to the even sector. In particular, for both remaining sides \(2m\), the hypotheses \(m\ge200000\) and \(S_m^+\le .016\) suffice for \(K_{4096m}<1/45\) by SEED71qvzm. A strict margin works with the corresponding compressed two-matrix test.

## Labels

**Conjectured** pending independent review. **Source-claims** for the transfer convention and the thermal and short-cylinder implications cited below. The diagonal Gaussian splitting was developed in a parallel paper check. Two author-side readers checked the layer reflection and period-two closures. The estimates are exact at finite size. They supply a sector criterion and require a separate estimate in that sector.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 9711a2c38:"$N/YM-R12-symmetry-sectors.md"
git show 9711a2c38:"$N/YM-SEED71qvzf-spectral-cubature.md"
git show 9711a2c38:"$N/YM-SEED71qvzl-short-cylinder.md"
git show 9711a2c38:"$N/YM-SEED71qvzm-aspect-count.md"
~~~

### 1. A transfer along a lattice diagonal

Use coordinates \(t,x,y,z\) and set
\[
                   u=t+x,\qquad v=t-x,\qquad u\equiv v\pmod 2 .
\]
First use even periods \(U,V\) in \(u,v\), with y and z unchanged. This is a torus of \(UV/2\) pairs \((u,v)\), before counting the spectator coordinates. Call the partition function \(Z_\Delta(U,V)\). The map \(x\mapsto-x\) exchanges U and V.

At \(u=a\) use a state made of the positive y and z links and independent real standard Gaussian four-vectors \(g_{a,v,y,z}\), one for each admissible site. Give the links probability Haar. From the site \((a,v)\) to \((a,v+2)\), with spectators fixed, take the two ordered path transports \(P^+\) and \(P^-\) through \((a+1,v+1)\) and \((a-1,v+1)\), respectively. The orders of steps are \(+t,-x\) and \(-x,+t\). Each t,x plaquette occurs once with real trace \(P^+\cdot P^-\). Using the corresponding Gaussian g,
\[
 e^{-\beta(1-P^+\cdot P^-)}
   =\int e^{-\beta+\sqrt\beta g\cdot P^+}
          e^{-\beta+\sqrt\beta g\cdot P^-}\,d\gamma(g).              \tag{3}
\]
The factor \(e^{-2\beta}\) on the right compensates for both unit norms.

Let \(K_a\) be the kernel with first argument at a and second at \(a+1\). Integrate all outgoing positive t and x links of layer a with product Haar. Include in its integrand

* every plaquette based on layer a with one direction from \(t,x\) and one from \(y,z\),
* the half weights for all \(y,z\) plaquettes at the two endpoints,
* the plus factors of (3) on a and the minus factors on \(a+1\).

Both links of each of these path factors are available in this integral, possibly inverted. Each oriented positive t or x link is integrated in exactly one kernel. The Gaussian bound \(|K_a|\le e^{\sqrt\beta\sum |g|}\) over the endpoint fields implies Hilbert–Schmidt integrability. Reflection in \(u=a+1\) is \((t,x)\mapsto(a+1-x,a+1-t)\). It leaves v unchanged, reverses and interchanges the t,x directions, and swaps plus and minus paths with the *same* initial and terminal v. The mixed face weights are preserved, the reversed raw links use inversion-invariant Haar, and no change of sign of g is required. Thus \(K_{a+1}=K_a^*\) under the identification of a and \(a+2\) by their v labels.

Writing \(H_V=K_0K_0^*\), a positive trace-class operator on the even layer, we obtain
\[
                  Z_\Delta(U,V)=\operatorname{Tr}H_V^{U/2}.
\]
If the u period also shifts v by an even s, the trace has the unitary translation by s or its inverse, according to closure convention. The result is at most the untwisted trace, by positivity of \(H_V\). These formulas follow by expanding the finite kernel products and using (3). They include half-period one, where the two layer kernels use distinct sets of outgoing links, as well as coincident endpoint images of a diagonal path on period two. Every anchored positive plaquette is still counted once with its own weight.

### 2. Two closures and one doubling

Write
\[
 A_h=\operatorname{Tr}T^h,\quad B_h=\operatorname{Tr}T^{2h},\quad
 C_h=\operatorname{Tr}(T^hR^h).
\]
The time-slice kernel of SEED71qvzf (3) before tree fixing gives the ordinary and shifted partition functions, including at \(h=1\) by its continuous Gram feature. Changing the sign of the shift by reflection has no effect.

For \(C_h\), the period generators \((h,h),(0,L)\) in time and x become \((2h,0),(L,-L)\). Since \(2h\mid L\), the second can be replaced by \((0,-L)\). For \(B_h\), the corresponding pair is \((2h,2h),(L,-L)\), and the second can be replaced by \((0,-2L)\). Therefore
\[
 B_h\ \le\ Z_\Delta(2h,2L)=Z_\Delta(2L,2h)
       \ \le\ Z_\Delta(L,2h)^2= C_h^2 .                           \tag{4}
\]
The second inequality is the sum of squares bounded by the squared sum for the eigenvalues of \(H_{2h}^{L/2}\). Both factors in the square have the same number of sites as the original shifted box, with no extensive correction. Positivity of the integral gives (1). The cost splits as
\[
  2\log A_h-\log B_h
   =2\log(A_h/C_h)+\log(C_h^2/Z_\Delta(2h,2L))
                       +\log(Z_\Delta(2h,2L)/B_h).
\]
All three terms are nonnegative. Ordinary positivity of glued partitions alone would only give \(C_h>0\) in place of (1).

### 3. Excited weight with multiplicities

The strictly positive continuous raw kernel has a simple positive top mode, invariant under R. For completeness, taking absolute values improves the Rayleigh quotient of any changing-sign real vector strictly. A top vector may be taken nonnegative and is strictly positive by the kernel equation. A second orthogonal real top vector would change sign. This proves simplicity and translation invariance.

Let \(\lambda=\|T\|\), \(B_m^+=\operatorname{Tr}P_+T^{2m}\), \(A_m^+=\operatorname{Tr}P_+T^m\). Since \(R^m=2P_+-I\), (1) implies
\[
          A_m\le 2 A_m^+-\sqrt{B_m}.
\]
Divide by \(\sqrt{B_m}\), use \(B_m\ge B_m^+\), and take twice the log for the first conclusion of (2). Instead divide by \(\lambda^m\) and use \(\sqrt{B_m}\ge\lambda^m\) for the second. The example threshold follows by \(K_m\le2\log(1+.032)<.064\).

There is also a hierarchy at earlier times on the fixed spatial slice. Write \(P_v\) for the momenta \(2\pi k/L\), \(0\le k<L\), with \(k\ne0\) divisible by \(2^v\) but not by \(2^{v+1}\). Let \(2^v\mid m,\ d=2^v,\ h=m/d\). On that sector \(R^h=-I\). Since \(1-\cos(2\pi kh/L)\ge0\) on all other sectors, (1) gives
\[
 \operatorname{Tr}P_vT^h\le D_h:=\frac{A_h-\sqrt{B_h}}2,\qquad
 \operatorname{Tr}P_vT^m\le
 \begin{cases}
  2^{1-d} D_h^d &\text{if }2^{v+1}\mid m,\\
  D_h^d &\text{otherwise}.
 \end{cases}                                                       \tag{5}
\]
In the first case each momentum has a distinct inverse in the same sector. The real kernel pairs their spectra. Raising the nonnegative weights of one from each pair to d and summing costs at most the d-th power of the half sum, then double. Otherwise just use the power bound without pairing. For dyadic m this exhausts nonzero momentum in the selected direction. At shorter h the trace \(A_h\) may be very large, which can make the upper bound ineffective.

### 4. Compression in the selected sector

Let \(B=T^b\) in the notation of SEED71qvzl. There \(0\preceq A=VHV^*\preceq B\) with
\(\operatorname{Tr}(B-A)\le\lambda^b\beta^{-200N}\), eventually on the stated family and, when applicable, the stated success event. The trace error cannot increase upon compression by \(P_+\). The compressed top of B is still \(\lambda^b\). The nonzero eigenvalues \(\rho_i^+\) of \(P_+AP_+\) come from
\[
                   H^{1/2}(V^*P_+ V)H^{1/2}.
\]
One may use the original basis selection unchanged. In addition to the old \(2b\)-length Gram, one needs its translated version with the shift by m on the spatial slice, since \(P_+=(I+R^m)/2\). For point inputs this is the corresponding shift of one pin set. The construction uses exact entries.

With \(p=m/b\), ordered min–max and powering give
\[
 0\le (1+S_m^+)-\sum_i(\rho_i^+/\lambda^b)^p
                      \le p\,\beta^{-200N}.
\]
Since \(\rho_1^+\le\lambda^b\), replacing the denominator by \(\rho_1^+\) keeps the upper estimate for \(1+S_m^+\) with the same additive error. In particular a fixed strict margin below .016 for the sum of the compressed excited ratios to power p suffices eventually. A group projection can usefully remove a sector without making the algebraic upper rank from that note much smaller.

## Not done

**GAP.** The inequality leaves the even sector, which includes zero spatial momentum and can contain an arbitrarily large number of levels as far as these estimates show. Sector estimates for different half shifts cannot simply be iterated after projection. The cut leading to (4) would then need a separate proof on the restricted integral. No new contraction, physical smallness estimate, or continuum gap is asserted.
