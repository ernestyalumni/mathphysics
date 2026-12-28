# YM-SEED37. Positive finite tensors for the full first-mask experiment

## Result

Fix the original unselected periodic SU(2) Wilson law of SEED12 with N links and \(\beta\ge0\). Let X and Y be disjoint **raw** link lists. In particular they may be the entire two separated skins. For \(0<\eta<1\) put
\[
 A=1+12\beta,\qquad
 n=\left\lceil A\log\frac{1920\,N A^{5/2}}{\eta}\right\rceil,\qquad
 d=(n+1)^2\left\lceil\frac{\lfloor n/2\rfloor+1}{2}\right\rceil .
                                                                    \tag{1}
\]
Section 2 gives one positive d-point rule on the unit three-sphere. Use this rule independently on every link with the **original plaquette factors** to define a finite probability law. For the binary test of the full readings under this law write \(G_n(X;Y)\). Then
\[
                  \boxed{|G(X;Y)-G_n(X;Y)|\le\eta .}              \tag{2}
\]
Thus the full first-mask test admits a finite contraction with a per-link alphabet of order \((A\log(1920\,N A^{5/2}/\eta))^3\). There is a nonlinear operation on the contracted boundary arrays. The bound does not give an efficient contraction or a bound on the value of the remaining experiment.

The rule uses the analytic continuation of each single-link mixture including the denominator in the binary integrand. For this particular scalar one can avoid reconstructing the continuous observations. No total variation comparison of a discrete and a continuous link law is intended.

## Labels

**Conjectured** pending independent review. **Source-claims** for the first-mask reduction of SEED4 and SEED12. The single-coordinate strip follows the method of SEED23b. SEED36 gives the two-copy sign representation, and SEED36b treats a different approximation from actual recorded cells. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED12-infrared SEED36-sign SEED36b-reconstruction
do
    git show b3f3cf631:"$N/YM-$f.md" | grep -n '^###'
done
git ls-tree -r --name-only b3f3cf631 "$N" | grep '/YM-SEED23b-'
~~~

### 1. Slots in a common binary integral

Identify SU(2) with unit quaternions. The unnormalized field weight W is
\(\prod_f \exp[-\beta(1-\operatorname{Re}U_f)]\).
As in SEED12 no plaquette repeats a link. Write \(W(x,y,z)\) for the weight at the X list, Y list and the remaining links. Draw two independent fields and a fair selector. Use the following two weight functions with common observed slots \(o=(x,y,y')\) and hidden slots \(h=(x',z,z')\):
\[
   W_+=W(x,y,z)\,W(x',y',z'),\qquad
   W_-=W(x',y,z)\,W(x,y',z').
\]
Under the negative selector we have merely named the second field's X reading x. There are \(2N\) link slots altogether. Every slot occurs once in each branch, though its field can depend on the branch.

Equip each slot with probability Haar or the finite rule below. For any intermediate product of such references write \(u(o)=\int W_+\,dh,\ v(o)=\int W_-\,dh\), with the chosen measures understood. Define
\[
 M(u,v)=(u+v)/2,\qquad F(u,v)=(u-v)^2/[2(u+v)],\qquad
      \mathcal G=\frac{\int F(u,v)\,do}{\int M(u,v)\,do}.          \tag{3}
\]
With all slots Haar this is exactly \(G(X;Y)\). With all slots discrete it is \(G_n(X;Y)\). In both cases the denominator is the square of the corresponding one-field partition integral. Intermediate choices need only \(0\le F\le M\) and a positive denominator. They can give different total weights to the two branches.

### 2. A positive rule and an angular error bound

Write each quaternion as
\[
 (\cos a\cos b,\ \cos a\sin b,\ \sin a\cos c,\ \sin a\sin c).
\]
For Haar, b and c are independent uniform angles on the circle and \(r=\sin^2 a\) is independently uniform on \([0,1]\), using \(0\le a\le\pi/2\). This follows by the surface element \(\cos a\sin a\,da\,db\,dc\) and normalization. Take \(n+1\) equally spaced nodes on each full circle. On r take the m-point Gauss rule for uniform measure where \(m=\lceil(\lfloor n/2\rfloor+1)/2\rceil\). All weights are positive. For completeness the degree m monic polynomial orthogonal to lower degrees has m distinct interior roots, since otherwise the product of its interior sign-changing factors of odd multiplicity, taken once, would give a lower-degree test with nonzero integral against it. Interpolating at these roots and integrating gives exactness through degree \(2m-1\) by polynomial division and orthogonality. Integrating each squared cardinal polynomial gives strict positivity of its weight.

Suppose a function of the quaternion extends in each angle separately at fixed real other angles to a periodic analytic function bounded by L for imaginary parts in \([-1/A,1/A]\). Extend the parametrization to all real angles for this condition. A one-angle Fourier coefficient of index j is bounded by \(L e^{-|j|/A}\) by shifting the integration line. The uniform error from dropping \(|j|>n\) is at most
\(2L e^{-n/A}/(e^{1/A}-1)\le2ALe^{-n/A}\).
The b and c rules integrate the retained modes exactly. For the a angle first take the **exact** b,c averages. The resulting function is even and \(\pi\)-periodic, since a sign reversal of either coordinate pair is a shift by \(\pi\) on its phase circle. The retained terms are \(\cos(2j a)\), \(0\le j\le\lfloor n/2\rfloor\). They are polynomials of degree j in \(1-2r\), so the Gauss rule integrates them exactly. Applying the r rule to the exact phase average first, and then replacing the two phase integrals at those nodes, gives total error at most
\[
                             12 A L e^{-n/A}.                       \tag{4}
\]
Each replacement costs at most twice a uniform tail by positivity and normalization. This argument needs no joint complex continuation in the three angles.

### 3. The uniform strip price relative to mass

Fix all but one real slot, allowing other hidden slots to be integrated with positive measures. As a function of the varying link w, each branch is a positive mixture of
\(\exp(h\cdot w)\) with \(|h|\le6\beta\). Indeed the link occurs in at most six plaquettes, each linear in its four real coordinates even at an inverse occurrence. The positive coefficients can depend on everything held fixed.

For the functions u and v given by these mixtures set \(\overline M=\int M(u,v)\,d\lambda\) in this link, with \(\lambda\) probability Haar. The real supremum satisfies
\[
             \sup_w M(u(w),v(w))\le10 A^{3/2}\overline M .          \tag{5}
\]
For \(t=|h|>0\) the chord cap of radius \((1+t)^{-1/2}\) about the maximizing pole has mass at least
\(\sqrt3(1+t)^{-3/2}/(3\pi)\)
by integration of the radial density \((2/\pi)r^2\sqrt{1-r^2/4}\) from SEED36b. On it the exponent is at least \(t-1/2\). The peak to mean ratio is therefore bounded by \(10(1+t)^{3/2}\). The constant case and the mixture follow directly.

At a complex shift of one angle by \(i y\), \(|y|\le1/A\), the imaginary part of w has norm at most \(\sinh|y|\) and its real part changes by at most \(\cosh y-1\). This follows by rotating the appropriate coordinate pair, or both pairs for a. The phase of each exponential is bounded in magnitude by \(6\beta\sinh(1/A)\le3/5\), and the change in its real exponent by \(6\beta(\cosh(1/A)-1)\le1/8\). Use \(\sinh t\le6t/5,\ \cosh t-1\le t^2\) on \([0,1]\) and \((A-1)/(2A^2)\le1/8\).

Let S be the sum of the moduli of all individual weighted exponentials of the two branches at this shift, using integrals for mixtures. Then
\[
       |\widetilde u+\widetilde v|\ge(4/5)S,\qquad
       |\widetilde u-\widetilde v|\le S,\qquad
                    S\le2 e^{1/8} M(u,v)
\]
where the last M is at the real angles. This proves analyticity of F throughout the strip and bounds the modulus of either F or M there by \(2 M(u,v)\). By (4)–(5) the rule in this one slot has error at most
\[
            \rho\,\overline M,\qquad
                 \rho=240 A^{5/2} e^{-n/A},                       \tag{6}
\]
on either integrand. For a single positive mixture the same relative bound applies to its integral by taking both branches identical and using M.

### 4. Replacing slots and controlling the denominator

Change the \(2N\) slots one by one, always from Haar to the finite rule. Write D and H for the denominator and numerator of (3) before one change and \(D',H'\) for their new values.

For an observed slot (6) at the other fixed observations followed by positive integration gives \(|D'-D|,|H'-H|\le\rho D\). For a hidden slot apply (6) to each positive branch at fixed observations, integrating all its other hidden variables. Thus \(|u'-u|\le\rho u,\ |v'-v|\le\rho v\). For positive arguments
\[
     F(u,v)=(u+v)/2-2uv/(u+v),\qquad
           -3/2\le\partial_u F,\partial_v F\le1/2 .
\]
The mean value estimate yields \(|H'-H|\le3\rho D,\ |D'-D|\le\rho D\) for this step. In both cases use \(0\le H'/D'\le1\) to obtain
\[
   \left|\frac{H'}{D'}-\frac H D\right|
      =\frac{|H'-H-(H'/D')(D'-D)|}{D}
      \le4\rho .
\]
Summing gives \(8N\rho\le\eta\) by (1). This proves (2) without a product of partition errors.

### 5. What remains to contract

With all links discrete, use one weight per link node and the four-index plaquette arrays obtained by evaluating the Wilson factors at those nodes. Repeated appearances of a link share a single index. Let \(P_{xy}\) be the normalized marginal table from summing the hidden indices with those weights, including the weights of x and y themselves. Put \(P_y=\sum_x P_{xy}\). Then
\[
     G_n=\sum_{x,y,y'} F(P_{xy}P_{y'}, P_{xy'}P_y).                \tag{7}
\]
This uses the homogeneity of F and the common finite law of both candidates. In principle the table can be contracted by positive operations. For a second positive normalized joint table \(\widehat P\), the change of (7) is at most \(8\,\mathrm{TV}(P,\widehat P)\) by the two-copy bounded-payoff argument in SEED36b §4. This is one sufficient additional error budget. No low-rank approximation is assumed.

On the prescribed torus \(N=8192s^4\). If \(\beta=O(\log s)\) and \(\eta^{-1}\) is at most polynomial in s, the local alphabet in (1) is \(O(\log^6 s)\). The number of boundary indices grows and their joint table still has exponentially many entries. The finite grid need not have exact continuous gauge symmetry. All that is used here is the scalar estimate under the unselected Wilson law.

## Not done / not checked

**GAP:** To use SEED4 (2)–(3) directly one would still need
\(G_n+\eta\le2\epsilon-\epsilon^2,\ \epsilon=1/150000\)
including any further contraction price. The precision bound has no decay in the separation. It applies to the raw two-skin experiment. Discontinuous labels on the moving slots would require new quadrature estimates. It does not certify attenuation on a retained table or control another mask. Use \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), cutoff first at fixed issued outer index and then the same outer returns. The continuum gap is open.

## Resume here

For predictive coarsening return to the continuous Wilson law. A local replacement can be priced by conditional variance of the posterior sign that is lost when a reading is changed. Reconstruction and integration accuracy alone leave that variance unconstrained.
