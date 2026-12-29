# YM-SEED71qvzxny. A finite-box angular comparison at three loops

## Claim and limits

This calculation uses the periodic four-dimensional fundamental SU(2) Wilson law, face cost \(1-\operatorname{Re}U_f\), and the chart and counting metrics of R387. Write
\[
 b\le N_i\le2b,\qquad d=b^{-1},\qquad W=\prod_i N_i,\qquad
 \rho_p^2=\sum_i|1-e^{\mathrm i p_i}|^2,\quad
 \delta_p=\max(d,\rho_p),\qquad L=\log(2b).
\]
The implicit constants in \(\lesssim_L\) allow fixed powers of L. Take a collinear tuple \(a_i=c_i n\), n a unit imaginary quaternion, \(|N_i c_i|\le .54\pi\). For derivatives use the full angular neighborhood of R387. For the **full nonconstant slice**, let
\[
 \log \int e^{-(S_a(v)-S_a(0))/\lambda^2} J_a(v)\,dv
    \ \sim\ {\rm const}(\lambda)+F_0(a)+\lambda^2 F_1(a)
                                     +\lambda^4 F_2(a)+\cdots .
\]
Here the integral is localized in a small fixed counting ball at each fixed lattice, \(v\) ordinary transverse with zero means, the links are \(e^{v_e}e^{a_i}\) up to the pinned gauges, and \(J\) is the full absolute Jacobian. \(F_1=W\beta_N\) of R387. We use coefficients only, with no claim on the large-volume error of this expansion.

**Conjectured**, conditional on the paper **Source-claims** listed below. Compare a pair of flat collinear tuples with \(.47\pi\le N_i c_i\le.53\pi\) for a tested axis i and \(|N_jc_j|\le.54\pi\) in the other directions. Then, with \(a'_i=a_i-\pi n/N_i\) in one direction and the other entries unchanged,
\[
 |F_2(a')-F_2(a)|\lesssim_L b,\qquad
 \boxed{\quad W^{-1}\|F_2''(0)\|\lesssim_L d.\quad}                 \tag{1}
\]
Derivatives here are ordinary tuple derivatives. The second assertion controls the constant angular contribution to a scaled Hessian by \(O_L(\lambda^6 d)\). The additive, nonzero-momentum, high-band coefficient and the nonlinear remainder of that integration require separate arguments.

## Evidence and inputs

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 782446139:"$N/YM-R387-angular-window.md"
git show 782446139:"$N/YM-SEED71qvzxnc-two-loop-momentum.md"
git show 782446139:"$N/YM-SEED71qvzxnl-quadratic-cutoff.md"
~~~

Use the notation and the following finite-grid inputs.

* R387 §§1–4 give the moving chart, coefficient flux at first order, the first angular velocity, and the charged symbols in the covariant complement. We also use the one-loop angular determinant bound there. In particular \(\nabla_a\log D_s=O_L(b)\) at the flat tuples.
* SEED71qvzxna (NA) §4 and SEED71qvzxnl (NL) §1 give the ordinary one-loop ambient two-leg estimate at the origin, and the one-angle two-leg cancellation for the original product chart. We spell out the small adjustments below. The constant **two-loop** additive Hessian of the full coefficient with two unit-normalized constant waves is \(O_L(d)\) by SEED71qvzxnc (NC) (8). That input already uses R387. We give no independent proof of the two-loop cancellation here.
* The Laplace identifications use smooth fixed-box Taylor expansion as in NA §3 and R387 §2. None of the estimates use integrability outside a single local chart.

### 1. Moving slice and the finite angular factor

Follow R387 (3)–(6). Use \(B_s\xi=\xi_x-\operatorname{Ad}(e^{s a_i})\xi_{x+i}\), \(C_1\xi=\xi_x+\operatorname{Ad}(e^{a_i})\xi_{x+i}\). The transverse space is \(\ker B_s^*\) at nonzero frequencies, obtained from the ordinary slice by \(v=R_s y\). The projection \(R_s\) is the one in R387, with all mean-zero site and all twelve angle columns retained. For computations at a fixed parameter choose orthonormal link coordinates on that range. Changes between these coordinates and y contribute a constant determinant at that parameter. They do not change \(F_1,F_2\) or an expected flux. In differentiating the chart use the actual \(R_s\) before this change.

Multiply the link output rows by \(L_v^{-1}\), \(L_v=(e^{\operatorname{ad}v}-I)/\operatorname{ad}v\). This leaves the local density \(\prod_e\det L_{v_e}\). In the new rows the site column is
\[
      K_v\xi=\Lambda_v B_1\xi-\tfrac12[v,C_1\xi],\qquad
      \Lambda_v=(\operatorname{ad}v/2)\coth(\operatorname{ad}v/2)
                            =I+O(v^2).
\]
The angle column in units \(f_i=L_{a_i}h_i\) is \(f+U f\), with
\[
 Uf=(\Lambda_v-I)f+\tfrac12[v,f]
                             +(\partial_aR_s)[L_a^{-1}f]y.
\]
Use \(B_s^*\) on nonzero output frequencies only, and let a bar denote the spatial average. Eliminate the transverse columns and put
\[
 \begin{split}
 M(v)&=B_s^* K_v,\quad E=K_v-B_1,\qquad
 H(X)=\bar X-\overline{E M(v)^{-1} B_s^* X},\\
 A&=H(U),\qquad T=H(\dot R_s y),\qquad h=L_a^{-1}(I+A)^{-1}T.
 \end{split}                                                       \tag{2}
\]
The displayed h is the angular preimage velocity. Up to v-independent factors the log Jacobian is
\[
 j^B(v)+\log\det(I+A),\qquad
 j^B(v)=\sum_e\log\det L_{v_e}+\log|\det M(v)|.
\]
Indeed after eliminating the site columns the constant output of the angular map is \(I+A\). At the pin, the simultaneous-color shear and its integrated correction are as in R387 §2. Orthogonality of the output frequency blocks is needed only at \(v=0\). We call \(j^B\) the bulk log density. It is defined on ambient v by these same formulas. Its slice linear term is zero by translation. At the ordinary endpoint the angle columns retained here also include \(\operatorname{Ad}(e^{v})L_a\) before multiplying by \(L_v^{-1}\).

For either input in (2), the degree-one output H vanishes. The inverse \(M(0)^{-1}B_s^*\) costs \(C/\rho_p\) per nonzero mode. A factor from \((\partial_aR_s)y\) costs \(C/\rho_p\) on the field y, while one from \(\dot R_s y\) costs \(C d/\rho_p\). For derivatives of fixed order l in a use in addition \(C_l d^{-l}\), also in the last estimate. These claims follow by differentiating \(B_s(B_s^*B_s)^{-1}B_s^*\) and \(B_s^*B_1\) on each nonzero slot, using R387 §1.
For fixed s the covariance G in link variables costs \(C\delta_p^{-2}\) at nonzero p with zero extension elsewhere. Each angular derivative costs an additional \(C/\rho_p\). These are the positive Hessian and inverse estimates of R387 §1. Unit-scale vertices from fixed local stencils have bounded derivatives of fixed order. A collected bare cubic gains the largest incident floored radius by the first-difference rule and \(|a|\lesssim d\). An angle derivative may lose that gain.

### 2. Two opened matrices

Use \(S_j=S_a^{(j)}(0)\), with no factorial, and likewise \(j_j\) for derivatives of the bulk log density. All contractions use G on the transverse space. For nonconstant external legs write
\[
 \begin{split}
 K&=j_2-\tfrac12S_4:G+\tfrac12(S_3\otimes S_3):G^{\otimes2},\\
 B(v)&=\tfrac12(j^B)''(v):G(v)-\tfrac18 S_a^{(4)}(v):G(v)^{\otimes2}
      +\tfrac1{12}(S_a^{(3)}(v)\otimes S_a^{(3)}(v)):G(v)^{\otimes3},\\
 G(v)&=\big(G^{-1}+S_a''(v)-S_a''(0)\big)^{-1}.
 \end{split}                                                       \tag{3}
\]
Use compression on the active space in the last line, and only cross lines in the cubic pairs. \(K\) is the one-loop Hessian and B is **extensive**. Let \(P_j\) denote the coefficients with \(j^B\) alone. Thus \(P_1=B(0)\). For any infinitesimal change of the field covariance only, keeping all vertices fixed,
\[
     2\partial_G P_1=K,\qquad
     \boxed{\quad 2\partial_G P_2=B''(0)+K G K.\quad}               \tag{4}
\]
Both identities are tested on active nonconstant modes. The formula extends to a partial covariance by continuity. In the covariant comparison we will also allow the ordinary charged zero modes, while excluding all neutral zero modes. In that case translation together with axial color rotations still kills every invariant one-leg vector in the active space. The hypotheses needed for (4) are precisely this zero-mean symmetry, a positive base covariance, and fixed higher vertices.

Here is a verification of the second identity. In the Gaussian average after \(v=\lambda Y\), remove the base normalization and expand the log at fixed lattice. Differentiation of the Gaussian law gives
\[
 2\partial_G\log E_G e^{\text{interactions}}
            =G^{-1}(\operatorname{Cov}Y-G)G^{-1}
\]
at the symmetric point. For a general positive invariant covariance replace the original quadratic form by \(G^{-1}\), retaining every higher derivative. Add a linear source in the unscaled v with coefficient \(\lambda^{-2}\) times a linear functional. Let \(\Gamma(v)\) be the log integral minus the source paired with v, chosen so the mean equals v. Its second derivative is \(-\lambda^{-2}(\operatorname{Cov}Y)^{-1}\) at zero by differentiating the mean. The local expansion of \(\Gamma\) is, omitting constants,
\[
   -\lambda^{-2} S_{\rm modified}(v)
     +j^B(v)-\tfrac12\log\det G(v)^{-1}
     +\lambda^2 B(v)+O_N(\lambda^4).
\]
To see the centering, translate to v. After the leading gradient of the modified action, the correction to the source is \(\lambda^2(\tfrac12 S_a'''(v):G(v)-(j^B)'(v))\) on the active space. This follows by requiring zero Gaussian expectation of the linear observable times the first odd perturbation. Hence the cubic polynomial at order \(\lambda\) is Wick ordered. Its squared expectation has the six cross contractions and no tadpole terms. The quartic and \(j''\) give exactly the first two summands of B. Higher source coefficients do not enter through this order. Equivalently these are identities of finite Taylor coefficients, using the inverse Gaussian linear response to solve recursively for the source. Inverting the Hessian series gives (4) with the plus sign for \(K G K\). This argument also applies to logarithmic vertices generated by interpolating the inverse factors in \(j^B\), provided the stated symmetry is kept.

We record the needed bounds below. Write \(\langle\cdot\rangle\) for a uniform momentum average. A mode of radius at most u costs \(O(u^4)\) in normalized counts for \(u\ge d\). In particular the inverse fourth moment is logarithmic.

### 3. Uniform lower-order estimates

We use three settings.

1. Ordinary means \(s=0\), including all nonconstant slice modes.
2. Moving means \(0\le s\le1\), with the same ordinary labels and the moving complement.
3. Covariant means \(s=1\) at the compared flat tuples, using charge labels \(0,\pm1\). We allow any of the charged ordinary zero blocks needed in §7. Their **shifted** radii are comparable to d, since one \(N_i c_i\) has magnitude in \([.47\pi,.53\pi]\). Nonzero labels have shifted radius comparable to \(\rho_p\) by R387 (9). We may switch the covariances or inverse site factors on the finitely many exceptional charged slots by real symmetric weights in \([0,1]\). Each switched slot has ordinary and shifted radii \(O(d)\) and shifted radius \(\gtrsim d\). Neutral zero is always absent.

Here and below K and \(B''\) may be tested first on ambient link polarizations, before compressing their outside legs. At the ordinary and covariant endpoints the estimates used are
\[
 \begin{split}
 \|K(p)\|&\lesssim_L \delta_p^2,\qquad
 \|K(p)-K^0(p)\|\lesssim_L d\,\delta_p,\qquad
 \|B''(0;p)\|\lesssim_L\delta_p .                                  \tag{5}
 \end{split}
\]
The reference \(K^0\) is the bulk one at angle zero. The difference in (5) uses the fixed ambient basis including the same color pair. At the ordinary endpoint derivatives of K of orders 1 and 2 cost \(O_L(\delta_p)\) and \(O_L(1)\). For all moving slices the weaker bounds
\[
    \|K_s(p)\|\lesssim_L\delta_p^2+d,\qquad
                 \|\partial_a K_s(p)\|\lesssim_L1                 \tag{6}
\]
will suffice.

#### 3a. One loop

At the origin NL (2) gives the unshifted ambient bound. For clarity on dropping the angular columns, the ambient extension NC (3) has, in addition to \(j^B\), the constant Schur factor in §1. Even allowing a constant v test, its second derivative on a unit wave costs at most \(C W^{-1}\delta_p^{-2}\) by (2).
For mixed higher derivatives with two unit waves and constant ordinary v marks, each further mark costs at most \(C/\delta_p\). Indeed the only intervening momenta are zero or \(\pm p\), site inverses at zero are omitted, and each new Taylor entry introduces at most one further site inverse followed by \(B_s^*\). In particular the same replacement in the **two-loop constant Hessian** at zero costs at most
\[
           C W^{-1}\langle\delta_p^{-6}\rangle \lesssim d^2 .
\]
Only the \(j''\) term of B changes there. This supplies the required \(O_L(d)\) reference for B using NC (8). In these comparisons all constant changes are through the ambient v variable as in NC (3).

Here are details of the one-loop symbol bounds. With external legs \(p,-p\), the two internal slots are q and \(q+p\), up to reversals, with one possibly absent. A gauge factor \(M(0)^{-1} B_s^*\) costs one inverse radius. A transverse inverse costs two and a pair of cubics gains the square of the larger incident radius. Consequently an angular derivative of order l for \(l=0,1,2\) of the integrand is bounded by
\[
             C_l \sum_{q'\ {\rm present}}\delta_{q'}^{-2-l}.
\]
Use the inverse rule per frequency, losing one radius per derivative. A derivative on a cubic can be charged to the larger incident radius. Local determinant terms are bounded. These estimates give (6) by integration and comparison with \(a=0\), since \(R_s(0)\) is the ordinary slice and \(j^B\) has no moving angle columns.

For ordinary K the first derivative at zero costs \(O_L(\delta_p)\) by the **product chart** mixed bound NA (11), before stationary substitution, with an auxiliary cutoff of order \(4\delta_p\) when small. Restoring the lower action frequencies has the same cost by the preceding inverse-cube sum on \(\rho\lesssim\delta_p\) as in NL §1. Removing the angular Schur term at this order costs at most \(C W^{-1}\delta_p^{-3}\). For \(\rho_p\) bounded below the crude estimates suffice. This and the second derivative bound prove (5) for ordinary K.

For covariant K use the exact shifted symbols of R387 §4 with mean-zero conventions replaced by the listed exceptions.
In link-centered coordinates pair q with \(-q\) at zero angles. At each fixed charge routing the unshifted integrand is even under simultaneous reversal of p and q. For the action this is link inversion with the two external minus signs canceling. In the site determinant the gradient symbols are odd and the sums of neighboring site entries are even in centered coordinates. Thus a vertex linear in v is odd including its adjoint gradient, while the quadratic vertex is even. The local determinant is even. Periodic uncentered coordinates give the same contracted expressions up to the two external half-link phase factors. Those factors change by \(O(d)\) and multiply a whole K block, so they can be restored after the estimate.

On the region \(\rho_q\ge C\delta_p\) at small \(\delta_p\), bounded away from all internal exceptions, the derivative with respect to either momentum at **p zero**, summed on this symmetric region, vanishes by this parity. The second derivatives of the integrand cost \(O(\rho_q^{-4})\) there, including derivatives of the projectors. The first-order change of all shifted arguments therefore costs \(O_L(d\delta_p)\) in the sum. The constant charge shifts respect the same momentum relations. On the complementary region remove balls of radius \(C' d\) about each internal singularity. Their total cost is \(O(d^2)\) by the inverse-square bound, including every changed exceptional term. On the rest use a first derivative of size \(C\sum\delta_{q'}^{-3}\) along the displacement, giving \(O(d\delta_p)\) on the region. The same proof with no far region works at large p. Centering phases of internal slots cancel between their two ends, so no differentiability through a principal-angle branch is needed. This proves the remaining assertions on K.

#### 3b. Two-loop legs including legs on the active covariance

For a pair of marks with actual radius \(O(u)\), \(u=\delta_k\), compare (3) at these marks to the zero-angle, zero-momentum bulk reference. The tests are in unitary Fourier normalization. Work with the four rows of NC (9),
\[
            G F,\quad G F\widetilde F,\quad GG,\quad
                          V\widetilde V GGG ,
\]
where F is a site inverse with its adjacent gradient or a bounded local multiplier and V a cubic. A single-field local determinant row can use a dummy index.
In both conventions route k between the two marked vertices as in NC §5. For the covariant case the original labels and their flows are ordinary momenta with a consistent bounded charge shift on each segment. The vertices conserve the corresponding charges. At the ordinary endpoint use unshifted labels with background-dependent local vertices. At the origin the two conventions coincide for every unaffected slot.

First take both derivatives on one G. Their common outside momentum is p. The sum of the contractions left after opening that line is \(K(p)/2\) by (4) at order one, with the natural ambient placement on the compressed legs. With external normalization removed, the twice marked inverse costs at most
\[
       C\delta_p^{-4}
              \left(1+(\delta_p+u)^2
                       \sum_{\pm}\delta_{p\pm k}^{-2}\right).
\]
This uses the first-order zero of each cubic in the split term. On \(\rho_p\le C u\) the normalized cost after (5) is \(O_L(u^2)\), by Cauchy on the two inverse squares. On the rest the change in the differentiated inverse costs \(O(u\delta_p^{-5})\) by the smooth inverse rule. Multiply by \(O_L(\delta_p^2)\). The change in K costs \(O_L(d\delta_p)\) times \(O(\delta_p^{-4})\). The total cost on the far region is \(O_L(u)\).

For all other placements set \(D_i=\min_{\nu=0,\pm1}\delta_{q_i+\nu k}\) on the two or three distinct original slots \(q_i\), with constant factors allowed for the charge shifts. The absolute summand is bounded by the inverse cubes of the two smallest \(D_i\)'s up to an absolute constant. For a split G the two denominators of degree two and the linear gain of the cubic give degree at most three on the minimum. For the last row, allocate one inverse power of each actual propagator to each end. At every unmarked original cubic the first-order zero cancels one such power at its end. At a cubic splitting a line, its two internal arguments control the external frequency by conservation, so it likewise cancels one inverse power on its own ends. These cancellations do not compete. Thus each slot retains at most three inverse powers, and the total is at most six. In fact with j split lines the initial degree is \(6+2j\), there are j cancellations at the splits and at least j at the original cubics. This proof works also when one split segment is much smaller than the external momentum. For the first three rows the degree and per-slot bounds follow directly, counting one factor per chart inverse segment.

Hence a region with any original radius \(\le C u\) costs \(O(u)\) by the paired inverse-cube bound NC (15). On the rest the same proof as NC §5 gives \(O_L(u)\) for the difference, by one derivative costing one more inverse smallest radius. This includes the ordinary angular change, since the inverse rule for G or the site symbol loses at most one radius per derivative. In the charged case the routed frequencies, external and internal, change by \(O(u)\) and can be moved continuously off their singular sets. Normalized weights changing the exceptional slots occur only in the removed region. At u comparable to one the near bounds alone apply. This proves (5) for \(B''\), with no assertion that the external marks avoid the active slice. The three-cross-line convention in (3) is essential for this use on active modes.

### 4. Costs of the finite angular factor and the moving velocity

For either \(H(U)\) or \(H(\dot R_s y)\) denote a homogeneous degree-j part in the transverse Gaussian field by \(H_j\). Divide out an extra factor d for the dot input. Take up to one angular derivative at an additional cost \(C/d\). The estimates that follow hold also if the derivative is placed on a covariance, a local angle factor or a projection inside a contraction. For a change on K use (6) after the full signed grouping.

The spatial mean in (2) gives a normalized average. For degree j there are at most \(j-1\) site inverses costing inverse first powers on nonzero partial sums of the j frequencies, by expanding \(M(v)^{-1}\). There is at most one extra inverse power on the initial frequency, from \(\partial R_s\) or \(\dot R_s/d\). It occurs only when the input vertex has one field, and that same frequency then runs in the initial site inverse. These rules concern the **whole integrand** before expanding its color entries. For a quadratic homogeneous term this gives the representation
\[
   H_2=W^{-1}\sum_{p\ne0} \widehat Y_p^* U_p\widehat Y_p,
                    \qquad \|U_p\|\lesssim\delta_p^{-2}
\]
per scalar component. Thus \(E|H_2|^2\lesssim_L1\), using the Gaussian fourth moments and the inverse-fourth sum.

The coefficient of order \(\lambda^4\) in the normalized expectation of H with the bulk law is
\[
 E H_4-E(H_3 C_3)+
       {\rm Cov}\left(H_2,J_2-S_4[Y^4]/24+C_3^2/2\right),          \tag{7}
\]
where \(C_3=S_3[Y^3]/6,\ J_2=j_2[Y,Y]/2\). All expectations on the right are Gaussian. Here the linear determinant term vanishes. The last contribution is exactly the contraction of the \(H_2\) coefficients with \(G K G\), by (4) or the order-two covariance expansion. By (6) it costs
\[
          C_L\left\langle\delta_p^{-6}(\delta_p^2+d)\right\rangle
                                                       \lesssim_L b .
\]
The middle expectation in (7) has three cross lines and the two free frequencies p,q, with third \(-p-q\). A one-line connection would require an ordinary zero. The site factors have at most three powers, at most two on any one of those slots, since the first and last partial sums of a three-field chain use distinct original slots. The largest and second largest radii are comparable. With smallest and largest radii m and h respectively, the absolute integrand is at most \(C m^{-4}h^{-4}\), using the cubic gain h and six field inverse powers. The average costs logarithms by pair independence.

For \(E H_4\) use the two pairings of opposite momentum labels \(p,-p\) and \(q,-q\), including every Wick ordering. Nonzero partial sums are from \(\pm p,\pm q,\pm p\pm q\). The chain has at most four inverse powers with the extra initial one counted. Any one of p or q carries at most three, because an initial and a final single slot can repeat but the middle two-field sum either vanishes (that site inverse is absent) or uses both variables. A mixed sum carries at most one site inverse. At four inverse powers this is seen immediately by listing the three partial sums in the order of the chain. With fewer powers the same upper count on p or q suffices. Including the field denominators, a single smaller radius therefore has at most five powers, and the total degree is at most eight. The normalized average costs at most \(O_L(b)\) by the inverse-fifth and inverse-third sums or two inverse-fourth sums. The possible additional radius \(p\pm q\) is pairwise independent with each original slot. These proofs use unitary Fourier normalization. For example the four-field spatial mean gives \(W^{-2}\) and the cubic mean times the extensive cubic gives \(W^{-3/2}W^{-1/2}\), each leaving a double average.

Consequently (7) costs \(O_L(b)\). Products of two quadratic means, or the expectation of their product, cost at most logarithms. Inserting \(\det(I+A)\) into the bulk law and taking its log gives
\[
                  |F_2(s,a)-P_2(s,a)|\lesssim_L b.                \tag{8}
\]
Indeed the order-four contribution is the trace of (7) for A plus the expectation of its quadratic determinant expression on \(A_2\), minus half the square of its mean trace.
Restoring the dot factor d, the angular velocity expectation in the **full** law has expansion \(\lambda^2\eta_1+\lambda^4\eta_2+\cdots\) with
\[
 |\eta_1|\lesssim_L d,\quad \|\partial_a\eta_1\|\lesssim_L1,\quad
 |\eta_2|\lesssim_L1,\quad \|\partial_a\eta_2\|\lesssim_L b.         \tag{9}
\]
Indeed the factor \((I+A)^{-1}\) and the determinant reweighting add only products of quadratic terms to (7). The \(L_a^{-1}\) is bounded with bounded derivatives. All differentiations here include the angular columns, and the first derivative can be taken in any of the twelve directions. In particular (8) alone would not justify (9).

### 5. Angular flux through the second pressure coefficient

Repeat R387 §2 with two further orders of the scaled Gaussian expansion and divide the angular flux by the local integral. On the flat tuples,
\[
 \begin{split}
 \partial_s F_1 &= {\rm div}\eta_1+(\nabla F_0)\cdot\eta_1 ,\\
 \partial_s F_2 &= {\rm div}\eta_2+(\nabla F_0)\cdot\eta_2+
                                             (\nabla F_1)\cdot\eta_1 .
 \end{split}                                                       \tag{10}
\]
There is no term from the derivative of the subtracted action because \(\nabla S_a(0)=0\) there. The divergence is in all twelve ordinary angles. On the left the coefficients include the moving Jacobian. At fixed lattice the local Gaussian proof, including the angular derivative under the integral, applies on a small translation-invariant counting ball independent of nearby parameters. Positive boundary cost suppresses the transverse flux. At the pin the integrated angular correction is zero also before differentiating in a by the vanishing spatial mean and translation covariance of the site velocity.

We need \(\|\nabla_a F_1(s,a)\|\lesssim_L b^2\) at the flat tuples. Only parallel derivatives enter by color invariance. At \(s=0\) the second derivative at zero is \(O_L(Wd)\) by the full constant comparison NC §§2–3. The ordinary bulk third derivative on the cap costs \(O_L(W)\) as follows.
In the four rows of §3b, a triple derivative on one G contributes \(O_L(\langle\delta_p^{-5}\delta_p^2\rangle)\) per site after collecting \(K/2\). In all other terms the largest inverse power on one slot is four, and the total degree is at most seven with the cubic gains applied to the largest scales. Thus two distinct slots to powers four and three bound the normalized sums. For the angular factor at order two, the expectation of \({\rm Tr}\,A_2\) costs logarithms, and each of up to three derivatives costs at most another b by the chain rules of §4. Thus this factor costs \(O_L(b^3)\) at third order. Integration from zero, where the first derivative vanishes by symmetry, gives the required \(O_L(Wd^2)=O_L(b^2)\) first derivative.

For the transfer of this bound to all s, differentiate the first equation of (10) along a parallel line. The second derivative of \(\eta_1\) costs \(O_L(b)\) by the same quadratic rule. Along the parallel directions \(F_0=\log D_s\) is independent of s and its first and second derivatives cost \(O_L(b),O_L(b^2)\) by the flat determinant. For the second derivative one can also differentiate the shifted grid sum for \(F_0\), cut off through radius \(C d\), and use centered-cell quadrature of order two on the second derivative of the log symbol. The cost per site is \(C d^2\langle\delta_q^{-4}\rangle\) plus \(O(d^2)\) at the omitted modes and from the integral cut, since the original second derivative has integral zero. These are the only components needed since \(\eta_1\) and \(\nabla F_0\) are parallel in color. This proves the asserted bound on \(\nabla F_1\). By (9) and the second equation in (10),
\[
             |F_2(1,a)-F_2(0,a)|\lesssim_L b .                     \tag{11}
\]

### 6. Sums at three loops

We detail the estimate on the bulk third derivative at the ordinary endpoint, and the cost of changing one inverse site factor at the covariant endpoint. With the scalar \(C_j=S_j[Y^j]/j!\) and \(J_j=j_j[Y^j]/j!\) write
 \[
 \begin{split}
 P_2={}&E(J_4-C_6)+E\{C_3(C_5-J_3)\}
       +\tfrac12{\rm Var}(J_2-C_4)\\
       &+\tfrac12\kappa(C_3,C_3,J_2-C_4)
                       +\tfrac1{24}\kappa(C_3,C_3,C_3,C_3),
 \end{split}
\]
where \(\kappa\) is the Gaussian joint cumulant. In particular all graphs are connected. Odd vertices with just one external line after self-contraction vanish by the zero-vector symmetry of §2.

The terms with two repeated field momenta combine to
\[
                         \tfrac14\operatorname{Tr}(G K G K).       \tag{12}
\]
Indeed normal ordering \(J_2-C_4\) leaves quadratic matrix \(j_2-S_4:G/2\), denoted by U. The two-line contribution to half its variance is \(\operatorname{Tr}(G U G U)/4\). The \(3,3,2\) contraction has two lines between the cubics and one from each to the quadratic, giving factor \(36/(2\cdot6^2\cdot2)=1/4\) against U and the double contraction of two cubics without their factorials. The four cubic graph with two doubled opposite edges has six labeled choices and \(3^4\cdot4\) pairings per choice, giving \(1/16\) against two such double contractions. This proves (12).

The remaining action rows after this collection are as follows. Each free loop variable is averaged uniformly after division by W, as follows from the factor \(W^{1-j/2}\) per j-valent vertex. For clarity the fixed-stencil action vertices have no additional restrictions on internal indices beyond the field propagators.

* Three independent tadpoles at the sextic.
* Three lines between the cubic and quintic and a tadpole at the latter.
* Four parallel lines between quartics.
* Two cubics and a quartic, with a single line between the cubics and two from each to the quartic.
* The tetrahedron of four cubics.

The remaining density rows are \(J_3\) against a cubic and \(E J_4\). A local log determinant vertex is included as a cycle of length zero. Otherwise a site cycle of length l has l distinct **occurrences** of site inverses, with cumulative momentum shifts. It carries one field or an even positive number of fields per vertex by the \(\Lambda_v\) formula.

#### 6a. Rank counts

The three-loop goal for the ordinary bulk is
\[
                 W^{-1}\|\partial_a^3 P_2(0,a)\|\lesssim_L1 .      \tag{13}
\]
First remove all terms with the three derivatives on a single covariance occurrence G from the **whole** expression, including those inside K. By (4) and (5) their combined cost per site is at most
\[
                C_L\langle\delta_p^{-5}
                         (\delta_p+\delta_p^2)\rangle\lesssim_L1.
\]
The other terms of (12) satisfy (13). For zero through two derivatives on each K use (5) and the derivative bounds there. For three on a K discard the triple marks on a single covariance just counted. The remaining third derivative costs \(O_L(\delta_p^{-1})\). Indeed for the site trace the powers on \(q,q+p\) total at most five, with at most four on one of the slots. At large radii relative to p this costs \(O_L(1/\delta_p)\) after averaging. At radii at most \(C\delta_p\) at least one radius is comparable to \(\delta_p\), and the inverse-fourth sum of the other gives the same estimate, also at \(p=0\) with the floor convention. For the action bubble the two cubic gains reduce the degree to five, with at most four powers on a separated smaller slot since the triple hit was removed. The quartic tadpole has at most two derivatives on G. Thus the differentiated trace (12) is bounded by \(C_L\langle\delta_p^{-3}\rangle\).

Here is the counting rule used for the other rows. On dyadic regions, for each initial collection of slots of radius at most a given scale, add their denominator powers. Deduct one for every undifferentiated cubic all of whose incident field lines are in that collection. A scale-independent bound up to logarithms follows if the result is at most four times the number of independent linear forms in the collection. Indeed choose independent forms greedily from smallest to largest. A chosen form of radius s costs \(O(s^4)\) in the normalized count. Bounded integer matrices of full row rank have bounded index or bounded covering multiplicity here, by fixing other indices and using a nonzero minor in each direction. Sorting all scales then proves the rule by summing powers of their successive ratios.
This is a sufficient count with no limiting integral. For a distinguished site slot forced to radius \(O(d)\), if **every** initial collection containing that slot saves three powers relative to the rank budget, the unmarked sum costs \(O_L(d^3)\). The same rule follows by including a factor \(\delta_{\rm slot}^{-3}\).

For the five remaining action rows all slots are distinct as linear forms up to sign, each of degree two before marking. One slot costs at most four since the triple hit was removed. At rank two there are at most three slots, and if there are three they meet at a cubic. For the last two graphs one can take the line labels
\[
 (p,q,p+q,l,p-l),\qquad (p,q,l,p-q,p-l,q-l)
\]
respectively, up to orientations and permutation. The rank-two triples are the three lines at a cubic. For four parallel lines any three are independent. Thus at rank two the worst cost is \(6+3-1=8\). If a derivative has consumed the cubic gain it used at least one of the three marks. At rank three the unmarked effective degree is at most eight. For the row with two cubics and five lines, deleting one or more lines leaves at most four. In the tetrahedron deleting just one line leaves two intact cubics, and deleting at least two leaves at most four lines. In all cases the three derivatives increase the degree by at most three. This proves (13) for these rows.

For the density rows each site inverse with its adjacent \(B_s^*\) has degree one, and the field lines have degree two. An ordinary angle derivative costs at most one more power at that inverse, or consumes a cubic gain. The shifts of a single site cycle are the successive partial sums of the external fields, starting with a free loop variable l.

* For \(J_3 C_3\), the three field slots p, q, \(-p-q\) meet at a cubic. The at most three site slots are distinct, with shifts among \(0,p,p+q\) after ordering the fields. Rank one costs at most four after the exclusions above. At rank two, all field slots cost \(6+3-1\), or one field slot together with at most two site slots costs at most \(2+2+3\). Rank three costs at most \(6+3+3\). Moreover any set containing a site slot has unmarked degree at most \(1,4,9\) at ranks \(1,2,3\), respectively.
* For \(E J_4\) the field slots are p and q. A collection containing a site slot has unmarked degree at most eight at rank three, and at most five at rank two. Indeed at rank two with one field slot, at most three of the four site occurrences can fit, since four separate steps visit both field directions. If a multi-field step groups both entries of the other direction it has already reduced the count to at most three occurrences. Rank two with no field contains at most four occurrences. For one distinct site occurrence the rank-one count is immediate. A coincident pair of site occurrences requires the following additional check.

A repeated site momentum l occurs at most twice. When it occurs twice, the steps between its two appearances must carry one contracted pair of fields and the complementary steps the other pair. Each intervening part is either a single two-field vertex or two singleton vertices. There are no repeated forms from accidental equality of independent momentum values. Such values are already covered by the dyadic counts.

Use the raw site propagator of order minus two at **each occurrence**, and the two types of vertices
\[
       B_s^* [v,C_1\xi],\qquad B_s^*\,(\Lambda_v-I) B_1\xi .
\]
For a singleton, incoming site radius x and outgoing radius y, the bound is \(C\min(x,y)\) on the transverse fields, where radii are floored at d. The y gain is the adjoint gradient. For x, write the divergence of the commutator as terms with a difference on the site input plus the divergence of v times a local site entry. The latter is \(O(d)|v|\) on a Fourier column since \(B_s^*v=0\). Equivalently subtract \(2\xi_x\) from the neighboring sums in both the incoming and outgoing terms of the divergence, and use \({\rm Ad}(e^{a_i})-I=O(d)\). In the ordinary chart the undifferentiated v column is fixed even under changes of a, and an angular derivative may lose this one gain. The two-field vertex has both factors x and y. This uses no unproved estimate of the inverse interacting site operator.

In the initial-collection count, the outgoing gain at every included site occurrence restores the previous degree-one budgets. When the collection consists just of the repeated form, we gain also at each departure from l to another form. A two-field vertex returning directly to l has both gains. Thus the two inverse squares then have **four** compensating powers. A derivative can lose at most one of these powers, including derivatives of the site symbols. This proves the missing rank-one estimate, and leaves the required three spare powers in all unmarked collections containing the distinguished site slot. These vertex bounds apply also in the charged covariant convention using the ordinary labels plus shifts of size \(O(d)\).

In particular at rank two the unmarked bound five leaves three powers in the eight-power budget. One can improve the borderline placement with field p and three visited site labels \(l,l+p,l\). The departure from l through the excluded part either goes to \(l+q\), in which case a singleton gives an additional small incoming factor, or it is a single two-field step with \(q,-q\), giving an input factor in addition to its output factor. The extra factor uses a different endpoint from the outgoing factors at the included labels. This observation also applies to reversed paths. At rank one the repeated site check is necessary, since two bare occurrences of degree one each would leave only two spare powers.

We obtain (13). We also obtain
\[
  W^{-1}|\Delta_{\rm site} P_2|\lesssim_L d^3                    \tag{14}
\]
for changing the site inverse weights on the exceptional modes in §3, at fixed covariance, on \(J_3 C_3\) and \(E J_4\). For (12), vary the weights continuously on a segment of bounded speed. A derivative of its \(j_2\) part fixes one of the inner site momenta to an exceptional value. The two-site trace then costs at most \(C W^{-1}d^{-1}\delta_p^{-1}\), since the other radius is comparable to \(\delta_p\) if \(\delta_p\gg d\), and at least d otherwise. A single-site trace costs at most \(C W^{-1}d^{-1}\). Multiplying by \(\|G(p)\|^2\|K(p)\|\lesssim_L\delta_p^{-2}\) and averaging proves (14) here as well. The other rows have no site changes.

### 7. Finite transfer of a charged momentum

For \(s=1\) at the two centers use a common color basis centered on n. The covariant transverse symbols of \(j^B,S\) are ordinary zero-background symbols at shifted momenta \(p+2\sigma c\), with \(\sigma=0,\pm1\). This holds at all the local degrees in §6. In the action move each background link through the word, which leaves no terminal curvature on a collinear tuple. In the determinant the gauge gradient and the sum of neighboring site values acquire the same phase shift. The local \(L_v\) factor is unchanged. Products preserve charge. The orthonormal transverse basis can be changed independently at each momentum, since only the orthogonal covariance and contracted link indices remain.

Add the missing charged ordinary zero frequencies, with their shifted symbols, to **both** site and field sums at each center. Keep the neutral zero absent. The rank added to the field space is six real directions, the three transverse directions in one complex conjugate pair. We pay (14) for the site change. For the transverse change interpolate the added covariance from zero to its shifted value. The operator derivative on that pair costs \(O(d^{-2})\). By (4)–(5), with k the added mode, the normalized change is bounded by
\[
        C_L W^{-1}d^{-2}(d+d^2)\lesssim_L d^3.                     \tag{15}
\]
The estimates of §3 were uniform during this interpolation. At its zero endpoint use the continuous Wick polynomial. In particular a raw \(O(1)\) bound for the opening of the added line would lose a power of d here.

The two enlarged sums agree term by term after shifting the ordinary charge-\(\sigma\) label by \(2\pi\sigma/N_i\) on the tested axis i from the first sum to the second. This is an exact permutation, including conjugate pairs and all conserved momentum relations. Only the sums are being enlarged. No angular integral or physical partition function has acquired extra variables. Therefore (14)–(15) give
\[
 |P_2(1,a')-P_2(1,a)|\lesssim_L Wd^3 .
\]
Equations (8) and (11) prove the first estimate of (1).

At \(s=0\), (13) gives the same bound \(O_L(W)\) for the full third derivative after adding the angular factor of §4. In detail a derivative of order l at most three adds at most \(C d^{-l}\) to the products there, using the ordinary fixed slice. In the covariance with \(H_2\) keep the signed K. For l through two use (5). For the third derivative of K allow the previously removed triple hit on a single G inside its one-loop trace. This costs \(O_L(b)\) by \(\langle\delta_q^{-5}\rangle\) and the cubic gain estimate of §3a. It is bounded by \(O_L(d^{-3}\delta_p^2)\). Hence the contribution to the full third derivative from (8) is at most \(O_L(b^4)\).

By simultaneous color rotations the gradient at zero vanishes and the Hessian has scalar color blocks. On the tested centers the Taylor remainder after the quadratic is \(O_L(Wd^3)\). First use \(N_i c_i=.53\pi\), other entries zero, in the paired estimate. This gives the diagonal Hessian entry through a difference of squares of size comparable to \(d^2\). Then repeat with \(N_j c_j=.1\pi\) for one \(j\ne i\). Subtract the diagonal test to leave the mixed entry multiplied by \(\pi c_j/N_i\) up to sign. This proves the second estimate of (1).

### 8. Scope and remaining comparisons

**GAP.** The gain in (15) comes from the two-loop **signed** opening and the one-loop squared insertion. It does not follow from positivity. The finite grid comparison does not require a quadrature rule at a singular loop momentum. The essential new checks are the Legendre sign and factors in (4), the use of the ambient derivative on the active slice in (5), the normalized velocity in (7)–(10), and the three spare powers for the repeated site momentum in §6.

For example, if \(d\asymp\lambda^{2+\sigma}\), (1) makes the constant contribution to a scaled Hessian divided by \(d^2\) at most \(O_L(\lambda^{4-\sigma})\). This arithmetic concerns only the angular coefficient. The passage to two nonconstant external tests uses a separate deletion and a comparison of angular columns in SEED71qvzxnz. The true-law remainders and larger-box coverage must also be estimated independently. The finite calculation does not assert any continuum gap.
