# YM-SEED71qvzxof. Fixed loop order on the full Wilson chart by smooth opening and finite center comparison

## Claim and limits

**Conjectured**, subject to the paper **Source-claims** specified below. Use the periodic fundamental SU(2) Wilson convention of YM-R387, in dimension four, with price \(1-\operatorname{Re}U_f\). Put
\[
 b\le N_i\le2b,\quad W=\prod_i N_i,\quad d=b^{-1},\quad L=\log(2b),
 \qquad \rho_p^2=\sum_i|1-e^{\mathrm i p_i}|^2,\quad
 \delta_p=d\vee\rho_p,\quad \rho_\infty(p)=\max_i |1-e^{\mathrm i p_i}|.
\]
All orders and support multiples are fixed first. The constants in \(\lesssim_L\) allow powers of L depending on those choices. Take b sufficiently large. Use counting metrics, including length \(\sqrt W\,|da|\) on the four imaginary-quaternion angle slots. Omit the pinned site from the gauge group. The ordinary slice consists of the nonconstant co-closed link modes. The gauge Jacobian uses the **whole** slice and the twelve constant columns, even if only the high fields are being integrated.

Use the negative action convention of SEED71qvzxnv (NV, 5c25e293a) §2. The centered action at variance parameter \(\varepsilon=\lambda^2\) has coefficients
\[
       \Gamma=S+\sum_{n\ge1}\varepsilon^n F_n .
\]
Here use the true log Jacobian, keeping as many degrees as the fixed coefficient needs. An angular pressure coefficient \(F_n^{\rm ang}(a)\) is extensive, for the full nonconstant field integration at constant tuple a. For an ambient coefficient \(F_{n,R}(u)\) use chart links \(e^u\) at zero angle and integrate the transverse modes at \(\rho_\infty\ge R\), \(d\le R\le1/4\), with ordinary constant columns from the chart \(e^u e^a\) evaluated at \(a=0\). The full nonconstant cutoff is allowed. An m-leg symbol below means its value on conserved unit-amplitude waves divided by W. Thus a two-leg symbol has exactly the counting-unit matrix normalization.

The proposed bounds, for every fixed \(n\ge1\), are
\[
 \begin{split}
 W^{-1}\|(F_n^{\rm ang})''(0)\|&\lesssim_L d^2,\\
 W^{-1}|\nabla_a^4 F_n^{\rm ang}(a)|&\lesssim_L1,\\
 \|(F_{n,R})''(0)|_{\rho_\infty<R}\|_{\rm op}&\lesssim_L R^2 .
 \end{split}                                                       \tag{1}
\]
For the angular estimates one can use the ordinary product chart, the additive chart \(e^{a+v}\), or the moving charts below. The fourth derivative uses the full twelve directions at collinear tuples \(a_i=c_i n_0\), \(|N_i c_i|\le .54\pi\), \(n_0\) a fixed unit color. The two low field tests need not be transverse. They also give the ordinary uncentered high integral at the origin. The sharp R is a *final* cutoff. There is no differentiation of the rectangular indicator. The same proof gives the two-leg bound for a smooth stage s, for \(\rho\le Cs\), with \(R^2\) replaced by \(s^2\), in the centered coefficients.

**Evidence and dependencies.** Use these versions for the preceding calculations.

~~~sh
git ls-tree -r --name-only 79536461c docs/plans/yang-mills-mass-gap/notes | grep -E 'YM-(R387|SEED71qvzx(nv|ny|nz))-'
~~~

The inputs are the finite chart and angular divergence construction of YM-R387 §§1–2, the local action and exponential-coordinate gauge formulas of SEED71qvzxny (NY) §§1,6, and the finite Legendre recursion NV (2)–(3). We detail their variants. We do not assume previously conjectured higher pressure cancellations. Section 9 extends the estimates to the sum of absolute values over all displacements from a fixed external vertex. These are finite-box formal coefficients. No bounds growing uniformly in loop order, bounds on the nonlinear remainder of the original density, or continuum spectral estimates are claimed.

## 1. Two chart paths and symbols at the grid floor

Write \(z_i=1-e^{\mathrm i p_i}\). Along the first path \(0\le t\le1\) use the local single-link map and site columns
\[
 \begin{split}
 U_t(a,v)&=\exp\!\big((1-t)(a+v)+t\log(e^{a/2}e^v e^{a/2})\big),\\
 B_{t,i}(p)&=\operatorname{Ad}(e^{-t a_i/2})
                    (I-e^{\mathrm i p_i}\operatorname{Ad}(e^{t a_i})).
 \end{split}                                                        \tag{2}
\]
Use the small logarithm and take \(\ker B_t^*\) at each nonzero label. As in R387 project the ordinary slice onto that space by \(R_t\) and use \(v=R_t y\). For the second path keep \(U_1\) and set
\[
          B_{t,i}=O_i z_i,\qquad
          O_i=\operatorname{Ad}(e^{-t a_i/2}).
\]
This path starts at symmetric links on the ordinary transverse plane. It connects to the first path's additive start by changing only the map \(U_t\) of (2) while keeping \(B=z\), a third allowed path. At the end of the second path choose \(v_i=O_i y_i\). Then \(U_1=e^{y_i}e^{a_i}\). An invertible change between two parameterizations of the same slice adds the appropriate constant density factor and changes the angular column by a transverse column. Consequently it has no effect on the full pressure jets. Use orthonormal transverse coordinates at a fixed parameter and the actual moving columns in a flux.

Write \(L_v\) for the v differential of U, trivialized by right multiplication by \(U^{-1}\), and
\[
 K(v)\eta=L_v^{-1}(\eta_x-\operatorname{Ad}(U)\eta_{x+i}),\quad
 M(v)=B_t^*K(v)
\]
on nonzero site modes only. All the comparisons at zero field of R387 §1 apply. Indeed each B differs from its R387 counterpart (ordinary for paths two and three) by \(O(d)\) times its scale, and \(L_0=I+O(d)\). Hence the inverse of \(M(0)\) costs \(C/\rho_p^2\) and \(R_t\) has a bounded inverse to the ordinary slice. At the flat tuple the action Hessian on the moving slice is comparable to \(\rho_p^2 I\), since the right-trivialized Hessian is squared covariant curl there and \(L_0R_t\) is uniformly complementary to the gauge directions. Angular differentiation costs one inverse radius per derivative on these estimates, by the inverse rule and the quadratic joint zero of the bare action Hessian. For the projector onto the moving slice the same cost applies, while \(\partial_t R_t\) has a factor \(d/\rho_p\) before any extra derivatives. All derivative claims are local, with the flat tuple as evaluation point. On the straight segment from zero to this tuple the same bounds hold.

We use smooth extensions for ordinary external momentum differentiation. The following precaution matters even on a flat tuple. Off the grid a shifted momentum can vanish near the grid floor. For \(\rho>C_0 d\) with \(C_0\) sufficiently large use the displayed analytic inverse and projector formulas. For \(\rho\le 2C_0 d\) one may interpolate the actual matrix values of inverse and projected propagator at nearby lattice points by smooth bumps of radius \(c d\) centered at those points, with disjoint supports and value one at their centers, patching to the analytic formulas in the overlap. Use zero for the missing labels. Derivatives cost \(d^{-1}\) there and no unregulated off-grid inverse is used. A field line at such a frequency may use arbitrary polarizations, paying \(1/\ell\) in place of \(1/(\ell\vee\delta_p)\) for \(\ell\ge d\), a bounded ratio. The smooth shell weights below multiply these extensions. Away from that region keep the transverse projection on **both** ends of an opened field propagator.

## 2. Bulk and finite determinants

Multiply output rows by \(L_v^{-1}\). The bulk log density, including the metric factor in orthonormal transverse coordinates, is
\[
 j_B(v)=\sum_e\log|\det L_{v_e}|+\log|\det M(v)|
                          -\tfrac12\log\det(B_t^* B_t).
                                                                    \tag{3}
\]
The last two terms use nonzero site modes. For the full density put \(C_0=L_0^{-1}D_aU(a,0)\) on constant slots, with the same trivialization for \(D_a U\), and let
\[
 \begin{split}
 E&=K(v)-K(0),\qquad
 H(X)=\overline X-\overline{E M(v)^{-1}B_t^* X},\\
 U_* f&=(L_v^{-1}D_aU\, C_0^{-1}-I)f+
                             (\partial_a R_t)[C_0^{-1}f]y,\\
 X_*&=L_v^{-1}\partial_t U+\partial_tR_t\,y,\qquad
 A=H(U_*),\quad T=H(X_*).
 \end{split}
\]
The explicit derivatives of U in this formula hold v fixed. The bar averages over sites. The log density and the angular preimage velocity are
\[
 j=j_B+\log|\det C_0|+\log\det(I+A),\qquad
 h=C_0^{-1}(I+A)^{-1}T.                                            \tag{4}
\]
Indeed project the nonconstant outputs off the transverse columns, solve there for the site velocity, then take the mean. The constant output of \(K(0)\) acting on nonconstant inputs is zero. The change from a mean-zero site gauge to the pinned one is the shear of R387 §2, with fixed determinant. The spatial average of the lost pin velocity vanishes after integration by translation and its zero spatial sum. This holds on an angular neighborhood before taking derivatives. All additive constants independent of angles and fields are suppressed.

For ambient v, **define** the extension by (3)–(4) with mean-zero gauge columns. The pinned shear above is used on the moving slice. At a longitudinal perturbation the commutator with a constant gauge can itself have a longitudinal component, so the literal pinned determinant evaluated there need not be translation invariant. Every unrestricted field derivative below uses this chosen extension. On the slice it agrees with the physical density up to the fixed determinant. In the moving terms extend \(R_t^{-1}\) by projection onto its range and by zero on constants. For the fixed ordinary constant columns of the low-field problem at \(a=0\), use \(e^u e^a\) to compute the angular derivative in (4). It is a local \(I+O(u)\) after the row change. This changes only the finite term relative to additive links at zero angle. For the additive path endpoint itself \(U_*=0,\ C_0=I\) for all angles with \(B=z\).

### Ghost line estimate

In a trace of the expansion of \(\log\det M(v)\), give each end of each inverse site line one factor \(1/\delta\), retaining a bounded matrix. With incoming site g, outgoing \(g'=g+p\), a singleton link wave of frequency p on the moving plane satisfies
\[
     |B_t^*K'_v[\text{wave}]|\le C\min(\delta_g,\delta_{g'}).
                                                                    \tag{5}
\]
One bound follows from the outgoing gradient. At \(a=0\) the linear term of K is \(-[v,\eta_x+\eta_{x+i}]/2\). At general a the change from this is \(O(d)\) in local coefficients. Subtract the common site input from the neighboring values in its divergence. Their differences cost \(O(\rho_g)\). The remaining ordinary divergence of the v wave costs \(O(d)\) since \(B_t^*v=0\) and \(B_t-z=O(d)\). This gives the other bound. Equivalently the divergence argument works whenever the ordinary divergence of the input amplitude is \(O(d)\). For a vertex with at least two fields the bound is \(C\delta_g\delta_{g'}\). At zero angle the degree at least two part of K comes from
\((\Lambda_v-I)(\eta_x-\eta_{x+i})\), where
\(\Lambda_v=(\operatorname{ad}v/2)\coth(\operatorname{ad}v/2)\).
The change is again \(O(d)\), before taking the outgoing gradient.

With \(\ell\) the smallest floored site radius in the trace, each transverse singleton therefore costs \(C/(\ell\vee\delta_p)\). An arbitrary amplitude costs \(C/\ell\). A multiple vertex obeys the product bound as well. Take derivatives in angles and conserved external momentum shifts **before contracting** with the chosen amplitudes. Each costs at most one additional \(1/\ell\), even if it destroys (5). For instance the differentiated singleton costs at most \(C/(\delta_g\delta_{g'})\), and a derivative on a multiple vertex can consume at most one of the two endpoint factors. All inverse and normalized-line derivatives obey the same rule. The count for the free grid variable with minimum radius \(\ell\) is \(O(\ell^4)\) in normalized dyadic sums, by the union of the translated balls. This count is uniform in continuous shifts, including on the floor.

We will also use finite responses. Each of the following insertions into the log density has m-leg symbols bounded by
\[
             C\,d^{4-h}\prod_{i\in I}\delta_{p_i}^{-1} ,             \tag{6}
\]
with h arbitrary slots and the other slots \(I\) transverse. Angular derivatives cost \(d^{-1}\) each. No external momentum derivatives of a finite response are required.

* The finite terms of (4), including changed constant columns. In an open chain in H the first \(M^{-1/2}\)-scale factor times \(B_t^*\) is bounded, in the sense of the line allocation above without any matrix square root. The last E with zero output has either a singleton costing \(1/\delta_g=1/\delta_p\), or a multiple vertex costing a constant after the incoming gain. The interior estimates are exactly (5). At the first end an input from \(\partial_aR_t\,y\) costs at most one inverse of its own radius. A local product there is bounded. A product of means imposes additional frequency restrictions, which can be discarded in an upper bound. It has no free site sum and division by W supplies \(O(d^4)\). These arguments include angular derivatives by allowing the loss \(d^{-1}\) per derivative.
* In the determinant in (4) replace \(A\) by \(A+\eta T l^* C_0^{-1}\) for a fixed unit tuple l. The derivative in the real parameter \(\eta\) at zero inserts \(l^*h\), and gains **one further d** in (6). Indeed \(L_v^{-1}\partial_tU=O(d|v|)\) in local jets and \(\partial_tR_t\,y\) costs \(C d/\delta_p\). Angular derivatives may consume the gain at the stated price.
* At the covariant endpoint considered in §6, changing a bounded number of exceptional site inverse labels in the log expansion of (3) fixes the sole free site sum to a bounded list. Use (5) with the shifted symbols and \(W^{-1}\) in lieu of the volume count. For this insertion only the undifferentiated bound at a flat tuple is required. A vacuum determinant term at a changed label may cost an additional L.

## 3. Smooth field opening

Hold the chart and its angle fixed for the field derivatives. Integrate active fluctuations x around an ambient u with exponent
\[
      -\big(S(u+x)+\tfrac12(x,Px)-(J,x)\big)/\varepsilon+j(u+x)
\]
choosing J so that \(E x=0\). In (3) use the bulk density first. At any fixed lattice the local expansions can be formed by a sufficiently small counting ball and the finite Gaussian recursion. For a shift of u in the active space, translate x and use centering to obtain \(\Gamma'_{\rm act}=J\) for \(\Gamma=-\varepsilon\log I\). The source derivative of the mean then gives \(\operatorname{Cov}x=\varepsilon(\Gamma''_{\rm act}+P)^{-1}\). The identities are coefficient identities. The boundary can be removed to any fixed order as in R387.
Write \(G=(S''_{\rm act}(u)+P)^{-1}\), extended by zero. For a field-independent regulator opened with derivative denoted by a dot the exact recursion of NV §2 is
\[
 \begin{split}
 F_1&=\tfrac12\log\det G^{-1}-j,\\
 \dot F_n&=\tfrac12\!\!\sum_{\substack{a\ge1,\ j_i\ge1\\
                                  j_1+\cdots+j_a=n-1}}
     (-1)^{a+1}\operatorname{Tr}
             (\dot G F_{j_1}'' G F_{j_2}''\cdots G F_{j_a}'') ,
                 \qquad n\ge2 .                                   \tag{7}
 \end{split}
\]
Indeed \(\dot\Gamma=\varepsilon\operatorname{Tr}((\Gamma''_{\rm act}+P)^{-1}\dot P)/2\) and \(\dot G=-G\dot P G\). Every child in (7) is centered on the same active space at the same regulator, and the partition of \(n-1\) is ordered. The higher coefficients start from zero at zero covariance. Vacuum constants in \(F_1\) at switches do not enter (7).

With \(Q=S''_{\rm act}(0)\) take \(P=(\chi_s^{-1}-1)Q\) per momentum, holding it independent of u. Here \(\chi_s\) is smooth in \(\rho/s\), zero up to 1 and one from 2 on. Open from \(s=8\) down to d with logarithmic time. Every nonzero grid point is then fully open, since \(N_i\le2b\). Dotted segments at zero field use \(\dot\chi_s Q^{-1}\). Undotted segments use \(\chi_s Q^{-1}\). Jets with fields inserted use the ordinary inverse chains with one dotted segment for a dotted inverse. No negative powers of \(\chi_s\) occur. On missing modes take the continuous Wick limits. Near the floor use the extension of §1 on the free projected inverse before multiplying by \(\chi_s\).

A symbol with external arguments \(O(s)\) in a dotted cycle at scale w, \(s\le w\), has all propagating lines of radii comparable to w. In fact the dotted line is at w and the others are shifted by sums of the external arguments, and vanish below w. Internal arguments with a surviving differentiated cutoff obey the same support bounds. A differentiated inverse with l extra field marks therefore costs \(C w^{-2-l}\) at zero, and each angular or momentum derivative costs an additional \(C/w\). This uses the bare Hessian with zero, one and at least two marks, bounded by \(Cw^2,Cw,C\) respectively. The cubic vanishes at coincident zero momenta and zero angle by the fourth-order start of the price on constant tuples. There is one normalized count \(O(w^4)\) per dotted cycle.

For momentum derivatives of the bulk, use a particular smooth extension of each conserved tensor. Route a free grid momentum along the dotted segment, translate the others by the prescribed conserved external shifts, and perform the same construction inside the child tensors. For one-loop traces start at one chosen segment. This agrees on the grid. At small external momenta use link-centered phases and symmetrize each tensor with its reflected expression whenever using a reflection symmetry below. On the grid this makes no change. Only local external representatives are needed for Taylor estimates. For other momenta work in uncentered periodic phases or a local lift, with bounded phase derivatives. The internal phase changes cancel in contractions. The induction takes derivatives on this extension and does not assert momentum differentiability of a grid indicator.

## 4. Simultaneous bulk bound

At smooth stage s use m external field labels of radii at most \(Cs\). Mark h as arbitrary, and use transverse amplitudes on the remaining set I. Write \(\tau_i=\delta_{p_i}\). For any fixed total number q of angular and conserved momentum derivatives on the **ambient** symbol, evaluated on these amplitudes after differentiation, the inductive bound for \(m\ge2\) is
\[
         \mathcal B_s(h,I,q)
       =\sup_{d\le\ell\le s}
         \ell^{4-h-q}\prod_{i\in I}(\ell\vee\tau_i)^{-1}.
                                                                    \tag{8}
\]
An \(O_L\) factor is understood. For vacuum coefficients at full opening the same bound is used for \(q\ge4\) with all marks angular. For field degrees below four there is a cancellation to prove in §6. We give the induction in a sequence that avoids assuming it at the current order.

**First step at order n.** Assume (8) for all smaller positive orders, at all the stages needed. For \(m+q\ge4\) the bulk claim follows directly, including \(m=0,\ q\ge4\) at full opening. We need no case \(m=1\).

For \(F_1\) the site log follows from §2. In its trace, scales \(\ell\ge s\) cost at most \(C\ell^{4-m-q}\) and those below obey (8) directly. The local term is bounded. In the field log every line has radius at least s, and if the maximum is large compared with s all lines have that larger scale, since the shifts are \(O(s)\). Its dyadic costs are again \(C\ell^{4-m-q}\), by the inverse chains and bare Hessian estimates. For pure angular derivatives at full opening use the unregulated determinants directly, including the metric term in (3). A nonzero label contributes \(O(\rho_p^{-q})\) and a local term is bounded. These estimates hold on all paths, at collinear tuples, including derivatives in arbitrary angular directions.

For \(n\ge2\), consider (7) at \(w\ge s\). Each child has two joining transverse arguments of radii comparable to w and a subset of the inherited arguments. Its cost with \(q_i\) derivatives, \(h_i\) inherited arbitrary marks and transverse set \(I_i\) among the inherited marks is bounded by
\[
      C_L\, w^{-2}\sup_{d\le\ell_i\le w}
               \ell_i^{4-h_i-q_i}
                    \prod_{j\in I_i}(\ell_i\vee\tau_j)^{-1}.
                                                                    \tag{9}
\]
Each joining leg uses its own factor \(C/w\) inside this expression. To justify (9) through differentiation, factor each projected segment at zero as \(\Pi G\Pi\), using the moving transverse projector on each end. A derivative landing on an end projector costs \(1/w\) and can demote its child slot to an arbitrary one. Replacing that slot's \(1/w\) by \(1/\ell_i\) and multiplying by \(1/w\) costs exactly a derivative \(1/\ell_i\) relative to (9). Higher derivatives on that end cost at most \(1/\ell_i\) each. Assign those derivatives to the incident child. A single derivative never demotes both ends. In a differentiated inverse chain put the projectors on the actual ends adjacent to the children. At the grid floor the arbitrary-amplitude rule in §1 suffices. This is why the derivatives in (8) had to precede testing the polarizations.

If r original field marks and \(q_0\) derivatives are on the inverse chains, their joint price is at most \(C w^{-2a-r-q_0}\), apart from the already assigned end derivatives. Multiply (9) over the a children and use the count \(Cw^4\). Set \(\ell=\min_i\ell_i\). Since
\(\prod_i\ell_i^4\le \ell^4w^{4(a-1)}\), and each inverse weight increases on replacing a child scale by \(\ell\), the result is at most
\[
                    C_L\,\ell^{4-h-q}
                                   \prod_{j\in I}(\ell\vee\tau_j)^{-1}.
\]
A transverse inherited mark on an inverse chain fits by \(w^{-1}\le C/(\ell\vee\tau_j)\). For \(\ell\ge s\) this also fits (8) since \(m+q\ge4\). Integrating the logarithmic scale costs another L. The same calculation with \(m=q=0\) or other \(m+q<4\) **on a single shell** bounds the contribution there by \(C_L w^{4-m-q}\) using all slots as arbitrary. In particular it costs \(O_L(w^2)\) to restore a missing shell on the constant two-leg tensor. For \(F_1\) this last assertion follows by differentiating the marked field log since the site log is fixed.

## 5. Responses and finite changes

At order n assume only the **lower** bulk bounds. For a finite change of the log density obeying (6), at smooth stage s the resulting difference of centered coefficients has symbols
\[
            O_L\left(d^{4-h-q}\prod_{i\in I}\tau_i^{-1}\right)
                                                                    \tag{10}
\]
for \(m\ge2\) or full pressure \(m=0\), where q here counts angle derivatives only. This is also true for a first variation in a finite log term around a density already containing other finite terms. A gain of d in (6) persists in (10). The exceptional inverse comparison below uses \(q=0\).

At \(n=1\) the assertion is immediate. For higher n subtract the two ordered products in (7), expanding any remaining changed children into their bulk and difference parts. At least one child has (10) at a smaller order. For clarity, a lower bulk child with two w-scale transverse ends obeys the weaker bound
\[
         C_L w^{-2} w^4 d^{-h_i-q_i}\prod_{j\in I_i}\tau_j^{-1}
\]
by (9). A difference child replaces \(w^4\) by \(d^4\). As before a differentiated end projector can be paid by \(d^{-1}\) including its demotion. The kinematic count \(w^4\), the a chain costs \(w^{-2a}\), and the a pairs of joining legs \(w^{-2a}\) now leave precisely the gain \(d^4\). Extra inherited inverse-chain marks cost at most \(C/\tau_j\) or \(C/d\). This proves (10), also when several means constrain the Fourier labels. The proof uses only total momentum conservation and does not charge a separate count for a spatial mean.

For the full slice the source at zero vanishes by translation, including in the presence of the scalar perturbation \(\eta\) of §2. The expectation of the angular velocity in (4), with **normalized** density, has expansion \(\sum_{\nu\ge1}\varepsilon^\nu h_\nu\). Its constant term is zero since \(h(0)=0\). Differentiating \(-\varepsilon\log I\) in \(\eta\) inserts \(-\varepsilon E(l^*h)\). Therefore (10) with the gain of d through order n proves
\[
              |\partial_a^q h_\nu|\lesssim_L d^{1-q},
                         \qquad 1\le\nu\le n-1.                   \tag{11}
\]
Here we restored W since h is an actual twelve-dimensional angular velocity. In particular no power of the size of the transverse array multiplies (11). It accounts for all subtractions from normalizing the velocity.

The full angular pressure, including (4), now has the extensive bound \(O_L(d^{-q})\) on derivatives \(q\ge4\) by the vacuum part of §4 and (10). In computing \(F_1\) the constant determinants in the orthonormal slice coordinates must be kept. The chosen ball and its boundary in the fixed-lattice argument can equivalently be specified in y coordinates with the corresponding Jacobian.

## 6. Closing the missing degrees

Write \(\mathcal P_i(t,a)\) for the extensive pressure coefficients including the angle columns on one of the paths of §1 at full opening. Inductively assume for \(i<n\) that all derivatives of order \(q\ge1\) on the collinear parameters c have magnitude \(O_L(d^{-q})\) there, on every path. The estimate for the full gradient and its derivatives **along** these collinear tuples follows from this restriction. Indeed simultaneous conjugation forces each component of the full gradient there to be parallel to \(n_0\). No derivative transverse to this set is obtained by the symmetry for general tuples.

At flat tuples the integrated angular identity in R387 §2 gives, with the negative coefficients of (7),
\[
 \partial_t\mathcal P_n
   =-\operatorname{div}_a h_{n-1}
       +\sum_{i=1}^{n-1}\nabla_a \mathcal P_i\cdot h_{n-i},
                      \qquad h_0=0 .                             \tag{12}
\]
In detail the pulled density derivative is the **positive** divergence of density times preimage velocity. The compact group contribution integrates to zero and the fixed-ball boundary is exponentially small coefficientwise. The mean-zero site correction disappears as in §2. After division by the integral one has the angular divergence of the normalized velocity plus the log pressure gradient paired with that velocity. The \(-S_a(0)/\varepsilon\) gradient is zero on the flat set. Take the divergence in all twelve angles before restriction, and only collinear derivatives thereafter. The argument applies to each fixed order by fixed-dimensional Taylor expansion after scaling by \(\sqrt\varepsilon\), with a Gaussian tail on the complement of a growing ball at fixed lattice. Thus (11) and the lower pressure bounds give
\[
       |\partial_c^q(\mathcal P_n(t,a)-\mathcal P_n(0,a))|
                      \lesssim_L d^{-q},\qquad q\ge0.             \tag{13}
\]
At \(n=1\) the variation is zero. In particular no \(q=0\) bound on the extensive pressure itself was used.

**Center permutation.** Compare any pair with \(N_i c_i=.53\pi\) and \(c'_i=c_i-\pi/N_i\), keeping the other components fixed in the cap. Use the endpoint \(t=1\) of (2) and omit (4)'s finite terms at a cost \(O_L(1)\) in extensive pressure by (10). At this endpoint
\[
 U_1(a,v)= e^{\tilde v}e^a,\qquad
               \tilde v_i=\operatorname{Ad}(e^{a_i/2})v_i.
\]
The rotation is orthogonal and sends the transverse plane exactly to that of R387 with gradient \(I-e^{\mathrm i p_i}\operatorname{Ad}(e^{a_i})\). It does not change the bulk determinant or the contracted field Hessian traces. In charge \(\sigma=0,\pm1\) the local action and site vertices are the ordinary ones with momentum shifted to \(p+2\sigma c\). Move the flat backgrounds through every plaquette word. On a reversed edge use the inverse word. There is no residual curvature. In the site matrix the gradient and sum of endpoint values acquire the same shifts. The exponential tangent density is invariant under the rotation. All vertices preserve charge, and one uses orthogonal projections in the field sums.

Enlarge the bulk contractions by adding the charged ordinary zero pair both on the site side and on the field side. Their shifted radii are comparable to d by the selected axis. All other charged radii are comparable to their ordinary floored radii by R387 §1. The neutral zero remains absent. First change the site weights, keeping the field space fixed. This costs \(O_L(1)\) extensively at order n by (10). In its one-loop vacuum use the explicit added logarithms, also \(O_L(1)\). Then interpolate the added field covariance from zero to its full shifted value at the end of the opening. For n positive, only **lower** field vertices are needed in (7), and the changed site log already obeys (10). At scale d the bulk bounds and (10) at lower orders give \(O_L(d^{4-m})\) for m arbitrary slots at radius \(O(d)\). This includes the charged ordinary zero labels as ambient tests. These estimates persist during this one interpolation by induction in the lower order using (7), since the dotted count is \(O(d^4)\), every active line in the cycle has radius \(O(d)\) and each costs \(O(d^{-2})\). For \(F_1\) use the marked field determinant directly. Equivalently the changes of marked \(F_1\) are ordinary inverse-chain sums with at least one added line. The undifferentiated one-loop vacuum is compared only at the two endpoints, adding a fixed number of logarithms. At order n the normalized vacuum change is consequently \(O_L(d^4)\), including the finite charged field count for \(n\ge2\). The zero-source symmetry remains valid since the only new translation-invariant vectors are charged and axial rotations fix none.

The two enlarged sums are identical by permutation of the charge-\(\sigma\) labels by \(2\pi\sigma/N_i\) on the selected axis. This compares the final unregulated coefficients, so intermediate openings do not need to respect the permutation. Thus (13) gives
\[
        |\mathcal P_n({\rm additive},a')-
                    \mathcal P_n({\rm additive},a)|\lesssim_L 1. \tag{14}
\]
Neither physical integral was enlarged.

All collinear odd pressure derivatives at zero along the collinear parameter space vanish by simultaneous color reversal. The fourth derivative bound already proved gives remainder \(O_L(Wd^4)=O_L(1)\) in the quadratic Taylor test. First apply (14) with other components zero to bound the extensive diagonal entry by \(O_L(d^{-2})\), since the squared inputs differ by a fixed multiple of \(N_i^{-2}\). Repeat with \(N_jc_j=.1\pi\) to bound the mixed entry, isolating it by subtracting the first test. Color covariance makes the Hessian blocks scalar. This proves the additive bound for two derivatives. Taylor expansion now gives the collinear derivative bounds \(O_L(d^{-q})\) for \(q=1,2,3\), with higher orders already established. By (13) those bounds hold on all three paths. This closes the angular part of the induction and the first two rows of (1).

**Restore the small field degrees at order n.** At \(a=0\) every path has identical bulk data, ordinary gradient and exponential links. At zero angle, full s=d and zero field momenta, the bulk two-leg symbol is precisely the extensive additive pressure Hessian divided by W. Indeed a constant ambient shift is additive angle variation in that chart with the gauge gradient held fixed, no change of slice and \(U_*=0,\ C_0=I\). Translation fixes the high mean at zero. In particular this tensor is \(O_L(d^2)\). At an earlier smooth stage s it is \(O_L(s^2)\) by the single-shell restoration bound in §4.

Use link-centered amplitudes near zero external momentum. Simultaneous inversion of all four coordinates reverses the links, with each field and a changing sign. The maps of (2) satisfy \(U_t(-a,-v)=U_t(a,v)^{-1}\) and the corresponding \(B_t\) transforms as a link gradient. This is why the centered phases were included in (2). The same inversion works on the path with \(B=z\). The volume, bulk determinant (3), transverse projection and scalar shell weights are equivariant. For example the trivialized site column transforms in v units by the same link reversal after division by \(L_v\). Thus the two-leg first jet in angle and momenta vanishes at the joint origin and the three-leg value there vanishes. This argument uses the symmetrized smooth extensions in §3. On the whole momentum torus implement any such symmetrization in uncentered phases with the link reversal factor, which is a smooth periodic phase. The symmetry in centered phases near zero follows.

On the second path first regard the four \(O_i\) as independent fixed rotations near the identity. Invert both a and v with O fixed. At \(a=0\), individual coordinate reflections also preserve the O-dependent gradient. Thus the derivative in any one O at the identity of the *constant two-leg* tensor has zero off-diagonal direction blocks. Each diagonal block is a symmetric color bilinear depending linearly and equivariantly on a single infinitesimal rotation. It vanishes. For example fixing one color x in both slots, the associated linear functional on the rotation axis is parallel to x by axial invariance, and must also be unchanged under replacing x by \(-x\). A half-turn reversing x gives zero. This accounts for the chain-rule term in the first angular derivative when \(O_i=\operatorname{Ad}(e^{-t a_i/2})\). The inversion argument here is needed only for jets at the joint origin, not for a product chart at nonzero angle.

Apply §4 with all slots arbitrary and \(m+q=4\). The bound is \(O_L(1)\). Taylor along the conserved external shifts and the collinear a segment of length \(O(s)\) proves \(O_L(s^{4-m-q})\) for \(m=2,3,\ m+q<4\). Use a lift of the independent momenta and the negative sum for the last label. If a wrap is necessary the scale is bounded below by a positive constant depending on the support multiple. This Taylor argument includes first derivatives in arbitrary angular directions at the evaluation point, by integrating the full second jet on the collinear segment. For transverse slots (8) contains this bound at \(\ell=s\) up to support constants. In particular **the first-jet argument is made on the bulk tensor**, before any external projection. For the fixed-column extension of the ordinary chart, the remaining change satisfies (10) and hence costs at most \(O_L(d^2)\) on two arbitrary slots. This completes the induction. There is no appeal to the quadratic field bound at order n while proving the angular cancellation at that order. At any fixed target order all applications of the induction require only finitely many jets of the lower orders.

## 7. Sharp deletion and the fourth loop

Start the last switch at \(s=4R\). Every mode with \(\rho_\infty<R\) has \(\rho<2R\) and remains closed. Interpolate the missing covariance weights linearly to one precisely on the desired set. Their support is between R and \(8R\) in Euclidean chord radius. All shifted active segments with external momenta \(O(R)\) have radii comparable to R, including those immediately outside a rectangular face. At zero angle the inverse on an active label is bounded by \(R^{-2}\). For the moment use size estimates only. Angular derivatives of this operation are justified in §9. At this scale (8) for \(q=0\) persists during this switch by induction on order, using the single-scale count of §4 with \(w\asymp R\) and the initial bound at \(4R\). The same is true of (10) for \(q=0\). For marked \(F_1\), the change of the field log uses a line in the switch and the same scale count. Hence the final two-leg bound is \(O_L(R^2)\) for arbitrary low polarizations. Translation gives the operator estimate in (1), including for complex mixtures by ordinary polarization and diagonal momentum blocks.

To pass to the ordinary log integral the high mean at \(u=0\) is zero, and its linear variation under a low wave vanishes because a high vector with that frequency does not exist. In NV (6) the remaining second variation of the mean pairs with the zero high gradient. Thus no tree term changes the result. In the scaled negative logarithm with low variable \(u=\lambda x\) the Hessian term is \(+\lambda^{2n}F_{n,R}''(0)\) in our convention.

At \(n=4\) the centered recursion uses the signed combination
\[
  2\dot F_4=\operatorname{Tr}\dot G\big(
       F_3''-F_1''G F_2''-F_2''G F_1''
                        +F_1''G F_1''G F_1''\big).
\]
The four angular derivatives on the vacuum require (8) for orders one through three, including the newly created pair of projected slots at each application of (7). The flux is
\[
 \partial_t\mathcal P_4=-\operatorname{div}h_3+
       \nabla\mathcal P_1\cdot h_3+
       \nabla\mathcal P_2\cdot h_2+
       \nabla\mathcal P_3\cdot h_1 .
\]
The velocities through \(h_3\) require (10) through order four, which uses bulk orders only through three. The divergence and each product are \(O_L(1)\), with the sign shown, and the fourth angular derivative divided by W is \(O_L(1)\). This gives the same \(O_L(d^2)\) angular and \(O_L(R^2)\) low-mode statements, with no isolated estimate on a single uncanceled four-loop vacuum graph.

## 8. Scope checks

* The bound on \(\nabla_a^4\mathcal P_4/W\) and its analogs concerns the full chart. Removing derivatives of j beyond a fixed polynomial can change the required pressure cancellation. The proof does not assert that the resulting truncation is accurate in the physical measure.
* Sharp partial opening throughout the flow would invalidate the momentum Taylor argument. The auxiliary smooth opening is used to bound the coefficients of the same final sharp covariance. Intermediate spectra and slice labels can differ. The extension on the grid floor prevents hidden poles in a shifted continuous inverse.
* The Fourier estimates are on symbols with fixed external waves. The two-leg operator norm follows without dimension loss. No such inference for general maximum-norm inputs of order three and above was made. For instance a fourth jet tested on two unit counting fields and two bounded fields calls for additional multiplier bounds or a separate averaging argument. A nonperturbative result requires a uniform estimate of the actual-law remainder and placement of the chart on the issued family.

## 9. Absolute sums with one location fixed

To handle more than two external fields, use a specific choice of the smooth extensions of §3. As before there is no growing-order estimate. The main point is to pay the volume count of the smallest ghost scale without charging inverse powers for all positions.

Use independent momenta \(p_1,\ldots,p_{m-1}\) with \(p_m=-\sum_{j<m}p_j\). Write \(\|\cdot\|_{\mathcal A}\) for the sum of absolute Fourier coefficients in those independent momenta, on the continuous torus or its grid. Discrete restriction cannot increase that norm, by periodization of the coefficients. For a translation-invariant m-linear tensor with normalized symbol as above, the discrete norm is its rooted absolute sum for the chosen color-direction components. Indeed set the last spatial location to zero. The other displacements index the Fourier coefficients. One may choose any root. Use a fixed finite sum over components, which costs only constants at fixed m.

Localize each arbitrary external label smoothly to \(\rho\le Cs\), with a cutoff equal to one on the stipulated support. Localize each transverse label to a dyadic annulus \(\delta\asymp\tau_i\le Cs\), and multiply by the transverse projection there, **after** any ambient derivatives. At radius comparable to d a bounded projection has bounded discrete norm since only boundedly many labels occur. In the continuous construction use §1's smooth extension on those modes. In this section an arbitrary test slot means an uncontracted Cartesian component before applying the input field, not a pointwise bounded but possibly irregular multiplier of that slot. Then the estimates (8) and (10) hold in the corresponding \(\mathcal A\)-norm. Use the discrete grid for (10) and for the last sharp step.

Here are the norm rules used to justify the extension.

1. Multiplication is submultiplicative. Substitution of affine labels with integer linear part, including a fixed grid shift, cannot increase the norm. Each character goes to a character times a phase. This includes restricting to a diagonal, adjoining a passive variable and evaluating a variable at a point. The indicator of zero sum of an integer combination of the discrete labels has norm at most one by normalized character averaging.
2. A smooth matrix on a frequency ball of radius w with derivatives of order j bounded by \(C_j M w^{-j}\) through a fixed sufficiently high order has norm \(O(M)\). In each fixed dimension integrate by parts to bound its Fourier coefficients by \(C_A M w^{D}(1+w|l|)^{-A}\), where D is the dimension and \(A>D\). The same bound holds with \(l-\nu\) in place of l for a real local modulation by \(\nu\). A finite partition handles unit scales. Dyadic cutoffs, the analytic symbols on their dyadic annuli, the bounded list of bumps at the grid floor, and derivatives of these all obey this rule with their indicated derivative costs. Thus a normalized segment at a prescribed scale costs its dyadic majorant. Insert smooth enlarged cutoffs equal to one on its support before using the affine substitution rule. No restriction to an arbitrary smaller frequency set is used.
3. Sharp rectangular bands at the last switch have discrete norm \(O_L(1)\). A contiguous interval in a cyclic group has Fourier coefficients bounded by \(C/(1+|l|)\) on centered representatives by the geometric sum. Apply this in each direction and use a difference of rectangles, with a bounded number of pieces for wraps. The non-indicator factors still have smooth dyadic bounds.

**One-loop routing.** Expand each site trace using smooth dyadic partitions on each inverse slot. For each assignment of dyadic labels choose a smallest slot, resolving ties by the order in the trace. Reroute the free grid label to that slot **before** extending the momenta of the external tests. This is an exact bijection for every set of grid arguments, including wraparounds. In the extension sum over that fixed free label with all other labels obtained by conserving shifts. Use this refinement in the proof of §3 as well. It gives an extension with the required derivative estimates, without assuming an off-grid symmetry of the unsymmetrized routing. At smallest scale \(\ell\), only \(O(W\ell^4)\) values of the free label can contribute because its cutoff now has no external dependence. Take the \(\mathcal A\) triangle inequality over those values. All other dyadic factors use rules 1 and 2. At fixed order the dyadic choices cost only \(O_L(1)\). The same procedure applies to the marked field determinant with its smallest active label. Reflection symmetrization of the extension is still allowed. Implement the reflection in ordinary periodic phases, with the link-reversal phases on the corresponding slots. These phases act by simultaneous reversal of the gradient at the evaluation point, preserving the transverse gain. A derivative on an external phase can lose the transversality of that slot at a cost of at most \(C/\ell\).

For precision about (5), use dyadic incoming, outgoing and external labels g, g' and p. The outgoing expression has norm \(O(\delta_{g'})\) on the assigned scales by the factor \(B_t^*(g')\). For the incoming bound, expand the divergence of the leading commutator by adding and subtracting the central site value. Each difference of that input is a local Fourier difference at g and has norm \(O(\delta_g)\) on its annulus. The other terms use \((z^*(p)-B_t^*(p))\Pi_t(p)\) of norm \(O(d)\) on a transverse annulus, or the corresponding ordinary divergence at the grid floor with the same bound. This is an exact algebraic split. The O(d) changes of the local coefficients have finite stencils. Use the better of the two bounds for the assigned scales. If a transverse frequency \(\tau\) were larger than a large constant times both assigned site scales, momentum conservation would make that piece identically zero, including on the supports of the differentiated cutoffs. Thus the cost after distributing the inverse slots is \(C/(\ell\vee\tau)\). For an arbitrary mark no external dyadic decomposition is needed. For a differentiated vertex or one of multiple degree use the local factorizations in §2 with rules 1–2. Every derivative of an internal cutoff costs at most \(C/\ell\). The open chains in (6) admit the same estimates with their labels fixed by external partial sums, starting at a zero output or a specified exceptional slot. Extra means use rule 1. In particular there is no count from summing a spatial translate of the marked finite term.

**Higher orders.** In (7) choose a dotted segment in every differentiated chain. Route the free grid variable on the actual dotted segment, including when external insertions subdivide an inverse. Its count \(O(Ww^4)\) is independent of all the external labels. All shifted segments with nonzero weight are on scales comparable to w. The factors in bare cubic vertices cost \(Cw\) in the norm. For this, subtract the joint zero of the finite Laurent polynomial at zero angle, telescope the monomials one variable at a time and use the local multipliers \(1-e^{ip_i}\) on the incident low supports. The constant-angle correction is \(O(d)\). The inverse bounds in §3 follow in the norm by rule 2 and the same argument.

At a child in (9) insert enlarged low and transverse localizers equal to one on the relevant supports. Apply its inductive norm estimate before composing with the affine incident labels. For a joining transverse slot, apply the adjacent end projector as in (9) **inside the child's norm**. The intervening segment retains a full projected inverse by idempotence, except at the extension floor where one uses arbitrary slots. Derivatives hitting that projector are priced as demotions in (9). This proves the same product inequalities for (8), (10). One can choose the extension of a tensor consistently at each step by forming its Taylor-coefficient expressions recursively with these fixed routes. Enlarged localizers in estimates merely multiply by one on the relevant support. The angular estimate of §6, a scalar assertion, therefore stays unchanged.

For \(m+q<4\) Taylor expansion uses a noninteger rescaling of the independent momenta. Here is the required detail. On a local patch write the higher jet with enlarged cutoff as \(\sum_l c_l e^{\mathrm i l\cdot k}\). After substitution \(k\mapsto t k,\ 0\le t\le1\), multiply by a local cutoff at scale s, supported where the enlarged cutoff is one on the entire segment. By rule 2 the resulting norm is bounded by \(C\sum_l|c_l|\), uniformly in t, because each local modulation has that bound. Multiplication by a component of k on this cutoff saves s by the same rule. At large s use a bounded partition of the independent momentum torus into local lifts. Choose the lift of the last momentum by conservation. Centering or undoing the external phase on a patch costs a bounded factor. Apply this to the Taylor expansion of the entire tensor with **arbitrary amplitudes** in §6, using the inductive bound with \(m+q=4\) and the already proved scalar constant and first jets. This yields \(O_L(s^{4-m-q})\) in the norm before applying any transverse projections. Fixed dyadic projections preserve this estimate.

A small detail for both Taylor arguments prevents circularity. Apply the jet bound for \(m+q=4\) in the periodic, uncentered phases. The three-field value at zero still vanishes. For two fields the momentum derivative of the uncentered symbol at zero is the derivative of the external link phases applied to the zero tensor because the centered first derivative vanishes there. This costs \(O_L(s^2)\), sufficient. The angular first derivative at the joint origin vanishes exactly. Thus one need not use a highest derivative of the centered tensor before establishing its lower jets.

**Sharp terminal masks.** At the last step write the zero-field segment weight as
\[
      (1-\theta)\chi_{4R}+\theta\,1_{\rho_\infty\ge R},
             \qquad 0\le\theta\le1 .
\]
The dotted weight is \(1_{\rho_\infty\ge R}-\chi_{4R}\), supported on \(R\le\rho\le8R\), independently of the external labels under the dotted routing. The number of dotted grid terms is \(O(WR^4)\). Restrict all other active factors to enlarged smooth annuli about R and use rule 3 on the sharp part of the weights, including after every shifted-label substitution. The marked \(F_1\) change can be obtained by differentiating its inverse-chain expansion on the same switch. In particular one never bounds the norm of a sharp indicator after a continuous momentum derivative. This proves the asserted discrete estimates across the terminal switch by the induction of §7. Projection of an original low input to \(\rho_\infty<R\) also costs \(O_L(1)\), as does projection to any rectangular subband. If a sharp high edge \(P_H D^{-1}\), \(D=\rho^2\), is used in the stationary trees of NV (6), its label is a sum of prescribed low momenta and its cost there is \(O_L(R^{-2})\) by the enlarged annulus and rules 1–3.

For final sharp cutoffs \(1/4<R\le8\) one may instead start with no open modes at 8 and interpolate each desired field multiplier from zero to its endpoint. All active lines have radius bounded below by a fixed positive number. The same single-scale arguments work, including for the empty active space. In the latter case the only field-dependent contributions are the bare action and the negative log Jacobian at one loop.

In particular for \(h+q\le4\) one can use the simpler bound
\[
     C_L s^{4-h-q}\prod_{i\in I}\tau_i^{-1}.                       \tag{15}
\]
For \(h+q\ge4\) replace the initial power of s by the same power of d. The rooted norm gives the usual Schur test with two counting-unit arguments and all other amplitudes in maximum norm. Logarithmically many dyadic pieces can be summed at each fixed order, provided each insertion paid at its own scale has the corresponding amplitude bound. Assuming merely a uniform value at the largest scale would not justify replacing every \(\tau_i\) by s.

**Angular jets at the last switch.** In the last switch keep the rectangular masks fixed. Differentiate the inverse chains in a, using the moving slice on both sides of the inverse as in (9). Every derivative of an end projector costs \(O_L(R^{-1})\) and can demote that end, charged to its child by (9). In (10) the corresponding cost including demotion is \(O_L(d^{-1})\) relative to the child's bound. Differentiate the marked \(F_1\) change in the same way, always leaving at least one line in the changed support. The zero-field interpolation may use the angular family \(Q=S''_{\rm act}(0)\) itself in \(P=(\chi^{-1}-1)Q\) before the angular differentiation. Ranks and masks are independent of a. This proves (8) and (10) in the discrete norm after the switch for all angular jets at the origin, without a momentum derivative of a sharp weight.

For the product coordinates use the endpoint of the second path and substitute \(v_i=O_i u_i\). This is orthogonal at fixed angle, maps the ordinary transverse plane onto the needed plane, respects the frequency masks and gives exactly \(e^{u_i}e^{a_i}\). A derivative landing on an external \(O_i\) can demote one transverse leg to arbitrary. In (8) this costs at most \(C/\ell\), and in (10) at most \(C/d\). On the actual plane the changed angular columns differ by tangent columns after the change of basis. For angular derivatives with external fields take this parameterization for the whole product family. The ambient extension may use the projected angular derivative of the chosen parameterization, as in (4). All restricted derivatives used in the product field then agree. No external test of a density obtained by varying the literal pinned Jacobian off this plane is needed.

**GAP.** The statements concern coefficients at fixed orders. An estimate on the actual conditional integrals must also control the determinant and action remainders, the successive integrations at fixed real cutoffs, and the probability of the chart under the full Wilson law.
