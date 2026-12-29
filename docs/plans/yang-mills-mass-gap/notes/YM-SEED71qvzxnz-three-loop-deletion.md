# YM-SEED71qvzxnz. Three-loop deletion by two nested shell integrations

## Result and scope

Use the local finite Wilson coefficients of SEED71qvzxnc (NC), SEED71qvzxnl (NL), and SEED71qvzxna (NA), on four-dimensional tori with periods in \([b,2b]\). Write \(W=\prod N_i, d=1/b, L=\log(2b)\), \(\delta_p=\max(d,\rho_p)\) with \(\rho_p^2=\sum_i|1-e^{ip_i}|^2\) and \(\rho_\infty\le\rho\le 2\rho_\infty\) as there. The full slice V consists of nonconstant ordinary divergence-free link arrays. Let \(H=V\cap\{\rho_\infty\ge R\}\) in Fourier notation, with \(d\le R\ll1\). The determinant j is the log of the **full** chart Jacobian extended as in NC (3). At the angular origin use additive field coordinates \(U_e=e^{u_e}\) and the price \(S=\sum_f(1-\operatorname{Re}U_f)\). A subscript L allows fixed powers of L.

Write \(C_H\) for the **extensive** third loop in the positive log integral, the coefficient of \(\varepsilon^2\) with \(\varepsilon=t^{-1}=\lambda^2\). Use the Legendre definition in §1. Its constant and two-low-mark evaluations agree with the ordinary high integral. Let \(C_{\rm prod}(a)\) be the corresponding full-V coefficient with the true product coordinates \(e^{v_e}e^{a_i}\) and genuine Jacobian. For \(h_x=W^{-1/2}e^{ikx}c\) and \(\rho_\infty(k)<R\), the proposed estimate is
\[
 \left| C_H''(0)[h,\bar h]-
      W^{-1}\nabla_a^2 C_{\rm prod}(0)[c,\bar c]\right|
              \lesssim_L R+d+\rho_k,\qquad |c|\le1.              \tag{1}
\]
The proof uses the finite-grid one-loop parity and two-loop constant estimates of NA §4, NC §§2–3, the product-to-additive velocity of NC §2, and the Jacobian complement form of SEED71qvzxmj (MJ) §1. The full product three-loop Hessian is **not** assumed zero. A bound on it for real collinear tuples supplies the missing constant by color symmetry. No higher uniform Taylor remainder or true-law estimate is made here. **Conjectured**, conditional on these local paper **Source-claims**. Equations (1)–(13) use only the underlying results through NC and NA with the indicated inputs. Sections 8–10 record additional ways of checking the ordinary angular derivative and the two exceptional-slot changes of the companion SEED71qvzxny. They are not used in the proof of (1).

## Evidence

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 782446139:"$N/YM-SEED71qvzxna-two-shell-curvature.md"
git show 782446139:"$N/YM-SEED71qvzxnc-two-loop-momentum.md"
git show 782446139:"$N/YM-SEED71qvzxnl-quadratic-cutoff.md"
~~~

### 1. The log and the two flow equations

On V introduce a nonnegative translation-invariant quadratic regulator P independent of u. Inactive modes can equivalently be taken out of V throughout a stage. All formulas are germs at zero on a fixed lattice. Near u choose a source J on the active space so the normalized v expectation in
\[
 I=(2\pi\varepsilon)^{-\dim V/2}\int_V
  \exp\{-[S(u+v)+\langle v,Pv\rangle/2-\langle J,v\rangle]/\varepsilon
                                                   +j(u+v)\}\,dv
\]
is zero. Use active dimension in the prefactor. A sufficiently small fixed ball suffices, and all identities below are through finite asymptotic coefficients. Existence of the source jets follows by expanding at \(J=S'_V(u)\), scaling \(v=\sqrt\varepsilon Y\), and solving successive integer powers for J. The derivative of the mean in J at leading order is the positive inverse \(G=(S''(u)|_V+P)^{-1}\), extended by zero. Boundary terms are exponentially small at fixed lattice. Equivalently use the exact centered source on the ball by the positive covariance derivative and the local Laplace expansion. Distinguish this source J from any chart determinant.

Put
\[
 \Gamma=-\varepsilon\log I=S+\varepsilon D-\varepsilon^2 B-
                    \varepsilon^3 C+O(\varepsilon^4).
\]
The coefficients through B are
\[
 \begin{split}
 D&=\tfrac12\log\det(S''|_V+P)-j,\\
 B&=\tfrac12 j'':G-\tfrac18 S^{(4)}:G^{\otimes2}
           +\tfrac1{12}(S^{(3)}\otimes S^{(3)}):G^{\otimes3}.
 \end{split}                                                       \tag{2}
\]
The last term has three cross lines. Indeed the first source correction is \(J_1=S^{(3)}:G/2-j'\) on V, so the order-\(\sqrt\varepsilon\) vertex is the Wick-ordered negative cubic. This formula agrees with NC even when the active space is not all V. For an alternative expression set, for \(r=1,2,3,4\),
\[
 T_r(Y)=j^{(r)}[Y^r]/r!- S^{(r+2)}[Y^{r+2}]/(r+2)!
                                      +{\bf1}_{r=1} J_1\cdot Y .
\]
With Gaussian cumulants \(\kappa\) at G,
\[
 C=E T_4+\kappa(T_1,T_3)+\tfrac12\kappa(T_2,T_2)
      +\tfrac12\kappa(T_1,T_1,T_2)+\tfrac1{24}\kappa(T_1,T_1,T_1,T_1).
                                                                    \tag{3}
\]
The term \(J_2\cdot Y\) could be added to \(T_3\) with zero effect by Wick ordering of \(T_1\). These formulas also show continuity as the covariance on a block goes to zero, apart from a u-independent log determinant constant in D.

At constant u the source is zero by translation. At zero its first derivatives for an external low pair of frequencies \(k,-k\) are zero whenever these frequencies are absent from the active space. The mixed derivative also vanishes by translation. Hence the two marks on C in (1) use exactly the ordinary log integral. For a scaled low variable \(u=\lambda x\) their contribution to the **negative** log Hessian is \(-\lambda^6 C_H''(0)\). At intermediate stages higher marked coefficients must use the centered source.

In an active direction, up to the exponentially small fixed-box boundary term, differentiation and integration by parts give \(\Gamma'_V=J\). Differentiating centering gives
\[
 (\Gamma''|_V+P)E(vv^*)=\varepsilon I.
\]
For example shift the variable to \(z=u+v\), holding the integration variable z fixed when differentiating the mean \(E z_V=u_V\). A dot will denote changing the regulator alone. Thus
\[
   \dot\Gamma=\tfrac\varepsilon2\operatorname{Tr}
                          ((\Gamma''|_V+P)^{-1}\dot P).
\]
Expand the inverse using \(\dot G=-G\dot P G\). With all internal arguments compressed by the covariances one gets the exact identities
\[
 \boxed{\quad \dot B=-\tfrac12\operatorname{Tr}(\dot G D''),\qquad
      \dot C=\tfrac12\operatorname{Tr}\big(\dot G
                                [B''+D'' G D'']\big).\quad}         \tag{4}
\]
The second term accounts for the two consecutive one-loop insertions. Dropping it or using the ordinary uncentered B on an active external leg would change the answer.

Start with no active field, where B and C are zero. Add modes in decreasing dyadic shells in \(\rho_\infty\), with R an exact shell boundary. Shell widths can differ by bounded factors. For a shell at w, retain all modes above the shell, leave lower modes inactive, and on the new shell insert \(P=(\theta^{-1}-1)\rho_p^2 I\) for \(0<\theta\le1\). At zero field G there is \(\theta P_\perp(p)/\rho_p^2\) and \(\dot G=P_\perp(p)/\rho_p^2\) for the derivative in \(\theta\). Here \(P_\perp\) is the ordinary transverse projector. For general u the inverse is differentiated before setting u to zero. The derivatives of \(\dot G\) are products from the usual differentiated inverse with exactly one segment dotted. In fact at zero all undotted segments have either zero weight or a weight in \([0,1]\) multiplying the free propagator. All estimates are uniform down to \(\theta=0\), and the omitted additive constant in D is never differentiated in u. Continue to the bottom nonzero modes when comparing to the full V. An upper shell truncated by the top of the spectrum causes no extra loss.

### 2. Symbol estimates and the chart inverse

In intermediate tensor estimates use unnormalized waves of amplitude at most one with total frequency zero and divide the extensive coefficient by W. This is also the convention with two normalized waves and the other waves unnormalized. Each free trace index uses the normalized grid average. All shifted wave components are understood on the periodic Fourier torus. Put \(u_*=\max(d,\rho_k)\).

At stage s, let external momenta of a trace in (4) have radii \(O(s)\). Route them around the trace starting at the dotted segment q. Every active segment is at least s up to fixed factors and at most \(Cs\), since it is an external shift of q. A propagator with j insertions of ordinary u marks costs \(O(s^{-2-j})\) on those slots, also for a dotted one. Indeed one mark in an action Hessian costs \(O(s)\) from the zero of the bare cubic at joint zero. Two or more marks in one vertex cost a constant. The dotted q sum has mass \(O(s^4)\). For changes of arguments by \(O(u_*)\) the smooth cost is a relative \(O(u_*/s)\) in these majorants. A moving sharp support boundary requires one shifted index in a layer of width \(O(u_*)\) at scale s, of normalized count \(O(u_*s^3)\), by counting the four rectangular faces in each sign and their neighbors. Bound both endpoint values there. If \(u_*\) is comparable to s the size bounds suffice. A symbol derivative never acts on the sharp indicator.

The legs of a differentiated \(D''\) or \(B''\) touched by the propagators flanking that insertion are transverse, since every incident inverse begins and ends in the ordinary projected space. One may write their amplitudes as projections of coordinate directions with bounded scalar coefficients using the adjacent matrix entries. Derivatives of these projections at scale s cost \(O(1/s)\). No transversality of the two original low tests is needed in the argument below.

Here is a detail relevant when the number of Jacobian marks exceeds four. At zero fixed product angle the ambient extension (NC (3)) has MJ (3) complement
\[
   I+P_c\{C(v)-I+\operatorname{ad}(v)B_0\}P_c,
   \qquad C(v)=(\operatorname{ad}(v)/2)\coth(\operatorname{ad}(v)/2),
\]
on the sum of gradients and constants, with \(P_c\) the orthogonal projection there. Include the local \(\sum\log\det L_v\) separately. In the complement traces an insertion with at least two marks has bounded symbol. A one-mark insertion of a transverse wave h at momentum p from complement frequency g to \(g'=g+p\) costs
\[
                 C/\max(\delta_g,\delta_{g'}).                    \tag{5}
\]
Indeed the ordinary cost is \(C/\delta_g\). At nonzero endpoints write \(\sigma_i(g)=1-e^{ig_i}\). On unit gradient columns the contraction has, up to fixed scalars and color brackets, numerator
\(\sum_i\bar\sigma_i(g')(1+e^{ig_i})h_i\) and denominator \(\rho_g\rho_{g'}\). The identity
\[
 \bar\sigma_i(g')(1+e^{ig_i})
    -e^{-ip_i}\bar\sigma_i(g)(1+e^{ig'_i})
                            =2\bar\sigma_i(p)
\]
gives the second bound by \(\sum_i\bar\sigma_i(p)h_i=0\). For g zero the actual constant extractor in \(B_0\) is bounded. For \(g'=0\) use the first bound. A zero-to-zero block is also bounded. This proves (5) including the column convention. Arbitrary marks without transversality use just \(C/\delta_g\).

Let a denote the minimum floored radius among the complement frequencies in such a trace, distinct from the angle notation. At any fixed set of external momenta the frequencies are translates of one grid variable. Thus \(\Pr(a\le v)\le C v^4\) for \(v\ge d\). Each distinguished transverse input at radius comparable with s can be priced by \(C/(a\vee s)\), and every other input by \(C/a\). A vertex with several inputs also obeys the product bound after changing the constant, since its symbol is bounded. Distinguished inputs at a second scale \(w\le s\) similarly cost \(C/(a\vee w)\). At smooth nonzero frequencies a momentum derivative of such products costs one further inverse a, plus the cost of varying input projections at their own scales. This follows directly from the two formulas for (5), using the better formula at each point while maintaining transversality along the interpolation. Other projection matrices have derivatives of order at most the inverse radius. On \(a\lesssim u_*\) bound the two actual endpoint sums separately over the union of small translated balls. It has the same estimates as the derivative rule times \(C u_*\) whenever the derivative majorant is summable, since the endpoint minimum on this union is \(O(u_*)\). Thus constant-frequency changes of the complement are included without interpolating through its exceptional zero block.

### 3. One-loop bounds at a partially added shell

Write \(D_l\) for the normalized symbol of \(D^{(2+l)}\) at stage s. Its two distinguished legs are transverse at radii comparable to s and the other l legs have radii at most \(Cs\). The two transverse amplitudes can be coordinate projections from §2. For 0 through 3 further marks use arbitrary bounded fixed amplitudes. For 4 further marks take two of those four transverse at comparable radii w with \(d\le w\lesssim s\), allowing projected amplitudes at that scale. In applications \(w\le s\) up to the choice of dyadic labels. Compare arguments displaced by \(O(u_*)\), preserving the momentum sum, with \(u_*\lesssim s\) and, in the last case, \(u_*\lesssim w\). Then
\[
 \begin{array}{c|ccccc}
 l&0&1&2&3&4\\ \hline
 |D_l|\ /\ O_L(1)&s^2&s&1&s^{-1}&s^{-2}\\
 |\Delta D_l|\ /\ O_L(u_*)&1&1&s^{-1}&s^{-2}&s^{-2}w^{-1}.
 \end{array}                                                        \tag{6}
\]
The notation means an upper bound in each entry. In particular for \(l\le2\) the size row holds without any transversality.

Here are details on the uniformity of this table.

* For \(l=0,1\) use NA §4 (11) on the direct determinant before stationary substitution, allowing all the external momenta in a fixed multiple of the cutoff. Its proof uses cancellation at zero in degree two and additive reflection in degrees two and three, restoring the fixed columns after reflection. Partial weight on the new action shell changes the result by at most \(O_L(s^{2-l})\). Indeed each changed term has a line on that shell and hence all its active lines have radii comparable to s. The Jacobian is unchanged.
* Write \(m=2+l\). In the action determinant, on a shell h of maximum internal radius, \(h\gtrsim s\), all retained radii are comparable with h. A cycle with n vertices, of which a single mark occurs at v vertices, costs \(O(h^{4-2n+v})\) after summation, since each single-mark action vertex gains h. Use \(2n-v\le m\). This proves the other size bounds by dyadic summation. For fixed input amplitudes a smooth change costs a factor \(O(u_*/h)\) in this majorant. For a sharp boundary change use §2 at \(h\asymp s\), since only then can a shifted slot cross the new shell. Take all frequencies above a fixed small scale as **one** top shell, so no cutoff lies at the maximum chord radius. Summing gives \(O_L(u_*\max(1,s^{3-m}))\).
* For Jacobian traces with \(l=0,1\), use the raw \(a^{-m}\) majorant of §2. One extra inverse for a momentum change is summable up to logs. For \(l=2,3\) use \(a^{-l}(a\vee s)^{-2}\), which averages to \(O_L(s^{2-l})\). One more inverse a costs at most \(O_L(s^{1-l})\) after averaging, including the case \(l=3\) at the logarithmic endpoint. At \(l=4\) use
\[
           a^{-2}(a\vee w)^{-2}(a\vee s)^{-2}.
\]
Its average is \(O_L(s^{-2})\), and the average with one further inverse a is \(O_L(s^{-2}/w)\), by splitting at w and s. This is why it matters that the two further legs at scale w are both flanked by covariances. A raw six-inverse bound would lose powers at the grid floor. The local single-link determinant terms have bounded symbols and smooth derivatives.
* Changes of the projected input amplitudes in degrees two and three can be taken **after** comparing the symbols with arguments frozen in amplitude. Multilinearity and the size of the entire D then cost \(O_L((u_*/s)s^{2-l})\), within (6). In degrees four to six, maintain distinguished transversality during the comparison. The relevant projections cost one further inverse s, or one inverse w on the two additional transverse legs in degree six. These costs fit the preceding majorants. When \(u_*\) is comparable to a distinguished scale where interpolation is needed, use the size bounds at both endpoints. This proves (6), also at exceptional zero frequencies of the chart inverse by §2.

### 4. Recover the two-loop insertions from larger shells

Now let \(B_j\) be the normalized symbol of \(B^{(2+j)}\) at a stage with shell w, including arbitrary partial weight. All its external radii are \(O(w)\), and \(0\le j\le2\). For \(j=2\) require two of the inputs to be transverse with radii comparable to w as in (6). We need
\[
       |B_j|\lesssim_L w^{1-j},\qquad
       |\Delta B_j|\lesssim_L u_* w^{-j},\quad u_*\lesssim w.       \tag{7}
\]
Here too \(\Delta\) is a displacement of arguments by \(O(u_*)\), retaining total momentum. The proof of the size bound actually gives \(O_L(1)\) for \(B_2\).

Integrate the first formula in (4) from no active field to the given stage. The integration involves shells \(s\gtrsim w\), with the final shell integrated partially. In the trace differentiated \(m=2+j\) times let l of the marks hit \(D''\), leaving \(m-l\) for \(\dot G\). The open D legs are at the **ends** of the differentiated dotted chain and have transverse radii comparable to s. The contribution on one shell is bounded by
\[
           O_L(s^4 s^{-2-m+l}s^{2-l})=O_L(s^{2-j}).               \tag{8}
\]
For a displacement of arguments, the change of the chain, including moving sharp supports, costs a factor \(O(u_*/s)\) here. The change of D from (6) costs instead \(O_L(u_*s^{-j})\) in the whole contribution when \(l=0\), \(O_L(u_*s^{1-j})\) for \(1\le l\le3\), and \(O_L(u_*/w)\) when \(l=4\), which forces \(j=2\). In the latter case all four input legs of B occur on D, so both w-scale transverse tests are present. If \(j=2\) and an amplitude at w also varies in any other term, the extra cost is \(O(u_*/w)\) times (8). For \(j=0,1\) use fixed amplitudes first. Thus summation gives the difference row of (7) with fixed amplitudes and also handles transverse projections at w for \(j=2\).

The size row follows directly for \(j=1,2\). For \(j=0\) first compare with the zero external momenta at the same stage, taking displacement \(O(w)\) **at fixed amplitudes**. No transversality of those two external inputs was used in the difference proof. To compare the zero-momentum value against its full V value, complete all shells below the current stage at cost \(O_L(w^2)\) by (8) at zero momentum. The full additive Hessian per site is \(O_L(d)\) by NC (8). Hence \(|B_0|\lesssim_L d+w\lesssim_L w\). Finally changes of the two projected inputs at w for \(j=0,1\) cost \(O(u_*/w)\) times the now proven size row, which completes (7). In particular no assumption on a two-loop tensor at a displaced active background has entered.

### 5. Delete and shift at three loops

Differentiate the second trace of (4) twice with external \(k,-k\), keeping the dotted segment as the base summation variable. For a shell \(w\gtrsim R\), let j marks hit \(B''\). Its term costs
\[
             O_L(w^4 w^{-2-(2-j)} w^{1-j})=O_L(w).
\]
Its difference from the same term at zero external momentum costs \(O_L(u_*)\) by (7) and the relative \(O(u_*/w)\) estimate on the inverse chain. Within the trace, marks on either side of an inserted tensor transfer frequencies shifted by at most \(O(u_*)\). For a support change bound the whole term on the exceptional layer by its size estimate times the layer fraction. When the active sets agree, all arguments sent to (7) satisfy its hypotheses.

For the second term with \(D'' G D''\), distribute two marks among its four factors. If \(l_1,l_2\) hit the D insertions, the term costs
\[
          O_L(w^4 w^{-4-2+l_1+l_2} w^{4-l_1-l_2})=O_L(w^2).
\]
Its difference costs \(O_L(u_*)\), since the largest loss relative to the displayed majorants is \(O_L(u_*/w^2)\) on an undifferentiated \(D''\) by (6). All changes of the projections at the D legs are included in that table.

Sum the differences from the top to R. Then at zero external momentum only, sum the omitted shell sizes from R down to the grid floor. If \(C_{\rm fix}(a)\) is the full V coefficient in additive coordinates with the ambient angular columns of NC (3), the result is
\[
        \left|C_H''(0)[h,\bar h]-
               W^{-1}\nabla_a^2 C_{\rm fix}(0)[c,\bar c]\right|
                   \lesssim_L u_*+R.                              \tag{9}
\]
The regulator is gone from both end values. The proof estimates sharp deletions by integrating actual covariance weights, while all chart frequencies have remained in every stage.

### 6. Pass to product coordinates

There are two corrections. The genuine angle velocity changes the finite coefficient. Even after that change, the constant columns of the ambient extension require attention.

#### 6a. The second angular flux

Use the full V with the interpolation
\[
       F_s(a,v)_e=e^{v_e+s a_i}e^{(1-s)a_i},\qquad 0\le s\le1 .
\]
Here s is a chart parameter. Use the genuine full Jacobian \(J_s\) and put
\(\mathscr D_s=J_s(a,0)/\sqrt{\det Q_s}\) with \(Q_s\) the action Hessian in v at zero. Denote the **extensive** log coefficients by \(\mathscr B_s,\mathscr C_s\) at orders \(\varepsilon,\varepsilon^2\). They agree with the centered-source convention because translations force zero mean on the nonconstant slice. Let \(h(a,v)\) be the angular component of the preimage of \(\partial_s F_s\) in NC (6) using the mean-zero site section. Its normalized angular flux is the expectation
\[
           E_{\varepsilon,s}h=\varepsilon f_1+
                                  \varepsilon^2 f_2+O_b(\varepsilon^3).
\]
Both the degree-zero and degree-one terms in v of h vanish. Subtracting the site velocity at the pin for the pinned convention adds a commutator with a which averages to zero by translation equivariance and the mean-zero convention. This holds in a neighborhood before differentiating in a.

The logarithmic form of the coordinate divergence gives, on collinear a,
\[
 \begin{split}
 \partial_s\mathscr B_s&=\operatorname{div}_a f_1+
                                \nabla_a\log\mathscr D_s\cdot f_1,\\
 \partial_s\mathscr C_s&=\operatorname{div}_a f_2+
                                \nabla_a\log\mathscr D_s\cdot f_2+
                                \nabla_a\mathscr B_s\cdot f_1 .
 \end{split}                                                        \tag{10}
\]
Indeed the derivative of the unnormalized density is the positive divergence of the density times the velocity preimage. Integrating the compact gauge variables and a small fixed ball in V leaves just the angular divergence up to exponentially small boundary errors. Dividing by the integral gives \(\operatorname{div} E h+\nabla\log I\cdot E h\). The constant action \(S(F_s(a,0))\) has zero angular gradient at each collinear tuple, so the pole in \(\nabla\log I\) contributes zero on that set. Divergence uses all twelve angles **before** restriction. Subsequent derivatives of (10) will be along a collinear line through the origin. The finite-box Laplace expansion justifying these operations is the one in NC §2 carried one order further.

At the origin, \(f_1=f_2=0\) since \(\partial_s F_s(0,v)\) vanishes identically. Both scalar gradients on the right vanish by simultaneous rotations. The zero-angle estimates we use are
\[
 \|\nabla f_1\|\lesssim1,\qquad
 \|\nabla^3 f_1\|\lesssim b,\qquad
 \|\nabla^2\log\mathscr D_s\|\lesssim_L b^2,\qquad
             W^{-1}\|\nabla^2\mathscr B_s\|\lesssim_L d .            \tag{11}
\]
Here are the additional checks for (11). The \(f_1\) formula of NC §2 is an average with one covariance and the degree-two angular velocity. At the origin the latter vanishes. Its first a derivative costs at most \(C/\rho_p\) per opposite pair. Differentiating twice more, including changes of the covariance, costs at most two further inverse powers of \(\rho_p\). Thus the third derivative costs \(C\langle\rho_p^{-5}\rangle_{p\ne0}=O(b)\), with the normalized sum convention. In the flat determinant ratio, parallel derivatives along collinear lines can be computed at the ordinary product end by the leading flux identity. Its second derivative at zero costs \(O_L(b^2)\) by the shifted flat determinant formula R162 with its smooth angular factors. To see the logarithmic version, remove a ball of radius \(O(d)\) from the periodic log symbol, compare the second derivative on symmetric grid cells by a fourth-derivative bound \(C\rho_p^{-4}\) outside that ball, and restore the ball at normalized cost \(O(d^2)\). The integral of the second derivative is zero by periodicity and the vanishing small-sphere boundary flux.

At the true additive end compare the two-loop coefficient with NC (8) as in NC §2. The changed angular column forces one slot to frequency zero in a trace with at most two slots. Its contribution to the per-site quadratic contraction is bounded by \(C W^{-1}\langle \rho_p^{-3}\rangle_{p\ne0}\). Two angle derivatives add at most \(C b^2\) in this majorant, by blockwise inversion. This gives \(O(b^2/W)\) for the correction to the normalized Hessian. Now use the first line of (10) twice differentiated on a collinear line, with the first three bounds. This controls variation on the whole interval by \(O_L(b^2/W)\) after normalization. Scalar color blocks extend the collinear Hessian bound to all tuples.

We claim
\[
              \|\nabla f_2\|\lesssim_L b,\qquad
              \|\nabla^3 f_2\|\lesssim_L b^3.                       \tag{12}
\]
Write \(h_l,j_l,s_l\) for the homogeneous v terms with their Taylor factorials in h, \(\log J_s\), and the action. Use \(Y\sim N(0,G_s)\), \(G_s=Q_s^{-1}\). Linear terms in the two scalars vanish by translation. Expansion of the normalized expectation gives
\[
 f_2= E h_4-E(h_3s_3)+
            \operatorname{Cov}(h_2,j_2-s_4+s_3^2/2),               \tag{13}
\]
where every polynomial is evaluated on Y. The covariance is essential because j and the action are extensive.

Here are the bounds for one angular derivative. It must hit the angular velocity. In Fourier variables of amplitude one a degree-l coefficient of \(\nabla_a h_l\) has total frequency zero and costs a finite sum of products of at most \(l-1\) inverse radii at partial sums of its arguments. An exact zero in such a product has cost one. To verify this, solve (6) of NC degree by degree, multiplying a lower-degree velocity by a positive-degree local variation in one column and applying the inverse at the output frequency. Each step adds at least one v factor and a bounded local symbol. At nonzero p, the inverse at the origin costs \(C/\rho_p\) on the unscaled site component and C on the transverse component. At zero the angular equation has a bounded inverse, and there is no constant site or slice variable. The final angular extraction is a **site average**. The very first derivative in a can be put on the local velocity numerator, since it vanishes identically at zero. This proves the indicated count. Up to two further angle derivatives cost at most \(C b\) each on these majorants, also when landing on a covariance, a chart inverse in a determinant, or a local action vertex. For the inverse use the scaled site norm \(\rho_p|\xi|+|w|\) and the inverse rule of NC §2. For the covariance use \(G_s=O(\rho_p^{-2})\), \(Q'_s=O(\rho_p)\), \(Q_s''=O(1)\) at zero. On a whole cubic a derivative can lose its joint low-frequency gain at cost at most b, since the incident slice frequencies are nonzero.

The three contractions have the following counts. Use unnormalized waves for symbols and normalized grid averages for free loops. For example a site-average homogeneous l-vertex on unitary Fourier entries carries \(W^{-l/2}\) times the zero-total-frequency indicator. An extensive homogeneous vertex carries \(W^{1-l/2}\).

* In \(E h_4\) the inputs are \(p,-p,q,-q\). Up to constants the summand is bounded by
\[
   \delta_p^{-2}\delta_q^{-2}
       \left(1+\sum_{\nu=p,q,p+q,p-q}{\bf1}_{\nu\ne0}\rho_\nu^{-3}\right).
\]
Indeed the three possible inverse factors are bounded by a constant times the largest cubed. The independent p and q sums cost \(O_L(b)\) by the inverse-fifth sum for a repeated momentum. For the shifted terms, fix \(\nu=p\pm q\) and bound the remaining convolution of two inverse squares by \(O(L)\) by Cauchy–Schwarz. The outer inverse cube is integrable.
* In \(E(h_3 s_3)\) all three lines must be cross lines since an internal pairing would leave a zero-frequency slice input. For the three radii of \(p,q,p+q\), write a for the smallest and H for the largest, with the other large one comparable to H. The three covariances, the two velocity inverse slots and the cubic give at most \(C a^{-4}H^{-3}\). Summing over the possible ordered extreme slots costs \(O(L)\), since each distinct pair of slots is independent uniform before any ordering or nonzero restriction.
* For a scalar component \(h_2(Y)=\langle Y,A Y\rangle\), evaluate the covariance in (13) by Gaussian differentiation in the direction \(2G_s A G_s\). This is a translation-invariant covariance variation on V. The result is \(2\operatorname{Tr}(A G_s \mathcal M_s G_s)\), where
\[
 \mathcal M_s=\tfrac12 j''-\tfrac14 S^{(4)}:G_s+
             \tfrac14 (S^{(3)}\otimes S^{(3)}):G_s^{\otimes2}
\]
on transverse inputs, all jets taken in the moving chart. The last term has two cross lines. Internal single-vertex traces contributing to the paired cubics vanish for every translation-invariant covariance in this variation, by the missing zero mode. The matrix \(\mathcal M_s(p)\) is bounded uniformly at \(a=0\). The Jacobian trace has at most two inverse-gradient slots and the quartic one covariance, with uniformly bounded normalized averages. In the cubic pair, internal momenta q and \(q+p\) have maximum radius at least a constant times \(\rho_p\), so the two whole cubic gains leave at most the sum of their inverse squares. The same majorant with cost \(C b^j\) holds after \(j\le2\) angular derivatives. The coefficient of the first differentiated A carries \(W^{-1}\) from the angular average and one inverse radius. The outer trace is consequently bounded by \(C\langle\delta_p^{-5}\rangle\lesssim b\).

These estimates, paying \(b^2\) for two additional derivatives, prove (12). Applying two collinear derivatives to the second line of (10) and dividing by W now costs
\[
               O_L\big((b^3+b^2 b)/W+d\big)=O_L(d).
\]
The last term d comes from the two-loop gradient times the first angular flux. Integrating in s compares \(C_{\rm prod}\) with the **true** additive chart to this accuracy.

#### 6b. Restore the prescribed constant columns

At the additive end interpolate the log Jacobian linearly from its genuine value to the fixed-column extension, writing \(\Delta j=j_{\rm fix}-j_{\rm true}\). The constant columns change from \(L_{a+v}f\) to \(\operatorname{Ad}(e^{a+v})f\). All other columns agree. For the extensive log integral the derivative in this interpolation is \(E\Delta j\). Its order-\(\varepsilon^2\) coefficient divided by W has formula (13) with \(h_l\) replaced by the degree-l part of \(\Delta j/W\). The constant part has no effect on a normalized expectation at this order, and the linear part vanishes by translation.

For each \(l=2,3,4\) these new vertex symbols obey the same partial-sum bounds as the first angular derivative of \(h_l\), with an extra factor \(1/W\). Indeed the trace expansion of a logarithmic determinant difference contains at least one changed constant column or an inverse difference on the constant block. At v zero the constant and nonconstant frequency blocks are separate for every constant a. The changed slot therefore fixes one frequency to zero, leaving no free trace sum. The remaining at most \(l-1\) inverse slots have frequencies given by the successive partial sums around that trace and cost at most one inverse radius each, with exact zeros bounded. Dividing by W supplies the stated extra factor. Two a derivatives can cost at most \(C b^2\) beyond this bound. The other determinant in the covariance is an interpolated log and still obeys the raw two-slot estimate used for \(\mathcal M_s\). Hence (13) and the preceding counts give \(O_L(b^3/W)=O_L(d)\) for the per-site Hessian change. This argument includes the angle dependence of the changed columns, including the zero block itself.

At zero all real angular Hessian color blocks are scalar by simultaneous color rotations. Testing real tuples of the form \(c_i=r_i n\) with fixed unit color n and arbitrary real direction amplitudes \(r_i\) controls the symmetric matrix in the four direction indices. Polarization and complexification give the same operator bound on all direction-color tuples. Combining the two chart comparisons with (9) proves (1) subject to the stated lower-order inputs.

### 7. What still has to be bounded

The only three-loop constant needed in this coefficient argument is
\[
    E_b=\sup_{|r|=1,\ |n|=1}
          W^{-1}\left|\left.\frac{d^2}{dz^2}
                 C_{\rm prod}\big((zr_i n)_i\big)\right|_{z=0}\right|.
\]
If \(E_b\) is bounded by a positive power of d up to logs, (1) gives the corresponding power saving with the additional \(O_L(R)\) loss, for every original low pair. The grade-six Hessian contribution divided by the squared ordinary grid floor is then bounded by
\[
                   O_L\big(\lambda^6 d^{-2}(E_b+R)\big).
\]
Even without a separate three-loop hypothesis, the shell size estimates in §5 sum to \(O_L(1)\) for the whole marked coefficient, including at constant arguments. Thus \(E_b=O_L(1)\) by §6. In particular \(d\asymp\lambda^{2+\sigma}\) gives the multiplier \(\lambda^{2-2\sigma}\) in front of that bracket, enough to neglect this one grade for any fixed \(0<\sigma<1\). This deduction concerns only the coefficient at zero background. A macroscopic chart argument still has to control true-law remainders, other grades and the coverage of the required geometry. The deletion comparison cannot establish decay of \(E_b\) by itself.

### 8. Additional check for the ordinary product third derivative

The same integration gives a useful bound for the **ordinary** product angle in the center-shift comparison. Use nonconstant V, its fixed ordinary section, and genuine product columns throughout this section. For real collinear \(a_i=r_i n\) satisfying \(|N_i r_i|\le .54\pi\),
\[
                  W^{-1}\|\nabla_a^3 C_{\rm prod}(a)\|
                                   \lesssim_L1.                    \tag{14}
\]
The three derivatives may use ordinary tuple directions before restriction. This calculation does not change the moving or covariant endpoint comparisons.

Use the action and full log determinant of \(e^v e^a\), with additive external variables in v for the derivatives in (4), and a held separate. The regulator on the new shell remains \((\theta^{-1}-1)\rho_p^2\), independent of a. At \(v=0\) the product action Hessian on the fixed slice is comparable to \(\rho_p^2\) throughout the flat cap. In detail, in a charge basis let \(z_i=1-e^{ip_i}\), \(z'_i=1-e^{i(p_i\pm2r_i)}\) for a charged polarization and \(z'=z\) in the neutral case. The linearized flat plaquettes give the exterior product with \(z'\) up to a sign. For \(p_i\ne0\), \(|z'_i-z_i|\le .6 |z_i|\) for all large b by the interval on \(r_i\). Thus \(\operatorname{Re}\langle z,z'\rangle\ge .4|z|^2\), while \(|z'|\lesssim |z|\) at every nonzero p. The projection onto \(z^\perp\) therefore has the required lower curl bound. The same inner product divided by \(|z|^2\) gives the nonzero complement block after longitudinal projection in MJ (3), whose inverse is bounded. The zero block of the complement uses \(L_a\) and is also bounded. Ordinary a derivatives of the slice Hessian cost \(O(\rho_p)\) at first order and a constant thereafter by the local action stencil. All derivatives are taken at the stated flat tuples. Ellipticity in an ordinary neighborhood at each fixed lattice suffices.

At a partially added shell s the inverse on that shell costs \(O(\theta s^{-2})\) and its \(\theta\) derivative costs \(O(s^{-2})\), since the two factors of \(\theta\) cancel \(\theta^{-2}\) in the derivative of the regulator. On all active lines the prior vertex and inverse estimates hold, now counting an angular derivative as an additional mark. One bare cubic gains the largest incident radius by the joint zero and \(|a|\lesssim d\), including the action Hessian with one angle derivative. Local higher jets are bounded. These observations give the action trace counts of §3 for the new mixed marks.

In the determinant, the additional term in the complement of §2 is
\[
 P_c(C(v)+\operatorname{ad}(v)/2)B_{\rm ang}(a)P_c ,
\]
with notation as in MJ (3). On momentum g the last factor before projection costs \(C d/\delta_g\) and each of its first three angular derivatives costs \(C/\delta_g\). Thus at zero v a transverse v insertion still costs (5), because its additional term without angular derivatives is bounded. A higher v insertion is bounded as well. A mixed angular derivative on such a vertex costs at most one additional inverse \(\delta_g\) per angle. This also covers a bare angular derivative creating a vertex with no v inputs. The undifferentiated inverse complement blocks are bounded as just proved. None of these operations differentiates an ordinary transverse projector.

Take \(D^{(2+l)}\) with two transverse inputs at s and \(0\le l\le2\) transverse inputs at \(w\lesssim s\), all specified radii comparable with their labels. For \(0\le j\le3\) the resulting estimates are
\[
 |\partial_a^j D^{(2+l)}|\lesssim_L
 \begin{cases}
      s^{2-l-j},&l+j\le4,\\
      s^{-2} w^{-1},&l=2,\ j=3 .
 \end{cases}                                                        \tag{15}
\]
There are two points to justify. When \(l+j\ge2\), the action estimates follow by summing \(h^{2-l-j}\) over scales \(h\gtrsim s\). The complement costs the average of
\[
       (\zeta\vee s)^{-2}(\zeta\vee w)^{-l}\zeta^{-j},
\]
where \(\zeta\) is the smallest floored internal radius. The four-dimensional count proves the displayed bounds, using \(j\le3\) below w. When \(l+j\le1\), at zero angle apply NA §4 (11) before stationary substitution, now using its **product** mixed angular estimate for \(\partial_a D''\). Partial weights change only the action traces with a line on the shell and preserve the same order. Move from zero along the collinear segment by integrating the bounds with one further angle derivative, starting with total degree four. This proves (15). In particular the product mixed bound keeps \(D''=O_L(s^2)\) even at the bottom.

For two transverse v inputs at radius w, use the first identity in (4) at all larger stages s, including the partial final one. With \(j=1,2,3\) additional angle derivatives the ordinary summands cost \(O_L(s^{2-j})\) because the base mass is \(s^4\), the chain and D have base degrees \(-2,2\), and the two v marks and j angular marks each lose one power. The exceptional summand of (15) has all five extra marks on D, with cost \(O_L(1/w)\) on each shell. Hence
\[
 \big(|B''|,\ |\partial_a B''|,\ |\partial_a^2 B''|,\
                    |\partial_a^3 B''|\big)
                        \ \lesssim_L\ (w,1,1,w^{-1}).               \tag{16}
\]
For the first entry start at zero angle with (7), and integrate the second entry over distance \(O(d)\). At \(a=0\) the product integrand with v marks is exactly the ambient extension used in (7).

Finally apply three angular derivatives in the second identity in (4). On shell w putting j on \(B''\) gives \(O_L(w^{4-2-3+j})\) times the corresponding entry of (16), bounded by \(O_L(1)\) in all four cases. The term with two one-loop insertions costs \(O_L(w)\) by (15). Summing down to the bottom proves (14). This argument also bounds the third derivative at a partially added stage in the same normalization. It uses the product mixed one-loop input at zero and the additive two-loop constant comparison, with no three-loop constant input.

### 9. Exceptional inverse site labels in the covariant comparison

Here is a separate application to the companion angular comparison. At its **covariant** endpoint take a flat collinear center in the paired interval, so at least one \(N_i|r_i|\in[.47\pi,.53\pi]\). Use the bulk determinant, omitting the constant angular Schur factor as in that comparison. In charge \(\sigma\in\{0,\pm1\}\) write \(\tilde q=q+2\sigma r\). The neutral zero mode stays absent. Every allowed charged mode, including the exceptional charged ordinary zero label if present, has radius at least \(c d\). Use the covariant transverse plane and the ordinary zero-background symbols at shifted arguments. The covariant gradient has components \(1-e^{i\tilde q_i}\), and sums of shifts match at vertices by charge conservation. The active slice can omit or retain the exceptional charged pair in conjugation-symmetric weights. Fix its covariance throughout the following **site** comparison.

Change the weight of the inverse site factor on boundedly many exceptional labels of shifted radius \(O(d)\) between values in \([0,1]\), respecting the real symmetry. Equivalently take the logarithmic Taylor traces with the specified site weights and the same local one-link determinant. They define translation- and axial-color-invariant scalar jets with the usual momentum rules. No field source is needed at v zero, since an invariant linear form would require a neutral ordinary zero field. Identity (4) continues to hold as a formal coefficient identity for these scalar jets. The claim is
\[
            W^{-1}|\Delta_{\rm site} C_{\rm bulk}|\lesssim_L d^4.    \tag{17}
\]
Here use the full covariant one-loop bound \(\|K(p)\|\lesssim_L \delta_p^2\) of the companion (5), just for the two endpoint site choices, and fixed covariances at the specified endpoint. Even the weaker \(O_L(\delta_p)\) would give the requested \(O_L(d^3)\) instead.

Add field covariances by decreasing shells of shifted radius, grouping the bottom \(O(d)\) labels together. For an input of radius w, the partially added one-loop Hessian on that shell is still \(O_L(w^2)\). Indeed, at fixed zero v the missing action lines force one radius \(O(w)\) in a one-loop trace with shifts by just that input. All incident radii are then \(O(w)\). The quartic term costs an inverse square and the two cubics gain the square of the larger incident radius, leaving a sum of inverse squares. The normalized bound is \(O(w^2)\) even when some labels are absent.

For \(l=0,1,2\) in the inner stage s use two transverse legs of radius comparable to s and l additional transverse legs of radius comparable to \(w\lesssim s\). In the difference of the two D insertions only the determinant changes. Every changed cycle has a specified occurrence at an exceptional site label. For fixed external routing this fixes its only free loop index to boundedly many possibilities. In a one-mark vertex use (5) at the shifted momenta. This is valid because the site gradient, neighboring-site sum and transverse projection all have precisely those shifted symbols, and the inverse weights only decrease the absolute majorant at a vertex. Multiple-mark vertices are bounded since the covariant analogue of the even factor C in §2 is local, followed by a bounded longitudinal projection. More explicitly, in the site form a degree-two or higher vertex has a gradient on the input and the inverse-gradient projection on the output. In the normalized gradient basis these are unit input and output directions. The length factors cancel around the cycle, also with scalar weights on the slots. Hence
\[
              |\Delta_{\rm site} D_l|
                          \lesssim d^4 s^{-2} w^{-l}.               \tag{18}
\]
At least one marked insertion is necessary, so pure vacuum normalization constants of the site determinant cannot enter (18).

Apply two transverse v derivatives at w to the first trace of (4), integrating over \(s\gtrsim w\) as before. Only the D insertion changes. Consequently
\[
  |\Delta_{\rm site} B''(w)|\lesssim_L
         \sum_{s\gtrsim w}\sum_{l=0}^2
               s^4 s^{-4+l} d^4 s^{-2} w^{-l}
                        \lesssim_L d^4/w^2 .
\]
In the second trace use this bound, (18) at \(s=w,l=0\), and the partially added one-loop estimate above. Each w shell costs at most
\[
           O_L\left(w^4 w^{-2}
                    [d^4/w^2+(d^4/w^2) w^{-2} w^2]\right)
                         =O_L(d^4).
\]
This proves (17). If the weaker one-loop bound is used, the last \(w^2\) in brackets becomes w, giving the stated \(O_L(d^3)\) alternative. The proof never differentiates a field projector while changing site weights. Changing the exceptional **field** covariance separately still needs the two-loop signed opening on those labels. The genuine angular Schur term and the moving-slice flux are also separate comparisons.

### 10. A direct comparison for the exceptional field opening

For the \(O_L(d^3)\) version of the preceding comparison one can dispense with the companion lower-order covariant symbol estimates. One can also pay the exceptional **field** change by the same argument. The input at zero momentum is still NC (8).

Label shells in both problems by the unshifted \(\delta_q\) using the equivalent rectangular convention of §1 and gathering the bottom \(O(d)\) labels together. At the covariant endpoint all retained shifted radii are comparable to those labels. In each shell prescribe weight \(\theta\) times the zero-v free covariance in each of the two problems, using the corresponding free quadratic form for the regulator. For exceptional charged ordinary zero labels one may first prescribe any target factor in \([0,1]\) multiplying the shifted covariance and grow that weight from zero to its target. For a target factor z this means the new weight is \(z\theta\) and the differentiated line at zero v has weight z. The projections in v are fixed independently of the v marks. The reference at zero angle uses NC (3) **including** its constant columns, with no ordinary zero field. The comparison uses ordinary root labels on every trace and the same charge routing. Contractions in a complex charge basis use the conjugate pair convention. In particular a charged zero test and its conjugate have total ordinary frequency and charge zero in both calculations.

For a stage s, compare the covariant bulk D with this ordinary reference on two ordinary-labeled momenta of radii comparable to s (a bottom label in the shifted problem can be an exceptional one), and l further inputs with ordinary radii \(O(s)\), \(0\le l\le2\). Use identical external amplitudes first, without projecting the tests, and normalize as in §2. The differences satisfy
\[
    |\Delta D_0|\lesssim_L d,\qquad
    |\Delta D_1|\lesssim_L d,\qquad
    |\Delta D_2|\lesssim_L d/s.                                    \tag{19}
\]
The D symbols in this formula denote whole marked tensors. The elementary comparison is as follows.

* In an action cycle, labels of common lines are displaced by \(O(d)\) as are all external momentum arguments. At an internal maximum scale \(h\gtrsim s\), the smooth change costs \(O(d/h)\) times the size \(O(h^{2-l})\) from §3. The rectangular restrictions in these two calculations are identical in ordinary labels, except at exceptional labels. On \(h=O(d)\) or if an exceptional line occurs, all contributing radii are \(O(d)\) and \(s=O(d)\). There take the raw bound \(O(d^{2-l})\) at the endpoints. The sum satisfies (19).
* In a determinant cycle, off all ordinary zero labels the bulk unshifted and ambient reference symbols agree. Indeed the gradient and constant complement blocks in §2 are separate at zero field. A trace containing a constant block has a forced zero label. With total degree \(m=2+l\), bound each trace by at most m inverse radii, using unit gradient coordinates on all nonzero or shifted gradient slots. The exceptional constant block itself has bounded factors. Let \(\zeta\) be the minimum floored ordinary radius in the trace. For \(m=2,3\), moving all arguments by \(O(d)\) costs \(O(d\zeta^{-m-1})\) at \(\zeta\gg d\), with logarithmic worst summation. The union of exceptional and \(O(d)\) labels costs \(O(d^{4-m})\) directly.
* For \(m=4\) the only trace needing refinement has four one-mark vertices. One of the marked jumps has radius comparable to s, so one of its adjacent internal radii is at least \(c s\) if \(s\gg d\). With fewer than four vertices the count below also works by boundedness of s. Thus the absolute price is \(O(1/(s\zeta^3))\) and the change off small labels is \(O(d/(s\zeta^4))\). On the exceptional set of mass \(O(d^4)\) the endpoints cost \(O(d/s)\) after averaging, also when \(s\asymp d\). The local log determinant terms cause no singularity. This proves (19).

The comparison interpolates individual symbols only. Charge conservation keeps successive slot differences equal to the corresponding marked momentum sums. If the two high legs themselves are projected, their amplitudes change by \(O(d/s)\) off the bottom by the projection formula. This additional change can be charged on the ordinary reference by (6) for \(l\le2\), using its unprojected size row. Thus (19) still suffices. In particular the covariant two-leg Hessian at radius w in a w-stage has size \(O_L(w^2+d)\), hence \(O_L(w)\), adequate for the weaker form of (17).

Now take the two inputs of \(B''\) to have ordinary zero frequency and opposite charges, using arbitrary bounded fixed link amplitudes. Compare to the same two constant waves in the ordinary reference. Differentiate the first identity in (4) twice. On shell s, if l marks land on D, the contribution from a D change is bounded by
\[
        O_L(s^4 s^{-4+l})\times
          \begin{cases}d,&l=0,1,\\ d/s,&l=2.\end{cases}
\]
It is \(O_L(d)\). The dotted chain change costs \(O(d/s)\) times the ordinary \(O_L(s^2)\) majorant, taking all differences in the other factors first. On the bottom shell bound both entire traces separately using \(O_L(d),O_L(d),O_L(1)\) for the covariant \(D_0,D_1,D_2\). These estimates include any missing bottom trace. Summing and using NC (8) gives
\[
            \|B''_{\rm cov}(0;\text{charged zero label})\|
                                                  \lesssim_L d .    \tag{20}
\]
This is the active v derivative of the centered-source B evaluated at zero v. The estimate holds uniformly in the target weights of the exceptional field labels. The full covariant \(D''\) on the exceptional label is \(O_L(d)\) by (19) at the bottom. Consequently when the exceptional field covariance changes by \(O(d^{-2})\) on boundedly many labels, the second trace of (4) costs per site at most
\[
       O_L\big(W^{-1}d^{-2}(d+d^2 d^{-2})\big)
\]
if one uses only that last crude D bound. This alone would fail. The following elementary extra observation supplies the needed power.

At these exceptional inputs the shifted external arguments have size \(O(d)\). For any two marked momenta of that size, the covariant full one-loop trace differs from its zero-angle zero-momentum reference by \(O_L(d^2)\). To see this on the far region take each fixed charge routing and pair the ordinary loop label q with \(-q\). In link-centered phase coordinates a single simultaneous coordinate inversion negates each link variable, reverses each gauge gradient in link-centered coordinates, and preserves the action and determinant contractions at the ordinary zero background. Thus the two-insertion integrand, with both external link phases centered, is unchanged by reversing **all** momentum arguments, including the continuous shifts. The statement holds at fixed charge routing by complex linear extension of the spatial reflection, which does not act on color. For the gauge trace it follows directly from the gradient factor proportional to \(\sin(q_i/2)\) and the neighboring sum proportional to \(\cos(q_i/2)\). Two linear vertices have two odd factors in total, and a single even vertex uses a gradient on both ends. In the action trace, the two cubics are both odd under simultaneous inversion and the quartic even, with the transverse propagators even. These are identities of the unshifted symbols evaluated at the shifted arguments. Period changes of the link-centered phases cancel on internal legs. For the external pair use the small representatives, converting back by the fixed diagonal unitary phases **after** the estimate. On a symmetric region \(\rho_q>C d\) the first Taylor variation in all the shifts therefore sums to zero, and the remainder costs \(O(d^2\delta_q^{-4})\) per label. In the omitted region the two endpoint costs are \(O(d^2)\) after averaging by the inverse-square count, including changes of exceptional slots and the constant blocks. The reference at zero has size \(O_L(d^2)\) by NA (11) at the grid floor. This proves the stronger exceptional-label bound. It is precisely the two-leg parity check needed from the companion covariant comparison. In particular a term linear in the shift from a noncentered **external** link phase must not be estimated separately against an absolute loop average.

Using \(O_L(d^2)\) on both D legs now gives
\[
          W^{-1}|\Delta_{\rm field} C_{\rm bulk}|
                      \lesssim_L W^{-1}d^{-2}(d+d^4d^{-2})
                      \lesssim_L d^3 .                             \tag{21}
\]
Only the last parity check, or the equivalent companion one-loop bound at the exceptional labels, is needed beyond (19)–(20). The interval, translation and charge hypotheses of §9 are essential. This proof makes no change to the genuine angle integration.

### 11. Application and convention

Combining (1) with SEED71qvzxny (1) gives
\[
 \left|C_H''(0)[h,\bar h]\right|\lesssim_L R+d+\rho_k .
\]
This uses the **full** log Jacobian. Translation and polarization give the operator bound on the whole external space by taking the maximum over the allowed k. In particular for \(R=\lambda^{.95},\ d\asymp\lambda^{2+\sigma},\ \sigma\le1.001\) and marks supported below R, dividing the scaled contribution by \(d^2\) costs \(O_L(\lambda^{.948})\).

The sign for the scaled negative log Hessian is minus. If a previous expansion used the quartic Taylor convention of NP (19), one must first restore the missing terms. At \(a=x=0\) write \(j_j\) for the unscaled order-j derivative of the log Jacobian at zero and \(Y\sim N(0,G_H)\). Put \(C_3=S^{(3)}[Y,Y,Y]/6,\ f_{1,h}=S^{(3)}[h,Y,Y]/2\). The change from the quartic to the full grade-six Hessian coefficient on real h and k is
\[
 \begin{split}
  &-\tfrac1{24}E j_6[h,k,Y^4]
    +\tfrac16{\rm Cov}(j_5[h,k,Y^3],C_3)\\
  &\quad +\tfrac1{24}{\rm Cov}(j_5[h,Y^4],f_{1,k})
         +\tfrac1{24}{\rm Cov}(j_5[k,Y^4],f_{1,h}).
 \end{split}
\]
Here repeated field slots are written as powers. The first two terms come from the direct mean by expanding the normalized high density through its first correction. The other two come from the negative covariance of the two scores. There is no independent order-five insertion into a first-order direct Hessian, since the two opposite external momenta force its remaining high argument to frequency zero. The estimate for the full coefficient does not by itself improve a remainder evaluated with the quartic convention.

**GAP.** These are fixed-order coefficient comparisons. A claim about the weighted thermal count needs the actual conditional remainders and all subsequent integrations at the indicated width.
