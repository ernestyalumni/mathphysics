# YM-PAIR1i. Ordinary Wilson replicas for the actual score and the determining words

## Result

The binary mixture integral in R552cl can be performed exactly. Both parts of the resulting score live on the ordinary Wilson law. One is a distance between posterior densities. The other evaluates their ratio at the true revealed coordinate. Equations (5)–(8) compare the same Hilbert vector for the loss and for the variance exposed by a random bank of columns. No constants depending on the bare coupling enter this conversion.

For the replacement used by R552ci §4 there is also a smaller target. For each required bounded word w, propagate just its conditional mean. Vanishing terminal prediction energy is **equivalent** to vanishing of that word's three replacement errors, including delay zero, under the same ordered returns. A pair of randomized binary readings suffices for a complex word. Equation (18) gives a sufficient short-window estimate and a necessary consequence of failure. Neither statement supplies the missing spatial estimate.

## Labels

**Conjectured** pending full review. Independent same-family paper review 37ea594ac accepts §§1–4 at 1a10661e8 under the common pin assumption made explicit in §3 below. Finite identities and conditional implications. **Source-claims** for the native preparation and the positive physical transfer of CI. No measurement, general fixed-fraction exposure, single-slice sign or continuum result.

## Evidence and sources

The ring, reveal and sign conventions are R552ci, cj, cl, cm and cn at 66889ec30. The aligned opposite-slice variance already appears in R552cv (7). I use PAIR1b (179b550f1), PAIR1d (f1db012b5) and PAIR1e (404d0780f) for column estimates, and the conditional replica idea of PAIR1f (530ad6d59). The auxiliary plaquette of that design is a special test. Its measured behavior alone would not establish the estimates below.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
sed -n '158,265p' "$N/YM-R552ci-open-return.md"
sed -n '175,226p' "$N/YM-R552cj-conditional-memory.md"
sed -n '29,131p' "$N/YM-R552cl-angular-memory.md"
git show 969a4c892:"$N/YM-R552cv-opposite-cut.md" | sed -n '162,221p'
git show 530ad6d59:"$N/YM-PAIR1f-auxiliary-exposure-forks.md" | head -90
~~~

### 1. The ordinary ring and the conditional fork

Use the unselected periodic Wilson probability \(\pi\) at fixed issued period P and cutoff. Denote the complete spatial slices by \(X_t\). Take aligned \(C=X_0,\ X=X_D,\ Y=X_{P-D}\) with \(2D<P\). In CL, the reveal coordinates \(U_j\) describe X bijectively and \(R_j=(C,U_{<j})\). Take successive slices \(Z_i\) from strictly after X up to \(Z_m=Y\). Write \(Z=Z_i,\ W=Z_{i+n}\) for a fitting stride. At a fixed j abbreviate \(R=R_j,\ U=U_j\) and use densities
\[
 q(u)=p(u\mid R),\quad p_Z(u)=p(u\mid R,Z),\quad
 p_W(u)=p(u\mid R,W),\quad a_Z=p_Z/q .
\]
All are positive with finite upper and lower bounds at any fixed regulator by CL (1). Integrals in u are against probability Haar or the specified base measure. Given \(C,Z\), the future of the opened ring is independent of the preceding readings. In particular \(p_W=E[p_Z\mid R,W]\). This uses the true closing arc of CL (2).

Let H contain \(R,U\), typically the exterior of PAIR1d. The bank can be chosen at random independently of the original field and readings. Include that choice in H. Make a conditional pair by taking the original field and resampling its complement given H by the **ordinary** Wilson law. Write \(Z'\) for the new current slice. Conditional on H, the two current slices are independent with the same conditional distribution. When computing \(p_Z,p_{Z'}\), use only the old R and the indicated current slice. The common pin U used to form the pair is never an additional input of those posterior densities.

For a probe value u and \(0<\theta<1\) use the genuine CL lift
\[
 {\cal M}=(1-\theta)\pi(\cdot\mid R)+\theta\pi(\cdot\mid R,U=u),
 \qquad g_Z=\frac{a_Z(u)-1}{1+\theta(a_Z(u)-1)}.
\]
Write \(V_i(H)\) for the CM exposure, summing \(E_{\cal M}\operatorname{Var}_{\cal M}(g_Z\mid H)\) with brackets \(E_R\int q(u)du\int_0^1(1-\theta)d\theta\) over j. Both branches use exactly the ordinary conditional law off H. Indeed, disintegrate ordinary \(\pi\) given H first. Conditioning on \(R,U\) changes only the law of H, including when the probe pin is singular. This observation does not make the two branch distributions of H equal.

### 2. Exact integration of both branches

For positive p,r define
\[
 \begin{split}
 A(p,r)&=\int_0^\infty
       \left(\frac p{1+sp}-\frac r{1+sr}\right)^2ds
           =p+r-\frac{2pr}{p-r}\log(p/r),\\
 B(p,r)&=\int_0^\infty s
       \left(\frac p{1+sp}-\frac r{1+sr}\right)^2ds
           =\frac{p+r}{p-r}\log(p/r)-2 .                         \tag{1}
 \end{split}
\]
Use zero on the diagonal. The first equality of evaluated integrals follows by expanding the square and integrating the mixed term by partial fractions. For the second, the weighted sum \(A+pB\) has integrand \((p-r)^2/[(1+sp)(1+sr)^2]\), whose integral by partial fractions is
\[
                  A(p,r)+pB(p,r)=p\log(p/r)-p+r.                \tag{2}
\]
Thus A has degree one and B degree zero. Both are squared Hilbert distances.

The actual exposure is
\[
 V_i(H)=\frac12\sum_j E_\pi\left[
       \int A(p_Z(u),p_{Z'}(u))\,du+
                  B(p_Z(U),p_{Z'}(U))\right].                   \tag{3}
\]
Here \(E_\pi\) includes the just-defined conditional pair. To verify, use the two-draw variance formula **after** conditioning on H. For likelihood ratios \(a,a'\) the squared difference of scores is
\[
  (a-a')^2/[(1-\theta+\theta a)^2(1-\theta+\theta a')^2].
\]
Put \(s=\theta/(1-\theta)\). The bracket, Jacobian and old branch give \((1-\theta)^2d\theta\), exactly canceling the fourth power in the transformed squared difference. The probe branch instead gives \(\theta(1-\theta)d\theta\), leaving an extra s. In the first term integrate \(q A(a,a')=A(p_Z,p_{Z'})\). In the second, averaging the pinned law in \(q(u)du\) restores the ordinary law **with u equal to U**. Homogeneity cancels q in B. Replacing this last U by a fresh posterior sample would in general change (3).

The exact CL energy loss satisfies
\[
 L_i=E_i-E_{i+n}=\sum_j E_\pi\left[
          \int A(p_Z(u),p_W(u))\,du+
                     B(p_Z(U),p_W(U))\right].                   \tag{4}
\]
Here \(Z,W\) are on the original arc. The chain rule gives the sum of expected divergences from \(p_Z\) to \(p_W\) by the bridge property. Conditional on \(R,Z,W\), U has density \(p_Z\), so (2) gives (4). Replacing \(p_W\) by q gives \(E_i\) itself. The factor one-half in (3) is absent in (4).

### 3. An ordinary-law Pythagorean comparison

Write \(k_s(t)=t/(1+st)\). For each coordinate j take the following direct sum of two functions and then stack across j:
\[
  F_Z=\bigoplus_j
   \left( k_s(p_Z(u))-k_s(q(u)),\
           k_s(p_Z(U))-k_s(q(U))\right).                         \tag{5}
\]
Use \(L^2(du\,ds)\) and \(L^2(s\,ds)\) on the two summands. The second subtraction matters for square integrability at infinity. Let \(\|\cdot\|\) include integration over the ordinary field. For a simultaneous bank H must contain both the history R_j and the actual U_j for every included coordinate, including the last one. For separate banks at j require the same two readings in each corresponding H. Write \(P_H\) for conditional expectation on this vector space. Equations (1)–(4) give
\[
    E_i=\|F_Z\|^2,\quad L_i=\|F_Z-F_W\|^2,\quad
                  V_i(H)=\|(I-P_H)F_Z\|^2 .                     \tag{6}
\]
The nonlinear feature map need not commute with conditional expectation. We did not assume \(F_W\) is a conditional expectation of \(F_Z\).

Take \(H^+=H\vee\sigma(W)\), and put \(\Delta F=F_Z-F_W\). The exact variance with that extra observation is
\[
        V_i(H^+)=L_i-\|P_{H^+}\Delta F\|^2 .                      \tag{7}
\]
In particular this displays precisely what is lost when revealing the spatial complement. For any PAIR1d bank with conditional prediction norm at most \(r_*<1\) across the stride, CM tensorization gives
\[
        (1-r_*^2)V_i(H)\ \le\ V_i(H^+)
                         \ \le\ \min(V_i(H),L_i).                \tag{8}
\]
Indeed given H all components of \(F_Z\) are functions of the current free row, and the only extra observation is the terminal free row. Apply the centered prediction norm to each component and integrate. For a random choice one may keep the factor inside the bank average. A scalar bound valid for all choices suffices. For stride n one can take \(r_*=R_n\) of PAIR1e, or use the smaller factor of PAIR1d (5) where valid.

If \(L_i>0\), the fraction in (7) divided by \(L_i\) gives an exact criterion for random banks. To expose a positive fraction of loss via H it is sufficient to leave a positive fraction of the innovation norm unexplained by \(H^+\). Conversely exposure of a fraction c forces this unexplained fraction to be at least \((1-r_*^2)c\). The latter constant must be tracked through the returns.

### 4. A lower test using only old-history predictions

For all \(p,r>0\),
\[
       (\sqrt p-\sqrt r)^2\le A(p,r)
         \le (p-r)^2/(p+r)\le2(\sqrt p-\sqrt r)^2 .               \tag{9}
\]
For \(p\ge r\), use \(2(p-r)/(p+r)\le\log(p/r)\le(p-r)/\sqrt{pr}\), by the hyperbolic tangent and sine bounds. By symmetry this suffices. Thus the first channel alone dominates the variance of the posterior square root under the conditional fork.

For any finite vector of probes \(\phi_j(R,u)\) with pointwise Euclidean norm at most one put \(h_Z=E[\phi_j(R,U)\mid R,Z]\), and similarly for W. Use the same probes on both draws. Cauchy–Schwarz with weight \((\sqrt p+\sqrt r)^2\), whose integral is at most four for probability densities, gives
\[
 \begin{split}
 V_i(H)&\ge\tfrac14\sum_j E\operatorname{Var}(h_Z\mid H),\\
 V_i(H^+)&\ge\tfrac14\sum_j
  \left(\|h_Z-h_W\|^2-\|P_{H^+}(h_Z-h_W)\|^2\right).             \tag{10}
 \end{split}
\]
Norms of finite vectors include the ordinary probability as before. The same inequality using \(H^+\) follows because \(h_W\) is then measurable. The bridge gives \(h_W=E[h_Z\mid R,W]\). Thus each unprojected difference in (10) is an actual prediction loss with no observed-U input to the predictor.

For example a total unprojected loss at least \(\gamma L_i\) and projected sum at most \(1-\delta\) times that unprojected sum suffice for \(V_i(H)\ge\gamma\delta L_i/4\). Neither input is automatic. A bounded finite family may miss entire posterior directions. Even full square-root distance need not dominate relative entropy by a fixed multiple for arbitrary laws. For a Bernoulli event of probability p observed perfectly and then forgotten, information loss is binary entropy while any unit-bounded probe variance is at most \(4p\). Arbitrarily small positive symmetric observation noise gives the same obstruction by continuity. This is a probability control only.

### 5. The smaller target that suffices for CI

Now fix a disk-valued complex future word w of CI §4 on \([0,L]\), with all margins and reflection conventions, and let \(D\ge L+d\) cover every delay d to be used. Take \(2D<P\). Write
\[
 f(C)=E[w\mid C],\qquad h_i=E[w\mid C,Z_i],\qquad
 e_i=E|h_i-f(C)|^2 .
\]
Here \(h_i\) denotes a word prediction, in place of the arbitrary probes in §4. Include X as a possible first cut, with \(e_X\) defined analogously. The positive direction runs from C through X to Y and then returns to C. The common bridge implies \(E[h_i\mid C,Z_{i+n}]=h_{i+n}\), so
\[
         e_i-e_{i+n}=E|h_i-h_{i+n}|^2,\qquad 0\le e_i\le1.       \tag{11}
\]
All score-independent estimates (7)–(8) apply to the word with \(V_i^w(H)=E\operatorname{Var}(h_i\mid H)\), using complex variance and \(h_i-h_{i+n}\) for the innovation. In particular these are ordinary forward predictions and backward conditional draws. Given \((C,Z_i)\), integrate w on its original bridge from C to \(Z_i\). To evaluate \(E|h_i|^2\) take two independent such bridge draws and multiply the conjugate of the first word by the second. For \(E|P_H h_i|^2\), take two ordinary current slices given the shared H and an independent backward bridge for each using just its own endpoints. Subtraction gives \(V_i^w(H)\), as in PAIR1f. Adding W to the shared exterior gives its forward-conditioned counterpart. The backward bridges never inherit the exterior of the forward fork.

Define the actual replacement error with the same prediction f at every delay,
\[
 \delta_d=E[(\Theta w)(\tau_d w)]-
                       E[\overline{f(C)} f(X_d)] .
\]
Then
\[
          e_m\le\delta_0\le\sqrt{e_X e_m},\qquad
          |\delta_d|\le 2\sqrt{e_m}.                            \tag{12}
\]
For the first assertion condition on \(C=c\). The two endpoint slices \(X,Y\) have density proportional to
\[
              K_D(c,x) K_{P-2D}(x,y) K_D(y,c)
\]
with the actual symmetric positive transfer kernels. They have a common conditional marginal. Their conditional prediction \(Q_c\) is a self-adjoint Markov contraction on that marginal and is positive semidefinite. Indeed its quadratic form is the form of the positive operator \(K_{P-2D}\) on the test multiplied by \(K_D(c,\cdot)\), divided by the positive normalizer. For \(a_c(x)=E[w\mid C=c,X=x]-f(c)\), conditional independence of the three interiors and reflection give
\[
  \delta_0=E_C\langle a_c,Q_c a_c\rangle,\qquad
  e_m=E_C\|Q_c a_c\|^2,\qquad e_X=E_C\|a_c\|^2 .                 \tag{13}
\]
Use \(Q_c^2\le Q_c\) and Cauchy–Schwarz. At an aligned midpoint the two half bridges are independent reflected copies given C and the midpoint slice, so \(\delta_0\) is exactly the midpoint prediction energy of R552cv (7).

For the second bound in (12), first replace the past word \(\Theta w\) by \(\overline{f(C)}\). Conditional on C and X the positive band containing \(\tau_d w\) is independent of the other arc. By reflection the squared norm of the past prediction residual on \(C,X\) is \(e_m\). The error is at most \(\sqrt{e_m}\) by the unit bound. Next replace \(\tau_d w\) by \(f(X_d)\). Condition on \(X_d,X_{d-D}\), so that \(f(C)\) belongs to the past arc and the word lies on the other arc. Translation gives residual norm \(\sqrt{e_m}\). For \(d=0\) this second error vanishes. Temporal links belong to the intervals they cross, and the shared boundaries are the complete spatial slices.

Thus vanishing of all three CI replacement errors including \(d=0\) is equivalent to \(e_m\to0\) for this word. The conclusion concerns these product tests. It requires neither vanishing of full endpoint mutual information nor a uniform assertion over unrelated histories.

### 6. Two genuine binary CL readings

Take a real component \(v=\operatorname{Re}w\) or \(\operatorname{Im}w\). Write \(h=E[v\mid C,Z]\), \(h'=E[v\mid C,Z']\), \(h_W=E[v\mid C,W]\), \(f_v=E[v\mid C]\). For a fresh sign U set
\[
        \Pr(U=\sigma\mid\text{original field})
                 =(1+\sigma\kappa v)/2,\qquad 0<\kappa<1 .
\]
Use this as the first reading with history C. Then \(p_Z(\sigma)=(1+\sigma\kappa h)/2\), and analogously for W and q. This is an actual CL experiment. Given \(C,X\), the seed and early word are independent of the continuing arc, so including U before revealing X leaves the total information with each later cut unchanged. Histories of later coordinates must include the sign. For both components use separate experiments, or first choose the component by an independent fair coin and include the choice in the history. Keep the coin factor when averaging. No assertion identifies the new prefix exposure with the sum from a different reveal order.

Let \(L^\kappa\) denote the loss of this one sign and \(V^\kappa\) its genuine mixture exposure. Then
\[
 \tfrac{\kappa^2}2 E|h-h_W|^2
      \le L^\kappa\le
 \frac{\kappa^2}{2(1-\kappa^2)}E|h-h_W|^2.                       \tag{14}
\]
The negative binary entropy as a function of signed mean x has second derivative \(1/(1-x^2)\). Its Bregman divergence at \(\kappa h,\kappa h_W\) is the binary KL. Use its integral remainder. Replacing \(h_W\) by \(f_v\) gives the same comparison for the one-sign energy.

For exposure keep the early word and its seed in the exterior. The column redraw is later than the early word and hence keeps its value fixed. Adding the seed to such H does not change the ordinary fork of h. With \(D(x)=1/(3x)+1/(6x^2)\),
\[
 \kappa^2 D(1+\kappa) E\operatorname{Var}(h\mid H)
      \le V^\kappa(H)\le
 \kappa^2 D(1-\kappa) E\operatorname{Var}(h\mid H).               \tag{15}
\]
Indeed \(p,p'\in[(1-\kappa)/2,(1+\kappa)/2]\). Bound the integrands of (1) by replacing both denominator parameters by the same endpoint l. The two multipliers on \((p-p')^2\) become \(1/(3l)\) and \(1/(6l^2)\). In (3) A is summed over two signs and B is evaluated only at the sign actually drawn. In either case \((p-p')^2=\kappa^2(h-h')^2/4\). This proves (15) including the one-half for the variance. As \(\kappa\downarrow0\), both normalized quantities \(2L^\kappa/\kappa^2,2V^\kappa/\kappa^2\) converge to the corresponding ordinary prediction quantities with uniform relative bounds. Fixed \(\kappa=1/2\) already suffices for equivalence up to constants. Sum the two real-component identities for complex variance.

### 7. Late-arc averaging and the exact slow-mode alternative

Let \(a_*\) be the elementary time step and take **all** elementary cuts from the first strictly after X through Y. Write \(t_i=D+(i+1)a_*\). For a stride n in lattice steps take
\[
 I=\{i:\ P/2\le t_i,\quad t_i+n a_*\le P-D\},\qquad M=|I|.
\]
For \(P/2>D+a_*\) this gives \(M=\lfloor (P/2-D)/a_*\rfloor-n+1\) when positive. For every start in I,
\[
             e_m\le e_i\le\delta_0\le\sqrt{e_m}.               \tag{16}
\]
For the upper bound repeat (13) with aligned distance \(P-t_i\ge D\). The new terminal slice is exactly \(Z_i\) and the same \(\delta_0\) occurs. At an aligned midpoint use the direct half-bridge identity. This also covers odd numbers of elementary time steps without moving the physical period.

For each i choose a mixture \(T_i\) of ordinary conditional refreshes, i.e. average the conditional expectation projections onto the specified exteriors. Keep C fixed. Choices are independent of the field. These are positive self-adjoint contractions on the original \(L^2(\pi)\). Write \(a_i=h_i-f(C)\), \(b_i=\langle a_i,(I-T_i)a_i\rangle\). For the PAIR1d random bank, \(b_i\) is exactly its mean word exposure. With \(c=1-R_n^2>0\), (8) gives \(c b_i\le e_i-e_{i+n}\). More generally use any common positive c giving this inequality. Conditioning additionally on the output slice allows \(c=1\) by (7). The following bounds apply to the ordinary predictors, so only C and the needed observations need to be kept for a projection comparison. Use the actual H of §6 when invoking its mixture identity.

Use bars for uniform averages over I and define
\[
 \bar b\le\frac{n}{Mc}=\frac1{B_*},\qquad
 B_*=\frac{Mc}{n},\qquad
 A_k=\frac1M\sum_{i\in I}\langle a_i,T_i^k a_i\rangle .
\]
Each elementary loss occurs in at most n of the overlapping strides and the total loss is at most one. On the direct sum of M copies of the ordinary Hilbert space, with weight \(1/M\), the vector of \(a_i\)'s has squared norm \(\bar e\) and the block diagonal operator with entries \(T_i\) has spectrum in \([0,1]\). Jensen applied to its spectral probability for this vector gives, for integer \(k\ge1\) and \(\bar e>0\),
\[
   \bar e\left(1-\bar b/\bar e\right)^k
                  \le A_k\le\bar e .                            \tag{17}
\]
For zero energy all terms vanish. The bank may be chosen afresh at each transition with the same mixture law, keeping the index i fixed through the k transitions.

If \(B_*\to\infty\) in the ordered returns and \(1\le k\le K B_*\) for a fixed finite K, then \(A_k\to0\) **if and only if** all three word errors vanish. Indeed the upper direction uses (16). On any cofinal subsequence with \(e_m\ge\epsilon>0\) and \(B_*\ge2/\epsilon\), (17) gives \(A_k\ge\epsilon\exp(-2K/\epsilon)\). This uses the energy-weighted spectral measure even if the individual energies and kernels vary arbitrarily across the cuts. For \(n a_*\) bounded and c bounded below, \(B_*\) grows on the scale \(P/(n a_*)\). At a running coupling one may use PAIR1b (6) only with a paid length budget. The next section removes that particular restriction.

The same autocorrelation has an exact forward/backward interpretation. Let \(S_i\) be projection given \(C,Z_i\), and \(u=w-f(C)\). Then \(a_i=S_i u\), so the summand equals \(\langle u,S_i T_i^k S_i u\rangle\). Use independent draws for the two endpoint bridges. Alternatively replace \(T_i\) throughout (17) by \(S_iT_iS_i\). Its Dirichlet form at \(a_i\) is unchanged. This gives the same equivalence with a backward/forward conditional refresh between every pair of steps. These are two different autocorrelations.

One sufficient local estimate, with the criterion stated in absolute rather than fractional form, is
\[
 \bar e\le \epsilon+\lambda_{\epsilon,D,w}\bar b,\qquad
                       \lambda_{\epsilon,D,w}/B_*\longrightarrow0
            \quad\text{for every fixed }\epsilon>0 .             \tag{18}
\]
Here the coefficient may depend on the regulators. The bound \(\bar b\le1/B_*\) makes (18) sufficient. In (18) the more local, truncated-window exposure in PAIR1e (4) can replace the full one, using cuts within the available interval and keeping the correct boundary slabs. If the retention factors have a uniform positive lower bound the two versions are equivalent up to that factor. A positive fraction of the **loss** alone would still need an estimate relating loss to energy.

### 8. A test on the original word at any coupling

Here is a common kernel independent of i requiring no posterior in the measured observable. On the opened ring keep C. With probability one-half keep all even interior spatial rows, and otherwise keep all odd interior spatial rows. Refresh the complement from its exact ordinary conditional law, including all temporal links. Parity refers to the elementary time index from C. Interior rows are numbered \(1,\ldots,P/a_*-1\). With C fixed at both ends each update separates into independent one-row bridges and possible end slabs with no free spatial row. Both parities are well defined even for an odd period in steps. Call this operator T.

For the ordinary word predictor at any elementary start i one update choice fixes \(Z_i\), and the other fixes \(Z_{i+1}\). In the second case \(h_{i+1}-f(C)\) is an admissible predictor on the kept data. Thus
\[
       b_i=\langle a_i,(I-T)a_i\rangle
               \le\tfrac12(e_i-e_{i+1}).                        \tag{19}
\]
The same bound holds if either parity update keeps additional data, or refreshes only a subset while retaining the indicated parity. This includes a class of local exact heat baths with the required kept rows. The ordinary word can be redrawn by T. The argument uses (11), not conditional independence of an early word given an exterior that may no longer contain it. No frozen-field contraction coefficient enters. In (17) take \(n=1,c=2\), so \(B_*=2M\).

More strongly consider the **bare word** correlation
\[
       G_k=\langle u,T^k u\rangle
                =E[\overline{w(\omega_0)}w(\omega_k)]-E|f(C)|^2,
            \qquad u=w-f(C),                                    \tag{20}
\]
with the ordinary stationary start and common C. The last term is an independent conditional pair given only C. Suppose \(e_m\ge\epsilon>0\). Then some i in I has \(b_i\le1/(2M)\), while \(\langle u,a_i\rangle=e_i\ge\epsilon\) by orthogonal projection. Let \(\Pi\) be the spectral projection of T on \([1-\lambda,1]\) with \(\lambda=2/(M\epsilon^2)\). For \(M\ge4/\epsilon^2\),
\[
   \|(I-\Pi)a_i\|^2\le b_i/\lambda\le\epsilon^2/4,\qquad
   \|\Pi u\|\ge\epsilon/2
\]
since \(\|u\|,\|a_i\|\le1\). Positivity of T gives
\[
      G_k\ge \frac{\epsilon^2}4 \exp(-4K/\epsilon^2)
                          \qquad (1\le k\le KM).                 \tag{21}
\]
Thus vanishing of (20) at such a depth suffices for the three replacements. Necessity is claimed for (17), not for (20). Slow components of u unrelated to the cut prediction can survive in (20). The unit of k here is a random parity refresh. One can also use a coarser aligned interior time grid ending at Y with spacing \(n a_*\), including Y and stepping backward to the first positive grid point. Keep C in addition to either parity. On this grid use only consecutive starts at or after the midpoint and count M on that grid, with \(M=\lfloor(P/2-D)/(n a_*)\rfloor\). Each such decrement then occurs once. Equation (19) holds with the next grid point and (21) holds with this M. The last slab from Y to C is present in the exact conditional redraw. Require \(M\to\infty\). A bound for a local update in lattice steps and a bound for a physical-depth slab update are different inputs.

### 9. Scope of the return

Use each bounded copied template product and required complex mixture of CI §4, including the disjoint seed cones, fine conditional pullback and full support margins. Normalize into the disk by a fixed constant. At each sufficiently large fixed translation take a single D covering all three delays \(0,2h,4h\) and fit the entire geometry. Vanishing means zero upper limit at cutoff and then the same outer return, with the ideal tests above evaluated on that same issued family. Diverging budgets use the corresponding lower limits. Only afterward increase the translation. Equations (12)–(13) show exactly which replacement condition can substitute for CJ's information premise in this argument. Keep CI's separate signed single-slice hypothesis and all reconstruction and determining-family premises. No result from one fixed probe is propagated to that family without an independent approximation argument.

## Not done / not checked

**GAP:** Neither (18) nor the word decay in (20) has been established at physical scale for the Wilson family. Positivity of the conditional column gap does not give either estimate. The comparison in (10) identifies the two missing inputs for a fraction of the original all-coordinate CL loss. There is no claim of global strong mixing, a signed rate or a continuum gap.

## Resume here

Test (17) on the late arc. In (20) it suffices to control the required words. Full sampler mixing would imply more. A useful obstruction must address the bounded conditional prediction itself. Compare with a positive massless control before inferring an infrared sign from either test.
