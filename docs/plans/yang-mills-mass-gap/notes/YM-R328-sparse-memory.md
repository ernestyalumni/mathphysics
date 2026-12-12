# YM-R328 | Memory of sparse Euclidean observations under full heat

## Result

Let \(\mu\) be the ordinary fundamental \(SU(2)\) Wilson probability with even time period \(m\), spatial periods \(2m\), \(V=(2m)^3\) spatial sites and parameter \(t\ge2\). The full gradient generator \(\mathcal L\) has nonnegative form \(\int|df|^2d\mu\) in the unit round metrics on all original links. Use the stationary heat transition
\[
                   P_s=\Pi e^{-s\mathcal L},\qquad s>0 ,
\]
where \(\Pi\) averages over all site gauges. Denote the initial and later full fields by \(U^0,U^s\). A superscript is stochastic time. For a fixed set \(S\) of Euclidean times, \(U^0_S\) consists of all spatial and outgoing temporal links based at those times in the **initial** configuration. Define
\[
           F(s)=I(U^0:U^s),\qquad J_S(s)=I(U^0_S:U^s)
\]
in nats. The second observation in \(J_S\) can use the entire later configuration.

Take \(6\le b\le m/4\) an integer. Assume the local conditional and pressure estimates of YM-R324 (5) for each integer scale from \(6\) through \(b\), with common constants. Write \(n_h(S)\) for the minimum number of cyclic intervals of \(h\) consecutive times covering \(S\). Then for every \(s>0\),
\[
 \boxed{\quad F(s)\le C mV
   \min\left\{\log t+\log_+(1/s),\
        (\log t)\big((ts)^{-2}+b^{-4}\big)\right\}. \quad}          \tag{1}
\]
For every \(6\le h\le b\) and \(ts\ge h^2\),
\[
 \boxed{\quad J_S(s)\le C n_h(S) V\log t/h^3 .\quad}               \tag{2}
\]
The constants absorb the fixed constants in the conditional estimates. The threshold in (2) does not require an additional factor \(\log b\). No bound on second derivatives of the heat entropy is needed.

For the conditional range supplied by the arguments in YM-R318 and YM-R314 with YM-R165, take \(b=\lfloor c(t/\log t)^{1/4}\rfloor\) with small fixed \(c>0\). At \(s\ge b^2/t\) we have
\[
        F(s)/(mV)\le C(\log t)^2/t,\qquad
        J_S(s)/(n_b(S)V)\le C t^{-3/4}(\log t)^{7/4}
                                                               \tag{3}
\]
for nonempty \(S\). If the local and pressure inputs hold at the larger scale under consideration in YM-R322 and YM-R320, the choice \(b=\lfloor c t^{1/4}\rfloor\) gives
\[
        F(s)/(mV)\le C(\log t)/t,\qquad
        J_S(s)/(n_b(S)V)\le C t^{-3/4}\log t
                                                               \tag{4}
\]
at \(s\ge b^2/t\). These are information density bounds. They distinguish observations at several Euclidean times from evolution in stochastic time.

## Labels

**conjectured**. Paper consequence of the local and pressure inputs described in YM-R324, subject to review. The first small-time estimate below uses only elementary one-link comparisons of the kind in YM-R309. The proof specifies the gauge projection and uses no assumption of a frozen slice. No measurements or formal replay.

## Evidence

### 1. The posterior information inequality at arbitrary penalties

Take a finite label \(A\) with positive priors \(\pi_i\), smooth positive invariant likelihoods \(f_i\) relative to \(\mu\), \(\int f_i\,d\mu=1\), \(\sum_i\pi_i f_i=1\). For a link list \(B\) let
\[
           E_B=\sum_i\pi_i\int |d_B\sqrt{f_i}|^2d\mu,\qquad
                  \bar E=E_U .
\]
Use the definition \(\Gamma_U(v)=\sup_A\{I(A:U)-v\bar E\}\). YM-R324 gives for every \(6\le h\le b\)
\[
 \begin{aligned}
   \Gamma_U(v)&\le C m V\log t/h^4
                              &&(v\ge C_0h^2/t),\\
   I(A:U_S)&\le C n_h(S)V\log t/h^3
                        +C(h^2/t) E_{U_{S^+(h)}} .
 \end{aligned}                                                   \tag{5}
\]
where \(S^+(h)\) is the set of times within circular distance \(3h\) of \(S\). The second inequality has no penalty restriction. In particular the energy on its right is confined to this neighborhood.

For smaller penalties we give a separate estimate
\[
            \Gamma_U(v)\le C m V\big(\log t+\log_+(1/v)\big),
                           \qquad v>0.                           \tag{6}
\]
Indeed, reveal the \(4mV\) positive links in any fixed order. The cost at \(e\) is at most \(I(U_e:U_{\ne e})+I(A:U_e\mid U_{\ne e})\) by the two expansions
\[
 I(A:U_e\mid U_{<e})\le I(A,U_{<e}:U_e)
 \le I(A,U_{\ne e}:U_e)=I(U_{\ne e}:U_e)+I(A:U_e\mid U_{\ne e}).
\]
Both inequalities simply add nonnegative information. This does not assume that conditioning on more links always reduces conditional mutual information. The one-link conditional probability is proportional to \(e^{w\cdot u}\) relative to probability Haar on the unit three-sphere, \(|w|\le6t\), since the link is in six faces. A chord ball of radius \((1+|w|)^{-1/2}\) around a maximum has volume at least \(c(1+|w|)^{-3/2}\) and exponent loss at most \(1/2\). The conditional density is at most \(C(1+t)^{3/2}\). Its mean divergence to Haar bounds the first information by \(C\log t\).

Partition the largest-component quaternion charts into rectangles with side lengths at most
\[
                  l=c_1\min\{t^{-1},\sqrt v\},
\]
using comparable lengths in each coordinate and a sufficiently small constant \(c_1\). These charts are signed coordinate permutations of \((1,z)/\sqrt{1+|z|^2}\) for \(z\in[-1,1]^3\). The derivatives, inverse derivatives and log volume derivatives are bounded. Ignore null interfaces. The cell index costs at most \(C(\log t+\log_+(1/v))\). At fixed complement the log density on each cell, including the volume Jacobian, has bounded oscillation by \(C(1+t)l\).

For clarity, on a uniform interval of length \(l\), a nonnegative \(g\) with mean square one has range containing one and oscillation at most \(a=l(\mathbb E|g'|^2)^{1/2}\). If \(a<1\), \({\rm Ent}\,g^2\le\mathbb E(g^2-1)^2\le9a^2\). Otherwise \({\rm Ent}\,g^2\le2\log(1+a)\le2a^2\). On a product use the conditional entropy chain rule and convexity under averaging to sum these derivative estimates. Changing density by a bounded log oscillation multiplies the constant by at most the exponential of that oscillation, by using the infimum over \(c>0\) of the integral of \(f\log(f/c)-f+c\) for entropy and comparing the two energies. Thus the conditional entropy coefficient for the square-root gradient on each cell is at most \(Cl^2\) in the original round metric.

The remaining conditional label information on the cell is bounded by that coefficient times the posterior mean square-root energy on \(e\). The posterior priors multiply by the conditional means of the \(f_i\), canceling the normalization of the likelihoods under the square root after squaring. Integrating over the actual cells and complements gives at most \(Cl^2 E_e\le v E_e\) by the choice of \(c_1\). Summing over the links proves (6).

For \(tv\ge36 C_0\) choose
\[
              h=\min\{b,\lfloor\sqrt{tv/C_0}\rfloor\}
\]
in (5). For \(tv<36 C_0\) use (6) and \(\log_+(1/v)\le\log t+\log_+(1/(tv))\). The function \(y^2(1+\log_+(1/y))\) is bounded up to any fixed positive upper endpoint. Hence at all \(v>0\),
\[
             \Gamma_U(v)\le C mV(\log t)\big((tv)^{-2}+b^{-4}\big).
                                                               \tag{7}
\]
The varying scale \(h\) is important. Replacing (7) by a single restriction \(v\ge C_0 b^2/t\) would leave an initial cost at the start of the entropy evolution.

### 2. From a finite starting partition to information of the entire field

At fixed lattice size the smooth positive Wilson probability on the compact connected product has a smooth strictly positive heat kernel for \(s>0\) by elliptic heat theory. The gauge action preserves the metric and probability, so \(\Pi\) commutes with full heat. The projected kernels are symmetric, Markov and satisfy the semigroup law for positive times. Their density \(k_s(u,v)\) relative to \(\mu\) is invariant separately under the two site gauge actions. We need no identity operator limit on noninvariant functions as \(s\downarrow0\).

Let \(A\) be a finite partition of \(U^0\) with null labels omitted. Put \(D_A(s)=I(A:U^s)\). By reversibility the posterior likelihood at stochastic time \(s>0\) is \(f_i(s)=P_s{\bf1}_{A=i}/\pi_i\). These likelihoods meet all conditions of Section 1, even if the initial partition is discontinuous and gauge-dependent. Differentiating entropy and using the full gradient form gives
\[
         D_A'(s)=-\sum_i\pi_i\int |df_i(s)|^2/f_i(s)\,d\mu
                        =-4\bar E(s).
\]
The heat equation acts on the invariant smooth likelihood after the initial projection. Using \(v=s\) in the defining inequality of \(\Gamma_U\) gives
\[
       D_A(s)+\tfrac{s}{4}D_A'(s)\le\Gamma_U(s),\qquad
        (s^4 D_A(s))'\le4s^3\Gamma_U(s).                           \tag{8}
\]
The lower endpoint vanishes since \(D_A(s)\le H(A)<\infty\). Integrate (8) first for this fixed partition. With (7) the integral of \(4u^3(tu)^{-2}\) up to \(s\) is \(2s^2/t^2\). With (6) use
\[
   s^{-4}\int_0^s4u^3\log_+(1/u)\,du\le\log_+(1/s)+1/4
\]
by rescaling. The resulting two bounds are independent of the partition. Taking increasing finite partitions generating the Borel sigma algebra gives (1) by the partition characterization of mutual information. This order avoids any assumed finite information of two identical continuously distributed fields at zero time.

### 3. Localizing the cost by Euclidean translations

For a link set \(B\) in the first configuration write
\[
      \mathcal E_B(s)=
                \iint |d_{B,u}\sqrt{k_s(u,v)}|^2\,d\mu(u)d\mu(v).
\]
For every positive \(s\) the kernel and its derivatives are bounded and it is bounded away from zero at fixed size. Thus by reversibility and integration by parts as above,
\[
                         -F'(s)=4\mathcal E_U(s).                  \tag{9}
\]
The joint law is invariant under simultaneous Euclidean translations because the action, metric and gauge projection commute with them. Every starting time carries exactly \(1/m\) of this average energy when one groups the spatial and outgoing temporal links together. No identity between the energies of different link orientations is required. In particular
\[
        \mathcal E_{U_{S^+(h)}}(s)
           =\frac{|S^+(h)|}{m}\mathcal E_U(s)
           \le\frac{7h n_h(S)}{m}\mathcal E_U(s).                  \tag{10}
\]
An interval of \(h\) consecutive starting times enlarges to at most \(7h\) after the two margins, also on wrapping.

Apply the second inequality in (5) at the initial field to a finite partition of \(U^s\) as the label. The likelihood of a label cell is the average of \(k_s(u,v)\) over that cell under the normalized restriction of \(\mu(dv)\). For its square-root derivative, Cauchy gives a squared norm at most the corresponding average of \(|d_u\sqrt{k_s(u,v)}|^2\). Thus the localized energy is bounded by \(\mathcal E_{U_{S^+(h)}}(s)\) even when the partition breaks time translation. Taking the supremum over finite partitions of the later state and using (9)–(10) gives
\[
         J_S(s)\le C n_h(S)V\log t/h^3+
                      C\frac{h^3 n_h(S)}{tm}(-F'(s)).             \tag{11}
\]
In particular the derivative is that of **full** information. Replacing it by the derivative of \(J_S\) would identify different posterior ensembles.

The Markov semigroup implies that \(J_S\) is nonincreasing by data processing. Average (11) from \(s/2\) to \(s\). Hence
\[
       J_S(s)\le C n_h(S)V\log t/h^3+
               C\frac{h^3 n_h(S)}{tms}\big(F(s/2)-F(s)\big).
\]
For \(ts\ge h^2\) and \(b\ge h\), (1) gives \(F(s/2)\le C mV\log t/h^4\). The second term is at most \(C n_h(S)V\log t/h^3\), proving (2). No monotonicity of \(-F'\) is used.

### 4. Observed bits, translations and limits

Any additional channels on the two readings with separate fresh randomness can only reduce the observed information. In particular (2) controls the ordinary mutual information of one spatial orbit before and after full heat. It also applies when the later configuration is averaged over extra reflection symmetries by an output channel. If either observation is already gauge-invariant, the projection in the definition of \(P_s\) has no effect on their joint law compared with the ordinary heat. Indeed in the expectation of a product of two test functions the self-adjoint projection can be moved to the invariant side by commutation. For two raw gauge-dependent observations we make estimates only for the projected transition. For a random common Euclidean shift independent of the field, use (2) conditional on the shift and then average. Reporting the common shift itself in both readings adds its entropy. A shift selected by inspecting the field requires its own argument.

A useful consequence concerns binary information that is both numerous and predictable. Suppose a list of \(d_*\) bits is drawn from \(U^0_S\) and has joint entropy at least \(a d_*\) nats. Suppose each is predicted from \(U^s\), with average error \(p\le1/2\). With \(h_2\) the binary entropy, whenever \(h_2(p)<a\) and \(ts\ge h^2\),
\[
           d_*\le \frac{C n_h(S)V\log t}
                                {h^3(a-h_2(p))}.
\]
Indeed conditional entropy given the later state is at most the sum of the bit error entropies by the chain rule and comparison with their predictions. Concavity bounds that sum by \(d_*h_2(p)\). Apply data processing and (2). Copies of a single sector bit can have large list length but only \(\log 2\) nats of joint entropy. Such a sector is not excluded by this estimate.

On the trajectory \(m=LM,\ t\asymp\log M\) at fixed \(L\), the times \(s=x^2 m^2/t\) down to \(x=(160\lceil4\log_{3/2}m\rceil)^{-1}\) have \(ts\gg b^2\) for either scale in (3)–(4). Nevertheless the absolute right sides still grow with the spatial volume. The mutual information \(J_S(s)\) differs from the mean log diagonal used in YM-R300. For example the information between an initial observation \(Y\) and the full later state is at most its compressed log diagonal at time \(2s\), by Jensen applied to the conditional transition density, followed by symmetry and the semigroup law. This direction does not turn (2) into an upper bound on that diagonal.

## Not done / not checked

GAP: The estimates depend on the localized slab and pressure hypotheses in YM-R324. The larger-scale version is conditional on their strengthening. No time decay beyond the last certified scale is obtained. In particular no control of a finite number of persistent sectors, no thermal seed and no physical mass gap follow.

## Resume here

Check the starting-time argument on a fixed finite partition in (8) before passing to the continuous state. In (10)–(11), verify that only the exact heat posterior is translated and that its localized energy dominates the energy after taking an arbitrary finite partition. An absolute estimate would need new control on the information surviving after these local costs have been paid.
