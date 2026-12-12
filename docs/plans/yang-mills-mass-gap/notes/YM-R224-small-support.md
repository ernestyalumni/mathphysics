# YM-R224 | What a persistent high likelihood forces on the periodic Wilson field

## Result

Consider the ordinary periodic four-dimensional fundamental \(SU(2)\) Wilson law at time \(m=LM\), spatial periods \(2m\), and \(t\sim a\log M\). Suppose the invariant Poincaré coefficient is at most \(A M^2/t\) on this ring. Suppose also that the absolute strip cost is bounded by a fixed \(B\) at one reference width \(bM\) with its own spatial sides \(2bM\), at the same coupling. Both are open assumptions.

We obtain a sufficient additional condition on the **same unconditioned ring**. Write \(\Lambda(s)\) for the least Dirichlet energy of a unit vector supported on a set of field probability at most \(e^{-s}\), restricted to gauge-invariant functions. For example, it is enough to have
\[
            \Lambda(s)\ge\frac{t}{M^2}\,\omega(s),\qquad
               \frac{\omega(s)}{s^{1/3}}\longrightarrow\infty       \tag{1}
\]
on the finite list \(s_i=2^{i+1}\) for \(0\le i<J\) from Sections 2–3 (empty for \(K\le8\), otherwise \(s_{J-1}<B(2L/b-1)^3/2\)), with common positive \(\omega\). At each fixed \(L\) the list length is independent of \(M\). There is no condition in (1) on larger values of \(s\) than the list requires, meaning that the lower bound on the last level still applies to all smaller supports but need not increase any further. The stated common inputs on arbitrarily fine meshes at each of arbitrarily large fixed \(L\) imply six-percent hits at one fixed multiplier.

In particular, a power \(s^\gamma\) with \(\gamma>1/3\) suffices. A sufficiently large coefficient at power \(1/3\) works too. The finite test below also has a one-level version at a larger required energy. The result concerns a **lower** bound on the energy of a concentrated vector. It does not require that the number of low modes be bounded by a small integer. The separate reference cost pays for multiplicity at one physical width.

## Labels

**conjectured**. Paper argument following YM-R222 on actual screening likelihoods, with the finite Gaussian estimate of YM-R216 and the spatial comparison of YM-R165. Small-support Rayleigh quotients are classical. For spectral profiles on finite Markov chains see S. Goel, R. Montenegro and P. Tetali, *Mixing Time Bounds via the Spectral Profile*, Electronic Journal of Probability 11 (2006), Definitions 1.4–1.5 and Theorem 1.1. We use squared norm in the denominator and a continuous field, and derive the needed implication here. For the distinction between the Poincaré and entropy endpoints see also R. Latała and K. Oleszkiewicz, *Between Sobolev and Poincaré*, arXiv:math/0003043, Definition 1. No physical bounds, numerical measurement or formal replay are supplied by these references.

## Evidence

### 1. A witness on one field

Use the notation and geometry of YM-R222, Sections 1–2. The field probability is \(\mu\), gradients are in the unit round product metrics including the temporal links, and
\[
 \Lambda(s)=\inf\big\{\mathcal E(f)/\|f\|_2^2:
   f\ne0,\ f\text{ invariant in }H^1(\mu),\
    \mu\{f\ne0\}\le e^{-s}\big\},\qquad
              \mathcal E(f)=\int |df|^2\,d\mu .
\]
Use \(+\infty\) for an empty class. This definition uses the essential nonzero set. The possible spatial and time dependence of \(\Lambda\) is implicit. For every \(s>0\) the invariant Poincaré bound with coefficient \(C_P\) implies \(\Lambda(s)\ge (1-e^{-s})/C_P\) by Cauchy–Schwarz. Smooth invariant functions are dense in the invariant form domain by ordinary smooth approximation and gauge averaging.

Let \(m=2l\) and \(C_j\) be the pair of spatial layers \(j,-j\) for \(0<j<l\), with \(C_l=Y\) the opposite layer. For \(1\le u<v\le l\), put \(d=v-u\). Start with any invariant probability density \(h(C_u)\) relative to \(\mu\), set \(\nu=h\mu\), and write \(g=\mathbb E_\mu[h\mid C_v]\). For \(z\ge32\) consider the inequality
\[
            \nu(g>e^z)\le\nu(h>e^{2z})+e^{-z/2}.                   \tag{2}
\]
We claim that a failure of (2) forces a nonnegative invariant function \(F\) on the full field with
\[
  \mu\{F\ne0\}\le e^{-z/16},\quad
  \frac{\mathcal E(F)}{\|F\|_2^2}\le320000\,\frac{tz}{d^2},
       \qquad
  \frac{\|F\|_\infty}{\|F\|_2}\le\sqrt{80}\,e^{5z/4}.              \tag{3}
\]
The witness can be taken from a restricted family specified below. No Poincaré assumption enters this assertion.

Indeed let \(E=\{g>e^z,\ h\le e^{2z}\}\). Failure gives \(\nu(E)>e^{-z/2}\). The event is invariant under gauge transformations, using the invariant versions of both likelihoods obtained by averaging. The invariant conditioned law \(\zeta=\nu(\cdot\mid E)\) has density at most \(e^{5z/2}\) against \(\mu\). Write \(\mathcal D(\zeta)\) for its relative entropy and \(H_\zeta(V)\) for that of its projection to \(V\), in both cases relative to the corresponding reference. As in YM-R222 (8),
\[
 H_\zeta(C_v)\ge z,\quad
 \mathcal D(\zeta)-H_\zeta(C_u)\le\log(1/\nu(E))\le z/2,
      \qquad \mathcal D(\zeta)\le 5z/2 .
\]
The first inequality uses \(\mu(g>e^z)\le e^{-z}\), the second uses the conditional entropy chain rule since only the input density was changed in forming \(\nu\). There is no assertion that the postselected law is Markov.

Use the two-arm Gaussian observations \(Z_{j,s}\) for \(u\le j<v\) and the weight \(w=\mathbf1_{[-1,1]}/2\) of YM-R216 Section 6. For any invariant law \(\sigma\) with density at most \(e^{5z/2}\), put
\[
 \Phi(\sigma)=\sum_{j=u}^{v-1}\int w(s) H_\sigma(Z_{j,s})\,ds.
\]
The endpoint comparison in YM-R222 (7), before any energy bound, gives \(\Phi(\zeta)\ge dz/2\). The reference endpoints are independent given each separating observation. This inequality uses the original Gaussian channel on the postselected field. Also \(\Phi(\sigma)\le d\mathcal D(\sigma)\) by data processing.

Set \(\alpha=d/10\). Maximize \(\Phi-\alpha\mathcal D\) in this capped class. The maximum is at least \(dz/4\), by \(\zeta\). The compactness and affine observation bound of YM-R222 (4)–(5) give a maximizing density
\[
   \rho=\exp\min\{5z/2,B_\rho/\alpha-c\},\quad
         \int\rho\,d\mu=1,\qquad
         z/4\le\mathcal D(\rho\mu)\le5z/2 .                         \tag{4}
\]
Here \(B_\rho\) is the sum of the Gaussian convolutions of the observation log ratios under \(\rho\mu\) against their respective reference observations, integrated with \(w\). Its explicit formula is \(F_{\rho\mu}\) in YM-R222 Section 2. The entropy lower bound follows since the maximum is at most \(d\mathcal D(\rho\mu)\). The Gaussian gradient estimate, with \(Q_w=4\sinh 2<16\), yields
\[
 \mathcal E(\sqrt\rho)\le
    \frac1{4\alpha^2}\int |d B_\rho|^2\rho\,d\mu
    \le \frac{tQ_w}{\alpha^2}\mathcal D(\rho\mu)
    \le 4000\,\frac{tz}{d^2}.
\]
The smooth approximation to the clipped logarithm in YM-R222 justifies the weak gradient bound. Moreover \(\log\rho\) has gradient in each individual link bounded by \(36t/\alpha=360t/d\) almost everywhere, by the same score bound as in YM-R216. A link participates in at most six derivative contributions to this sum, each bounded by \(6t\) before division by \(\alpha\).

Under \(\rho\mu\) the event \(\log\rho\ge z/8\) has probability at least \(1/20\). Otherwise the upper bound \(z/8+(5z/2)/20=z/4\) on the mean would be strict. Take
\[
                       F=(\sqrt\rho-e^{z/32})_+ .
\]
It is in the form domain, with energy no greater than that of \(\sqrt\rho\) by Lipschitz truncation. Its support probability is at most \(e^{-z/16}\) by normalization. On the event just found it is at least \(\sqrt\rho/2\), since \(z\ge32\). Thus \(\|F\|_2^2\ge1/80\), giving (3). In particular the bound on \(\Lambda(z/16)\) need only be checked on these truncated square roots at the distances used. This smaller class can depend on the input likelihood, the chosen layers and the level, so its own infimum need not be monotone in the level. For a uniform test, one may enlarge the family to all normalized invariant densities satisfying the cap, lower entropy and link gradient conditions in this proof. If the energy condition is required for all vectors as in (1), none of the restrictions on the family need be used.

### 2. Finitely many levels

Use the true joint distribution of \(X=C_0,C_j\) and put \(h_{x,j}=dP_{C_j\mid X=x}/dP_{C_j}\). Define \(\tau_j(z)=\Pr\{\log h_{X,j}(C_j)>z\}\). At any \(1\le r<l\), YM-R222 Section 5 gives a product majorant of logarithmic cost at most \(K_0=2\log S_r-\log S_m\). Here \(S_i\) denotes the normalized projected transfer trace, including the constant, at spatial periods \(2m\). Choose any \(K\ge K_0\) and let
\[
    z_i=32\cdot 2^i,\qquad s_i=z_i/16,\qquad
    J=\min\{i\ge0:z_i\ge4K\}.
\]
Assume positive lower bounds \(\Lambda(s_i)\ge\lambda_i>0\) for \(0\le i<J\). Set
\[
   d_i=\left\lceil600\sqrt{t z_i/\lambda_i}\right\rceil,\quad
     b_*=\max\left(1,\sqrt{\frac{8\sqrt{28}}{\pi}tC_P}\right).
\]
Here and in this section assume the unconditioned periodic Poincaré inequality on invariant tests, as in YM-R222 (1). A finite sufficient condition is
\[
  \boxed{\displaystyle l-r\ge\sum_{i=0}^{J-1}d_i+\lceil400 b_*\rceil
          \quad\Longrightarrow\quad
          I(X;Y)<1/100,\quad K_m<1/50.}                             \tag{5}
\]
An empty sum is zero.

The initial tail estimate and the arbitrary-distance estimate of YM-R222 (9)–(10) are
\[
    \tau_r(z)\le 2 e^{-(z-K)/2}\ \ (z\ge K),\qquad
    \tau_v(z)\le\tau_u(z/2)+e^{-z/2}\ \ (r\le u\le v\le l).
\]
For the first estimate use the product majorant and the unit means of its two normalized marginal density ratios. The second follows by charging inputs below \(e^{z/2}\) on an output event of reference probability at most \(e^{-z}\). For each \(x\) the likelihood of \(C_u\) is invariant and propagates to the actual likelihood of \(C_v\) by the reference layer chain. In detail the tilt \(h_{x,u}(C_u)\mu\) shares the \(C_u\) marginal and the subsequent \(C_v\) marginals, \(u<v\le l\), of the law given \(X=x\), for almost every \(x\). Conditioning on the source does not change the forward transitions beyond \(C_u\). The tilt is only used for these marginals. Consequently if \(v-u\ge d_i\), (3) excludes failure of (2) for this input since \(320000/600^2<1\). Averaging in the unchanged source measure gives
\[
                     \tau_v(z_i)\le\tau_u(z_{i+1})+e^{-z_i/2}.
\]

Take \(j=r+\sum_{i<J}d_i\). For each \(i<J\), go through levels \(J-1,J-2,\ldots,i\) in that order, allocating at least the indicated distance to each, ending at \(j\). Extra distance can go to the first step. The subdivision can depend on \(i\) since the terminal law is the same. Then
\[
   \tau_j(z_i)\le 2 e^{-3z_J/8}+\sum_{k=i}^{J-1} e^{-z_k/2}
                 \le 5 e^{-z_i/8}.
\]
For \(z\ge z_J\) use the initial and arbitrary-distance estimates, giving \(\tau_j(z)\le 2e^{-z/8}+e^{-z/2}\). Monotonicity between levels now yields
\[
        \tau_j(z)\le5e^{-z/16}\quad(z\ge32),
        \qquad I(X;C_j)\le32+80e^{-2}<112 .
\]
For the entropy bound integrate the positive part of the log likelihood. No Markov property of a postselected law is used in this propagation.

It remains to use the last \(\lceil400b_*\rceil\) steps or more. Increasing \(b_0\) in the contraction factor of YM-R222 (12) to \(b_*=\max(1,b_0)\) increases that upper bound. Thus at log cutoff \(R=512\),
\[
 I(X;Y)\le
  e\left(1+1/(b_*\sqrt{2+R+\log2})\right)^{-(l-j)}
                               I(X;C_j)
    +R\tau_j(R)+\int_R^\infty \tau_j(z)\,dz+2h_2(\tau_j(R)).
\]
Here \(h_2\) is binary entropy in nats. The first term uses only a fixed cap \(R+\log2\), after replacing discarded mass by a constant. The last three terms are the costs of the discarded probability and the mixing label. The first term is at most \(112e^{-15}\), since \(1+b_*\sqrt{2+R+\log2}\le24b_*\). The other terms sum to at most \((5\cdot528+10\cdot33)e^{-32}\), by \(h_2(p)\le p(1+\log(1/p))\) and monotonicity of this upper bound up to one. The total is less than \(1/100\) even with \(e>2\). Finally \(K_m\le2I(X;Y)\) by the affinity comparison in YM-R222 Section 6. This proves (5).

### 3. The cubic reference

Let \(m=LM\) be even, \(r=bM\), \(b,L\) positive integers, \(L>2b\). Suppose at this mesh and coupling
\[
             K_r\le B,\qquad C_P\le A M^2/t .
\]
Here \(K_r=K(r;r)\) uses spatial sides \(2r\), and \(C_P\) uses the full ring at sides \(2m\), temporal length \(m\). By YM-R165 (1) and positivity of the transfer spectrum, take
\[
       K_0\le 2K(r;m)\le K=2(2L/b-1)^3 B .
\]
If \(J>0\), \(z_{J-1}<4K\), and \(J\) is at most logarithmic in \(2+L\) for fixed \(b,B\). With \(A>0,\ B\ge0\), (1) and the strict inequality
\[
       L/2-b>
          2400\sum_{i<J}\sqrt{s_i/\omega(s_i)}
                 +400\sqrt{8\sqrt{28} A/\pi}                       \tag{6}
\]
give (5) eventually at fixed \(L\) on the common hits. Indeed \(z_i=16s_i\), all the ceilings cost \(O_L(1)\) total, and \(M\to\infty\). Only positive lower bounds at the listed levels are required in this test. The gradient metric is the same for \(C_P\), the small-support energies and the form of YM-R222. At a single fixed \(L\), (6) allows bounds depending on \(L\). The next asymptotic argument uses one common \(\omega\) and an unbounded set of \(L\), each with infinitely many \(M\) satisfying all inputs together at one coupling on each mesh.

For fixed \(A,B,b\) the sum in (6) is \(o(L)\) under (1). Each summand is \(o(s_i^{1/3})\) at large levels, while the sum of \(s_i^{1/3}\) is \(O_{B,b}(L)\) by geometric growth. A fixed initial segment costs only a constant. In particular if \(\omega(s)=c s^{1/3}\) throughout, the sum is at most
\[
             \frac{(K/4)^{1/3}}{\sqrt c(1-2^{-1/3})}.
\]
Thus a sufficiently large fixed \(c\) depending on \(B,b\) works, although (1)'s divergent ratio is a convenient coefficient-free formulation. No sharpness claim applies to this exponent or to the constants. For a single multiplier the finite inequality (5) takes precedence.

There is also a one-level sufficient condition. Along arbitrarily large fixed multipliers choose a real \(s_*=s_*(L)\ge2\) with \(s_*=o(L^2)\). Require only
\[
        \Lambda(s_*)\ \ge\ (t/M^2) U_L,\qquad U_L/L\to\infty .      \tag{7}
\]
For \(s_i<s_*\) use \(\omega=(1-e^{-2})/A\) from ordinary variance. For the rest use \(\omega=U_L\) by monotonicity. The two sums in (6) are respectively \(O_A(\sqrt{s_*})\) and \(O_{B,b}(\sqrt{L^3/U_L})\) and hence \(o(L)\). Condition (7) uses the full small-support inequality at \(s_*\) rather than only the special witnesses of Section 1 at that one level. For the restricted version, all the higher tested witnesses must be covered as well.

The physical quantifiers are the following. Require the inputs simultaneously at arbitrarily large \(M\) for each of an unbounded list of fixed \(L\), with the same \(A,B,b\) and the stated growth along that list. Choose one sufficiently large such \(L\) first, then take its hits. This yields \(K_m<1/50<\log(53/50)\) at arbitrarily fine meshes. We have not exchanged the two limits.

### 4. Other ways to state the input

Let \(\mathcal L\) be the nonnegative generator of the invariant gradient form on the ring, and \(\Pi_E\) its orthogonal spectral projection on \([0,E]\), including the constant. For \(s\ge2\), a sufficient condition for \(\Lambda(s)\ge E/3\) is
\[
                  \|\Pi_E\|_{L^2\to L^4}\le e^{s/8}.              \tag{8}
\]
Indeed for any \(S\) of probability at most \(e^{-s}\), a unit vector \(u\) in this band satisfies \(\|\mathbf 1_S u\|_2\le e^{-s/4}\|u\|_4\le e^{-s/8}\) by Hölder. Duality bounds \(\|\Pi_E f\|_2^2\) by \(e^{-s/4}\|f\|_2^2\) for any \(f\) with this support. The remaining energy is at least \(E(1-e^{-s/4})\|f\|_2^2\), which suffices. In (7) one could thus use only one spectral band and one moment bound. This is a bound on **all superpositions** in the band. An estimate on one chosen eigenbasis would leave the cost of the superpositions uncontrolled.

An invariant logarithmic Sobolev inequality \(\operatorname{Ent}_\mu(f^2)\le 2C\mathcal E(f)\) implies \(\Lambda(s)\ge s/(2C)\) by the relative entropy of a probability supported on mass \(e^{-s}\) or less. YM-R216 uses such an inequality more directly. YM-R197 uses small-support estimates to bound a spectral **count** on stationary blocks or related spatial marginals and charges support sizes that depend on the mesh. The present test instead works on a single finite periodic field, asks for concentration bounds at fixed probabilities once \(L\) is selected, and brings in one absolute reference bound. Neither set of estimates is assumed to imply the other.

## Not done / not checked

GAP: no lower bound beyond ordinary variance is supplied for the physical small-set energies. The unconditioned coefficient \(C_P\) itself and \(K_r\le B\) at physical running are unproved. The tests allow a different bare parameter on each mesh, but all comparisons on one mesh use exactly the same parameter. There is no unconditional seed, continuum construction or mass gap.

## Resume here

Try to exclude (3) only for the indicated functions. These come from likelihoods with many small link derivatives on a consecutive set of two-arm crossings. A large number of low modes is allowed provided superpositions do not concentrate too strongly. Compare the one-band test with a single exponent in a Beckner inequality.
