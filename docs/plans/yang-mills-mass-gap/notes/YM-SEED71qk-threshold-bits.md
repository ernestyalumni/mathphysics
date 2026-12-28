# YM-SEED71qk. Sparse random threshold bits at unrestricted list size

## Result

Use the separated Wilson sites and actual history \(H_0\) of SEED71qi. Thus \(s\ge\beta,\ 2\le k\le s/2,\ r=\lfloor\beta^{1/4}/16\rfloor\), and \(2\le d\le r/16\). All N link readings \(V_i\) have the margins in SEED71qh and tail separation at least \(10r\). \(W_i\) is the raw separator at anchor radius \(3r\). Take \(A=S\), or T with the same support restrictions as before. For an extra observation Y write
\[
           {\cal G}(Y)=E\big(E[A\mid H_0,Y]-E[A\mid H_0]\big)^2 .
\]
This note constructs a public-random experiment Z using only \(H_0\), the \(W_i\) and randomness independent of the field. It satisfies the **exact** inequality
\[
                         \boxed{{\cal G}(V_1,\ldots,V_N)
                                          \le {\cal G}(Z)} .       \tag{1}
\]
There is no size-dependent approximation error. In particular N can grow exponentially in \(\beta\), subject to the stated geometry.

Fix \(\zeta,\eta\) with \(0<\zeta<1/33,\ 0<\eta<1/2-33\zeta/2\), and let \(d\le\beta^\zeta\). For any fixed \(K\ge2\) and sufficiently large coupling the experiment uses these readings.

* Supply the positions of exceptional sites. Each has unconditional probability at most \(q=\beta^{-K}\) of being exceptional. No independence between their flags is needed. At these sites send an exact random index, finite almost surely.
* Among the other sites select independently at public rate
\[
                 \alpha=C_{K,\eta}d^{33/2}\beta^{-1/2+\eta}
                                         \log^{9/2}(2\beta).       \tag{2}
\]
For each selected site disclose **one bit** testing its true conditional density against a public random threshold. Send nothing from any unselected ordinary site.

With the independent public seeds excluded, the total expected length in bits, including the flag list and exceptional indices, is at most
\[
                \boxed{1+N\big[\alpha+C_K q\log(2\beta)\big].}    \tag{3}
\]
For \(d=\lfloor\beta^{1/40}\rfloor,\ \eta=1/80\), the selection rate is \(O_K(\beta^{-3/40}\log^{9/2}(2\beta))\). At growing N the expected number of bits is \(o(N)\). Z includes all public randomness. This is an information comparison with the original Wilson forecasts, without a computational claim for evaluating them. In particular a sparse experiment can still predict a single sign very well.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED71qh–qj. The PI checked a threshold comparison with an absolute factor. Three author-side readers separately checked the sharp threshold inequality, the need for a center inside the envelope, and the exceptional-site public rejection protocol. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED60-rotation SEED71f-restoration SEED71qh-early-levels SEED71qi-sparse-separators SEED71qj-forecast-labels
do
    git show 6b0def122:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. A single binary test under any prior

At a fixed background let a latent variable W have an arbitrary law, with sign A. Suppose V has conditional density \(p_w(v)\) against a common measure \(\nu\) given \(W=w,A\), independent of A at w. Suppose \(0\le l(v)\le p_w(v)\le u(v)\) almost everywhere. Define
\[
             k(v)=(\sqrt{u(v)}-\sqrt{l(v)})^2,\qquad
             \kappa=\int k(v)\,d\nu(v).
\]
When \(\kappa\le\alpha\le1\), consider the following experiment.

With probability \(1-\alpha\) reveal nothing. Otherwise, with probability \(\kappa/\alpha\), choose v with density \(k/\kappa\) and z uniformly in \([l(v),u(v)]\), independently of the latent pair. Reveal v,z and the bit \({\bf1}_{p_W(v)>z}\). For the unused probability send a constant bit with its public choice. If \(\kappa=0\) all bits are constant. Its gain in squared sign prediction is at least the gain of V.

To prove this put \(b(W)=E[A\mid W]-E A\) and fix v with \(R=u-l>0\). At a given z write \(B_z={\bf1}_{p_W(v)>z}\), \(p_z=E B_z\), and
\[
              g_z=\frac{(E[b B_z])^2}{p_z(1-p_z)}
\]
with value zero on deterministic bits. This is their exact squared gain. With a bar denoting uniform averaging over z, \(E p_W(v)=l+R\bar p_z\) and \(E[b p_W(v)]=R\,\overline{E[b B_z]}\). Cauchy and concavity of binary variance give
\[
 \frac{(E[b p_W(v)])^2}{E p_W(v)}
      \le\frac{R^2\bar p_z(1-\bar p_z)}{l+R\bar p_z}\ \bar g_z
      \le k(v)\bar g_z .                                          \tag{4}
\]
Indeed for \(x\in[0,1]\),
\[
    l+Rx-(\sqrt u+\sqrt l)^2x(1-x)
                       =(\sqrt l-(\sqrt u+\sqrt l)x)^2.
\]
Use zero contribution for zero density or a zero-width interval. Integrating (4) proves the assertion. It works for every posterior on W using the same envelopes, even if the information outside this site changes that posterior.

### 2. Actual independent channels given the separators

Work at \(H_0\) in the framed group coordinates of SEED71qj §1, with probability Haar \(\nu\). Let \(P_w\), density \(p_w\), be the law at a site given its local fixed readings and \(W_i=w\), suppressing i. Let \(P_0\) be its mixture given \(H_0\) alone. The simultaneous conditional law of the framed \(V_i\) given \(H_0,(W_i)_i,A\) is the product of these kernels. In fact the open anchor interiors are disjoint, no face meets both interiors or connects one to its exterior across its pinned separator, and all fixed inside readings are local raw links. The sign and any nonlocal coordinates in \(H_0\) are exterior to every interior by SEED71qi §1. Factor the original density after pinning the separators and then disintegrate over the local readings. This proves the joint product assertion, even though the \(W_i\) themselves may be strongly dependent.

We may therefore realize all original link readings by fresh draws from these kernels given the latent field \((H_0,(W_i)_i,A)\), for the purpose of comparing these joint laws. The orientation changes use only \(H_0\). By SEED71qi (4) at the assignment with other sites absent, for every fixed \(p>1\)
\[
             \|h^2(P_{W_i},P_0)\|_p\le C_p\epsilon,
              \qquad \epsilon=d^{15}\beta^{-1/2}.                 \tag{5}
\]
Here \(h^2(P,Q)=\int(\sqrt p-\sqrt q)^2\,d\nu\). This estimate keeps the actual random pins. No assertion at every possible pin value is used.

### 3. A flag and a small envelope on each remaining fiber

Take \(B=2K+12\), \(e=\beta^{-B}\) and \(b=\beta^\eta\epsilon\). Use the positive cap \({\cal D}_{\rm in}\) in SEED71qj §1 with radius \(C'_K\delta\sqrt{d\log(2\beta)}\), \(\delta=\beta^{-1/2}\), in imaginary coordinates. Take \(C'_K\) large enough that \(E P_{W_i}({\cal D}_{\rm in}^c)\le\beta^{-B-K-2}\) by the full tail in SEED60 (1) on the width-one detour strip. The same tail supplies the cap estimate used in SEED71qj §1. Flag a site if either
\[
             h^2(P_{W_i},P_0)> b
           \quad\text{or}\quad P_{W_i}({\cal D}_{\rm in}^c)> e .
\]
These flags use only \(H_0,W_i\). Markov at a fixed order \(p>(K+2)/\eta\) in (5), and first-moment Markov for the cap, give the claimed probability at most \(q\) for sufficiently large \(\beta\). There is no union bound over the N sites.

At fixed \(H_0\) take the conditional family of unflagged forecasts at i. Ignore a null family, and if its total conditional mass is zero use a dummy ordinary experiment. For a nonempty family put \(\bar P\) equal to its conditional mixture. For almost every member of this family
\[
                         h^2(P_w,\bar P)\le4b                     \tag{6}
\]
by passing through \(P_0\) and using joint convexity. The centering law \(\bar P\) lies inside the envelope even if \(P_0\) does not.

Let \({\cal D}\) have twice the inner radius. On \({\cal D}\) let u be the conditional essential supremum of the unflagged densities plus e and l their conditional essential infimum. The envelopes can be taken jointly measurable. For instance take conditional quantiles at a countable dense set tending to the extrema, and extend by continuity there before adding e. At fixed regulator the density peaks are bounded by \(C\beta^{3/2}\) by SEED71qj (3), and the log densities are \(6\beta\)-Lipschitz in ambient chord distance by the actual mixture formula. This supplies a common finite Lipschitz modulus. Equivalently the bounds are needed only almost everywhere for product integration. Under subsequent conditioning each site remains within its assigned envelope almost surely by the tower property.

On \({\cal D}^c\) use \(l=0,\ u=C\beta^3 e\). Indeed a chord ball of radius \(1/\beta\) around any such point stays outside the inner cap for large \(\beta\). Its Haar mass is at least \(c\beta^{-3}\). The log-Lipschitz bound and the tail condition on every unflagged kernel prove this upper envelope.

### 4. Bounding the envelope without replacing the channel

On \({\cal D}\), SEED71qj (3)–(4) gives a single space of real functions of dimension at most \(D=C_K d^{3/2}\log^{9/2}(2\beta)\), approximating each \(p_w\) and \(\bar p\) to supremum error e. Use the unrounded polynomials \(t_w,\bar t\). In the weighted space with measure \({\bf1}_{\cal D}d\nu/u\) we have
\[
   \int_{\cal D}\frac{|t_w-\bar t|^2}{u}\,d\nu
       \le 2\int_{\cal D}\frac{|p_w-\bar p|^2}{u}\,d\nu+8e
       \le 32 b+8e .                                               \tag{7}
\]
Use \(u\ge e\) for the polynomial error and \((\sqrt{p_w}+\sqrt{\bar p})^2\le4u\) for (6). If \(J(v)\) is the sum of squares of a weighted orthonormal basis of this space on its support, then \(\int_{\cal D} J/u\,d\nu\le D\). By Cauchy
\[
        |p_w(v)-\bar p(v)|\le \sqrt{(32b+8e)J(v)}+2e .
\]
The same bound works for the conditional essential deviations, for almost every v. In particular \(u-l\le2\sqrt{(32b+8e)J}+5e\) on the cap. Integrating gives
\[
 \kappa\le \int_{\cal D}(u-l)^2/u\,d\nu+C\beta^3 e
             \le C[D(b+e)+\beta^3 e]\le\alpha                    \tag{8}
\]
with (2) and a sufficiently large constant. The condition on \(\zeta,\eta\) ensures \(\alpha<1\) eventually. The polynomials are only used to prove (7)–(8). In SEED71qj (4) the span contains the unrounded and rounded polynomials before clipping. If a normalized trial in the same span is desired, add the uniform error bound times the cap indicator before normalizing instead of clipping. Its first-norm error obeys the same order bound. The bit in (4) tests the **exact** density. Therefore (8) creates no additive error proportional to N.

### 5. Exceptions and comparison at joint histories

First reveal all flag positions. This can only increase the expected posterior square when the original V list is observed as well. At a flagged site use independent public proposals \((Y_j,U_j)\) with \(Y_j\) Haar and \(U_j\) uniform on \([0,1]\). Send the first index J with \(U_J\le p_w(Y_J)/M\), where \(M=C\beta^{3/2}\) is a uniform Haar peak bound. Conditional on the latent values before using these fresh proposals, J is geometric with success \(1/M\), and \(Y_J\) has law \(P_w\) by rejection sampling. The public proposals and index determine \(Y_J\), so this observation has at least the gain of the original link. It may reveal additional information. The comparison does not require equality of their posteriors.

At an unflagged site perform §1 at the envelope for its original \(H_0\), using fresh public randomness for selection, any padding, v and z. For each fixed \(H_0\) and flag list replace the original channels one at a time, conditioning at each replacement on **all other outputs**. By §2 the original site kernel at given latent values is unchanged, and the local public seeds are independent of these other observations. Thresholds and proposals are implemented by public seeds using the known \(H_0\). The flag list is a function of the latent values. It therefore only restricts their law before using the fresh channels. The comparison in §1 applies at every resulting posterior, and the flagged-site comparison applies by the same conditional argument. Summing the nonnegative changes in expected posterior square proves (1). This argument compares joint sign gains. It gives no general simulation of the good kernels by binary observations.

For the length in (3), the flag list has a prefix code with lengths at most one plus the negative base-two log of its product Bernoulli-q reference mass, by rounding up and the Kraft inequality. Its true mean length is at most \(1+N h_2(q)\) with binary entropy in bits because every flag probability is at most \(q<1/2\). On flagged sites use the positive-integer code sending the number of binary digits minus one in unary followed by the remaining digits. Its length at J is \(1+2\lfloor\log_2 J\rfloor\). The conditional expectation over proposals is at most \(1+2\log_2 M\) by Jensen. Good-site locations selected for a bit are known from the flags and independent public seeds. Summing gives (3).

One can also cap the proposal list. For \(N\le\exp(C_0\beta)\) use \(\lceil M(C_0+\tau)\beta\rceil\) proposals and a distinct overflow index, with fixed \(\tau>0\). The probability of any overflow is at most \(e^{-\tau\beta}\) in the joint coupling by the geometric tail. Each exceptional index now takes \(O_{C_0,\tau}(\log\beta)\) bits. An additive \(4e^{-\tau\beta}\) on the right of (1) suffices because posterior square is the supremum over \(|g|\le1\) of \(E[2Ag-g^2]\), with integrands in \([-3,1]\). Encode the capped and exact transcripts on a common space, agreeing off overflow. The flag code has finite length for every flag list. The public inputs can still be continuous.

### 6. What remains in the physical experiment

For \(N\le C s^2 k\) at the issued fixed physical side with \(\log s=O(\beta)\), the capped version has the displayed exponential accuracy. The uncapped version holds at every finite size in the stated range. In the notation of SEED71qi (8), it gives
\[
 E m_f^2\le E m_c^2+E(m_0-m_c)^2+{\cal G}(Z)
                                             +{\cal R}_{\rm after}.
\]
Both the earlier supplied levels and the gains of all later unselected rows are those of the **original** experiment. No subsequent update is evaluated using a public bit as though it were a raw link.

## Not done / not checked

**GAP:** No small bound on \({\cal G}(Z)\) is established. A sublinear number of bits can determine a sign. The argument uses separated sites and leaves the other restoration data in the budget. The conditional integrals, envelopes and public real-valued random variables are mathematical observations. Evaluating them from finite arithmetic or samples would require an additional error analysis. Keep the original cutoff first at each fixed issued index and then the outer returns. Neither a full sign estimate nor a continuum gap follows.

## Resume here

Test for sign correlation in the actual flagged sector and the selected threshold bits. The flag positions themselves can carry signal. A useful next estimate must include them or prove a separate upper bound for their information.
