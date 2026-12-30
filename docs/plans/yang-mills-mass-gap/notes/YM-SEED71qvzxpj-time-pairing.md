# YM-SEED71qvzxpj. Measuring the loss of pairing information across time scales

## Result

Write \(Z_h=\operatorname{Tr}T^h\) for the ordinary positive SU(2) Wilson transfer, \(H=Z_{2m}/Z_m^2\), even m, spatial cube of side \(2m\). The same spatial volume \(V=(2m)^3\) and coupling t are used throughout. Start with two ordinary independent m-rings. At each of a nested sequence of sets of times, §2 gives a **nonnegative contribution** computed by a pairing change on the retained variables. Their sum is a lower bound on H. The sum can attain H with exact conditional couplings. It uses no samples from a joined ring or absolute normalization for a signed measure. A single level can be used without the others.

The losses being tested are differences of integrals of **absolute values** of products of two-by-two determinants. At genuine Wilson coupling \(\log m\asymp t\to\infty\), the entire sum through a mesh of gaps at most \(t^{1/40}\) is exponentially small in the number of disjoint curvature tests. Thus any useful contribution in this scheme has to involve longer arcs. Even an update replacing almost all of the field can be ineffective if it retains suitable readings in a narrow spatial tube. This follows from the ordinary Wilson estimates of PC. At larger gaps the required average remains open.

**Conjectured** paper argument. **Source-claims** for the positive symmetric transfer, PC (1) and its disjoint-box proof. R13 treats two opposite time cuts. PB uses a fixed pair of half-cylinder pins with stationary changes of one arm. The method here gives additive certificates on many different sets of retained times. The PI independently checked that the tube can have logarithmically many test boxes. No computational experiment.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 2e31c49a6 "$N" | grep -E 'R13-replica|SEED71qvzx(p[abc]|os)-'
~~~

## 1. Two positive laws and one signed difference

A coordinate x is an ordered pair of spatial fields. For \(A=T^b\) define kernels on pairs
\[
 B_b(x,y)=\tfrac12(a+d),\qquad C_b(x,y)=\tfrac12(a-d),\qquad
 a=A(x_1,y_1)A(x_2,y_2),\quad d=A(x_1,y_2)A(x_2,y_1).
\]
They are the powers of the two-copy transfer followed by the symmetric and antisymmetric orthogonal projections. Hence \(B_b B_c=B_{b+c}\) and \(C_b C_c=C_{b+c}\) by kernel composition. The letter \(|C_b|\) will denote the **pointwise** absolute value of the kernel. The operator absolute value would give a different formula.

Take a nonempty set A of times modulo m, with successive gaps b summing to m. On the ordered pairs at these times define two densities against product probability Haar
\[
      M_A=Z_m^{-2}\prod_{\rm cycle} B_b,\qquad
      N_A=Z_m^{-2}\prod_{\rm cycle} C_b,\qquad
      F_A=N_A/M_A.
\]
The notation A for a set of times below is distinct from a single transfer power above. All these products are invariant under independent swaps of the two labels at each time, because there are two incident edges. \(|F_A|\le1\).

The densities \(p_A=M_A+N_A\) and \(q_A=M_A-N_A\) have masses 1 and H. To sample \(p_A\), take two short rings and use random independent fair orders of the two slices at each time. For \(q_A/H\), take a single joined ring and use the slices separated by m as each pair, also with random orders. Expanding the products verifies both statements. In the first expansion each even-parity list of crossed connections has coefficient \(2^{1-|A|}\), the frequency obtained by ordering the slices. In the second only the odd lists occur with that same coefficient. This continues to hold at a single anchor using a loop of length m. Both M and N are consistent on deleting times by the two composition laws. In particular \(\int M_A=(1+H)/2\), \(\int N_A=(1-H)/2\). Division of M by its mass defines a common probability under which \(F_{A'}=E[F_A\mid A']\) when \(A'\subset A\), using the indicated retained arrays.

Set
\[
              L_A=\int |N_A|,\qquad
              D_A=\int\min(p_A,q_A)=(1+H)/2-L_A .                 \tag{1}
\]
Then \(D_A\) increases as times are removed and \(0\le D_A\le H\). At two opposite times, \(N_A\) is a square by symmetry, so \(D_A=H\). Here \(F_A=((a-d)/(a+d))^2\) and \(q_A/p_A=2ad/(a^2+d^2)\) almost everywhere. At a single time the same conclusion holds by positivity of the two-by-two Gram matrix of \(T^m\). None of these equalities supplies the long transfer powers.

## 2. Additive tests from only short initial fields

Fix \(A_0\supset A_1\supset\cdots\supset A_d\) ending at opposite times. The identity
\[
              H=D_{A_0}+\sum_{j<d}(L_{A_j}-L_{A_{j+1}})           \tag{2}
\]
has only nonnegative terms. The first term is the short mean of
\[
     g(F_{A_0})=\min(1,(1-F_{A_0})/(1+F_{A_0})).
\]
Set \(g(-1)=1\). The following test does not require evaluating a determinant at the coarser times.

At step \(A=A_j,\ A'=A_{j+1}\), let K be any Markov kernel preserving \(|N_A|\) and fixing the retained \(A'\) coordinates. Use the same rule at both signs. With an initial ordered observation X of the two ordinary short rings at A, draw \(Y\sim K(X,\cdot)\). Then
\[
    \boxed{\quad
      2 E_{\rm short}\left[
            \frac{(F_A(X))_+}{1+F_A(X)}
                  1_{\{F_A(Y)<0\}}\right]\ \le L_A-L_{A'}.
          \quad}                                                   \tag{3}
\]
Use zero at \(F_A=-1\). The whole random variable including the factor two is in \([0,1]\). In particular a proposal, or a list of proposals, preserving the absolute product can be used without an initial equilibrium sample from that product. The positive starting factor converts the actual short pins to \((N_A)_+\).

For proof, integrate the two densities \((N_A)_+\) and \((-N_A)_+\) over the deleted variables at fixed retained z, getting \(u(z),v(z)\). Their difference is \(N_{A'}\). The decrease in the integral of the absolute value is \(2\int\min(u,v)\). The positive-to-negative stationary flow of K at z is at most both u and v, proving (3). It reaches the upper bound by switching from the larger sign with probability equal to the smaller mass divided by the larger and always switching from the smaller. When switching, draw from the normalized conditional target of the receiving sign. For zero masses use the identity. This also proves attainability in (2) with exact conditionals, without any assumption that these operations are cheap.

For an explicit computable acceptance rule with exact fine kernels, propose changes only at deleted times using a symmetric proposal and use the Metropolis ratio of the absolute determinant products. Include holding on rejection. The ratio cancels on untouched edges. Zero starting density has zero weight in (3). A single attempt or a fixed composition preserves the intended measure. The next test at a different level uses the original short distribution again. Carrying over the output of the previous test would need a separate argument. All tests can use the same pair of rings with fresh auxiliary choices. Each summand has its own expectation bound, so shared inputs do not invalidate the sum. Multiplying one uniformly selected term by \(d+1\) also suffices. The coarse-to-fine accuracy of every kernel evaluation used for acceptance must be paid if transfer powers are approximated.

Thus a certified mean sum of at least \(17/18\) suffices for \(K_m=-\log H<.061\). With \(x_i=(\lambda_i/\lambda_1)^m\) including multiplicities and \(S=\sum_{i\ge2}x_i\), one has \(H\le1/(1+S)\) and \(H\le(1+S^2)/(1+S)^2\). The first implies \(S\le1/17\), so the second gives \(S\le17-12\sqrt2<.030\). This criterion still requires actual means.

## 3. Recovering the full loss from positive semidefinite updates

If K is self-adjoint positive semidefinite on the stationary measure, (3) can lose a factor of two. Indeed the flip flux at a pin is at most \(uv/(u+v)\) by applying positivity to the centered sign indicator. Conditional redraw attains that flux. The PI suggested using the clipped odds of the flip probability for an exact redraw. The following proof makes the same prescription safe for **every** positive semidefinite stationary K, including partially relaxed updates.

At fixed z use \(\alpha,\beta\) for the two measures of masses u and v, supported on the positive and negative sets. Write \(p(x)=K(x,\text{negative})\) for a positive x. Then
\[
            \int\frac{p(x)}{1-p(x)}\,d\alpha(x)\le v .            \tag{4}
\]
In particular \(p=1\) is an \(\alpha\)-null event. To prove this let f equal one on the negative set and \(-r(x)\) on the positive set for a bounded nonnegative r. The positive-to-positive block has quadratic form at most \(\int (1-p)r^2\,d\alpha\) by \(2r(x)r(y)\le r(x)^2+r(y)^2\) and reversibility. Thus
\[
  0\le \langle f,K f\rangle
       \le v-\int [p+2pr-(1-p)r^2]\,d\alpha .
\]
Use \(r=\min(M,p/(1-p))\) with the extended odds at 1 and let M increase. Monotone convergence proves (4). Positivity here is required on the fibers, which holds for example for exact conditional redraws and compositions \(L^*L\) with L stationary and pin preserving. If assumed on the whole space it disintegrates by multiplying tests by arbitrary pin indicators and using a countable dense test family.

Consequently one can replace the final indicator in (3) by \(g_*(p(X))\), where
\[
                g_*(p)=\min(1,p/(1-p)).
\]
The new integrand is at least as large in conditional expectation. Its integral on every positive fiber is at most \(\min(u,v)\) by (4) and the cap. An exact redraw has \(p=v/(u+v)\), giving equality even for unbalanced masses.

There is a bounded finite experiment for this nonlinear correction. Starting from the **same original X** run independent K trials, giving a walk from zero with increment \(+1\) on a negative output and \(-1\) otherwise. Use the indicator of hitting \(+1\) by trial n. The eventual hit probability is \(g_*(p)\). Indeed the first hit at \(2j+1\) has probability
\[
          \frac{1}{j+1}\binom{2j}{j}\,p^{j+1}(1-p)^j.
\]
This counts paths staying nonpositive up to the last step by reflection at their first positive step. The Catalan generating function sums these probabilities to the clipped odds, including the limits at 0, \(1/2\), and 1. Each term is at most \(C(j+1)^{-3/2}\) by \(4p(1-p)\le1\) and the central binomial bound. Thus finite truncation **underestimates** the score by at most \(C/\sqrt n\), uniformly. One can also use the available flip probabilities when they are evaluated without noise. Plugging an empirical frequency into the nonlinear odds would not have this guarantee.

A direct special case starts from two ordinary short rings with a single global bit for the closure, before any projection or grouping into time steps. Use the unnormalized common measure on fields and bit with components \(P_0,H P_1\), the probability of two short rings and H times the probability of a joined ring on the raw arrays of PA. Their unnormalized densities share one unknown multiplier. For **any** positive semidefinite stationary K on this space, (4) gives
\[
                 E_{P_0}g_*(\Pr_K(0\to1\mid X))\le H.             \tag{5}
\]
The finite walk gives a certified lower mean without knowing H or either normalizer. A sample from full equilibrium would have flip probability \(H/(1+H)\), giving equality. A single explicitly evaluable example uses any stationary L and its reversal. The PA forward and reverse protocols with the Barker acceptance of PB §4 also give a positive semidefinite K on the full space by the same completed-square identity. The value of the mean for any useful physical protocol still needs a bound.

For a simpler correction using only single-trial means, let \(T_j\) be the left side of (3) divided by two. Conditional positivity and Cauchy give
\[
                L_{A_{j+1}}^2\le L_{A_j}^2-4L_{A_j}T_j .
\]
Indeed integrate \((u-v)^2/(u+v)=u+v-4uv/(u+v)\), then use \(T_j\le\int uv/(u+v)\). Under a hypothesis \(H\le h\), begin with any upper bound \((1+h)/2-D_{\rm low}\) using a lower bound on \(D_{A_0}\). At each level the current upper bound x must be at least \(4T_j\) and may be replaced by \(\sqrt{x(x-4T_j)}\), increasing in the supplied x on that domain. Smaller certified nonnegative \(T_j\)'s are safe. The result must be at least \((1-h)/2\). Violating any necessary inequality rejects the hypothesis. This single-trial version came from the PI's review. It can lose precision from the pinwise Cauchy step.

## 4. How much can come from small time gaps?

Fix \(0<\delta\le1/5\), \(b_*\le t^{1/40}\) an integer, \(R_*=C_\delta b_*^{1+\delta}\), enlarged to an integer. Choose a deterministic packing of J spatial boxes of radius \(R_*\) with gaps of at least three and use the same boxes at every time. Any
\(1\le J\le c_\delta V/R_*^3\) is possible. Retain in each box the spatial links of both copies, modulo gauge and a common permutation of the two copies per time. Call this a tube observation. For smaller gaps b use the corresponding inner boxes of radius \(R(b)\) in the same packing. PC applies also to this restricted packing. Its bad-pin argument uses only the selected four-dimensional boxes and a joint tilt on \(O(JR(b)^4)\) faces. The conditional concentration uses those J boxes alone.

For a time set A with every cyclic gap at most \(b_*\), the tube observation determines a test E satisfying
\[
       P_0(E^c)+P_1(E)\le C |A| e^{-cJ},\qquad
                           D_A\le C |A| e^{-cJ}.                  \tag{6}
\]
Here \(P_i\) denote the two **normalized** ordinary rings experiments. For each consecutive pair of times test all four possible connections by PC. For a true match the two readings occur at lag b on the same ring. For a wrong match they come from independent rings in orientation zero and are separated by at least \(m-b\) on the joined ring. PC §4 applies in all four cases, including at the time wrap. Each gap thus admits the right pairing by majority vote except with probability \(Ce^{-cJ}\). Use an arbitrary measurable order from the retained readings at each time, for example a trace on one fixed plaquette, with ties on a null set. Equivalently require a unique near matching on every edge and use the conjugacy class of the product around the cycle. This removes dependence on ordering. Declare E when the recovered parity is even. A union bound over the candidate edges of the actual ordered paths proves the first inequality. One may first carry out the four comparisons on the original labels, so a data-dependent ordering introduces no selection bias. The overlap of the full anchors is at most \(P_0(E^c)+H P_1(E)\), giving the second inequality. In particular all the contributions in (2) up to and including any such mesh, in total, are bounded by (6). This holds for ideal couplings as well.

There is a simultaneous form. On the full array of pairs at all times, carry out these comparisons for every forward lag \(1\le b\le b_*\). Except on a set of probability at most \(C m b_* e^{-cJ}\) under **each** orientation, every short arc has the true pairing. On this event every such mesh recovers the same parity. This single union bound covers exponentially many meshes and permits the following statement about transitions.

Consider a kernel preserving the two-component law of (5). Suppose every transition has **some** common mesh with gaps at most \(b_*\) on which the tube readings agree between its two endpoints, up to site gauges and a swap of the two arrays at each mesh time. The mesh may be selected after seeing the move. Then
\[
                   \Pr_{P_0}(0\to1)\le C m b_* e^{-cJ}.           \tag{7}
\]
In the stationary flow a first endpoint in one component and a second in the other cannot both be good, by the common mesh. The two endpoint marginals are equal to the same stationary law. Charging the exceptional sets and using its unnormalized masses 1 and \(H\le1\) proves (7). For a fixed list of M such kernels, the path measure started from \(P_0\) is dominated at every step by this unnormalized stationary law. Thus the probability of any change is at most M times the bound. Intermediate transitions individually have to satisfy the stated conditions. A composite nonequilibrium move is subject only to a check on its actual stationary endpoints.

For example an exact conditional redraw of a slab of less than \(b_*\) consecutive time levels preserves a qualifying mesh. So do parallel changes with suitable untouched time anchors, even if almost all spatial data are replaced everywhere else. The list of meshes and even the portion updated need not be the same from step to step. With \(J=C_A\log m\) the right side can be made at most \(m^{-A}\) for any fixed A, while the number of spatial links retained per anchor is \(O(R_*^3\log m)=o(V)\). With a full packing it is exponentially small in \(V/R_*^3\). The same estimates control (5), since \(g_*(p)\le2p\). This is a restriction on moves retaining the specified observations. It gives no smallness conclusion for a move modifying the relevant trajectories throughout time.

## 5. Reducing the number of repeated trials

The PI proposed a second stopping rule. Put an additional absorbing boundary at \(-L\) for a positive integer L. Let \(g_L\) be the probability of hitting \(+1\) first and \(\tau_L\) the time to either boundary. Then
\[
       0\le g_*(p)-g_L(p)\le1/(L+1),\qquad
                          E\tau_L\le2(L+1).                        \tag{8}
\]
For \(p<1/2\) and \(r=p/(1-p)\), the two-boundary recurrence gives the difference \(r^{L+1}/\sum_{k=0}^L r^k\), at most \(1/(L+1)\). For \(p\ge1/2\) use monotonicity and the fair value \(L/(L+1)\). The recurrence for the mean time, or optional stopping for the drift, gives
\[
                   (2p-1) E\tau_L=(L+1)g_L-L.
\]
The stopping time has finite mean by considering blocks of \(L+1\) steps in the more likely direction. For \(p<1/2\), use the first bound to get \(L-(L+1)g_L\le(L+1)(1-r)\). For \(p>1/2\) set \(r=(1-p)/p\). Then the right side equals \(\sum_{k=0}^L(r^k-r^L)/\sum_{k=0}^L r^k\le L(1-r)\). At fairness the mean is L from the quadratic recurrence.

There is a further saving for estimating the **unconditional** lower mean. Let \(L_j=2^j\) in this paragraph only. For one fresh positive start use the same walk up to \(\tau_{L_j}\) to compute both the success indicator at \(L_j\) and, when \(j>0\), that at \(L_{j-1}\). Take their difference, using zero as predecessor at level zero. The difference is nonnegative with second moment at most \(2^{1-j}\) by (8). The starting factor in (3), including the two, is at most one, so the same bound applies to the scored difference. This includes the global version (5) with factor one. Different samples and levels can use independent starts. With \(k=\lceil\log_2(2/\epsilon)\rceil\), take
\[
               n_j=\left\lceil C(k+1)2^{-j}/\epsilon^2\right\rceil,
                       \quad 0\le j\le k.
\]
Sum the separate sample means. The expectation is the lower mean for cutoff \(2^k\), within \(\epsilon/2\) of the infinite-walk mean. The variance is at most \(2\epsilon^2/C\). Thus for sufficiently large absolute C, subtracting \(\epsilon/2\) gives a lower confidence bound with failure probability at most \(1/8\), and on that same two-sided concentration event its shortfall from the infinite-walk score is at most \(3\epsilon/2\). By (8) the expected number of K trials is \(O(\epsilon^{-2}(1+\log(1/\epsilon))^2)\) and the number of fresh short starts is \(O(\epsilon^{-2}(1+\log(1/\epsilon)))\). A deterministic budget at a fixed multiple of the expected bound can instead return the trivial lower bound zero on overflow, with overflow probability controlled by Markov. These estimates assume exact starts and transitions, and count calls only.

## 6. A one-step quadratic test on the full space

For (5) alone the same positivity argument gives a particularly simple test without repeated trials, useful if a predictor of the odds is available. For any bounded real trial r fixed before validation, run one K transition from \(X\sim P_0\). Let \(I=1\) on a joined output and zero otherwise, and denote the output by Y. Then
\[
 \begin{split}
 H&\ge E[\,I(1+2r(X))-(1-I)r(X)r(Y)\,]\\
  &= E[\,I(1+r(X))^2-r(X)^2\,]
                +\tfrac12 E[(1-I)(r(X)-r(Y))^2].                 \tag{9a}
 \end{split}
\]
The omitted expression when \(I=1\) requires no r on joined fields. This follows by keeping the full positive-to-positive quadratic form in §3 instead of bounding it diagonally, and then using reversibility within that block. The exact slack in the first line is \(\langle f,K f\rangle\) for f equal to one on joined states and \(-r\) on short states, with respect to \(P_0+H P_1\). In particular if \(K=L^*L\), the slack is \(\|Lf\|^2\) in that measure. A constant r optimized at the population level gives \(a/(1-a)\) for \(a=E I\), so \(a\ge17/35\) suffices. This is the constant-direction case. Training nonconstant r and testing the original first line on fresh starts needs no accuracy assertion about the training optimization. For \(|r|\le R\) the random integrand has magnitude at most \(1+2R+R^2\).

An exact conditional redraw of the full space given any retained data W gives equality in (9a) with \(r=d(H P_1^W)/dP_0^W\), if bounded. Indeed f then has conditional mean zero. A useful feature of (9a) is its sensitivity to rare readings if this ratio is large. In particular (6)–(7) preclude treating accurate prediction on short, informative pins as a bounded-cost solution. In contrast, at opposite anchors the exact r is bounded by one by §1. Obtaining efficient full-space transitions and a certified physical average remains unresolved.

## 7. Sharp costs for a single bounded coin experiment

These lower bounds concern approximating the nonlinear correction **at one fixed starting field**, given only an independent p-coin. They do not give lower bounds on the cost of (9a) or on the unconditional estimation method of §5. Let the output \(0\le Y\le1\) have \(g_*(p)-\epsilon\le E_pY\le g_*(p)\) for every p.

The PI supplied the following lower bound on mean time. At \(p_0=1/2\) a Bernoulli rejection with conditional probability \(1-Y\) has mean at most \(\epsilon\). At \(p_1=1/2-2\epsilon\) its mean is at least \(4\epsilon\) for all small \(\epsilon\). The relative entropy of the second Bernoulli law against the first is at least \(c\epsilon\), by the binary formula. The stopped log likelihood is a sum of bounded log likelihood increments, each having conditional expected value \(D(\mathrm{Ber}(p_1)\|\mathrm{Ber}(p_0))=O(\epsilon^2)\) when the toss is made. With finite expected count this gives transcript relative entropy at most \(C\epsilon^2 E_{p_1}\tau\). Data processing therefore requires \(\sup_p E_p\tau\ge c/\epsilon\), matching (8) in order.

If at most n tosses are allowed, pad to n and use the log odds x. Let \(R(x)=E_{p(x)}[1-Y]\), \(p(x)=e^x/(1+e^x)\). The function \(R(x)(1+e^x)^n\) is a sum of exponentials with nonnegative coefficients, by conditioning on each bit string. Cauchy at \(0,-2x\) gives
\[
 R(-x)^2\le R(0)R(-2x)
       \left(\frac{2(1+e^{-2x})}{(1+e^{-x})^2}\right)^n
       \le R(0)R(-2x)\exp(nx^2/4).
\]
The parenthesis is \(1+\tanh^2(x/2)\). Put \(x=10\epsilon\). The left side is at least \((1-e^{-x})^2\), while \(R(0)R(-2x)\le\epsilon(1-e^{-2x}+\epsilon)\). The ratio of these two bounds tends to \(100/21>1\), forcing \(n\ge c/\epsilon^2\). The Catalan truncation in §3 matches this order.
