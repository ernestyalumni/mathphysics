# YM-SEED71qvzxpa. Opening and reclosing two electric layers at physical coupling

## Result

Use the fundamental SU(2) Wilson law with probability Haar, bare coupling \(t\), spatial side \(2m\), even \(m\ge6\), \(V=(2m)^3\), \(N=3V\). Use the ordinary gauge-projected transfer without an additional translation. Put \(H=Z_{2m}/Z_m^2,\ K_m=-\log H\). This route changes the join at zero **electric** coupling, with no flag randomization at all. It retains both magnetic half weights. It also gives a cost test on local updates of the gauge field itself.

Use one common array of links for two m-cylinders. In orientation 0 each final temporal step returns to the same initial slice and in orientation 1 it reaches the other initial slice. All temporal link variables including the last ones have the same labels in both arrays. Only the \(2N\) final electric plaquettes differ. Denote their total price by \(S_i\) in orientation i, price \(c(P)=1-\operatorname{ReTr}(P)/2\). Let \(h_*\) be the Boltzmann factor of every other face at the original t. Use the positive laws
\[
       \pi_{i,u}\propto h_*e^{-uS_i},\qquad 0\le u\le t,\quad i=0,1 .
\]
Both give the **same law** at \(u=0\). Set \(L=\log(1+t)\), \(X_i(u)=(1+u) S_i\). In the log coupling coordinate \(y=\log(1+u)\),
\[
 \begin{split}
 K_m&=\int_0^L(E_{1,u}X_1-E_{0,u}X_0)\,dy,\\
 c_1 N L&\le
 B:=\sum_{i=0,1}\int_0^L \operatorname{Var}_{i,u}(X_i)\,dy
                      \le (4+10L)N .                              \tag{1}
 \end{split}
\]
The lower bound holds for all sufficiently large t with an absolute \(c_1>0\). In particular a large variance of the separate terms is forced even if their signed integral is small.

A reversible passage between the ordinary rings has the same bounded acceptance comparison as OZ. A sufficient budget for nonvanishing path overlap is \(O(N L^2\bar\tau)\) events for a certain stationary correlation factor \(\bar\tau\) of the **two total prices only** in §3. This factor is unbounded a priori. For ordinary single-link updates, or independent conditional parallel redraws at bounded incidence, a separate obstruction in §4 requires order \(V^2\) individual link touches to keep overlap bounded away from zero. That obstruction does not depend on this particular interpolation. These are results for estimating the full H. They do not bound its value on a matched sequence.

**Conjectured** finite paper proof under the program convention. **Source-claims** for the Wilson transfer and its single-link electric spectrum. R15 used the two endpoint identifications, R552ch compared normalized face factors and qvzg used a seam in ordered plaquette coordinates. This version varies the Wilson coefficient of the two entire electric layers. The PI suggested testing the wrong plaquettes under the unjoined endpoint. Section 4 uses this for complete reversible paths.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only a09b93ff4 "$N" | grep -E 'YM-R15-|R552ch-wilson|SEED71qvz(g-|xo[s-z]-)'
~~~

## 1. The positive transfer at every intermediate coupling

Let \(T_u\) have unchanged magnetic half weights and electric coefficient u on the one time step, including the Haar integration over the time links. Write \(T=T_t\) and
\[
       A_u=T^{(m-1)/2} T_u T^{(m-1)/2}.
\]
If \(Z_i(u)\) normalizes \(\pi_{i,u}\), then
\(Z_0(u)=(\operatorname{Tr}A_u)^2\) and
\(Z_1(u)=\operatorname{Tr} A_u^2\) by the two closures and cyclicity. At zero coupling \(T_0\) has rank one. The difference of the logs vanishes there. Differentiation now gives the signed formula in (1).

For \(J(u)=\int e^{-u c(P)}\,dP\), \(A_u/J(u)^N\) increases in positive operator order. Indeed the electric convolution has single-link normalized eigenvalues \(I_{k+1}(u)/I_1(u)\), products of increasing adjacent ratios. For each integer \(j\ge1\), \(I_{j+1}/I_j\) is the log derivative of \(u^{-j}I_j(u)\), a constant times the moment integral of \(e^{u x}(1-x^2)^{j-1/2}\) over \([-1,1]\). Thus its derivative is a variance. Extend to zero by continuity. The product convolution commutes with the gauge projection. All remaining sandwiches are fixed. Consequently both \(Z_i(u)/J(u)^{2N}\) increase, using eigenvalue order for the second trace. It follows that
\[
  0\le E_{i,u}S_i\le -2N J'(u)/J(u)
      \le 2N \min(1,3/(2u))\le 5N/(1+u).                         \tag{2}
\]
Indeed Haar price has density proportional to \(c^{1/2}(2-c)^{1/2}\) on \([0,2]\). Its tilted mean is bounded by its value at zero and also by the mean of the gamma density of shape \(3/2\) and rate u, because the additional factor \((2-c)_+^{1/2}\) decreases. Integrating the identity \(-\partial_u E_{i,u} S_i=\operatorname{Var}_{i,u}(S_i)\) against \(1+u\) proves the upper estimate in (1).

## 2. A matching variance order

On each final temporal layer condition on all links except one checkerboard class of the outgoing temporal links. Each selected link meets six seam plaquettes, all in this layer, and no such face contains two selected links. Each of the \(2N\) plaquettes is counted exactly once by its selected link. The V selected links across both layers are conditionally independent with densities proportional to \(e^{u\, b_v\cdot x_v}\), where \(|b_v|\le6\). On this fiber
\(S_i=\sum_v(6-b_v\cdot x_v)\).
In particular each \(|b_v|<3\) forces a contribution at least three. Equation (2) bounds the expected number of such links by \(5V/(1+u)\), so at least \(V/2\) in expectation have norm at least three for \(u\ge 9\).

For a good link, the conditional variance of \(b_v\cdot x_v\) is at least \(c/u^2\). In fact with \(a=u|b_v|\) the variable \(z=1-(b_v/|b_v|)\cdot x_v\) has density proportional to \(e^{-az}\sqrt{z(2-z)}\) on \([0,2]\). Both ranges \(az\in[1/8,1/4]\) and \(az\in[1/2,3/4]\) have probability bounded below by an absolute positive constant when \(a\ge 27\), by direct integration and the upper bound \(C a^{-3/2}\) on the normalizer. Sum the conditional variances and use total variance. Thus \(\operatorname{Var}_{i,u} X_i\ge cN\) for \(u\ge9\), giving (1). No independence between gauge fields at distinct times was assumed.

## 3. Work test using the two ordinary endpoint laws

Parameterize the path by elapsed distance \(s\in[0,2L]\) with \(y=|s-L|\), using orientation 0 on the first half and 1 on the second. Write \(h_s=h_* e^{-u S_i}\). Run reversible events for the instantaneous law, with locations independent of the path and the same event list in reverse order for the reverse experiment. Start from the ordinary endpoint laws. For each constant-field segment between successive events add to W the change of \(\log h_s\) with that field fixed. Include both end segments and split any segment crossing the midpoint. Explicitly the contribution in one orientation is \(-(u_{\rm new}-u_{\rm old})S_i\). In this convention a large positive W favors the forward acceptance. All endpoint supports coincide. Detailed balance as in OZ (2) gives
\[
  \frac{dQ_{\rm path}}{dP_{\rm path}}=e^W/H,\qquad
  E_F\min(1,e^W)=H E_R\min(1,e^{-W}) .                            \tag{3}
\]
On the reverse record W is computed in forward order. No intermediate equilibrium draw is required.

For a uniform Poisson event rate \(M/(2L)\) let \(K_{i,y}\) be the reversible single-event operator, \(f_{i,y}=X_i-E_{i,u}X_i\), and
\[
 \bar\tau=\frac1B\sum_i\int_0^L
       \langle f_{i,y},(I-K_{i,y})^{-1} f_{i,y}\rangle_{\pi_{i,u}}\,dy .
\]
The inverse is the quadratic spectral integral as in OZ §2. Differentiating the path square roots gives half the centered price times the square root, with a sign depending on orientation. The path through zero is continuous and piecewise smooth. Therefore the same proof as OZ (4) gives
\[
   \mathcal A\ge (1-I_*)/(1+I_*),\qquad
          I_*=\frac{L B\bar\tau}{4M} .                            \tag{4}
\]
For example \(M\ge L B\bar\tau\) ensures \(\mathcal A\ge3/5\) and reverse acceptance at least \(1/5\). If the chosen event is an independent full draw then \(\bar\tau=1\). The cost of that ideal event is unknown. The finite-lag residual in OZ §3 also applies with the centered price and path coordinate in this section.

For any directions with positive reverse mean \(d_R\), the expectation of the difference of one forward and \(17/18\) times one reverse acceptance is \((H-17/18)d_R\). For example two independent lists of n paths, independently paired, estimate this difference to error \(\epsilon\) with failure probability at most \(2\exp(-n\epsilon^2/2)\) by boundedness. A lower bound on \(d_R\) is needed to interpret an additive error near zero. All such sampling statements assume exact ordinary endpoint draws and the stated kernels.

For comparison one can estimate the first line of (1) with exact equilibrium draws. Partition \([0,L]\) into cells of length at most \(\ell\). In each cell draw one uniform y and one independent pair of fields at y, independently across cells. Sum the price differences in X units times the cell lengths. Conditional sampling variance averaged over y is at most \(\ell B\). The variance from the y locations is at most \(\ell^2(\int|g'|)^2\), where \(g=E X_1-E X_0\). Indeed use the oscillation of g on each interval and sum the squares. Differentiation gives \(g'=g-\operatorname{Var}X_1+\operatorname{Var}X_0\), so \(\int|g'|\le10NL+B\). Taking \(\ell=c\epsilon^2/[N(1+L)]\) for a sufficiently small c and \(0<\epsilon\le1\) gives error at most \(\epsilon\) with probability at least \(3/4\) by Chebyshev. This costs \(O(N(1+L)^2/\epsilon^2)\) ideal draws. The signed mean remains to be bounded or measured.

## 4. A work lower bound on the gauge field array

Retain the labels of the two cylinders. Take the last step of cylinder one and a matching of \(j=V/2\) spatial edges, for instance the positive first-axis edges at even first coordinate. Let \(Y_e\in[0,2]\) be the price of the **orientation 1** electric plaquette there, with its upper spatial edge taken from the initial slice of cylinder two. The selected plaquettes have disjoint sets of link labels. Write
\[
                         n=\sum_e(2-Y_e).
\]
Under orientation 0 the \(Y_e\) are independent Haar prices with mean one. Indeed one can apply independent site gauges at the initial tails of those matching edges in cylinder two. Each selected holonomy contains its own gauge variable once, all the other factors of the plaquette coming from cylinder one or the unchanged end of its upper edge. This argument also works conditional on the full gauge orbit. Under orientation 1 the plaquettes are ordinary. By Hoeffding in the first law and simultaneous ordinary softening OS (1) in the second,
\[
 \Pr_0(n>5j/4)\le e^{-c j},\qquad
 \Pr_1(n<7j/4)\le 2^{3j/2} e^{-tj/8}\le e^{-c t j} .             \tag{5}
\]
The last comparison is for sufficiently large t. A field left entirely fixed has endpoint affinity at most
\(\sqrt{J(t/2)^j\, 2^{3j/2}}\le(Ct^{-3/4})^j\)
by Cauchy with the opposite exponential weights on \(\sum Y_e\).

The following bounds apply also to other paths with these two endpoint marginals, for example with flags or auxiliary variables. Use a common reference space, intermediate reversible kernels with positive stationary densities as in OZ §2, and the same schedule in both directions. Endpoints may have smaller supports. For Poisson event locations with total intensity M suppose each event changes at most b raw links, \(b\ge1\). Then
\[
 \begin{split}
 \mathcal A
    &\le C e^{-cV}+\exp[-s j/2 + M(\cosh(2bs)-1)]\quad(s\ge0),\\
    &\le C e^{-cV}+
          \exp[-c\min(V/b,V^2/(M b^2))]\quad(M>0).              \tag{6}
 \end{split}
\]
In fact the affinity is a matrix element between the two square-root endpoint densities. Restrict both vectors to the good events of (5), at a cost bounded by the sum of the square roots of the failure probabilities because the evolution is contractive. Conjugate by \(e^{s n}\) as in OZ (7). The endpoint separation gives \(e^{-s j/2}\) and \(|\Delta n|\le 2b\) at every event gives the cosh bound. Take \(s\) a small absolute constant times \(\min(1/b,j/(M b^2))\). A deterministic list of M positive semidefinite reversible steps has the second bound up to constants by OZ (9). In both cases one can allow extra moves preserving n, with zero charge for those moves. Mere reversibility of a deterministic list does not imply the positive semidefinite hypothesis.

For parallel conditional redraws at step l, assume that given the retained data the redrawn groups are independent, with at most \(b_{li}\) raw links per group i. The sizes are deterministic upper bounds. Then
\[
            \mathcal A\le C e^{-c V}
                   +\exp[-c V^2/\textstyle\sum_{l,i} b_{li}^2].   \tag{7}
\]
Indeed the conjugated conditional projection on each fiber has norm
\(\sqrt{E e^{2sn} E e^{-2sn}}\).
With the retained data fixed, changing a group changes n by at most \(2 b_{li}\), even if several groups meet the same plaquette. Reveal the groups successively. Conditional independence bounds the range length of each martingale increment by \(2 b_{li}\). Hoeffding's lemma gives the fiber norm bound \(\exp(2s^2\sum_i b_{li}^2)\). Multiply over l and optimize after including the good endpoint cost. If the sum vanishes, only the endpoint error is needed. Equations (6) and (7) require quadratic total work for bounded groups and overlap bounded below, counting individual link touches across parallel groups. With H bounded below, either acceptance mean bounded below requires this overlap by OZ (8).

There is a direct check on the stationary cost in (4). Along the continuous path of §3 let \(G_s=\langle f,(I-K)^{-1}f\rangle\) with its local price f and event kernel K. The derivative of the mean of n has magnitude
\[
        |\operatorname{Cov}(n,f)|
            \le \sqrt{G_s\,\mathcal E_s(n)}
            \le \sqrt{2}\,b\sqrt{G_s}.
\]
Here \(\mathcal E_s(n)\) is half the mean squared one-event difference. The endpoint means differ by at least \(cV\) by (5). Integration and Cauchy give
\[
       B\bar\tau=\int G_s\,ds\ge c V^2/(b^2 L),\qquad
       \bar\tau\ge c V/(b^2 L^2)                                  \tag{8}
\]
for large t. Thus a bounded local price correlation factor would contradict a genuine change in this observable. The reading n depends on the relative gauge at the two ends of the cut. A redefinition of coordinates or a simultaneous rotation of many links can change it extensively.

In fact one power of L can be saved in (8). At the common law \(u=0\) the temporal links on the join are fresh Haar so that \(E n=j\). In orientation 1 at \(u=60\), (2) gives \(E n\ge 2j-5N/61\ge3j/2\), since \(N=6j\). Integrate the same derivative only on the interval of length \(\log 61\) after the midpoint. Thus for \(t\ge60\)
\[
      \int_{L}^{L+\log 61}G_s\,ds\ge c V^2/b^2,\qquad
      \bar\tau\ge c V/(b^2 L).                                   \tag{9}
\]
This lower bound concerns the sufficient test (4) with uniform rate. Equation (6) addresses the actual overlap even with a nonuniform Poisson schedule.

## 5. Allowing arbitrary changes of site gauge

There is a separate bound using the **Source-claims** of OZ §6 and qvzq. It applies to kernels acting on gauge orbits as long as the readings below are defined on the common space. It imposes no restriction on the gauge chosen to realize an orbit.

Assume \(\log m\asymp t\to\infty\). A reversible Poisson path as in §4 has vanishing affinity if each jump changes at most b links **up to arbitrary site gauges**, \(b=o(V)\), and \(M b^2=o(V^2)\). The same holds for deterministic positive semidefinite steps with the same total bound. For conditional parallel redraws the conclusion holds if \(\sum b_{li}^2=o(V^2)\), provided varying group i at fixed retained data and all other groups can be realized by changing at most \(b_{li}\) links up to gauge. In these statements the two endpoint spatial slices must retain their labels. In particular gauge fixing before updating does not evade the bound if the update has the stated locality modulo gauge.

To see this, use the two slices 0 and \(m-1\) of cylinder one. Fix any \(0<\eta<1/10\) and choose an integer \(r\ge r_0\) sufficiently large depending only on \(\eta\), for instance \(r\ge C\eta^{-3}\). For each of \(J_*\ge c V/r^3\) disjoint patch pairs, use the two radial readings of OZ §6 and the indicator that their difference in absolute value exceeds \(2\eta\). Denote the sum of the indicators by n, now a gauge-invariant function. The **pre-optimization** bounds in OZ §§6.1 and 6.2 give for one pair
\[
 \Pr_0(\text{indicator one})\le C[1/(r\eta^2)+r^2/t],\qquad
 \Pr_1(\text{indicator zero})\le C[\eta+r^2/t].
\]
Here the near lag is one. The estimates there use \(r_0\le r\le c_0\sqrt t\), valid eventually for this fixed r. The distant lag is \(m-1\), so the second reading lies outside every varied box used in the first reading's integration by parts. There is no need to take \(r\) at the optimizing power of t used in OZ (11).

Thus for large t the exceptional probabilities for \(n>J_*/4\) at the first endpoint and \(n<3J_*/4\) at the second are \(O(\eta)\) by Markov. This uses no concentration assumption for the collection. Each locally changed raw link affects at most one indicator, and a site gauge affects none. Repeat the conjugation proof with separation \(J_*/2\) and the indicated jump caps. For example the Poisson bound is now
\[
     \mathcal A\le C\sqrt\eta+
          \exp[-c\min(J_*/b,J_*^2/(M b^2))].
\]
First take the physical limit at fixed \(\eta,r\), so the exponential vanishes under the stated scaling. Then let \(\eta\) decrease to zero. The constants in the work requirement for a specified positive overlap may depend on that overlap.

This still permits moves that change an extensive number of gauge-invariant readings in a correlated way. Neither this argument nor the price variance estimates decide the signed comparison in (3). The ordinary ring return and scale hypotheses would also have to be checked before using a passing threshold in the continuum argument.
