# YM-SEED71qvzxpd. A collective pairing update built from local Haar draws

## Result

Use PB on the ordinary SU(2) rings of even time m at spatial side \(2m\), \(N=3(2m)^3\), coupling \(t\ge1\), and
\[
   H=Z_{2m}/Z_m^2,\qquad J(t)=\int_{{\rm SU}(2)}
            \exp[-t(1-\operatorname{ReTr}(U)/2)]\,dU .
\]
Begin with **two independent ordinary short rings**. Keep the pins and initial pairing of PB. In one half open a cut, move it in either direction with local tests, and record returns to a closed state. A return may change a whole cylinder and the pairing together.

There are \(n=O(m^4)\) local groups in the half. Let F count the largest set of faces whose index spans contain a specified group, as defined in §1. They can be ordered so that \(F\le2N+C m^2\). After \(2q\) lazy returns let \(D(q)\) be twice the probability of ending with a different pairing. Then
\[
       \boxed{D(q)\le H\le D(q)+\frac{n^2}{q} J(t)^{-F}.}           \tag{1}
\]
The **mean number of elementary proposals** for this experiment is at most \(4qn J(t)^{-F}\). Apart from the terminal pairing update, each proposal touches only a bounded number of links and face factors. The terminal update may require \(O(N)\) operations. Thus a bias at most \(\epsilon\) has a mean proposal bound
\(O(n^3 J(t)^{-2F}/\epsilon)\) from exact short starts. The natural log of this bound at fixed tolerance is at most \((6N+O(m^2))\log(1+t)+O(N+\log n)\), since \(J(t)\ge c(1+t)^{-3/2}\). This is prohibitively large at physical sizes. The sharper test in §4 uses the actual return correlations. No lattice draws or numerical timing enter.

**Conjectured** finite paper proof. **Source-claims** for the transfer and R552ch (1) on ordinary periodic tori. The proof uses deletion after averaging pins on the original rings. No worst-pin assertion of small deletion ratios is needed. This is a sampling bound in the ideal Haar and real-arithmetic model conditional on the initialization above. It does not give a smaller deterministic complexity than the tensor estimates elsewhere in the program.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 3c5e7807f "$N" | grep -E 'R552ch-wilson|SEED71qvzx(p[abc])-'
~~~

## 1. Opening a cut

Use pins z and amplitude products a and b as in PB §1. The active half consists of two cylinders of length \(l=m/2\) each and the bit choosing their assignments at the upper endpoints. Give the bit uniform reference probability and all free links independent probability Haar. Write \(\nu=\prod_{i=1}^n\nu_i\) for this product in groups and
\[
  w(x)=c(z)\prod_f h_f(x),\qquad
  h_f=e^{-t c(U_f)},\qquad
  W=\int w\,d\nu=(a+b)/2.
\]
Here \(c(z)>0\) denotes the fixed magnetic endpoint factor, whereas \(c(U_f)=1-\operatorname{ReTr}(U_f)/2\) is a face price. At each endpoint the product of the two magnetic half weights is independent of the bit. Each remaining face f has a nonempty set of free group labels on which it is allowed to depend, with first and last indices \(s_f,e_f\). Include the pairing bit on every final electric face even if some boundary values coincide. Define
\[
  g_k=c(z)\prod_{e_f\le k}h_f\prod_{s_f> k}h_f,\quad
  G_k=\int g_k\,d\nu,\quad g_0=g_n=w .
\]
The open weight \(g_k\) therefore deletes precisely the faces with \(s_f\le k<e_f\). Also let
\[
  c_i=c(z)\prod_{e_f<i}h_f\prod_{s_f>i}h_f,\qquad
  C_i=\int c_i\,d\nu,\qquad
  F=\max_i \#\{f:s_f\le i\le e_f\}.
\]
In particular \(c_i\) is independent of the entire group i, and \(C_i,G_k\ge W\).

Process spatial sites in lexicographic order on each time level from 0 through \(l-1\). A group consists of both copies of the outgoing time link and, except at pinned time 0, both copies of the three outgoing spatial links. The bit is the final group. Thus \(n=l(2m)^3+1\). At time zero only the outgoing temporal layer can span a group. On a later level let U be the processed spatial sites strictly before the current group. At most \(2(N-3|U|)\) incoming electric faces can still span this group since only those whose upper spatial link is unprocessed remain. At most \(2(3|U|+O(m^2))\) outgoing electric faces have begun, counting the current group. Indeed each has a spatial tail either processed, current, or on an edge entering this set. The edge boundary of any lexicographic prefix on the periodic spatial cube has size \(O(m^2)\), for instance by inspecting each coordinate line. A spanning magnetic face on that slice meets this boundary or the current group, with bounded multiplicity. At the bit just the \(2N\) final electric faces remain. This gives the claimed deterministic F. Between group updates the moving cut can thus open a spatially extensive layer.

Use cut states \(0,\ldots,n-1\) cyclically, identifying n with 0. Give \((k,x)\) unnormalized measure \(g_k(x)\,d\nu(x)\). Choose either direction with probability \(1/2\).

* On edge \(i-1\to i\) propose a fresh group i from \(\nu_i\). Accept with the product of all \(h_f\) ending at i evaluated at the proposed state.
* On the reverse edge propose a fresh group i and accept with the product of all \(h_f\) starting at i evaluated at the proposed state.

On rejection keep both the cut and the field. All products are at most one. For a forward transition changing group i from \(x_i\) to \(y_i\), with common prefix \(y_{<i}\) and suffix \(x_{>i}\), the unnormalized accepted edge density against the product reference on \(y_{\le i},x_{\ge i}\) is
\[
       \tfrac12 B_i,\qquad
       B_i=c(z)\prod_{e_f\le i} h_f(y)\prod_{s_f\ge i}h_f(x).     \tag{2}
\]
The reverse density is identical. A factor supported solely at group i appears once in each product with the respective value. This proves detailed balance exactly.

## 2. Trace on the closed state

Let R be the kernel of the first positive-time return to cut 0, allowing return at one step after rejection. At fixed finite box a lower bound on each acceptance probability is strictly positive, so from any cut there is a uniformly positive probability of hitting cut 0 within n steps, with constants allowed to depend on the box and t. R is reversible on \(\mu=w\,d\nu/W\) by path reversal. We actually use \(K=(I+R)/2\), a positive semidefinite Markov kernel. A lazy return with no proposal counts as one iteration.

For a bounded function f on the closed state, extend it to u on all cut states by taking its conditional expectation at the next hit of 0 from the open states and setting \(u(0,x)=f(x)\). Let \(\mathcal E_*\) denote the Dirichlet form of the augmented chain with the unnormalized measure. Then
\[
      \mathcal E_*(u)=W\langle f,(I-R)f\rangle_\mu
            =\tfrac12\sum_i\int B_i|\Delta_i u|^2 \,
                  d\nu(y_{\le i})\,d\nu(x_{\ge i}).               \tag{3}
\]
Indeed the inner product defining the form has zero contribution on open states by harmonicity, and the closed contribution is the return kernel form. The second identity follows from (2) and the two directed copies. Here \(\Delta_i u\) compares the states just before and after the indicated update.

For any two closed configurations x and y, follow the n-step path using the y prefix and x suffix at cut k. Telescoping and Cauchy bound \(|f(x)-f(y)|^2\) by n times the sum of the squared increments. For the two path endpoints,
\[
       w(x)w(y)\le B_i(y_{\le i},x_{\ge i})\,
                        c_i(x_{<i},y_{>i}) .
\]
The missing group in the last factor can be arbitrary. On x keep the faces ending before i and those starting at or after i, dropping those with \(s_f<i\le e_f\). On y keep the faces ending at or before i and those starting after i, dropping those with \(s_f\le i<e_f\). The dropped factors are at most one. Thus the only variables of the complementary factor are the independent unused prefix of x and suffix of y. Integrating gives
\[
 \operatorname{Var}_\mu f
 \le\frac{n\max_i C_i}{W^2}\mathcal E_*(u),\qquad
 \operatorname{gap}(K)\ge\frac{W}{2n\max_i C_i}.                  \tag{4}
\]
The factor \(1/2\) in the independent-copy variance cancels the \(1/2\) in (3), and laziness then halves the gap. Extend the inequality by bounded truncation in \(L^2\).

For the mean return cost, starting from the closed stationary conditional law \(\mu\), the expected number of proposals before and including return for R is
\[
                            \sum_{k=0}^{n-1} G_k/W .                \tag{5}
\]
For example, start the closed state with its unnormalized measure and add the occupation measures before return. On open states the resulting measure satisfies the stationary incoming equation with the prescribed closed measure. The killed open kernel has a summable series of powers by the fixed-box hitting probability, so this solution is unique and equals the open part of the displayed invariant measure. Integrate and divide by W. Starting from the two short rings at pins z instead, the density relative to \(\mu\) on the active half is at most two, by the bit masses \(p^2/(p^2+(1-p)^2)\) and its complement versus \(p,1-p\). This domination persists under returns by stationarity. In each lazy iteration the expected cost is therefore at most (5), including the probability \(1/2\) of doing nothing.

## 3. The pin averages

Use the reference \(dz\) of PB §1. For any \(C=C_i\) or \(G_k\) above,
\[
               \int W C\,dz\le Z_m^2 J(t)^{-F}.                  \tag{6}
\]
Indeed expand both bit averages, assigning W to the full unchanged half and C to the active half with the specified faces deleted. The deletion set is deterministic in the original labels. It has size at most F and does not depend on the order of the upper endpoints or the bit. The sum over the two equal choices of bit against the unordered reference gives twice the face-deleted two-ring integral. The two different choices together give twice the corresponding face-deleted \(2m\)-ring integral. This follows also by undoing the ordering, which exchanges both bits and leaves the deleted index set unchanged. The original endpoint magnetic weights combine to full face weights. All deleted factors were whole electric or interior magnetic faces. Each periodic integral with deletion is bounded by its original value times \(J(t)^{-F}\) by R552ch (1), using the product bound for separate rings. The factors \(1/4\) from averaging both bits and \(Z_{2m}\le Z_m^2\) prove (6).

In particular
\[
    H E_{\rm join}(C/W)\le J(t)^{-F},\qquad
          E_{\rm short}(C/W)\le 2 J(t)^{-F},                     \tag{7}
\]
because \(ab\le W^2,\ (a^2+b^2)/2\le 2 W^2\). Equations (5) and (7) give the claimed mean proposal bound for \(2q\) iterations. From PB (2), applied to \(K^q\) and its reversal, and (4),
\[
  0\le H-D(q)
     \le H E_{\rm join}\exp[-q W/(n\max_i C_i)]
     \le \frac{n}{q} H E_{\rm join}\sum_i C_i/W .
\]
This proves (1). The indicator in \(D(q)\) compares the bits at the very start and the very end. It does not count visits to an intermediate pairing. In particular using all returns even after a switch is intentional.

## 4. A bounded-cost version and the remaining physical test

If a run exceeds a budget of B elementary proposals, record zero. Let \(D_B(q)\) denote twice the probability of a switch within budget at the prescribed final return. Markov's inequality yields the directed bound
\[
  D_B(q)\le H\le D_B(q)+ n^2 J^{-F}/q+8qn J^{-F}/B.              \tag{8}
\]
Thus taking \(q=\lceil 2 n^2 J^{-F}/\epsilon\rceil\) and \(B=\lceil16qn J^{-F}/\epsilon\rceil\) makes the sum of both deterministic errors at most \(\epsilon\). Each independent replicate is bounded in \([0,2]\). With s independent exact short starts and fresh randomness, Hoeffding gives error at most \(\eta\) with failure probability at most \(2e^{-s\eta^2/2}\). If instead the starts have joint total variation distance at most \(\xi\) from the required independent array, increase this failure probability by \(\xi\). An empirical lower bound can also use smaller q and B without paying the two upper errors. A low empirical value at small budgets does not reject large H.

The residual at q returns is exactly
\[
       H-D(q)=H\int_{[0,1]} u^{2q}\,d\omega(u),
\]
where \(\omega\) is the joined average of the probability spectral measures of the single centered unit pairing bit for K. This is the actual collective update's slow spectral weight. In (4) it was charged uniformly over the whole pin-conditional space. Neither (4) nor the deletion estimate predicts that weight at affordable q. The matrix tests of PB apply to shorter lists, with their original signed coefficients and a separate accuracy budget.

A path of consecutive local proposals in this construction spends time on weights with a deleted set of faces. It is only at the return that the paired bridge law is stationary. Thus the first-change exclusion in PC §5 does not apply to those intermediate proposals individually. The area-dependent cost bound is compatible with that exclusion. The missing physical estimate is a lower bound \(D_B(q)\ge17/18\) at matched coupling, or another sufficient estimate of H. No such value is asserted here.
