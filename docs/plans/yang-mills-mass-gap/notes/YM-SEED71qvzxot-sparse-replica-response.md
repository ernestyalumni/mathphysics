# YM-SEED71qvzxot. A sparse replica response for the physical excited count

## Result

Use the ordinary isotropic SU(2) Wilson cube of side \(2m\) from SEED71qvzxos (OS), even \(m\ge6\), \(t=\beta\to\infty\), \(\log m\asymp t\), \(V=(2m)^3\), \(N=3V\). Write \(Z_j=\operatorname{Tr} T^j\),
\(S_m=Z_m/\|T\|^m-1\), \(K_m=\log(Z_m^2/Z_{2m})\). The transfer includes the full gauge projection. Take **raw** spatial links as the tensor factors.

There is a sufficient estimate on a nonnegative two-copy ensemble on the original box. At two cuts separated by \(m/2\) independently choose which links change replicas, with weight \(e^x\) per changed link. Include a separately summed bit b applying a full extra replica exchange on the second cut. Use the resulting Wilson weights. Let n and \(n'\) count the chosen links at the two cuts **before** the extra exchange. Write \(p_0=\Pr(b=0)\), \(\mu=E[n\mid b=0]\).

For a sufficiently large fixed C, allow on each cut only choices with at most \(C V t^{-3/2}\) spatial plaquettes whose four links do not all have the same choice. Use this same restriction in every expectation. Then \(p_0\ge1/2\) and the following square root is real. Put
\[
 x_0=\log\frac{t^{3/2}}{N\log t},\qquad
 I_m=\int_{x_0}^0
 \sqrt{\frac{E[(-1)^b(n-\mu)(n'-\mu)]}{2p_0}}\,dx .
\]
The claimed sufficient test is
\[
 \boxed{\quad
 \limsup I_m\le\tfrac16\ \Longrightarrow\
 \limsup S_m\le17-12\sqrt2<.030,\qquad
 \limsup K_m\le\log(18/17)<.061 .
 \quad}                                                            \tag{1}
\]
The allowed choices per cut number at most
\(\exp[O(Vt^{-3/2}\log t)]\). The dropped part of the speed integral on the indicated interval is exponentially small in \(Vt^{-3/2}\) in absolute difference. The omitted initial interval costs \(O(1/\log t)\). No estimate on the size of \(I_m\) in the remaining interval is assumed in proving these error bounds. The physical premise in (1) is **open**.

**Conjectured** paper argument under the program convention. **Source-claims** for OS §1, in particular the homogeneous Wilson exponential moment there. R13 and R155 use replica exchange and opposite cuts. R171 treats sheet matching. R552cp gives an independent-side affinity obstruction. Here both replicated Wilson integrals keep the actual rough fields, with a variable partial exchange at each cut. We bound the norm of a specified exchange from above before summing over the allowed defects.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 5764f9e7e "$N" | grep -E 'R(13-|155-|171-|552cp-)|SEED71qvzxos-'
~~~

## 1. The odd part of a positive response

Set \(L=T^{m/2}\otimes T^{m/2}\), and let \(S_J\) be the unitary permutation exchanging the two copies on the link subset J. Write \(\mathsf S\) for the full exchange. Define
\[
 A_J=L^{1/2}S_J L^{1/2},\qquad
 A(x)=\sum_J e^{x|J|} A_J,\qquad \psi_x=A(x)/\|A(x)\|_2 ,
\]
where 2 means Hilbert–Schmidt norm. Use either all choices or the restricted collection above. In both cases the empty and full choices occur, and complements preserve the collection. Left multiplication by \(\mathsf S\) takes \(A_J\) to \(A_{J^c}\) since L commutes with the full swap. There is no requirement that L commute with a single-link swap.

The weight at \(J,J',b\) is
\[
        e^{x(|J|+|J'|)}\langle A_J,\mathsf S^b A_{J'}\rangle .
\]
Every entry is positive by the positive integral of the two kernels L with the prescribed boundary permutations. The sums in the two bit classes are \(\|A(x)\|_2^2\) and \(\langle A(x),\mathsf S A(x)\rangle\). Cauchy gives \(p_0\ge1/2\). Write \(\Pi_-=(I-\mathsf S)/2\) acting on the left. With derivatives in x,
\[
 \mu=\frac{\langle A,A'\rangle}{\|A\|_2^2},\qquad
 \psi'_x=(A'-\mu A)/\|A\|_2,\qquad
 \|\Pi_-\psi'_x\|_2^2=
 \frac{E[(-1)^b(n-\mu)(n'-\mu)]}{2p_0}.                             \tag{2}
\]
The even motion of the vector has dropped out. Without this cancellation the squared speed is the covariance of the two counts conditional on \(b=0\).

Now \(\psi_0\) is even and \(\psi_{-\infty}=L/\|L\|_2\). The initial overlap with its full exchange is \(Z_{2m}/Z_m^2=e^{-K_m}\) by the trace of a swap. Thus
\[
 \sqrt{(1-e^{-K_m})/2}\le
                  \int_{-\infty}^0\|\Pi_-\psi'_x\|_2\,dx .           \tag{3}
\]
The right side may overcount turns of the odd component. A sufficient bound by \(1/6+o(1)\) gives \(e^{-K_m}\ge17/18-o(1)\). With \(u_i\) the ordered eigenvalues of \(T/\|T\|\), this purity is
\((1+\sum_{i\ge2}u_i^{2m})/(1+S_m)^2\).
It is at most \(1/(1+S_m)\), so eventually \(S_m<1\). It is also at most \((1+S_m^2)/(1+S_m)^2\). Invert on that range to obtain (1).

## 2. The cost of mixed faces

Call a spatial plaquette mixed if its four flags are not constant. From the mixed plaquettes of J take any r with disjoint vertex sets. Then
\[
          w_J:=\|A_J\|_2/\|L\|_2\le (C t^{-3/2})^r .                \tag{4}
\]
Indeed use the probability measure P on two pairs X,Y of raw slices with density \(L(X,Y)^2/\|L\|_2^2\). This is the joint opposite-cut marginal of two independent ordinary m-rings. Simultaneously exchange J at X and Y by the involution \(\tau\). Then \(w_J^2\) is the affinity of P with \(\tau P\), by the cyclic integral.

Let B be the sum of the r original prices in the **first replica only** at both cuts. For \(a=1/2\), or any fixed smaller positive a, weighted arithmetic-geometric mean and change by \(\tau\) give
\[
                 w_J^2\le E_P\exp[at(B-B\circ\tau)].
\]
Both P and B are invariant under independent spatial site rotations at each of the four endpoint slices, since \(T^{m/2}\) has independent site-gauge invariance at both ends. At a mixed face choose a vertex where two successive flags differ. A gauge rotation there in the first replica occurs just once in the recombined face. Its product therefore has Haar law. The chosen rotations are disjoint and independently available at both cuts. Averaging first over those rotations gives exactly \(J_0(at)^{2r}\) from the negative term, where \(J_0(s)=\int e^{-s c(u)}du\le C(1+s)^{-3/2}\) in the OS price convention. The positive tilt uses the ordinary joint bound OS (1) on the 2r distinct faces. Taking square roots proves (4). Treating the original and switched prices as unrelated would lose a power here.

## 3. The initial interval and the simultaneous truncation

All Gram entries are positive, so \(\|A(x)\|_2\ge\|L\|_2\) and \(\|A'(x)\|_2\le N\|A(x)\|_2\). For \(z=e^x\le1\),
\[
     \int_{-\infty}^{\log z}\|\psi'_x\|_2\,dx
                     \le\sum_{J\ne\varnothing}z^{|J|}w_J .           \tag{5}
\]
This follows by termwise integration of the triangle bound for \(A'\) and orthogonal projection in differentiating the unit vector.

Connect selected links when their endpoint sets have distance at most two in the spatial graph. For a proper nonempty J each connected component has a mixed face touching it, because adjacency by shared plaquettes alone connects all raw links. One such witness per component gives disjoint vertices. The number of connected sets of size j rooted at a fixed link is at most \(C^{j-1}\) by tracing a spanning tree, since the degree is bounded. With \(q=C_1 t^{-3/2}\), (4) and summing unordered components bound (5) by
\[
         \exp[Nq z/(1-Cz)]-1+z^N\qquad (Cz<1).
\]
The last term is the full exchange. This proves the initial interval estimate in (1), also for any subcollection containing the empty pattern.

For the full range let \(b_J\) be the number of mixed faces and put \(D=V t^{-3/2}\). We claim
\[
 \sum_J e^{b_J}w_J\le 2e^{C_2 D},\qquad
 \sum_J e^{-u b_J}w_J\le 2\exp(C_2 e^{-u} D)
                                                 \quad (u\ge0).    \tag{6}
\]
Connect mixed faces when they share a vertex. A component of j faces contains at least \(\max(1,j/C_3)\) vertex-disjoint witnesses by bounded degree. Different components are disjoint. The specified mixed set permits at most \(2\cdot64^{b_J}\) flag patterns. In fact connect all six pairs of links in each spatial face. The graph is connected. Deleting the adjacencies due to the mixed faces leaves at most \(1+6 b_J\) components, constant on each.

For one mixed component of size j charge at most
\((64e)^j q^{\max(1,j/C_3)}\) for the first sum. There are at most \(3V C_4^{j-1}\) possible connected components of this size. Summing over j costs \(O(V q)\): for \(j>C_3\) the geometric ratio tends to zero. The negative tilt saves at least \(e^{-u}\) per component. Exponentiating the sum over components, dropping incompatibilities, proves (6).

Consequently for \(b_J>C D\) with sufficiently large fixed C the omitted monomial norm sum, divided by \(\|L\|_2\), is \(O(e^{-cD})\), uniformly for \(x\le0\). The derivative norm sum has the extra factor N. The two retained and full unit vectors thus differ by \(O(e^{-cD})\), and their derivatives by \(O(N e^{-cD})\) by the formula for the normalized derivative and the bounds before (5). This pays the difference in integrated odd speeds on \([x_0,0]\), since \(N|x_0|e^{-cD}\le e^{-c'D}\). Finally
\[
                  2\sum_{j\le CD}\binom{3V}{j}64^j
                               \le \exp(C_5D\log t).
\]
This proves the two truncation claims. The speed test uses the **restricted** ensemble throughout. For (1) it actually suffices to apply (3) and (5) to that collection directly. The full-range comparison shows how much of the ordinary path it retains.

## 4. A lower bound at fixed field

Fix \(z=e^x\in(0,1]\) independently of t. Use the full A for this section. Then
\[
              c_z D\le \log(\|A(x)\|_2/\|L\|_2)\le C D.              \tag{7}
\]
For the lower bound take a matching of at least \(cV\) raw links. For every subset J of this matching we claim
\[
          \langle L,A_J\rangle/\|L\|_2^2\ge(c_1t^{-3/2})^{|J|}.       \tag{8}
\]
Use the ordinary two rings and change only the argument at one end of one of the two L kernels by exchanging J. The ratio of the new integral to the old is the left side of (8). Keep all internal variables, including temporal links. Only the adjacent electric faces and the half magnetic faces at this end in the two replicas change. For \(j=|J|>0\), with probability at least \(1/2\), the sum of the original touched prices times t is at most \(Cj\) by OS (1) and Markov. Use full prices for this test.

Independently rotate the tail vertex of each selected link in replica one at that cut, extending the gauge to the incident temporal links of the original ring. This preserves the original test, all original weights and Haar. Since the chosen links have disjoint endpoints, with conditional probability at least \((c_2 t^{-3/2})^j\) they all come within \(t^{-1/2}\) of the corresponding links in replica two. On that event each changed plaquette product differs by at most \(4t^{-1/2}\) in chord after exchange. The new price times t is at most twice the old one plus 16. The total ratio is at least \(e^{-C'j}\) on this joint event. This proves (8), with the empty set immediate. Summing over subsets gives \(\|A(x)\|_2/\|L\|_2\ge(1+c_1 z t^{-3/2})^{cV}\). The upper bound is (6).

In particular the exponent for the number of patterns in §3 is sharp up to constants among approximations that **keep selected monomials with their original coefficients** and require norm at least half the original. Choose a fixed large u with \(C_2e^{-u}<c_z/4\), and a small fixed \(\delta>0\) with \(u\delta<c_z/4\). By (6) the patterns with \(b_J\le\delta D\) have combined norm at most \(2e^{c_zD/2}\|L\|_2\). Every other pattern has \(w_J\le q^{\delta D/C_3}\) by (4). Thus at least \(\exp(c'_z D\log t)\) terms are needed. This calculation concerns the size of the full vector. It supplies no lower bound on the derivative of its normalized odd component.

## 5. Signed form and scope

Differentiating \(\|\Pi_-\psi_x\|_2^2\) instead of bounding the speed gives
\[
 1-e^{-K_m}
  =2\int_{-\infty}^0
       \frac{E[1_{\{b=1\}}(n-\mu)]}{p_0}\,dx .                       \tag{9}
\]
Indeed \(\langle\psi_x,\mathsf S\psi_x\rangle\) rises in total from \(e^{-K_m}\) to 1, and its derivative is twice the displayed integrand before integration. No pointwise monotonicity is needed. The magnitude of the derivative is at most \(2\|\psi'_x\|_2\). Both estimates in §3 therefore also apply to (9). In particular a limsup of at most \(1/36\) for the integral without its factor two on \([x_0,0]\) suffices for the conclusions of (1). The bounded inverse of \(p_0\) needs no lower bound on an individual charged-sector probability.

Both uniform flag configurations survive. There is no deduction of the required signed cancellation from the number of mixed faces. Even the restricted positive ensembles require actual Wilson contractions or justified sampling. A scalar check of (1) or (9) on one finite geometry would not establish the matched asymptotic premise, return hypotheses or continuum attachment.

## 6. A relative test against ordinary count fluctuations

Use the restricted collection and let
\[
  F(x)=\log(\|A(x)\|_2/\|L\|_2),\quad
  \chi(x)=\tfrac12\operatorname{Var}(n+n'\mid b=0),\quad
  R(x)=\|\Pi_-\psi'_x\|_2^2/\chi(x).
\]
The empty and full choices guarantee positive variance at finite x. The positive generating function gives \(F'=\mu,\ F''=\chi,\ F'(0)=N/2\) by complement symmetry. Also \(0\le R\le1/2\) since \(\|\psi'_x\|_2^2=\operatorname{Cov}(n,n'\mid b=0)\) and this covariance is at most either marginal variance. In particular
\[
 F'(-u)\le F(0)/u\le C D/u\quad(u>0),\qquad
 \int_{-\infty}^0(-x)\chi(x)\,dx=F(0).
\]
The first inequality uses \(F\ge0\), the second uses (6), and the integral follows by parts since \(F(-\infty)=0\) and \(F'=O_m(e^x)\) there. During most of the negative field interval, the mean number of flags is small relative to N. The increase to \(N/2\) at zero does not determine the odd response.

For every \(a>0\), Cauchy gives the finite comparison
\[
 I_m^2\le [F(0)+a N/2]\int_{x_0}^0\frac{R(x)}{a-x}\,dx .           \tag{10}
\]
Choose \(a=D/N\). The bracket is \(O(D)\) and the weight mass is \(\log(1+|x_0|/a)=O(\log t)\) on the matched scale. A sufficient physical estimate is therefore a weighted **mean** R of order \(o(t^{3/2}/(V\log t))\). For a nonvanishing threshold use limsup of the right side of (10) at most \(1/36\), with the actual F. Only this relative cancellation is a new input in (10). The ordinary fluctuation budget is already bounded by the Wilson calculation.
