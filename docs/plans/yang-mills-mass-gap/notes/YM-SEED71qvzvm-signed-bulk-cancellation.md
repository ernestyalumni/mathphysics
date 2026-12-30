# YM-SEED71qvzvm. Cancellation of the signed Wilson action to every fixed inverse power per site

## Result

Use the ordinary periodic SU(2) Wilson law with probability Haar, coupling \(t\), action \(S_N=\sum_f(1-\operatorname{Re} U_f)\) on the four-torus of integer periods N and four-volume W. Let \(g_N=\log Z_N,\ p_N=g_N/W\). Fix the periods when differentiating. Let \(p_\infty=\inf_N p_N\) over periods at least six in all axes. Finiteness and convergence follow by positive transfer in each direction, or from the comparisons below for large t.

For each fixed integer \(J\ge1\), uniformly on \(\min_i N_i\ge t^{J+2}\), the claim is
\[
  \frac{E_{N,t}S_N}{W}
    =\frac{9}{2t}-\sum_{j=2}^{J}(j-1)c_j^\infty t^{-j}
                       +O_J(t^{-J-1}),                              \tag{1}
\]
with coefficients defined in §1. The same holds with \(-p_\infty'\) using either one-sided derivative. In particular for the spatial triple \(B=(2m,2m,2m)\), \(V=(2m)^3\) its volume and \(m\ge t^{J+2}\),
\[
 \frac{1}{2mV}\left|\frac{d}{dt}K_m\right|
  =\left|\frac{E_{2m,B}S_{2m,B}}{2mV}
                       -\frac{E_{m,B}S_{m,B}}{mV}\right|
          \le C_J t^{-J-1},\qquad K_m=2g_{m,B}-g_{2m,B}.             \tag{2}
\]
The normalizer matters. For \(\log m\asymp t\), multiplying (2) back by \(2mV\) loses more than any fixed power. Section 3 exhibits an explicit positive transfer with a single extra binary variable that changes the physical contrast and its derivative by order one while preserving the scalar precision in (1), (2) and the polynomial thermal count. The effect uses a matched scale \(m e^{-\sigma t}\to b\in(0,\infty)\). Sections 5–6 extend the example to all directions with finite local prices. These tests are outside the Wilson class.

**Conjectured** conditional on **Source-claims** SEED71qvzxom (OM), SEED71qvzxoo (OO) and their paper hypotheses. The signed identities use R157 (1) and R157c (1). No simulation or continuum assertion.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only b22772e16 "$N" | grep -E 'YM-(SEED71qvzx(om|oo|oq)-|SEED71qvzvl-|R157-signed-)'
git show e76374670:"$N/YM-R157c-swap-score.md" | head -50
~~~

## 1. Bulk coefficients

Write \(c_j(A)\) for OM's order-j scalar at zero angle divided by \(A^4\) on the A-cube. OM (2) on a cube of side B with \(A\le B\le2A\), using B as the upper scale and comparing to the A-cube, gives for \(j\ge2\)
\[
               |c_j(B)-c_j(A)|\le C_j A^{-4}(1+\log A)^{P_j}.
\]
The constants here are for fixed order. Telescope successive doublings and one final comparable step to any integer larger than A. This proves the existence of \(c_j^\infty\) and the same estimate for \(|c_j^\infty-c_j(A)|\). The scalar normalization of the pinned frame and the Gaussian determinant are treated at order one in OO.

Put
\[
 P_D(t)=-3\log(2\pi^2)+\tfrac92\log(2\pi/t)
           -3\int_{[-\pi,\pi]^3}\omega(p)\frac{d^3p}{(2\pi)^3}
           -\sum_{j=2}^{D+1}c_j^\infty t^{1-j},
 \qquad \omega(p)=2\operatorname{asinh}\sqrt{\sum_i\sin^2(p_i/2)}.
\]
For every fixed integer \(D\ge1\), taking \(A\in4\mathbb N\) of order \(t^\alpha\) for fixed \(\alpha>0\), OO §3 and its four-axis comparison give
\[
 \sup_{\min N_i\ge A}|p_N(t)-P_D(t)|
      +|p_\infty(t)-P_D(t)|
                 \le C_{\alpha,D}\left(\frac{\log t}{A^4}
                                             +t^{-D-1}\right).       \tag{3}
\]
Indeed choose the fixed grade limit of OO high enough to include the indicated powers. After multiplication by \(t^{1-j}\) the logarithmic factors in the finitely many coefficient errors are absorbed by \(t^{-1}\). Higher terms included in that proof have bounded coefficients and sum to \(O_{\alpha,D}(t^{-D-1})\). The scalar per site at the spatial and temporal corners therefore has (3), and so do their arbitrary positive-transfer extensions. The same bound applies to the limiting log Perron eigenvalue per spatial site at fixed spatial periods at least A by taking the time to infinity.

## 2. Differentiation by convexity

For fixed N, \(p_N''=\operatorname{Var}(S_N)/W\ge0\). The infinite-volume limit is convex by pointwise convergence. Use \(D=2J+3,\ \alpha=J+1\) in (3) at \(t,t\pm t^{-J}\), keeping N **unchanged** and taking A near \(t^\alpha\). Then (3) is \(O_J(t^{-2J-2})\) at all three values. Convexity sandwiches both one-sided slopes at t between the two secants. Since \(P_D''(u)=O_J(t^{-2})\) there,
\[
 |p_N'(t)-P_D'(t)|\le C_J(t^{-2J-2}t^J+t^{-J}t^{-2})
                      \le C'_J t^{-J-2}.
\]
The identical argument applies to \(p_\infty\). Discard the terms with \(j>J\) in \(-P_D'\) to get (1). Subtraction now gives (2) with the actual common bare coupling. No derivative was taken through a chart error or through a change of periods.

For even m use the swap notation of R157c §1, \(H=e^{-K_m}\), common endpoint law \(\pi\), affinity observable F, odd observable M, transported scores \(s_v,b_v\) for a smooth swap-equivariant velocity v. In particular
\[
  \frac{|\mathbb E_\pi[(F-H)s_v+MF b_v]|}{2mV H}
                         \le C_J t^{-J-1}.                          \tag{4}
\]
This bounds the signed combination. It does not separately bound either absolute score or the transported Fisher cost. Even on a bounded active band, where H has a fixed lower bound, the four-volume factor remains.

## 3. One slow variable invisible at this precision

At each time slice add a single two-state variable with positive transfer
\[
           D_t=\begin{pmatrix}1&q\\ q&1\end{pmatrix},
          \qquad q=e^{-\sigma t},\quad \sigma>0\ \text{fixed}.
\]
This is an ordinary counting-measure Boltzmann factor of price \(\sigma\) on a flip and zero otherwise, with no change to the Wilson coupling. Use \(T_B\otimes D_t\) with the same spatial B. The auxiliary factor has no spatial locality assumption and singles out the time axis. It serves only as a test of scalar information. Its Perron-normalized eigenvalues are \(1,r=(1-q)/(1+q)\).

For time period n and spatial volume V the extra log partition is
\[
               n\log(1+q)+\log(1+r^n).
\]
The extra log trace after Perron normalization lies between zero and \(\log2\). Consequently OO (1) still holds since \(V\ge A^3\), and OO (2) has precisely the same coefficient. On boxes with minimum period A, the addition to the pressure per site is at most \(q/A^3+(\log2)/A^4\), within (3) for the fixed polynomial choices of A. The limit with all periods large is unchanged. The absolute derivative of that pressure addition is \(O_\sigma(q/A^3)\), by \(r'=2\sigma q/(1+q)^2\). This preserves (1) and (2) here. The leading log ranks and level counts obtained by tilting a polynomial-time trace in SEED71qvzxoq §§1–3 are equally insensitive at their stated scales.

In contrast, the exact added thermal contrast at m is
\[
                   \Phi(r^m),\qquad
                   \Phi(y)=2\log(1+y)-\log(1+y^2).
\]
Along even integers \(m\sim b e^{\sigma t}\) for fixed \(b>0\), we have \(r^m\to y=e^{-2b}\). Taking the derivative first at **fixed m** gives
\[
       \partial_t\Phi(r^m)\longrightarrow
            \frac{4\sigma b\,y(1-y)}{(1+y)(1+y^2)}>0,               \tag{5}
\]
since \(m r'/r=2\sigma m q/(1-q^2)\). With \(b=1\), the extra contrast alone exceeds .061 eventually, since \(y>1/8\) and \(\Phi(1/8)=\log(81/65)\). With \(b=\tfrac12\log40\), the extra contrast alone tends to \(\log(1681/1601)\) strictly between .0305 and .061. This latter statement concerns the auxiliary factor alone. No value of the Wilson contrast on that sequence is assumed.

This also exhibits the loss at the matrix level. The added physical excitation energy is \(-m\log r\to 2b\). It contributes \(e^{-2b}+o(1)\) to the excited weight even when paired only with the original vacuum, and is inside every cutoff \(Y=(2m)^3/t^a\) at fixed \(a>0\). A bound such as (2) cannot exclude this contribution by matching further fixed coefficients. Any exclusion for Wilson theory must use information beyond these bulk estimates.

## 4. If the polynomial traces were even more accurate

A separate spectral observation from the independent review of SEED71qvzxoq (OQ) illustrates how little change is needed. On the physical sequence, insert the single eigenvalue \(u_*=\exp(-1/m)\) into the normalized spectrum in decreasing order. Keep just one vacuum. At any fixed polynomial time \(h\asymp t^\alpha(\log t)^\nu,\ \alpha>0\), the change in log trace satisfies
\[
  0\le\Delta z(h)=\log(1+e^{-h/m-z(h)})
      \le e^{-z(h)}
      =\exp[-(\pi^2/15+o(1))V/h^3]
\]
by OO. This is invisible even to absolute inverse-power errors in that log trace. The consecutive spacing estimate OQ (8) persists by increasing its additive constant by one if needed. For OQ (12), the count through w increases by at most one, hence by at most a factor two, while the count in the following window never falls. Halve its lower constant. All exact physical tails above \(V/t^a\) for fixed \(a>0\) are eventually unchanged. Nevertheless
\[
       K_m\ge z(m)\ge\log(1+e^{-1})
\]
for the enlarged spectrum, by monotonicity of the normalized traces.

One can realize the modified spectrum as a compact positive semidefinite Markov operator with strictly positive transition probabilities. Give each positive integer j probability \(2^{-j}\), and let \(P_j\) be conditional expectation onto the partition into the first \(j-1\) singletons and the entire remaining tail. If the new list is \(1=v_1>v_2\ge\cdots\downarrow0\), put
\[
                          \sum_{j\ge1}(v_j-v_{j+1})P_j .
\]
The norm-convergent sum is compact and the first summand dominates a positive multiple of the independent redraw kernel pointwise. Since the increasing subspaces have dense union and each adds one dimension, the eigenvalues are exactly the given list. This construction treats each box separately, without the spatial Wilson kernel or consistency of a local four-dimensional action.

## 5. Keeping all four transfer directions

Even the scalar consistency under all four axis choices admits a related example. This time add a classical bit at each site with a **hard equality constraint** on every adjacent pair in all four directions. In phase zero give each site two microscopic choices of costs zero and \(4\sigma\). In phase one give it only the first choice. Use counting measure. The added partition factor, for any rectangular periods, is exactly
\[
                   (1+q)^W+1,\qquad q=e^{-4\sigma t}.
\]
This system has a constraint and extra microscopic labels absent from the Wilson law. It preserves permutation of the axes, local dependence of the factors, positivity of the transfer and the rule that the bare parameter multiplies a fixed price. The two nonzero transfer levels in any direction are \((1+q)^V,1\), where V is the volume transverse to that direction. One sees this by assigning half of the slice weights at each end of the transfer, giving a rank-one block in each constant-bit sector. If only the scalar traces matter, a two-dimensional orthogonal change of basis gives strictly positive matrix entries, with diagonal \(((1+q)^V+1)/2\) and off-diagonal \(((1+q)^V-1)/2\). This basis change does not remove the constraint in the local model.

The added pressure per site is \(\log(1+q)+W^{-1}\log(1+e^{-W\log(1+q)})\). It changes the limiting pressure by \(\log(1+q)\), smaller than every inverse power. Its derivative has magnitude at most \(4\sigma q\). Thus (1)–(3) still hold with the same asymptotic coefficients. The extra normalized thermal log is between zero and \(\log2\) in every direction. The secants and OO (1)–(2) still hold.

On the running sequence \(m\sim b e^{\sigma t},\ V=(2m)^3\), the added physical energy is \(m V\log(1+q)\to 8b^4\). Set \(y=e^{-8b^4}\). The added contrast tends to \(\Phi(y)\) and its derivative at fixed periods tends to
\[
                   32\sigma b^4 y\,\Phi'(y)>0.
\]
For example \(8b^4=2\) gives the same failing extra contrast as §3 at \(b=1\). The enlarged normalized transfer is a direct sum of the old spectrum and a scaled copy with all one-step energies shifted by \(V\log(1+q)\). This preserves OQ (12), as shown for tensor products in §6. In contrast to §4 this example changes the log trace by order one at polynomial times on the running boxes. This is allowed by the actual per-site accuracy. Ruling out this mechanism requires using more of the Wilson structure than positivity, axis comparison and the stated expansion alone.

## 6. Finite local prices and strictly positive kernels

Replace the equality constraint of §5 by a finite price \(B_0>8\sigma\) on each disagreeing bond. Equivalently use a three-state site with labels of bit zero at prices 0 and \(4\sigma\), and a third label of bit one at price zero. Put \(p=e^{-B_0t}\). This is a strictly positive local model with axis symmetry. In any transfer direction its electric matrix is a tensor product of the two-bit kernel with entries 1 on the diagonal and p off the diagonal, pulled back by the local label maps. This is positive semidefinite and has strictly positive entries. Multiplying by the positive half-slice weights preserves these properties. The top level is simple. No assumption of a uniform mixing rate is made.

Let \(Z_{\rm hard}\) and \(Z_{\rm fin}\) be the added partition factors of §§5 and 6. Every nonconstant bit configuration has a disagreement on any chosen spanning tree. Given the root bit and all tree disagreement indicators the bit configuration is fixed. Discard the non-tree prices and bound all microscopic sums by \((1+q)^W\). This gives
\[
 0\le Z_{\rm fin}-Z_{\rm hard}
      \le 2(1+q)^W\big((1+p)^{W-1}-1\big),\qquad
 Z_{\rm fin}\le 2(1+q)^W(1+p)^{W-1}.                               \tag{6}
\]
Thus \(W^{-1}\log Z_{\rm fin}\) lies between \(\log(1+q)\) and \(\log(1+q)+\log(1+p)+(\log2)/W\). This preserves (3) and hence (1)–(2) by convexity.

In a transfer direction with transverse volume V, testing the all-zero-bit group gives a Perron eigenvalue at least \((1+q)^V\) by the rank-one block there. The added normalized log trace per transverse site at integer period h is therefore at most
\[
                       h\log(1+p)+(\log2)/V .
\]
Through any fixed polynomial width A and for spatial sides at least A this is \(O(A^{-3})\). For \(h>A\) use monotonicity at A. This verifies the OO error scale, hence also its leading coefficient on the indicated schedules. Moreover, any tensor product with an auxiliary positive semidefinite transfer preserves OQ (12) with its original constants. Write \(\ell_j\ge0\) for the auxiliary one-step energies. The count through w is \(\sum_{\ell_j\le w}r(w-\ell_j)\). Apply OQ (12) separately to each term, using \(D_{w-\ell_j}\le D_w\) and \((1+w-\ell_j)^{-4}\ge (1+w)^{-4}\). Count multiplicities before adding.

Finally on the running boxes of §5, for either period m or \(2m\), (6) gives \(\log Z_{\rm fin}-\log Z_{\rm hard}=O(Wp)=o(1)\). Conditional on no disagreement the finite-price ensemble is exactly the hard ensemble. All total prices are bounded by \(C W\). Hence the derivative discrepancy is \(O(W^2p)=o(1)\) since \(B_0>8\sigma\). Both the contrast limit and the strictly positive derivative limit of §5 survive. Thus even strict positivity with finite, fixed, local prices in every axis and the bulk conclusions proved here allow a physical contribution missed by those conclusions. The added three-state field has no role in the ordinary SU(2) law.

One can even preserve the early signed information estimate in SEED71qvzvl §7 along this sequence. On the same long ring the auxiliary microscopic choices are independent given the bit configuration, with each choice depending only on its own bit. Hence, for two distinct slices, their mutual information equals that of their bit arrays, and the same holds for conditional information with a third distinct slice supplied. This follows by the chain rule, since the bits are included in the labels and the independent private choices carry no further prediction. The probability of any disagreement on the ring is at most \(O(Wp)\) from (6). The entropy of a single bit slice is at most
\[
           \log2+\log2+O(Wp)V\log2=O(1)
\]
by disclosing the disagreement flag and then either a constant bit or the whole slice. Here \(W V p=o(1)\). Independence from the Wilson factor makes the extra mutual and conditional information additive. Both cost only \(O(1/V)\) per spatial site. Thus their short-distance asymptotics likewise cannot prevent the late contribution.

## 7. The same example at every fixed positive disagreement price

We now allow **any fixed \(B_0>0\)** in §6, keeping \(\sigma>0\) and the matched scale \(m e^{-\sigma t}\to b>0\). Spanning-tree comparison (6) still gives all the bulk and normalized polynomial-time estimates. To recover the physical contrast and its fixed-period derivative, a direct approximation to the entire partition function by the hard model is unnecessary. At small \(B_0\) the log of the defect partition function can be large. It will cancel between the two periods.

Here is a shorter improvement when \(B_0>4\sigma\), suggested by the independent review. Let K count disagreeing bonds. Use \(Kp^K\le(\mathrm e p)^K\) on \(K>0\) in the tree sum of (6). Thus \(E K=O(Wp)\) on the matched sequence. Given the bits, the mean total price is
\[
                B_0 K+\frac{4\sigma q}{1+q}N_0,
\]
where \(N_0\) counts zero bits. Its second term is bounded since \(qW=O(1)\). Conditioning away all disagreements therefore costs \(O(Wp)\) in the derivative too. For the entropy, one root and the tree disagreement indicators encode the array. Subadditivity and concavity give at most \(\log2+(W-1)h_{\rm bin}(EK/(W-1))\) for large t, hence \(O(1)\). Below we use the full geometry to remove the restriction on \(B_0\).

### 7.1. A finite gas of small components

Use periods \(m,2m,2m,2m\) or \(2m,2m,2m,2m\). Join two distinct bonds if they lie on a common elementary square. This graph has bounded degree. The disagreement set has even cardinality on each square. Every connected component in this graph separately has that property, since all its bonds on a given square are joined. Call a component small if its cardinality k is less than \(m/100\).

A small component lifts to a finite square-even bond set in \(\mathbb Z^4\). Indeed lift a spanning tree of the component using the adjacent squares. Its diameter is at most \(2k+2\) in coordinate distance. Any adjacency including its witnessing square is consistent with this lift because there is no nonzero period of size \(4k+6\) or smaller. For each square meeting a lifted bond, all other disagreement bonds on it belong to the same component and are at their unique nearby lifts. The finite square-even set is the boundary of a vertex set of size at most \(Ck^4\). Integrate its indicators modulo two along paths from outside a containing box. Adjacent coordinate exchanges and backtrack removal leave the sum unchanged, and the exterior of the box is connected. The resulting bit equals zero there. Its support is the desired filling. In particular \(k\ge8\), since through any filled site a line in each of the four directions must leave the finite support on both ends.

Let \(\mathscr P\) consist of all nonempty, connected, square-even small bond sets. Two are incompatible if they overlap or have adjacent bonds. Every mutually compatible family has exactly two bit assignments. One is obtained by taking the symmetric difference of the projected finite fillings, the other by flipping all bits. Conversely every field with only small components is obtained this way. Let
\[
       G_W(p)=\sum_{\mathcal A\ {\rm compatible}}
                     \prod_{C\in\mathcal A}p^{|C|}.
\]
The subscript W stands for the indicated shape. The number of connected sets of size k containing one specified bond is at most \(C_0^k\), by a walk around a spanning tree. Thus the number of size-k candidates incompatible with a given member of size l is at most \(C_0^{k+1}l\), enlarging the constant if needed.

Set \(\delta=\log(1+q)\), let A be the number of sites in the symmetric difference of the fillings, and let \(E_p\) use the normalized gas. For the partition restricted to small components the exact formula is
\[
         Z_{\rm sm}=G_W(p) E_p F,\qquad
              F=e^{\delta A}+e^{\delta(W-A)}.                       \tag{7}
\]
For a fixed combination of large and small components there are at most two bit assignments, of combined weight apart from the bonds at most \(2e^{\delta W}=O(1)\). Discard incompatibilities with and among the large components, keeping the full small gas. Since \(Z_{\rm sm}\ge G_W\),
\[
 \frac{Z_{\rm fin}-Z_{\rm sm}}{Z_{\rm sm}}
       \le C\left\{\exp\left[C W\sum_{k\ge m/100}(C_0p)^k\right]-1\right\}.
\]
This vanishes faster than every power of \(1/m\), also after multiplying by W to control the derivative of the log ratio via the bounded total price.

### 7.2. The common extensive term

For any subcollection S let \(G_S\) denote its gas polynomial. For all complex \(|p|\le p_0\) with absolute \(p_0>0\) small enough, \(G_S\ne0\) and for \(C\in S\),
\[
           \left|\frac{G_S}{G_{S\setminus\{C\}}}-1\right|
                    \le (2|p|)^{|C|}.                             \tag{8}
\]
Indeed split off occupation of C. The difference from one is \(p^{|C|}\) times the ratio after deleting all its incompatible neighbors from \(S\setminus\{C\}\) to the polynomial before those deletions. Induct on \(|S|\). Each deletion of D costs at most \(\exp[2(2|p|)^{|D|}]\) in modulus by the induction hypothesis. The counting bound makes the product at most \(2^{|C|}\) on choosing \(p_0\) small. This also closes nonvanishing, starting at the empty family.

Telescoping the analytic logs in (8) from p zero gives \(|\log G_W|\le C W\) on that disk. The Taylor coefficients of \(W^{-1}\log G_W\) are identical for the two periods through degree \(\lfloor m/1000\rfloor\). To verify this introduce independent indeterminates \(z_C\) and then set \(z_C=p^{|C|}\). A log monomial with disconnected support in the incompatibility graph has coefficient zero. Set the other indeterminates to zero, so the partition factors across those components and its formal log adds. For a connected support of total degree j in p, including repetitions, its bond union is connected and has at most j bonds. Distribute its coefficient equally among the distinct sites incident to the union. After division by W it suffices by translation to sum the shares at a fixed origin. For \(j\le m/1000\) these rooted patterns lift bijectively to the same patterns of the infinite lattice on both tori. Their diameters are at most \(2j+2\), the size cutoff is inactive, and all incompatibilities and site counts are preserved. Their multivariate coefficients depend only on these incompatibilities and the powers, proving equality.

Hence Cauchy's coefficient estimate gives, at \(p\le p_0/4\),
\[
        2\log G_{mV}-\log G_{2mV}=O(W e^{-cm}),\qquad
   \partial_t(2\log G_{mV}-\log G_{2mV})=O_{B_0}(W e^{-cm}) .       \tag{9}
\]
Indeed \(\partial_t=-B_0p\partial_p\) on these terms, so the differentiated tails pay at most a linear factor in the degree.

### 7.3. Small field and fixed-period derivative

A signed version of the deletion argument, suggested in the parallel review, also prices the field dependence. Give bit zero spin \(+1\) and bit one spin \(-1\). The site weight for spin \(\tau\) is \((1+q/2)(1+u\tau)\) with \(u=q/(2+q)\). Expand in u and sum both overall signs. Only even sets X of sites survive. Put \(R_X\) equal to the gas with activities
\[
          p^{|C|}(-1)^{|X\cap F_C|}
\]
divided by \(G_W\), where \(F_C\) is the filling of C. This sign is exactly the product of the spins on X contributed by that filling even when fillings overlap. Therefore
\[
      \frac{Z_{\rm sm}}{G_W Z_{\rm hard}}
         =\frac{\sum_{|X|\ {\rm even}}u^{|X|}R_X}
                {\sum_{|X|\ {\rm even}}u^{|X|}} .                  \tag{10}
\]
Estimate (8) applies without change to either choice of signs for all complex \(|p|\le p_0\). Delete in both gases every member whose filling meets X. The remaining gases are identical. At most \(C k^4 C_0^k\) size-k fillings contain a specified site, by choosing a root bond within distance \(O(k)\) and using the connected-set count. Summing the log costs in (8) gives
\[
             |R_X-1|\le \exp(C|X||p|^8)-1
\]
on a fixed smaller disk. Since \(Wu=O(1)\), the numerator minus denominator of (10) has absolute value \(O(|p|^8)\). Indeed use \({W\choose j}u^j\le(Wu)^j/j!\) and \(e^{Cj|p|^8}-1\le Cj|p|^8 e^{Cj|p|^8}\). One more factor j leaves the bound unchanged. The denominator is at least one for real u and \(q\partial_q u\le u\). Thus the ratio minus one and its \(q\partial_q\) derivative are \(O(p^8)\) for positive p. The same bound for \(p\partial_p\) follows by Cauchy on a circle of radius \(p/2\) about p, using the complex bound with u held fixed. This controls the derivative at fixed periods since
\(\partial_t=-B_0 p\partial_p-4\sigma q\partial_q\).

Equations (7)–(10) and the large-component estimate give
\[
 \log Z_{\rm fin}=\log G_W + \log Z_{\rm hard}
                     +O(p^8)+o(m^{-1})
\]
with the same error orders for its derivative. Subtract the extensive term by (9) at the two periods. The limiting contrast and derivative are exactly those in §5 for every fixed \(B_0>0\).

A given bond belongs to a small component with probability \(O(p^8)\) under the untilted gas by summing occupation bounds \(p^k\) over its possible components. The tilt F in (7) is bounded above and below by positive constants. Including the discarded large families costs less than every inverse power of m. A spanning tree **inside a slice** and bit entropy subadditivity therefore bound the bit-slice entropy by \(\log2+C V t p^8\). The addition to each early information per spatial site in §6 is at most \(O(1/V+t p^8)\), negligible to every fixed inverse power of t. For small \(B_0\) this last argument is a per-site bound only.

**GAP.** No small bound on the absolute signed response at the physical width, on the retained weighted sum of SEED71qvzxoq (11), or on the corresponding continuum spectrum follows here.
