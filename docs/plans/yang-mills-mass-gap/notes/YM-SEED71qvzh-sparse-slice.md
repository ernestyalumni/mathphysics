# YM-SEED71qvzh. A small normalized cost and a large loss on sparse Wilson cuts

## Result

On sides \(m,2m,2m,2m\) with \(m\ge\beta\to\infty\), compress \(C=T^m\) by integrating out all but an arbitrary deterministic set of at most \(\beta^{1/500}\) raw spatial links at the cut. The **unsmoothed** compressed log purity cost is \(O(\beta^{-3/500})\), uniformly over all such sets.
The retained Schatten norm fraction is \(\exp[-3N\log\beta+O(N)]\) at every positive integer index and at infinity, with \(N=(2m)^3\).
Equation (10) also covers the simultaneous span of all terms that omit many raw links, or have low spin on many links. Section 7 gives an alternative test using the same positive trial at multiple resolutions. It leaves the physical cost of the full operator open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the Wilson transfer, the simultaneous face comparison and the estimates adapted from SEED71qvzg. Author-side readers checked the sparse geometry, the normalized comparison and the norm obstruction. Paper only. No measurement, formal replay or contraction run.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvzg-poisson-seam SEED71qvzf-spectral-cubature \
         SEED71qvze-thermal-cubature R552ch-wilson-seam \
         R428c-wilson-schmidt R411-purity-tail R451-excitation-residual
do
    git show 16a241b14:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Conventions and target

Use the full spatial Haar kernel with half magnetic weights and integrated temporal links, Eq. (3) of SEED71qvzf **before** taking the feature-space Gram operator there. Write this slice operator as \(T\), with \(3N\) raw links. Its restriction to the tree section is the kernel representative used in SEED71qvzg. The feature operator has the same nonzero spectrum but does not carry these raw projections.

A pivot square in SEED71qvzg uses the positive orientation in increasing axes and the lower corner as base, evaluated after the ordered spatial tree rotation. At the far end the inward normal links are inverses of positive-time links. In the active-band test at the end of its §7, only the **clipped** cost has the derivative on that band. The full cost uses all of (23) there.

For a nonzero positive trace-class operator \(D\), set
\[
       k(D)=2\log\operatorname{Tr}D-\log\operatorname{Tr}D^2.
\]
For a raw link set \(E\), let \(P_E\) integrate out all complementary raw links against product Haar and put \(C_E=P_E C P_E\) on its range. This is a compression of amplitudes. Both open ends are integrated separately. No normalized conditional probability law is used in the projection.

In §§2–4 put \(l=\beta^{1/500},\ \delta=\beta^{-1/2}=l^{-250}\). We prove
\[
          \sup_{|E|\le l} k(C_E)\le C_0 l^{-3}.                   \tag{1}
\]
The choice of \(E\) may depend deterministically on the regulator. A field-dependent mask would require a new argument.

### 2. From unsmoothed raw links to a short list of loops

The kernel of \(C_E\) is separately invariant under endpoint site gauges on the retained graph. Indeed extend a gauge to the full lattice slice and change the integrated variables. Fix a tree in each connected component of \(E\). In Haar variables the value on the tree integrates out, and the remaining variables are the unit-quaternion holonomies \(H_j\) along the fundamental loops based at the corresponding component root. There are \(d\le l\) such variables. Each loop uses at most \(2l+1\) steps with repetitions. A change of variables and restriction to functions independent of the tree leaves the nonzero spectrum unchanged. If \(d=0\) the kernel is constant. For \(d>0\), write \(D\) for the resulting kernel.

Apply the Poisson construction of SEED71qvzg (1) to \(D\) with unit weights, writing the cost as \(k_E(t)\). The two formulas in (3) there use the actual raw open-end law, reading just the loop variables. In particular they use two independent copies before the crossed multiplication. We claim
\[
          |k_E(t)-k_E(0)|\le 6d\sqrt\beta\,t.                   \tag{2}
\]
Fix the forest. Varying one chord while the others are fixed changes just one raw endpoint link. Each unintegrated endpoint weight as a function of that link is proportional to \(e^{b\cdot u}\), with \(|b|\le3\beta\) from four half magnetic plaquettes and one electric plaquette. This remains a positive mixture after other links are integrated. Left and right multiplications and inversion are round isometries. The round Laplacian thus satisfies \(-\Delta_j D\le9\beta D\) pointwise in the first argument since
\(-\Delta e^{b\cdot u}=(3 b\cdot u-|\nabla(b\cdot u)|^2)e^{b\cdot u}\).
The same inequality holds for \(D^2\) by differentiating its first factor. Integrate their diagonals and use \(\ell_j^2\le\ell_j(\ell_j+2)\). Each of the two nonnegative means in SEED71qvzg (2) starts below \(3d\sqrt\beta\), and decreases by the nonnegative harmonic sums after its (20). This proves (2). At
\[
                      t=\delta l^{-4}                          \tag{3}
\]
the price is at most \(6l^{-3}\). The small price here uses a single raw edge per chord, unlike a reversal of the full pivot map.

### 3. Roots, fillings and the relative tilt

Fix \(M=\lceil l^{72}\rceil,\ r=\lceil l^{24}\rceil,\ p=l^2\). Cluster graph components by taking the transitive closure of distances at most \(50M\), in the periodic maximum metric. Each cluster has diameter at most \(C l M\). For each cluster choose a deterministic root and lift its neighborhood to a box about that root in the spatial covering lattice. This is possible since \(l M=o(m)\). On each arm and each end, use signed ordered spatial paths and then inward depth from that root, throughout a box covering the cluster with a margin \(10M\). All paths have length \(O(lM)\). Separate boxes around different clusters may overlap. The two physical ends are disjoint at these depths.

For each connected component of the original retained graph, draw one extra Haar rotation independently at each end of every arm. Conjugating all its loops by this common rotation preserves the raw joint law by site gauge invariance. **Inside this Haar average**, first conjugate its loops by the transport from the cluster root to the component root. Given the whole field, this just right-translates the auxiliary Haar rotation. It permits evaluating the loops in the cluster frame while keeping a separate random rotation per component. A field-dependent rotation without the Haar average would not justify the step.

Every loop lifts with no winding and has an oriented filling with at most \(Cl^2\) faces counted with multiplicity, within distance \(Cl\) of its component. Sort its path by adjacent swaps, then cancel inverse steps. The swapped squares give such a filling, with incidence boundary the original path. Let \(F_f=\delta^{-1}\operatorname{Im}U'_f\) for its faces in the cluster frame. Write \(V_j=\sum_f b_{jf}F_f\) for the signed sum on the filling, with \(\sum_f |b_{jf}|\le Cl^2\). Apply the additional component rotations to these vectors by the adjoint action when evaluating a paired weight.

In the cluster frame each link has \(L^q\) chord at most \(C l M\delta\sqrt q\) by the ordered-path proof of SEED71qvzg (9). The scaled imaginary part of a loop differs from \(V_j\) in \(L^p\) by at most
\[
                       C\delta l^2(lM)^2 p=O(l^{-100}).         \tag{4}
\]
Indeed both linearizations give the signed sum of framed link imaginary parts on the boundary. A product with \(O(l)\) factors costs the sum of pairwise chord products and the \(O(l^2)\) four-link products together cost the same order. Also \(\|1-H_j\|_q\le C l^2\delta\sqrt q\) by the swaps and the one-face moments. These estimates are uniform in the subsequent rotations.

Put \(x=l^{-4}\). For each paired loop replace its normalized Poisson factor by
\[
                   (1+|V_j-V'_j|^2/x^2)^{-2},                   \tag{5}
\]
where the primes just indicate the paired vector, with both rotations included. We give the estimates for either product in the analogue of SEED71qvzg (3). The expected negative log of each entire weight used here is \(O(l\log l)\). Indeed the expected squared scaled differences in a single factor are \(O(l^4)\), so apply concavity of log to the single factor and add. This also holds for the intermediate Gaussian inputs in §4 by their bounded covariance norm and the filling count. It holds with the extra rotations fixed. Hence SEED71qvzg (5) applies with \(p=l^2\) and a uniform constant. All log-normalizer errors below are relative.

The scaled real component of a loop contributes \(O(\delta^2 l^8p^2)\) to the \(L^p\) squared-difference error by the chord bound. Over all factors this costs \(O(l x^{-2}\delta^2 l^8p^2)\). Replacing \(1/(\cosh t-1)\) by \(2/t^2\) costs \(O(l^5\delta^2p)\) by the bounded difference of the coefficients. The log of (5) is \(C/x\)-Lipschitz in its vector input, so (4) costs \(O(l x^{-1}l^{-100})\) in total. All three errors are \(O(l^{-90})\). Logarithmic interpolation as in SEED71qvzg (5) transfers these estimates to both log normalizers.

### 4. Many locations, finite propagation and angular budget

Apply the interpolation of SEED71qvzg §4 to the product \(h\) of (5) with the extra rotations fixed. The input indices are now the scalar components of **all distinct faces in the fillings**, on their respective ends. Keep multiplicities in the coefficients. For index \(i\) on face \(f\) take
\[
     a_i=C x^{-1}\sum_j |b_{jf}|,\qquad
     \sum_i a_i\le C x^{-1} l^3=C l^7 .                         \tag{6}
\]
The sum in the definition uses loops of the same end. Drop indices of weight zero, whose derivatives vanish identically. The bounded logarithmic first and second derivatives of (5) at unit scale give \(|\partial_i h|\le a_i h\), \(|\partial_{iu}h|\le C a_i a_u h\). The second bound includes the Hessian of the log and the product of the two first derivatives.

Take independent copies of the covariance SEED71qvzg (10) for distinct clusters, ends, arms and colors. Within a cluster restrict that full covariance to the filled faces, keeping all joint entries. The following details give the uniformity needed to reuse (12)–(17) there.

* For a fixed derivative index \(i\), use the incidence equations within radius \(3M\) of its face. The direct incidence of a face in another cluster is zero because the filling enlargements are \(O(l)\). A path of another cluster could still use the varying edge. Its commutator in the scaled imaginary part costs \(C\delta\sqrt p\) in \(L^p\), since the ordered path visits the edge at most once. The same estimate holds for its own cluster. Thus no disjointness of the sets of all path links is needed.
* With \(H,B\) as in that note (12), the curl error and the divergence error are at most \(C a_i\delta(l M)^2p\) per entry. The expansion of framed links and the action derivative use \(lM\) in place of \(M\). For the differentiated test, the error from the path and prefix variations is at most \(C a_i\delta lM\sqrt p\sum_u a_u\), covered by the same bound using (6). These estimates use Hölder after keeping the original tilt. There is no independence assumption about different patches of a Wilson sample.
* Reflection gives twice the tangential boundary source as before. The \(M\)-step inversion reads no other cluster's sources. The accumulated incidence error divided by \(a_i\) is \(O(\delta l^2 M^3p)=O(l^{-30})\). For the averaged walk remainder the three terms are bounded by
\[
          C\left(\sqrt{p/r}+\delta (l M)^2p+r\sqrt{p/M}\right)
                     =O(l^{-11}) .
\]
Indeed the strip in the cluster frame has only \(r\) steps, and the derivative index stays fixed through all translations. All translated walks and strips remain within the margin.

Consequently the integrated log error in either comparison is \(O(l^{-11}\sum_i a_i)=O(l^{-4})\), using the integrable \(\theta^{-1/2}\) factor. The estimate holds uniformly in the rotations. Now integrate the independent rotations at **each** end and arm. Positive multiplicative bounds survive this step. The two Gaussian ends including their rotations are independent and each has the same law in both integrals. Thus the Gaussian crossed expectation equals the square of the Gaussian single expectation. Cancellation need only hold **after** this last average. This gives \(k_E(t)=O(l^{-4})\) at (3). Equation (2) proves (1).

### 5. The discarded Schatten mass

We now work at the exact unsmoothed cut. The following calculation is independent of the Gaussian comparison. For \(b>0\) write
\[
 J(b)=\int e^{-b(1-\operatorname{Re}u)}du,\qquad
 R_\beta=\frac{J(\beta/2)^2}{J(\beta)}<1,\qquad
              R_\beta\asymp (1+\beta)^{-3/2} \quad(\beta\ge1).
\]
Strict Cauchy gives the strict inequality and the one-face integral gives the power. For integer \(q\ge1\) or \(q=\infty\), with Schatten norms on the full raw space, we claim
\[
 \boxed{\quad J(3\beta)^{2N+1}\le
          \frac{\|P_E C P_E\|_{S_q}}{\|C\|_{S_q}}
        \le R_\beta^{(2N-2-|E|)_+}.\quad}                        \tag{7}
\]
Here \(E\) is an arbitrary fixed subset.

For the upper bound take each spatial pivot face of SEED71qvze §1 whose solved chord is outside \(E\). There are \(b\ge(2N-2-|E|)_+\) of them. Hold the tree links and every nonsolved variable fixed, including the unselected solved chords. In reverse pivot order each remaining face integrates in its own new raw chord, which has one occurrence. This works at fixed tree links because their endpoint multiplications preserve Haar. In particular, for the sum \(V\) of the selected spatial prices,
\(\int_{E^c} e^{-\beta V/2}=J(\beta/2)^b\) at fixed retained values. Weighted Cauchy gives the form inequality
\[
             P_E\ \preceq\ J(\beta/2)^b\,\exp(\beta V/2),        \tag{8}
\]
where the right side is multiplication. Sandwich by \(C^{1/2}\). The left side has the same nonzero spectrum as \(P_E C P_E\). By eigenvalue order its \(q\)-power trace is at most the corresponding trace on the right. At positive integer \(q\) the latter is \(J(\beta/2)^{bq}\) times the Wilson integral of period \(qm\), with the selected faces halved on \(q\) distinct spatial cuts. This tilted integral is at most
\([J(\beta/2)/J(\beta)]^{bq}\operatorname{Tr} C^q\) by R552ch (1) and the normalized multiplier comparison used in SEED71qvzg §2. Take roots and then the operator-norm limit.

For the lower bound it suffices to use the constant vector and show
\[
          \int C(x,y)\,dy\ \ge\ J(3\beta)^{2N+1} C(x,x).        \tag{9}
\]
Use the same spatial tree section for both variables, allowed by separate site invariance. Starting from \(y=x\), perturb every final chord by an independent left multiplier with density \(e^{-3\beta c}/J(3\beta)\). Its mean quaternion is \(a\cdot1,\ 0\le a\le1\). Hold all interior variables, including temporal links, fixed. In any affected face the real trace in expectation is the old trace times \(a^r\) if \(r\) perturbed chords occur. They occur once each. Thus the mean increase in action is at most \(3\beta(2N+1)(1-a)\), counting four half spatial faces and one temporal face per chord. Jensen after dividing the integrand by the proposal density recovers exactly this amount from the mean inverse log density, along with \((2N+1)\log J(3\beta)\). This proves (9) after interior integration. Now \(\|P_E C P_E\|_{S_q}\ge\langle1,C1\rangle\) and \(\|C\|_{S_q}\le\operatorname{Tr} C\), giving (7).

For \(|E|\le l\) taking logarithms in (7) gives
\(-3N\log\beta+O(N+(1+|E|)\log\beta)\), uniformly in \(q\). Both normalizations in \(k\) lose this leading term. The difference of the remaining terms is far too uncertain in (7) alone to imply (1).

### 6. Arbitrary superpositions of omissions and low spins

On each raw link fix the orthogonal projector onto spherical degrees through \(s\ge0\), of constant Haar diagonal
\(D_s=\sum_{\ell=0}^s(\ell+1)^2\) for integer \(s\). The following argument includes \(s=0\), projection onto constants. Let \(P_{\ge d,s}\) keep the simultaneous space with **at least** \(d\) links in the corresponding low subspaces and unrestricted degrees elsewhere. Thus for \(s=0\) its range is the closed span of all functions on at most \(3N-d\) raw links, with no common omitted set required. For \(1\le d\le3N\) set \(p_0=d/(3N)\) and \(r_0=D_s R_\beta\). When \(r_0<p_0\) one has
\[
  \frac{\|P_{\ge d,s} C P_{\ge d,s}\|_{S_q}}{\|C\|_{S_q}}
 \le \exp\left[-(2N-2)
   \left(p_0\log\frac{p_0}{r_0}
       +(1-p_0)\log\frac{1-p_0}{1-r_0}\right)\right].          \tag{10}
\]
At \(p_0=1\) use the continuous limit.

To prove this, take the solved raw chord set of the spatial pivot squares, of size \(b=2N-2\), and let \(S\) be a uniform translate and coordinate permutation of this set. Each raw link has inclusion probability \(b/(3N)\). Let \(L_e\) be its one-link low projector. For any \(I\subset S\) the product \(\prod_{e\in I}L_e\) satisfies the form bound (8) with the corresponding \(|I|\) faces and the additional factor \(D_s^{|I|}\). Indeed at fixed other links apply weighted Cauchy to each Fourier coefficient and sum the squared basis functions pointwise. The product low space has constant diagonal \(D_s^{|I|}\). Triangular integration still applies to that subset, even for squares sharing links. Consequently
\[
  \|C^{1/2}(\prod_{e\in I}L_e)C^{1/2}\|_{S_q}\le r_0^{|I|}\|C\|_{S_q}.
\]
For \(u\ge0\) the commuting projections give
\[
  P_{\ge d,s}\ \preceq\ e^{-u b p_0}
     E_S\prod_{e\in S}\big[I+(e^u-1)L_e\big].
\]
On each joint label with at least \(d\) low links, the expected number of low links in \(S\) is at least \(bp_0\). Apply Jensen to its exponential. Sandwich by \(C^{1/2}\), expand in subsets with nonnegative coefficients and use the Schatten triangle inequality. The norm ratio is at most \(e^{-u b p_0}(1-r_0+r_0 e^u)^b\). Minimizing proves (10).

For \(s=0,\ d=3N-\lfloor l\rfloor\), the **entire** sparse span has the same \(-3N\log\beta+O(N)\) log fraction as a single retained set, by (10) and the common constant vector in (9). More generally, if \(s=o(\sqrt\beta)\), \(d\to\infty\) and \(p_0/r_0\) stays above \(1+\eta\) for some fixed \(\eta>0\), the exponent in (10) is at most \(-c_\eta d\). For example use a small fixed \(u>0\) with \(e^u-1<(1+\eta)u\) in the preceding bound. Taking \(q=\infty\) also bounds the squared projection of a unit top eigenvector, since \(C/\|C\|\) dominates its rank-one projector. This is a restriction on raw link expansions. A basis containing a common nonlocal vacuum factor need not satisfy this support condition. Compare the different reduced-vacuum question in R428c L6a (1).

### 7. A multiscale alternative using a common trial vector

For clarity we give a sufficient tensor test that allows a trial factor on the entire slice. It builds on the positive subtraction in R451 (1)–(2). Choose a unit vector \(v\) with \(\langle v,Tv\rangle>0\), for example a strictly positive trial. Take nested orthogonal projections
\[
 P_0\succeq P_1\succeq\cdots\succeq P_J=|v\rangle\langle v|,
 \qquad D_j=P_{j-1}-P_j.
\]
One choice is to integrate successively more variables against the conditional probabilities of \(|v|^2\) after dividing the input function by \(v\), then multiply back by \(v\), for \(v>0\) almost everywhere. These projections are orthogonal by the isometry to \(L^2(|v|^2)\). Use any integers \(1\le h_j\le m\) and positive lower bounds \(b_j\le\lambda^{h_j}\) with \(\lambda=\|T\|\), for instance \(b_j=\langle v,T^{h_j}v\rangle\). Put
\[
 E_h=T^h-\frac{(T^h v)\otimes(T^h v)}{\langle v,T^h v\rangle},
 \quad U=\sum_j\frac{\operatorname{Tr}(D_j E_{h_j})}{b_j}.
\]
For any \(a<1\) with \(\operatorname{Tr}((I-P_0)C)\le a Z_m\), one has
\[
                       K_m\le 2\log\frac{1+U}{1-a}.             \tag{11}
\]
In particular \(P_0=I\) needs no estimate of the omitted mass at period \(m\). The trace for each difference space charges all its retained multiplicities. For a unit vector \(w\) in that space its contribution before division by \(b_j\) is the determinant of the \(2\times2\) Gram matrix of \(v,w\) under \(T^{h_j}\) divided by \(\langle v,T^{h_j}v\rangle\). A rank-one transfer gives zero residual even when the trial is misaligned.

Indeed \(\langle w,E_h w\rangle/\lambda^h\) is the infimum over scalars \(z\) of \(\langle w+zv,(T/\lambda)^h(w+zv)\rangle\). Thus these positive operators decrease with \(h\) after normalization. Since \(E_m v=0\), trace decomposition and \(E_m\preceq C\) give \(\operatorname{Tr}E_m\le a Z_m+\lambda^m U\). The subtracted rank-one term has trace at most \(\lambda^m\). Hence \((1-a) Z_m\le(1+U)\lambda^m\), proving (11) by \(Z_{2m}\ge\lambda^{2m}\). This directs the calculation toward positive residuals at independently chosen time lengths on the **same** spatial box. No small value of \(U\) is supplied here. In fact, with \(P_0=I\) and \(H=\max_j h_j\), the same monotonicity gives
\[
       U\ge\operatorname{Tr} E_H/\lambda^H\ge Z_H/\lambda^H-1 .
\]
Thus shortening every time indiscriminately can make the test fail even if the true cost at \(m\) passes. For example take two eigenvalues \(1\) and \(10^{-2/m}\) and \(H\le m/2\). The true cost is at most \(2\log(1.01)<0.061\), while \(U\ge0.1\). The optimization over times is a choice of which tensor contractions to bound.

## Not done / not checked

**GAP:** Formula (1) bounds the cost after normalizing the surviving operator. Formula (7) rules out using its mass as a near-full retained trace. The missing estimate concerns the signed response of the full Wilson transfer in SEED71qvzg (22), or an effective bound on the errors of a dressed tensor basis. Neither an upper nor a lower physical seed value follows. No new numerical data were taken.

## Resume here

For a proposed tensor calculation, check the moment or diagonal cost of the actual slice basis before trusting its normalized compression. A trial that includes a common positive vacuum factor needs a residual estimate after cancellation of that factor. The raw obstruction (10) does not decide such a test.
