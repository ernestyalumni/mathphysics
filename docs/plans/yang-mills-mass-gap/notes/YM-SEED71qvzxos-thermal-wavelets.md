# YM-SEED71qvzxos. Local wavelet spaces for the physical Wilson thermal count

## Result

Use the ordinary periodic four-dimensional fundamental SU(2) Wilson transfer T with site Haar projection and half magnetic weights, on the spatial cube of side \(2m\), \(V=(2m)^3\), \(t=\beta\ge1\). Work at \(\log m\asymp t\longrightarrow\infty\). The time lengths m and 2m use exactly this same box and coupling. Write \(U=T/\|T\|\), \(S_h=\operatorname{Tr} U^h-1\) and \(K_m=2\log(1+S_m)-\log(1+S_{2m})\). All multiplicities count.

For each fixed \(A>0\) and sufficiently large m we get two choices.

* One orthogonal projection P of rank \(\le\exp(C_A V)\) gives **absolute** error \(\le e^{-AV}\) in the whole sorted list of h-th powers, summed over all indices, at both \(h=m,2m\). Compare U to \(PTP/\|PTP\|\), padding with zeros.
* A product of block projections gives relative trace losses at most \(m^{-A}\) and errors \(O(m^{-A})\) in \(\log(1+S_h)\) and \(K_m\). Each spatial block contains \(\asymp\log m\) vertices. Its retained dimension is at most \(m^{C_A}\). Section 6 gives a finite positive semidefinite matrix for this second test with the same logarithmic accuracy. It is specified by local tensors with **at most \(m^{o(1)}\) internal bond dimension per adjacent pair of blocks**, and \(m^{C_A}\) physical dimension per block. At rational t these tensors and a diagonal positive metric can be constructed with polynomial bit cost in m and the input length. Contracting the whole network or finding its powered spectrum is a separate cost.

The projections act on actual Haar coordinates after setting one forest to the identity. Neither the cells nor the signed wavelets have to respect residual rotations of the roots. The transfer still includes the exact Gauss average.

**Conjectured** paper proof under the program convention, conditional on **Source-claims** for the usual Wilson transfer and the homogeneous face comparison. SEED71qvzc §§2–3 and qvze §§1–2 already count low-energy cells. SEED71qvzf constructs a spectral cubature of exponential order in V. R428c L6d–e gives the repeated projection inequality and shared electric budgets. Here the new estimates are simultaneous thermal detail bounds and local orthogonal compression, including a direct finite tensor construction. No polynomial-time pressure asymptotic, sampler, vacuum ansatz, or measured gap is used.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 88713ab12 "$N" | grep -E 'R552ch-|SEED41e-|SEED71qvz(c-|e-|f-|x-)|R428c-wilson-(block-budget|thermal-cutoff)'
~~~

## 1. A thermal insertion on one coordinate

Use probability Haar on positive links and price \(c(x)=1-\operatorname{ReTr}x/2=|1-x|^2/2\) in unit quaternion coordinates. At any integer ring length \(h\ge3\) and any set of distinct plaquettes F use
\[
         \mathbb E\exp[(t/2)\textstyle\sum_{f\in F} c(U_f)]
                     \le 2^{3|F|/2}.                                \tag{1}
\]
This is SEED41e (3) on the current periods. Its proof uses only the normalized face comparison R552ch (1), monotonicity of the electric multipliers, and \(J(t/2)/J(t)\le2^{3/2}\) for \(J(t)=\int e^{-t c(x)}dx\). Alternatively, for a smaller absolute exponent group faces by orientation, apply the parallel version to each group and use Hölder.

Fix one spatial tree on each block. Integrate one gauge per nonroot vertex to set the tree links to 1. The remaining oriented links, called chords here and including links between blocks, have product Haar before weighting. This follows recursively on the trees, since the chord changes at fixed tree values are translations. Independent gauge invariance at both ends gives \(T=W T_c W^*\) with W the isometric pullback of functions of the chords and \(T_c\) the kernel evaluated at tree identities. Use \(T_c\) on the entire chord space below and suppress the subscript. Retain the independent temporal Haar variables in each copy of the kernel. Thus (1) still holds. The plaquette prices are unchanged by the change of variables.

At one time, on a chord x use nested partitions with level j cell diameter at most \(C2^{-j}/\sqrt t\), \(j\ge0\). Let \(P_j\) average within its cells in the reference measure. Call the two positive densities on the left and right of the cut at x, with other variables fixed, f and g. The four spatial prices enter with half weight in each density. One temporal face enters each in full. Write \(Y(x)=t\sum_{i=1}^6 c_i(x)\) for their full star. For arbitrary fixed \(a>0\),
\[
 \left|1-\frac{\int fP_jg}{\int fg}\right|
           \le C_a4^{-j}\frac{\int fg\, e^{aY}}{\int fg}.             \tag{2}
\]
In fact for x,y in one cell, each face product changes by chord at most \(|x-y|\). The change of either log density is at most \(C 2^{-j}(1+\sqrt{Y(x)})\). Use the within-cell covariance identity
\[
 \int f(I-P_j)g=\frac12\int dx\int_{C_j(x)}
              (f(x)-f(y))(g(x)-g(y))\,\frac{dy}{|C_j(x)|}.
\]
Bound both differences relative to their values at x by \(v e^v\) with \(v=C2^{-j}(1+\sqrt{Y(x)})\). This proves (2), including for atomic reference measures with the same diameter bound. No pointwise sign is assumed for this pairing.

## 2. Simultaneous insertions and the discarded operator

Take any set J of distinct spacetime chords, possibly adjacent. Insert \(I-P_{j_e}\) at each of them in the positive ring trace. Denote integration with these insertions, divided by the unmodified trace, by \(\mathcal R(J)\). Then
\[
                 |\mathcal R(J)|\le C_0^{|J|}4^{-\sum j_e}.          \tag{3}
\]
For one slice and pairwise disjoint stars this is (2), conditional product integration and (1). Here are details for all J.

For each selected link introduce separate incoming and outgoing arguments of its two kernels. Relative to original diagonal x and conditional same-cell y, the insertion integrates half the mixed difference with values at \((x,x),(x,y),(y,x),(y,y)\) and signs \(+,-,-,+\). This follows from the symmetry and the marginals of same-cell sampling. Tensor these differences, keeping the temporal Haar variables. For each copy interpolate by \(x+z\,2^{j_e}(y-x)\), \(0\le z\le2^{-j_e}\). Use the polynomial extension of the scalar part of a quaternion product, taking conjugation real-linearly before complexifying. The gradient in the direction \(2^{j_e}(y-x)\) of one original real face price obeys
\[
 t\, 2^{j_e}|(y-x)\cdot u|
 \le t\,2^{j_e}(|y-x||x-u|+|y-x|^2/2)
 \le C(1+\sqrt{t c_f})
\]
for the original unit staple u. Each multilinear term of degree at least two in the change costs \(O(1)\) after multiplication by t on \(|z|\le2\). Only a bounded number of copies touch each face. Thus on that polydisk the absolute integrand is bounded by its original positive value times
\[
                 C_a^{|J|}\exp(a t\sum_{f\text{ touched}} c_f).
\]
Spatial half faces at the two ends are charged together. Cauchy's formula on circles of radius one about each interpolation point gives the same bound for the full mixed derivative. Each variable is used just once. Integrating the mixed derivative gives the lengths \(4^{-j_e}\), then (1) proves (3). This argument perturbs original chords. Varying a pivot plaquette as a coordinate could move many other links.

On M chords in one spatial region take the joint orthogonal detail decomposition. Grade zero means \(P_0\), grade \(j+1\) means \(P_{j+1}-P_j\). Let \(Q_{>L}\) indicate total grade greater than L. With \(1<r<4\), the one-coordinate multiplier for grade capped at \(L+1\) is
\[
             B_e=I+(r-1)\sum_{j=0}^L r^j(I-P_{e,j}).
\]
Nested partitions are taken to generate the Borel sets up to null sets. Thus
\(Q_{>L}\preceq r^{-L-1}\prod_e B_e\). Write
\(\rho=r^{-L-1}(1+C_0(r-1)/(1-r/4))^M\). Then
\[
 \frac{\operatorname{Tr}(Q_{>L} T^h)}{\operatorname{Tr}T^h}
       \le\rho,\qquad
 \frac{\|T^{1/2}Q_{>L}T^{1/2}\|_{S_h}}{\|T\|_{S_h}}\le\rho .          \tag{4}
\]
Indeed compare positive operators, using eigenvalue order for the second inequality. Expand the majorant on one or all h slices and use (3) termwise. The all-slice bound before taking the root is \(\rho^h\). This step uses the original trace normalization and never asserts monotonicity of operator powers.

## 3. Paying for the parent cells

Take the images on the sphere of the eight faces of the four-dimensional cube under radial projection, ignoring boundary ties of Haar mass zero. Divide each chart into \(k_0^3\) cells, \(k_0=\lceil\sqrt t\rceil\), and refine each coordinate dyadically thereafter. Jacobians are bounded above and below, so every parent cell has mass comparable to \(t^{-3/2}\). Choose one representative per parent cell.

For a rectangular block with n vertices take open internal edges, plus the outgoing positive links not internal, owned by their tails. Retain parent tuples with
\(t\sum_{f\text{ internal}} c_f(\text{representatives})\le B n\).
One can use any test that includes these tuples and accepts only costs at most \((B+1)n\). A change of representatives to actual entries increases a price to at most twice the old one plus \(C/t\), in either direction. The projection \(Q_{\rm bad}\) indicating rejected parents is multiplication by an indicator. Insert it once or at all h times. By (1), the bounds in (4) hold with \(\rho\) replaced by \(\exp[(C-cB)n]\). The faces at different times are distinct. This projection commutes with every detail because details never cross parent cells.

Use the tree made from all direction-one bonds inside the box, direction-two bonds on the first face \(x_1=0\) and direction-three bonds along \(x_1=x_2=0\). Each direction-two or direction-three chord with \(x_1>0\) pivots on the square one step back in direction one. Each remaining internal direction-three chord pivots one step back in direction two on \(x_1=0\). Process the latter first, then increase \(x_1\). Each pivot uses one distinct new chord and only tree or earlier variables. The pivot values are therefore independent Haar under the reference product. In the union of accepted cells the total pivot price times t is \(O_B(n)\). With l internal chords, the Haar volume of its internal projection is bounded by \(e^{C_B n}J(t)^l\) by integrating the exponential of minus this total. Since \(J(t)\le Ct^{-3/2}\), dividing by minimum parent volume gives at most \(e^{C_B n}\) accepted internal labels. One can also enumerate these labels in triangular order using a partial pivot budget. Every live prefix obeys the same volume bound on the completed pivots. Final acceptance tests use all internal faces.

The outgoing cells add a factor \(\exp[O(n^{2/3}\log(2+t))]\) for bounded aspect. Within any parent tuple, total grade at most L has rank at most \(8^L\binom{M+L}{M}\), \(M\le3n\). Choose \(L=\lceil Bn\rceil,\ r=2\), and let \(P_{\rm block}\) retain both tests. For each prescribed \(a>0\), increasing B by a constant depending on a gives
\[
\begin{split}
 \log \operatorname{rank}P_{\rm block}
     &\le C_a n+C n^{2/3}\log(2+t),\\
 \operatorname{Tr}[(I-P_{\rm block})T^h]
     &\le e^{-an}\operatorname{Tr}T^h,\\
 \|T^{1/2}(I-P_{\rm block})T^{1/2}\|_{S_h}
     &\le e^{-an}\|T\|_{S_h}.                                      \tag{5}
\end{split}
\]
Rank here refers only to its local tensor factor. On all other factors use the identity. For the losses add the two positive majorants and use the norm triangle inequality. Taking integer \(h\to\infty\) at fixed box gives the operator norm bound as well. In particular (5) bounds the **full** discarded spectrum, even states unreachable by excursions from retained columns.

## 4. Absolute and local errors

Use either the entire cube with the wrap links counted as outgoing, or a partition into blocks of side lengths between \(s=\lceil(\log m)^{1/3}\rceil\) and \(2s\), merging remainders. Write \(P=\prod P_{\rm block}\), \(\epsilon=\sum e^{-an}\) over these blocks. By the commuting union bound (5) holds globally for losses with \(\epsilon\). For \(h\ge3\) take \(X=T^{1/2}P T^{1/2}\). Its nonzero eigenvalues equal those of PTP. If \(x_i\) denote them and \(t_i\) those of T, in decreasing order, then
\[
 0\le x_i\le t_i,\quad
 \sum_i(t_i^h-x_i^h)\le [1-(1-\epsilon)^h]\operatorname{Tr}T^h
                         \le h\epsilon\operatorname{Tr}T^h.         \tag{6}
\]
Indeed \(\operatorname{Tr}(X T^{h-1})\ge(1-\epsilon)\operatorname{Tr} T^h\) and apply trace Hölder. Take \(0<\epsilon<1\). The top ratio is at least \(1-\epsilon\), by (5) at infinity or the limit of (6). If \(h\epsilon\le1/4\), normalizing each spectrum by its own top gives
\[
 \sum_i|(t_i/t_1)^h-(x_i/x_1)^h|
                           \le 3 h\epsilon(1+S_h).                  \tag{7}
\]
The second normalization changes the sum by at most
\([1-(x_1/t_1)^h]\sum_i(x_i/x_1)^h\le h\epsilon(1-\epsilon)^{-h}(1+S_h)\).
Also the absolute error in the log of the normalized trace is at most \(-h\log(1-\epsilon)\), by (6) and the top ratio.

For local blocks \(n\ge\log m,\ \log(2+t)=o(s)\). Thus \(a>A+6\) pays both periods after a union over at most V blocks. For the single-block assertion it suffices that \(\operatorname{Tr}U\le e^{CV}\). To see this write \(\bar T=J(t)^{-3V}T\), starting here with unnormalized electric weights. The bound \(\|\bar T\|\ge e^{-CV}\) follows by testing the raw transfer before gauge projection on the normalized indicator that all links lie within \(t^{-1/2}\) of the identity. Every incident price is \(O(1/t)\) on the pair of such slices and each link volume cancels its electric normalization up to constants. The raw top is physical by averaging a nonnegative top eigenfunction under site gauges. For the projected trace on the diagonal integrate the temporal site gauges. Keep just a spanning tree of the unnormalized electric factors and bound all others by one. The leaves integrate out at cost \(J(t)\) each. Keep just the internal spatial pivot faces in the magnetic weight. They give \(J(t)^{2V-O(m^2)}\) by the full-box tree argument above. Therefore
\[
 \operatorname{Tr} \bar T\le J(t)^{-3V+V-1+2V-3(2m)^2+1}
                     \le e^{C(1+m^2)\log(2+t)} .
\]
This also bounds \(\operatorname{Tr}U^h\) by \(e^{CV}\) for every \(h\ge1\). Taking a sufficiently large in (7) with \(n=V\) proves the absolute assertion. This larger-budget construction can require very deep cells on an individual link.

## 5. A finite positive transfer using the same local estimates

For the local version replace each full electric and half magnetic factor by the polynomial
\[
           e^{-2w}\sum_{j=0}^{D}
                         \frac{[w(1+\operatorname{ReTr}u/2)]^j}{j!},
           \qquad w=t\ \text{or}\ t/2 .
\]
At \(D=C_A\lceil t+\log m\rceil\) the relative error per factor is at most \(m^{-A-20}\) by the exponential moment of a Poisson variable of mean at most \(2t\). Increase the accuracy exponent further when necessary. On the full ring lengths of interest the relative error is \(O(m^{-A-16})\). All electric factors are positive semidefinite kernels by the tensor powers of \(1+x\cdot y\). They commute with the site gauge projection. Using the same magnetic polynomial at both ends and performing the site integrations exactly gives a positive semidefinite kernel independently invariant at both ends. Common scalar factors may always be dropped in normalized ratios.

Truncate the wavelet tree at its maximum needed depth L per block. Refine the chart grids further to a common depth \(J_*\ge\max L\), \(J_*=O_A(\log m)\), at which all diameters are \(\le m^{-A-25}\). Use one nearby rational unit quaternion per finest cell, with positive rational mass approximating its Haar volume to relative \(m^{-A-20}\), up to a common scalar. For example, the chart density is a constant times \((1+|y|^2)^{-2}\) in cube coordinates y. The midpoint rule suffices with this refinement. Normalize the masses to sum to one. Use rational stereographic approximation in the interior of each cell, choosing a pole away from its midpoint. Relative to the chord Haar integrals, the pulled-back positive weights on these atoms change every ring trace at \(h=m,2m\) by a factor \(e^{O(m^{-A-14})}\), after restoring known common scalars. Indeed every log face weight is \(O(t)\)-Lipschitz in each link and there are \(O(m^4)\) factors and coordinates. This also bounds each normalized tilted exponential moment (1) by twice its previous upper bound. Apply the same comparison to the numerator with the exponential tilt and to the denominator. This avoids transferring discontinuous tests between measures.

Denote this positive, uncompressed discrete transfer by \(\widetilde T\). It is positive semidefinite on the weighted space by restriction of the polynomial kernel. In (2) the derivative of the log polynomial with respect to the trace coordinate is between zero and w. Thus (2) holds on the atoms. At one slice split the selected chords into at most 13 colors so that no spatial plaquette meets two of one color. Each chord has at most twelve neighbors in that conflict graph. For one color (3) follows directly by conditional integration and the tilted moment comparison, with a factor two for a nonempty selection. Thus the single-slice total grade test is valid by testing each color at \(L/13\) and adding the losses. This uses only the one-slice estimate, so no complex bound on the discrete polynomial or operator limit is required. Choose B sufficiently large up front. The parent cells are the same geometric cells as before. At finite precision test their center prices with a tolerance below the allowed slack. This proves (6) on the grid at both times with an arbitrarily small fixed inverse power error after compression by the atomic version of P.

For the normalized excited count one must also control the top eigenvalue. For this purpose the uncompressed grid comparison works at the kernel level. Lift each chord atom to its cell by a normalized indicator. The lifted kernel is the evaluated kernel times the two square roots of the mass-to-Haar-volume ratios. It vanishes on the orthogonal complement as an operator. Relative to the true chord kernel the pointwise ratio after restoring scalars is \(e^{O(m^{-A-15})}\), by the same bounds on one step. Hence the norm ratio lies within the same bounds by testing nonnegative vectors. For the compressed grid top, the lifted atomic subspace is exactly the continuous retained space multiplied by the square root of the product mass-to-volume ratio. Indeed on each accepted parent tuple the subspace is the sum of the ranges of the tensor cell averages over all multi-indices of total level at most L. This description is independent of orthogonalization weights. Multiplication differs from identity in sup norm by \(O(m^{-A-15})\). Orthogonal projections therefore differ in norm by at most a constant times this error, by testing distances in both directions. Use the same accepted parent list on both sides. Also the full operator difference is bounded in norm by \(O(m^{-A-15})\|T\|\) by the pointwise bound and absolute values of both test functions. Comparing both compressions and using the continuous top estimate proves the desired grid top bound. Thus signed entries of the compressed matrix require no relative entry accuracy.

## 6. Tensor sizes and the remaining physical test

Use rational, unnormalized within-cell Haar details orthogonal for the atomic masses, taking the constant at level zero. Gram–Schmidt without taking square roots on at most eight children suffices. In each block the retained basis is a list of products of these one-coordinate functions. Its Gram is positive diagonal. Thus the compressed matrix is specified by a rational numerator and a product diagonal metric. The spectrum is that of the symmetric matrix after dividing on both sides by the square root of the metric.

For fixed lower and upper block labels a matrix element is a sum over monomials of the face polynomials. A face of degree D in each argument uses at most \((D+1)^{C}\) choices because it has at most four quaternion arguments. Each link combines a bounded number of such labels with its prescribed pair of cell or detail indices at the ends as applicable. Chord variables can be summed separately over their fine atoms before contraction. Temporal Haar variables are integrated by the sphere moments, zero for any odd coordinate power and
\[
                 \int \prod_{i=1}^4 u_i^{2a_i}\,du
                     =\frac{\prod_i (1/2)_{a_i}}{(2)_{\sum_i a_i}}
\]
otherwise, by normalizing independent Gaussians. The parent and detail choices cost no extra summed labels once the block basis index is fixed. An interaction crossing a block face uses a bounded number of nearest-neighbor transmissions of its monomial index, including if it touches a corner. Each adjacent pair of blocks carries \(O(s^2)\) such indices. The combined dimension is at most
\[
                 \exp[C s^2\log(2+D)]=m^{o(1)} .
\]
At fixed physical labels and boundary indices, sweep each block by planes. Only \(O(s^2)\) bounded-range monomial indices are live at once. This gives the same subpolynomial factor for the internal contraction, apart from the polynomial preparation of one-variable sums. One may enumerate every retained pair, every boundary tuple and every block. Their numbers are polynomial in m. No step enumerates the Cartesian product of fine atoms over the block.

To see bit feasibility, there are polynomially many fine cells per coordinate and only polynomially many distinct labels and local input lists. Midpoint, node, weight and rational comparison precisions above have polynomial bit size. Child masses can be summed directly over the finest cells. Each short Gram–Schmidt calculation uses these masses, without a recursion of unbounded depth in the basis coefficients. Polynomial coefficients are obtained by repeated multiplication in a fixed number of variables with rational t. A common denominator for all primitive rational entries has polynomial bit length by taking their product of denominators. A block term uses only \(O(n)\) entries after local sums. For exact additions one may keep the common denominator raised to this multiplicity, or its local analog at partial contractions. Even the log of the total number of terms per output is polynomial. These statements concern the **construction** of the tensors. They do not give polynomial cost for global spectral analysis.

For the finite matrix denote its ordered generalized eigenvalues by \(\lambda_i'\). Put
\[
                  R'_m=\sum_{i\ge2}(\lambda'_i/\lambda'_1)^m .
\]
Sections 4–5 imply
\[
              1+S_m \ \le\  e^{O(m^{-A})}(1+R'_m)                  \tag{8}
\]
and the reverse comparison, together with the two-trace K estimate. The grid estimates can also be repeated with larger accuracy exponents. A bound \(\limsup R'_m\le .030\) on the required matched family would imply \(\limsup K_m\le2\log(1.030)<.061\). The small loss in (8) concerns states excluded by the local construction. The trace comparison accounts for all physical sectors and multiplicities in aggregate. The absolute bound on the retained excited count remains open. The continuum argument needs the original return, scale and attachment hypotheses as well.

## 7. Bounded observables on the same ring

There is also a direct comparison before grid discretization. For \(1\le l\le h\) integers and \(h\ge3\), (5) gives
\[
 \|T^l-(PTP)^l\|_{S_{h/l}}
      \le (2\sqrt\epsilon+(l-1)\epsilon)\|T\|_{S_h}^{\,l}.            \tag{9}
\]
Indeed \(\|(I-P)T^{1/2}\|_{S_{2h}}\le\sqrt{\epsilon}\|T\|_{S_h}^{1/2}\) by squaring the norm. In
\( (PTP)^l=P T^{1/2} X^{l-1}T^{1/2}P\)
pay the two endpoint projections by this bound. Telescope the \(l-1\) internal factors using \(\|X-T\|_{S_h}\le\epsilon\|T\|_{S_h}\) and \(\|X\|_{S_h}\le\|T\|_{S_h}\). Use Schatten Hölder throughout.

Thus a cyclic product of r contractions inserted at distinct times changes in normalized trace by at most \(2r\sqrt\epsilon+2h\epsilon\). Telescope over the positive time gaps summing to h, then pay the denominator change by (6), since the compressed normalized expectation has modulus at most one by Hölder. This includes the trace-norm distance of the normalized thermal density matrices for \(r=1\). The tests act on the common chord space, or use its fixed isometric embedding for both operators. The estimate does not address insertions with growing norm unless their norms are charged separately.
