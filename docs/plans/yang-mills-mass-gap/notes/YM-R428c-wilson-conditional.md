# YM-R428c D. A conditional-link bound on the full Wilson purity at period two

## Result

On the isotropic periodic SU(2) Wilson boxes \(B=(2,4,4,4)\) and
\(D_{\rm box}=(4,4,4,4)\), the proposed sufficient bounds give
\[
 \kappa=2\log Z(B)-\log Z(D_{\rm box})
 <\begin{cases}
 1/80 & 0\le\beta\le0.523,\\
 1/45 & 0\le\beta\le0.545.
 \end{cases}
\]
The bounds include every spin and all eight electric fluxes. Axis
permutation gives the same estimate in each short direction. The prior
sufficient endpoints from YM-R131 were 0.370 and 0.395. Both results
use period two in lattice units. Neither supplies the physical sequence
of seeds required by YM-R56.

The improvement comes from bounding the **second** excited moment,
keeping the two electric labels separate during the spatial average.
A link appearing on just one side of that pair can be integrated before
taking norms. Two such integrations are often possible. The calculation
does not approximate an interacting gap by an electric eigenvalue.

## Labels

**Reproduced** for the independent rational reductions defined below.
**Conjectured** for the paper argument under the program's review
convention. Review status appears at the end of the note.
**Inconclusive** for removal of the cutoff.

## Evidence

The preregistration is `8ecb4c60`, the signed-walk implementation
`f62c700e` and the independent Fourier implementation `7d841907`.
Both implementations were frozen before the first arithmetic run.

### 1. Normalization and the projection that removes just one state

Let \(L\) be 2 or 4 and \(E=3L^3\). Include each positive spatial bond
once. At \(L=2\) there are two distinct positive bonds on each nearest
neighbor pair. Work in probability Haar measure on \(SU(2)^E\), on the
subspace invariant under every vertex gauge transformation. Write
\(X(U)=\operatorname{ReTr}(U)/2\),
\(W=\exp(s\sum_P X(U_P))\), and \(d\mu=W\,dU/\int W\,dU\).
There are four incident spatial plaquettes at a link, each using that
link just once. The general argument allows different spatial and
temporal couplings \(s,t\ge0\). The registered calculation takes
\(s=t=\beta\).

Let \(D\) be the product of Wilson convolutions restricted to this
physical space, each normalized to have constant eigenvalue one.
Write \(k_e=2j_e\) for the twice-spin on bond e. The eigenvalue on a
label list k is
\[
 d_k=\prod_e a_{k_e}(t),\qquad a_i(b)=I_{i+1}(b)/I_1(b),
 \quad a_i(0)={\bf1}_{i=0}.
\]
The temporal one-bond kernel is \(\exp(tX)/\int\exp(tX)\).
The coefficient formula follows by integrating the character
\(\sin((k+1)\theta)/\sin\theta\) against
\((2/\pi)\sin^2\theta\,d\theta\) with this tilt and dividing
by \(k+1\). The difference \(I_k-I_{k+2}\) in the unnormalized
integral is \(2(k+1)I_{k+1}/t\), as in YM-R131.
The Fourier expansion and recurrence used there are
[NIST DLMF 10.35](https://dlmf.nist.gov/10.35)
and [10.29](https://dlmf.nist.gov/10.29).
Consider \(A=\sqrt D (W/\int W)\sqrt D\). The nonzero eigenvalues
agree with the Wilson transfer of YM-R129 after a common rescaling,
by exchanging \(X^*X\) and \(XX^*\) for
\(X=\sqrt{W/\int W}\sqrt D\). The common factor cancels in the
purity. Positivity, compactness and trace class follow from the
electric expansion and bounded W on this finite graph. In particular
\(\sum_i(i+1)^2 a_i(t)<\infty\) by the positive
[Bessel series](https://dlmf.nist.gov/10.25).

Use the empty electric vector \(e=1\) and \(Q=I-|e\rangle\langle e|\).
Order the eigenvalues of A from \(\lambda_0\) down. The empty diagonal
is one. The top Rayleigh quotient is at least one, and compressing
away one vector gives \(\lambda_{j+1}(A)\le\lambda_j(QAQ|_Q)\)
by min-max. Thus
\[
 S_p=\sum_{j>0}(\lambda_j/\lambda_0)^p,\quad
 S_2\le\|QAQ\|_{\rm HS}^2,\qquad
 \kappa=2\log(1+S_2)-\log(1+S_4)\le 2\|QAQ\|_{\rm HS}^2.       \tag{1}
\]
Here Q need not commute with W. In particular this step does not
replace \(QA^2Q\) by \((QAQ)^2\).

### 2. A separate positive majorant for every electric label

For a fixed label list k choose a Haar-orthonormal physical basis
\(\psi_{ki}\) in that label. Put
\(V_k(U)=(\sqrt{d_k}\,\overline{\psi_{ki}(U)})_i\).
Zero multiplicities simply give empty vectors. The k,l block of A is
\(\int V_k V_l^*\,d\mu\). We need a pointwise upper bound valid
**before** summing k. Inserting one gauge projector in the diagonal
Peter-Weyl kernel gives
\[
 \|V_k(U)\|^2=
 \prod_e (k_e+1)a_{k_e}(t)
 \int\prod_{e=(v,w)}
 \chi_{k_e}(U_e^{-1}g_v U_e g_w^{-1})\prod_v dg_v.             \tag{2}
\]
Here \(\chi_i\) always denotes spin \(i/2\). The factor \(k_e+1\)
comes from the orthogonality normalization of matrix elements.
The equality uses a projector on the entire fixed-label space.
A bound for the total diagonal alone would not justify deleting
individual terms.

We spell out the extension of YM-R131 (4)–(7) to the unitary
background in (2). Orient each edge once and realize its spin as
the symmetric subspace of \(k_e\) fundamental strands. Assign the
fundamental matrix \(g_v\) at one end and the conjugate matrix
\(\bar g_w\) at the other. The identity
\(\bar g=JgJ^{-1}\), with J the alternating two by two matrix,
converts the conjugate incidences to fundamental ones. In a real
orthonormal symmetric basis the twisted character is the
Hilbert-Schmidt pairing of \(\rho_k(g_w)\) with
\(\rho_k(U_e)^*\rho_k(g_v)\rho_k(U_e)\).
Thus a unitary basis change at the v end enters the row and column
contractions as complex conjugates. The same is true of the J
matrices at w. In the tensor power these are identical unitaries
on each strand of a given end. They commute with the symmetrizer
\(S_k=(k!)^{-1}\sum_\sigma P_\sigma\).

At a vertex of total degree \(2m_v=\sum_{e\ni v}k_e\) the Haar
integral of the tensor power is the sum over perfect matchings
\(\pi_v\) of
\(|\epsilon_{\pi_v}\rangle\langle\epsilon_{\pi_v}|/(m_v+1)!\),
where each pair uses the unnormalized alternating tensor.
Here is the coefficient proof from YM-R131 (4). For a complex
two by two matrix Y, quaternion coordinates and the even moments
on the three-sphere give
\[
 \int\exp(\operatorname{Tr}Yg)\,dg
 =\sum_{m\ge0}{\det(Y)^m\over m!(m+1)!}.
\]
Indeed the linear form on the unit four-vector has squared
coefficient sum \(4\det Y\) in the bilinear convention, and the
first coordinate has moments \((2m)!/[4^m m!(m+1)!]\), by the
elementary beta integral. Analytic continuation from real
coefficients gives the same polynomial identity over the complex
numbers in each degree. Substitute \(Y=\sum_j t_j x_j y_j^*\).
The two-column determinant expansion pairs the slots with factors
\(\det[x_i,x_j]\overline{\det[y_i,y_j]}\).
The coefficient of \(t_1\cdots t_{2m}\) counts every matching
\(m!\) times, which proves the identity on decomposable tensors.
Odd totals vanish. Hence the two contractions for a fixed matching
are conjugates when the symmetric projectors are kept intact.
Expanding them gives independent row and column permutation sums,
not an assumption of identical permutations. Explicitly, with
\(\sigma\) one independent uniform permutation per bond, the
integral in (2) is
\[
 {1\over\prod_v(m_v+1)!}\sum_\pi
 \Big|\mathbb E_\sigma A_{\pi,\sigma}\Big|^2.
\]
A mixed vertex uses the identity on fundamental incidences and
the J conversion on conjugate incidences. Each end of any one
bond receives a common change on all its strands.
If two strands of the *same* bond are paired at one end, their
transposition negates the alternating factor and leaves the
symmetric projection and the common unitary unchanged. This term
vanishes **before** expanding the permutation averages. Pairing
strands of two different parallel bonds at side two is allowed.

For every other matching apply
\(|\mathbb E_\sigma A_\sigma|^2\le\mathbb E_\sigma |A_\sigma|^2\)
to its scalar row contraction. For fixed permutations each closed
strand component gives the trace of a product of unitary two by two
matrices, possibly transposed or conjugated. Its modulus is at most
two. Relabel the strands at one end of each bond to absorb its
permutation. This bijects the surviving matchings. Denote their
set with identity wiring by \(\mathcal P(k)\) and the number of
components by \(c(\pi)\).

For each surviving matching \(k_e\le m_v\) at both ends. With
entries of sum \(2m\) between 0 and m, the product of the factorials
of the entries plus one is largest for two entries m and the
others zero, by moving units from smaller to larger entries.
Thus \(\prod_{e\ni v}(k_e+1)!\le ((m_v+1)!)^2\).
Multiplication over vertices and a square root give
\(\prod_v(m_v+1)!\ge\prod_e(k_e+1)!\).
By the Bessel ratio comparison in YM-R131,
\(a_i(b)\le a_1(b)^i\) and
\[
 a_1(b)\le h(b)=b(48+b^2)/(192+12b^2).
\]
For \(b>0\), \(R_i=I_{i+1}/I_i\) starts as \(b/(2i+2)\)
and satisfies \(R_i'=1-(2i+1)R_i/b-R_i^2\). For \(i>j\)
a first zero of \(R_i-R_j\) would have derivative
\(-2(i-j)R_i/b<0\), impossible starting from negative values.
Thus \(a_i=\prod_{j=1}^i R_j\le R_1^i\).
The recurrence \(R_i=b/(2i+2+bR_{i+1})\) gives
\(R_3\le b/8\), then \(R_2\ge b/(6+b^2/8)\) and finally
\(R_1\le h(b)\). Also \(R_1\) is the mean of X under its
one-link tilt and has derivative equal to its variance. With \(x=h(t)\) we obtain
\[
 \|V_k(U)\|^2\le M_k=
 {x^{\sum_e k_e}\over\prod_e k_e!}
 \sum_{\pi\in\mathcal P(k)}4^{c(\pi)}.                         \tag{3}
\]
In particular \(M_0=1\). This bound is coefficientwise. It is
unchanged by lattice automorphisms.

Let B be the adjacency of oriented bonds with immediate reversal
of the same bond prohibited. Pairing labeled edge occurrences into
closed components and then forgetting their starting points and
orientations gives the exponential formula of YM-R131 (7),
\[
 Z_*=\sum_k M_k
 =\exp\!\left(\sum_{n\ge1}{2x^n\over n}\operatorname{Tr} B^n\right)
 =\det(I-xB)^{-2}.                                             \tag{4}
\]
Here \(c(\pi)\) counts the row components after relabeling,
each paired with its conjugate column component in the Jensen
upper bound. A connected pairing of n labeled bond occurrences
has exactly \(2n\) rooted directed traversals. Conversely such
a traversal specifies the pairing and consecutive distinct bonds
enforce the same-end exclusion, also at the root. The four per
component arise from the squared trace bound. Distributing the
occurrence labels among the positions of each geometric bond
cancels the edge factorials even for periodic words. Dividing
by the factorial of the number of components forgets their
ordering and exponentiates the connected series.
Absolute convergence and termwise differentiation hold for \(5x<1\),
as B has row sum five. Write \(F=Z_*-1\), \(H=x Z_*'\).
These are the total nonempty mass and its first degree moment.

### 3. Conditional integration before the Hilbert-Schmidt sum

Put \(r=h(4s)\). Let \(S_k=\{e:k_e>0\}\) denote the occupied
support, with both even and odd positive labels included. Choose a
set I of q links in \(S_k\triangle S_l\) such that no two belong
to a common elementary spatial plaquette. Conditional on all links
outside I, the links in I are independent under \(\mu\). Each of
the four incident terms at a chosen link has the form
\(s\,X(U_e V)\) after cycling the trace and, if necessary, inverting
the product. The four terms together give a linear functional on
the unit quaternion \(U_e\) with norm \(b\le4s\). The conditional
law has density proportional to \(\exp(b X(U_e R^{-1}))\) for a
unit R, with arbitrary R when the functional vanishes. By the
one-link character calculation,
\[
 \mathbb E[\rho_i(U_e)\mid U_{I^c}]=a_i(b)\rho_i(R).
\]
The same identity holds for conjugated entries. Each spin network in
a fixed label is multilinear in the associated representation matrices,
even when i exceeds one. At a chosen link exactly **one** of the two
labels is nonzero. Conditional integration therefore replaces the
chosen matrices by the matrices at R times scalar factors. A single
configuration of these R's works for every multiplicity index. At
each link the scalar is at most r since \(a_i(b)\le a_1(b)\le r\).
Apply (3) at this new configuration, bound the norm of an outer
product by the product of the vector norms and use the triangle
inequality in the remaining average. This gives
\[
 \|A_{kl}\|_{\rm HS}^2\le M_k M_l\,r^{2q}.                      \tag{5}
\]
No assertion about pointwise smallness of W or statistical
independence of nearby plaquettes is used.

A center flip across a spatial seam fixes W and Haar measure and
multiplies each network by the parity of the total twice-spin
crossing that seam. Thus different three-bit fluxes have
\(A_{kl}=0\). An even vertex total ensures independence of seam
position within a direction.

### 4. A bound for complete invariant families

Let X and Y be lattice-automorphism-invariant sets of nonempty labels,
with masses \(F_X,F_Y\), degree sums \(H_X,H_Y\) from (4) and
individual flux masses \(F_{X,f},F_{Y,f}\). When either mass vanishes
take the answer zero. Otherwise sample independent k,l proportional
to their respective \(M_k,M_l\). Choose one uniform occupied bond
per label, independently given the labels. The two anchors are
independent and each is uniform on E bonds by edge transitivity.
This remains true for the entire low or high family, but need not
hold inside a single fixed flux sector.

Call a pair of anchors bad if either anchor is in the other support,
or the anchors are distinct and share a plaquette. The first two
probabilities are bounded by \(H_Y/(EF_Y)\) and \(H_X/(EF_X)\)
because support size is at most degree. A given bond shares a
plaquette with at most twelve others. Good anchor pairs allow two
integrations in (5). Bad pairs with distinct supports still allow one.
Equal supports imply a bad pair. The bound for each fixed label pair
holds for *every* realized anchor choice, so we can average it.

Use \(T=F_X F_Y\) or \(T=\sum_f F_{X,f}F_{Y,f}\).
For the latter, do the probability estimates **before** restriction
to equal flux, then use the same upper bounds for the restricted bad
mass and the restricted coincident-support mass. Put
\[
\begin{split}
 B_0&=\min\{T,(H_XF_Y+F_XH_Y+12F_XF_Y)/E\},\\
 J_0&=\min\{B_0,H_XF_Y/E,F_XH_Y/E\},\\
 U(X,Y)&=(T-B_0)r^4+(B_0-J_0)r^2+J_0 .                       \tag{6}
\end{split}
\]
Increasing the masses of bad pairs and equal supports increases
the answer, since their coefficients in the expanded expression
are \(r^2-r^4\) and \(1-r^2\). Thus U bounds the ordered sum
of squared block norms. For D0 take X=Y=all nonempty labels and
\(T=F^2\). The cost bound is \(2U\).

### 5. The finite low space and the infinite remainder

The shortest cycles C have length g=2 on side two and g=4 on
side four. Give their links spin \(1/2\) and all other links zero.
Each cycle has one state, the normalized fundamental character of
the holonomy around it. Indeed its vertices have two fundamental
incidences, and integration in any one link gives character norm one.
There is just one pairing around the cycle in (3), giving
\(M_C=4x^g\). The low family comprises all 12 bigons on side two,
or the 192 square and 48 straight winding cycles on side four.
Its complement within the nonempty labels is called high.
In (4) subtract only the **majorant coefficients** of the retained
labels, giving nonnegative power series for the remainder and for
its degree moment. This subtraction makes no assumption about
saturation of the norm inequality.

For each cycle write \(m(C)\) for the largest number of its links
that may be conditionally integrated together. Since
\(\chi_1^2=1+\chi_2\), averaging the spin-one term conditionally
gives the low diagonal bound
\[
 A_{CC}\le x^g(1+3u^{m(C)}),\qquad u=r\,4s/6 .                \tag{7}
\]
Indeed \(a_2(b)=a_1(b)I_3(b)/I_2(b)\le r\,4s/6\) at \(b\le4s\)
by the Bessel recurrence. For distinct cycles of the same flux,
use the smaller of the product of their diagonal bounds and (5)
with q maximal. There are only five types of ordered, same-flux
pairs on side four. The triple in the table gives \((m(C),m(C'),q)\).

| Pair | Count on side four |
|---|---:|
| (1,1,0) | 192 |
| (1,1,2) | 36,672 |
| (4,4,0) | 48 |
| (4,4,4) | 192 |
| (4,4,8) | 528 |

Call this low-low sum LL. In (6) for low-high we can further cap
\(J_0\) by \(4x^g F_{\rm high}\). A fixed high support can equal
at most one low support. For the high-high term use (6) directly.
The D1 upper bound on \(\kappa\) is
\[
 2\big[{\rm LL}+2U({\rm low},{\rm high})+
                U({\rm high},{\rm high})\big].                   \tag{8}
\]
Both U terms use equal-flux T. This controls mixing as well as the
discarded diagonal block. It does not identify an individual
discarded eigenvalue with a discarded electric label.

For the flux sums, assign a sign to each bond crossing any of the
seams selected by a three-bit mask w. In (4) this inserts
\((-1)^{w\cdot f}\) on the label in sector f. The signed
nonbacktracking determinant uses that sign on each transition
into its next bond in either orientation. The reversal matrix
with signs is still an involution with opposite eigenvalues on
each two-orientation pair. The determinant reduction in YM-R131
therefore replaces just the vertex adjacency by its signed version
\(A_w\), giving
\[
 \det(I-xB_w)=(1-x^2)^{E-L^3}\det(I-x A_w+5x^2 I).
\]
The eight-character inverse transform of the inverse squares,
minus the empty term in flux zero, gives \(F_f\).
The producer obtains the vertex characteristic polynomial from
signed return counts and Newton identities. A closed walk can be
translated without changing its seam parity, so a single origin
suffices. The independent reader instead pairs the radicals in
the twisted Fourier momenta \(2\cos((2\pi k+\pi w_i)/L)\).
At L=2 opposite signs on the parallel pair cancel its adjacency.

On \(0\le s=t\le 3/4\), \(5x<1\), \(0\le u,r\le1\). The rational h
is increasing by differentiation. All family masses and degree
sums are nondecreasing by their positive coefficients. The
minima defining \(B_0,J_0\) preserve monotonicity. Equation (6)
is increasing in T, \(B_0,J_0\) at fixed r, and in r for ordered
\(0\le J_0\le B_0\le T\). The low pair bounds are likewise
nondecreasing. Binary search of both sufficient tests is valid.
This does not assume that the true interacting gap or purity is
monotone in the coupling.

### 6. Rational decisions and reproduction

In the table, the first cost is rounded **up** and the next cost
**down**. The columns bound the proposed sufficient expression,
not the true cost from both sides. All endpoints were decided
by rational comparisons before rounding. The rank-one check uses
exactly \(\beta=0\). The expression is positive at every positive
coupling in the tested domain.

| Side | Bound | Threshold | Last pass | Upper at pass | Next point | Lower at next |
|---|---|---|---:|---:|---:|---:|
| 2 | D0 | 1/80 | 0.250 | 0.012427934781367 | 0.251 | 0.012697195454726 |
| 2 | D0 | 1/45 | 0.277 | 0.021831688612933 | 0.278 | 0.022279642247660 |
| 2 | D1 | 1/80 | 0.326 | 0.012481003637815 | 0.327 | 0.012764068823674 |
| 2 | D1 | 1/45 | 0.352 | 0.022077557814618 | 0.353 | 0.022555918548583 |
| 4 | D0 | 1/80 | 0.491 | 0.012269714952071 | 0.492 | 0.012572286053971 |
| 4 | D0 | 1/45 | 0.515 | 0.021990020338020 | 0.516 | 0.022530714427515 |
| 4 | D1 | 1/80 | 0.523 | 0.012382163456565 | 0.524 | 0.012709682892010 |
| 4 | D1 | 1/45 | 0.545 | 0.021956661723606 | 0.546 | 0.022535047871947 |

At \(\beta=0.500,L=4\), the three terms inside the brackets in
(8) are approximately 0.00116005, 0.00161901 and 0.00060448.
Omitting the mixed term would miss the largest contribution here.
All five preregistered predictions passed. Independently implemented
exact arithmetic gave identical downward roundings to 15 decimal
places for all 15 entries on all 30 fixtures, the same two flux
inventories and the same eight endpoint decisions. The programs
use different spectrum and cycle calculations. The endpoint tests
compare exact rationals separately in each implementation. The
unrounded rational files were not compared bit by bit across the
two implementations. A missing winding, changed multiplicity and
changed cost were rejected at the comparison step. The older
YM-R131 baseline was checked at 0.395 and 0.396.

Run with Python 3.10 or later, assertions enabled, from
`ledger/evidence/YM-R428c/wilson` with an existing output directory OUT.

```sh
python3 -B bounds.py "$OUT" > "$OUT/producer.log"
python3 -I -B independent.py > "$OUT/independent.txt"
python3 -I -B verify.py "$OUT" > "$OUT/verify.log"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

Set HASHFILE to the absolute path of the committed output checksums.
The raw rational numerators and denominators are hexadecimal integers.
The printed approximate values play no role in a decision.


A Claude Sonnet 5.5 source review of the termwise majorant found
no counterexample and requested more detail on the vertex integral,
permutation averages, edge normalization and Bessel ratios. These
steps are explicit above. A separate Codex Sol review of the
conditional-integration and counting steps, taking the majorant
and signed determinants as hypotheses, found no counterexample.
The zero-mass case and order of the flux restriction are spelled out
above. These reviews covered distinct arguments. Neither is an
end-to-end verification of the theorem. The independent numerical
reader was written by Claude Sonnet 5.5 without producer outputs.

## Not done / not checked

The analytic argument has no machine-checked proof. It assumes the
physical Wilson transfer normalization in YM-R129 and uses the
matching and nonbacktracking identities in YM-R131. No simulation
data were fitted to obtain these intervals. The adjacent failures
do not show that the true purity fails the seed test. Conversely the
N20b statistical exclusion at \(\beta=2.3898\) on \(6\times12^3\)
concerns a different size and coupling. The new comparison has no
reach there. The determinant majorant requires \(5x<1\) and can
grow very quickly with spatial volume. Period two at fixed lattice
size supplies neither a uniform physical length nor the required
ordered mesh and volume limits. No continuum gap follows.
