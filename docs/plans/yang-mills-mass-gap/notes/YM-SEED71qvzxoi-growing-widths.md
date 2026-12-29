# YM-SEED71qvzxoi. Wilson pressure with increasing expansion order

## Statement and dependencies

Take the ordinary four-dimensional periodic SU(2) Wilson measure and the notation of SEED71qvzxoh (OH), including probability Haar and the price \(1-\operatorname{Re}U_f\). Let \(T=\log t\) and take
\[
 b_{\max}=\lfloor t^{\alpha_{\max}}\rfloor,\qquad
 K_{\max}=12+\lceil2\alpha_{\max}\rceil,\qquad
 B_{\max}=\log(2b_{\max}),\qquad
 K_{\max}^{40}[\log(2+B_{\max})+K_{\max}]=o(T)
\]
with \(\alpha_{\max}\ge .61\). The order and the number of bands are chosen anew at each t.

**Conjectured**, conditional on the paper **Source-claims** below. The estimate OH (1) holds at this width with \(C\log(2b_{\max})\) in place of \(C_\alpha\log t\), with C absolute. For example one can take \(\alpha_{\max}=T^{1/50}\). In the box of spatial side \(2m,\ \log m\asymp t\), this gives
\[
 \frac{K(m;{\bf B})}{V_{\bf B}}
         \ \le\ \exp\{-(3-o(1))(\log\log m)^{51/50}\}.
\]
This is a density estimate. The absolute sum of excited weights still requires a separate estimate.

**Evidence.** Capital suffixes abbreviate the SEED71qvzx papers. This is a quantitative companion to OF, OG and OH. We assume the identities, structural bounds and local estimates in their proofs, including their listed inputs. We track their dependence on order, scales and the number of integrations below. The large exponents in the cost estimates permit overcounting. We use no numerical constants obtained from an observed lattice.

~~~sh
git ls-tree -r --name-only 35ddf9a72 docs/plans/yang-mills-mass-gap/notes | grep -E 'YM-SEED71qvzx(o[fgh]|n[bdefk]|m[aj])-'
~~~

We start at \(s=8\), before any integration. Section 3 controls the constants in the formal argument. Sections 2, 4 and 5 bound the starting, intermediate and final errors for the true marginal. Section 6 controls the information and pressure constants given ordinary coverage. Section 7 proves coverage and renewal together for an initial range. Section 8 increases the transverse cutoffs and proves the stated range. Equations (26)–(35) are local to this paper.

Use \(T=\log t,\ \lambda=t^{-1/2}\), set \(D_*=2\log b/T,\ K=10+\lceil D_*\rceil\), and take
\[
 d=b^{-1}=\lambda^{D_*},\quad
 1\le D_*\le C_0\log T,\qquad
 \Delta=1/10,\quad\tau=1/20,\quad N=1000K.                         \tag{26}
\]
Use T in the cutoffs and \(B=\log(2b)\) in harmonic estimates. Take equally spaced exponents from 8 to \(\theta=d/\lambda\), with gaps in \([\Delta/2,\Delta]\), by taking the ceiling of the exponent distance divided by \(\Delta\). Add the last gap from \(\theta\) to \(r=\theta\lambda^\tau\). There are \(O(K)\) bands \(I=[q,s)\) in maximum chord, with \(q/s\in[\lambda^\Delta,\lambda^{\Delta/2}]\). Use the ordinary co-closed product chart of OH §1, \(v=\lambda(\sum_I m_I+z)\), z below r, with
\[
       \|m_I\|_\infty<s T^{12},\qquad \lambda\|z\|_\infty<\epsilon d .
\]
When the distance in exponents from 8 to \(\theta\) is less than \(\Delta/2\), use a single interval there and require only \(q/s\ge\lambda^\Delta\). Thus \(\epsilon\) is a sufficiently small **absolute** constant. Work at fixed angle a with \(\max_i N_i|a_i|\le .55\pi\) and \(b\,{\rm dist}(a,\mathcal C)\le\kappa\), using the collinear cone \(\mathcal C\), and the same period range \(b\le N_i\le2b\), and retain the full log Jacobian. At s=8 all ordinary nonconstant modes are below s.

In this supplement give each angular argument **grade one** as in OG (2),(9) throughout the polynomial truncation. The grade of a vertex with j loops, h test marks, e joining ends, p free field slots and k angles is \(2j+h+e+p+k-2\). This is ordinary Taylor bookkeeping in \(\lambda\) at fixed \(a/\lambda\). The Gaussian term has zero angle and uses D. In a nonempty graded vertex the only field-quadratic zero grade is that free term. A bare vertex with just one field leg vanishes by translation on the mean-zero space, and a field-independent term is discarded from the differentiated series. This grading allows \(d=\lambda\) at the upper end of the possible d range. We still use the weaker of the two stopping margins below.

For a quantitative bookkeeping margin use
\[
                 \mathcal E=\exp(C K^{40}\log(2+B))=t^{o(1)} .       \tag{27}
\]
We track smaller component costs to avoid repeated use of the last exponent. Constants may depend on the fixed cap and \(C_0\). Such losses are absorbed only against a strict power. The leading ellipticity, soft bare perturbation and chart inverse constants have to remain absolute. No growing-order asymptotic series is summed. The explicit budget below also works locally if \(K^{40}\log(2+B)=o(T)\), for example \(D_*\le T^{1/50}\), subject to the same inputs. No such range of original-law coverage is assumed.

**Proposed conclusion.** Let \(\Psi_s\) be the actual scaled negative log after the bands at and above s, and \(C_s^{[N]}\) the ordinary formal polynomial through grade N of OG (2), evaluated at the same fixed physical tuple a. At each endpoint including 8 and r, uniformly in the remaining product cutoffs,
\[
 \|\Psi_s'-(C_s^{[N]})'\|_\infty\le\mathcal E\lambda d^3,\qquad
 \|\Psi_s''-(C_s^{[N]})''\|_{\rm op}\le\mathcal E\lambda^2d^2 .
                                                                    \tag{28}
\]
Here use scaled derivatives and the sharp projected coordinate convention of OG (3). Each I conditional Hessian and the final soft Hessian are comparable to the Laplacian on their spaces, with absolute constants. On the unselected chart at each fixed a, the probability of crossing any of the half-cutoffs is at most \(\exp(-c T^{24})\) for all sufficiently large t.

## 1. Uniform chart estimates

In the product chart use the true complement of MJ (3), writing \(P\) for the projection onto gradients plus constants, \(l=d_{\rm lat}\xi+c'\) for its input and
\[
 M=I+\Delta_0,\qquad
 \Delta_0=P\{C-I+V B_0+(C+V/2)B_{\rm ang}\},\qquad
 C=(V/2)\coth(V/2),\quad V=\operatorname{ad}v .
\]
Here \(B_0 l=(-\xi_x-\xi_{x+i}+c_i')/2\) and
\(B_{\rm ang}l=-(\operatorname{Ad}(e^{a_i})-I)\xi_{x+i}+(L_{a_i}-I)c_i'\).
These are the exact unrotated product columns including the constant part. At zero v the nonconstant complement deviation is bounded by \(1.1\pi/4<1\) by the coordinatewise minimum chord estimate of NK §3, and the constant block differs from identity by \(O(d)\). For the gradient pairing of \(P V B_0\), exchange the two gradient inputs as in R369 (7). The antisymmetric difference sums the divergence of v times a site commutator, hence vanishes on each band separately.
 For a field on I the frequencies of both gauge arguments cannot be below \(q/3\). On the larger frequency use the undifferenced gauge multiplier costing the reciprocal threshold. For a constant output this same high input is forced, and on a constant input \(B_0\) is bounded. On the soft portion use the inverse floor bound. Thus the deviation from the zero-field matrix is bounded by an absolute multiple of
\[
              \epsilon+\sum_{[q,s)} T^{12}\lambda s/q
                              +\|v\|_\infty^2+\|v\|_\infty b|a| .
\]
The sum is \(O(K T^{12}\lambda^{.9})=o(1)\). This estimate uses no logarithm on \(\epsilon\) since the bands are specified separately with their actual cutoffs. It gives an absolute inverse bound. The same skew pairing in R375 (3) summed by bands proves injectivity within each sign image, using R375 (4)–(6) unchanged. This is uniqueness on the indicated domain. In particular we did not project an arbitrary bounded field sharply and pay a logarithm on its soft maximum.

The fixed kernels \(K_i\) among \(P,B_0P\) and the gradient and constant extractors in \(B_{\rm ang}P\) have symbols bounded by \(C/\delta_p\), with a bounded constant block. The normalized inverse-square sum is bounded. The normalized inverse-fourth sum costs \(O(B)\). As in MJ §2 these imply row and column second norms \(O(1)\), and for a diagonal h,
\[
          \|K_i\operatorname{diag}(h)K_l\|_{\rm HS}
                                   \le C\sqrt B\,\|h\|_2 .
\]
For the latter use Parseval and Cauchy on the normalized convolution of the two inverse squares. Each first mark on M in a unit counting field has bounded Hilbert–Schmidt norm, a second mark on one coefficient gives bounded nuclear norm, and the one-site first trace has bounded nuclear price as well. In particular \(j'\) in maximum and \(j''\) in operator norm are bounded at actual chart points before projection. For a bounded number of further raw derivatives crude polynomial bounds suffice.

## 2. Deterministic starting estimate

We detail the extension of OB §1 to the present cutoffs. At every actual point, and also before any integration,
\[
 \|v\|_\infty\le C\lambda T^{12},\qquad
 \|v_\omega\|_\infty\le C(1+B)^{C}
                         (\lambda^{.9}\omega+d)
\]
on each actual clipped dyadic band, including the soft portion. The second estimate permits sharp projection logarithms. Put \(b_u=\lambda^{.9}+d/u\). In the rest of this section all single-step harmonic losses cost \(C(1+B)^C\).

Between two dyadic complement shells of larger radius u, including the constant shell at d, the row and column first norms of \(\Delta_0\) cost \(C(1+B)^C b_u\). For \(P V B_0 P\) only field frequencies \(O(u)\) contribute by conservation. First restrict that field accordingly. Its maximum is at most \(C(1+B)^C(\lambda^{.9}u+d)\) by summing dyadic pieces. In the gradient block transpose by the exact skew identity of §1 to place \(B_0\) on the larger radius. If one end is constant use the constant input bound or the inverse on the nonconstant input. The order-zero \(C-I\) costs \(C\|v\|_\infty^2\). Pure angles preserve frequency. Terms mixing angles and v have coefficient at most \(C d\|v\|_\infty\), enough even after an inverse d. These same first norm estimates hold for the individual homogeneous local coefficients with the following refinement. A factor with l fields and k angles costs \(C^{l+k+1}(1+B)^{C(l+k+1)}b_a^{l+k}\), with a any lower bound on all occurring shell radii. Use the field placement just proved at a linear singleton, the order-zero bound at pure nonlinear terms, and one \(d/a\) to pay any inverse in a mixed angular term. Analyticity of the finite local maps gives the exponential coefficient allowance before the harmonic losses. No condition-number bound for an infinite first-norm series is used.

For a unit field h the marked derivative is a finite sum of \(H'=P\operatorname{diag}(g)K_i\) with \(\|g\|_2\le C\). Resolve \(\Delta_0^k H'\Delta_0^l\) and either a row \(e_i^*K_j\Delta_0^{k+l}\) or a column \(\Delta_0^{k+l} P e_i\) by inserting dyadic projectors, including on both sides of the mark. If the smallest radius in a term is a, crossing there from a coordinate to second norm costs \(C a^2\) by the normalized projector diagonal. Explicitly propagate from that coordinate in first norm up to the smallest shell, repeat its projector, then use the second norm and the remaining operator bounds. On the marked tensor start at the diagonal, on whichever side contains the smallest shell. The uniform column or row bound times \(\|g\|_2\) gives the Hilbert–Schmidt bound, using just the operator estimate on the other side. The distinguished inverse costs at most \(C/a\).
 Thus for \(n=k+l\) the first two prices are at most
\[
   (C(1+B))^{C(n+1)}\sup_{d\le a\le 8}a\,b_a^n ,
\]
and the column has \(a^2\) instead. This includes the number of shell choices. At \(n=N\) they cost \(d,d^2\), respectively, times \(\exp(C K\log(2+B))\), by taking the two endpoints after expanding the positive bound.

Use the exact finite identity for \(M^{-1}\) through \(2N-1\) increments plus the remainder \(\Delta_0^{2N}M^{-1}\). In single-mark traces split N increments onto each side of the inverse at the mark. In the two-mark trace do so inside any gap with a remainder, leaving the other gap bounded in operator norm by \(\exp(C K\log(2+B))\). Only commute the matrix with its own increment. The preceding row and column bounds give \(d^3\) on a coordinate trace and \(d^2\) on a pair of unit fields by Hilbert–Schmidt. A double derivative on a single local coefficient costs the one-gap estimate because its diagonal has bounded first norm. The permitted cost is \(\exp(C K\log(2+B))\) throughout.

In the finite polynomials of increments and marks expand each local coefficient through total ordinary degree \(J=100(N+1)K\). The local Taylor tail is bounded by \((C\lambda T^{12})^{J+1}\). There are at most \(4N+2\) possible inverse-gradient factors in a trace, each costing a crude \(C/d\), and even a cost \(C W\) for its trace fits. Indeed \((4N+6)D_*< J/2\). Multiplying the retained local polynomials and remainders uses at most \(\exp(C K^4\log(2+B))\) in coefficient and counting losses. A coordinate mark or a unit field has already been differentiated here.

For any retained monomial with l unscaled fields and k angles in the h-mark trace, \(h=1,2\), its bound is
\[
 \exp(C K^5\log(2+B))
          \sup_{d\le a\le8} a^{4-h}(\lambda^{.9}+d/a)^{l+k}.
                                                                    \tag{29}
\]
Indeed the total degree in a product is \(O(K^3)\). Apply §1's larger-denominator rule only to **unmarked** linear field terms. A marked coefficient uses its local expansion with one inverse kernel charged to the mark itself. Each extra local factor v or angle is bounded by the indicated parentheses. Break the trace at the smallest shell by repeating the projector, whose maximum entry is \(O(a^4)\). A coordinate insertion now takes a prescribed entry of the remaining chain. For two unit tests on distinct marks bound the chain between them containing the smallest shell by its maximum, and the other by its row and column first norms. Apply Schur with the two test vectors. This proves (29), including the lower cost when the two marks are at one vertex. The purely local log determinant has its ordinary analytic bound.

No term through grade N is in any of the discarded remainders. In (29) if \(l+k+h>N\), the two endpoints give at most \(C^{l+k+4}d^{4-h}\). This follows from \(l+k\ge N-2\) and \(D_*\le K\) at the given t. After restoring \(\lambda^h\), the two bounds are exactly (28) at s=8 up to \(\exp(C K^5\log(2+B))\). The local action Taylor estimate is easier since it uses no inverse and the additional \(\lambda^{-2}\) is harmless at this order. This step is deterministic and does not assume that products of Fourier coefficients have a volume-independent absolute sum for an arbitrary field.

## 3. Symbol constants for OF (8) and the rooted proof

Use the field estimates of OF on terms with at least two field slots or their indicated ancestors. In this section q can denote a derivative count as in OF (8). We need at most \(2N+2\) external field and angle marks for the requested ordinary coefficients and their uses as individual polynomial vertices. Work uniformly through loop order \(N+2\). We bound the loss per coefficient with the dyadic localization of OF §9 by
\[
                   \exp(C K^{16}\log(2+B)).                        \tag{30}
\]

Use smooth Gevrey cutoffs of order two on fixed normalized patches for OF (2)–(9). For example \(x\mapsto \exp(-1/x)1_{x>0}\) has on a real positive interval derivative bound \(C^{l+1}(l!)^2\), by the Cauchy circle of radius \(x/2\) and maximization of \(x^{-l}e^{-c/x}\). Translates and a normalized integral of the product of two such cutoffs supply compact transitions. Products in four variables give floor bumps. Annular cutoffs may act on \(\rho^2/s^2\) on their transition regions. They obey the same estimate after restoring one reciprocal scale per derivative, by the analytic derivative estimates on a ball of a small fixed multiple of s. The floor replacements for a site or field inverse use a bounded number of such bumps on balls of radius \(c d\). At lattice labels within this patch the angular derivatives have the actual inverse bounds. No continuous pole is included.

Local exponential, logarithm and tangent maps in OF §1 have analytic radii bounded below near the joint origin. A fixed-radius geometric expansion of each finite-dimensional inverse gives \(C^{l+1}l!\) in normalized coordinates for derivatives of order l at scale u, with the value's homogeneous power of u retained. To see the radii for moving projections, perturb p and a by \(c u\). The normalized nonzero gradient, site matrix and field Hessian have bounded derivatives on these bumps before inversion, using the first- and second-order joint zeros. For the last inverse one may put the identity on the complementary plane **after** scaling the Hessian by \(u^{-2}\). In a complex continuation use transposed opposite-frequency matrices in place of adjoints. Uniform invertibility on the real centers of the patches gives the asserted analytic bound by a Neumann series on a smaller ball. Only the derivative estimates at those centers are used. For the determinant rows one can use the dyadic scale u as the constant distributed denominator instead of taking derivatives of the nonsmooth floored frequency. In particular, for the moving gradient \(B_t\) with opposite-frequency transpose \(\#\), use
\[
 \Pi=I-B_t(B_t^\# B_t)^{-1}B_t^\#,\qquad
 G=u^{-2}\Pi[\Pi (Q/u^2)\Pi+I-\Pi]^{-1}\Pi .
\]
Here Q is the free field Hessian and the inverse acts on its transverse restriction. These matrix formulas avoid phase choices in bases of moving subspaces. If local frames are used, project a basis from the center and normalize by the analytic inverse square root of its Gram matrix on a smaller patch. This gives the asserted symbol costs for the moving polarizations. In particular there is no extra \(\log b\) on a rotation itself, only a possible logarithmic count from summing over scales.

For the sharp terminal step use the angular dependence of the free covariance, even when differentiating only later at zero angle. Its scalar weight is
\[
 (1-\xi)\chi_{4s}(p)+\xi\,1_{\rho_\infty(p)\ge s}.
\]
This depends on the grid label, held fixed in each angular derivative. Put a free transverse projector on **each end** before differentiating. A derivative hitting an end costs \(C/s\) and demotes at most that one end as in OF (9). Inside the cycle the projected inverse at an active label costs \(C/s^2\), and its angular derivatives cost \(C^{l+1}l!s^{-2-l}\), up to support-multiple factors. Dotted derivatives have exactly the same bounds after differentiating the scalar weight in \(\xi\). Only the deterministic scalar cutoff uses the sharp multiplier, once per segment, of norm \(O((1+B)^4)\). No derivative acts on that multiplier. For a final s of unit order the same estimate follows by taking the smooth starting weight zero if \(4s\ge8\), grouping all active labels into the last step with bounded radius ratios. At 8 itself the active set is empty. For the second path in OF §1, differentiation of the analytic \(O_i=\operatorname{Ad}(e^{-t a_i/2})\) is included before evaluating at zero. When an \(O_i\) derivative appears in a projected slot it follows exactly the end-demotion rule. The linear term of the fixed-O two-leg value still uses the separate reflection argument of OF §6.

Here is an explicit way to bound symbolic expansion size without iteration of a crude maximum constant raised to a new power at each loop. Expand the bounds into sums of products and assign weights.

* A bulk coefficient or an angular pressure of order j has weight j. A difference in OF (10) of order j has weight \(j-1\), including the insertion generating a normalized velocity. Thus \(h_\nu\) has weight \(\nu\).
* Every differentiated product of children in OF (7) has total weight at most \(j-1\), or \(j-2\) when it is a response and at least one child is a response. At weight zero a response is the finite determinant calculation alone. The angular formula OF (12) has total weight at most j. In its product terms both factors have smaller positive weights. At the same weight j one can pass from a low field estimate to the angular test, or from a sharp value to its initial smooth bound, but only a bounded number of times before reducing the weight. The same applies to the finite center permutation and restoration. A stationary tree has sum of loop weights equal to the order requested. Bare vertices are counted separately.

Consequently a branch in this dependency expansion has depth \(O(K)\) and at most \(O(K)\) positive-weight nodes at any depth. Along a branch the total derivative order rises by at most a fixed constant per descent. The two new active legs, Taylor completion through total order four, and the angular divergence are the only increases. The number of ambient slots, derivatives and lengths of the inverse chains at any node are \(O(K)\). The stationary substitution has at most \(O(K)\) vertices at a requested grade, since each zero-loop interaction besides the bare quadratic consumes an angular power or increases field valence. The bare quadratic is incorporated into the inverse or used once at the root. Allow \(O(K^4)\) nodes altogether, including zero-weight terminals and local chains. A contraction may increase a support multiple by \(C K\) per descent since a label shifts by at most the sum of the external radii. Even allowing that increase at every level yields at most \(\exp(C K^2)\). When this affects derivative costs or the enlargement of an annular patch, each occurrence uses only \(O(K)\) powers of that factor.

For detail on the harmonic norms, apply rule 2 of OF §9 with six derivatives on individual four-dimensional annuli before the affine substitutions. The terminal rescaled Taylor estimates use no more than three fields and thus at most eight independent momentum coordinates, where twelve derivatives of the cutoff suffice. There is no passage to a rescaled Taylor patch with dimension increasing with K. For orders \(O(K)\) the derivatives of the inserted local factors and cutoff transitions above therefore cost at most \(\exp(C K^3)\) per factor after their radius denominators are removed, including support enlargement. Determinants in a free site trace expand by the ordinary log series about the fixed inverse. They do not use a coordinate determinant of increasing matrix size at each step. All matrix labels remaining after the normalized free momentum counts have fixed internal dimension. One branch at a node uses at most \(O(K^2)\) such elementary factors. A bound \(\exp(C K^6\log(2+B))\) at a node covers these factors and the number of choices. Indeed each of \(O(K^2)\) ordered positions can be assigned a label index, a contraction partner or child, a component and a dyadic scale in at most \(C(K+1)^C(1+B)^C\) ways, and derivative allocations and orderings cost at most a factorial in \(C K^2\). Integral radii in a scale opening add at most \(C B\) per node. The finite-difference extraction of a Hessian uses a fixed number of directions. The powers of d at those divisions have already been included in OF §6, not in this constant.

Expanding the recursive sums now multiplies such local factors over at most \(O(K^4)\) nodes. Even enumerating the shapes and orderings of these trees by functions on \(O(K^4)\) numbered vertices fits (30). In particular the denominator changes in a marked finite response of loop j should **not** be priced by an additional j-loop absolute expansion of the normalization. The log derivative construction and the response weight are essential.

## 4. The size of a genuine stop

Use OG §§1,3–4 with deterministic cutoffs on each \([q,s)\), beginning at 8. We give some details about randomness, projections and constants that become important as the number of stages grows.

Suppose (28) with a current loss \(E_s\) in place of \(\mathcal E\). In the following bootstrap take \(1\le E_s\le\mathcal E\). The polynomial itself satisfies
\[
 \|(C_s^{[N]})'-Q_a X\|_\infty\le E'\lambda s^3,\qquad
 \|(C_s^{[N]})''-Q_a\|\le E'\lambda s^2,\quad
 E'=\exp(C K^{18}\log(2+B)).
\]
This follows from OG (4)–(7), with the smaller constant (30) and at most \(O(K)\) field slots, each with \(O(B)\) dyadic choices. A bare term beyond quadratic has at least one extra power of the field, costing \(C(1+B)^C\lambda s\) in an unscaled link slot. Terms of order at least two in the angle on a quadratic are controlled at their actual size, and mixing a single low and high field at a bare translation-invariant quadratic is impossible. A positive-loop term uses OG (6). Restoring the current true errors does not change the displayed estimates after enlarging \(E'\) by an absolute factor. Indeed \(d\le\lambda s\) and \(E_s\lambda^\eta=o(1)\) for every fixed \(\eta>0\). In particular the cross Hessian at this split costs \(C E'\lambda s^2\) for both polynomial and actual scores.

At a fixed lower input the conditional curvature on the current band is bounded above and below by absolute multiples of D because \(E'\lambda s^2/q^2\le E'\lambda^{.8}=o(1)\). Under a temporary mean bound q, centered sub-Gaussian tails of proxy \(Cs^2\) at a coordinate give failure probability at most \(C W\exp(-c T^{24})\) already on crossing a fixed fraction of the band cutoff. Use a smooth coordinate product cutoff equal to one inside one half of the domain and zero outside three quarters.

The mean-gradient integration by parts, using the inverse on I of first norm \(C(1+B)^C q^{-2}\), improves the temporary estimate to
\[
             \|E m_I\|_\infty\le C(1+B)^C E'\lambda s^3/q^2
                                     \le C(1+B)^C E'\lambda^{.7}q.
\]
Continue from zero lower input by translation and then on the segment to every required input, as in OG §4. This proves the probability assertion at each step before using the polynomial recursion. All statements so far concern a fixed angle. There is no need to assume a linear-response estimate for a history of angles.

For the recursion OG (2),(8), the initial grade in a coordinate, Hessian or covariance is at most \(2N\). Before the first true insertion or crossing N, all polynomial vertices have positive grade and total grade at most N, apart from a constant quadratic Hessian requiring no recursion. Thus at a terminal stop their total grade is at most \(2N\), their number at most \(2N+1\), and the total number of field or angle slots is at most \(6N+4\), by adding back two slots per vertex in OG (2),(8). Variance differentiation at a leaf of the true error uses its Hessian only once. No interpolation is applied to that error. In the polynomial part, nested Ornstein–Uhlenbeck interpolations replace the current random field slot by an affine combination of its actual value and independent G Gaussians. The squared coefficients sum to one and **no lower-band argument is rescaled or sampled**. This holds by induction on interpolation depth. Each inserted fresh derivative supplies its scalar interpolation factor of size at most one, including the integrable factor at the inverse generator. We never take a supremum of random fields over the interpolation parameters. A Hölder bound for the separate entries suffices inside each parameter integral.

The maximum of a projected Gaussian dyadic piece of radius u has \(L^p\) size at most \(C u(\sqrt B+\sqrt p)\) by summing its inverse diagonal and the component tail bound. The actual field pieces have the deterministic cutoff estimates of OG §1, with the harmless clipped-shell multipliers. All required polynomial factors are therefore controlled by moments through order \(100(N+1)^2\), a loose upper bound covering two copies in a variance and a further Cauchy estimate on a boundary term. This does not require dimension-independent concentration of a full Euclidean norm. A covariance path with one true Hessian leaf uses its deterministic operator bound and the second norms on the two sides. A true gradient leaf uses its component maximum, including the first norm cost of a sharp projected coordinate.

All polynomial bounds needed at the integrations by parts are negligible compared to the cutoff tails. More explicitly, crude inverse powers \(d^{-C}\) per slot, \(W^{C}\) per raw index sum, the degree and vertex counts above, (30), and even \(O(K^4)\) such polynomial-cost factors fit \(\exp(C K^{24}(T+B))\). The derivative of one product cutoff uses only first derivatives on a single coordinate summed over the band, with cost \(C W/(sT^{12})\) before projection. If a crude bound on a true marginal derivative is used instead, differentiation of the log integral gives a conditional expectation or covariance of true chart derivatives bounded pointwise by the finite M inverse, the projected Wilson stencils and powers of W. No inverse of the absolute, potentially tiny normalization is used to estimate these expectations. The two sides of the product covariance identity with such a cutoff can be bounded separately. Under (26), or \(K\le C T^{1/50}\), the combined cost is \(\exp(o(T^{24}))\). Thus all the boundary errors entering the estimate are \(O(\exp(-c T^{24}))\), with room to change c. Gaussian arguments on which the original chart is not defined see polynomials only.

For each stop the constants from (30) are multiplied over at most \(2N+1\) positions. Ordering and derivative choices in the polynomial procedure are bounded by \((C N)^{C N^2}\) by indexing the positions and available slots. Dyadic restrictions and moments introduce at most \(\exp(C K^4\log(2+B))\) additional cost. In particular a uniform loss \(\exp(C K^{20}\log(2+B))\) suffices for the entire local step apart from \(E_s\). This includes the sharp projected-coordinate tags. If a G edge or a variance end has a co-closed projector, one can place a duplicate of the orthogonal projector against the incident polynomial slot before bounding the inverse. Thus that slot really is transverse even if the output it contracts against, such as a raw error, was estimated by an arbitrary vector. Intersections with rectangular bands incur at worst rule 3 of OF §9.

For clarity the two critical powers in OG (9)–(10) can be checked without replacing a series of costs by a maximal coefficient raised to a growing power. Let H be the number of output marks, \(H=1,2\). In a stop with no second prices and total grade \(n>N\), the net \(\lambda\) exponent in OG (10) beyond \(s^{4-H}\) is at least
\[
              (1-5\Delta)(n-1)/2-\Delta\ge N/4-.1.
\]
This covers \(\lambda^H d^{4-H}\) with a strict power margin. For a second-price stop choose one such vertex, preferring the true leaf. It contributes \(l_*=h_*\) in an ordinary term or \(l_*=e_*\) for a true leaf as in OG §4. The latter has one incident end for an unmarked gradient error or two if a variance derivative hits that leaf. In the latter case H must be two. After division by \(\lambda^H d^{4-H}\), the factor \((d/s)^{H-l_*}\) is at most \(\lambda^{H-l_*}\). The other vertices supply
\(\sum_{i\ne *}(2j_i+U_i)\ge v-1-H+h_*+e_*\)
as in OG §4. Even losing a fraction \(\Delta\) of those powers, this pays for the full \((s/q)^{4(v-1)}\) and leaves at least \((v-1)/2\) positive powers. This verifies the cost also for a single differentiated true insertion, with no rooted assertion about its derivative.

There is at most one \(E_s\) in a stopped product. For initial covariance replacement take the difference in two steps, using the actual score on one side and then the polynomial score on the other. The two standard deviations each cost at most \(C E'\lambda s^2/q\). The difference has standard deviation at most \(C E_s\lambda^2d^2/q\). Thus no squared recursive error factor is needed. Nor do the direct Hessian and gradient residuals in the true mean need differentiation. Jensen retains their bounds. For example, allowing sharp coordinate first norms on passage to the remaining low labels, the induction gives
\[
        1+E_q\le\exp(C K^{22}\log(2+B))(1+E_s).
\]
After \(O(K)\) stages, and with the starting estimate of §2, this is smaller than (27). This linear dependence is needed for a growing number of bands. No order-independent version of the fixed-box Laplace remainder was used. Only its identities of individual formal coefficients are required at the finite N chosen for each t.

## 5. Final soft range

Apply OG §5 with these losses. At \(r=\theta\lambda^{1/20}\) the positive-loop Hessian is bounded by \(\mathcal E\lambda^2 r^2=o(d^2)\). The bare terms beyond the second extra argument cost at most \(C\mathcal E d^3/r=o(d^2)\), since \(d/r=\lambda^{.95}\).

All additional fields and angles in this last estimate use their actual bound \(O(d)\). In particular the bare action itself is not priced by \(\lambda^{1-\Delta}\) at the soft endpoint. The terms with zero, one or two extra inputs are the finite list in OG §5. For the bridge with a test on each side, the smooth Bernstein bound at scale r uses no logarithm and the sharp inverse is used in second norm only. The placement with both tests on the same side gains \(d/r=\lambda^{.95}\) relative to the energy metric. Thus the small choice of \(\epsilon\) in the analytic soft Hessian bound is independent of K. Translation fixes the soft mean at zero, and the coordinate variance proxy is at most \(Cr^2\) from the Laplacian lower bound. The soft half-cutoff tail is at most \(C W\exp[-c(\theta/r)^2]\), below \(\exp(-c' T^{24})\). Integrate the uniform higher-band bounds successively and sum over the \(O(K)\) events. This proves the local assertions of (28), under the stated coefficient assumptions.

At the lower end of (26) the last current band still starts at \(s=\theta\), where \(d=\lambda s\). In the first-price stop \(n=A_0\) in OG (10) with this grading and the stronger bound \((1-5\Delta)n-\Delta\) is available. For the second-price estimate each positive vertex still obeys \(2j+h+e+p+k\ge3\). Thus the argument includes \(D_*=1\).

## 6. Information and pressure given placement

This section is conditional on the information tools of NF §§4–6, NK §§4–5, R388 and R398, and **on original-law placement** in the inner chart for all geometries in the renewal. It states the constants required for a separate placement argument. Assume failure probability at most \(b^{-20}\) for inner angular coverage, and either inner transverse coverage as well or remove the unselected transverse failure by §5. Here inner angular coverage means slack inside the angular cutoff and the near-collinear cap by an absolute multiple of d, after one of the sixteen signs. Preserve the unselected laws for all conditional comparisons.

Use the NF sequence of noisy observations of modes strictly beneath reciprocal length \(1/u\), with latest variance \(u^2\) in scaled coordinates. At \(1/s\le u\le1/q\) use \(\Psi_s\) before lifting the already integrated bands. There is no observation of those bands.
The latest precision gives curvature at least \(c/u^2\), since the bounded perturbation on the current space is \(O(\mathcal E\lambda s^2)=o(q^2)\). At \(1/r\le u\le b\) start with the soft comparison. At b before the first observation use the ordinary frequency floor.

The cost of lifting upper bands stays uniform. For one lift of a band with lower threshold q, at which \(u\ge1/q\), the upper conditional has log-Sobolev constant \(C/q^2\) in scaled coordinates. The mixed Hessian is at most \(C E'\lambda s^2\) in operator norm by §4 and vanishing of the mixed quadratic. Thus in the lower derivative of \((E_{\rm hi}g^2)^{1/2}\) the covariance term costs at most
\[
          \eta (E_{\rm hi}|\nabla_{\rm hi}g|^2)^{1/2},\qquad
                   \eta=C E'\lambda s^2/q^2 .
\]
Indeed the conditional score along one unit lower direction has variance proxy \(C(E'\lambda s^2/q)^2\) by the gradient bound and log-Sobolev inequality. Apply entropy duality to its pairing with \(g^2\), and only then take the supremum over lower directions. The other term costs \((E_{\rm hi}|\nabla_{\rm lo}g|^2)^{1/2}\). If the lower log-Sobolev constant is majorized by \(A\ge C u^2\), the entropy chain rule and \((a+\eta b)^2\le(1+\eta)a^2+\eta(1+\eta)b^2\) give a new majorant \((1+2\eta)A\), enlarging the initial C as necessary. Since \(\sum\eta=O(K E'\lambda^{.8})=o(1)\), the final constant is \(C'u^2\) with an absolute \(C'\), or \(C'u^2/t\) in v.

Use a single transverse selector for each sign combining all the cutoffs with the angular selector. Each transverse transition costs \(O(b^2)\) in the raw derivative by NK (4), since \(\lambda s\ge d\) on these bands. The \(O(K)\) sum is harmless by the half-cutoff tails. Each angular transition costs \(O(b/\sqrt W)\). The unselected image mass under each sign is at most one, using the injectivity in §1. Thus the additional squared energy is \(O(b^{-2})\). The Haar fallback charge \(C W(t+B)b^{-20}\) is negligible.

Bin each angular coordinate at side \(b^{-32}\). In the range \(b\ge t^{.09}\), the within-bin oscillation at fixed fields is at most \(C b^{-32} W(t+b)=o(1)\) by NK (4), and \(W b^{-64}=o(1/t)\). The entropy of all labels is \(O(B)\). Using the label J and energy convention in OH (5), NF then gives the unselected comparison bound for the original label J by the same record-density and prediction argument as NK, with constants independent of K,
\[
             I(J:U)\le C[B+(b/l)^4]+C_E(l^2/t)\bar E,
                                      \qquad 1\le l\le b .          \tag{31}
\]
The observation count is geometric even with repetitions. The divergence of each selected history is charged once. No upper bound on all-angle equilibrium probabilities was used.

In the ordinary renewal set \(\rho=3/4,\ J_0=\lceil 12B/|\log\rho|\rceil\), \(h_0=2\lceil3b/4\rceil\),
\[
    k_j=\lfloor(1-\rho^{1/32}) b\rho^{j/32}/8\rfloor,\qquad
                    h_{j+1}=h_j-2k_j .
\]
The smallest \(k_j\) is at least \(c b^{5/8}\). Apply (31) at \(l=k_j/\sqrt{1440\sinh(2) C_E}\), with \(C_E\ge1\). As in NK the recursion pays \(C[B+(b/k_j)^4]\) against a factor \(\rho\) on the next thermal quantity. The weighted fourth powers sum to a constant and the final face bound costs \(O(b^{-12}t b^4)\), negligible for \(b\ge t^{.6}\). For a smaller startup \(t^{.09}\le b<t^{.6}\), increase 12 to 20, with smallest \(k_j\gtrsim b^{3/8}\). The terminal bound then still tends to zero. The R398 secants give the same thermal and pressure conclusions with \(C B\) in place of the fixed-exponent logarithmic allowance. The renewal does not itself establish the placement required by (31).

## 7. A coverage ladder using only short enlargements

This section uses the ordinary periodic Wilson law on each individual box. It adds as inputs the deterministic interpolation in R351, the local comparison NB, the patching in ND, the reflected two-plane argument in NE and the pressure transfer MA (A5)–(A6). As in NX, a small potential is estimated afresh on the reference torus for each enlargement. We give the dependence on the number of enlargements, including the startup below \(\sqrt t\), as the fixed-width success statements in those papers do not have the needed quantifiers.

Take \(T=\log t\) and a common parameter \(A=T\) for now. In this section D denotes a reference **length**. Allow \(B_D=\log(2D)\) and \(B=\log(2b)\) to be as large as \(O(T\log T)\). A cost called polynomial here is at most \(C(1+A+B)^C\) with a fixed exponent unless otherwise specified. The enlarged A used later will also satisfy \(A+B=t^{o(1)}\). The deterministic losses in NB, ND and NE will be polynomial **additive tolerance multipliers**, kept separate from the leading coefficient on a potential. In a subscript \(\lesssim_*\) we allow such polynomial losses.

Start at exponents \(.1,.3,.45,.61\) and then reach any prescribed
\[
       .61\le\alpha_{\rm max}\le (\log T)/10,\qquad
                        b_{\rm max}=\lfloor t^{\alpha_{\rm max}}\rfloor
\]
by at most \(5\alpha_{\rm max}+4\) enlargements with successive exponent differences between .05 and .2. For example if the final exponent lies in \([.61,.65]\) jump there from .45. If it lies in \((.65,.70)\) use .60 as the penultimate step. Otherwise use .61 and divide the remaining interval into \(\lceil 5(\alpha_{\rm max}-.61)\rceil\) equal parts. Use integer floors at all widths. We prove placement on all tori with periods in \([b,2b]\) at each chosen width, and (31) and its pressure consequence at that width, before taking the next step.

**Initialization.** At \(b=\lfloor t^{.1}\rfloor\), with probability at least \(1-\exp(-c A^8)\), every elementary face has unit-quaternion chord at most \(\lambda A^4\). Indeed SEED71qvzxd §1 bounds \(E\exp(t|1-U_f|^2/4)\le 2^{3/2}\) by the normalized one-face change, followed here by a union over at most \(6W\) faces. The proof of the one-face bound needs no special aspect or parity. Rotate the changed face into an electric step and close against the ordinary positive transfer on the other steps. Every lifted rectangle of diameter R then has chord at most \(C R^2\lambda A^4\) by tiling and bi-invariance, also when endpoints identify. In the deterministic notation of R351 §1 we get \(\gamma\le C b\lambda A^4\), \(T_k\le C R_k\lambda A^4\) and \(\Gamma\le C b\lambda A^4\). In particular \(b\Gamma=o(1)\). R351 §§2–4 give a sign chart with
\[
 b\,{\rm dist}(a,\mathcal C)\le C(\sqrt{b\gamma}+b\Gamma),\quad
 \max_i N_i|a_i|\le .54\pi,\quad
 b\|v\|_\infty\le C b W^{1/5}[v]_5
               \le C b^{14/5}\lambda A^4=o(1).
\]
Use the cap \(\pi/2\) on initial signed handles. These bounds and \(|a|\le C/b\) give \(b^2\chi\le t^{-1/50}\), where \(\chi=\max_{i,j}|A_iA_j-A_jA_i|\) for \(A_i=e^{a_i}\). We retain the same preliminary tolerance \(t^{-1/50}\) at each completed placement.

At widths through \(t^{.45}\) use just the full mean-zero transverse ball \(\|v\|_\infty<\epsilon/b\), with the previous angle cutoffs. It lies in R351 (1) for \(\epsilon\) sufficiently small. By R351 (2) the scaled Hessian is comparable to the Laplacian since \(\lambda^2 b^2\ll1\). The fixed-angle mean in this unselected law vanishes by translation. Each scaled coordinate has bounded sub-Gaussian proxy and the transverse transition failure is at most \(C W\exp(-c/(\lambda b)^2)\), enough in §6. The same proof of (31) now uses only the full convex comparison at every resolution. The angular bin and fallback estimates there hold at all these startup widths. At subsequent widths use the local results of §§1–5. In particular no new transition estimate near the crossover at exponent .5 is assumed.

**Renewing the potential.** Suppose the original placement at D has failure at most p, including the indicated preliminary commutator bound. On the reference \((2D)^4\) consider a fixed sign, angle and the unselected chart law. At every coordinate test of \(v/\lambda\) or \(Y/\lambda\), where \(Y=d_1\Delta_{\rm lat}^{-1}v\) uses the positive ordinary Laplacian, the centered band contributions have total variance proxy at most
\[
       C (2D)^{-4}\sum_{\xi\ne0}\rho_\xi^{-4}
                                                   \le C B_D.       \tag{32}
\]
Here each band is centered at its conditional mean given all lower bands. Use successive conditional exponential moments from highest to lowest, using the inverse-Laplacian variance proxy on that band by tilted convexity, as in NX §2. The Fourier sums over the disjoint bands add. For v use the easier inverse-square sum. The means themselves have a deterministic bound, since at lower threshold q the row of \(d_1\Delta_{\rm lat}^{-1}\) on this band can be taken with first norm \(C/q\) by smooth cutoff beneath \(q/2\). Thus the sum of conditional means after the indicated linear maps is at most \(\mathcal E\lambda^{.7}\) for the scaled fields, enlarging the absolute constant in \(\mathcal E\). The last soft mean is zero. In the small startup chart this calculation is simply the one full-space estimate.

Since \(A^8/B_D\gg A^5+B_D\), the event \(\|Y\|_\infty+\|v\|_\infty\le\lambda A^4\) fails with probability at most \(\exp(-2A^5)\) after summing over coordinates for large t. Integrate this estimate against each unselected angular law with its actual chart mass, at most one. Sum over the sixteen signs and add p. Thus the same original representation can be required to have the preliminary commutator bound and this new potential bound, and \(v=d_1^*Y\) exactly. This argument never requires that bounds conditional on a sign, frame or angle selected from overlapping images hold after that selection.

**Uniformity of the reflected comparison.** Apply NE to improve \(D^2\chi\le t^{-1/50}\) to \(D^2\chi\lesssim_*\lambda\), with new total failure at most \(C(p+\exp(-2A^5))\). The following details extend NB and NE both to \(D<\sqrt t\) and to the moving exponent.

In NB §2 write \(X'\) for the current larger-box gradient maximum of the relative gauge k, and use the larger commutator cap \(\chi_*\) of the two witnesses. Start with \(X'\lesssim_*\lambda+D\chi_*\) by the link equation. The removal of the left factor on \(d_0k\) in NB (6) costs \(C(\lambda A^4+D\chi_*)X'\), and the separate mixed cost \(\lambda A^4 D\chi_*\) is at most \(C\lambda A^4/D\). Thus in NB (8)–(9) retain \((\lambda+D\chi_*+D^2\chi_*)X'\), bounded by \((\lambda+2D^2\chi_*)X'\), up to polynomial multipliers. No \(D\chi_*=O(\lambda)\) is needed. For comparison at a common interior origin p, NB (7)'s bounded-frequency test uses an absolute number of modes on rectangles of sides comparable to D. The constant depends on the interior fraction and \(D|\log A_i|\), bounded independently of the number of shrinks. In applying that test to the additive curl, test within the current larger box with a fixed fractional interior support and estimate the entire smaller box by the same argument. The ordered axes and the origin stay fixed.

In these uses of NB (4) one can divide the available fixed fractional buffer into j equal parts at cost \(C(1+j)^2\log(2D)\) per application. The cutoff on scale D has first and second differences at most \(C(1+j)/D\) and \(C(1+j)^2/D^2\). Those are the only cutoff derivatives in NB §1. Choose
\[
                    j=\lceil 300(2+\log D/T)\rceil .
\]
Then \(j\ll D\) and a polynomial times \(\lambda+2D^2\chi_*\) is at most \(t^{-1/100}\) for large t. The geometric sum of errors is bounded by twice the **one-step** additive error, and \(t^{-j/100}=o(\lambda/D)\) pays the starting bound even if that bound is replaced by 2. This proves the sharper gradient result and NB (10) as in its §4, allocating one extra shrink. In particular once \(X'\lesssim_*\lambda/D\), the angular residual comparison and its curl have costs \(\lesssim_*\lambda/D\) and \(\lesssim_*\lambda/D^2\), respectively. The coarse common origin, same peel order and subsequent fixed-frequency test are essential.

For the descent to the boundary in NE §2, at dyadic height H use NB (6) with the angular difference itself bounded by \(C D\chi_*\). The gradient recursion now has additive error \(\lesssim_*\lambda/H+D\chi_*\), contraction a polynomial times \(\lambda+D\chi_*\), and the same j suffices. At \(H<C j\) sum the direct link errors instead. The total oscillation bound is \(\lesssim_*\lambda+D^2\chi_*=o(1)\). Keep the angular displacement \(2c_1 c_2\) of NE (7) separate, with no polynomial on it. NE (8)–(9) then hold with \(a_D\lesssim_*\lambda/D^2\). Conditional iid on the two closed halves given **both** tangential planes is an identity of the original measure. Given the plane pins, if the common probabilities for the nonempty labels of NE (10) are \(p_l\), the conditional probability that both lengths are large is \((\sum p_l)^2\le J\sum p_l^2\) with J the fixed number of labels. The latter sum is the probability of a nonempty match, impossible on the original success event. A large global commutator forces **both** lengths to be large by NE (9). Thus the resulting failure is at most a fixed multiple of the previous one. This proves the asserted improvement of the commutator cap.

**Transfer and patching.** For a lifted closed D-cube, test existence of local frames with \(\|Y\|_\infty\le\lambda A^4,\ |A_i-1|\le C/D,\ \chi\lesssim_*\lambda/D^2\), and the interior exponential equation of ND (1) up to \(C\lambda A^4/D\). Tolerances can be fixed closed inequalities. The local witness set is compact, so the event is measurable. Remove the global signs by a site gauge inside the cube. On reflecting a direction, keep the exact cellular pullback of the potential and use
\[
          (e^{v_e}A_i)^{-1}=e^{-v_e}A_i^{-1}
                                      +O(\lambda A^4/D)
\]
with the shifted base. The bound applies independently to every reflected position. This gives the needed events on \((2D)^4\).

Since (31) and its pressure consequence have already been closed at D, MA (A5) holds with \(C_p B_D\) on \([2D,4D]^4\), with \(C_p\) independent of the step. If the failure bound on the comparison torus is u, take \(f=1+u^{-1/16}1_{\rm failure}\) in MA (A6). Its sixteenth moment is at most \(2^{16}\), so the argument there gives target failure at most \(e^{C B_D}u^{1/16}\). This includes shared tangential links. No assumption about the law given arbitrary exterior pins is made. For \(u=0\) pass to the limit from above. The target periods are all at least \(4D\) eventually. The \(n^4\) lifted cubes of ND with \(n=\lceil128 b/D\rceil\) cost at most \(e^{C B}\) including the last factor, by a union bound on that target.

Apply ND directly. Its parameters can be taken as
\[
     \eta\lesssim_*\lambda,\qquad
     \delta=\eta/D,\qquad
     \omega=n\delta,\qquad
     n^2\eta\lesssim_*t^{-.1}.
\]
Here use the true additive error \(C\lambda A^4/D\) and the true potential bound \(\lambda A^4\) in the peeled equations. In ND (3) use the same j nested shrinks as above. The contraction is at most a polynomial times \(\lambda\), and the additive tolerance at most a polynomial times \(\lambda/D\). The derivation uses the difference of the two exponentials and the product rule after the peel. No replacement of \(\lambda/D\) by a quadratic error in \(\lambda\) is allowed. ND §2 retains coefficient one and its denominators have product bounded by \(\exp(\operatorname{poly}(A+B)n^4\eta^2)=1+o(1)\). The multipliers in ND (10) cost \(C B\) by the same dyadic inversion. In ND (9)–(11) retain the leading potential norm explicitly. In (9) it is at most \(\lambda A^4\) by the nonnegative partition and isometric rotations. In the Brouwer ball use bound \(2\lambda A^4\) for that norm and use \(Z\lesssim_* n\lambda/D\) large enough to absorb the additive residual in (10). The nonlinear contribution to the potential has relative size \(O(bZ)\) and that to the other ball has relative size \(O(B(bZ+\lambda A^4))\), both \(o(1)\). Thus the same proof yields
\[
 \begin{split}
     &v=d_1^*T'+w,\qquad
       \|T'\|_\infty\le 2\lambda A^4,\qquad
                        \|w\|_\infty\lesssim_* n\lambda/D,\\
     &\max N_i|a_i|\le.54\pi,\qquad
          b\,{\rm dist}(a,\mathcal C)
             \lesssim_* n\sqrt\lambda+bZ\lesssim_*t^{-.05}.
 \end{split}                                                       \tag{33}
\]
In particular \(b^2\chi\le t^{-1/50}\) holds again. Through exponent .45 one has \(b\|v\|_\infty=o(1)\) directly. At the other target widths use ND (12), also allowing upper endpoints of order one by bounding the full array before sharp restriction. This gives for the band \([q,s)\)
\[
 \|P_{[q,s)}v\|_\infty\le C(1+B)^4(2\lambda A^4 s+Z)
                                           =o(\lambda s A^{12})
\]
because \(s\ge d/\lambda,\ b Z\lesssim_* t^{-.1}\) and \((1+B)^4=o(A^8)\). The estimate on the soft portion is \(C(1+B)^4(2\lambda A^4 r+Z)=o(d)\), since \(\lambda r/d=\lambda^{.05}\). This proves placement with the required slack. It is important here that NB and NE were used again at the **previous** completed width. Iterating an unrenewed tolerance on \(\chi\) would exhaust the margin in (33).

**Confidence and order.** Write \(p_i\) for a bound on the original failure after i enlargements, starting at zero. The preceding argument gives
\[
 p_0\le e^{-c A^8},\qquad
 p_{i+1}\le e^{C B_{\max}}(p_i+e^{-2A^5})^{1/16},\qquad
             B_{\max}=\log(2b_{\max}).
\]
The local estimate (32) recharges the potential, without multiplying its allowed size by a new polynomial at each step. If \(J\le 5\alpha_{\rm max}+4\) is the total number of enlargements and \(A^5/64^J\gg B_{\max}\), induction gives \(p_i\le\exp(-A^5/64^i)\) at every step. For \(A=T,\ \alpha_{\rm max}\le(\log T)/10\), the final exponent is at least \(cT^{5-\log(64)/2}\), which suffices. In particular \(p_i\le b_i^{-20}\) before the use of (31) at width \(b_i\), and then the pressure at that width is available for the transfer to \(b_{i+1}\). This is a finite induction at each t. It is uniform in individual geometry and does not take a union bound over all geometries.

## 8. Increasing the transverse cutoff to fund the transfer

A further conditional extension permits
\[
 .61\le\alpha_{\rm max},\qquad
 K_{\rm max}=12+\lceil2\alpha_{\rm max}\rceil,\qquad
 K_{\rm max}^{40}[\log(2+B_{\rm max})+K_{\rm max}]=o(T).
                                                                    \tag{34}
\]
For example \(\alpha_{\rm max}=T^{1/50}\) satisfies this condition. Use a single \(A=T\exp(10K_{\rm max})\) throughout the ladder. Replace \(T^{12}\) by \(A^{12}\) in all transverse cutoffs. The soft and angular caps stay unchanged. In the local proof §§1–5 retain the **actual** T in definitions of \(\lambda,D_*\) and all exponents, including the step ratios, and replace every log in the loss budgets by \(\log(2+B_{\rm max}+A)\). Here are checks on the uniformity of that substitution.

* The extra first-norm, Taylor and slot powers of A cost at most \(C\log(2+A)\) per fixed power. In §2 the bound \((C\lambda A^{12})^{J+1}\) still pays \(d^{-(4N+6)}\) and the crude trace price included there. In §3 the harmonic scale count remains \(O(B)\), the number of differentiated symbols and their orders depend only on K. The budgets up to \(\exp(C K_{\rm max}^{40}\log(2+B_{\rm max}+A))\) are \(t^{o(1)}\) by (34).
* In §4 the Gaussian moments through \(100(N+1)^2\) are unchanged. The actual half-cutoff tail is now bounded by \(CW\exp(-cA^{24})\) per band. The crude combined loss for a boundary error can be bounded by \(\exp(C K_{\rm max}^{24}(T+B_{\rm max}+\log(2+A)))\), negligible against that tail. The soft cost satisfies \((\theta/r)^2=\lambda^{-.1}\gg A^{24}+B_{\rm max}\). The initial small-box transverse tails through exponent .45 still cost \(\exp(-ct^{.1})\) up to the union over coordinates. Thus §6 still has a uniform lifting constant and a negligible squared selector error. Its angular entropy and pressure bounds remain \(O(B)\), as none of these estimates charges the leading information by any power of A.
* The local gauge comparison in §7 uses \(j=O(K_{\rm max})\) and \(\log(2D)\le B_{\rm max}\). Even with polynomial factors of A, each of the required contractions still costs at most \(t^{-1/100}\). The strict powers in (33) pay all these tolerances. Equation (32) has the same proxy. The transfer still has exponent \(1/16\), and now
\[
 \log(A^5/64^J)\ \ge\ 5\log T+50K_{\rm max}
                             -(5\alpha_{\rm max}+4)\log 64.
\]
This implies \(A^5/64^J\gg B_{\rm max}\) throughout (34).

With the stated inputs, at the final width \(b=b_{\rm max}\), for \(s_b=2\lceil3b/4\rceil\) the resulting bounds in the notation of NK (1) are
\[
 \begin{aligned}
 0\le z_{\bf B}(h)\le K(h;{\bf B})
       &\le C\log(2b)\,V_{\bf B}/b^3
                         &&(h,B_i\ge s_b),\\
 0\le g(\mathbf N)/W-p_\infty(t)
       &\le C\log(2b)/b^4 &&(N_i\ge s_b).
 \end{aligned}                                                      \tag{35}
\]
Here \({\bf B}\) is a spatial triple, \(V_{\bf B}\) its volume, \(g\) is the ordinary log integral, \(z_{\bf B}(h)=\log\operatorname{Tr}((T_{\bf B}/\|T_{\bf B}\|)^h)\) on the gauge-projected transfer and \(K(h;{\bf B})=2z_{\bf B}(h)-z_{\bf B}(2h)\), unrelated to the bookkeeping integer K. The higher period conclusions use the secant comparison after renewal. The paper inputs are still subject to audit, in particular the signed and rooted estimates in OF.

## 9. Consequences for the finite matrices

Let \(b=b_{\max}\), \(B=\log(2b)\), \(h=s_b\), and \(F=z_{\bf B}(h)\). Choose the spatial triple \({\bf B}=(2m,2m,2m)\) with \(\log m\asymp t\) and \(v_0=\lceil100tV_{\bf B}\rceil\). Since \(B=o(t)\), the sorted-tail argument in OH (6) gives a sufficient log rank
\[
 O\!\left(F+\frac{h v_0}{m}\right)
                            =O(B V_{\bf B}/b^3)
\]
for omitted absolute m-step weight at most \(2^{-v_0}\). For rational t take
\(b_{\rm alg}=\lceil t^2 b^4\rceil\). It is eventually in \((h,m)\). In SEED71qvzx (1)–(2), the extra two terms of log work apart from polynomial factors are bounded by
\[
 O(t^3 b^4m^2),\qquad
 O\!\left(\frac{F+v_0+\log m}{t^2 b^3}\right).
\]
They fit the same log rank bound since \(t^3 b^7=o(m)\). Thus the interval calculation at \(2^{-v_0}\) costs at most
\[
 {\rm poly}(m,\operatorname{bits}(t))
                \exp[O(BV_{\bf B}/b^3)] .
\]
One can use the largest even h below \(2b\) as well. For the \(51/50\) example it suffices to use an integer b with \(\log b=(1+o(1))T^{51/50}\). Choose a power of two by approximating \(T^{51/50}/\log 2\) to relative error tending to zero, then rounding the rational approximation. Range reduction, the log series and rational bisection of the root suffice at polynomial bit cost. No exact test at a transcendental rounding boundary is needed.

**GAP.** Even the range (34) has \(\log b=O(T^{1+1/40})\). Physical \(\log m\asymp t\) is exponentially larger in T. The volume factor in (35) prevents inferring a bounded absolute K from this estimate. No numerical contraction, thermal seed or continuum gap is asserted.
