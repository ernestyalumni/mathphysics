# YM-SEED71qvzxmft. Direct concentration of a spatial path average in the sharp Wilson chart

## Result

Use the sharp chart of SEED71qvzxma on the comparison torus with all periods \(2D\), with \(D\asymp t^\alpha\) an integer. Use the ordinary periodic fundamental SU(2) Wilson action with common coupling t, unit quaternions, probability Haar and elementary price \(1-\operatorname{Re}U_p\). Put
\[
 L=\log t,\qquad \lambda=t^{-1/2},\qquad \tau=\lambda\sqrt L,\qquad
 1/2<\alpha<1,\qquad \alpha-1/2<\gamma<\alpha/2,\qquad r=t^{-\gamma}.
\]
The powers are fixed. Let \(E_a\) refer to the **unselected** normalized chart at any fixed allowed angular tuple a. In its frame write \(U_{x,i}=e^{v_{x,i}}A_i\) where \(A_i=e^{a_i}\).

Use the dyadic paths specified in §3 below. Write \(H(X)\) for their quaternion average over offsets of width \(\lfloor c_0D\rfloor\) at one spatial layer X, for any straight displacement of length \(1\le p\le D\) along an axis, with \(0<c_0\le1/100\) fixed. Let Y be the next spatial layer and V the crossing temporal links, so that \((V\cdot Y)_{xy}=V_xY_{xy}V_y^{-1}\). At every allowed fixed angle, for every real component,
\[
 \begin{split}
 \log E_a\exp\{u(H(X)-E_aH(X))\}
             &\le C u^2\lambda^2 L^3\qquad(u\in\mathbb R),\\
 E_a H(Y)&=E_a H(X).
 \end{split}                                                        \tag{1}
\]
In particular for any fixed polynomial list and any fixed polynomial failure exponent, simultaneous conclusions with the corresponding constants are
\[
 \begin{split}
     |H(X)-H(V\cdot Y)|&\le C\lambda L^2,\qquad
           \min(|H(X)|,|H(Y)|)\ge3/4,\\
     |\widehat H(X)-\widehat H(V\cdot Y)|&\le C\lambda L^2 .
 \end{split}                                                        \tag{2}
\]
Here \(\widehat H\) denotes normalization to length one for \(|H|\ge1/2\), with the direct straight product elsewhere. The first line of (1) concerns one layer in the chart frame. Equation (2) is gauge invariant and also survives the wrapping signs of this chart. Section 4 specifies the separate hypotheses for transferring it to stationary boxes.

## Labels and dependencies

**Conjectured** pending independent review. **Source-claims** for SEED71qvzxma (3), (6)–(8), (12)–(15) and the two curvature estimates there, with their antecedents. The calculation proves a one-layer jump estimate using those sharp-chart estimates. The input chart has disjoint Fourier spaces. The low-to-high reference cancellation used by SEED71qvzxma depends on that choice. This proof needs no midpoint estimate or conditioning on angular bins.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 2e74022c0 "$N" | grep -E '/YM-(R(318-|369-|373-|374-|379-)|SEED71qvzxma-)'
~~~

### 1. Testing the low derivative of a conditional expectation

Write \(\Delta\) for the positive scalar Laplacian with symbol \(\rho^2=\sum_i |1-e^{\mathrm i p_i}|^2\) extended to link arrays. All norms of arrays are counting norms. The ordinary mean-zero co-closed space has low frequencies \(\max_i|1-e^{\mathrm i p_i}|<r\), with the rest high. Write
\[
  v=\lambda x,\quad x=z+y,\quad
  G=P_H\Delta^{-1}P_H,\quad A=G^{1/2},\quad y=m+A\chi ,
\]
where z is low, y is high, \(P_H\) is the orthogonal high projection and m is the conditional high mean. The unindexed A here is an operator. Put \(d=1/D,\ \theta=d/\lambda,\ \iota=\lambda+d/r\). Then \(\iota\ll_{\rm pow}\theta\), meaning that the ratio tends to zero by a power of t. The fixed high and low domains are the convex sets of SEED71qvzxma (3), with \(\|z\|_\infty<\epsilon_*\theta\) and \(\lambda\|y\|_\infty<d_*r\). Write \(V_a\) for the scaled negative log density in that formula. In this section E without subscript denotes the conditional expectation at fixed \(z,a\).


For a real observable \(\Psi(x)\) write
\[
       \mathcal B=\sup_x\|\nabla_x\Psi\|_{-1},\qquad
       \|p\|_{-1}=\|\Delta^{-1/2}p\|_2
\]
using ambient derivatives, with the constant modes omitted. We use twice differentiable tests with value and first two derivatives bounded by fixed powers of t on the chart. The same cutoff removal as in SEED71qvzxma §1 allows errors \(O(t^{-\infty})\) below, meaning smaller than any fixed inverse power. With \(h\) a real unit low test, \(d_h=\|\Delta^{1/2}h\|_2\) and \(T_h=S_0'''(0)[h,\cdot,\cdot]\) the cubic vertex of the unscaled action at zero, we claim
\[
 \left|\partial_h E\Psi-E\partial_h\Psi
       +\tfrac{\lambda}{2} E\operatorname{Tr}
                   (G T_h G \nabla_x^2\Psi)\right|
          \le C d_h\mathcal B+O(t^{-\infty}).                       \tag{3}
\]
In particular \(\partial_h E\Psi\) here is a derivative in z at fixed a. Differentiate on the original y domain, before introducing the centered \(\chi\). The difference of the first two terms is \(-\operatorname{Cov}(\Psi,\partial_h V_a)\).

To prove (3) use the conditional notation
\[
 F=A T_h A,\quad J=\chi^* F\chi,\quad U=\nabla_\chi V_a-\chi,\quad
 R=U\cdot F\chi,\qquad \lambda^{-1}\partial_h V_a=J/2+p\cdot\chi+B .
\]
Centering U as in SEED71qvzxma affects only the discarded order. That note bounds
\[
   \|p\|\le C\theta,\quad
   {\rm sd}(B)+{\rm sd}(R)+(E\|F U\|^2)^{1/2}
                         \le C L^C\iota .
\]
Here the first two standard deviations use its (15) and (12), respectively, and the last term uses the **tested** estimate (8) with \(M=F\). In particular the Euclidean norm of the full score need not be small. From the high curvature,
\[
     {\rm sd}(\Psi)\le C\mathcal B,\qquad
     \|\nabla_\chi\Psi\|\le\mathcal B,\qquad
                           {\rm sd}(p\cdot\chi)\le C\theta .
\]
Apply the divergence identity SEED71qvzxma (13) and integrate in \(\chi\) once more,
\[
 \begin{split}
 \operatorname{Cov}(J,\Psi)
     &=E[(F\chi)\cdot\nabla_\chi\Psi]-\operatorname{Cov}(R,\Psi)\\
     &=E\operatorname{Tr}(F\nabla_\chi^2\Psi)
           -E[(FU)\cdot\nabla_\chi\Psi]-\operatorname{Cov}(R,\Psi)
                                               +O(t^{-\infty}).
 \end{split}
\]
The trace is \(\operatorname{Tr}(G T_h G\nabla_x^2\Psi)\) since \(\nabla_\chi^2\Psi=A\nabla_x^2\Psi A\). All errors after multiplication by \(\lambda\) cost \(C\lambda(\theta+L^C\iota)\mathcal B+O(t^{-\infty})\), using \(d_h\ge c d\). This proves (3).

Define the deterministic quantity
\[
      \mathcal T=
      \sup_{x,h} d_h^{-1}
          \left|\operatorname{Tr}(G T_h G\nabla_x^2\Psi)\right| ,
\]
with the same range of h. Then
\[
 \log E_a e^{u(\Psi-E_a\Psi)}
       \le C u^2\big[\mathcal B+\lambda\mathcal T
                                      +O(t^{-\infty})\big]^2.      \tag{4}
\]
Indeed (3) and the direct derivative bound \(d_h\mathcal B\) give this Lipschitz cost for the conditional mean in the low metric. The conditional fluctuations use just \(\mathcal B\) in the high metric. In each space apply the convex-domain log-Sobolev and moment-generating argument of R374 (16) after its own linear metric change, using curvature \(c\Delta\) of the low marginal and \(c\Delta\) of each high conditional. First bound the high conditional moment of the centered difference uniformly in z, then the low moment of its conditional mean. This keeps a single original conditional law on each space. The negligible term in (4) is an upper bound on a derivative, so no restriction on u enters from the removed high boundary.


### 2. The trace against path Hessians

Let \(G_0\) denote the zero-mean transverse inverse on the whole slice. In space let \(|z|\) denote maximum circular coordinate distance from zero. The matrix counting kernels obey
\[
        |G_0(z)|\le C(1+|z|)^{-2},\qquad
         |\nabla G_0(z)|\le C(1+|z|)^{-3}.                         \tag{5}
\]
Here \(\nabla\) denotes any elementary difference. Indeed decompose the symbol \(\Pi(p)/\rho_p^2\), with \(\Pi\) the ordinary transverse projector, on smooth shells of radii s down to order \(D^{-1}\). The shell coefficients by six summations by parts as in R373 §2 are bounded by \(C s^2(1+s|z|)^{-6}\), and with a first difference by \(C s^3(1+s|z|)^{-6}\). The bounded number of lowest modes give \(O(D^{-2})\) and \(O(D^{-3})\). Summing on either side of \(1/(1+|z|)\) proves (5).

The sharp cutoff is retained exactly. Write c for the scalar counting kernel of the complement of \(\max_i|1-e^{\mathrm i p_i}|<r\), so \(G=c*G_0\). Its first norm is \(O(L^4)\), since the omitted frequencies form a product of four intervals around zero with one-dimensional kernel \(O((1+|z_i|)^{-1})\). Put \(k(z)=(1+|z|)^{-1}\) and \(\check c(z)=c(-z)\). For component indices i,j based at \(x_i,x_j\),
\[
        |(G T_h G)_{ij}|
        \le C d_h\, (|c|*|\check c|*k)(x_i-x_j).                   \tag{6}
\]
Indeed the cubic has one difference in each monomial. By the product rule and summation by parts, put this difference on either of the two Green kernels, leaving h undifferentiated, as in R373 (10). Its entries have absolute value at most \(C d_h\) by the bounded diagonal of the scalar inverse. In fact \(C r d_h\) suffices by the low inverse diagonal. For \(G_0\) use (5) and
\[
 \sum_z (1+|z|)^{-2}(1+|z-u|)^{-3}\le C k(u).
\]
The balls of radius \(|u|/2\) at the two endpoints separately cost \(O(k(u))\), and dyadic annuli from that radius give the same bound on the rest. Finite translations from local incidence change only the constant. The two scalar convolutions now prove (6).

Consider any distribution of paths \(\pi\) of at most \(CD\) steps, each a concatenation of at most \(CL\) straight runs of lengths at most \(2D\). Allow repeated and reversed edges, counting occurrences. For
\(\Psi\) a real component of the average ordered transport, \(\nabla_x^2\Psi\) has entries bounded by \(C\lambda^2\) times the expected ordered-pair occurrence count of the two links. A coincident pair includes second differentiation at the same occurrence. Indeed the exponential and inversion have the required uniformly bounded derivatives on this range and all undifferentiated factors have norm one.

For any displacement u and one path,
\[
               \sum_{i,j\in\pi} k(x_i-x_j-u)\le C D L^2 .
\]
Fix i, and bound the sum on each run of j by the sum of the one-dimensional inverse distance in its running direction. This costs \(O(L)\) even if the entire run crosses the periodic cut. Sum the runs and then the i indices. Convolution with the two absolute kernels of (6), including orientation and color multiplicities, therefore gives
\[
        \mathcal T\le C\lambda^2 D L^{10}=o(1) .                   \tag{7}
\]
The strict power margin uses only \(D/t\to0\) by a power. The estimate is deterministic on the chart, including its high-frequency boundary. It uses the two links on a **common path** before averaging the Hessian. No independence of increments along that path is assumed.


### 3. Edge loads, linear tests and the jump

For an array supported on a single j-dimensional coordinate plane in four dimensions, \(j=1,2,3\), its inverse norm is bounded by the counting second norm times
\[
                  C,\qquad C\sqrt L,\qquad C\sqrt D ,
                                                                    \tag{8}
\]
respectively. This follows by Parseval in the j varying directions and bounding the normalized inverse-square sum over the remaining \(4-j\) frequencies with constant removed. At transverse zero and nonzero longitudinal frequency the single term costs \(O(D^{2-(4-j)})\) in that sum. The bounds hold for arbitrary coefficients, including any pointwise dominations by fixed positive edge loads. For a translated smooth shell or low-pass row with first norm \(O(1)\) and second norm \(O(s^2)\), \(s\ge D^{-1}\), the inverse norm is at most \(Cs\) by splitting at frequency s, as in R380 (11).

As a direct consequence of (4), for any deterministic array p at fixed a,
\[
       \log E_a e^{u\langle p,v\rangle}
                             \le C u^2\lambda^2\|\Pi p\|_{-1}^2.   \tag{9}
\]
Here the second derivative vanishes. The mean of v vanishes by translation invariance of the full fixed-angle density and absence of constant modes. Replace p by its projection \(\Pi p\) on the ordinary slice, which leaves the observable unchanged. To absorb the negligible errors normalize its inverse norm to one. Its second norm is then bounded by the top frequency. This gives (9) by homogeneity, including zero inverse norm. In particular for a polynomial list of linear rows the simultaneous scale is \(C\tau\|\Pi p\|_{-1}\) with the prescribed polynomial success. This removes the additive bias in SEED71qvzxma appendix (A1) for the joint fixed-angle chart law. It makes no corresponding assertion for a high law pinned at arbitrary z.

For later use, every straight run of length \(1\le n\le 2D\) in the chart frame satisfies
\[
       \left|\prod_{j=0}^{n-1}(e^{v_{x+ji,i}} A_i)
                           -A_i^n\right|\le C\tau\sqrt n             \tag{10}
\]
with the same simultaneous probability. Move the constant factors to the right. The sums of the resulting exponents \(\operatorname{Ad}(A_i^j)v_{x+ji,i}\) on all subintervals have the bound by (8)–(9). To pass to the product, bisect by number of steps. For deviation from identity the two child deviations add with one extra ordered product of deviations. Assuming the doubled linear bound for shorter products, this extra term costs \(C\tau^2\) times interval length. The error from singleton exponential remainders has the same total cost without the number of depths. The resulting \(C\tau^2 n\log(2n)\) is \(o(\tau\sqrt n)\) uniformly by \(\tau\sqrt D L=o(1)\), closing the induction. Inverting a run preserves the chord estimate.

The following distribution gives (1). Use the two spare spatial axes for offsets \((u_1,u_2)\) uniform in \(\{1,\ldots,M\}^2\) with \(M=\lfloor c_0 D\rfloor\). Connect the start to the offset by visiting
\[
              (\lfloor u_1/2^j\rfloor,\lfloor u_2/2^j\rfloor)
\]
in decreasing j, starting where both are zero. Between consecutive points move first along the first spare direction and then the second. Next run p steps along the longitudinal direction. Return by the translated reverse connector. Its distribution is fixed independent of the field. The paths obey the hypotheses of (7).

For each link e let \(w_e\) be its expected number of traversals. The absolute first derivative in scaled x at e is at most \(C\lambda w_e\) on every configuration. We give the counts for one connector. At dyadic step \(j+1\) to j put \(a_j=M/2^j\ge1\), dropping the higher empty steps. At most \(C a_j\) edges are traversed. For a specified edge in the first direction the other rounded coordinate at level \(j+1\) is fixed, costing probability at most \(2^{j+1}/M\). In the second direction the first coordinate at level j is fixed, costing at most \(2^j/M\). Thus the step load has maximum \(C/a_j\), first norm \(C a_j\) or smaller and second norm at most C. Its support lies on a two-dimensional plane. The reversed connector has the same bounds on the other plane. For the longitudinal piece, each of \(p M^2\) links in one spatial slice has load \(1/M^2\), so its second norm is \(\sqrt p/M\le C_{c_0}/\sqrt D\). Apply (8) to these pieces separately, including the bounded component multiplicities. This gives
\[
                  \mathcal B\le C_{c_0}\lambda L^{3/2}.
\]
Together with (7), this proves (1) from (4) for H on a single layer. The equality of means between layers follows from translation invariance of the fixed-angle chart before sign selection.

For the jump apply (1) on both layers, using \(\sqrt L\) times the fluctuation scale to pay a fixed polynomial list. Since H transforms by its two endpoints, the difference of \(H(Y)\) from \(H(V\cdot Y)\) costs only the two endpoint distances of V from one. They are at most \(C(\tau+D^{-1})\le C'\tau\) by (10) and the angular cap \(2D |a_i|\le .55\pi\). This proves the first bound of (2).

Each connector has \(O(L)\) runs with total sum of square roots of their lengths at most \(C\sqrt D\), by the dyadic lengths. Hence all paths differ from their respective constant-angle products by \(O(\tau\sqrt D)=o(1)\) by (10). There are polynomially many runs in the entire list. A constant-angle connector product Q has \(|Q-1|\le2M(.55\pi)/(2D)\), so \(Q A_i^p Q^{-1}\) differs from \(A_i^p\) by at most \(1.1\pi c_0\). This proves the lower bounds on both averages, and normalization is Lipschitz there. The same argument applies to all reflected placements by reversing run orientations and using the corresponding inverse constant factors.


### 4. Conditional passage to the original torus

Suppose the sharp charts used here cover the **original** periodic law on \((2D)^4\) up to the prescribed polynomial failure, including the sixteen signs. This hypothesis is separate from the chart bounds of SEED71qvzxma. Then (2) holds under this original law, with failure at most the uncovered probability plus sixteen times the uniform fixed-angle failure bound. Indeed on each chart the event depends only on its representative. It is invariant under simultaneous endpoint gauge changes. The detours, the two layers and both endpoint temporal links are all contained in a closed lifted D-cube. The wrapping signs restrict to a central site change there, because each elementary plaquette of these signs is one and the cube does not identify distinct vertices. Thus (2) is unchanged. Integrate its failure under each **unnormalized** angle weight, each of total mass at most one by injectivity. This reasoning transfers the invariant jump. The component concentration (1) is used only in the chart frame.

For clarity, assume in addition the pressure comparison at length D
\[
          0\le g(N)-p_\infty |N|\le C |N| L/D^4
                       \qquad(N_i\ge 2D),                           \tag{11}
\]
where g is the ordinary log integral and \(|N|\) the four-volume. Then (2) also holds on larger stationary boxes \(N_i\ge4D\) at deterministic placements, provided the preceding comparison-box failures are taken at appropriately larger fixed powers. Here the periods and the number of requested placements grow at most polynomially.

Use the tiling in the SEED71qvzxma appendix (A6) with the indicator as the weight. For a single event of failure supported on the closed D-cube, let \(\eta\) bound its probability on \((2D)^4\) at every reflected placement. R374 (7)–(11) first doubles the indicator in each axis on the original torus through \(n_i\) occupied D-slots, with \(n_i\) the largest power of two at most \(N_i/(2D)\). Complete the gaps to an even number \(m_i\le4n_i\) of slots of lengths in \([D,2D]\). Write \(n_*=\prod_i n_i,\ m_*=\prod_i m_i\). Schatten Hölder on all axes gives the log bound on \(n_*\) times the log probability by the arithmetic mean over the \(m_*\) selected repeated tiles of their log integrals, minus \(g(N)\). The \(n_*\) occupied choices have alternating reflected weights on periods \(m_iD\). Shrink each to two slots per axis by \({\rm Tr}[(BB^*)^j]\le({\rm Tr}BB^*)^j\). This gives at most \(m_*/16\) times the sum of \(g((2D)^4)\) and \(\log\eta\), using a single one of the sixteen indicators. At zero mass the same conclusion follows directly. Bulk terms cancel by R374 (11). All pressure costs in the arithmetic mean are at most \(C m_* L\) by (11), including the unoccupied choices. Division by \(n_*\) gives failure at most \(e^{C' L}\eta^{1/16}\). This proof keeps boundary links shared and uses the adjoint on the reflected slab. It requires no conditional smallness at prescribed exteriors.

## Limits and next check

**GAP.** The conclusions above concern a single short block and its one-layer jump. They supply no angle distribution estimate, no product law across blocks, and no original coverage at a new comparison width. For use with a product of such transports one must still check the lifted transfer, shorter-period input and periodic overlap geometry. The conditional bound alone gives no physical thermal seed or continuum gap. The linear estimate (9) received a separate paper check, including the scale of the derivative error.
