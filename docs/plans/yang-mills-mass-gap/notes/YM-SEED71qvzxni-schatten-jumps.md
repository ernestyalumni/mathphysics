# YM-SEED71qvzxni. Signed jumps under periodic Wilson closure

## Result

The ordinary SU(2) Wilson measure on a periodic box controls a sum of short antisymmetric jumps in consecutive slabs. For fitted periods the price is sub-Gaussian, with a polynomial prefactor for a single auxiliary unit quaternion and **no shorter-period entropy term**. Arbitrary integer periods admit the explicit rounding price (5). In particular, an observable used for the jump may read a thick neighborhood of its slice.

Write \(L=\log t,\ \lambda=t^{-1/2}\), and let \(O_L\) allow fixed powers of L. For polynomial periods \(b\le N_i\le 2b\), assume the simultaneous local patch event of SEED71qvzxnd (1) with \(D^2X=O_L(\lambda)\), at arbitrary polynomial confidence. Put \(n=\lceil128b/D\rceil\), with D and n growing by powers. In §§4–6 the coarse array W of that note then satisfies, for every coordinate rectangle of sides at most q coarse steps, \(1\le q\le n\),
\[
            |1-W_{\partial\mathcal R}|\lesssim_L \lambda r q.        \tag{1}
\]
Here r can be taken bounded on fitted boxes as in §4. For arbitrary periods, under the comparison pressure input at **2D** in (6), one may take \(r=1+n^3/D\) if \(r=o(n)\). Section 7 improves this to **r = 1 for arbitrary periods** when \(n^2/D\) tends to zero by a power. The conclusion holds simultaneously except for an arbitrarily prescribed polynomial failure. The input on the local patches must be supplied with the corresponding failure powers. The deterministic bound \(O_L(\lambda q^2)\) is still available below r. Section 8 shows how the R398 renewal can be run entirely on fitted boxes.

This replaces the \(n^2\lambda\) smallness in that patching argument by \(n r\lambda\) up to logarithms. In particular \(D\asymp t^{.999}\), \(b\asymp t^{1.498}\) lie strictly in the conditional range for arbitrary periods by §7. There is no assertion of angular chart coverage beyond the local input.

## Labels and inputs

**Conjectured** pending independent paper review. **Source-claims** for the periodic Wilson transfer of R350, the local Hodge estimate SEED71qvzxnb (4), the dyadic descent in SEED71qvzxne (6), and the coarse interpolation and fine patching of SEED71qvzxnd. Probability Haar, unit quaternions, Euclidean chord, Wilson face price \(1-\operatorname{Re}U_f\), and action weight \(e^{-t\sum_f(1-\operatorname{Re}U_f)}\) are used throughout.

## Evidence

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 80bc7ad89 "$N" | grep -E '/YM-(R(350|388|398)-|SEED71qvzx(md|n[bdeo])-)'
~~~

### 1. A skew perturbation in Schatten norm

If H is positive semidefinite, \(A^*=-A\), and \(p\ge2\), then
\[
                   \|H+A\|_{S_p}^2\le \|H\|_{S_p}^2+
                                               4\|A\|_{S_p}^2.      \tag{2}
\]
Take unit right and left singular vectors x,y for each positive singular value s, and set \(u=(x+y)/2, v=(x-y)/2\). Taking the real part of the pairing gives
\[
 s=\langle u,Hu\rangle-\langle v,Hv\rangle+
             2\operatorname{Re}\langle u,Av\rangle
   \le \|Hu\|\|u\|+2\|A^*u\|\|v\|
   \le \langle u,(H^2+4AA^*)u\rangle^{1/2}.
\]
Here \(\|u\|^2+\|v\|^2=1\). Over the singular pairs, \(\sum uu^*\preceq I\) by the two orthonormal families. Scalar Jensen for the spectral measure with the missing mass placed at zero, then summation and the triangle inequality in \(S_{p/2}\), give (2).

Suppose H is also a nonnegative integral kernel, obtained by integrating positive histories symmetric under reversal. A real history observable g changes sign on reversal and satisfies \(|g|\le d\). Write \(H_z\) for insertion of \(e^{zg}\) in that integral, with z real. The sinh insertion is skew and bounded in kernel absolute value by \(\sinh(|z|d)H\). The cosh insertion minus H is bounded by \((\cosh(zd)-1)H\). For **even integer** p these pointwise bounds also hold in Schatten p-norm by expanding the alternating trace of the kernel and its adjoint. Thus
\[
 \|H_z\|_{S_p}\le
 \big[\sqrt{1+4\sinh^2(zd)}+\cosh(zd)-1\big]\|H\|_{S_p}
 \le e^{4z^2d^2}\|H\|_{S_p}.                                       \tag{3}
\]
For the last inequality one may bound the bracket by \(1+2\sinh^2(zd)+\cosh(zd)-1\) for \(|zd|\le1\), and by \(3e^{|zd|}\) outside. In fact \(1+4\sinh^2 x=2\cosh(2x)-1\le e^{4x^2}\) by coefficients and \(\cosh x\le e^{x^2/2}\). Since \(a+b-1\le ab\) when both factors are at least one, the bracket is at most \(e^{5x^2/2}\). The even exponent is used for domination only. We make no fractional Schatten domination assumption.

### 2. One passive quaternion and the true periodic law

Fix one axis of period N and write T for the full projected Wilson transfer between transverse raw link arrays. Its symmetric slab integral has half the magnetic price at either boundary and all internal and crossing prices. Integrate every normal link. Equivalently one step is magnetic half weights around electric convolution with the site-gauge projection. The electric kernel is positive semidefinite by the power series of \(e^{t x\cdot y}\) on unit quaternions, and commutes with the site projection. The projection commutes with the magnetic multiplication as well. Hence T is positive semidefinite with nonnegative kernel. Normalize it by its norm and continue to denote it by T. Slab kernels of length a are divided by the same norm to power a. Put
\[
                         z_B(s)=\log\operatorname{Tr}T^s
\]
for transverse periods B. Actual closure divides by \(\operatorname{Tr}T^N\). We use real powers only in Schatten estimates of the positive T. Traces at all real exponents here are finite since the one-step kernel is bounded and the exponents are at least two.

On each consecutive slab of integer thickness a one may transport a Haar quaternion Q by any orthogonal map O depending on the whole closed slab and on fresh independent labels, provided reversal of the slab and a measure-preserving change of labels give the inverse map. A typical map is \(Q\mapsto A^{-1}Q B_1\) for two transports along parallel sides. Add a small noise after the map by drawing the output uniformly from the chord ball of radius \(0<\rho<1\) about \(OQ\). The transition is Haar preserving, its density is bounded by \(C\rho^{-3}\), and the reversed transition has the transposed density. Write K for this normalized lifted slab on the transverse arrays and Q. It is self-adjoint with nonnegative kernel, without any positivity requirement on its spectrum. It can also be used without a lift, taking \(K=T^a\) and replacing \(C\rho^{-3}\) below by 1.

Observe Q at centers spaced \(2a\) apart. At each center j let \(F_j\in[-1,1]\) read Q there, the raw variables and fresh labels of the two neighboring a-slabs, and optional independent center labels. The rule is the same under translation and reflection through the center, allowing measure-preserving changes of labels. Take \(k\ge1\) consecutive jumps \(F_{j+1}-F_j\), with \(2a(k+1)\le N/2\). Clip each jump symmetrically at d, writing it as \(g_j\). The interval for a jump, from a before the first center to a after the second, consists of **four** a-slabs. Reversal negates \(g_j\). Its transfer before insertion is \(H=K^4\succeq0\).

Separate the even and odd j. In one parity there are l consecutive four-slab blocks with no shared interiors or shared center labels. Put \(B_0=4a,\ J=N-lB_0\). The unobserved arc has transfer \(T^J\otimes\Pi\), where \(\Pi\) averages Q against independent Haar. Indeed the observation starts with Q Haar independent of the entire raw field and fresh labels. Ignoring an initial transport preserves that conditional Haar law. At the end Q is integrated out, with no constraint on its return. This proves the exact identity
\[
 E\exp\left(z\sum_{j\ {\rm in\ parity}}g_j\right)
      ={\operatorname{Tr}\big[H_z^l(T^J\otimes\Pi)\big]
                        \over \operatorname{Tr}T^N}.
\]
Only common transverse boundary arrays are shared across consecutive blocks. Independent labels that are needed on both sides of any other cut are to be placed inside one four-slab block in this identity. For \(l=0\) the expression equals one.

For an even integer p with \(l/p\le3/4\), (3) and Schatten Hölder give
\[
 \begin{split}
 \log E\exp\left(z\sum_{j\ {\rm in\ parity}}g_j\right)
 &\le 4lz^2d^2+(l/p)\log(C\rho^{-3})+\mathcal E_l,\\
 \mathcal E_l &=
    (l/p)z_B(B_0p)+(1-l/p) z_B\big(J/(1-l/p)\big)-z_B(N).          \tag{4}
 \end{split}
\]
Indeed \(\operatorname{Tr} H^p\le C\rho^{-3}\operatorname{Tr}T^{B_0p}\) by bounding one noise density and integrating the others successively on the opened quaternion path. This trace bound holds also for the lifted passive variables when the raw slabs themselves carry fresh randomness.

By convexity \(\mathcal E_l\ge0\). It vanishes when \(B_0p=N\). For
\(\Delta=B_0p-N\in[0,N/4]\), we have \(l/p\le1/2\), the second argument is \(N-l\Delta/(p-l)\ge3N/4\), and \(z_B\) is nonincreasing and nonnegative. Convexity bounds its absolute slope above \(3N/4\) by \(4z_B(N/2)/N\). Therefore
\[
             0\le\mathcal E_l
               \le 4(l/p)\Delta z_B(N/2)/N.                       \tag{5}
\]
For fixed even p we can arrange \(\Delta<4p\) by taking \(a=\lceil N/(4p)\rceil\).

By Chernoff on each parity and a union bound, if \(\log(1/\rho)=O(L)\) and the charges (4) are \(O_L(1)\), the sum of all clipped jumps is \(O_L(d\sqrt k)\) outside any prescribed polynomial failure. More explicitly each parity has two-sided tail at u at most \(2\exp\{(l/p)\log(C\rho^{-3})+\mathcal E_l-u^2/(16ld^2)\}\) for positive l. Unclipping is allowed by separately paying the failure probability under the **original law**. No law conditioned on successful comparisons is used.

### 3. A strip between two caps

In a plane of axes i,j let the base run in direction i have length \(2k a_i\), with \(2a_i(k+1)\le N_i/2\). On each a-slab in i, A and \(B_1\) transport along its two parallel edges from left to right, using data **inside** that closed slab. Let \(V_h\) transport in j from the lower to the upper side at center h, using data within distance \(a_i\) of that center in i. Require joint reversal as in §2, with A and \(B_1\) inverted and V carried to the reflected center without inversion. The two parallel edges can pass through an arbitrarily wide transverse system. Labels for distinct short transports are independent.

Use \(Q\mapsto A^{-1} Q B_1\) and \(F_h=\operatorname{Re}(V_h^{-1}Q_h)\), with \(Q_h\) at the observation centers. Write \(A_{[h,h+1]},B_{[h,h+1]}\) for the ordered products over two a-slabs. Then the jump is bounded by
\[
        |V_h-A_{[h,h+1]} V_{h+1} B_{[h,h+1]}^{-1}|+2\rho .
\]
This uses only the isometries of quaternion multiplication, and holds for **every** starting Q. Suppose each of these short rectangle chords is at most d, off a paid original-law exception, allowing independent labels. By (4) with clipping at \(d+2\rho\), the endpoint scalar difference is \(O_L((d+2\rho)\sqrt k)\) at arbitrary polynomial confidence, provided the rounding charge is \(O_L(1)\) and the input exceptions have been paid with the required slack.

The accumulated perturbation in Q is at most \(2k\rho\). Without the perturbation, the scalar difference is the inner product of the initial Q with the difference of the initial V and the final V transported back along the two full sides, up to sign. Given all raw links and transport labels, the initial Q is Haar and detects at least half the norm of that difference with a fixed positive probability. Thus the full rectangular chord is \(O_L(d\sqrt k)+O_L(k\rho)\) with the same type of confidence. Choose \(\rho=t^{-C_*}\) with fixed exponent large enough to make this last term negligible on all polynomial lists and thresholds in the application. No estimate on a density conditional on a successful lift is needed.

### 4. Integer choices and local readers

Assume \(1\le r=o(n)\). In each axis choose an integer \(a_i\asymp rD\) and an **even** integer \(p_i\) with
\[
       0\le4a_i p_i-N_i\le N_i/4,\qquad
       (4a_i p_i-N_i)z_B(N_i/2)/N_i=O_L(1).
\]
This suffices for (5). On fitted boxes with \(N_i=4a_i p_i\) one can work with \(r=1\) if the \(a_i\) are comparable to D. This includes equal periods of the form \(8D\ell\) with integer \(\ell\). For general periods assume only
\[
 0\le g(\mathcal N)-|\mathcal N|p_\infty
                     \le C L^C |\mathcal N|/D^4                    \tag{6}
\]
for all integer boxes with sides at least \(2D\), where g is the ordinary log integral and \(|\mathcal N|\) is the volume. In particular MD (SEED71qvzxmd) gives this input for every reference width \(D=\lfloor t^a\rfloor\) at fixed \(.7\le a<1\). At fixed transverse B the limiting log integral per layer equals the log of the unnormalized transfer norm, by its nonnegative spectrum. From the lower side of (6) this is at least the transverse volume times \(p_\infty\). Apply the upper side on the **short** box \((2D,B)\) and use monotonicity to get
\[
          z_B(N_i/2)\le z_B(2D)\le g(2D,B)-2D|B|p_\infty
                     \lesssim_L |B|/D^3\lesssim_L n^3.
\]
Here \(|B|\) is the transverse volume. A fixed multiple of D works equally well for the short length. Now take
\[
    r=1+n^3/D,\qquad p_i=2\lceil N_i/(8rD)\rceil,\qquad
    a_i=\lceil N_i/(4p_i)\rceil .
\]
Indeed \(4a_i p_i-N_i<4p_i\), giving a charge \(O_L(n^3/(rD))=O_L(1)\). There is no parity or divisibility restriction on the fine periods in this construction.

Use rounded centers \(z_c\) and peeled frames \(l_c\) of SEED71qvzxnd. Its grid spacing \(N_i/n\) is between \(D/130\) and \(D/64\) for large t. On the input event each relevant patch in the interior of its D-cube satisfies
\[
 l_c(x)U_{x,i}l_c(x+i)^{-1}
       = \exp((d_1^* B'_c)_{x,i})+O_L(\lambda/D),
             \qquad \|B'_c\|_\infty\lesssim_L\lambda .              \tag{7}
\]
Indeed the ordered peel moves through \(O(D)\) constant factors at cost \(O_L(DX)\), and moving the adjoint inside the backward difference costs \(O_L(\lambda/D)\). Here \(d_1^*\) is the adjoint of the exterior difference, acting on real components. The input equation is needed on a fixed fractional interior containing the boxes below, as is the case if it holds off a bounded number of outer layers.

Subdivide each length \(a_i\) into \(O(r)\) integer segments of lengths between \(D/1024\) and \(D/300\), symmetrically under reversal. Take an odd count nearest \(512a_i/D\), or one if needed, and distribute the two adjacent integer lengths in reflected pairs with the central segment taking the parity remainder. Here and below assume \(a_i\ge D/8\), as in the general construction for large t. For smaller fixed fitting fractions one may take proportionally smaller segment and transverse widths.

Around such a segment \([x,y]\), take the **closed** prism from x to y in its direction, of transverse radii \(\lfloor D/1024\rfloor\), centering the segment transversely. Read only the raw links with both endpoints in that prism. Choose a site frame l satisfying (7) there with a bounded face array, imposing the curl equation on interior links. On all links, including the boundary, require the transformed links within \(O_L(\lambda)\) of identity. Fix sufficiently large closed tolerances in these requirements. Existence follows on the input event from a single nearby full patch. Such a witness has compact fiber and closed graph. Choose by a fixed Borel rule, for example successive nested compact covers of shrinking diameter with nonemptiness tested by compact projection. Return
\[
                             V(x,y)=l(x)^{-1}l(y).
\]
Use identity on failure. Randomize independently per segment by a uniform choice of the axis reversals of the centered prism. Apply the same rule in the reflected coordinates and take the inverse transport if the segment is reversed. Under any of the axis reflections the labels can be permuted to give exactly the required path reflection, including on failure. The reflected (7) holds by oriented cochain pullback, which commutes with cellular boundary. Inversion simply negates the peeled exponent. No gauge covariance of this choice outside the good event is assumed.

We detail the comparison at the two **endpoints** of this local reader. For any nearby full peeled frame \(l_c\) valid throughout the prism and any selected frame l pulled back to the prism, put \(k=l_c l^{-1}\). The matching equation gives \(|d_0 k|\lesssim_L\lambda\) on all links, with \((d_0 k)_{x,i}=k_x-k_{x+i}\). On the interior the calculation of SEED71qvzxnd §1 gives
\[
 d_0k=d_1^* T_1+E_1,\qquad
 \|T_1\|_\infty\lesssim_L\lambda,\qquad
 \|E_1\|_\infty\lesssim_L\lambda/D+\lambda\|d_0k\|_\infty .
\]
In this local estimate the norms on the right may be taken on an enlarged box with a bounded number of extra layers. In particular the nonlinear error is a small coefficient times the **difference** of the two transformed links. To see it, expand \(e^u k_{x+i}e^{-v}-k_{x+i}\) by integrating its derivative from zero to one along \((su,sv)\). The remainder after \(u k_{x+i}-k_{x+i}v\) costs at most \(O_L(\lambda)\) times the norm of this linear term, which is bounded by twice the norm of the increment for large t. The discrete product rule costs \(O_L(\lambda\|d_0k\|_\infty)\).

On a box of diameter H at comparable distance from the boundary, the cutoff Hodge estimate SEED71qvzxnb (4) applied to the closed gradient gives on the inner box
\[
      \|d_0k\|_{\rm inner,\infty}
           \lesssim_L \lambda/H+\lambda\|d_0k\|_{\rm outer,\infty}.
\]
A fixed number of nested buffers absorbs the second term since D is polynomial in t. Along the center line use dyadic boxes of side comparable to the distance from the nearer endpoint, with a bounded number per scale as in SEED71qvzxne §2. The bounded first and last steps use the all-link estimate. Thus \(|k_x-k_y|\lesssim_L\lambda\), so
\[
                   |l_c(x) V(x,y) l_c(y)^{-1}-1|
                                        \lesssim_L\lambda .         \tag{8}
\]
The comparison is simultaneous for all label choices on the input event.

### 5. Rectangles in both directions

Map each site x to the nearest coarse center index \(c(x)\), using a consistent coordinatewise tie rule on the periodic lift. On a short segment as above this index stays put or takes one step in the segment direction. Every segment prism lies in the common deep interior of the corresponding one or two full patches. Equation (8) and SEED71qvzxnd (3) then give
\[
   l_{c(x)}(x)V(x,y) l_{c(y)}(y)^{-1}
                   = W_{c(x)\to c(y)}+O_L(\lambda) ,               \tag{9}
\]
using identity for a stationary index. Indeed replace the left-end reader by the single full frame transport via (8), then evaluate the transition at the reference center rather than y. The same holds backward. The frame factors cancel at all intermediate endpoints. A rectangular perimeter made of the short readers therefore compares, in chord to identity, with its nearest coarse rectangle to within \(O_L(\lambda)\) per segment. Its coarse sides run monotonically, allowing zero steps. Rectangles of side lengths at most \(C rD\) have chord \(O_L(\lambda r^2)\) by the deterministic elementary W plaquette estimate and tiling. These comparisons use no global choice of the local reader frame on different segments.

Take a rectangle of lengths \(2k_i a_i, 2k_j a_j\), each at most a quarter of its period, with \(k_i,k_j\ge1\). Use products of the readers for each a-block along its four sides, with independent labels. In propagation along j the i-side caps are supported within \(a_j\) on either side of their center plane. The two j-side products per a-block read only their own closed j-slab. Reversal normal to j preserves each i-cap and inverts each j-product after the label permutation. These facts hold with i and j exchanged as well.

First set \(k_i=1\). Apply §3 along j, with short rectangle cost \(O_L(\lambda r^2)\). The cap at every intermediate position uses its own independent labels. For large t the two extra a-slabs for the endpoint caps still fit in half the period. The resulting chord is
\[
                        O_L(\lambda r^2\sqrt{k_j}).
\]
Apply this estimate at every required position of an i-jump in the long rectangle. Its joint label law on the perimeter of that jump is precisely the one just used. Sharing raw data or labels between jumps does not affect the union bound. Now apply §3 along i with this input, obtaining
\[
                  |1-V_{\partial\mathcal R}|
                          \lesssim_L \lambda r^2\sqrt{k_i k_j}.      \tag{10}
\]
Each probability statement includes the original law and independent labels. Intermediate good events were used only to unclip, and not imposed on the transfer inside (3)–(4).

Finally fix an arbitrary coarse coordinate rectangle of side lengths at most q. Split the runs into at most a fixed number of pieces per axis so the rounded fine lengths are at most a quarter period, for example use pieces of at most \(\lfloor n/6\rfloor\) coarse steps. For each resulting rectangle keep the same initial fine corner and round each fine length **down** to a multiple \(2k_i a_i\) or \(2k_j a_j\). Under the nearest-index map the far sides move inward by \(O(r)\) coarse steps, leaving strips of total coarse area \(O(qr)\). Their cost is \(O_L(\lambda qr)\) by elementary plaquette tiling. If either rounded length vanishes this covers the entire piece. Otherwise (10) has \(k_i,k_j=O(q/r)\), and (9) has total cost \(O_L(\lambda q)\). The triangle inequality for products of unit quaternions proves (1), including wrapping rectangles by the initial splitting. There are polynomially many tests. On the full-patch event (9) holds for **any** allowed choices at the full centers. Consequently a violation by such choices implies failure in the auxiliary experiment for every label choice. Equivalently one may discard labels after a successful realization, since (1) only concerns the raw field and its witnesses.

### 6. Patching consequences and scope

Assume \(n r\lambda\le t^{-\nu}\) for fixed \(\nu>0\). In the notation of SEED71qvzxnd §§1–4, the full coarse rectangles now give
\[
  b^2 |a_i^0\times a_j^0|\lesssim_L n r\lambda,\qquad
              b\,\mathrm{dist}(a^0,\mathcal C)
                          \lesssim_L\sqrt{n r\lambda}.
\]
Here \(a^0_i\) is the principal logarithm of the signed i-handle divided by \(N_i\), signs chosen to put each angle in the half-pi cap, and \(\mathcal C\) is the collinear cone. The constant comparison array hence has q-rectangle error \(O_L((q/n)^2 n r\lambda)=O_L(qr\lambda)\). In the ordered interpolation of that note, each swap through a coordinate rectangle of side at most q now costs \(O_L(qr\lambda)\) instead of \(O_L(q^2\lambda)\). Thus its per-length mismatch at a refinement with parent scale q obeys
\[
             d_{j+1}\le {d_j+C_Lr\lambda\over
                           1-C q^2(d_j+C_Lr\lambda)^2},
                 \qquad d_0=0
\]
for \(C_L=C L^C\). Summing over \(O(L)\) levels gives \(d_j\lesssim_L r\lambda\), since even the product of the reciprocal denominators is \(1+o(1)\) under the stated power margin. In the fine gluing of that note, a local interchange of a single angle through a D-run costs \(O_L(D n r\lambda/b^2)=O_L(\lambda/D)\) since \(r\le n\). The new adjacent frame mismatch is \(O_L(r\lambda)\), with derivative \(O_L(\lambda/D+r\lambda/b)=O_L(\lambda/D)\). Differentiating the tent weights costs \(O_L(r\lambda/D)\). Consequently (9)–(11) of that note apply with \(\omega=r\lambda/D\). As in that note the face norm remains at most \(C\lambda L\) when this is the initial bound, since the only variation of the product weights is charged to the error w. The resulting co-closed zero-mean field on the full torus satisfies
\[
       v=d_1^*T_0+w,\qquad \|T_0\|_\infty\lesssim_L\lambda,
          \qquad \|w\|_\infty\lesssim_L r\lambda/D .
\]
In particular \(\|d_1\Delta^{-1}v\|_\infty\lesssim_L n r\lambda\) by the one- and two-difference kernel bounds of SEED71qvzxnb §1. This last potential is only small by the available power margin. Iterating this conclusion would still require accounting for its changed scale.

**GAP.** The arbitrary-period estimate uses (6) only for rounding. No high-confidence local representation or comparison pressure is proved here. On fitted boxes (1) uses the local patch event alone in addition to the ordinary Wilson law. The signed jump estimate gives a finite-volume control, with no claimed physical spectral gap.

### 7. Removing the rounding loss by induction on the target rectangle

There is a stronger conclusion for arbitrary integer periods. Assume (6) and
\[
                 n^2/D\le t^{-\epsilon}
                       \quad\text{for fixed }\epsilon>0.
\]
Under the same local input, (1) then holds with **r replaced by 1**. Consequently the patching in §6 works with \(\omega=\lambda/D\) whenever \(n\lambda\) also tends to zero by a power. For example \(D\asymp t^{.999}, b\asymp t^{1.498}\) satisfy both strict conditions, since \(n^2/D=O(t^{-.001})\) and \(n\lambda=O(t^{-.001})\).

Here is the induction. Use a second fixed exponent \(0<\epsilon'<\epsilon\), and fix an integer J so large that \(n^{1/J}\le t^{\epsilon'}\) throughout the range. This is possible by the fixed polynomial bounds. At stages \(0\le j\le J\) take
\[
      q_j=n^{j/J},\qquad
      r_j=q_{j-1}\quad (j\ge1).
\]
There are boundedly many stages starting with \(q_0=1\). We seek a bound \(O_L(\lambda q_j)\) at each stage **for all rectangles of side at most** \(q_j\). The base is deterministic on the input event. The assertion at a stage also covers side \(C q_j\) with cost \(O_L(\lambda q_j)\) for fixed C by subdivision, since the chord distance to identity of the boundary product is subadditive under tiling.

At the first stage \(r_j=1\). Throughout \(q_j/r_j\le t^{\epsilon'}\) and \(r_j=o(n)\). Choose \(p_i,a_i\) by the general formula of §4 with this \(r_j\). The condition on the charge at the start of §4 can now be relaxed. Indeed the only strips in this stage have \(l=O(q_j/r_j)\) jumps of a single parity. Using \(\Delta<4p_i\) in (5) gives
\[
                  \mathcal E_l\le16l z_B(N_i/2)/N_i
                              \lesssim_L t^{\epsilon'} n^2/D.
\]
Thus (4) still pays every application at this stage, in either orientation. For the capped elementary input of §5 the nearest coarse sides are at most \(C r_j\). Use the **preceding stage** and (9) to bound their true reader chords by \(O_L(\lambda r_j)\), including the entire comparison cost on the perimeter. The double propagation in (10) now costs \(O_L(\lambda r_j\sqrt{k_i k_j})=O_L(\lambda q_j)\). Each coarse strip omitted in rounding, of length at most \(q_j\) and width \(O(r_j)\), is a union of \(O(1+q_j/r_j)\) pieces of side at most \(C r_j\). The preceding stage pays \(O_L(\lambda r_j)\) per piece. This proves the assertion at j. At each application of (4) the preceding conclusions are used only to pay unclipping failures, with the original periodic denominator. Choose the confidence powers in reverse order. The number of stages depends only on the fixed power bounds, so all lists and losses remain polynomial and polylogarithmic respectively.

To obtain the stated bound at **each side q** rather than its next stage endpoint, for \(q_{j-1}< q\le q_j\) use the same slab lengths of stage j with the actual side q. Then \(q\ge r_j=q_{j-1}\). Both the propagated bound and the strips cost \(O_L(\lambda q)\) by the same proof. There is no monotonicity loss from rounding q to a power of t. This induction improves the arbitrary-period estimate at fixed D. It does not supply (6) at a larger D.

### 8. Fitting all boxes of a variable-step renewal

Use the **Source-claims** R388 (2), including its rectangular extension, and R398 §2. The following is a scheduling implication, conditional on the actual entropy estimates at the new scale. It does not extend the range of the original R397 input by itself.

Let \(b\le t^a,\ b/D\ge t^\kappa\) for fixed positive a and \(\kappa\). Put
\[
        s=8D\lceil3b/(16D)\rceil,\qquad
        u=8D\lfloor b/(4D)\rfloor .
\]
Thus \(3b/2\le s<u\le2b\) and \(u-s\ge b/3\) eventually. Use only transverse triples \(A\in\{s,u\}^3\), held fixed during each backward schedule. Let \(\alpha=3/4\), take \(P>1+4a\), and choose fixed \(\gamma>\max(4,P/\kappa)\). With \(J_*=\lceil P L/|\log\alpha|\rceil\) put
\[
 \eta=(1-\alpha^{1/\gamma})/8,\qquad
 k_j=8D\lfloor\eta b\alpha^{j/\gamma}/(8D)\rfloor,\qquad
      m_0=s,\quad m_{j+1}=m_j-2k_j\quad(0\le j<J_*).
\]
Each floor argument tends to infinity uniformly, being at least \(\eta t^{\kappa-P/\gamma}/8\). Thus \(k_j\ge\eta b\alpha^{j/\gamma}/2\), \(\sum_j2k_j\le b/4\), and all periods are in \([b,2b]\) and multiples of \(8D\). Every \(k_j<m_j/2\). All such boxes admit the fitted choice \(a_i=D,\ p_i=N_i/(4D)\) in §4, for any of the four transfer axes, with zero rounding charge. If desired the step itself is also a multiple of \(8D\).

Suppose at these longer periods the R388 rearrangement has input
\[
 z_A(m_j)\le\alpha z_A(m_{j+1})
       +(1-\alpha)C\left(L+(b/k_j)^4\right),
\]
as would follow from the R398 (5) entropy input on these particular geometries with its indicated times and constants. Then
\[
 z_A(s)\le\alpha^{J_*}z_A(m_{J_*})
    +C'\left(L+\sum_{j\ge0}\alpha^{j(1-4/\gamma)}\right)=O(L).
\]
Indeed the first term is \(O(t^{-P}t b^4)=o(1)\) by the deterministic action bound of R398. The same argument permits fixed polylogarithmic losses, and any fixed power instead of 4 on choosing \(\gamma\) larger than that power.

These mixed triples suffice for the arbitrary-period extension. To see the dependence, let \(p_A\) be the unnormalized log transfer norm and \(q=p_{(s,s,s)}/s^3\). As in R398 §2 the normalized log integral per site decreases in each coordinate by positivity of transfer powers. Taking one period to infinity gives \(p_A\le q|A|\) for all transverse lengths at least s. Thus \(R(N)=g(N)-q|N|\) is nonincreasing there in each coordinate, by the decreasing normalized trace. Put \(B_*=C_*L\) above the eight bounds for \(z_A(s)\). At the all-s corner \(0\le R\le B_*\). Each move from s to u at a mixed corner uses
\[
           R(u,A)=(u/s)(R(s,A)-z_A(s))+z_A(u)
                          \ge (u/s)(R(s,A)-B_*).
\]
After at most four moves \(R\ge-30B_*\). Monotonicity fills the box. Convexity in each coordinate gives for arbitrary larger integer periods
\[
  B_*-31B_*\prod_{i:N_i>u}\frac{N_i-s}{u-s}
                       \le R(N)\le B_*.
\]
Indeed for a length above u, the deficit from \(B_*\) is at most the deficit at u times the displayed factor, by the secant through s and u. Dividing by volume and passing to the infinite-volume pressure at fixed t yields \(0\le g(N)-p_\infty |N|\le C B_* |N|/b^4\) for all \(N_i\ge s\). Thus no renewal step under the enlarged chart is required at a nonfitting period. Pressure or coverage assumptions used **before** the renewal, for instance in obtaining the simultaneous input patches, are separate.
