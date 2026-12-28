# YM-SEED38. Predictive coarsening between adjacent Wilson skins

## Result

For \(H=\lfloor s/4\rfloor\) use the paired physical cuts
\[
             X_k=\partial_k,\qquad Y_k=\partial_{s-k},
                       \qquad 0\le k\le H .
\]
Let \(g_k=G(X_k;Y_k)\) be the squared binary prediction of SEED12 on the ordinary SU(2) Wilson law. We construct local integer counts on each face crossing an adjacent cut. They can be drawn on either side from its own skin alone by a conditional channel that does not know the opposite candidate or the sign. For \(k\ge1\), keep the counts toward \(X_{k-1},Y_{k-1}\) and any desired individual labels on \(X_k,Y_k\). Call their binary value \(h_k\). Then
\[
   g_{k-1}\le h_k\le g_k,\qquad
   \frac1H\sum_{k=1}^H(g_k-h_k)\le\frac{g_H-g_0}{H}\le\frac1H .   \tag{1}
\]
Every difference on the left is a squared prediction loss in its own ordinary experiment. The comparison also holds on any consecutive subinterval with its own endpoints and length. It is an averaged statement. There is no claim of an \(O(1/s)\) loss at a preassigned single cut.

The counts admit a finite alphabet at an additional explicit price. Equations (8)–(10) compare directly with retained readings, including arbitrary labels, and with an independent channel acting only on those readings. The small-loss estimate allows the retained prediction itself to be large. The physical input that remains is a bound on that prediction.

## Labels

**Conjectured** pending independent review. **Source-claims** for the first-mask setup in SEED4, the binary identity in SEED12, and SEED36b only for the optional channel on cell indices in §6. The PI suggested a weak-pair calibration. The proof uses positive expansions of Wilson factors, as in earlier finite Wilson comparisons. The count construction keeps each factor split across its actual cut. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED12-infrared SEED36-sign SEED36b-reconstruction
do
    git show 3a5d54c80:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The crossing faces

Use positive quaternion links with probability Haar and plaquette factors \(\exp[\beta(\operatorname{Re}U_f-1)]\), \(\beta\ge0\), on the \(4s,8s,8s,8s\) torus for integer \(s\ge8\). Each skin \(\partial_i\) reads all positive links with tail on the one-anchor boundary of \(D_i=[-i,s-1+i]^4\). Split a configuration at the tails in \(D_i\) versus their complement, \(0\le i<s\). Every crossing plaquette has all its tails in \(\partial_i\cup\partial_{i+1}\). Indeed they are pairwise within one step in maximum norm, and the side lengths, including the next layer, fit in a lift. Interior and exterior variables here are classified by the anchor of the positive link even for an inverse in the traversal.

Around a face the positive anchors in cyclic order are \(x,x+e_\mu,x+e_\nu,x\). Thus the two groups of factors each form a single cyclic interval. Rotate the trace to start with the inside group. If its product is a and the outside product is \(b^{-1}\), then \(\operatorname{Re}U_f=a\cdot b\) in four real coordinates. Both are unit vectors. Each uses only its own adjacent skin.

For this face, conditional on the original field, draw eight independent Poisson variables with means
\[
      \lambda_{j,\sigma}=\frac{\beta}{2}
                 (1+\sigma a_j)(1+\sigma b_j),
          \quad j=1,\ldots,4,\quad \sigma=\pm1 .
\]
Take these draws independently between faces and cuts given the field. The total mean on the face is \(\beta(4+a\cdot b)\le5\beta\). For a vector of counts n the product of the original factor and the conditional mass is
\[
 e^{-5\beta}\prod_{j,\sigma}
       \frac{(\beta/2)^{n_{j,\sigma}}}{n_{j,\sigma}!}
       (1+\sigma a_j)^{n_{j,\sigma}}
       (1+\sigma b_j)^{n_{j,\sigma}} .                            \tag{2}
\]
Use \(0^0=1\). This splits into separate inside and outside factors. Summing the counts restores the original Wilson weight exactly. The individual counts use the fixed quaternion coordinates and need not be gauge invariant. The proof does not assume that they are physical observables or that the counts become independent after averaging the links.

### 2. A channel on the original readings

Write \(M_i\) for the list of all counts on the cut between \(\partial_i,\partial_{i+1}\). The crossings for different cuts are disjoint. Conditional on \(M_i\), the full inside and outside field variables are independent by (2). Also, conditional on \(\partial_i\), all strictly earlier raw variables are independent of the exterior and of \(M_i\), by the original anchor range and the local count kernel. The reverse statement holds at \(\partial_{i+1}\). Equivalently one may insert \(M_i\) between adjacent skins in the finite Markov chain. This follows directly by multiplying (2) over crossings, keeping the same-skin terms as one-skin weights and integrating the ends. In particular for each k in (1) the following list is Markov from left to right and in reverse:
\[
 X_{k-1},\quad M_{k-1},\quad X_k,\quad Y_k,\quad
                     M_{s-k},\quad Y_{k-1}.                        \tag{3}
\]
Overlap at one skin between neighboring k experiments causes no independence assumption in (1).

Given \(X_k=x\), sample the original \(X_{k-1}\) conditionally on x and draw \(M_{k-1}\) using the crossing formula. Integrating out the sampled neighbor defines a kernel \(K_k^-(x)\). At \(Y_k=y\) use \(Y_{k-1}\) in the same fashion to define \(K_k^+(y)\). These are actual Wilson conditional averages including the regions beyond the sampled neighbor. They may be expensive. In particular the channel is not a product of independent count draws given just one skin.

In the binary experiment use \(K_k^-\) once on the selected X reading and \(K_k^+\) independently on each of the two Y candidates. Pass through any fixed individual labels \(A_k(X_k),C_k(Y_k)\), using the same map on both Y candidates. For example, one can include the actual rounded physical labels and the early lists where defined. Set
\[
    h_k=G((A_k(X_k),M_{k-1});(C_k(Y_k),M_{s-k})) .
\]
The joint law of the matched pair is the original augmented law by (3). The other candidate is independent with its correct marginal. In particular no channel reading needs to know which candidate was selected. In the other direction, ignoring the labels and sampling the neighboring skins from their single-count-list conditional laws gives exactly the experiment for \(g_{k-1}\), again by (3).

### 3. A prediction identity

Let J be the fair selector and let O and P be all the observations of the full and reduced experiments for \(g_k,h_k\) under the above coupling. Since the conditional channel uses no selector, writing \(b=E[J\mid O]\) gives
\[
       g_k-h_k=E|b-E[b\mid P]|^2 .                                \tag{4}
\]
An identical argument for the second channel gives \(h_k-g_{k-1}\ge0\). This proves (1) by summing nonnegative differences. In particular no total variation estimate on a recovered field enters (4). The chosen pairs have separation \(s-2k\ge s/2\) throughout. One can use, for example, the last \(\lceil H/2\rceil\) cuts and bound the averaged loss there by \(1/\lceil H/2\rceil\).

For the cell Q and shell D of SEED4, \(G(Q;D)\le g_0\) by that note's (3). Thus any one of the \(h_k\) is an upper bound on the original binary test, and so is their average. To use the upper bound, no deduction of a favorable k from an observed sample is needed.

### 4. A finite number of counts

On each crossing face retain all eight counts when their sum is below an integer q, otherwise a single overflow symbol. Let \(h_{k,q}\) denote the resulting value with the same labels. There are at most \(1+\binom{q+7}{8}\) symbols per face. If \(n_k^-,n_k^+\) are the face counts on the X and Y cuts, respectively, then
\[
 \begin{split}
   0\le h_k-h_{k,q}&\le p_k,\\
   p_k&=\min\{1,(n_k^-+2n_k^+)\exp(5\beta(e-1)-q)\}.
 \end{split}                                                       \tag{5}
\]
Indeed the moment at exponent one of the total Poisson count is at most \(\exp(5\beta(e-1))\) under every raw field. The union bound counts both candidates. Any overflow is visible in the reduced experiment. Outside that event all the original data of the count experiment are known. Its posterior sign has conditional variance at most one on the event, proving (5). The capped counts need not give exact conditional independence at overflow.

Each crossing face uses at least one link of the corresponding skin \(X_k\) or \(Y_k\), each link in six faces. A skin at side m has \(4[m^4-(m-2)^4]\le32m^3\) links. Thus \(n_k^-+2n_k^+\le6(108+2\cdot864)s^3=11016s^3\). For \(0<\eta<1\) it suffices to take
\[
       q=\left\lceil5\beta(e-1)+\log(11016s^3/\eta)\right\rceil .
                                                                    \tag{6}
\]
For finite labels, the two retained lists are now finite. The global alphabet may be exponential in area. For any interval I of r consecutive cuts in \(1,\ldots,H\),
\[
 \begin{split}
    0&\le \frac1r\sum_{k\in I}(g_k-h_{k,q})\le1/r+\eta,\\
    G(Q;D)&\le\frac1r\sum_{k\in I} (h_{k,q}+p_k).
 \end{split}                                                       \tag{7}
\]

### 5. What this charges for a retained table

At the same k let \(R_k,S_k\) be arbitrary deterministic readings of \(X_k,Y_k\), with binary value \(g_k^{\rm ret}=G(R_k;S_k)\). Let them include \(A_k,C_k\), respectively. Write \(a_k=G(A_k;C_k)\). For example the retained readings can include the recorded fine cells while \(a_k\) uses just the physical labels. The count test above uses the physical labels and counts. Then
\[
 0\le g_k^{\rm ret}-a_k
       \le h_{k,q}-a_k+(g_k-g_{k-1})+p_k.                         \tag{8}
\]
Indeed \(g_k^{\rm ret}\le g_k\) and \(g_{k-1}\le h_{k,q}+p_k\). The retained and count experiments here need not be ordered relative to each other. In particular (8) upper-bounds the residual prediction after the original labels by the one after adding counts, plus a summable cost in k and the tail. At \(k=H\) the raw lists are exactly the prescribed \(\partial_{\lfloor s/4\rfloor},\partial_{\lceil3s/4\rceil}\). The pair at this **fixed** k pays the displayed increment, without replacing it by its average.

There is an exact finite way to evaluate the residual in (8) when the labels are finite. At a fixed observed label triple let \(\pi\) be its posterior probability of positive sign. Let \(p_+,p_-\) denote the probability mass functions of the three capped count lists conditional on this triple and sign, and let \(m=\pi p_++(1-\pi)p_-\). All three lists must be treated jointly. Conditioning first on the triple, the additional squared prediction is
\[
 h_{k,q}-a_k=
 E_{\rm triple}\left[4\pi^2(1-\pi)^2
              \sum_{m>0}\frac{(p_+-p_-)^2}{m}\right].             \tag{9}
\]
This follows by subtracting \(2\pi-1\) from \(2\pi p_+/m-1\) and squaring. Use zero at deterministic signs. In particular any very large common variation of counts with zero conditional sign contrast contributes zero. A small table dimension or small activity in each separate crossing would not establish the required bound on the sum.

### 6. A channel on the cell data alone

Suppose each of \(R_k,S_k\) retains every raw link of its skin either exactly or by its index in a fixed finite measurable partition with cell diameter at most \(\delta_j\le1/100\) for that link. Additional labels are allowed. In this case use SEED36b (4) to reconstruct each coarsened link independently, keep raw entries unchanged, then apply the channels of §2 and the cap of §4. For the basic version recompute the labels \(A_k,C_k\) on these generated lists for use with the counts. This step is valid even for discontinuous labels, since the distributional error is bounded before taking any readings. Denote the binary value by \(\tilde h_{k,q}\). Optionally also pass through the original \(A_k,C_k\), giving \(h^*_{k,q}\).

The reconstructed observations of the full experiment with J included differ from their original law by total variation at most twice (1) of SEED36b on the union of both lists. The positive count channels contract this discrepancy. By the bounded-payoff comparison of SEED36b §4,
\[
 \begin{split}
  |\tilde h_{k,q}-h_{k,q}|&\le e_k,\qquad
  e_k=3.2\cdot10^9\sqrt{\sum_j\beta^2\delta_j^4},\\
  \tilde h_{k,q}\le h^*_{k,q}&\le g_k^{\rm ret},\\
  0\le g_k^{\rm ret}-h^*_{k,q}
      &\le g_k-g_{k-1}+p_k+e_k,\qquad
  G(Q;D)\le h^*_{k,q}+p_k+e_k .                                   \tag{10}
 \end{split}
\]
The sum uses each coarsened link of the original pair once. Only the first line compares a reconstructed distribution. In particular no small error in jointly reproducing the original labels **and** the generated field has been used. The second line is prediction monotonicity for channels operating on the actual retained readings. The third uses (3)–(5) and the first two lines. Averaging that loss over I costs at most \(1/r+\eta+\max_{k\in I} e_k\). The channels can require high-dimensional conditional draws even given their inputs.

### 7. Why the retained value is essential

As a calibration use independent fair bit pairs \((X_j,Y_j)\) with \(E X_j Y_j=\rho_j\). Given the two Y candidates, the two sign laws for their selected X component at coordinate j coincide if the candidate bits agree. Otherwise their affinity is \(\sqrt{1-\rho_j^2}\). Independence gives total sign-law affinity
\[
           F=\prod_j\frac{1+\sqrt{1-\rho_j^2}}2,\qquad
                     1-F\le G\le 2(1-F).
\]
The inequalities follow from comparing the squared difference of square roots with the triangular discrimination. Thinning independently to correlations \(\tilde\rho_j\) by symmetric bit channels costs at most
\((32/27)\sum_j[\mathfrak j(\rho_j)-\mathfrak j(\tilde\rho_j)]\)
by SEED12 §2, adjoining independent seeds before the deterministic maps, where
\(\mathfrak j(t)=((1+t)\log(1+t)+(1-t)\log(1-t))/2\).
The entropy formula follows by comparison with uniform independent bits. For n pairs with \(\rho_j=c/\sqrt n\) and \(\tilde\rho_j=(1-1/n)\rho_j\), fixed \(c>0\), this price tends to zero while \(F\to e^{-c^2/4}\). Thus vanishing local correlations and vanishing coarsening loss can coexist with positive prediction. There is no independence assumption of this kind in the Wilson proof.

## Not done / not checked

**GAP:** A sufficient first-mask budget is that the second right side of (7) be at most \(2\epsilon-\epsilon^2\), \(\epsilon=1/150000\). For example choose \(\eta=s^{-2}\) and a positive fraction of the H cuts, giving \(O(1/s)\) average prediction loss. The retained value itself requires an estimate on (9) and on the label prediction, or on their sum. The loss estimate neither proves decay of that value nor replaces the preassigned labels by a favorable alternative. At \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) take the cutoff first at each fixed issued outer index and then the same outer returns. The other masks, matching and the continuum conclusion remain open.

## Resume here

By (2), conditional on counts on both cuts the three remaining regions are independent. The two end factors supply count weights. The intervening Wilson integral is the only one coupling the two lists in their unlabeled law. Test the signed mixed difference of this middle integral under two independent draws of the lists, retaining the actual end factors and denominator.
