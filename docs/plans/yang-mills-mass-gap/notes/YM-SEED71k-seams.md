# YM-SEED71k. One deterministic seam already costs area

## Result

Retain the Wilson history \(\mathcal H_0=\sigma(O,B)\) and the evenly symmetrized visible law \(\mathbb P\) of SEED71j. Here \(O\) is the entire raw complement of F and V, and B keeps the actual boundary chart with its connector taken modulo sign. V consists of s longitudinal layers. Use the same outer marginal for every comparison.

There are fixed constants \(h,c>0\) with the following property. Choose a deterministic set of \(k\ge1\) seams \((r,r+1)\) with \(h\le r<r+1\le s-1-h\). An alternative \(\mathbb Q\) factors conditionally on \(\mathcal H_0\) over groups of layers, placing the two levels of every chosen seam in different groups. Then, with \(n=k s^2\),
\[
        \exists E:\qquad \mathbb P(E^c)=o(1),\qquad
                      \mathbb Q(E)\le e^{-cn}.                     \tag{1}
\]
This holds as \(s,\beta\to\infty\), even when \(k=1\). Neither equal group sizes nor separation between chosen seams is required. It also holds for mixtures of such products with sufficiently low conditional label cost as specified below. It concerns the actual shell, including the Wilson dependence on the history.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED71i and SEED71j. The PI asked for the single-seam and varying-seam counts. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71d-blanket SEED71i-odd-kernel SEED71j-product-reference
do
    git show da77754d3:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Deterministic packing

Fix \(\eta<\Delta/500\) as in SEED71j (11)–(12), then fix the two compact decompositions and all measurement paths of its §§2–4. Choose h greater than their joint radius including both incident-face neighborhoods and a link margin. Use the first high time plane \(t=2s\). The j coordinates through the ends of every translated patch stay in \([0,s-1]\) by the h margin. The model at each support therefore still has all positive links free below the plane, only j links free at the plane, and no free links above it within the patch. In particular the history and the chart are untouched by its variations, including for a seam only h levels from one end. The auxiliary larger cutoff in the *ordinary* moment proof of SEED71j (8) is unrestricted by these pins.

Select seams greedily in increasing order, skipping subsequent left endpoints within \(2h+2\) steps of a selected one. This retains at least \(k/(2h+3)\) seams. On each use a square array of centers of mesh \(2h+3\) in the middle half of each of the other two spatial coordinates. For all large s this packs
\[
                           N\ge c_* k s^2                         \tag{2}
\]
disjoint tests with one fixed \(c_*>0\). In particular even a single seam gives a diverging list. The choice and order use no history.

Observe the individual two readings of each test in turn after \(\mathcal H_0\). For every deterministic block of a fixed positive fraction of N, only \(O_R(1)\) of its centers per center are within distance R for any fixed R. This is all that the proof of SEED71j (8), (12) requires of the list, regardless of its dimension. In particular the centered square residuals have vanishing block-average variance by the uniform far-pair limit. The block projection estimate uses only nested histories and the uniform second moments of the squares. It follows exactly as there that the good count G satisfies
\[
               \mathbb P(G<N/2)=o(1) .                            \tag{3}
\]
The good test depends solely on the true pair forecasts. This same count works against every product below.

### 2. Likelihoods and the cost of common labels

First take products equivalent to the true layer law at the given history. The groups may depend measurably on that history. Within a group the conditional law can be arbitrary. For a product component j the next two readings are conditionally independent after every prefix, since the two layers are in different groups and the prefix records separate data in each group. Let \(\ell_j\) be the density of its observation list relative to the true list conditional on \(\mathcal H_0\), and \(d=-\log(1-\gamma)>0\) with \(\gamma=(\Delta/12)^2/2\) as in SEED71j §6. The same affinity supermartingale gives
\[
               E_{\mathbb P}[e^{dG}\sqrt{\ell_j}\mid\mathcal H_0]
                                   \le 1 .                         \tag{4}
\]
All components separate the **same** chosen seams. They can group other layers differently.

Allow finite or countable mixtures with nonnegative weights \(w_j\) summing to one, measurable at \(\mathcal H_0\). Write \(L=\sum_j w_j\ell_j,\ A=\sum_j\sqrt{w_j}\). The inequality \(\sqrt L\le\sum_j\sqrt{w_j}\sqrt{\ell_j}\) and (4) give the conditional upper bound A for the corresponding expectation with L. Use
\[
                  E=\{L\le e^{-dN/2}\}.
\]
On the event \(E^c,\ G\ge N/2\), \(e^{dG}\sqrt L>e^{dN/4}\). Thus
\[
 \begin{split}
 \mathbb P(E^c)&\le\mathbb P(G<N/2)+
                   \Pr(A>e^{dN/8})+e^{-dN/8},\\
 \mathbb Q(E)&\le e^{-dN/2}.                                      \tag{5}
 \end{split}
\]
It suffices that the middle probability tend to zero. In particular at most \(\exp(d c_* n/4)\) components suffice for the separation, by Cauchy–Schwarz. The label cost is measured conditional on the outer data, before observing any pair.

For arbitrary product kernels first smooth the visible links independently by a strictly positive approximate identity on SU(2), leaving the history fixed. This preserves every component grouping and the weights. At fixed regulator the true law has a positive Haar density conditional on the history by SEED71i (16). Independent convolution therefore converges in total variation by continuity of translations in \(L^1\), then dominated convergence over the history. Choose the width separately at each regulator so the true joint law changes by at most \(1/s\). The smoothed alternative is equivalent to the true law, so (5) applies against it with the original true law and the same G. Pull the resulting test back through the smoothing kernel, obtaining a function \(0\le f\le1\) with \(E_{\mathbb P}(1-f)=o(1)\) and \(E_{\mathbb Q} f\le e^{-dN/2}\). Threshold at \(1/2\) to prove (1), for instance with \(c=d c_*/4\) for large s. This regularization is only for the separating test.

### 3. Consequences for the real shell

By binary data processing of relative entropy,
\[
            D(\mathbb P\|\mathbb Q)\ge (1-o(1))c k s^2-\log2 .
\]
For a deterministic bipartition with the true conditional group marginals this is the conditional mutual information between the two groups under the symmetrized law. Independent center symmetrization of the two groups is a local randomization at fixed history. The same lower bound therefore holds for their original conditional mutual information. This is information across the partition of the visible shell, a different quantity from information about the connector sign.

Let \(m=E_{\rm W}[S\mid B,D_\partial]\) as before, and let \(\mathcal T_{\mathbb Q}\) be the integrated squared density of the signed measure \(m\,d\mathbb P\) relative to \(\mathbb Q\), taken as infinity if absolute continuity fails. By (1),
\[
           E_{\rm W}|m|\le o(1)+e^{-cks^2/2}\sqrt{\mathcal T_{\mathbb Q}} .
\]
The unsigned squared density has integral at least \((1-o(1))e^{cks^2}\). The sign could still cancel. Even a comparison retaining arbitrary correlations on either side of one cut pays area in the unsigned bound.

## Not done / not checked

**GAP:** The signed comparison is unevaluated. The result does not prohibit an efficient signed representation or a conditional law that couples both sides of the selected seams. Take \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) with cutoff first at fixed issued index, then the original outer returns. There is no physical gap claim.

## Resume here

Retain cross-seam interactions. For any finite-range candidate, test what remains when the other layers are observed, since unconditional independence across groups is stronger than the conditional independence of a finite-range law.
