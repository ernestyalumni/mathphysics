# YM-SEED41b. A rare coincidence that local deletion misses

## Result

A common, strictly positive chain can have vanishing binary prediction G and diverging squared endpoint density even after **every** product of local retention factors of mass at least \(9/10\). The endpoint subtraction in SEED41 (6) does see the small prediction.

We use the actual skin alphabets, separate site-gauge invariance and a common middle law through an arbitrary growing number of cuts. The example replaces the Wilson interactions. It makes no claim about G or the cost of deletion on the original Wilson family.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED41 notation only. An author-side reader independently checked the no-refresh lower bound and realization by gauge-invariant bins. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 7cc0663f9:"$N/YM-SEED41-annuli.md" | grep -n '^###'
~~~

### 1. One underlying law

Let \(k\ge2,\ N=k^4\). Use d transitions, \(d\ge2\). At each of the \(d-1\) interior times the state is a k-subset of \(\{1,\ldots,N\}\). Start with a uniform subset. At each interior transition keep it with probability \(1-\gamma_j\), otherwise resample uniformly and independently. Take positive refresh probabilities with \(p=\prod_j(1-\gamma_j)\ge9/10\), using the empty product if necessary.

Given this entire latent path, draw the left and right symbols independently. Each uses its adjacent subset A with law
\[
         P_A(x)=(1-\eta)\,1_{\{x\in A\}}/k+\eta/N,
                    \qquad \eta=1/10 .
\]
This specifies a positive Markov joint law, since the left conditional simply gives a Bayes reverse step from the uniform symbol marginal. With at least one refresh the ends are independent uniform. Without a refresh they are two samples from the same random distribution. Permutation symmetry and the diagonal probability give the endpoint density against independent uniform ends,
\[
 r(x,y)=1-\theta+\theta N1_{\{x=y\}},\qquad
 \theta=p(1-\eta)^2\frac{N-k}{k(N-1)} .                            \tag{1}
\]
Indeed two pure subset draws agree with probability \(1/k\), while a single independent uniform draw reduces this to \(1/N\).

By convexity of the binary integrand, \(G\le\theta\), since the product term gives zero and the matching term at most one. One can also take \(H=\theta N1_{\{x=y\}}\) in SEED41 (6) with no deletion, giving \(G\le\theta+\theta^2\). But \(\|r-1\|_2^2=(N-1)\theta^2\) grows like \(k^2\).

### 2. Deleting entries at the successive cuts

Multiply each true transition density by an arbitrary measurable retention factor in \([0,1]\) of the states on that transition. The factors may share an independent random seed. Let b be the resulting integrated endpoint subdensity, M its mass and \(\delta=1-M\le1/10\).

Given the middle path, refresh indicators and shared seed, total retention has the form \(c\,a(x)b_0(y)\) with all three factors between zero and one. On no refresh let A be the common subset. Write \(\bar a,\bar b_0\) for the two averages over uniform draws from A, and \(u=E_{P_A} a,\ v=E_{P_A} b_0\). The retained conditional probability of a match is at least
\[
 \frac{(1-\eta)^2}{k}\, c(\bar a+\bar b_0-1)
 \ \ge\ \frac{(1-\eta)^2}{k}\left[
       1-(1-c)-\frac{c(1-u)+c(1-v)}{1-\eta}\right].
\]
This follows by keeping the common subset terms of the diagonal and using \(ab_0\ge a+b_0-1\). Each of \(1-c,\ c(1-u),\ c(1-v)\) is bounded by \(1-cuv\), the conditional rejection probability. Its average restricted to no refresh, without renormalizing the event, is at most \(\delta\). Therefore
\[
 \int_{x=y} b\,d(\mu\otimes\nu)
   \ge\frac{(1-\eta)^2}{k}
       \left[p-\delta-\frac{2\delta}{1-\eta}\right]
   >\frac{0.46}{k},\qquad
 \|b\|_2^2\ \ge\ N(0.46/k)^2 .                                    \tag{2}
\]
The last inequality uses product mass \(1/N\) on the diagonal. Such retention cannot control SEED41 (4), since \(1-M^3/\|b\|_2^2\) tends to one. Also \(\|b-1\|_2\) diverges. For the exterior square, the top singular value is at least M and at most one, so its squared Hilbert–Schmidt norm is at least \(M^2(\|b\|_2^2-1)\).

### 3. Realization and scope

For example, take \(d=s\) on the SEED41 skins. On each skin use the real part of a tangential square holonomy. Under product Haar it has a continuous atomless law, since the four edges are distinct and the ordered product is Haar. Partition by quantiles into N equiprobable bins at either end and \(\binom Nk\) in the middle. Identify each middle bin with its subset. Draw the bins by §1 and then independently draw the full skin at each time from its Haar law given that bin. The marginals are product Haar and the successive density ratios are positive, separately gauge invariant and measurable. All candidate formulas depend only on the endpoint bins. Even if local retention reads the raw skins, one can fix the interior raw skins and average each end factor over the independent end noise at fixed bin. The proof of (2) is unchanged, with the diagonal referring to bins.

The example keeps the specified middle states. If one first integrates the entire path into a single step, the gate can see the two ends and directly reject their agreement. Nor does (2) apply to a filter carrying a copy of the first end to the last transition. The retained local factors here must use the original two neighboring states.

## Not done / not checked

**GAP:** These transition factors are discontinuous at bin boundaries and have no prescribed Wilson crossing form. The example rules out deducing cheap local deletion solely from positivity, the shared Markov history and gauge invariance.

## Resume here

Keep the true plaquette crossing factors on every intervening skin and vary only the single-skin potentials. Test whether persistence of a common label can be ruled out from the crossings and geometry alone.
