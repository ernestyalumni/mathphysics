# YM-SEED71qvzxpe. A sequential Wilson sampler with a spatial-volume cost exponent

## Result

Consider the ordinary fundamental SU(2) Wilson integral \(Z_h\) with probability Haar on a periodic \(h\times(2m)^3\) lattice, \(h=m,2m\), even \(m\ge6\), at positive Wilson coupling \(t\ge1\). Use price \(c(U)=1-\operatorname{ReTr}U/2\). Put \(V=(2m)^3\), \(N=3V\), \(n=hV\). The sampler in §1 starts with no fields and uses independent probability Haar proposals, nonnegative weights, and discrete resampling. No equilibrium initialization or Markov-chain mixing input is needed.

For S particles its partition estimate satisfies
\[
 \begin{split}
   E\widehat Z_h&=Z_h,\qquad
   \frac{E\widehat Z_h^2}{Z_h^2}
                 \le\left(1+\frac{D-1}{S}\right)^n,\\
   D&=\exp(C[V+m^2\log^4(2+t)]) .                               \tag{1}
 \end{split}
\]
C is an absolute constant. At \(\log m\asymp t\to\infty\) one may use \(D=\exp(C'V)\). The bound also gives a total variation estimate for a randomly selected output field. A simpler fully specified value is
\[
               D_{\rm crude}=J(t)^{-F},\qquad
  J(u)=\int e^{-u c(U)}dU,\qquad F\le 2(2V+1)+C_0 m^2,             \tag{2}
\]
where F may be counted directly on the lattice. The logarithm in (2) has an extra factor of order \(\log t\). Section 3 removes it by paying a different softening factor at every spatial scale. Section 4 also applies the improved cost to PD.

Thus for the matched physical coupling the **two true partition functions** and \(H=Z_{2m}/Z_m^2\) have a randomized additive accuracy test costing \(\exp(O(V))\) times a polynomial in the sizes and inverse accuracy in the ideal sampling and real-arithmetic model. For Z the estimate is relative. The size is still prohibitive. This is a finite sampling guarantee. There is no measured result or bound here that places H above \(17/18\).

**Conjectured** paper derivation. The quantitative **Source-claim** used for Wilson weights is R552ch (1) on arbitrary normalized face deletions and coefficient reductions. For background on the particle method see [Naesseth, Lindsten and Schön](https://arxiv.org/abs/1402.0330), the [coalescent expansion of Del Moral, Patras and Rubenthaler](https://arxiv.org/abs/math/0607453), and [Cérou, Del Moral and Guyader](https://numdam.org/articles/10.1214/10-AIHP358/). The second-moment comparison with **one** deleted copy and the multiscale price for the Wilson lattice are proved below. The PI suggested the initial common spatial tree improvement of the PD order.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 8dea32ff0 "$N" | grep -E 'R552ch-wilson|SEED71qvzx(os|pa|pb|pc|pd)-'
~~~

## 1. An ordered Haar construction

Fix the same rooted spanning tree of the spatial cube on every time slice. A choice for (1) is specified in §3. Fix its spatial links to one by a site gauge and integrate out the tree gauges. Conditional on the original tree links the other links transform by fixed left and right translations, so these free coordinates have product Haar reference. This holds also on the time wrap. Every plaquette factor remains a whole original Wilson face and its value is gauge invariant. One may restore a raw field by fresh independent tree gauges, keeping the frame at each root fixed. This inverts the change of variables in law.

In increasing time order and then lexicographic spatial order append groups i, each consisting of the outgoing temporal link and the outgoing spatial links off the tree at one vertex. Write \(\nu_i\) for their product Haar law and \(\nu=\prod_i\nu_i\). Write \(s_f,e_f\) for the smallest and largest group indices among the free links in face f. A spatial tree cannot contain a spatial plaquette cycle, and each electric face contains two free temporal links. Thus the spans are nonempty. Put
\[
         w_i(x_{\le i})=\prod_{f:e_f=i}e^{-t c(U_f)},\qquad
         Z_h=\int\prod_i w_i\,d\nu .
\]
At time zero initialize S empty records, all weights one, and estimate one. At each group i independently for each of the S children select a previous record with probability proportional to its last weight, copy its prefix, and append a fresh group of law \(\nu_i\). Weight this record by \(w_i\). Multiply the partition estimate by the mean of the S new weights. After the last stage sample a record with probabilities proportional to the final weights to obtain the field output. The particle weights before normalizing are strictly positive at finite t. Only the last weight is used in each resampling.

For the proof let \(\widehat\gamma_i\) be the running partition estimate times the probability measure of the weighted records at stage i. Let \(M_i\) append an independent Haar group to its input prefix. Conditional unbiasedness of the empirical average gives
\[
       E[\widehat\gamma_i(f)\mid\text{previous records}]
                   =\widehat\gamma_{i-1} M_i(w_i f).
\]
Induction proves unbiasedness for every bounded measurable terminal test against the unnormalized Wilson law.

On two prefixes of length i let \(C_i\) act on functions by substituting the first prefix for the second, and set \(\mathcal C_i=(1-1/S)I+C_i/S\). Conditioning on the previous stage gives
\[
 E[\widehat\gamma_i^{\otimes2}(f)\mid\text{previous records}]
       =\widehat\gamma_{i-1}^{\otimes2}
                    M_i^{\otimes2}\mathcal C_i((w_i\otimes w_i) f).
                                                                    \tag{3}
\]
Indeed two different child indices give independent draws conditional on the previous stage. Coincident indices, a fraction \(1/S\) of the ordered pairs, give the same draw twice. The running squared normalizer cancels the two empirical normalizations. In particular the substitution is made **before** evaluating the two copies of the current potential.

Iterate (3) with final test one. Equivalently choose a subset I of stages by independent inclusion with probability \(1/S\). Generate two independent arrays of fresh Haar groups. At each \(i\in I\) replace the entire current second prefix by the first before collecting the current weights. The first copy retains exactly all its original weights. Define
\[
                \mathcal D(I)=\{f:[s_f,e_f]\cap I\ne\varnothing\}.
\]
Every second-copy face outside \(\mathcal D(I)\) uses just the independent second array. Any earlier prefix replacement occurred strictly before the first group used by that face. Drop the other second-copy weights using \(0<w\le1\). The conditional contribution given I to the iterated expectation is at most
\[
                             Z_h\,Z_h^{\setminus\mathcal D(I)} .   \tag{4}
\]
Here the superscript deletes the designated factors, with all variables still integrated. This does not require independence of descendants of resampled particles. The independence in (4) concerns the two arrays in the second-moment expansion.

## 2. The elementary deletion estimate

Let \(F=\max_i|\mathcal D(\{i\})|\). For any set of replacement couplings \(0\le t_f\le t\), normalized Wilson comparison gives
\[
                Z(\{t_f\})/Z_h\le\prod_f J(t_f)/J(t).              \tag{5}
\]
Indeed the single-link normalized electric multipliers increase with coupling by PA §1, so R552ch (1) applies to the central weights divided by their Haar integrals. Only whole faces of the original periodic torus are in (5). One may undo the spatial gauge fixing before applying it. Take \(t_f=0\) on \(\mathcal D(I)\) and use the original coupling elsewhere. The ratio in (4) after dividing by \(Z_h^2\) is at most \(J(t)^{-F|I|}\). Taking the binomial mean gives (1) with (2).

Here are the counts needed also for the improvement. Let \(n_c=3V-(V-1)=2V+1\) be the off-tree spatial edge count per time. Call a temporal plaquette a tree face if its spatial bond belongs to the fixed spatial tree. Then in these coordinates it contains **only** two temporal links, which belong to the same time level. At a single group i, all spanning magnetic and tree faces together number \(O(m^2)\). Indeed they must use a link from that group or straddle the lexicographic prefix within its slice. The boundary of the prefix has \(O(m^2)\) bonds by inspecting each coordinate line, and the faces are local even after tree fixing.

For the remaining temporal faces, allow \(n_c\) faces on the wrap step. At the processed time j let p be the number of off-tree spatial links with already processed tails on that level. At most \(n_c-p\) nonwrap incoming non-tree faces can still span the group since their upper spatial link must be unprocessed. At most \(p+O(m^2)\) nonwrap outgoing non-tree faces have begun, counting tails in the current group and links whose other endpoint is in the processed set. No other layers can span i. In particular the non-tree faces removed at one stage lie in at most three temporal layers. This proves (2).

## 3. Paying the lost electric faces by spatial scale

Build the common spatial tree as follows. On the **unwrapped** spatial cube of vertices recursively split each side into near halves, leaving singletons alone. Use disjoint intervals of vertices in every split. Join the child trees within each parent by a tree of adjacent child boxes, using one nearest-neighbor edge per child-tree connection. The resulting spatial tree connects the vertices of every box by paths inside that box. Its paths need no torus wrap edges.

For an off-tree spatial edge e that does not wrap, let s be the largest side of its smallest common ancestor box. Then \(s\ge2\), and the tree path between its ends is internal to a box of side at most s. At one depth the ancestor boxes have comparable sizes up to an absolute constant, and \(O(s^2)\) edges per box cross between children. Consequently the number of such edges at a dyadic scale \([s,2s)\) is at most \(C V/s\). Boundedly many tree depths meet one dyadic scale. In particular
\[
   \sum_e(1+\log s_e)\le CV,\qquad
   \#\{e:s_e>B\}\le CV/B                                       \tag{6}
\]
for \(B\ge2\), excluding the \(O(m^2)\) wrap edges.

Consider a removed temporal face f over such an e. There is a deterministic bound
\[
              c(U_f)\le C s^{12}\sum_{g\in\mathcal W_f} c(U_g),   \tag{7}
\]
where the witnesses are only tree faces on that temporal step and spatial faces in the two slices, all in the same spatial box. To verify this, compare the spatial edge with its tree path on each slice. Their difference in chord norm is bounded by a sum of at most \(C s^6\) spatial face chords. The closed walk has length at most \(1+s^3\) and sorting its axes by perpendicular swaps stays inside the ancestor box. Cancel inverse steps after sorting. Each swap changes the product by at most one elementary face chord. Transport the tree path through time one bond at a time, with at most \(s^3\) tree face chords. Triangle inequality bounds the chord of f by the sum of the three lists, including repetitions. Squaring and bounding by the maximum squared chord times the squared list length proves (7) for the distinct witness set. This argument works across the temporal wrap.

Put \(B=\lceil 2+\log(2+t)\rceil\). Mark the following removed faces exceptional.

1. All removed magnetic and tree faces.
2. Removed temporal faces over wrap edges or over bonds with \(s_e>B\).
3. Remaining removed temporal faces whose witness list meets a removed magnetic or tree face, including one removed at **a different stage** of I.

The preceding counts bound the first two classes by \(C|I|(m^2+V/B)\). A single removed witness in the first class is incident to at most \(CB^3\) possible faces of the third class. Indeed each such bond lies at spatial distance \(O(B)\) and has a time step adjacent to the witness. The union of exceptional faces therefore has size
\[
                  E_*\le C|I|(V/B+m^2 B^3).                     \tag{8}
\]
The other removed faces all have retained witnesses. At a scale \([s,2s)\) there are at most \(Cs^3\) possible such faces using a given witness by the same distance bound. Choose \(\delta_s=c_* s^{-18}\), with \(c_*>0\) an absolute sufficiently small constant. Equation (7) and the convergent dyadic sum of \(Cs^{12+3-18}\) give
\[
       \sum_{\text{nonexceptional removed }f}\delta_{s_e} c(U_f)
                      \le \tfrac12\sum_{g\in\mathcal W} c(U_g),    \tag{9}
\]
where \(\mathcal W\) is the union of the retained witnesses used in these estimates. It has at most \(CV|I|\) members by the bound on the number of touched time levels. There is no witness that is itself on the left. This prevents circular comparisons for overlapping deletions.

For an upper bound on the deleted integral, keep coefficient zero on the exceptional faces, restore coefficient \(\delta_{s_e}t\) on the nonexceptional deleted faces, and give every witness coefficient \(t/2\). All other faces retain t. By (9) the modified action is pointwise no greater than the deleted action. Thus (5) applies to the upper integral. The fixed-scale price estimates are
\[
 \log(1/J(t))\le C\log(2+t),\quad
 \log[J(t/2)/J(t)]\le C,\quad
 \log[J(\delta_s t)/J(t)]\le C(1+\log s).
\]
These follow by integration against the Haar price density giving \(J(u)\asymp(1+u)^{-3/2}\). By (6), (8) and the bound on \(|\mathcal W|\),
\[
 \log\frac{Z_h^{\setminus\mathcal D(I)}}{Z_h}
        \le C|I|[ V+m^2\log^4(2+t) ].                           \tag{10}
\]
The comparison is deterministic for every coincidence set I. Insert it in (4) and average over I to prove (1).

## 4. Statistical interpretation and application to the moving cut

Let \(\epsilon\in(0,1/4]\). With \(S\ge 32nD/\epsilon^2\) the relative variance in (1) is at most \(\epsilon^2/16\) by \(e^x-1\le2x\) for \(0\le x\le1\). One estimate misses relative error \(\epsilon\) with probability at most \(1/16\). Two such estimates at m and \(2m\) give, except on an event of probability at most \(1/8\),
\[
  \frac{\widehat Z_{2m}}{\widehat Z_m^2}
       \frac{(1-\epsilon)^2}{1+\epsilon}
    \le H\le
  \frac{\widehat Z_{2m}}{\widehat Z_m^2}
       \frac{(1+\epsilon)^2}{1-\epsilon}.                          \tag{11}
\]
Use independent replications and medians for a smaller failure probability. This is a statement in exact real arithmetic with independent random choices. For a directed decision at finite precision one must also enclose weight evaluation, selection probabilities and the reported ratio. The constant in (1) is asymptotic. For an explicit conservative bound one can always count F and use (2). Alternatively, for (9) one can list the witnesses and actual multiplicities, choose the largest common \(c_*\le1\) giving each witness coefficient at most \(1/2\) with the squared list lengths, and use the products in (5). A uniform price for every I can be obtained by charging at each single index its entire list of witness fees, its exceptional and regular bond fees, and the worst-case deletion fees of **all** nearby small bonds implicated by a missing witness at that index. Summing these prices over I overcounts overlaps in the safe direction.

Let \(\widehat\mu\) be the final weighted empirical probability. For every event E on complete records, unbiasedness of the unnormalized integral gives
\[
 |E\widehat\mu(E)-\mu(E)|
    =|E[(1-\widehat Z_h/Z_h)\widehat\mu(E)]|
    \le \tfrac12\sqrt{\operatorname{Var}(\widehat Z_h/Z_h)}.
\]
For the final inequality subtract \(1/2\) from the random probability inside the centered expectation. Thus a **single** weighted selection, averaged over the algorithm, is within this total variation error of one ordinary Wilson sample. This gives no conditional total variation estimate on a discrete empirical law relative to continuous Haar. Use independent runs for independent starts. For example two draws for the bounded probability in PB or PD, each with total variation error at most \(\xi\), cost at most \(4\xi\) additive error on twice the probability, by coupling the two starts separately. The error bound is uniform in the duration and the subsequent protocol.

For PD use the same tree also on pinned endpoint slices. Put each endpoint into tree gauge by its own determined gauge. For each assigned bit the Haar transforms of the interior links preserve the physical pinned amplitudes. The endpoint magnetic factors are unchanged. In the final electric layer over a tree bond, both spatial links are one, even when the assignment changes. Thus do not include that bit in the span of a tree face. All other changes in the group order are just deletions of fixed tree links. Incoming and outgoing counts per cylinder now give at most \(2(2V+1)+O(m^2)\) spanning faces for a paired index, with \(O(m^2)\) tree or magnetic exceptions. The same holds at the last bit, where only non-tree faces need it.

The deleted weights used in PD (6) are full faces of the corresponding original rings with labels fixed by the member of the pair. On unordering the endpoints one may undo all the gauges. The deterministic witnesses (7) pass through the assigned upper slice in either closure. Equations (8)–(10) for one index therefore apply to each deleted integral in PD (6), including the case \(G_k\) which deletes only crossing faces. Thus PD (1), (7) and (8) can all use D of (1) in place of \(J^{-F}\) with these coordinates and order. The returns now cost at most \(\exp(O(V))\) times a polynomial in m and the inverse tolerances, including the preparation of approximate starts by the independent procedure above.

The particle estimate (11) itself has no requirement of successful pairing changes. Conversely a lower bound from PB at modest work could suffice without resolving each of the two partition functions to small relative error. Neither the present work bound nor the price of a deleted interface controls the sign of the difference \(Z_{2m}-(17/18)Z_m^2\) at matched physical coupling.
