# YM-R552bk. One past channel suffices for arbitrary two-ended tests

## Result

A time difference has vanishing prediction from both ends
if a distant channel on just one end costs sublinear information
in the separation and screens that end in mean. There is
an exact two-cut channel on the fine torus. For the actual
ordinary SU(2) output an unconditional sufficient condition
is that the cycle count of one end times the logarithm of
the inverse noise scale is sublinear. The other end can
have arbitrarily many cycles. Dense physical faces remain open.

## Labels

**Conjectured** for the proof pending review, including R552bj.
**Source-claims** for ordinary Wilson positivity, local history,
symmetries and calendar as in R552ai, R552bf and R552ba.
Only the optional coarse channel uses R552az.

## Evidence

### 1. A bounded test through a single channel

Adopt R552bj `88ff53fa5` Section 1 including integer translations,
\(\mathcal L=\limsup_h\limsup_N\), fixed \(D,k\) at these
returns, \(|U|\le1\), \(w=(1-\tau_{-2})U\).
Write \(P,F\) for the two ends. Let \(Z\) denote additional
data itself in the allowed past, so R552bj applies with
\(Z,F\) as the two ends. We give explicit constructions below.
Suppose \(A_z\) is a probability kernel sampling the past
observation. For all \(|H|\le1\) require
\[
 \left|\mathbb E[wH(P,F)]-
      \mathbb E\left[w\int H(x,F) A_Z(dx)\right]\right|
                                                    \le b .     \tag{1}
\]
Suprema include all allowed \(U\). This costs zero for
\(A_Z=\nu(P\in\cdot\mid Z)\) if \(P\) is conditionally
independent of \((w,F)\) given \(Z\). A mean total variation
error \(\delta\) of \(\nu(P\in\cdot\mid Z,w,F)\) from \(A_Z\)
costs \(4\delta\), with TV equal to half the variation norm.
Only the unfiltered variable needs to be screened.

Use a probability reference \(\pi\) for the sampled data.
Write \(A_z(dx)=r(z,x)\pi(dx)\) and
\(e_a=\int 1_{\{r>e^a\}}r\,d\nu_Z d\pi\), \(a>0\).
Keep only \(r_a=r1_{\{r\le e^a\}}\) in (1), at cost
at most \(2e_a\), even for correlated \(Z,F\).
The new test
\[
           G(z,f)=\int r_a(z,x)H(x,f)\,d\pi(x)
\]
is bounded by one and has nuclear cost at most \(e^{a/2}\)
in the product of the **actual** marginals of \(Z,F\).
Indeed the kernel factors through \(L^2(\pi)\), with
squared Hilbert–Schmidt costs at most \(e^a,1\) since
\(r_a^2\le e^a r\). Expand in an orthonormal basis in
the middle, apply Parseval on both sides and Cauchy–Schwarz
to the sum of the products of norms. This construction
never divides by the joint density of the two ends.
For clarity, the same expansion converges in joint \(L^1\)
and gives the desired pairing even without equivalence.
Almost every section on each side has finite squared norm,
so the two section expansions pair correctly outside the
union of two marginal null sets.

Consequently for \(1\le p\le M\le D/8\),
\[
 \mathcal L\sup_U\|\mathbb E[w\mid P,F]\|_1
 \le \mathcal L(b+2e_a)+2\sqrt{p/(M+1)}
                    +2^{M+1}(2p/D)^p e^{a/2}.                   \tag{2}
\]
Take the dual supremum including moving tests at each regulator.
This is R552bj (2) on \(G\), with the actual joint norm
at most one. If data spaces differ with the regulators the
same proof uses the single-product supremum in its Section 3.
The squared prediction norm in \(L^2\) costs at most twice
the right side since the prediction is bounded by two.

For \(\pi=\nu_P\) and the conditional channel,
\[
                  e_a\le [ I(P;Z)+1/e ]/a .                     \tag{3}
\]
Indeed integrate \(r\log r\) and bound the negative part
by \(1/e\) under probability product measure. More generally
use the mean relative entropy to \(\pi\). Take fixed
\(0<\theta<1/2\), \(M=\lfloor 2^{-4/\theta}D\rfloor\),
\(p=\lceil\theta M\rceil\) and \(a=M\). The last term
in (2) is at most \(2^{1-2M}e^{M/2}\) for large \(D\).
If the returned \(b=o(1)\) and the returned entropy is
\(o(D)\), send \(D\to\infty\), then \(\theta\downarrow0\).
The prediction vanishes. The same conclusion holds with
just \(e_{cD}\to0\) after returns for every fixed \(c>0\).
These statements allow \(D=D_k\to\infty\) or a further
opening limit at fixed \(D\) before increasing it, with
the respective estimates in that order.

### 2. Where to put the two cuts

For the exact fine construction suppose the time interval
containing \(P\) ends at or before \(-L-10D\).
Allow the prescribed one-unit halo and enclose the full
past read region strictly between two fine time slices
both at or before \(-L-8D\), leaving at least two units
between the cones and the cuts. Use aligned times, for
example the near slice at \(-L-9D\) and a far slice
four units before a rounded-down earliest read time.
The entire arc is fixed in time at fixed \(D,k\), with
eventual fit. Take \(Z\) to be all spatial links on both
slices, including the one closing the other way around
the torus.

Condition on these links. Assign temporal links by the
interval they span, and interior spatial links by their
arc. Each fine Wilson plaquette uses links of at most
one open arc in addition to the fixed slices. Haar and
the Boltzmann density therefore factor given \(Z\).
The seeds of the past read region are independent of
the other reads, which are on the complementary arc.
This gives (1) with \(b=0\). A single cut on a periodic
lattice generally has no such factorization.

In R552bj Section 3 the past factor on \(Z\) is now
already a fine function. No past pullback is needed.
The two slices translate together and have ordinary
norm control for their tests. Their spatial extent can
be the whole torus since all strict separations are in
time. The countable shifted Gram argument only needs
eventual time fit of each fixed minor and bounded entries,
even though the number of fine coordinates changes.
Fine and output gauge actions at the two ends can be
averaged separately by disjoint endpoint sets and
equivariance. The same argument works if \(Z\) is
the entire fine input read by the past channel, with
fresh seeds integrated out instead.

An optional reduced \(Z\) is the output collar in R552az
`0bac04101` (4). Put the past data inside its cube,
the whole collar in the allowed past, and both \(w,F\)
in the rest of its fitting window. Conditional on the
collar, resample the cube from its actual conditional
law. Projecting to \(P\) gives (1) with \(b\le4\delta_W\)
by convexity and projection of TV. R552ba pays the
calendar under the hypotheses there. The entropy needed
here is between the **observed part** \(P\) and the collar,
which may be separated by a large interior buffer.
Small conditional dependence across a collar by itself
does not bound this entropy.

### 3. Actual output with a sparse cycle set

Take \(P\) to be all links in a prescribed past graph.
Subobservations follow by enlarging to the graph.
Use each underlying positive link once, recovering its
reverse by inversion. Let \(m,v,c\) be its edge, vertex
and component counts, and \(r_*=m-v+c\).
Assume disjoint endpoint sets and the margins of Section 2.
In the dual test, average \(H\) over independent past vertex
gauges, keeping the future fixed. This does not change
the original expectation by invariance and the unobserved
extension of those gauges. One may do this **before** (1).
Choose a rooted spanning tree in each component. By the
unique successive gauge with identity at the roots making
each tree link identity, the averaged test is a bounded
function of the \(r_*\) transported nontree links and \(F\).
Residual conjugations cause no problem. This deals with
arbitrary joint tests of the raw data.

Use the two fine slices above. Given them, further condition
inside the past arc on the last predictors and all tree
outputs. In the conditional mixture the nontree outputs
have independent rotated central noise before the tree
gauge, by R552ai Section 1 and R552bf Section 4.
Tree transports are fixed left and right multipliers.
For \(\rho=\beta(N,p_{\rm per},k+1)\,{\rm kernel.penalty}\),
one noise density relative to Haar is bounded by
\[
 C_\rho=(3\pi^3/8)e^{1/2}(1+|\rho|)^{3/2}.                      \tag{4}
\]
Indeed use SU(2) as the unit quaternions with scalar
coordinate \(\cos t\) and angular probability
\((2/\pi)\sin^2 t\,dt\) on \([0,\pi]\). Around the
maximizer use angular radius \(u=(1+|\rho|)^{-1/2}\).
The exponential there is at least \(e^{|\rho|-1/2}\)
and Haar mass at least \(8u^3/(3\pi^3)\) by
\(\sin t\ge 2t/\pi\) for \(0\le t\le1\).
Translations preserve this density bound.

Consequently the reduced channel to product Haar reference
has density at most \(C_\rho^{r_*}\), also after mixing.
Here the reference is on the **transported coordinates**.
Use \(a\ge r_*\log C_\rho\) in (2) with zero tail.
R552ba `638dc9521` Section 2 gives \(|\rho|=O(1+s)\),
\(s=\log(1/a_k)\), uniformly in later cutoffs and fitting
periods of the issued construction. Thus
\[
                     r_*\log(2+s)=o(D)                           \tag{5}
\]
suffices, with no count on the other end. For instance
at \(D\asymp s^2\) any \(O(s)\) independent cycles are
allowed, including a fixed number of loops of arbitrary
fitting lengths with separate or tree-connected supports.
A past forest alone is irrelevant even before the returns
by the gauge average. In that case the future can still
predict at finite distance. Conversely a dense face
of fixed positive physical size has exponentially many
cycles in \(s\) and (5) does not help there.

### 4. What would discriminate the dense case

For each fixed tolerance in information density, separate
one end from its enclosing cuts by a physical buffer.
A positive returned prediction forces, via (2), a positive
probability of a log likelihood of order \(D\) on that
side, provided (1) has vanishing defect. The same test can
be made on the other side by time reversal. Apply this
to gauge-reduced data if convenient. A volume estimate
for a partition function cannot be substituted without
a bound for this particular normalized conditional law.
The rest of R552be still requires the appropriate variance
estimate even when both temporal ends can be handled.

### Checks

Local paper session, variables below denote the matching
program note paths.

```sh
git show 88ff53fa5:$FBJ | sed -n '98,167p'
git show 1eca52d0a:$FAI | head -60
git show 1eca52d0a:$FAI | sed -n '74,88p'
git show 0bac04101:$FAZ | head -105
git show 59f73d514:$FAY | head -55
git show 638dc9521:$FBA | head -86
```

## Not done / not checked

**GAP:** no sublinear information bound for a filled physical
face. No lateral boundary or unconditional variance estimate.
No measurements or inference of a physical spectral gap.

## Resume here

Separate long chains of degree-two vertices from a dense
core. Independent last-step central noises accumulate along
such chains. Check whether loss of their holonomies can
remove a large number of redundant cycles before (5).
