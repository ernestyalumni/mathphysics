# YM-R549. Native normalization and an ordinary coarse-only return reduction

Use the November source at
\(\mathtt{c1bb5a5566b2bad9d593980d470439f815895317}\).
Specialize its Wilson law to SU(2) in the fundamental unitary
representation. Subject to the ordinary curvature and paper
annular inputs of R546, every fixed separated native word can
be replaced in its ordinary fixed-period cutoff reading by
a product of actual coarse-only predictions. The source
bounds give the required polynomial norms of the native
cutoff cylinders. This leaves the physical spectrum of the
coarse-only predictions as a separate problem.

## 1. The native cylinder norm from the issued source bounds

Fix a grade \(d\), reference level \(r=\mathtt{Family.ref}(d)\),
and label coordinates \(v\) at that reference. At any fitting
\(N\ge r\) and period \(p\), let \(T\) be its
\(\mathtt{TransferData}\) and \(x_m\) the coefficient vector
of its level-\(m\) entry at input \(T.\mathtt{terminal}^{-1}v\).
The \(\mathtt{bare\_coord}\) and \(\mathtt{reads}\) fields of
\(\mathtt{TransferData.Based}\) in
\(\mathtt{lean/YM/Source/Insertion.lean}\) give
\(x_N=T.\mathtt{terminal}^{-1}v\) and \(x_r=v\).
The \(\mathtt{front}\) inequality in the same structure is
on the core, namely the vector with the unit coordinate
deleted. Iterating it gives
\[
 \|\operatorname{core}x_N\|_1
   \le \|\operatorname{core}v\|_1
       \prod_{m=r}^{N-1}\big[c_{m+1} b_m^d\big],
\]
where \(b_m\) is the scheduled blocking factor and \(c_{m+1}\)
is the priced \(\mathtt{columns}\) of that step. By
\(\mathtt{Schedule.a\_step}\) the product of the \(b_m^d\)
is \((a_r/a_N)^d\).

The stage \(\mathtt{logCost}\) and \(\mathtt{deep}\) conditions
of \(\mathtt{Calendar.Fits}\) in
\(\mathtt{lean/YM/RG/History.lean}\) give
\(\log c_{m+1}\le J(m+1)^{-2}\log b_m\) and
\(J(m)\to\infty\). Thus for every \(\eta>0\), the product
of the \(c_{m+1}\) is at most \(C_\eta a_N^{-\eta}\).
Indeed split off finitely many factors before
\(J(m+1)^{-2}\le\eta\), and use the log mesh identity
after that point. This bound is uniform in \(p\).

In \(\mathtt{History.lean}\) the threshold is
\(\vartheta_N=\widehat\beta_N^{-1/2}\operatorname{monitor}_N\)
with \(\operatorname{monitor}_N\ge1\) and
\(\widehat\beta_N=\bar\beta+G.\mathtt{slopeConstant}\log(1/a_N)\).
Every fixed grade-two coordinate exponent \(g_{i,2}\)
therefore costs at most \(C(1+\log(1/a_N))^{g_{i,2}/2}\).
The exponent here is the second discrete component of
the frame's grade, and is bounded for a fixed frame.
The finite-stencil polynomial in \(\mathtt{Source/Local.lean}\)
has a coefficient-sum sup bound for each basis vector, since
the unitary representation entries are bounded. Putting the
three factors together with the \(a_N^{-d}\) in
\(\mathtt{initial}\), the core cylinder obeys, for every
\(\varepsilon>0\),
\[
                        \|O^\circ_{N,p}(v)\|_\infty
                                      \le C_\varepsilon a_N^{-2d-\varepsilon}.
                                                                    \tag{1}
\]
This proof needs no norm bound for the inverse terminal map
on its unit coordinate.

By \(\mathtt{Frame.core}\), \(\mathtt{scaled\_unit}\) and
\(\mathtt{SectionData.Sound.unit}\), the difference
\(O_{N,p}(v)-O^\circ_{N,p}(v)\) is a scalar constant.
At fixed \(p\), the one-point Wilson return from
\(\mathtt{FixedPointReturns.fixedPeriod}\) makes the ordinary
expectation of \(O_{N,p}(v)\) bounded along the cutoff.
Use the single point at the origin, which is inside the
period patch, and \(\mathtt{WilsonBridge.moment\_eq}\).
Translation covariance gives the same expectation at the
moving insertion sites. Thus the scalar difference has
absolute value at most a fixed-period constant plus (1).
The full cylinder has the same polynomial bound, with a
fixed-period constant. This also handles words with more
than one insertion; it does not drop each unit component
inside a product. For a single trace time difference one
could instead use exact cancellation of constants as in R545.

## 2. Matching the cutoff geometry and limits

The \(\mathtt{running}\) field of \(\mathtt{History.Selected}\)
at \(m=N\) gives
\(\beta(N,p,N)=B\log(1/a_N)+o(\log(1/a_N))\) with \(B>0\)
for the simple SU(2) group. Its \(\mathtt{starts}\) field
and \(\mathtt{WilsonBridge.law\_eq}\) give the ordinary
source Wilson law. In \(\mathtt{Gauge/MatrixGroup.lean}\),
\(\mathtt{price}=1-\operatorname{Re}\operatorname{Tr}/
\mathtt{repDim}\), so the fundamental SU(2) price agrees
with \(1-\tau\) used in R473/R509. The schedule's
\(\mathtt{side\_four}\) shows that the same fine torus
can use an auxiliary straight factor-two coarse map.
The source's own RG blocking factors may be odd; the
auxiliary observation changes neither the original law
nor its native cutoff sequence.

For each insertion of a fixed separated native word,
choose a local box of radius
\(\lceil A\beta(N,p,N)+D\log(1/a_N)\rceil\), enlarged by
its fixed stencil half width. At fixed physical period
the boxes fit and are disjoint at all sufficiently fine
cutoffs, uniformly for moving points in a compact
separated family. Also their physical widths shrink
to zero and \(\log(1+R)=o(\beta)\). R546 gives the
conditional prediction error with no whole-transverse
restriction. Telescope the product of the finitely many
insertions by replacing one mark at a time. All other
fine marks are outside that box; the already replaced
predictions are measurable in all \(W\). Multiplying
(1) over the finite family and choosing \(D\) sufficiently
large pays the prediction errors. Hence the two ordinary
finite-period readings have difference tending to zero
under the cutoff return. The equality then survives the
native outer return, in precisely that order. It applies
to the grade-four trace tag in R545 and, under the same
inputs, to any fixed finite word or reflected pair.

The predictions are the exact conditional functions of
coarse data in the boxes. This reduction does not assume
that they are fixed bounded functions independent of
cutoff or that the pushed-forward action is again Wilson.
It gives no physical shell exclusion for them. R525
and R528b require a positive bound on those matched
ordinary correlations, including the cutoff and outer
errors, as input. The prepared branch records a paper
comparison and source reading, with no Lean execution
or independent cross-family proof verdict.
