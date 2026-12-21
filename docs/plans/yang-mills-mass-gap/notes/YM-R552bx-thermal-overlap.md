# YM-R552bx. Longer thermal times by conditional bridge comparison

## Result

In the three-step criterion R552bs it suffices to have
a bounded ground-normalized trace at a positive limiting duration
strictly below **four limiting sample strides** on the same spatial
torus and at the same coupling, together with the original
short-bridge angle. This includes twice the stride. Neither
the full issued-period trace cap nor purity tending to one
alone supplies the shorter cap. Equality for the persistence
implication is open. Neither Wilson estimate is proved here.

## Labels

**Conjectured** pending review. **Source-claims** as in
R552bs `25757c353`. Use the operator and class arguments
of R552bt `687988a55` Sections 1–2 and the conditional
overlap implication of R552bu `8f0d86629` Sections 1–3.
The endpoint obstruction in the separate R552btr review
concerns total variation of the full sampled cycle.

## Evidence

### 1. A comparison on one interval

Use R552bs's actual fine transfer, sample grid, issued
period and cutoff convention. Write \(P\) for the total
duration and suppress the cutoff index except in limits.
Suppose \(S_N(\tau_N)\le C\) eventually at this period,
\(\tau_N\to\tau>0\), for ground-normalized powers at the
same cutoff and spatial geometry. Use the diagonal
reference \(d\mu_N=D_N\,dx\) of R552br `56c18be0c`
Section 2 and write
\[
 k_t(x,y)=K_{N,t}(x,y)/\sqrt{D_N(x)D_N(y)} .
\]
All finite positive times in the formulas are aligned.
Composition against \(\mu_N\) is exact. The integral
operator is a contraction and
\(\int k_t\,d\mu_N^{\otimes2}\le1\).

Consider an interval of three positive pieces of durations
\(a,b,c\), total \(d=a+b+c\), remainder \(e=P-d\).
Write \(x,U,V,y\) for the four successive slice values.
Allow the full interval with \(e=0\) and \(x=y\).
Assume each duration in
\[
       b,\quad P-b,\quad a+b,\quad P-a-b,\quad
       b+c,\quad P-b-c                                          \tag{1}
\]
has limit strictly greater than \(\tau/2\). No such
hypothesis is imposed on \(a,c,e\).

Use the actual exterior distribution and compare the
joint conditional reading \(J\) of \(U,V\) with the
product \(R\) of their conditional marginals at that
same exterior. The likelihood of R552bu (2) is
\[
 r=\frac{dJ}{dR}
  =\frac{k_b(U,V)k_d(x,y)}{k_{b+c}(U,y)k_{a+b}(x,V)} .
\]
The four factors from the reference change cancel.
We claim
\[
     \lim_{\gamma\downarrow0}\limsup_N
                         R\{r<\gamma\}=0 .                      \tag{2}
\]

Take an arbitrary cutoff subsequence. Apply R552bt's
common-space extraction. Its first two sections use
\(2t>\tau\) only for the times \(t\) where strong
Hilbert–Schmidt convergence and strict kernel positivity
are wanted. The operator argument uses convergence at
all positive times in operator norm, and the original
large-time classes can be defined using arbitrarily
long powers on this same fixed spatial slice.
Thus all six kernels in (1) converge strongly in
\(L^2\) of the same product probability space after
extraction. Their limits have identical positive sets
up to null sets, the union of active class squares.

In particular for either \(t=a+b,b+c\), the actual
pair density \(k_t k_{P-t}/S_N(P)\) has uniformly
integrable numerator by strong \(L^2\) convergence
of both factors and Cauchy–Schwarz. The denominator
is at least one. Under \(R\) the pair \((x,V)\) and
the pair \((U,y)\) each retain their own actual law.
Hence the probability that either denominator factor
of \(r\) exceeds \(H\) tends uniformly to zero as
\(H\to\infty\) along the extraction. Indeed the reference
measure of each upper tail is at most \(1/H\).

The pin pair still has its actual law. Thus
\(R\{k_d(x,y)<\epsilon\}\le\epsilon\), using the pin
density \(k_d(x,y)k_e(y,x)/S_N(P)\) and the contraction
bound above. At the root this uses the single diagonal
density \(k_P(x,x)/S_N(P)\) against \(\mu_N\). There
is no diagonal convergence assertion.

On the remaining event, the \(U,V\) subprobability
under \(R\) is bounded above by
\[
            (H^2/\epsilon) k_{P-b}(U,V)\,
                       d\mu_N(U)d\mu_N(V).                      \tag{3}
\]
Indeed, after integrating the other exterior variables,
the full product reading has density against four
independent references
\[
 \frac{k_e(y,x) k_a(x,U) k_{b+c}(U,y)
                    k_{a+b}(x,V) k_c(V,y)}
      {S_N(P) k_d(x,y)} .
\]
Truncate the two long factors and the inverse as stated.
Integrating \(x,y\) now composes the three remaining
kernels over duration \(a+e+c=P-b\). At the root
omit \(k_e\), identify \(x=y\) and integrate the common
pin once. This gives (3) also in that case.

For fixed \(H,\epsilon\), the remaining probability of
\(r<\gamma\) is at most
\[
 \frac{H^2}{\epsilon}
 \int k_{P-b}\,{\bf1}_{k_b<\gamma H^2/\epsilon}\,d\mu_N^{\otimes2}.
\]
This tends to zero in the iterated limit of (2). On the
common space replace the first kernel by its limit in
\(L^1\). The second converges in probability, and its
limit is positive almost everywhere for the finite measure
weighted by the first limit. Explicitly, restrict to the
set where the second limit exceeds \(\eta>0\), use
convergence in probability and absolute continuity there,
then let \(\eta\downarrow0\). Choosing the discarded
probabilities arbitrarily small proves (2) on the
extraction. A failure of (2) would give a subsequence
and thresholds decreasing to zero with probabilities
bounded below, contradicting this argument.

### 2. Interval lengths and the physical conclusion

Take an integer \(k\ge2\) and \(m\ge4k\) sampled slices
with limiting stride \(h_P=P/m\). Assume
\[
                         \tau<2k h_P .                          \tag{4}
\]
In the induction of R552bu use the following wing
length \(s\) in sample steps at a node of length \(n\).
Retain both children of length \(n-s\), as there.

* For \(3k\le n\le m\), use \(s=k\).
* For \(3\le n<3k\), use \(s=1\).
* Stop at \(n=2\).

When \(n\ge k+2\), the six lengths in (1) in sample
steps are \(n-2s,m-n+2s,n-s,m-n+s,n-s,m-n+s\).
For the first rule these are all at least \(k\).
For the second, \(n-2\ge k\) and \(m-n+1\ge k\)
give the same conclusion. Rounding at fixed \(P\)
preserves the strict limiting inequalities.
Hence (2) proves the binary implication R552bu (1)
for every such node, including the root. This argument
allows a longer tree than the balanced one there.
Only finiteness at each fixed period enters the induction.

For \(3\le n\le k+1\) supply R552bu (1) separately.
At \(n=3\) this follows from R552bs's short angle.
The induction then gives the single-pin bounded-test
implication used for propagation in R552bs.

In particular **take \(k=2\)**. No additional binary
test is required. For each sufficiently late fixed period
one may replace R552bs input 1 by the eventual trace
bound with \(0<\tau<4h_P\), leaving input 2 unchanged.
For example \(\tau=2h_P\) now works with the angle.
The trace cap can depend arbitrarily on the period.
The common angle \(0<\rho<1/2\) must still have mean
defect tending to zero through cutoff at each such
period, in the actual pin distribution. Under all
the remaining native hypotheses, R552bs then excludes
\[
                (0,\operatorname{arcosh}(1/(2\rho))/h)
\]
in the returned native energies. Keep cutoff before the
same outer return and the later early-pin and delay limits
of that argument. The result does not assert total
variation convergence of the whole cycle or simplicity
at zero energy.

### 3. Limits of the trace premise

R552btr Section 5 gives the full-period obstruction.
At fixed \(0<\tau<\sigma<P\) take the positive reset
semigroup with one constant mode and
\(\lfloor e^{\sigma n}\rfloor\) modes of energy \(n\).
Then \(S_n(P)\to1\) and \(S_n(2P)/S_n(P)^2\to1\)
while \(S_n(\tau)\to\infty\). This comparison concerns
the full-period scalar controls only.

At \(\tau=4h_P\) we have neither a proof nor a
counterexample to the persistence implication from
the trace and short angle. Strong Hilbert–Schmidt
tail control at the two-stride middle duration no
longer follows here. The product example of R552btr
with energy adjusted to \(\log n/(4h_P)\) satisfies
the lower-tail test (2) at the four-step node. If
only the limiting duration is fixed and the aligned
trace duration approaches from above, even (2) can
fail. See R552cc for both calculations. Failure of
that sufficient likelihood bound leaves the binary
implication distinct.

### Source checks

The local paper session read the feature reference,
operator positivity, likelihood and grid definitions.

```sh
git show 56c18be0c:$FBR | head -100
git show 687988a55:$FBT | sed -n '104,127p'
git show 8f0d86629:$FBU | sed -n '129,155p'
git show 25757c353:$FBS | sed -n '25,41p'
```

## Not done / not checked

**GAP:** the trace bound at the indicated short duration
and the uniform running Wilson angle remain open.
No estimate at equality in (4), numerical run or
unconditional continuum claim.

## Resume here

Check (3) with the single diagonal root and the use of
the two actual pair marginals under the product reading.
For \(k=2\) the first new local case is \(n=4\),
with middle duration two spacings. Extending (4) at
equality needs a substitute for the lower-tail transfer
there.
