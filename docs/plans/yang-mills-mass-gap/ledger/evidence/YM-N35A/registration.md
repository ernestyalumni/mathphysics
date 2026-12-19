# YM-N35A. Exact ordinary-ring binary product certificate validation

Dependency: N35 at e182cd11d, R552bp. This is a finite rational
control for the proposed mean weak-defect computational certificate.

For periods P=12,24,48 and t=P/3, take q=1/2 and independent
binary transitions T_s(x,y)=(1+r^s xy)/2, x,y in {-1,+1}.
The rate lists are [1/2], [3/4], [1/2,1/2,1/2],
[1/2,3/4,1/2]. Pin B=X_0 to all +1. At j=1,2, compute
the actual conditional two-time joint law from the product of three
transition probabilities with times t-j,j,P-t and divide by
T_P(B,B). All quantities must be rational. Never replace the
return by an unconditioned stationary law.

Each fixture uses tags "full" (all coordinates), "none" (constant),
and, for three coordinates, "first" (only coordinate 0).
There are 30 records. For the full terminal space construct K_j
by reverse prediction followed by forward prediction,
K_j(y,y')=sum_x P(x|y)P(y'|x). For tagged K_j use exactly the
joint law of the same ancestors and terminal tag, aggregating y.
The representation in the indicator basis is a row-stochastic
matrix similar to the symmetric marginal-norm operator. In this
product binary case its nonconstant eigenvalues are products of
the single-coordinate eigenvalues. For q=1/2 define M=(1+q)K1-K2,
and analogously the tag matrix.

Independent implementation: use closed single-coordinate
conditional moments or exact joint probabilities and product
spectra; do not inspect the matrix implementation or data.
Output CSV header exactly:
period,t,rates,tag,T1,T2,T12,T121,T122,M2c,M4c,M8c,edge,tag_edge,tail,defect,tag_bound
where rates uses semicolon-separated reduced rational strings
(e.g. 1/2;3/4;1/2), T1=tr(K1), T2=tr(K2),
T12=tr(K1K2), T121=tr(K1K2K1), T122=tr(K1K2K2).
Mmc=tr(M^m)-q^m for m=2,4,8. Edge is the largest centered
M eigenvalue (zero if the centered space is empty); tag_edge
the same for the tag matrix. Tail=tr(K1)-tr(tag K1).
Defect=max(edge-q,0) and tag_bound=max(tag_edge+(1+q)*tail-q,0).
All numeric values other than period,t are Python Fraction canonical
strings (integer when denominator one). Sort by the key, exact match
all fields, and confirm exactly 30 unique records.

Predictions and gates:
- All 30 records match precisely between independent rational implementations.
- Every centered eigenvalue of M is nonnegative; transition rows
  sum one; all marginal masses and normalization denominators are positive.
- Defect <= tag_bound and <= c_m q^(1-m) Mmc at m=2,4,8.
  Full tags have zero tail and exact bound. All fast-only fixtures
  have zero defect (including triple product). Both P=48 fixtures
  containing r=3/4 have positive defect, and the P=48 mixed fixture
  tagged only on its first coordinate has tag_edge<q yet positive defect.
  No strict sign prediction for earlier mixed/slow periods.
- Any failure remains recorded and unresolved. No floating arithmetic
  is needed. This finite exact test does not demonstrate a Wilson
  or continuum estimate. Acquire only after independent reader frozen.
  One nice-19 CPU, no GPU, no large artifact. Preserve CSV and decisions.
