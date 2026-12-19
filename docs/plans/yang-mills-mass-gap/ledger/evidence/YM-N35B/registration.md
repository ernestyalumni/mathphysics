# YM-N35B. Exact interacting Z2 corner transfer and pinned angles

Dependency N35 e182cd11d and N35A 65954fd7e. This is a registered
finite gauge-transfer control of N35 in a spatial 3D corner with
ordinary periodic time. The spatial graph is the three mutually
orthogonal faces meeting at one vertex, with 7 vertices and 9 edges.
Order edges (0,1),(0,2),(0,3),(1,4),(2,4),(1,5),(3,5),(2,6),(3,6).
Fix the spanning tree consisting of all edges except indices 4,6,8.
Use physical states x=0..7, whose three bits specify signs on these
chords, equivalently the corresponding face signs. The three face
cycles in edge indices are [0,1,3,4], [0,2,5,6], [1,2,7,8].

Set temporal negative/positive ratio z and normalized half-spatial
weight h(state)=w^popcount(state). Construct temporal D by summing
z^m over 64 binary vertex gauges g, g_0=0, with m the number of
edges where representatives x and y differ after applying g to one.
Divide by (1+z)^9, which normalizes each row because y and g are
a bijective parametrization of all 9 link bits. The symmetric
Wilson transfer is T=diag(h) D diag(h), rational. Equivalently,
D_xy=1/8 sum_{S subset {0,1,2}} [(1-z)/(1+z)]^|xor_{i in S} C_i|
                         (-1)^popcount(S & (x xor y)).
This alternative character formula is reserved for the independent reader.

Use (w,z)=(1,1),(3/4,9/16),(1/2,1/4),(1/4,1/16),
(1,1/4),(1,1/16). First four are isotropic, final two are electric-only.
Periods P=9,18, terminal t=P/3. For each b=0..7 pin the early slice.
Construct actual conditional law of (U_j,V) for j=1,2 using
T^(t-j)_(b,x) T^j_(x,y) T^(P-t)_(y,b) / T^P_(b,b)
and then K_j(y,yp)=sum_x P(x|b,y)P(yp|b,x). Let nu(y) be
terminal marginal (identical across j). For q=1/2, M=(1+q)K1-K2.
Primary exact test: qI−M positive semidefinite in the nu-weighted
marginal space, by congruence with diag(nu), checked using exact
rational Schur elimination with zero-pivot cases. Negative or
inconclusive signs do not assert physical failure. Also test PSD
of diag(nu)M, and K2<=K1. Compute first-coordinate-tag matrix
by aggregating y into y&1 (same ancestor x) and the trace tail.

Independent source: use Fourier cycle expression for D and direct
replica formula for K_j from N35 (2), or a separate exact matrix
construction. No reading primary code or raw data. Output table
w,z,period,b,hash,T1,T2,T12,tagT1,tagT2,tail,sign
with exactly 96 unique rows. Hash is lowercase SHA256 of ASCII
comma-joined Fraction canonical strings in this order:
nu[0..7], K1 row-major, K2 row-major, tag K1 row-major,
tag K2 row-major, using integer no denominator when integral,
no spaces or trailing comma. Other fields exact Fraction strings:
T1=tr(K1), T2=tr(K2), T12=tr(K1K2), tagTj=tr(tag Kj),
tail=T1-tagT1, sign="pass" if qI-M is PSD, else "fail".
Primary also verifies direct replica normalized K_j formula:
K_j(y,yp)=nu(yp) * [Z_b/(F(y)F(yp))]
 sum_x A_j(x)T^j(x,y)T^j(x,yp)/H_j(x)
with meanings from N35, independent of its joint-law construction.

Predictions and gates: exact row and matrix-hash agreement throughout,
all transfers and marginals positive, D rows sum one, K_j rows sum one,
self-adjoint in actual marginal metric, M PSD, K2<=K1, tails >=0.
All 16 Haar records (w=z=1) have T1=T2=T12=tagT1=tagT2=1,
tail=0 and pass. No positive or negative sign predicted at other couplings.
Report all sign failures per pin and distinction between isotropic
and electric-only cases. A failed sign is a finite control on the
proposed zero-defect condition, not a statement of gaplessness.
Even zero defects at every pin in this graph would not imply a
continuum bound. Freeze both source readers before acquisition;
one low-priority bounded CPU, no GPU and no large output.
