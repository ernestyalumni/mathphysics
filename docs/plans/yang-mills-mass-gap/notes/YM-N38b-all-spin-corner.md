# YM-N38b/c. All-spin Wilson angle estimates on the ordinary three-face corner

## Result

On the graph of YM-N35B, arbitrary positive spatial endpoint weights and the true untruncated Wilson temporal kernel give the N35C all-pin, all-functions comparison at q=1/2 at the following first passing tested strides. The stride counts elementary time steps. The ring must accommodate the pin, terminal slice and two ancestors.

| Temporal beta | 0 | .1 | .5 | 1 | 1.5 | 2 | 2.3898 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Arbitrary spatial weight, N38b | 1 | 1 | 1 | 1 | 1 | 2 | 64 |
| Arbitrary spatial weight, radial floor N38c | 1 | 1 | 1 | 1 | 1 | 2 | 4 |
| Electric-only, N38b | 1 | 1 | 1 | 1 | 1 | 2 | 2 |

A smaller unresolved stride records a failure of the sufficient test. These bounds are independent of ring period at this fixed geometry.

## Labels

Paper derivation and directed finite arithmetic, pending independent family audit. The weak angle at a physical stride in increasing spatial volume remains open.

## Evidence

Use the six-path spin basis and tilted-row TV lemma in YM-N38. With b=beta, x=b/2, write z(b)=integral exp(b tau) dHaar. Probability Haar is the reference. On an edge the convolution of exp(b tau)/z(b) has eigenvalues a_n=I_(n+1)(b)/I_1(b). To see the normalization directly integrate with the Weyl density 2 sin²(theta)/pi and chi_n=sin((n+1)theta)/sin(theta). Obtain the character coefficient I_n-I_(n+2)=2(n+1)I_(n+1)/b by the positive Bessel series or one integration by parts. Divide by the dimension n+1 and the zeroth coefficient z=2I_1/b. In the positive series for the ratio, (k+1)!/(n+k+1)! <= 1/(n+1)! term by term yields a_n<=x^n/(n+1)!. Markov convolution gives a_n<=1 as well. At b=0 use the continuous limits.

**Sharpened spin feature bound.** Gauge fix any spanning tree of the reduced K4 and contract its unit 3j tensors along that tree. An invariant unit tensor with an exposed irreducible leg of dimension d has reduced squared matrix I/d by Schur. Joining two such tensors along one exposed leg gives squared norm 1/d by the partial trace. Renormalizing by sqrt(d) produces another invariant unit tensor on all exposed legs. This induction allows edges of spin zero and treats two endpoints of an uncontracted chord as separate exposed legs. After the tree contraction, Cauchy–Schwarz with the three chord unitary matrices costs sqrt(d) per chord. Including the initial edge sqrt(d) factors shows |f_s| <= product of the three chord dimensions for every spanning tree. Use the minimum of its square and the N38 all-edge product bound.

**All-spin envelope.** With path lengths l=1,1,1,2,2,2, sum the squared feature bounds times product a_n^(d l) over nonconstant colorings. This gives |D^d(x,y)-1|<=e_d for the purely electric kernel. Absolute uniform convergence follows from factorial decay even before the vertex restrictions. The implementation includes all 1478 nonconstant admissible colorings through n=5. For each of the six possible marked omitted paths insert a tail sum of (n+1) a_n^(d l), n>=6. On its other five paths use the full sums without trivalence constraints. For the marked tail the ratio from term n to n+1 in the factorial majorant is ((n+2)/(n+1))(x/(n+2))^(d l), decreasing and below one in every registered cell. For the included local weights and z, sum the factored positive Bessel series through k=16 and bound its remainder geometrically. Upward rounding on the 10^-14 grid in the reader preserves each omitted- or included-term majorization. Each sign test uses rational arithmetic before display rounding.

**Geometry-specific floor.** Use tree gauge with identity radial field in both arguments. Integrating the three bivalent gauge vertices gives a two-step edge density for each outer pair of the four remaining gauge frames. Its value for relative group element U is

    w(r) = z(b sqrt(2+2r))/z(b)^2,   r=tau(U).

Indeed, convolution integrates the exponential of the dot product with the sum of two unit quaternions. The three radial kernels conditional on the central frame define three independent site frames, each an independent central one-link noise translated by the root frame. Their normalized product integrates to one. Therefore D is the radial expectation of the product of the three w(r_ij). Pointwise 1/z(b)^6<=D<=[z(2b)/z(b)^2]^3.

A stronger lower bound averages the logarithms. Put t=(1+r)/2 and F(t)=z(2b sqrt(t)). In the positive series F=sum c_k t^k, (k+1)c_(k+1)/c_k=b²/(k+2). Thus (log F)' is the mean of b²/(k+2) under weights proportional to c_k t^k. Its derivative with respect to log t is the covariance with k, which is nonpositive. Concavity down to t=0 implies log F(t)>=t log F(1). Given the root, E r_ij is a_1² times the trace tau of a fixed endpoint group product: each independent translated site frame supplies the fundamental mean a_1 times the identity, also for inverse orientation. Consequently E t>= (1-a_1²)/2 for each of the three edges. Jensen, which needs no independence between the three r_ij, gives

    D >= z(b)^(-6) z(2b)^[3(1-a_1²)/2].

Using the larger of this floor and 1-e_1, and the smaller of 1+e_1 and the chord upper above, yields one-step m,M. Put v=(M-m)/(M+m). For arbitrary spatial potentials an adjacent conditional on either directed segment is an endpoint tilt of D, including the pin and long return. The d-step transition on each side is a product of d such Markov transitions. The N38 bounded-eigenfunction argument therefore gives centered K1<=v^(2d) I and the claimed q sign at 3v^(2d)<=1. For electric-only one may also use e_d directly on the powered kernel. The one-step density floor and upper persist under powers by Markov normalization. The interacting bound at beta=2.3898 has v<=.838734192, the Jensen floor is at least .232127263, and the electric-only d=2 direct e_2 is at most .044866443. For beta=2 the arbitrary-weight v<=.599383852, exceeding the one-step test threshold.

The primary results, independent-source status and exact commands are in ledger/evidence/YM-N38/. Design and source of N38 itself precede the runs at d53952c68; the external dependency master pin is 365c97ce9. In that evidence directory run python3 -B corner.py, python3 -B all_spin.py and python3 -B radial.py, in that order. Captured standard output is in control.txt, all-spin-control.txt and radial-control.txt respectively. All three finished on a bounded CPU; no GPU was used. The full interacting 47-state reciprocal pencil and a larger spatial geometry remain uncomputed.
