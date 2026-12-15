# YM-R474a. Exact marked Bernstein effects on an open Z2 strip

Use an open row of \(m\) squares, each sharing one edge with the
next. Work in the physical loop basis indexed by bit masks
\(s\in[0,2^m)\), in integer order. The number of boundary edges of
the selected faces is \(e(s)=4|s|-2|\{k:s_k=s_{k+1}=1\}|\).
The electric multiplier on one boundary edge is \(p=1/2\).
The electric square root \(D^{1/2}\) is diagonal with entries
\(2^{-e(s)/2}\). For the spatial plaquette weight ratio \(q\), use
the product over face bits of the symmetric matrix with diagonal
\((1+q)/2\) and off-diagonal \((1-q)/2\). Call this product \(V\).
The ordinary transfer is \(S=D^{1/2}VD^{1/2}\), a positive
contraction with no numerical normalization. The smoothed effect
is \(W=(I+2S)/4\).

Use strips \(m=2,3,4,5\), \(q=1,1/2,3/4\), heat placements
\((d,g)=(1,1),(2,3)\), and counts \(n=1,4,8,16\), in these orders.
The insertion \(A=I+X_0+2X_{m-1}\) flips the indicated basis bit.
Take \(B=S^d A S^g\), with no heat-trace division. For
\(0\le i,j\le n\) define the marked weight by
\[
 w_{ij}=\binom ni\binom nj
     \operatorname{Tr}\big[B^*W^j(I-W)^{n-j}B W^i(I-W)^{n-i}\big].
\]
Store analytic powers exactly over dyadic denominators. The
canonical rows compare their rational values reduced modulo each
of the four primes \(1000000007,1000000009,998244353,1004535809\)
in the listed order. A dyadic value is an integer times the
multiplicative inverse of its denominator in the indicated
field. Emit rows in fixture order, and within one fixture loop
i ascending then j ascending. Each row contains all four
normalized residues in the above order.

    MARK m q d g n i j residue1 residue2 residue3 residue4

The two reducers must agree byte for byte. Require the full
binomial sum to be \(\operatorname{Tr}(B^*B)\) in every prime and
every case. Predict exact symmetry for \(d=g\) and at least one
asymmetric row for \(d\ne g\), at each \(m,q,n\). At \(q=1\), also
check every row against the explicit diagonal-electric transfer
and bit-flip insertion by an independent summation in the
CUDA reducer or a separately frozen scalar control.

The CUDA reader uses the direct positive effect products with
modular matrices. The independent reader derives a binomial
expansion in two directions in mixed power readings of \(W\).
No measurement can be opened before both sources and binaries
are frozen. Target the RTX 3060 and 3070 and one niced Mac CPU,
or one niced desktop CPU if the Mac is held. These are exact
congruence checks of a finite marked contraction, without a
continuum inference or a claim of reconstruction by CRT.
