# YM-R534b. Preregister a weighted residual continuation

The original unweighted gate has two stops at \(n=8\) and two
stops at \(n=12\). In particular the radius-five coefficient norm
is \(19001830808911/17592186044416>1\). Do not reinterpret
those results as passing. On the already frozen \(n=12,R=5\)
receipt, test the exact diagonally weighted row norm
\[
 \|A\|_v =\max_i \frac1{v_i}
                 \sum_{r,j}|A_{r,ij}| v_j,\qquad v_i>0.
\]
This is submultiplicative by entrywise convolution. The constant
coefficient trace bound of 45 holds in this norm by applying
the same diagonal similarity to every factor.

On this receipt take the nonnegative absolute-coefficient matrix
\(K_{ij}=\sum_r|E_{r,ij}|\). Generate one positive integer
weight vector by 80 iterations of \(I+K\) on the all-ones vector,
normalizing at each step by the smallest component and rounding
the final vector nearest after multiplication by \(2^{20}\).
Use the receipt's common dyadic scale in \(K\).
The numerical weight generator supplies no bound. Every verified
norm numerator and denominator is computed exactly in two
independent residual reconstructions. Use the same \(r_0<1\)
Neumann criterion and replace all unweighted symbol norms by
\(\|\cdot\|_v\) in the sign comparison. Predict that the weighted
radius-five gate passes. Retain any miss.

If no signed interval is obtained and resources allow, make the
bounded additional \(14^4\) inverse-FFT candidate with radii five
and six and the same grid \(2^{44}\).
For each candidate first apply the original unweighted test.
The radius-six weighted test may be used as a separate result
if required, with the same fixed weight algorithm. Use row-batched
FFT generation and streaming receipt emission on disk.
Predict the unweighted radius-six comparison passes, but make
no prediction that the full interval excludes zero. Preserve the
distinction between a residual gate and a certified signed value.

No source of uncertainty is relaxed in either continuation.
Use fresh claims on the same single niced desktop CPU and no
changes to the previously generated candidate receipts.
