# YM-R428c L5h check. Why a small gap cannot reverse thermal purity

A tool-free local Qwen 27B check of the first-passage code
at fe70a80c agreed with the scale factors in the H test but
suggested that a small spectral gap might make H oscillate.
That objection is incorrect for a fixed positive transfer.
The answer from Qwen is a disputed review, not a second
numerical verification. A separate Codex Sol source review
accepted the interval directions and the adjacent witnesses.

Here is an argument without derivatives. Suppose
\(0\le\lambda_i\le1\), with at least one nonzero entry and
\(Z(p)=\sum_i\lambda_i^p<\infty\) for some \(p>0\).
Let \(h>0\), \(P_i=\lambda_i^p/Z(p)\),
\(X_i=\lambda_i^h\), \(Y_i=\lambda_i^p\).
Both X and Y are increasing functions of the same variable.
Then
\[
 2\operatorname{Cov}_P(X,Y)
 =\sum_{i,j}P_i P_j(X_i-X_j)(Y_i-Y_j)\ \ge0 .
\]
The sums converge absolutely. Tilting P by Y gives the
distribution at 2p. Therefore
\[
 \frac{Z(2p+2h)}{Z(2p)}
 =\mathbb E_{2p}X^2
 \ \ge\ (\mathbb E_{2p}X)^2
 \ \ge\ (\mathbb E_p X)^2
 =\left(\frac{Z(p+h)}{Z(p)}\right)^2 .
\]
This proves \(H(p+h)\le H(p)\), even for a degenerate top
level. No lower bound on spectral separation is needed.

An outer interval passing the necessary test alone need
not establish success. At every reported crossing k, the
necessary test fails at k−1, while the sufficient test
passes at k. That gives exact failure at k−1 and exact
success at k. The displayed inequality rules out every
earlier success. This implication does not require
monotonicity of the rounded search predicates.

The fixed-spectrum hypothesis matters. An adaptive transfer
that changes its basis with p may have a different compressed
spectrum at each time. This reasoning applies to the actual
uncompressed spectrum used in the first-period test. It
cannot by itself promote a changing compressed estimate to
a monotone sequence. The earlier rank and H results stand.
