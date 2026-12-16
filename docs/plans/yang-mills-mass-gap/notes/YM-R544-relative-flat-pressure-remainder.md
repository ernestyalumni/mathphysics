# YM-R544. Relative control of localized pressure Hessians at flat coarse data

A local gauge-invariant coarse scalar term \(\psi_X\) supported
in a contractible box of diameter \(r\) has a relative Hessian
bound at flat data. Let \(h_X\) be its Hessian norm in unit
link log frames. Gauge the flat local restriction to identity.
Global color symmetry forces the first derivative to vanish,
and differentiating local gauge invariance annihilates
gradients in either Hessian argument.

Subtract from any link direction \(a\) the tree gradient
whose increments agree with \(a\) on a coordinate-ordered
rooted tree. Each remaining nontree coordinate is the
circulation around the loop closed by that tree. Its length
is \(O(r)\). Move the single nontree edge step through the
remaining coordinate segments in the ordered tree path. The
result is one unit-width strip per remaining direction, with
each unit face used at most once and a total of \(O(r)\) faces
inside the box. Cauchy–Schwarz for each resulting face sum,
and then summing the \(O((1+r)^d)\) possible
links, gives
\[
  |\nabla^2\psi_X[a,a]|
      \le C h_X (1+r)^{d+2}\sum_{p\subset X}|d_1 a(p)|^2 .
\]
Undo the local gauge to get the covariant formula, including
flat fields with arbitrary global winding holonomy.

Summing the localized non-Gaussian pressure terms of
R541–R542 gives their \(C\beta^{-1}\) relative estimate
at flat data in the infinite local representation.
At finite periods the same statement controls contractible
terms. The noncontractible terms have absolute row sums
at most \(C\beta^{-1}e^{-c L_{\min}}\), but are not
automatically relative on the constant toron modes.
This is one normalized pressure contribution at the relative
size of [One Cube Estimate, v7, Corollary 663](https://hexagonmath.org/2610.00341v7).
The local gauge and coercivity method in that source should be
credited. Its whole-scale hypothesis remains unverified.

For a curved box, suppose the scalar term written in its
tree gauge has Hessian bound \(h_X\) along the segment of
principal loop logs to identity. This requires the local
log coordinates to be small and the whole segment to lie
in the term's domain. The loop derivatives are bounded by
plaquette variations plus derivatives of the conjugators
times the small comparator plaquettes, as in R516.
The second derivative of a loop has norm bounded by
\(C(\sum_{\ell\ \rm in\ loop}|a_\ell|)^2\). The tree-coordinate
gradient of the scalar vanishes at identity, so its size
at the local representative is bounded by \(h_X\) times
the size of the loop logs. If each plaquette angle is
at most \(\epsilon\), the chain rule then gives, with a fixed
polynomial \(P\) in \(1+r\),
\[
 |\nabla^2\psi_X(W)[a,a]|\le h_X P(1+r)
       \left(\sum_{p\subset X}|\dot W_p|^2
                     +\epsilon\sum_{e\subset X}|a_e|^2\right).
\]
The extra curvature-weighted link term includes the pairing
of a nonzero gradient with the second derivative of the
loop coordinates. This does not give the desired relative
bound at nonflat backgrounds. Independent review is pending.
