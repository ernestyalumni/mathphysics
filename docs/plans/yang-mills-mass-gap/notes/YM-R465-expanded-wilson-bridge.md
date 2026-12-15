# YM-R465. Expanded local Wilson seam with joint link and sign updates

Use the adjacent seam stages of R461 with weights
\(W_\pm(U)=W_{\rm drop}(U)F_\pm(U)\). In one ensemble keep a
sign label distributed jointly with U, with additional fixed
weight \(e^b\) on the minus sign. If its equilibrium minus
probability is p, then the stage log ratio is
\(\log(Z_-/Z_+)=\log(p/(1-p))-b\). This is an expanded ensemble
specialization of Lyubartsev et al., J. Chem. Phys. 96 (1992),
1776–1783, DOI 10.1063/1.462133. The registered experiment has
two ways of refreshing the label.

In the full-field update draw the minus label with probability
\[
 q=\frac{e^b F_-}{e^b F_-+F_+}.
\]
The label conditional field update uses the existing Wilson
sampler at the chosen endpoint. In the joint local update
condition instead on all links except the R461 disjoint marked
links, and use
\[
 \widehat q=\frac{e^b \widehat F_-}
                  {e^b \widehat F_-+\widehat F_+}.
\]
Then refresh each marked link independently from its Wilson
conditional density at the newly drawn sign. This last step
is required for the joint update. Both transitions preserve the
same joint expanded law. The stored old label, its full-field
posterior q, and the posterior on unmarked links all estimate
the same p. Their single-draw variances are successively
nonincreasing by conditional expectation.

At equilibrium the label switch probability at a refresh
is \(2E[q(1-q)]\) for the full-field rule and
\(2E[\widehat q(1-\widehat q)]\) for the joint rule. Before and
after labels are conditionally independent at a Gibbs refresh,
given the objects held fixed by that refresh. Since
\(\widehat q=E(q\mid\text{unmarked links})\), the increase equals
\(2E[\operatorname{Var}(q\mid\text{unmarked links})]\).
This gives a local algorithm criterion independent of sign counts
in the production trace. The measured chain diagnostics also
depend on autocorrelation and simulator cost. This pilot is
restricted to individual staged factors.
