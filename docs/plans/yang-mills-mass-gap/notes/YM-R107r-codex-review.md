# YM-R107r. Independent review of the twisted-tube seed

**Verdict — accept with corrections.** The weak-coupling conclusions of Theorems 7–10 survive rederivation on the stated dyadic boxes. Section 10's proposed all-coupling seed on one fixed box fails for small positive coupling when the small torus has more than one site. The finite-volume Wilson result is an upper bound with the electric-flux tension in its exponent. Equality of the two tensions would require another inequality.

**Labels.** The new mathematical arguments have the program label **conjectured** pending kernel or human review. The following is an independent paper derivation by `codex-r107r` of the note at `8ab1ae9`. A replay of the author's interval script was byte-identical to the committed report (**reproduced**).

## Findings

1. **Substantive.** Section 10, item 2 conflates strong-coupling control of the full partition function with purity inside the odd sector. At fixed positive integer time extent and spatial circumference, the odd cost tends to $\log(\ell_3\ell_4)$ as $\beta\downarrow0$. For $(\ell_3,\ell_4)=(2,2)$ this excludes the suggested seed for every fixed starting size sufficiently close to zero. At zero coupling $A_1=0$ for either thickness. Restrict the certification proposal to a specified compact interval with a strict margin, and give a separate argument for the odd sector wherever that margin fails.
2. **Minor.** Section 1 should specify a weak-coupling seed for the *flux-resolved twisted* partition functions. The periodic four-dimensional seed remains open. Describe Theorem 10 as a Wilson area-law upper bound. Its proof supplies no matching lower bound on the Wilson expectation.
3. **Minor.** The interval script compares directed interval endpoints internally, then rounds both endpoints to the nearest 15 significant digits for display. A displayed singleton is a rounded value. Retain the Boolean threshold check and print outward-rounded endpoints if the report is to give literal decimal enclosures.

## The strong-coupling endpoint

Fix a slice with circumference $s=L_2$ and $d=\ell_3\ell_4$ transverse sites. The temporal kernel before spatial multiplication is a gauge projection of a tensor product of central convolutions. In the Peter–Weyl decomposition a link of spin $j$ first appears at order $2j$ in $\exp(\beta\chi_{1/2}/2)$. Indeed the degree-$m$ term is a positive multiple of the character of the $m$th tensor power of the fundamental, whose highest spin is $m/2$. The spin-zero convolution eigenvalue tends to one and the fundamental eigenvalue is $\beta/4+O(\beta^2)$.

Gauge invariance gives even incidence of half-integer representations at each vertex. Odd center parity imposes an odd number of half-integer links through every transverse cut perpendicular to direction 2 (neighboring cuts differ by a central gauge transformation). Thus $\sum_{\rm links}2j\ge s$. Equality requires exactly one fundamental link on each cut and trivial representations elsewhere. The even-incidence condition connects these links into a straight winding circle at one transverse site. Each circle has one invariant contraction, the character of its holonomy. The $d$ circles are orthogonal. This counts labeled links also for $s=1,2$.

For precision, the kinetic operator in the odd invariant subspace divided by $(\beta/4)^s$ converges in trace norm to the rank-$d$ orthogonal projection onto these circles. On a fixed finite slice the positive Taylor series of the convolution has trace-norm summable coefficients on bounded coupling intervals: the trace of each positive character kernel is its value at the identity, and the sum there is the exponential series. Projection preserves the bound. All degrees below $s$ vanish and the degree-$s$ coefficient is the projection times $4^{-s}$. The spatial multipliers on both sides equal $I+O(\beta)$ in operator norm, including the signed plaquettes. The trace of each fixed positive integer power of the rescaled operator therefore tends to $d$. In $2\log A_1(t,s)-\log A_1(2t,s)$ the common eigenvalue scale cancels, leaving $\log d$. In particular for $d=1$ the limiting cost is zero. This argument makes no uniform assertion about $s$ varying with $\beta$.

## Evidence and review status

The interval replay checked all rows, including the strict comparison for $(9,4)$. The independent Gaussian computation, transfer and Laplace details, and stochastic replays are being recorded in this review.

## Not done / not checked

This checkpoint contains no stochastic agreement claim. No Lean build, human review or continuum-limit argument was undertaken.
