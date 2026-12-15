# YM-R449. Sharpen the ordinary transfer lift with one or more electric twists

## Result

Resolving electric flux at time \(t\) and \(2t\) always improves or preserves the lower endpoint for the ordinary purity at time \(2t\). A single electric twist already gives a two-block version. There is no twist-average return factor. This can be combined with the usual four-dimensional ordinary rectangular lift using the same maximum input side. It is a separate comparator for the complete electric and magnetic twist method of YM-R447.

Status: author derivation with a same-family analytic check. A cross-family audit and a finite exact comparison are pending. No accuracy for input partition ratios at weak coupling is assumed.

## Sector-resolved estimate

Let \(T\) be a positive trace-class transfer and fix decomposition into finitely many orthogonal, \(T\)-invariant blocks \(H_e\). On each block define
\[
 A_e=\operatorname{Tr}_{H_e}T^t,\qquad
 B_e=\operatorname{Tr}_{H_e}T^{2t},\qquad
 C_e=\operatorname{Tr}_{H_e}T^{4t},\qquad
 A=\sum_eA_e,\quad B=\sum_eB_e.
\]
Set \(F(a,b)=\max\{0,\ b^2-(a^2-b)^2/2,\ b^3/a^2\}\), with \(F(0,0)=0\). Applying the R21 collision inequality within each block gives the middle entry. Interpolation \(\|u\|_2\le\|u\|_1^{1/3}\|u\|_4^{2/3}\) on the block eigenvalues \(u=\lambda^t\) gives the last entry. Squaring the trace gives the ordinary purity estimate
\[
 \frac{\operatorname{Tr}T^{4t}}{(\operatorname{Tr}T^{2t})^2}
       \ \ge\ \frac{\sum_e F(A_e,B_e)}{B^2}.                    \tag{1}
\]
Every term is rational for rational data. The middle term is exact when a block has at most two positive eigenvalues, including when it is the only positive term in the maximum.

The estimate is monotone under refinement of any block. For a block with subblocks \(a_e,b_e\), put \(d_e=a_e^2-b_e\ge0\). Its total deficit \(d=(\sum_e a_e)^2-\sum_e b_e\) satisfies
\[
 \tfrac12 d^2
  \ \ge\ \tfrac12\sum_e d_e^2+2\sum_{e<f}a_e^2a_f^2
  \ \ge\ \tfrac12\sum_e d_e^2+2\sum_{e<f}b_eb_f .
\]
Therefore the sum of the middle entries dominates the middle entry of the grouped block. For the last entries use Jensen on \(x^3\) with weights \(a_e/\sum a_e\) and values \(b_e/a_e\), ignoring zero blocks. The sum of the maxima dominates each of those sums and zero. In particular the resolved collision estimate dominates the unrefined collision estimate even if the scalar comparison also uses interpolation.

As a simple transfer example, take normalized weights proportional to \((44,3,3)\) with the first weight even under one involution and the other two odd. The unrefined collision lower bound is \(1-(546/1954)^2/2\). The two-sector bound is exact and equals \((44^4+2\cdot3^4)/1954^2\). The former lies below \(0.961\) and the latter above \(0.981\). The example distinguishes the two certificates at the numerical \(1/45\) threshold and makes no Wilson realizability assertion.

## Wilson inputs and finite-volume consequence

Use the ordinary Wilson transfer \(T\) with zero magnetic twist along a chosen cut. For three commuting center involutions, the eight electric insertions are \(Z_z(t)=\operatorname{Tr}(S^zT^t)\), \(z\in\mathbb F_2^3\). The projector average gives \(A_e=2^{-3}\sum_z(-1)^{e\cdot z}Z_z(t)\), and the same formula with \(2t\) gives \(B_e\). A subgroup yields sums over its coarser charge blocks. One twist \(z\ne0\) requires just the ordinary and twisted partitions at each of the two periods, with block values \((Z_0\pm Z_z)/2\). It uses only Wilson periodic Haar and the seam-to-insertion identity for electric stacks (YM-R171 and YM-R447).

If only normalized twist ratios are available, write \(p_e=A_e/A,\ q_e=B_e/B,\ P=B/A^2\). Then (1) has the equivalent dimensionless lower endpoint
\[
 \sum_e\max\left\{0,\ q_e^2-\tfrac12(p_e^2/P-q_e)^2,\
                                   Pq_e^3/p_e^2\right\} ,
\]
again using zero for a vanishing block. The quantities \(p_e,q_e\) are finite signed Fourier transforms of the measured ratios, and \(P\) is the ordinary purity before doubling. In bounds with uncertain inputs it is often simpler to use (1): with \(A_e\le a_e^+\), \(B_e\ge b_e^-\ge0\), plug \(a_e^+\) and \(b_e^-\) into the two lower entries, with nonnegative deficit, and divide by an independent upper bound on \(B^2\). A known zero block contributes zero. This follows from monotonicity on \(b_e^-\le(a_e^+)^2\), a necessary consistency condition for a nonempty input interval.

For basic boxes with sides in \(\{n,2n\}\), first run (1) on each direction where the period equals \(n\). This gives improved lower bounds for the second doubling of that period with the other sides unchanged. Use these in the ordinary rectangular recurrence, in which \(q=1,\ J=0\) in (3) and (7) of YM-R447. The ordinary cross-axis identity only uses the single untwisted log partition function, has denominator at most one, and propagates the improved base bounds monotonically whenever the domain remains positive. Continue to compare all four possible final cuts or all ordinary cube paths for the desired seed test. The method never requires a magnetic background or replaces the periodic vacuum by a center-projected vacuum. The cube defect dominates the last directional cost as in YM-R168, Section 6.

The required physical scaling remains a cutoff-uniform guarantee for the relevant seed, along the same Wilson trajectory and with bounded physical side. An observed finite-box improvement supplies neither that guarantee nor continuum existence.
