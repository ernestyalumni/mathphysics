# YM-R458. Sharp purity bound from two input periods

Fix a positive transfer and a finite orthogonal decomposition into
invariant blocks. Let \\(A_e=\operatorname{Tr}_e T^s\\),
\\(B_e=\operatorname{Tr}_e T^t\\), and \\(C_e=\operatorname{Tr}_e T^{2t}\\)
at \\(0<s<t\\), with finite traces and total \\(B>0\\).
Set \\(a=t/s>1\\). In a nonzero block form the dimensionless number
\\(Q=B_e/A_e^a\\). It lies in \\((0,1]\\). Let \\(k=\lfloor
Q^{-1/(a-1)}\rfloor\\) and let \\(z\in[0,1]\\) solve
\[
 Q=\frac{k+z^a}{(k+z)^a},\qquad
 G_a(Q)=\frac{k+z^{2a}}{(k+z^a)^2}.                         \tag{1}
\]
Use either adjacent representation at an equality
\\(Q=m^{1-a}\\). Then
\[
 \frac{\operatorname{Tr}T^{2t}}{B^2}
   \ \ge\sum_{e:B_e>0}\left(\frac{B_e}{B}\right)^2
     G_a(B_e/A_e^a).                                      \tag{2}
\]
This is the best universal lower endpoint from the precise two
traces in each listed block among positive compact transfers with
unspecified spectrum. The lower endpoint remains valid for physical
Wilson input. The extremizing spectra need only be abstract transfers.

## Sharpness and intervals

Normalize the eigenvalues in an occupied block to masses
\\(p_i=\lambda_i^s/A_e\\). Their power sums at orders \\(a,2a\\)
are \\(Q,C_e/A_e^{2a}\\). Harremoës, *Joint Range of Rényi
Entropies*, Kybernetika 45 (2009), Theorem 3
(`arXiv:0904.2477`), gives the extremum at a mixture of two
uniform distributions on nested supports of sizes \\(k,k+1\\).
Equivalently use Sakai and Iwata, *Sharp Bounds Between Two Rényi
Entropies of Distinct Positive Orders*, Theorem 1, equation (246)
(`arXiv:1605.00019`). The masses are \\(1/(k+z)\\) repeated
\\(k\\) times and \\(z/(k+z)\\) once. This minimizes
\\(\sum_i p_i^{2a}\\). For an infinite sequence truncate and
normalize its partial mass to one, then pass to the limit in both
power sums and the continuous boundary formula, including at
uniform-support breakpoints. Scale the finite extremizer back by
\\(A_e\\) before taking the \\(s\\)th roots. The blockwise
extremizers can all occur in a single direct sum. Consequently
refinement improves or preserves (2). Every finite nonzero block
included in the sum can be allowed its known dimension at no change
to this bound, since compatibility already requires enough entries
for the extremal support.

For \\(0<z<1\\), the derivative of
\\((k+z^a)/(k+z)^a\\) has the sign of \\(z^{a-1}-1\\).
Writing \\(v=z^a\\), the derivative of
\\((k+v^2)/(k+v)^2\\) has the sign of \\(v-1\\).
Thus \\(G_a\\) increases with \\(Q\\), continuously across
the breakpoints. Under verified input intervals use
\[
 Q_e^- = B_e^-/(A_e^+)^a,\qquad
 w_e^- = \frac{B_e^-}{B_e^-+\sum_{f\ne e}B_f^+}.         \tag{3}
\]
A zero lower mass contributes zero. Bound \\(w_e^-\\) from below
also by \\(B_e^-/B^+\\) when an independent upper bound on the
total is available, by taking the larger lower endpoint. If
\\(Q_e^->1\\) or a total upper bound is below a positive block lower
bound, the interval inputs are inconsistent.

At exact input, (2) dominates each universal lower endpoint using
only these block traces. In particular it dominates R454 and, at
\\(s=t/2\\), R449. The R454 normalized Hölder entry within a block
is \\(Q^{1/(a-1)}\\), so (3) also dominates the corresponding
directed R454 formula with the same trace intervals. Taking a
maximum over valid periods, groupings and methods preserves a
guarantee. The per-block independently minimized interval expression
is generally weaker than a joint optimization using all trace
intervals simultaneously.

## Integer-period enclosure

When \\(s,t\\) are positive integers put
\\(Y=(B_e^-)^s/(A_e^+)^t\\). Determine \\(k\\) by
\\(k^{t-s}Y\le1<(k+1)^{t-s}Y\\). Set \\(z=r^s\\) and bisect
\\(r\in[0,1]\\) using the exact rational sign of
\[
 (k+r^t)^s-Y(k+r^s)^t.
\]
A rational upper endpoint on \\(r\\) gives a rational lower
endpoint on \\(G_a\\) via (1). At \\(s=t/2\\) and \\(k=1\\),
(1) is the R449 collision formula, since two positive eigenvalues
saturate it. No root is needed at an exactly uniform breakpoint.
These are spectral arithmetic bounds. Applying them along a
continuum trajectory still requires cutoff-uniform Wilson trace
bounds in the relevant boxes.
