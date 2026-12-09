# YM-N14r — Independent review of the zero-flux measurement design

## Independent derivation from the seed definition

Use one spatial volume, coupling and transfer normalization at both periods.
On the physical Hilbert space let the three spatial center flips commute with
the positive self-adjoint transfer operator. Write $A=T^t$ and assume it has
finite positive trace. The joint characters $e\in(\mathbb Z_2)^3$ define
orthogonal projections $P_e$. Set $z_e=\operatorname{Tr}P_e A$,
$Z=\sum_e z_e$, $w_e=z_e/Z$, and
$\pi_e=\operatorname{Tr}(P_e A)^2/z_e^2$ in each occupied sector, with
the square inside the trace. The periodic ratio is exactly
$$
 e^{-\kappa}=\frac{\operatorname{Tr} A^2}{(\operatorname{Tr} A)^2}
 =\sum_e w_e^2\pi_e .
$$
The twists insert the flips, so $r_k=\sum_e(-1)^{k\cdot e}w_e$.
Inversion gives $w_0=(1+3r_1+3r_2+r_3)/8$ by cubic symmetry.
Parseval gives $U=\sum_e w_e^2=(1+3r_1^2+3r_2^2+r_3^2)/8$.
Here the subscripts on the three ratios count twisted axes. Every purity is
at most one, hence $e^{-\kappa}\le U-w_0^2(1-\pi_0)\le U$.

Measure excitation energies relative to the actual zero-sector ground
energy. Count one ground vector separately. For the other states write
$b_j=e^{-t E_j}\le1$, $s=\sum b_j$, $q=\sum b_j^2$. Then
$\pi_0=(1+q)/(1+s)^2$ and $q\le\min(s^2,s)$. A collection of upper
energy bounds assigned injectively to states gives
$\ell=\sum_j e^{-t E'_j}\le s$. For $0\le\ell\le s\le1$,
$(1+s^2)/(1+s)^2$ decreases, so
$\pi_0\le(1+\ell^2)/(1+\ell)^2$. For $s\ge1$,
$\pi_0\le1/(1+s)\le1/2$, which also suffices whenever $\ell\le1$.
For $\ell>1$ one can use $\pi_0\le1/(1+\ell)$.
Defining $F(\ell)$ as minus the log of the applicable purity ceiling gives
$$
 \kappa\ge-\log\!\left[U-w_0^2\left(1-e^{-F(\ell)}\right)\right] .
$$
The final inequality reverses because the negative logarithm decreases.
An incomplete spectrum suffices. Repeated contributions need independently
justified state counts, and an upper count of a degeneracy is unsafe.
