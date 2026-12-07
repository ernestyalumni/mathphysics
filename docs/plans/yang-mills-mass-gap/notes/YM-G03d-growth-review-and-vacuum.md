# YM-G03d. Growing-curvature review, fixed-volume vacuum and rectangular mean

The independent R80 reader re-derived the constants, triangular Haar coordinates, variational gain, projected heat cost and growing-box curvature bound at `a505dfa`. The reader used the written evidence without executing the controls. The author reran the exact finite-group, constant and ray checks. The main cubic finite-temperature bound stands. The new vacuum and rectangular statements below are **Conjectured** under the program convention pending their own review.

## Adjudication of R80

The $M=2L^3+1$ heat factors after gauge projection are essential. Discarding the projection, as allowed only for the weaker first positive floor, loses the near-linear exponent. The local product-Haar claim used for the variational gain concerns the selected traces. The identity gauge transformation on the base layer during the first axial elimination leaves its links available for the planar recursion; the text now says this explicitly. No maximality of the selected nonabelian family is asserted. The older positive floor also applies below $10^4$ at each positive coupling. At $L^3\ge c\log\beta$, original-frame source scaling by $g_0^2=4/\beta$ leaves a nonzero contact-curvature floor. The unscaled coefficient along such sequences and its possible iterated limits remain unidentified.

The full-orientation result at `6510dbb` postdates the reviewed pin. Its two ray eigenvalues obey $(-h_0)/2\le-h_\parallel\le-h_0$ and $-h_0\le-h_\perp\le3(-h_0)/2$ on an isotropic hypercube. This separately sourced result answers the mixed-orientation qualification in R80. The coefficient $-h_0/\beta\to1/2+1/(6L^4)$ on a fixed periodic hypercube still depends on the R83d asymptotic. Multiplying the source functional by the exponential of minus one half of its Hessian quadratic form cancels this contact term in its logarithm at second order. This changes the source functional. It supplies neither an original-source Ward identity nor the separated fourth-order estimate.

## Change of temporal period and the vacuum

For a periodic spatial cube of fixed side $L\ge3$ the gain $M g_*$ and heat loss $M\log H_t$ are per slab. In the original proof replace the number of slabs by any integer $N\ge1$: the Schatten exponent in the interpolation is $2N$, and the derivative is $N\sum_e\operatorname{Tr}(\rho_N C_e)$ with $\rho_N=A^N/\operatorname{Tr}(A^N)$. Thus the cubic temporal-face floor holds at every time extent, for each spatial link by translations and axis permutations of the spatial slice. Purely spatial faces on a nonisotropic four-dimensional box have a different interpretation.

At fixed spatial box and $\beta>0$ the same floor holds for the normalized vacuum expectation of $C_e$. Let $\Lambda=\|A\|>0$ on the physical Hilbert space, where $A=K^{1/2}W^2K^{1/2}$. The compact positive operator $WKW$ has a strictly positive continuous kernel on spatial configurations after gauge averaging. Its leading eigenfunction is unique and physical; its nonzero eigenvalues with multiplicities agree with those of $A$ by the two factorizations. Hence $\rho_N$ tends in trace norm to the one-dimensional vacuum projector. For the unbounded insertion, use the stronger domination
$$
 0\le\rho_N\le A/\Lambda,\qquad
 \operatorname{Tr}(A C_e)<\infty .
$$
The first follows on each eigenvalue from $\operatorname{Tr} A^N\ge\Lambda^N$. For the second, $A\le\|W\|^2 K$ as quadratic forms, and the one-link Casimir trace with $K$ is finite by factorial decay of the Wilson character coefficients on the fixed finite graph. The form trace is understood by positive spectral truncations of $C_e$. Consequently $\operatorname{Tr}\rho_N[C_e\mathbf 1_{C_e>R}]$ is at most $\Lambda^{-1}\operatorname{Tr} A[C_e\mathbf 1_{C_e>R}]\to0$ uniformly in $N$. The same domination passes to the vacuum projector. Truncate first, use trace norm, then remove the truncation. This proves $\lim_N\operatorname{Tr}(\rho_N C_e)=\langle\Omega,C_e\Omega\rangle$ and transfers both finite-$N$ bounds to the fixed-volume vacuum. No volume-uniform convergence rate in $N$ is used or obtained.

## Rectangular spatial slices

For a periodic spatial rectangle with all three extents at least three, write $V=L_1L_2L_3$, $E=3V$, $M=2V+1$ and $k=2V-2$. The same axial recursion has $2(L_1-1)L_2L_3$ opened words, $L_2L_3-1$ wrapping tree words and $L_2L_3-1$ planar words. Source equivalence is needed only for a per-direction claim. R80's bound $E/k\le3/2$ is arithmetically reversed; the usable uniform upper bound for $V\ge27$ is $81/52$.

In the notation of the growth note set $D_s=16-2\log c_0+2\log C_1+3\log4$ and $D_t=D_s-15$. The spatial secant gives $\beta(1-\bar m)\le D_s+3\log\beta/V$ for the average of all spatial plaquettes and the one-link secant gives $\beta(1-r)\le D_t$. Positivity of $1-m_p$ gives a bound on the average over the selected faces by $(E/k)(1-\bar m)$. Consequently take
$$
 \lambda_R=\frac{\beta}{4D_t+(E/k)(D_s+3\log\beta/V)}.
$$
Then $\lambda_R k^{-1}\sum_{p\in S}(1-r^4m_p)\le1$. The variational and projected heat bounds give
$$
 \frac1E\sum_e\operatorname{Tr}(\rho_N C_e)
     \ge b\lambda_R^{1-3/M}\qquad(\beta\ge10^4)
$$
with the same $b$ as before. Indeed the denominator is maximized at the smallest permitted $V$; its upper bound at $\beta=10^4$ is $81.893$, giving $\lambda_R>122$ there, and the lower envelope $\beta/[4D_t+(81/52)(D_s+3\log\beta/27)]$ increases thereafter. The previous heat threshold at 100 suffices. At fixed rectangle the same mean bound passes to the vacuum by the preceding trace argument. This controls the direction average and therefore at least one direction. It gives no individual lower bound for each direction of an arbitrarily anisotropic spatial slice; four-dimensional axis exchanges and the all-ray conclusion still require their stated geometric symmetries.

These consequences concern original local electric curvature. A transfer gap in physical units, a running-volume Wilson limit and a counterterm-corrected Ward identity remain separate questions.
