# YM-R117r. Independent review of the finite-center tube theorem

**Verdict — accept with corrections.** Both asserted bounds hold for charged
sectors. Each fails for the vacuum, which the quantifiers in Result 1 and 2
include. The disputed sum-of-squares estimate is valid. It gives the
two-sector floor even for the **sum** of the charged sectors. All flux
estimates below concern a finite periodic lattice at fixed coupling.

## The rectangle

Fix one doubling. Write $a_e=A_e(x)$, $b_e=A_e(D_i x)$,
$Z_a=\sum a_e>0$, $Z_b=\sum b_e>0$, $u=Z_b/Z_a^2=e^{-\kappa}$,
$y=e^\kappa-1$ and assume $0\le\kappa\le1/19$. Assume nonnegative
weights, $b_e\le a_e^2$ and nonnegative real Fourier twists at $x$.
Fourier inversion and the triangle inequality give $a_e\le a_0$, hence
$a_0>0$. Set $\rho_e=a_e/a_0$ and $S=\sum_{e\ne0}\rho_e$. Then

$$
u\le\frac{\sum a_e^2}{Z_a^2}\le\frac{a_0}{Z_a}=\frac1{1+S}.
$$

Consequently $0\le S\le y<1/18$ (use $e^v<1/(1-v)$ for $0<v<1$).
With $H=\sum_{e\ne0}\rho_e^2$ the difference $S^2-H$ is the sum of the
ordered cross terms $\rho_e\rho_f$ for distinct charged indices. In
particular subtracting $H$ permits the lower comparison

$$
\frac{b_0}{a_0^2}\ge u(1+S)^2-H\ge u(1+S)^2-S^2
=u+uS(2-yS)\ge u.
$$

This proves the vacuum comparison in YM-R117, lines 58–68. Keeping $H$ one
line earlier in the total comparison gives $(1+S)^2\le(1+y)(1+H)
\le(1+y)(1+S^2)$, hence $2S\le y(1+S^2)$. In particular

$$
\rho_e\le S\le \frac{y}{1+\sqrt{1-y^2}}\le\frac y2(1+y^2),
\qquad e\ne0.
$$

The small quadratic root follows from $S<1$. The last, familiar bound also
follows directly by substituting $S\le y$ into $2S\le y(1+S^2)$.
For $\kappa=0$ only the vacuum is occupied and $b_0=a_0^2$.
A logarithmic floor uses $\kappa>0$, or a separate zero-sector convention.
