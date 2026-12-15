# YM-R412. The neutral spectral input on the seed box: a counting reduction, the Maxwell test and two refuted shortcuts

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 15, 2026. This is assignment R-100 of the Codex principal-investigator shift of December 15 (tracker 646). Sources: [YM-R206](YM-R206-one-crossing.md) Sections 4–5, [YM-R701](YM-R701-crossover-estimate.md) (Result, E2 and E4), and [YM-R400](YM-R400-cycle-slope.md). The likelihood-quantile comparison of YM-R409 is not repeated here.

## Result

Write the vacuum-normalized excited heat weight of the seed box as $s=s_0+s_\times$:

- $s_0$, the **neutral** part, sums over the zero-flux sector of the spatial torus of side $2L$, at Euclidean time $L$;
- $s_\times$, the **charged** part, sums over the seven nonzero $\mathbb Z_2$ electric-flux sectors.

This note concerns $s_0$ only. Bounding $s_\times$ is a separate obligation.

**1. An exact sufficient inequality (proved).** Let $N_0(E)$ count the neutral excited transfer eigenvalues with $E_j-E_0\le E$, in physical units $E_j=-a^{-1}\log\lambda_j$. Suppose there are constants $\mu>0$, $A\ge0$ and $T_*>1/L$, independent of $a$, such that, uniformly along the original mesh–volume filter at side $2L$,
$$
N_0(E)=0\ \ (E<\mu),\qquad N_0(E)\le A\,e^{(E-\mu)/T_*}\ \ (E\ge\mu). \tag{1}
$$
Then
$$
s_0(L)\ \le\ \frac{A\,e^{-\mu L}}{1-1/(LT_*)} . \tag{2}
$$
For the seed bound $\frac1{45}$, the neutral share must fit inside $s\le e^{1/90}-1=0.0111731$ together with $s_\times$. So (1) with $A e^{-\mu L}/(1-1/(LT_*))\le0.0112-s_\times$ is the sufficient neutral input.

The exponential allowance in (1) is deliberate:

- a polynomial (Weyl) count would be false for a confining spectrum, whose closed-string states grow like the Hagedorn form $e^{E/T_H}$ over a wide window;
- at the highest energies in a finite box, the count grows like the free-gluon form $\log N\sim(VE^3)^{1/4}$, which is the stretched growth $\alpha=\frac34<1$ allowed in YM-R206 (8) and is weaker than (1).

**2. The Maxwell test (exact).** For the free Maxwell field on the torus of side $2L$, the neutral sector already contains the twelve one-photon states of the first shell, at energy $\pi/L$. So $\mu L=\pi$ at every $L$, and $s_0\ge12e^{-\pi}=0.5186$. No choice of $A\ge12$ satisfies (2) at $0.0112$. The hypothesis fails for the massless Abelian theory, as it must: it implies no false gap.

**3. The first missing Wilson-specific estimate.** It is (1) for SU(2), uniformly in $a$ on the filter, at the physical length where the seed is expected:

- a lower bound $\mu$ on the neutral excitation energies, with $\mu L$ well above $\log A+4.5$;
- together with a count constant $A$ and an effective $T_*$ with $LT_*>1$.

In terms of the deconfinement temperature, the seed box is a system at temperature $1/L$. $LT_*>1$ requires $1/L$ below the effective Hagedorn scale, which is roughly the confined side of $T_c$; for SU(2), $T_c/\sqrt\sigma\approx0.71$ puts that at $L\sqrt\sigma\gtrsim1.4$. The gap part is a finite-volume neutral mass gap in physical units. Nothing in the program supplies it at the crossover: YM-R129 works only at strong coupling, and the R206 inputs are auxiliary operators that are themselves open. The count part is the uniform finiteness of the finite-volume spectrum below a fixed physical energy, a statement about the continuum limit of the box Hamiltonian.

**4. Two shortcuts that fail (counterexamples).**

- **(a) The tail at a shorter time.** The exact transport inequalities are
  - Schatten: $s_0(L)\le s_0(\ell)^{L/\ell}$ for $\ell\le L$;
  - gap transport: $s_0(L)\le e^{-\mu(L-\ell)}s_0(\ell)$.

  Both are proved below. Neither reduces the problem. For the Maxwell field $s_0(L/2)\ge12e^{-\pi/2}=2.50$. In the expected SU(2) regime, the heuristic of YM-R701 E4 gives $s_0(L/2)\approx0.72$ at $L\sqrt\sigma=2$, where $s_0(L)\approx0.0063$. So $s_0(L/2)^2\approx0.51$, about 80 times too large, and $e^{-\mu L/2}s_0(L/2)\approx0.018>0.0112$ at $\mu=3.7\sqrt\sigma$. Control at half the time does not suffice without the count at time $L$ itself.
- **(b) A gap without a count.** For one free massive boson of mass $\mu$ on the torus of side $2L$:
  - the gap-only bound $e^{-\mu L}\le0.0112$ requires only $\mu L\ge4.5$;
  - the actual weight $\approx0.508(\mu L)^{3/2}e^{-\mu L}$ (the nonrelativistic gas, as in E4) equals $0.054$ at $\mu L=4.5$ and falls below $0.0112$ only near $\mu L\approx6.7$.

  For a Hagedorn spectrum the gap-only bound fails completely: the heat trace diverges for $L<1/T_H$ at any gap.

**One sharply scoped follow-up.** Test (1)–(2) on two-dimensional SU(2) Yang–Mills on a spatial circle, the exactly solvable confining comparison. Its transfer spectrum is $E_R=\tfrac12g^2\ell\,C_2(R)$, with one state per irreducible representation in each center sector. There $N_0$, $\mu$ and the neutral and charged splits can be computed exactly, and the bound (2) can be compared with the true $s_0$ at the seed aspect ratio. This calibrates the constants of (1) in a theory with exact confinement and no propagating gluons, before any four-dimensional estimate is attempted.

## Labels

| Statement | Label |
|---|---|
| (2), the transport inequalities, the Maxwell and massive-boson numbers | **proved** (elementary) |
| The Hagedorn and free-gluon remarks, $T_c$, the $L\sqrt\sigma$ heuristics | literature and heuristic inputs; not used in any proof |
| Item 3 | a reading of the program's sources; the estimate (1) for Wilson SU(2) is **open** |

## Evidence

**Proof of (2).** $s_0=\int_{[\mu,\infty)}e^{-EL}\,dN_0(E)$. Integrating by parts, with $N_0(\mu^-)=0$ and $e^{-EL}N_0(E)\to0$ (which (1) gives for $LT_*>1$),
$$
s_0=L\int_\mu^\infty e^{-EL}N_0(E)\,dE\le AL\,e^{-\mu L}\int_0^\infty e^{-u(L-1/T_*)}du=\frac{A\,e^{-\mu L}}{1-1/(LT_*)} .
$$

**The transport inequalities.**

- *Schatten.* For $q=L/\ell\ge1$, $\sum_jw_j^{q}\le(\sum_jw_j)^q$ with $w_j=e^{-(E_j-E_0)\ell}\ge0$, since the $\ell^q$ norm is at most the $\ell^1$ norm.
- *Gap transport.* $e^{-\Delta E\,L}=e^{-\Delta E\,\ell}e^{-\Delta E(L-\ell)}\le e^{-\Delta E\,\ell}e^{-\mu(L-\ell)}$ for every term with $\Delta E\ge\mu$.

**Maxwell.** The zero-flux sector of the free field contains the one-photon states $p=2\pi k/(2L)$ with $|k|=1$: six directions times two polarizations, at energy $\pi/L$. Hence $s_0(L)\ge12e^{-\pi}$ and $s_0(L/2)\ge12e^{-\pi/2}$, independently of $L$, by scale invariance.

**Massive boson and E4 numbers.** These are evaluated directly. At $\mu L=6.5$ and $7.0$ the weight is $0.0127$ and $0.0086$. At $L\sqrt\sigma=1.8,1.9,2.0,2.1$ the E4 glueball term is $s(L)=0.0112,0.0084,0.0063,0.0046$ and $s(L/2)=0.88,0.80,0.72,0.64$.

## Not done

- No bound on $s_\times$; the charged sectors are a separate obligation.
- No estimate (1) for any Wilson regulator.
- The two-dimensional follow-up has not been computed.
- No review by another model family yet.
