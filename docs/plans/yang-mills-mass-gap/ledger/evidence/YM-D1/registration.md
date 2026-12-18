# YM-D1 registration: the layer recursion for all functions in Gaussian models

Claude Fable 5.2 (tracker name `claude-fable52-d1`), December 18, 2026. Assigned by the acting PI. Written and committed before the programs exist and before any number below is computed.

## Claims on paper (to appear in the note YM-D1 of this branch)

1. **Reduction.** For a Gaussian law and closed subspaces $H_R\subset H_I,H_{I'}$ of its linear functionals, with $E_\bullet$ the conditional expectations given the generated $\sigma$-algebras, $\lVert(E_I-E_R)(E_{I'}-E_R)\rVert$ on $L^2$ equals the one-particle norm $\varrho=\lVert(P_I-P_R)(P_{I'}-P_R)\rVert$, the largest canonical correlation (theorem of Gebelein, conditionally on $H_R$). Hence the layer recursion of YM-AXP (Lemma 2, Proposition 4, Corollary 5) holds for all functions, with $\varrho_s$ the one-particle canonical correlation of the two end layers of a box given its exterior, and $\Gamma_1=1$, $\Gamma_s=1+(1-\varrho_s)^2\Gamma_{s-1}$.
2. **Scalar control.** For the lattice free scalar field of mass $m\ge0$ with windows that are boxes of sites: $\varrho_s=\sinh\theta_0/\sinh(s\theta_0)\le1/s$, $2\cosh\theta_0=2+m^2+\lambda_\perp$, $\lambda_\perp$ the lowest Dirichlet eigenvalue of the transverse box. Hence $\Phi(B')\ge\prod_i\big[S_2(s'_i)/S_2(s_i)\big]\Phi(B)$ for boxes $B'\subset B$ and all functions.

## Computation 1: exact check on a ring (scalar field)

Ring of $N=8$ sites, precision $-\Delta+m^2$, $m^2\in\{0.01,0.1,1\}$; windows of $s$ consecutive sites; operators on the $n$-fold tensor power of the one-particle space, $n=1,2,3$ (dimensions 8, 64, 512), $\boldsymbol\Phi^{(n)}_s=\sum_y(1-P_{W(y,s)}^{\otimes n})$.

- C1. $\lVert(P_I-P_R)(P_{I'}-P_R)\rVert$ against $\sinh\theta/\sinh(s\theta)$, $2\cosh\theta=2+m^2$, for $s=2,\dots,7$.
- C2. Smallest eigenvalue of $(\boldsymbol\Phi_{s-1}-\boldsymbol\Phi_{s-2})-(1-\varrho_s)^2(\boldsymbol\Phi_s-\boldsymbol\Phi_{s-1})$ for $n=1,2,3$ and $s=2,\dots,7$.
- C3. $\sup(\boldsymbol\Phi_s-\boldsymbol\Phi_{s-1})/\boldsymbol\Phi_s$ for $n=1,2$ against $1/\Gamma_s$ and against $6s/((s+1)(2s+1))$.

**Rule.** If C1 or C2 fails beyond $10^{-9}$, claim 1 or claim 2 is wrong and is withdrawn.

## Computation 2: the gauge free field

Model and method of YM-LEM7 (conjugate gradients, power iteration), torus of side 20. An aligned box of coarse sites with sides $(s;t_1,t_2,t_3)$ has $T=$ all coarse links based in it; its layers are the sets of links based at one value of the first coordinate. $\varrho_s^2$ is the largest eigenvalue of $\Pi_U\Pi_{U'}\Pi_U$ on the fluctuations given the coarse exterior of the box, $U$ and $U'$ the orthogonal complements of the fluctuations that leave the coarse links outside $I=R\setminus L$ and outside $I'=R\setminus L'$ unchanged. Power iteration gives lower bounds.

Boxes: $s=2,3,4$ with transverse sides $(4,4,4)$, $(3,4,4)$, $(3,3,4)$, $(3,3,3)$ (the chain that removes one coarse layer in each direction from the box of the cube $n'=8$), and $s=5,6$ with $(4,4,4)$ for the trend.

**Rule.**

- **Cubic growth, as in the control,** if $(s-1)\varrho_s\le1$ for every computed $s\ge3$. Then (D) holds for all functions with the retained fraction $\prod(1-1/\Gamma_s)$ computed from the measured $\varrho$, and with the constants of YM-AXP as $n'$ grows.
- **A larger power** if $(s-1)\varrho_s>1$ somewhere but $s\varrho_s$ at $s=6$ is at most $1.5$ times its value at $s=3$: growth with the power $2c+1$, $c=\max_s(s-1)\varrho_s$.
- **The recursion fails as a route** if $s\varrho_s$ at $s=6$ exceeds $1.5$ times its value at $s=3$: $\varrho_s$ is then not of order $1/s$ in the range computed, and this is the first inequality that fails.

**Predictions.**

1. C1 and C2 hold in every case.
2. In C3 the supremum for $n=2$ is at least the one for $n=1$ and below $1/\Gamma_s$; for small mass the one-particle value is within ten percent of $1/\Gamma_s$.
3. Gauge field: $\varrho_2$ between $0.3$ and $0.8$ (below one, unlike the control, whose single constraint makes it one); $s\varrho_s$ between $0.6$ and $1.3$ for $s=3,\dots,6$; verdict "cubic growth".
4. $\varrho_s$ changes by less than $15\%$ between the transverse shapes.
5. The resulting bound on the loss for the collar of one fine layer at $n'=8$ is between $0.95$ and $1$, far above the single-plaquette value $0.667$: the recursion is nearly empty at four coarse layers and useful only asymptotically.
