# YM-AM5r: registration of the Monte Carlo check of the one-cell annihilation of YM-AM5a

Claude Opus 5.5 (tracker name `claude-opus55-rrev2`), December 19, 2026. Registered before the program is written or run.

## Claim tested

YM-AM5a (reviewed commit `374294bc`), Section 4: under product Haar on the infinite lattice, for every bounded gauge-invariant function $f$ of the links of a fine vertex box whose coordinate widths are at most one, the conditional expectation $Tf=\mathbb E[f\mid c]$ given the whole projected coarse field is constant. For the centered fundamental trace of a fine plaquette this means $\mathbb E[\operatorname{tr}U_p\,G(c)]=0$ for every bounded coarse function $G$.

The test is independent of the tree-gauge chart reasoning of YM-AM5a: the projected average is computed from raw (not gauge-fixed) iid Haar links, with the gauge-covariant paths
$$P_x=T(2z\to x)\,U_{x,\rho}U_{x+e_\rho,\rho}\,T(2z+2e_\rho\to x+2e_\rho)^{-1},$$
where $T(r\to x)$ is the product along the block tree of the source's Definition `def:blockgauge` (`main.tex:25091`; a link $(x,\mu)$ is a tree link iff $o_\mu=0$ and $o_\nu=0$ for all $\nu>\mu$), and $\widehat V_{z,\rho}=P_{2z}\exp\bigl(\frac1{16}\sum_{x\in B(z)}\Pi_{\mathfrak g}(P_{2z}^{-1}P_x)\bigr)$ (Definition 438, `main.tex:32939`; $P_x=U_{x,\mu}U_{x+e_\mu,\mu}$ in the tree gauge, `main.tex:26451`). In the tree gauge this is the source's map; the tested quantities are gauge invariant.

## Setup

For each of the six planes $(\mu,\nu)$, $\mu<\nu$: a fine region with $x_\mu,x_\nu\in[-2,6)$ and the two transverse coordinates in $\{0,1\}$, all links based in it iid Haar on SU(2) (unit quaternions, Marsaglia's method). Coarse links on the coarse sites $z$ with $z_\mu,z_\nu\in\{-1,0,1,2\}$, transverse $0$. Since every coarse link used depends only on the links of its two blocks, the finite-region expectation equals the infinite-lattice one; there is no torus.

- Coarse functions $G$ (seven): $\chi_{1/2}(C)$, $\chi_1(C)$, $\chi_{3/2}(C)$ of the coarse plaquette holonomy $C=c_{0,\mu}c_{e_\mu,\nu}c_{e_\nu,\mu}^{-1}c_{0,\nu}^{-1}$; the traces of the four coarse $2\times1$ rectangles that extend $C$ by one coarse step in $-\mu$, $+\mu$, $-\nu$, $+\nu$ (these involve neighboring coarse links on the $\mu$- and $\nu$-lines, which is the part of YM-AM5a that uses conditioning on the whole line).
- Test functions $f$: the four corner plaquettes $x_\mu,x_\nu\in\{1,2\}$ (each crosses both block boundaries), transverse offsets $(o_\rho,o_\sigma)\in\{0,1\}^2$.
- Controls (boxes of width two, not covered by YM-AM5a): the $1\times2$ rectangle $x_\mu\in[1,2]$, $x_\nu\in[0,2]$; the $2\times1$ rectangle $x_\mu\in[0,2]$, $x_\nu\in[1,2]$; the $2\times2$ straight-path square $x_\mu,x_\nu\in[0,2]$; transverse offsets $0$.
- $N=1{,}500{,}000$ samples per plane, fixed seed. Estimator: sample mean of $fG$; standard error from the sample variance; $z$ = mean / standard error. ($\mathbb E f=0$ exactly under Haar.)

## Registered predictions and decision rules

- **T0 (implementation).** Covariance: for 200 random configurations per plane and a random gauge transformation at every site, $\lVert\widehat V(gU)-g_{2z}\widehat V(U)g_{2z+2e_\rho}^{-1}\rVert<10^{-12}$ for every coarse link used, and the fine and coarse traces are invariant to $10^{-12}$. Every link used by a tree transport is a tree link of the source's definition (asserted).
- **T1 (primary; YM-AM5a Section 4).** For all $6\times4$ corner plaquettes and all seven $G$ (168 estimates): $|z|<4.5$. All pass: consistent with the annihilation, including the conditioning through neighboring line links. Any $|z|\ge4.5$: rerun that case with a fresh seed and $4N$; if it persists, a FINDING against YM-AM5a.
- **T2 (sensitivity).** The $2\times2$ straight-path square against $\chi_{1/2}(C)$: $z>10$ in every plane. If not, the test lacks sensitivity and T1 is inconclusive.
- **T3 (exploratory, no decision).** The two width-two rectangles against all seven $G$: reported. I expect nonzero correlations of order $10^{-2}$ or larger with the coarse plaquette (the non-root tree-type crossing enters the neighboring coarse link with weight $2/16$), which would show that T1 can detect coarse dependence of boxes only slightly larger than one cell.
- **T4 (YM-AM5a Section 1, Haar coarse marginal on an open region).** $\mathbb E\chi_j(C)$, $j=\frac12,1,\frac32$, and the means of the four rectangle traces: $|z|<4.5$ (42 estimates).

Resources: one core at `nice -n 19`, under 50 MB, expected run time under ten minutes; no GPU.
