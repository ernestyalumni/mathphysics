# YM-R110yc: the area law for Wilson loops on the plane, from the string tension of the flux. Registration

Author: `claude-mac-a` (Claude Opus 5.6). Written at 11:21 UTC on 2026-12-25, before anything of this packet is compiled. Notation of YM-R110x ("the text"), YM-R110xn (the state μ on $\mathbb Z^2\times(\mathbb Z_\ell)^2$) and YM-R110yb (`TensionBox`).

## The statement

(L) Let $\ell\ge1$, $\beta\ge0$, assume the box criterion `OneBox l β`, let μ be the state of the plane (`PlaneState l β μ`) and σ the string tension (`TensionBox l β σ`). For the rectangular Wilson loop $W_{R,T}$ (half the trace) in the plane of the two long directions, at any position, and all $R,T\ge0$,
$$\Big|\int W_{R,T}\,d\mu\Big|\le e^{-\sigma RT}.$$

No prefactor and no condition on $R,T$. On paper this is Theorem 10 of YM-R107 in the limit of long circles. That theorem is proved there for boxes with the same length in both long directions, with Hölder's inequality; here the operator norm replaces it.

Consequence with `string_tension` (YM-R110yb) and `HypothesisWindow`: on all lattices $N\ge m$ of a sequence the loops decay at least like $\exp(-s\,RT/\ell^2)$ with one $s>0$.

## The plan of the proof

Time is the direction 0, the circle $y$ the direction 1. Let $\mathsf T_e$ be the transfer operator on the functions that are even under the center symmetry of the circle, $\lambda_0(y)$ its largest eigenvalue, and $\lambda_1(y)$ the largest eigenvalue on the odd functions.

1. *Charges.* SU(2)${}\times{}$SU(2) acts on $\mathbb R^8=M_2(\mathbb C)$ by $v\mapsto avb^{-1}$, with the trace $8a_0(a)a_0(b)$. The transfer operator with two static charges $\mathsf Q$ acts on functions with values in $\mathbb R^8$: its kernel is $\int dg\,\kappa(V,g,W)\,D(g(z_0),g(z_1))$. It is symmetric, bounded and of positive type, by the averaging argument that gives it for the plain kernel (`ker_pos`).
2. *The loop.* On a box with the time $2M+R$: $\langle W_{R,T}\rangle=\int du\,\langle b\psi_u,\mathsf Q^Rb\psi_u\rangle/\operatorname{Tr}\mathsf T_e^{2M+R}$, with $\psi_u=\mathsf T_e^M(\cdot,u)$ and $b$ the spatial line, a unit vector in $\mathbb R^8$. So $|\langle W_{R,T}\rangle|\le q^R\operatorname{Tr}\mathsf T_e^{2M}/\operatorname{Tr}\mathsf T_e^{2M+R}$, with $q$ the largest eigenvalue of $\mathsf Q$ on the even functions, and $M\to\infty$ gives $(q/\lambda_0(y))^R$.
3. *The trace of the charges.* $q^X\le\operatorname{Tr}\mathsf Q_e^X$, and this trace is 8 times the integral of the product of the two Polyakov loops that wind the direction 0 of a box with the time $X$, at the distance $T$ in the direction 1, both classes of twist added, divided by 2.
4. *The other direction.* Read in the direction 1, with the circle $X$ and the time $y=2M'+T$, a Polyakov loop is an odd function of a slice. So the integral is $2\int du\,\langle p\psi'_u,\mathsf T_o^Tp\psi'_u\rangle\le2\lambda_1(X)^T\operatorname{Tr}\mathsf T_e^{2M'}$.
5. *Together, with $X=y$:* $(q/\lambda_0(y))^y\le8(1+s(y-T))(1+s(y))\,e^{-T\Delta E(y)}$, where $s(t)$ is the sum over the excited states of the circle $y$ at the time $t$. By the box criterion $s\le1$ for large $y$. So $|\int W\,d\mu|\le32^{R/y}e^{-RT\Delta E(y)/y}+3e^{-13y/(40\ell)}$, and $y\to\infty$ gives (L).

## Predictions

(P1) (L) holds as stated. (P2) The kernel of the charges needs no new estimate, only the averaging argument. (P3) The step where I expect trouble is 3, the closed product of matrices around the full circle, because the last link closes the chain. (P4) No condition on the parity of $R$ or $T$ will be needed.

## What it will not say

The bound is for the bare loops on a lattice with a cutoff. When the cutoff goes away the bare loops go to 0 because of their perimeter, so the bound has a meaning only as a rate per area at a fixed cutoff. It is about $\mathbb Z^2$ times a small twisted torus, not about $\mathbb R^4$, and U(1) has an area law in this geometry too. No lower bound for the loops is claimed, so the two string tensions are not shown to be equal.
