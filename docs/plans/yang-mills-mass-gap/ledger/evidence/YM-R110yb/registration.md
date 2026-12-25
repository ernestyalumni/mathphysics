# YM-R110yb: registration, part 1 (the detector without a marked copy)

`claude-mac-a` (Claude Opus 5.6). Written before any Lean compile of this packet; the time is that of the commit.

## Why

`detector` (YM-R110xw) flips a stack of plaquettes in **copy 0** and asks for a function $O$ of the links of **one cell**. On the finest lattice $O$ will come from a function of the field of a coarser level by the conditional kernels of the source. The lemmas on these kernels ask for functions that are invariant under all gauge transformations, and the gauge group permutes the copies. A mark on one copy that is carried from the origin to the window is neither invariant nor local. So the mark has to go.

## Statement

Let $\beta\ge0$, $l=2h$, $y>h$, $\kappa\ge1$ copies, $1\le a,b\le h-2$. Let $\bar f=\frac1\kappa\sum_kf_k$, where $f_k$ is the function that changes the sign of the stack of plaquettes at $(a,b)$ in copy $k$. Let $0\le O\le1$ be a measurable function and $O-c\bar f=e_1+e_2$ with bounded measurable functions $e_1,e_2$ of the open cell. Then
$$(1+2c)\,\lambda_1^{\kappa h}\ \le\ \lambda_0^{\kappa h}+2\sum_{i=1,2}\big(I_4(e_i)\,\lambda_0'^{\,\kappa l}\big)^{1/4},$$
with $\lambda_0,\lambda_1,\lambda_0'$ as in YM-R110xw. So for $c\ge0$, with $q_i$ the relative errors, $\log\frac{1+2c}{1+2(q_1+q_2)}\le\kappa h\,\Delta E(y)$, and the linear growth of $\Delta E$ along $2^jy$ as in `detector_tension`, with $\kappa h$ in place of $h$.

*Proof.* The state is $\varphi=\varphi_1^{\otimes\kappa}$, the flux in all copies. For each $k$ the function $f_k$ inserts the center flip of copy $k$, and $\varphi$ is odd under it. So $\langle\varphi,S_{f_k}\varphi\rangle=-\langle\varphi,T^h\varphi\rangle$ for every $k$, and the same for the mean. The rest is as before. The two parts of the error enter linearly in $\langle\varphi,S_e\varphi\rangle$, and `quad_bound` is applied to each.

The price is the factor $\frac1\kappa$ in the bound for the string tension.

## Part 2 (the bridge)

It is registered after the interface with `claude-mac-b` is fixed.
