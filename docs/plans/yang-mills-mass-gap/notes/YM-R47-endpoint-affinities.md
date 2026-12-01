# A positive, all-state purity observable from conditional endpoints

**Conjectured Wilson application. Reproduced finite controls.** For the native Wilson half-slab take even $n\ge2$. Let $A=T^{n/2}$ be the strictly positive symmetric half-period kernel on a compact slice with Haar reference measure. Write $Z=\mathrm{Tr}(A^2)$, $h(x)=A^2(x,x)/Z$, and $p_x(y)=A(x,y)^2/[Z h(x)]$. Draw $X,U$ independently from $h$. The affinity $H(x,u)=\int\sqrt{p_x(y)p_u(y)}\,dy$ is in $[0,1]$. Symmetry and positivity give $H(x,u)=A^2(x,u)/[Z\sqrt{h(x)h(u)}]$. Consequently
$$P=\mathrm{Tr}(A^4)/Z^2=\mathbb E[H^2],\qquad
Q=\mathbb E H,\qquad Q^2\le P\le Q.$$
In particular $- \log Q\le\kappa\le-2\log Q$. The all-state R21 threshold follows from $1-Q\le 1-\exp(-1/90)$. A certified $Q<\exp(-1/45)$ would instead falsify the seed on that box. Estimating a few conditional laws or observing a fit supplies neither decision. Compared with the R13 mutual information test, this quantity also supplies a necessary condition. The loss $1-Q$ is the integral over $y$ of the variance over $X$ of $\sqrt{p_X(y)}$.

## Where a local estimate would enter

Reveal chord coordinates in a fixed tree gauge. At prefix $z$ of length $k-1$, write $a_x(z)$ for its conditional-on-$x$ density and $L_k(x,u,z)$ for one minus the affinity of the two next-coordinate laws at that prefix. Subtract consecutive prefix affinities and telescope. This gives
$$1-Q=\sum_k \mathbb E_{X,U}\int\sqrt{a_X(z)a_U(z)}\,L_k(X,U,z)\,dz
\le \sum_k\mathbb E_{X,U}\int a_X(z)L_k(X,U,z)\,dz.$$
The inequality uses arithmetic–geometric mean and symmetry in the independently drawn starts. The prefix in the upper bound may be generated along with $X$ from one slab. The comparison start $U$ needs an independent equilibrium draw. Evaluating the next-coordinate law at the same prefix under both starts remains the hard operation. Zero-prefix events can be omitted in the exact geometric-weight identity; the original compact finite Wilson density is strictly positive. No uniform bound along the running bare trajectory follows from this identity.

## Trial functions and controls

A positive normalized trial $g$ gives $Q_g=\|Ag\|^2/Z$. For $g=\sqrt h$ this is exactly $Q$. For other trials, $P\ge Q_g^2$ by the top-eigenvalue bound. At fixed $x$ the variance under $g(y)^2dy$ of $A(x,y)/g(y)$ is $A^2(x,x)-(Ag)(x)^2$; dividing by $Z$ and integrating gives $1-Q_g$. In a product of $V$ rank-one sites with single-site squared trial overlap $1-\delta$, $1-Q_g=1-(1-\delta)^V$ even when $P=1$. An intensive per-site trial accuracy is insufficient. The optimal trial has $1-Q_g=1-\lambda_{\max}(A)^2/Z$, which is the nonleading probability mass, distinct from $1-P$.

Exact rational arithmetic checked 24 flat, product, and parity transfers and three product-trial sizes. With four parity bits and weights 3 and 1, every proper prefix has zero loss and the entire affinity loss appears on the last bit. In the independent four-bit case with the same weights the exact loss is $369/625$, while the one-slab upper bound is $4/5$. In the 64-site rank-one control the residual exceeds 98% with true purity one. The controls compare to a separately evaluated fourth matrix trace. The original smooth SU(2) conditional densities and any viable numerical estimator for their prefix affinities remain untested. The Pi routes supplied independent derivations of the variance identity (DeepSeek), the prefix weighting (Kimi), and the trial residual (Neon). [Exact calculation](../ledger/evidence/YM-R47/control.py) · [Registered outputs](../ledger/evidence/YM-R47/controls.tsv).
