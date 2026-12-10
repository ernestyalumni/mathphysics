# YM-G03e. Gaussian original-frame contact law for spread marks on growing open boxes

**Conjectured** pending independent review, using the simultaneous open-box density comparison at `2bc36cf`. **Reproduced** for the finite rotation second moment and a two-site projection fixture.

On the open $L$-box let $b_p\in\mathbb R^3$ be a real array of original-frame right plaquette marks with $\sum_p|b_p|^2\le B^2$. Insert $\exp(i b_p\cdot\sigma/\sqrt\beta)$. In the growing-box regime $\eta=L^9(\log\beta)^{3/2}/\sqrt\beta\ll1$, the normalized marked Wilson integral satisfies
$$
 \frac{Z_\beta(b/\sqrt\beta)}{Z_\beta(0)}
 =\mathbb E_R\exp[-\tfrac12\|(I-P_B\otimes I_3)Rb\|^2]+O_B(\eta).
$$
Here $P_B$ is the open real curl projection and $R_v$ are independent Haar color rotations, shared by all marks based at $v$. The error is uniform over these arrays and boxes. There is no harmonic critical field on this contractible box.

## 1. Uniform tilt on the existing chart

Use the common good set $\Omega$ of the growing-box response note and write $b_*^2=C L^5\log\beta/\beta$ for its upper bound on the squared radius of each chord logarithm. On $\Omega$, with $F_p=(Da)_p$, the plaquette imaginary vector $u_p$ satisfies $|u_p-F_p|\le C b_*^2$ and $1-x_p\le C b_*^2$. Independent vertex gauge averaging supplies the original-frame rotations as in the fixed-period all-source note. The real marked log-weight differs from
$$
 -\tfrac12\|b\|^2\ \pm\ \sum_p\langle\sqrt\beta F_p,(Rb)_p\rangle
$$
by $O_B(\eta)$ uniformly on this set. The cosine expansion contributes at most $C(b_*^2 B^2+B^4/\beta)$. For the sine expansion the geometric error is at most $C\sqrt\beta b_*^2\sum_p|b_p|\le C B\sqrt\beta L^2 b_*^2$. The sine remainder is bounded by $CB^3/\sqrt\beta$. Each error is at most $C_B\eta$.

The conditional densities on $\Omega$ differ by a factor between $e^{-C\eta}$ and $e^{C\eta}$. At every fixed rotation array the Gaussian exponential linear test above has bounded first and second moments, since $P_B$ is a projection and its source norm is at most $B$. The lost Gaussian tail is negligible by Cauchy–Schwarz. On the complement in the Wilson law, the tilt is bounded above by $\beta S/4+C_B$ using $|u_p|^2\le2(1-x_p)$ and Young's inequality. This complement implies $S>T=A L^4\log\beta/\beta$. Integrating $e^{-3\beta S/4}$ there and dividing by the partition lower bound in the growing-box note gives at most $O_B(\beta^{-10})$ by increasing its absolute $A$ if needed. Hence the tilted integral is controlled on both sides, and the Gaussian integral on the full chord space gives the claimed projection formula. This argument treats finite arrays of real marks. The distributional description below refers to the resulting real-parameter Gaussian characteristic functional.

## 2. Independent vertex frames and a contact functional

Write $B_v$ for the matrix whose six rows are the marked color vectors at $v$, extending missing faces by zero. Put $b_{\max}=\max_v\|B_v\|_{\rm F}$. For $Q_R=\|(I-P_B\otimes I_3)Rb\|^2$ the diagonal vertex blocks are deterministic, because rotation preserves all pairwise color products at the common base. The cross term for two vertices $v<w$ is, up to sign, twice the trace of the relative rotation with $B_v^T(P_B)_{vw}B_w$. Cross terms from different unordered pairs are uncorrelated, since some vertex appears only once. Haar's rotation second moment gives
$$
 \mathbb E Q_R=\sum_v\operatorname{Tr}\{B_v^T[I-(P_B)_{vv}]B_v\},\qquad
 \operatorname{Var}Q_R=\tfrac43\sum_{v<w}\|B_v^T (P_B)_{vw}B_w\|_{\rm F}^2
 \le8 b_{\max}^2 B^2 .
$$
For the inequality use $\sum_v\|(P_B)_{vw}\|_{\rm F}^2=\operatorname{Tr}(P_B)_{ww}\le6$. Both $Q_R$ and its mean are nonnegative. The second derivative of $e^{-x/2}$ is at most $1/4$ there, giving an absolute difference between $\mathbb E e^{-Q_R/2}$ and $e^{-\mathbb E Q_R/2}$ at most $\operatorname{Var}Q_R/8$.

Suppose all nonzero marks have depth at least $h$. The open-projector boundary estimate in the companion gives $\|(P_B)_{vv}-P(0)\|\le C h^{-4}$. Therefore
$$
 \frac{Z_\beta(b/\sqrt\beta)}{Z_\beta(0)}
 =\exp[-\tfrac12\sum_v\operatorname{Tr}(B_v^T K B_v)]
     + O_B(\eta+b_{\max}^2+h^{-4}),\qquad K=I-P(0).
$$
For $B_v=L^{-2}\phi(v/L)$ with a fixed smooth six-by-three profile compactly supported in the interior of the unit four-cube, the exponent converges by Riemann summation. With $L\to\infty$ and $\eta\to0$ the limit is the Gaussian white-noise characteristic functional with local covariance matrix $K$ on the six types of forward plaquette and identity on color:
$$
 \exp[-\tfrac12\int\operatorname{Tr}(\phi(x)^T K\phi(x))\,d^4x].
$$
The covariance is called white noise here because the limiting quadratic form pairs the two test arrays at the same point. The two eigenvalues of $K$ are $1/2\mp2t_\infty$, approximately 0.2844374 and 0.7155626 from the periodic-source Fourier integral. Finite lists of test profiles follow by taking their real linear combinations. The statement is convergence of source values to this functional, without assuming the finite noncommuting multi-mark functional is a classical random field.

For instance $L=\lfloor\beta^{1/32}\rfloor$ is admissible. On logarithmically running physical lattices a box of this size has $\delta L\to0$. A contact functional at this scale does not settle the source identity at fixed physical distance. In the same microscopic regime the separately rescaled energy covariance has the positive $r^{-8}$ profile of the growing-box response note.

## Reproduction

Run `python3 source_frames.py` in the G03e evidence directory. The 24 proper signed coordinate rotations reproduce the quadratic Haar contraction on vector matrix coefficients. The fixture also checks its exact two-vertex variance with a nontrivial rational curl-like projection.
