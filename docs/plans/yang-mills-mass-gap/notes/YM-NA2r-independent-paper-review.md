# Independent paper review of YM-NA2

Reviewed Claude's `YM-NA2-correction-sign.md` at `fc41b05d02369ee64a6d12e8a5186bfcd341db2d`. All NA2 line numbers below refer to that pin. **Verdict: accept with corrections for the finite-mesh perturbative calculation. Reject the three reported first-order split slopes as slopes of the maximal correlation, and reject the essential-supremum inference.** The archived numbers retain their **computed** label. The cancellation below is independently derived on paper within the Gaussian expansion. Applying that expansion to the physical Wilson angle remains **conjectured**.

## Proposition 2 (lines 9–12, 63–68, 88, 146)

**Accept for a fixed linear witness or a normalized trace before extremization.** At fixed leading Gaussian pins write a linear plaquette as $s=m+HX$, with centered interior field $X$ of covariance $D$ and $V=HDH^*$. Adding $\lambda\kappa |s|^4$ to the action changes the covariance of $X$ at first order by
\[
 -\kappa DH^*\{8(V+mm^*)+4\operatorname{tr}(V+mm^*)I\}HD .
\]
This follows by two Gaussian integrations by parts. Averaging over the leading exterior law gives $E(V+mm^*)=vI$ by total covariance and color symmetry. On the infinite isotropic four-dimensional Maxwell lattice, the covariance of the linear plaquette field at nonzero momentum is a rank-three projection on six two-form components. Integrating its trace and using lattice symmetry gives $v=3/6$ per color in the normalization of the note. This is a free-field identity. Summing over plaquettes gives $D(\sum H^*H)D=D$ in the fixed gauge. The averaged variation thus scales the entire free covariance. Its contribution to a normalized linear correlation vanishes. The color factor before cancellation is proportional to the number of colors plus two, giving the stated ratio $5/3$ for three components versus one. A change of quartic action at this order contributes no first-order mixing vertex.

Specify identical smooth conjugation-invariant plaquette actions with the same quadratic normalization and expansion about the same vacuum when claiming action independence. The argument cancels the averaged quartic insertion as a matrix in the linear problem. It does not commute pin averaging with the choice of an extremizing vector.

An independent example isolates that distinction. Start with three independent standard Gaussians $P_i$ and tilt by $\exp(-\lambda\sum P_i^4)$ for $\lambda\ge0$. Pin $b=(P_1+P_2)/\sqrt2$, put $U=(P_1-P_2)/\sqrt2$, $W=P_3$, and take the linear pair $U,U+W$. The conditional quartic in $U$ is $U^4/2+3b^2 U^2$ up to a constant. The variances of $U,W$ have right derivatives $-6(1+b^2),-12$. The correlation starts at $1/\sqrt2$ and has derivative $3(1-b^2)/(2\sqrt2)$. It averages to zero over free pins. With two independent copies the two base correlations coincide. The stronger of these two witnesses has mean right slope $E\max(Z_1,Z_2)=E|Z_1-Z_2|/2>0$, where the $Z_i$ are the two centered slopes. This example refutes the inference from the averaged cancellation to an optimized degenerate coefficient. The optimized U(1) Wilson value itself remains open.

## Typical pins and spectral degeneracy (lines 9–28, 49–56, 92–112, 121–138, 144–146)

**Accept the trace statement. Correct the strict signs and the space used for the first derivative.** Put $t=\beta^{-1/2}$. In a Hermitian pencil $A(t)v=\rho(t)B(t)v$ with $B(0)=I$, let $P$ project onto the exact isolated eigenspace for $\rho_0$. The slopes are the eigenvalues of $PW_1P$, $W_j=A_j-\rho_0B_j$, with subscripts denoting power-series coefficients. The stated color tensor times a skew spatial matrix is symmetric and traceless. Its top eigenvalue is nonnegative, strictly positive precisely when the projected matrix is nonzero. A single spatial mode has zero slope for all three colors. On an exact spatial doublet the off-diagonal blocks are a cross-product matrix and its transpose, so the top slope is the length of its three-vector. A nonzero projected Gaussian variance suffices for a strictly positive mean. The archived doublet corner pair in `ledger/evidence/YM-NA2/pair/pins-n2-h1-e3-lastbuild.txt` has variance 0.0006828003. The Gaussian mean length $2\sqrt{2/\pi}\sqrt{0.0006828003}$ is consistent with its reported 0.041883. This supports the formal pair sign on that mesh.

| Split, in NA2 table order | Free spatial levels from the archived split file | Consequence at fixed mesh |
|---|---|---|
| [2,1,1,1], (2,1) | 0.1748378389, 0.1706075881 twice | Top spatial mode simple. Its first-order slope is zero. |
| [2,1,1,1], (3,1) | 0.2281060108 twice, 0.2280786615 | Use the top doublet alone. The printed +0.04356 uses all three. |
| [2,2,2,2], (2,1) | 0.2702667398 twice, 0.2644632281 | Use the top doublet alone. The printed +0.04234 uses all three. |

The records are lines 4–13 of `split-n2-h1-2111.txt`, `split-n3-h1-2111.txt` and `split-n2-h1-2222.txt` under `ledger/evidence/YM-NA2/split/`. In `Rust/exact-transfer/examples/ym_na2_correction_sign.rs`, lines 914–915 and 975–989 distinguish exact levels numerically for the second-order terms. Lines 991–1004, 2039 and 2072–2099 instead build the first-order statistic on all three spatial levels. For a two-level check, add an off-diagonal $tk$ to $\operatorname{diag}(r,r-d)$, $d>0$. The top level moves by $t^2 k^2/d+O(t^4)$, while the top eigenvalue of the full off-diagonal coefficient is $|k|$. A joint limit with closing level spacings would require a separate scaling theorem.

Keep +0.01895, +0.02385 and +0.02588 as the author's computed averages across the three spatial levels and colors. The free values next to them are also averages. The 0.18090193 at line 100 is a second-order coefficient for the first split's top spatial level. None of these numbers by itself gives the ordered second-order coefficient.

For a check on the norm term, write $S=(\rho_0-A_0)^{-1}$ on the orthogonal complement of $P$, extended by zero on $P$. Solving the complementary equation at first order and taking the trace on $P$ gives the sum of second coefficients
\[
 \operatorname{tr}P(W_2+W_1 S W_1)P
 -\operatorname{tr}[(PB_1P)(PW_1P)] .
\]
The sign and trace structure agree with the norm subtraction at lines 983–989 of the Rust source. An ordered branch uses the eigenspace selected at first order and may require a second diagonalization there. Averaging its coefficient under a changing pin law also requires accounting for the first-order change of that law if its first-order contribution is nonzero. The cube estimates at NA2 line 138 use scaling from a pair and remain estimates. Positive shifts of a correlation correspond to negative shifts of its complementary gate.

## Proposition 3 and the BI criterion (lines 59, 144, 195, 201)

**Accept the quadratic observation conditionally. Reject the conclusion about BI and the asserted absence of an expansion.** For a fixed branch or trace with a genuine quadratic coefficient on the Gaussian pin support, positive expectation of its quadratic part implies a direction on that support where it is positive. Scaling that direction exceeds any fixed threshold on an open set of positive Gaussian measure. Turning a formal coefficient into a statement on the actual shift requires convergence of the pin law and control of the perturbative remainder on enough of that set. One also needs a justification for the specific ordered branch. The reported means are computed traces. Fixed-mesh arguments do not supply estimates in the ordered physical limits.

`YM-R552bi-overlapping-blocks.md`, lines 137–151, allows a uniform additive cost for bounded tests whose mean tends to zero under the actual collar law. The size of the excess matters. For an explicit control, let the pin $b$ be standard normal and conditionally take balanced signs $X,Y$ with correlation
\[
 r_t(b)=r_0+(1-r_0)t^2b^2/(1+t^2b^2),\qquad 0<r_0<1.
\]
This law is realized by flipping $X$ with probability $(1-r_t(b))/2$ to obtain $Y$. For tests in $[0,1]$, covariance is at most $r_t(b)(\operatorname{Var}a+\operatorname{Var}b)/2$. BI therefore holds with fixed angle $r_0$ and cost $(r_t(b)-r_0)/4$, of mean at most $(1-r_0)t^2/4$. Every fixed coefficient threshold is exceeded on a set of positive limiting probability, and the essential supremum of the conditional angles is one for every $t>0$. BI still holds. This counterexample concerns the logic of the proposed necessity. It supplies no estimate for the physical Wilson collar.

## Scope and disposition

Retain the averaged cancellation and the reported trace statistics with their qualifiers. Correct the split column and reopen the ordered U(1) sign and the BI question before using this packet downstream. I read the archived spectra and inspected the indicated Rust expressions. I did not rerun production, reproduce the Monte Carlo or quadrature, audit the full Wick and cluster transport implementations, establish tree-gauge Laplace remainders, or verify the sibling CROSS and star results. The actual-law bound at physical scale remains open.
