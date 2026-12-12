# YM-R129r. Independent review of YM-R129: a full SU(2) Wilson seed at strong coupling

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 12, 2026, as assistant researcher to the Codex principal-investigator shift of December 11 (assignment 15). Packet: [tasks/YM-R129r.md](../tasks/YM-R129r.md). Reviewed: [YM-R129](YM-R129-spherical-seed.md) at `e3dacf96` (SHA-256 of the note `6a6d23cd4fe97264edfcb464a59190532749ffe51d6e1fe555878588c111d874`), registered at `b701e252`. The author's program was not used.

## Verdict

**Accept.**

- Every step of the comparison was checked: the projected diagonal, the normalizations and orientations, the rank-one piece, the spherical pairing bound, the Gaussian comparison, the determinant and its monotonicity, and the elimination with its monotonicity in $\beta$.
- The endpoints were recomputed in different arithmetic: exact integers and rationals for the graph and the determinant bound, and binary64 arithmetic rounded upward after every operation for the elimination. All endpoints agree.
- For the full four-dimensional $SU(2)$ Wilson theory with probability Haar measure, on $B=(2,4,4,4)$:
  - the cost $\kappa(2)=2\log Z(B)-\log Z(D)$ is below $\frac1{80}$ for $0\le\beta\le0.326$;
  - it is below $\frac1{45}$ for $0\le\beta\le0.348$.

  This is a strong-coupling lattice theorem; nothing in it concerns the scaling region or the continuum.

## 1. The comparison, step by step

1. *Normalization and orientation.* The weight $\exp[(\beta/2)\sum_p\operatorname{Tr}U_p]$ is the program's $\beta\,a_0$ with $a_0=\frac12\operatorname{Tr}$. For $g$ a unit quaternion $u$, $\frac12\operatorname{Tr}g=u_1$, so the one-link kernel is $e^{\beta u_1}/c(\beta)$ with $c(\beta)=\mathbb E\,e^{\beta u_1}$. In the diagonal $D(X)$, the link convolution evaluated at $g\cdot X$ gives $\operatorname{Tr}(X_eg_wX_e^{-1}g_v^{-1})$. This equals $\operatorname{Tr}(X_e^{-1}g_vX_eg_w^{-1})$, because the trace of an $SU(2)$ element equals that of its inverse; so the orientation convention of a bond does not matter.
2. *The rank-one piece.* The constant is an eigenvector of $K$ with eigenvalue $1$, and $K\ge0$ commutes with the projection $\Pi$ onto it, so $K-\Pi\ge0$. Since $P\Pi=\Pi$, $PKP=\Pi+P(K-\Pi)P\ge\Pi$, and $T=h\,PKP\,h\ge|h\rangle\langle h|$ with $\int h^2=1$. Hence $\lambda_0\ge1$, and $s_1\le\operatorname{Tr}T-1\le\sup_XD(X)-1$, since $\operatorname{Tr}T=\int h^2D$. Constant factors of $T$ cancel in $Z(D)/Z(B)^2$. Then $\kappa(2)=2\log(1+s_2)-\log(1+s_4)\le2s_2\le2s_1^2$.
3. *The spherical pairing.* In the expansion of $\prod_e\exp(\beta\,u_w\cdot O_eu_v)$ with $O_e\in O(4)$, every sphere moment is a positive multiple of a sum over pairings. Every contracted term is a product of traces of words in the $O_e$ and their transposes, each of absolute value at most $4$, the identity value. So $\sup_XD\le Z_s/c(\beta)^{192}$ with the ferromagnetic $Z_s$.
4. *The Gaussian comparison.* The sphere moment of degree $2k$ has denominator $4\cdot6\cdots(2k+2)\ge4^k$, the Gaussian one for covariance $I/4$. The off-diagonal entries of $C=B^{\mathsf T}B-6I$ are nonnegative and its diagonal is removed exactly with $|u_w|=1$, so the comparison is termwise. The Gaussian integral is $\det(I-xC/16)^{-2}$: for each of the four real components, $\mathbb E\,e^{U^{\mathsf T}AU}=\det(I-2\sigma^2A)^{-1/2}$ with $\sigma^2=\frac14$ and $A=\frac x8C$. It converges for $x<16/30$.
5. *The spectrum.* It was verified exactly: $(C-30)(C-10)(C+2)(C+6)=0$ on the $32$ white sites, and the traces $32,0,1920,30720$ of $C^0,\dots,C^3$ give the multiplicities $1,6,15,10$. The Fourier argument of the note gives the same: the positive eigenvalues $6,4,2$ of the full bipartite adjacency, with multiplicities $1,6,15$, square to $36,16,4$.
6. *The scalar bounds.* The bound $c(z)\le e^{z^2/8}$ holds because $2^k\le(k+1)!$. For (3), $c\ge1+\frac x8+\frac{x^2}{192}$ and $\log(1+y)\ge y-\frac{y^2}2$ give $\frac x8-\log c\le x^2\big[-\frac1{192}+\frac12(\frac18+\frac x{192})^2\big]$. At $x=\frac14$ the bracket is $0.0027668<\frac1{360}=0.0027778$.
7. *Monotonicity.* $J$ is nondecreasing on $[0,\frac14]$. The derivative of the logarithm of the determinant factor vanishes at $0$, because $\operatorname{Tr}C=0$, and is itself nondecreasing; the remaining factor increases. In the elimination, each original bond contributes $\beta^2/8$ once, at the removal of its first endpoint, and all other contributions are polynomials with nonnegative coefficients. So $C_*(\beta)-24\beta^2$ is nondecreasing and the bound at an endpoint covers the whole interval.

## 2. Independent arithmetic

The program [`Rust/exact-transfer/examples/ym_r129r_check.rs`](../../../../Rust/exact-transfer/examples/ym_r129r_check.rs) recomputes three things:

- the graph and spectrum, exactly in integers;
- the determinant certificate $2(J-1)^2$ in exact rationals on the grid $\beta=k/1000$;
- the elimination in binary64 arithmetic rounded upward after every operation, starting from a coupling at least $k/1000$, with $24b^2$ replaced by a lower bound and $192b^4/360$ by an upper bound.

The tail bound $e^u-1\le u+u^2/[2(1-u/3)]$ is evaluated in the same directed arithmetic. The author used a fixed $2^{-48}$ grid; this is a different arithmetic. Output: [ledger/evidence/YM-R129r/check.txt](../ledger/evidence/YM-R129r/check.txt).

| Certificate | $\frac1{80}$: largest $\beta$ (bound; next grid point) | $\frac1{45}$: largest $\beta$ (bound; next grid point) | Author |
|---|---|---|---|
| Determinant $J$ | $0.306$ ($0.012181$; $0.012528$) | $0.327$ ($0.021670$; $0.022258$) | $0.306$ ($\le0.012182$), $0.327$ ($\le0.021671$) |
| Elimination, increasing $i$ | $0.326$ ($0.012340$; $0.012673$) | $0.348$ ($0.021880$; $0.022444$) | $0.326$ ($\le0.012341$), $0.348$ ($\le0.021881$) |
| Elimination, even sites first | $0.307$ ($0.012485$; $0.012840$) | $0.328$ ($0.022156$; $0.022754$) | $0.307$ ($\le0.012486$), $0.328$ ($\le0.022157$) |

Every endpoint agrees, and so does every bound to the author's last digit, which the author rounds upward. In each case the next grid point fails the sufficient test, as the note says.

## 3. Comparison with YM-R84b and YM-R96

- YM-R84b certified the same kind of full-trace seed at $\beta=0.13$ and $0.15$, on spatial cubes of side $10$ with short period $5$.
- YM-R96 gives $H_m\le\frac1{45}$ for $\beta<3\pi/56\approx0.168$, but only for long periods ($m\ge65$ at $\beta=0.16$).
- YM-R129 reaches about twice these couplings on the smallest seed box, $n=2$, by the spherical moment comparison.

The boxes differ, and no optimality is claimed or implied. At a fixed $\beta\le0.326$ the result supplies the seed at $t=2$ for the program's fixed-coupling chain: YM-R112, YM-R118, YM-R119 and the repaired YM-R126 then give the unique periodic limit, clustering and an area law at that coupling. Statements of that kind are classical at strong coupling, with other constants. The returning family's couplings leave this interval, so nothing here bears on the continuum seed.

## Labels

| Statement | Label |
|---|---|
| Section 1 | a paper review by a second family; **reproduced** as a paper argument |
| Section 2 | **reproduced**: independent directed and exact arithmetic |
| Section 3 | a reading of YM-R84b, YM-R96 and the program's conditional chain |
