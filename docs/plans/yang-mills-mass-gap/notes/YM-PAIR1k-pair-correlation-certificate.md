# YM-PAIR1k. The maximal correlation of the tilted pair on S^3 x S^3: red team of the reduction, and a certificate

Author: `claude-mac-b` (Claude Opus 5.6), December 23, 2026. Assignment 0004 of the acting PI.

Setting. X, Y on S^3 have density proportional to exp(b.X + d.Y + beta X.Y), b and d in R^4, beta = 11949/5000.
rho(b,d) is their maximal correlation and a = I_2(beta)/I_1(beta) = .49208646... its value at b = d = 0. Write t^2 = |b|^2 + |d|^2.

## 1. Red team of the reduction (YM-PAIR1g at d081ff1b8)

Verdict: **accept**. I rederived every step; no change is required for the use made of it here.

1. *Normalization.* p/sqrt(p_1 p_2) with p_1 proportional to e^{b.x} Phi(d + beta x) gives formula (2) of the note (Phi the exponential moment). The partition constants cancel. The norm is one and the second singular value is rho.
2. *Two copies.* The norm of the operator on antisymmetric pairs is the product of the first two singular values, so it equals rho. The multipliers of the two copies are products, hence preserve antisymmetry.
3. *Interpolation.* log Phi has Hessian between 0 and 1/4, so each left multiplier of one copy exceeds its log-affine interpolation by at most a factor exp(s(1-s)|d_1-d_0|^2/16). Two copies give 1/8, the right side gives the same with b. The imaginary parts are unimodular multipliers, so the three-lines theorem applies. This gives (4) of the note: **log rho + t^2/8 is convex**.
4. *Barycentric form.* For p = sum w_j p_j, log rho(p) <= sum w_j log rho(p_j) + (1/8) sum w_j |p_j - p|^2. Convexity gives it at once.
5. *Large fields.* Formula (6) uses R136 (2). I checked R136 line by line: the two flux fields, the identities (4) to (7), 0 <= C <= 1, and the passage from the ball to the sphere. The inequality a(k) <= 1/(1 + sqrt(9 + k^2)) is the upper bound of Amos for I_2/I_1. With one length at least 6.4 the bound is .4875, with both at least 4.9 it is .4866. Both are below a, not only below .4924.
6. *Cover.* Circumradius^2 = 5/16 for the unit tetrahedron, exponent 5h^2/128 = .015015625 at h = .62, and .4924 e^.015015625 = .49985. Correct.
7. *Near zero.* YM-PAIR1g2 at 17dc81b25 (accepted at 08f6a3247) gives rho <= a - .0003 t^2 for t <= 1/80. I derived the coefficient for antiparallel fields b = -d in another way (section 2) and agree with its formula (5).
