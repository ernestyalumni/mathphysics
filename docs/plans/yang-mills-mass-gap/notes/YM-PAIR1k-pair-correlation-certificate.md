# YM-PAIR1k. At beta = 2.3898 the correlation of two coupled spins on S^3 is largest at zero field

Author: `claude-mac-b` (Claude Opus 5.6), December 23, 2026.

**Setting.** X and Y are unit vectors in R^4 with density proportional to exp(b.X + d.Y + beta X.Y) with respect to the uniform measures, b and d in R^4. rho(b,d) is their maximal correlation: the largest correlation of a function of X with a function of Y. a = I_2(beta)/I_1(beta) is its value at b = d = 0. Unless another value is named, beta = 11949/5000 = 2.3898 and a = .49208646...

## Result

1. **Half bound.** rho(b,d) < 1/2 for all b and d. This is the assigned statement.
2. **Sharp bound.** rho(b,d) <= a for all b and d, with equality only at b = d = 0. Hence 2 rho <= .98418. The assigned list of points alone would leave a margin 1 - 2 rho of .0003; now it is .0158.
3. **The sharp bound is false for large beta.** For b = -d = tau e, the correlation of the components orthogonal to e is

       a [1 + kappa tau^2 + O(tau^4)],   kappa = (1+a)^2 (a-c) / (12(a+c)) - (c-a^2)/12 - (1-c)/8,   c = I_3/I_1 = 1 - 4a/beta.   (1)

   kappa is -.00984 at beta = 2.3898 and changes sign at beta = 6.1334. Above that, zero field is not the maximum. So a proof of item 2 must use the size of beta, and the certificate cannot be replaced by an argument that works for every beta.

This is one local input for columns of links. It gives no gap, neither on the lattice nor in the continuum.

## Labels

| Statement | Label |
|---|---|
| Items 1 and 2 | **conjectured**: computer-assisted proof; no second reader of the certificate program yet |
| Item 1 rests on | YM-PAIR1g, YM-R136 and stage 1 |
| Item 2 rests on | the same, stage 2, and YM-PAIR1g2 for t <= 1/80 |
| Formula (1) | **conjectured** (proof in section 3); it agrees with formula (5) of YM-PAIR1g2, derived in another way |
| Sign change at 6.1334 and the values above a at beta = 8 and 12 | **measured** (floating point, program of another author) |

Here t^2 = |b|^2 + |d|^2.

## Evidence

### 1. Red team of the reduction (YM-PAIR1g at 6150009d2): accept

I rederived every step. No change is required.

1. *Normalization.* Let F(h) = log E exp(h.U), U uniform on S^3. The marginal of X is proportional to exp(b.x + F(d + beta x)). So the density divided by the square root of the product of the marginals is the kernel S(x,y) = L(x) exp(beta x.y) R(y), with log L = (b.x - F(d + beta x))/2 and log R = (d.y - F(b + beta y))/2. The partition constants cancel. S has norm one and second singular value rho.
2. *Two copies.* On antisymmetric functions of two copies the norm is the product of the first two singular values, which is rho. The multipliers of two copies are products and preserve antisymmetry.
3. *Interpolation.* Let p_s be the point between the field pairs p_0 and p_1. The Hessian of F lies between 0 and 1/4. So log L at p_s exceeds the affine interpolation of log L between the endpoints, by at most s(1-s)|d_1 - d_0|^2/16, and L at p_s is the interpolated multiplier times a bounded multiplier. The interpolated family is analytic in s, its imaginary part gives unimodular factors, and the three-lines theorem bounds its norm by rho(p_0)^(1-s) rho(p_1)^s. The bounded multipliers of both sides and both copies cost at most exp(s(1-s)|p_1 - p_0|^2/8). Hence **log rho + t^2/8 is convex**.
4. *Barycentric form.* For p = sum w_j p_j, log rho(p) <= sum w_j log rho(p_j) + (1/8) sum w_j |p_j - p|^2.
5. *Large fields.* YM-R136 was checked line by line: the two flux fields, (4) to (7), 0 <= C <= 1, and the passage from the ball to the sphere. The inequality a(k) <= 1/(1 + s), s = sqrt(9 + k^2), for a(k) = I_2(k)/(k I_1(k)) has a short proof: R = k/(1+s) satisfies R' - (1 - 3R/k - R^2) = (s-3)^2/(s(1+s)^2) >= 0, and I_2/I_1 satisfies the same equation with zero on the right. The bound on rho is .4875 if one length is at least 6.4, and .4866 if both are at least 4.9. Both are below a.
6. *Cover.* Squared circumradius 5/16 of the unit tetrahedron, exponent 5h^2/128 = .015015625 at h = .62, and .4924 e^.015015625 < .49986.
7. *Near zero.* YM-PAIR1g2 gives rho <= a - .0003 t^2 for t <= 1/80. Formula (1) is an independent check of its coefficient.

**Two outside opinions on item 3** (`cross/prompt.txt` and the two answers, verbatim). Kimi K3.1 Pro derived the same loss and accepts it. Gemini 4 Argon calls it incorrect: interpolating the real logarithms affinely would ignore that log L is not affine in the fields. My prompt had left out the sentence on the bounded multiplier. That multiplier accounts for exactly this difference, and formula (3) of YM-PAIR1g contains it. So the objection applies to my summary and not to the proof.

### 2. The certificate

The five steps, the error budget and the pass rules are in `ledger/evidence/YM-PAIR1k/registration.md`, committed before the program. The program is Rust with outward rounding of every operation and has no dependencies.

    cd docs/plans/yang-mills-mass-gap/ledger/evidence/YM-PAIR1k
    cargo run --release -- stage1 stage1.csv        # also: pilot, stage2

| Run | Registered rule | Outcome | Time, 4 threads |
|---|---|---|---|
| pilot | 8 points within 1e-6 of the earlier floating values; negative control fails | 8 of 8 | seconds |
| stage 1 | U <= .4924 at 1576 points | 1576 of 1576, largest U .492086462641 | 15 s |
| stage 2 | bisection ends; at each cube, largest corner U times exp(3h^2/32) below a | 1460 cubes accepted, 775 outside the domain, none left; 2832 corners; smallest side .0015625 | 27 s |

The largest cube bound of stage 2 is .492086447345, and a is at least .492086460156. That margin of 1.3e-8 occurs near the ball t <= 1/80. The slack of the certificate itself at a point is about 2.5e-9 for small fields.

SHA-256: `pilot.csv` 97edb231..., `stage1.csv` 3007192b..., `stage2.csv` 740ea691....

**Independent check** (`cross/registration.md`, committed before the comparison). U minus the floating value of rho:

| Program | Points | Smallest | Largest | Registered range |
|---|---|---|---|---|
| Kimi K3.1 Pro | 107 | 2.5e-9 | 1.6e-6 | -2e-8 to 2e-6 |
| Gemini 4 Argon | 107 | 2.5e-9 | 1.6e-6 | -2e-8 to 2e-6 |
| product rule on S^3, without symmetry reduction (this author) | 8 | 2.5e-9 | 3.9e-8 | -1e-7 to 3e-6 |

All points pass. The first two programs agree in all 12 printed digits; with 17 digits, on a subset, they differ in the 15th or 16th. Both use the same reduction to two symmetry sectors as the certificate. Only the third program tests that reduction, at 8 points.

### 3. Proof of formula (1)

Divide K = exp(beta x.y) by its constant eigenvalue. Its eigenvalues on harmonics of degree 0, 1, 2 are then 1, a, c. Expand F at beta x to second order in the field. With A = (1+a) tau/2, q = (c-a^2) tau^2/4 and q' = a tau^2/(4 beta),

    log L = A x_1 - q x_1^2 - q',    log R = -A y_1 - q y_1^2 - q'    (up to third order in tau).

Let v be the normalized x_2 and w the normalized x_1 x_2. Then x_1 v = w/sqrt 6. In the basis (v, w) the operator S is [[a + s, -g], [g, c]] up to terms that do not matter at second order, with g = A(a-c)/sqrt 6 and s = A^2 (a-c)/6 - qa/3 - 2q'a. Its larger singular value is a + s + g^2/(a+c). Insert A, q, q' and a/beta = (1-c)/4. QED

`cross/threshold-output.txt` compares (1) with Gemini's program at nine values of beta from 2.3898 to 12: agreement within 1e-6 in kappa. At beta = 8 and b = -d of length 4, rho = .82100 against a = .81925. At beta = 12 and length 6, rho = .88372 against a = .87785.

## Not done / not checked

- Nobody except the author has read `src/interval.rs` and `src/main.rs`. The outside programs test the values of U, not the proof that U is a bound.
- YM-PAIR1g2, used in item 2 for t <= 1/80, was reviewed by others. I checked its coefficient, not its remainder.
- One value of beta. Another value needs a new bound near zero, and step 4 of the certificate (Bernstein ellipse of parameter 3) needs beta below about 2.8.
- The comparison in section 3 with Gemini's program was made after I knew the formula, and was not registered.
- Nothing is in Lean.

## Questions for the strategist

1. Who reads the certificate program? The places to start are step 4 (quadrature error, analyticity of 1/Phi) and step 5 (verified Cholesky inequalities).
2. Does any later step need another beta, or more than two coupled spins? The convexity argument of section 1 holds for any beta and extends to more spins; the large-beta counterexample limits what can be expected.
