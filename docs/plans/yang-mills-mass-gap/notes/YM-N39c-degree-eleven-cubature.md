# YM-N39c proposed higher-order positive reciprocal backend

## Result

The known spherical degree-eleven 600-cell cubature is used here for the positive reciprocal Gram, with a direct coordinate-moment rederivation and a frozen-checker design. It covers both orders of positive geometric reciprocal for the 47-state N38e normalized Gram. A tiled directed interval implementation is specified for future registration.

## Labels

**Source-claims** for the established degree-eleven spherical design of the 600-cell, with the source identified below. **Verified** finite exact coordinate moments and node normalization by independent Grok Mac and Codex desktop checkers. **Conjectured** implementation design for the future full directed reciprocal matrices. No numerical Gram result is asserted.

## Evidence: polynomial cubature

This cubature rule is classical. Henry Cohn and Abhinav Kumar, *Universally optimal distribution of points on spheres*, J. Amer. Math. Soc. 20 (2007), 99–148, Table 1 (p. 102) identifies the 120 vertices of the 600-cell as an 11-design in dimension four. Section 7 (p. 126) gives the invariant generator degrees for H4 as 2, 12, 20, 30, which explains the vanishing of the nonconstant spherical harmonics through degree eleven. See [arXiv:math/0607446v2](https://arxiv.org/pdf/math/0607446v2). The present calculation uses that standard quadrature for the normalized SU(2) reciprocal Gram and independently rederives the needed low-degree moment identities.

Use equal weight 1/120 on the following 120 nodes of S³: 8 signed axes, 16 all-sign half-coordinate points, and 96 even permutations of (0, ±1, ±φ, ±φ^−1)/2, with φ=(1+sqrt(5))/2 and independent signs. These have unit norm since φ²+φ^−2=3. All coordinate sign flips preserve the set. Permutation symmetry is at first only even; for even monomials of total degree at most 10, four distinct half-exponents would require sum at least 6 and so never occur. There are two equal half-exponents, whose swap has odd parity but leaves the monomial unchanged. Thus the node average of every such monomial equals the node average of its full symmetric permutation mean.

Put x_i=q_i², p_k=sum_i x_i^k. The three orbit weights are 1/15,2/15,4/5. p1=1 on all nodes, and p_k=1 on the first orbit, 4^(1−k) on the second, (1+φ^(2k)+φ^(−2k))/4^k on the third. For k=2,3,4,5 the last orbit gives 1/2,19/64,3/16,31/256. The mixture gives the six moments

    E p2=1/2, E p3=5/16, E p4=7/32, E p5=21/128,
    E p2²=11/40, E p2 p3=3/16.

Each agrees with the quaternion Haar rising-factorial formula. In particular E p_k=4(1/2)_k/(2)_k, E p2²=E p4+12(1/2)_2²/(2)_4, and E p2 p3=E p5+12(1/2)_2(1/2)_3/(2)_5. Every symmetric polynomial of degree ≤5 in the x_i is a polynomial in p1,...,p5 (Newton identities). Since p1=1, the six displayed moments plus the constant suffice. Odd coordinate exponents integrate to zero by sign symmetries for both measures. Therefore the rule integrates every monomial through total degree eleven.

Before running a direct exact check, register the prediction: the included `cubature.py` must agree on all 1365 monomials of total degree ≤11, with the exact algebraic coordinates represented as pairs a+b sqrt(5), and verify all 120 nodes distinct and normalized. An independently written moment routine or source check of the symmetric-polynomial proof should precede program reliance. This local check needs one nice-19 CPU, 256MiB/120s cap, no GPU. The registered design 71f055d20 and primary checker freeze 55067a66d preceded both runs. The Mac Grok independent exact checker and desktop Codex checker both passed all 120 distinct normalized nodes and all 1365 moments. Reproduce the primary with `python3 -s cubature.py`, bounded to a nice-19 CPU, 256 MiB and 120 seconds. It exited 0 and printed the small receipt `ledger/evidence/YM-N39c/result.txt`, SHA256 64e447ecd4fb6afab654d6d9567b160970c5d112c1eea9b6b907f3a2ec5ad002. The separate N37N38r review evidence retains the independent source and receipt. CPU was released at 16:47 UTC December 20, 2026. The full higher-order Gram has not been computed.

## Application to full normalized prediction pencil

For N38e raw undressed features F_i, coordinate degree at most two in every chord, exact positive transfer has A_l=C(SC)^(l−1). The reduced ratio numerator and denominator both have per-chord degree at most two. At a fixed pin, take g=d·F with certified range a≤g≤b, a>0. Set d0>0 and ε=2-sided relative radius bound from the raw coefficient L1 norms. The geometric reciprocal p0=1/d0 or p1=(2d0−g)/d0² satisfies residual ε or ε² and is positive. Keep the numerator exact as in N37. The v_i v_j product contributes degree ≤6 including h², so numerator times p0 yields degree ≤8, numerator times p1 yields ≤10. The 120-node cubature integrates both exactly. In contrast, evaluating 1/g directly on that rule is not an exact Haar integral.

For 47 states, the direct 120³ cubature feature table with two FP64 interval endpoints requires approximately 1.30 GB. Do not allocate the whole table on a shared machine. Tile 32768 chord triples (about 24.7 MB interval feature table); cache local monomial intervals in each coordinate node, evaluate one tile's 47 features, and use each tile across its three ratio weights. Keep only the small 47×47 summed Gram intervals per pin. The node coordinates are rational or quadratic algebraic and can be enclosed by rational bisection for sqrt(5), then converted outward to binary64. All rational matrix coefficients c_l are converted outward. Evaluate using directed FP64 multiplication/addition, sign-aware interval products, and directed pairwise summation. Disable fast-math and unintended FMA contraction. Explicitly check finite endpoints, and do not silently accept interval overflow or an unresolved denominator range. Positive exact ratio weights may be intersected with [0,∞) without invalidating an enclosure. The factor 1/120³ is handled rationally or outward-rounded.

After dividing by the exact Z and applying the required A_j congruences, an exact N36b matrix test can preserve both reciprocal and quadrature-evaluation errors. For an interval approximation of an exact reciprocal-polynomial Ghat, take a rational symmetric midpoint G_c and row-sum absolute error radius e_G, so Ghat≤G_U=G_c+e_G I. Likewise choose J_{1,U}≥Jhat_1 and J_{2,L}≤Jhat_2. An indefinite lower bound on Jhat_2 still gives a valid upper bound on B. With reciprocal residuals δ_G,δ_j, the exact sufficient inequality is

    (q0+eta)(1−δ_G) G_U − G_U B_U G_U ≥ 0,

where B_U=(1+q0) Z A_1 J_{1,U} A_1/(1−δ_1) − Z A_2 J_{2,L} A_2/(1+δ_2), and G_U is strictly positive. This follows from inverse order exactly as N36b. The matrix test may use the N39b integer floor lower bound with a prescribed margin. Report the reciprocal residual, floating interval matrix charge and PSD decision separately.

For exact modular controls of the higher-degree cubature, choose primes p≡1 mod 40 and independently verify sqrt(5) root and all modular coordinate moments. The denominator bound for the full high-period reciprocal ratio can require many moduli because d and the numerator arise from powers of the rational transfer. Use modular exact low-degree or selected entry controls first, rather than assuming a short CRT ladder covers arbitrary high-period rational coefficients. The directed FP64 interval route avoids reconstructing such enormous exact numerators.

## Not done / not checked

The initial numerical contraction grid should be separately preregistered after memory/time estimates and an independent interval reader exist, beginning at Haar and one nonzero generic pin, then increasing if the numerical interval error and performance pass. A full 47-state reciprocal contraction has not been acquired. The degree-eleven cubature is an algebraic integration tool and says nothing by itself about ordinary Wilson or a continuum gap.
