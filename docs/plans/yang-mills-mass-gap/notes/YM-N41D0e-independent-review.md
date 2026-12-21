# Independent review of D0e's joint corner budgets

**Verdict.** Accept both sufficient tests at `0222103eea71e7671c8edba63a2d3085da0b6ba9` as conditional paper derivations (**conjectured**). Neither test establishes its uniform hypotheses. This is a same-family review.

**Quadratic test, lines 16–56.** Put x=(a,(e−a)/√3) and y=(b,(w−b)/√3). N41 (16) uses B²=x_A·x_B and J²=y_A·y_B. Subtracting each dot product from the average of the two squared norms leaves half the squared difference. Young's inequality for the two axis terms gives (1+t)(a_A+a_B)+(1+1/t)(u_B b_A+u_A b_B). Apply 2uv≤zu²+v²/z to each crossed product, and apply the h-weighted inequality to (B+J)². The result is exactly half the sum of the two copies of (1). The factor two on its first term is required; no extra factor two belongs on either squared norm. The argument allows different corner ancestors. The input bound (16) already takes the common color projection on both corners, so using two single-corner upper bounds does not impose alignment or independence of their shared frame.

For u_A,u_B≤u_*<1 the denominator in (16) is at least (1−u_*)². Thus imposing (2) everywhere suffices. For the actual N38k ordinary-return application the uniform row control is required in both directions, with the appropriate common complementary-arc profile in each direction. At e_*=5/24, v²≤120/361 and v²/(1−v²)≤120/241<1/2. The full-coefficient hypotheses must hold for this finite joined graph before invoking that implication.

**Raw polynomial and errors, lines 58–69.** Write m=M² and use the raw numerators
```
ma = U0 − m             me = U − m                 mu = Z − m
mb = V0 − U0 − Z + m    mw = V − U − Z + m
```
Here ma, me, mu, mb and mw denote m times the corresponding ratio. In m²F the first term uses m·(ma), while the remaining terms are quadratic in these numerators or their differences. For the signed budget subtract this expression from e_*(1−u_*)²m². The separate u test only requires m>0 and u_*m−mu≥0. At K=1 each raw numerator has separate degree ≤2. The quadratic test has degree ≤4 per quaternion. Writing D=∏(1+|t_i|²), multiplying by D⁴ clears the chart denominators and yields total degree ≤8 in each parameter group. Positive m is needed for the ratio statement. An ε enclosure of each raw moment carries over to the inputs of the new polynomial. It is not an ε enclosure of the polynomial. A future cover must propagate the full raw box, including squares of differences and repeated M, or supply a separate directed error estimate.

**Linear alternative, lines 71–95.** Each of a,e−a is between zero and E_*, hence a²≤E_*a and (e−a)²≤E_*(e−a). The W_* estimates follow identically. The original axis cross terms sum to at most u_*(b_A+b_B). Averaging two copies of (3) therefore bounds the original numerator, including the factor 2(1+1/t)u_* on b. Line 80 should be read as an alternative bound on (16). Pointwise domination F≤F_lin does not follow: the algebraic constraints alone allow a=e=b=w=0 and u>0, in which case the zu² term remains in F. This distinction does not affect the sufficient criterion. Multiplying the linear test by m gives degree ≤2 per quaternion and clearing by D² gives degree ≤4 per parameter group.

**Outside this review.** No coefficient acquisition, choice of t,z,h, interval implementation, sign comparison, full-spin remainder or uniform physical row estimate. Relative orientations are covered through the cited N41 inequality; this review checks the reduction from that inequality.
