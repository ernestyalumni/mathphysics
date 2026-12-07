# A physical spatial gluing identity with the shared boundary counted once

## Result and labels

**Conjectured** under the program convention for paper derivations pending independent review. For two reflected Wilson blocks sharing an interface, their complete periodic-time costs obey an exact identity in terms of the fluctuations of the conditional half-block partition function on that interface. It applies also with two disjoint interface components when closing the spatial direction periodically. The sign of the resulting correction is not fixed by positivity and reflection symmetry alone. **Reproduced** for two strict opposite signs in finite positive transfer systems by exact rational arithmetic.

## The spatial boundary at finite positive coupling

Use normalized link Haar measures and any finite β. Consider two isomorphic reflected spatial cell complexes whose union contains only plaquettes belonging to at least one half. Their common subcomplex Σ contains all shared links and plaquettes. Taking the product with the same time circle of n steps gives the interface spacetime links and all shared temporal plaquettes as well. Count shared terms exactly once. Write b for all interface links around the time circle, w_Σ(b) for their Wilson weight and Z_{Σ,n}=∫w_Σ. This defines the probability ν_n(db)=w_Σ(b)db/Z_{Σ,n}. Denote by F_n(b)>0 the integral of all private links in one half with all plaquette terms outside Σ belonging to that half. The unquotiented compact link integrals implement boundary gauge invariance with no change of Haar weights. Assume the chosen spatial reflection identifies the two halves while fixing their interface configurations, up to a common gauge transformation that leaves F_n invariant. Then

    Z_{half,n}=Z_{Σ,n} E_{ν_n}F_n,         Z_{glued,n}=Z_{Σ,n} E_{ν_n}F_n².

Let H_X=2 log Z_{X,m}−log Z_{X,2m}, and D_n=log(E F_n²/(E F_n)²). The full temporal traces give

    H_glued−2H_half+H_Σ = 2D_m−D_{2m}.

Here D_n is also the order-two Rényi divergence of the interface marginal of one half relative to the standalone interface law ν_n. Only the fluctuations of the conditional integral enter. Any multiplicative factor in F_n independent of b drops out. For two nonidentical blocks the product F_left F_right enters and the square formula needs modification.

## An estimate that could be tested on a growing box

Write f_n=log F_n and tilt the interface law by exp(s f_n), denoting the normalized measure by ν_{n,s}. At each finite lattice and finite β this bounded function has a moment generating function at every real s. For K_n(s)=log E_{ν_n}exp(s f_n) one has K_n''(s)=Var_{ν_{n,s}}(f_n). Taylor's formula for the centered second difference at s=1 gives the exact identity

    H_glued−2H_half+H_Σ
       = ∫₀² (1−|s−1|)[2 Var_{ν_{m,s}}(f_m)−Var_{ν_{2m,s}}(f_{2m})] ds.

Thus an upper bound ε on this weighted difference gives H_glued≤2H_half−H_Σ+ε. In particular it suffices to bound the integral of its positive part by ε. Constants from the bulk cancel before taking either variance. This turns spatial gluing into a comparison between fluctuations on one periodic boundary and its temporal double cover. The size of a usable ε depends on the available margin in 2H_half−H_Σ and on the number of gluings. Controlling each variance extensively does not by itself yield the required small error.

## Exact test of a possible sign

Consider a two-state interface with the same positive one-step weight K for both periods. Its diagonal entries are 1 and its off-diagonal entries ε=1/16. A private layer on each side contributes weight 1 in interface state 0 and q in state 1 on each time slice. One may realize this by a positive on-site interaction with a private fair binary spin: in state 0 use weights 1,1 and in state 1 use q/2,3q/2. The two layers are identical, independent conditional on the interface, and exchanged by reflection. With j=0,1,2 attached layers the transfer is similar to diag(1,q^{j/2}) K diag(1,q^{j/2}), a positive-definite matrix with all entries strictly positive.

At m=2 the quantity exp(H_glued−2H_half+H_Σ) is strictly greater than 1 at q=1/4 and strictly less than 1 at q=3/4. Run `python3 -B ledger/evidence/YM-R82a/gluing_sign.py` from the plan directory. The program computes the exact fractions by complete cyclic path summation, independently checks both time periods by the transfer recurrence, and verifies the boundary identity. The fractions are in `ledger/evidence/YM-R82a/gluing-sign.txt`.

The finite examples delimit what follows from positivity and reflection alone. The sign and quantitative size of the boundary variance difference for the Wilson action at physical scale remain open. The R13 boundary information calculation compares temporal endpoints. Here the conditional law is the entire spatial interface through Euclidean time, and the bulk-canceled quantity directly compares two temporal periods.

## Strict positive excess for a compact Wilson rectangle

There is a physical SU(2) example on which simple spatial subadditivity fails, for all periods at sufficiently large coupling. Take each half to be one isolated open square, reflected across their common spatial edge; the union is the open 1-by-2 rectangle of YM-R80a. On the interface graph of one edge with both endpoint gauges imposed, every gauge-invariant function is constant. Its physical transfer therefore has one eigenvalue and H_Σ=0. The shared interface color frame still enters the conditional integrals for the two halves. Use the physical square spectrum of YM-R79 and rectangle spectrum of YM-R80a.

Let r(μ) be the root in (0,1) of r+r⁻¹=2+μ, set a=r(3), b=r(5), and q=r(4). For f_m(x)=log[(1+x^m)/(1−x^m)] the weak-coupling limit of the exact gluing correction at fixed m is

    f_m(a²)+f_m(ab)+f_m(b²)−2f_m(q²) > 0.

Write ω(μ)=−log r(μ)=arcosh(1+μ/2). It is strictly concave on μ>0, so ω(3)+ω(5)<2ω(4). The function h(t)=f_m(exp(−t))=log coth(mt/2) decreases strictly and has positive second derivative m² cosh(mt)/sinh²(mt). Jensen’s inequality gives h(2ω(3))+h(2ω(5))≥2h(ω(3)+ω(5))>2h(2ω(4)). The two diagonal singlets already give strict excess. The mixed singlet adds the positive term f_m(ab). At m=2 the rectangle cost is about 0.006556 and twice the square cost is about 0.003466.

This sign extends to all m≥2 simultaneously at sufficiently large β, using two compact weak-coupling inputs. The YM-R80a two-square moment argument gives a limiting first excited to vacuum ratio a²≈0.04356076 (review R-35, accept). The YM-R79 single-square estimate gives H_square≤2B^m with B→q²/√(1−q⁴)≈0.0294500 (review R-32, minor changes on the presentation). Hence for sufficiently large β the rectangle ratio exceeds 0.043 and B<0.0295. The common β threshold here is qualitative. The certified square values B<0.03 at β=64,128,256 are individual checks of a different inequality.

For a positive transfer the purity is at most the vacuum probability, giving H_rectangle≥log(1+0.043^m)≥0.043^m(1−0.043^m/2). The square bound gives 2H_square≤4(0.0295)^m. The ratio (86/59)^m(1−0.043^m/2) increases with m and already exceeds 4 at m=4. The limiting excess for each of m=2,3 is strictly positive by the preceding convexity argument, so one finite β threshold works for all m≥2. This compact example rules out H_glued≤2H_half−H_Σ as a general Wilson gluing bound.
