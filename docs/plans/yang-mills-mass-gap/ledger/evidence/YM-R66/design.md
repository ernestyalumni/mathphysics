# YM-R66 design: staged seam replacement on an interacting ladder

Written and committed before any of the outputs below were computed. The only number seen so far is the
existing R58 reference: `controls.py` at the PI revision `377091b` (branch `ym/YM-R14-codex-phase-gap`, not on
master) replays to a byte-identical `controls.tsv`. This file fixes the model, the cases, the three
methods and the predictions. Deviations are recorded at the end of `README.md` in this directory.

## Model

Sites `i = 0..N-1`, each with `k` states. Bonds: one bond for `N = 2`, the ring `(i, i+1 mod N)` for `N ≥ 3`.
A slice is `x ∈ {0..k-1}^N`. Data, all positive rationals:

- reference probability `mu(x) = Π_i mu_i(x_i)`;
- half weight `h(x) = Π_i eta_i(x_i) · Π_bonds c_b^[x_i = x_j]`;
- temporal kernel `g(x,y) = Π_i g_i(x_i,y_i) · Π_bonds d_b^[x_i - y_i ≡ x_j - y_j (mod k)]`, each `g_i` symmetric;
- one step `K(x,y) = h(x) g(x,y) h(y)`.

`c_b = d_b = 1` gives independent sites, and `N = 1` is the R58 single-site model (`mu`, `half = eta`,
`gauge = g`). The common configuration space is `ω = (x_0..x_s ; y_0..y_{t-1})`, `s ≥ 0`, `t ≥ 1`, with

    bulk(ω) = Π_a mu(x_a) · Π_a mu(y_a) · Π_{a<s} K(x_a,x_{a+1}) · Π_{a<t-1} K(y_a,y_{a+1}),
    W_R(ω)  = bulk(ω) · K(z^R, y_0),     z^R_i = x_{s,i} for i ∈ R,  y_{t-1,i} for i ∉ R.

`W_∅` is the old weight (open strip of `s` steps times the periodic strip of `t` steps, closing step
`y_{t-1} → y_0`); `W_all` is the new weight (open strip of `s+t` steps). Their sums are `O_s Z_t` and
`O_{s+t}`, so the endpoint ratio is `q`. The hybrid slice `z^R` carries its own half weight, so both the
old closing interaction and the endpoint half weights are kept. A stage path is an order `π` of the sites,
`R_j = {π_0..π_{j-1}}`, `W_j = W_{R_j}`, `ρ_j = W_j / W_{j-1}`, `q_j = ΣW_j / ΣW_{j-1}`, `D_j = -log q_j`.

Stage diagnostics, with `E_j` the expectation in the normalized `W_j`:

- switch probability `sw_j = Σ_ω 2 W_{j-1} W_j / (W_{j-1}+W_j) / (ΣW_{j-1}+ΣW_j)`: the stationary probability
  that an exact conditional refresh of the stage label changes it, in the equal-prior mixture (R58's definition);
- signed observer `(W_j - W_{j-1})/(W_j + W_{j-1})`, mean `(q_j-1)/(q_j+1)`, variance `v_j = 1 - 2 sw_j - mean²`;
- overlap `BC_j = Σ sqrt(W_{j-1} W_j) / sqrt(ΣW_{j-1} ΣW_j)`;
- brackets `L_j = -E_j[log ρ_j] ≤ D_j ≤ U_j = -E_{j-1}[log ρ_j]`.

Wrong estimators kept as controls: (a) old seam dropped, `ρ_j · g_i(y_{t-1,i}, y_{0,i})` at the replaced site `i`,
and R58's whole-seam version `E_old[K(x_s, y_0)]`; (b) half weight omitted, `g(z^{R_j},y_0) / g(z^{R_{j-1}},y_0)`.

## Methods (independent contraction orders)

- **E**: enumeration of `ω`, exact integers or rationals.
- **T**: time transfer on the slice space (`k^N` states): `O`, `Z` by matrix powers; `ΣW_R` by contracting the
  dressed vector, the periodic propagator and the hybrid seam.
- **S**: column transfer along the ring (`k^(s+t+1)` states per site), with four transfer matrices labeled by
  the old/new labels of the two adjacent columns.

## Site data

- `Pref`: `mu = (1/2,1/2)`, `eta = (1,1)`, `g = [[9/10,1/10],[1/10,9/10]]` (excited ratio 4/5; R58 product reference).
- `P58`: `mu = (1/4,3/4)`, `eta = (1,1/2)`, `g = [[3/2,1/3],[1/3,5/4]]` (R58 nonuniform reference).
- `Pb`: `mu = (2/3,1/3)`, `eta = (3/4,1)`, `g = [[1,1/2],[1/2,2]]`.
- `Pw`: `mu = (1/2,1/2)`, `eta = (1,1)`, `g = [[21/40,19/40],[19/40,21/40]]` (excited ratio 1/20).
- `P3a`: `k = 3`, `mu = (1/2,1/3,1/6)`, `eta = 1`, `g` = 4/5 on the diagonal, 1/10 off it. `P3u`: same with uniform `mu`.

## Cases

**A. Reference.**
- A1. `N = 1`, `P58`, `(s,t) ∈ {0,1,3} × {1,2,4}`: the nine recorded R58 fractions.
- A2. Product of `Pref` sites, `t = 64`, sites 1, 4, 16, 64, 256: `q` and the whole-seam switch probability in
  exact rationals; compare with the nine printed digits of R58.
- A3. Three independent sites `(P58, Pref, Pb)`, `s = 1`, `t = 2`, orders `(0,1,2)` and `(2,0,1)`: staged
  `q_j`, `sw_j` on the full space against the isolated one-site values, as rationals.

**B. Interacting ladder, methods E, T, S.**
- B0. `N = 2`, `(Pref, Pref)`, `c = d = 1`, `s = 2`, `t = 3`.
- B1. As B0 with `c = 3/2`.
- B2. `N = 3`, `(P58, Pref, Pb)`, `c = (3/2, 5/4, 2)`, `d = 1`, `s = 1`, `t = 2`.
- B3. `N = 3`, `Pref`, `c = 1`, `d = 2`, `s = 1`, `t = 3`.
- B4. `N = 4`, `(P58, Pb, Pref, P58)`, `c = 3/2`, `d = 4/3`, `s = 1`, `t = 2`; orders `(0,1,2,3)` and `(0,2,1,3)`.
- B5. `N = 3`, `Pref`, `c = 4`, `d = 1`, `s = 2`, `t = 3`.
- B6. `N = 2`, `(P58, Pb)`, `c = 3/2`, `d = 5/4`, `(s,t) ∈ {(0,1), (0,2), (1,1)}`.
- B7. `N = 2`, `(P3a, P3u)`, `c = 3/2`, `d = 1`, `s = 1`, `t = 2`.

**C. Budget.**
- C1. Product reference (`Pref`, `t = 64`): per stage `D_j`, `U_j`, `L_j`, `v_j`, `sw_j`; number of independent
  stage samples for a standard error of 1/900 on `log q` at 1, 4, 16, 64, 256 sites.
- C2. Temporal windows on the product reference. Block = the slices within `w` steps of the seam,
  `x_{s-w+1..s}`, `y_{0..w-1}`, `y_{t-w..t-1}`; boundary `(x_{s-w}, y_w, y_{t-w-1})`; `r_w` = ratio of the two block
  sums at fixed boundary. `s = 32`, `t = 64`, reference loop `T ∈ {128, 256}`, `w = 0..30`. Record
  `sup(-log r_w)`, `KL`, `χ²`, the two-factor bound below, each times 256, against 1/90.
- C3. The same slice-level windows on the interacting ladder by method T: (a) `N = 2`, `Pref`,
  `c ∈ {1, 5/4, 3/2, 2, 4}`; (b) `N = 3`, `Pref`, `c ∈ {1, 3/2, 4}`; both `s = 16`, `t = 32`, `T = 64`,
  `w ∈ {0,1,2,4,8,15}`; (c) `N = 3`, `(P58, Pref, Pb)`, `c = (3/2, 5/4, 2)`, `s = 8`, `t = 16`, `T = 32`, `w ∈ {0,1,2,4,7}`.
- C4. Column transfer on the homogeneous ring of `Pw` sites, `s = 1`, `t = 3`, `d = 1`,
  `c ∈ {1, 5/4, 3/2, 2}`, `N ∈ {4, 8, 16, 32, 64}`, contiguous order: `D(N)`, the stage profile and the largest
  excursion of the accumulated log ratio; `sw_j`, `v_j` at the first, middle and last stage. Also `c = 1`, `d = 2`.
  Spatial blocks at the middle stage of `N = 16`: columns within `ℓ ∈ {0,1,2,3}` of the replaced site, all times;
  boundary = the two adjacent columns; `inf`/`sup` of `r`, `KL`, `χ²`.
- C5. Falsification attempt for the uniform hypothesis `U(ℓ)`: "for every stage and every boundary datum,
  `-log r ≤ ε_j`, with `Σ ε_j ≤ 1/90`", on the C4 grid at `N = 16`.

Quantities in C: for a block `B` around stage `j` and boundary datum `η`,
`r_j(η) = Z_B^{(j)}(η) / Z_B^{(j-1)}(η)`, so `q_j = E_{j-1}[r_j]`. Recorded: `inf r`, `sup r` (exact),
`KL_j = E_{j-1}[-log r_j] - D_j`, `χ²_j = Var_{j-1}(r_j) / q_j²`, and for two loop lengths `t < T` with the same
block, `τ_j` = total variation distance between the boundary laws and the bound
`D_j(t) - D_j(T) ≤ -log(1 - (sup r / inf r - 1) τ_j)`.

## Predictions

1. Methods E, T, S agree as rationals in every B case, and `Π_j q_j = q` for every order.
2. At `c = d = 1` every stage has the one-site ratio and switch probability whatever the other sites carry
   (A3, B0). For `Pref`, `t = 64`: `sw = 0.34000005` to eight digits, against `8.95e-27` for the whole seam at 256 sites.
3. Both wrong estimators differ from `q` in B1, B2, B4, B5, B6, B7. (In B0 and B3 the half-weight control must
   equal the truth, because no half weight changes; that is a check of the control.)
4. Stage overlap is not a bottleneck: `sw_j ≥ 0.1` in every B case, and always `sw_j ≥ 1/(2 cosh²(Δ_j/2))`
   with `Δ_j = max |log ρ_j|`. A stage below 0.1 would count as a bottleneck found.
5. With `c > 1` the stage ratios are not uniform: the stages that create and remove the junction between
   replaced and unreplaced sites differ from the bulk stages by much more than `D/N`. I do not predict the sign.
   On the large ring (C4) the bulk stages agree with one another to a relative `1e-6` or better at `N = 64`.
6. The observer variance stays of order one (`0.15 ≤ v_j ≤ 0.6`) in every interacting stage, so the number of
   independent stage samples needed for a fixed error on `log q` grows as the square of the number of stages.
7. Product reference, temporal windows (C2): `sup(-log r_w)` decays as `(4/5)^(2w)`, `KL` and `χ²` as
   `(4/5)^(4w)`; the 256-site window budget `256·(D_j + KL_w)` passes 1/90 from some `w*` between 9 and 14,
   while the uniform budget `256·sup(-log r_w)` passes only for `w ≥ 20`. The two-factor bound stays within
   a factor 2 of `D_j` for every `w`.
8. Interacting windows (C3): the two-factor bound stays within a factor 10 of `D_j(t) - D_j(T)` at
   `c ≤ 3/2` for `w ≥ 1`, and degrades at `c = 4`. This is the prediction I am least sure of.
9. C5: `U(0)` and `U(1)` fail on the ring (`Σ sup` above 1/90) at some `c ≥ 5/4` where `D ≤ 1/90` holds.
   If `U(ℓ)` holds wherever the seed holds, the falsification attempt failed and I say so.
