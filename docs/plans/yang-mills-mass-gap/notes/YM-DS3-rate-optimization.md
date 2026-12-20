# YM-DS3 — Periodic nonuniform plaquette update rates

The first registered nonuniform-rate check completed without a new passing point. It improves the sufficient row upper bounds for the designated W4F forest, while preserving the strict passing .3163 point of YM-DS2f. No optimality or obstruction is inferred.

## 1. Weighted family form

Let p_B>0 be a periodic plaquette update rate, and R_k=Σ_{B∋k} p_B before any further freezing. The hereditary condition becomes
```
Σ_{B∌k} p_B C^{w,P}(B,k) ≤ α R_k   (k∈A\P).
```
For fixed link weights, coefficients in DS2/DS2f independently majorize each boundary influence. For each free representative k in the period-two cell, aggregate the exact upward-rounded maximum of β Σ_{i∈Q} a_i K_i(Q) over all active truncations Q of B, by type p=(plaquette base parity, oriented coordinate plane, 96 types). Let A_{kp} denote the sum of these scores in units 10^-12, before division by w_k, and B_{kp} the number of incident block plaquettes of type p containing k. Then for any positive integer rates r_p a sufficient exact row upper bound is
```
α_k ≤ (Σ_p r_p A_{kp})/[10^12 w_k Σ_p r_p B_{kp}].
```
The stencil uses the same full side-four plaquette incidences; collapsing the types gives exactly the earlier frozen DS2 geometry and 2,604 W4F boundary-block pairs. Equal rates in this independently aggregated checker reproduce the earlier exact row fractions at every tested point.

For proposed weights w, testing a target α in real positive p variables is a finite linear feasibility problem. Use local GLPK on these constraints with 0.001≤p≤1. Float solutions propose weights and rates only. Round positive rates to integers at scale 100000, and verify them through the exact ratio above. In the second round use a damped fixed-rate update of link weights based on the same hereditary response function. No accuracy claim is needed for either proposal procedure.

## 2. Registered results

| β | Uniform-rate upper ratio | Proposed nonuniform-rate exact upper ratio |
|---:|---:|---:|
| .32 | 1.013546671 | 1.006252941 |
| .33 | 1.050901374 | 1.043753006 |
| .34 | 1.088777781 | 1.081253660 |
| .345 | 1.107924215 | 1.100003743 |

All four miss the strict sufficient criterion; every registered target completed. One registered attempt seeks .999 then uses six bisection steps over [.8,1.4]; it is a coarse feasibility search with finite number of rounds, so these bounds do not delimit the optimal value. The rate and link weights and exact fractions are recorded in output-rates.txt. Registration 6c868a719, frozen source 2312313cd. No new physics estimate is based on a failed sufficient condition. A finer interval adjacent to .3163 may be worth checking, but the present larger targets do not pass.

## 3. Implications should a nonuniform row test pass

For completeness the comparison proof of DS2b Section 1 works with these rates by multiplying each block's coupling inequality by p_B before summation. The left is Σ_i R_i u_i d_i and the response contribution of active outside k is at most θ R_k u_k d_k. Thus the full inequality keeps weights R_i until after subtracting the θ term, and then dividing by R_min yields the needed comparison. Use the boundary injection estimate of DS2g:
```
κ_* ≤ (R_max/R_min)(α+3ζt/(1−2t)),
t=β/4, ζ=w_max/w_min.
```
Every prescribed positive periodic set of rates gives finite R_min>0 and R_max independent of the torus. Freezing extra forest edges preserves R_i for each remaining active link: the original block family and its rates are kept while Q shrinks. The rest of the cube fiber and cross-cube comparisons in DS2b uses this uniform response and its exponential weighted version, so the proofs do not require that R_i be six. The rooted-forest gauge dictionary and even-factor argument of DS2c/d still apply. This algebra is separate from the failed numerical targets above.
