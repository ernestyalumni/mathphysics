# NA1rs offline cube-noise decomposition registration

This is a design-only analysis of the already sealed pilot raw file
`pilot.txt`, SHA-256
911b2377876ffaac0119feea2c8cbde1e22f72ca520cc2e72cc5656affce39b3.
Its registered result is 7c4ab7cb05f643807eca8e45ee73fbe0538c5a66
and its sample-allocation design is
9343e62879a8534732464da0f395a6bde72f4a36. No new outer or inner field
is sampled.

## Formula and grouping

For each of the six raw component values at flow step 5, and each
configuration i=0,...,299 and cube draw j=0,...,7, retain the two
signed weighted contributions of interest:

    L_ij = w_ij (F1_ij-F2_ij)^2 / 2,
    G_ij = w_ij (O_i-G1_ij)(O_i-G2_ij) - L_ij.

Here the observed value and all four labeled fork values are for
the same component; the metadata specify w=1/(n^4 q).
A duplicate corner remains a separate draw j.

For H=L,G define

    Hbar_i = (1/C) sum_j H_ij,
    b_i = sum_j (H_ij-Hbar_i)^2 / (C-1),
    B = (1/N) sum_i b_i.

The variance divisor is 7 (C-1), not 8. The cube means are
the only data used for the outer delete-block jackknife. For
k=12 and k=25 independently, use contiguous blocks
block(i)=floor(k*i/N). Let h_b be the mean of the Hbar_i whose
block is not b, and hbar the average of these k leave-block means.
The empirical standard error is

    s_k = sqrt[(k-1)/k sum_b (h_b-hbar)^2].

Block membership is by the original configuration identifier, not
cube draw, label, or component. The exact design uses N=300,C=8.
Both groupings divide N equally. Report h=(1/N)sum_i Hbar_i and

    effective_total = N s_25^2,
    within_component = B/C,
    A_raw = effective_total - within_component,
    A_planning = max(0,A_raw),
    raw_share = within_component/effective_total if effective_total>0,
    planning_share = within_component/(A_planning+within_component)
                      if the denominator is positive.

If either share is undefined return JSON null. The raw share is
allowed to exceed one. The planning floor applies only to the
outer variance coefficient A, never signed G_ij or a reported
empirical endpoint. Report the negative A_raw itself if present.
This decomposition is heuristic for the finite block estimates and
the independence idealization. It includes translate variation and
outer autocorrelation in the effective outer coefficient.

The diagnostic 12-block ratio is s_12/s_25 if s_25>0, otherwise null.
The allocation note's diagnostic flag triggers if either primary
component H has s_12>1.5*s_25. This remains a diagnostic and does
not alter the already registered 25-block narrowness decision.

## Output contract and independent agreement

A single JSON object has the following structure.

- `raw_sha256`, `configs`, `cubes`, `steps`.
- `components`: six entries in raw component order, named
  center, broad, half_wave_0, half_wave_1, half_wave_2, half_wave_3.
  Each has `component` and objects `L`, `G`. Each H object
  contains `mean`, `B`, `se_12`, `se_25`, `effective_total`,
  `within_component`, `A_raw`, `A_planning`, `raw_share`,
  `planning_share`, `se12_over_se25`.
- `screen`: `G_planning_share` for the broad component,
  `t40_cost_C8`, `t40_cost_C32`, `cost_ratio`, `diagnostic_flag`
  and `selected_C`. The counts are the sum of outer link updates,
  fork conditional link updates, and flow link steps from the
  allocation design. For t=40, C8 gives 36,372,480 and C32 gives
  44,974,080, ratio 1.2364864864864864. Select C32 iff the defined
  broad G planning share is at least 0.5 and the cost ratio is at
  most 1.6, else C8. This is the screen choice only.

The two authors independently compute the decomposition directly
from the raw pilot. Require agreement on every reported numeric
field (absolute difference <= 1e-9 max(1,|a|,|b|)) and exact
agreement on names, counts, hash, selected C, diagnostic flag,
and defined/undefined fields. The old frozen readout supplies
another check that each of the 12 means and 25-block standard
errors agrees, but cannot supply the new B or A coefficients.

## Execution gate

Freeze this document and both implementations before calculating
the decomposition. Verify the sealed raw input and use only the
single historical dataset. Record the fresh desktop CPU sample and
bounded one-niced-CPU claim/release. Preserve both results and hashes.
No t40 acquisition, no new GPU claim, and no new coverage assertion.
