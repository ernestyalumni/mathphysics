# YM-R134Lr | Auditing the full Wilson integrals, both endpoints and oriented links

## Result

Accept the two finite implications of YM-R134L at source revision `133c0af9`, with exposition and transcript at `199b7a24`. The sample margin is eventual for each fixed set of parameters. No physical starting inequality has been proved.

For a fixed gauge datum and a fixed isotropic `β ≥ 0`, write \(Z(t,s)\) for the full normalized product-Haar integral of \(\exp(-\beta\,\mathrm{spaceEnergy})\) on sides \(t,s,s,s\). Write \(K_m=2\log Z(m,2m)-\log Z(2m,2m)\). The exact quantitative reading follows in the evidence.

## Labels

**kernel-checked** for `YMR134.wilson_growth`, `wilson_ratio`, `wilson_graph_margin`, their `_wide` counterparts and the thirteen `YMR134.Audit` declarations listed in the two transcript suffixes. **reproduced** for the common reports in the specified offline Lean 4.35.0 replay. **source-claims** for review judgments. The two mathematical readings and two follow-up probe readings are separate sessions of Opus 5.5. The fresh compilation and source checks were conducted by Codex, using the same pinned toolchain as the submission.

## Evidence

### Quantitative statements

Both rows give
\[
 C K_n\le(C K_m)^{n/m}\quad(n\ge m\ge M,\ K_m\le D).
\]
For \(K_m\le d\le D,\ d>0,\ q=Cd,\ z=q^{n/m}\), they also give \(Z(n,2n)^2/Z(2n,2n)-1\le A z\).

| \(M\) | \(D\) | \(C\) | \(A\) | maximum \(q\) |
|---:|---:|---:|---:|---:|
| 128 | \(1/18\) | \(17\) | \(18/289\) | \(17/18\) |
| 512 | \(1/17\) | \(1699/100\) | \(425/6796\) | \(1699/1700\) |

At sufficiently fine graph sample resolution there is one normalized spectrum \(0\le w_i\le1\) with \(w_o=1\), \(w_i^m\le q\) for \(i\ne o\), and \(\sum_{i\ne o}w_i^{2n}<9z^2/16\). In particular each remaining \(w_i^n<3z/4\). The sample threshold may depend on \(n\). The ratio admits the cap endpoint. The zero-cost case of growth takes no positive \(d\).

### Replay

Registration `1db2da4c` and extensions `f9c89162` and `6c2a2092` precede their respective tests. Sources of the additional probes are `aff9bc5f`, `f3bbbbb9` and `fee66995`. The three fresh builds start from the same 26-file dependency chain. Each row includes all earlier probes.

| Last file | Files | Axiom reports | Full transcript SHA-256 |
|---|---:|---:|---|
| RawEndpoint | 27 | 62 | `746e1aa76c089fe738b5fdb97fcbbbaa4cd4ec11cea5360f3101b52b194e0510` |
| OneLink | 28 | 67 | `eb9614bcab1dd8efd7858977acd462ffce28738495cc358ee59e571b15307d33` |
| AxisProbe | 29 | 71 | `400184356f5612d77501abe872f03dd234296a724ca846aa7a73b2d85ba346c3` |

Under `ledger/evidence/YM-R134Lr`, `endpoint.txt` and `orientations.txt` archive the exact new suffixes. `verify.py` reconstructs the records from the common prefix, checks the three digests, both later driver hashes, all three added source hashes and their exact requested reports. Its full mode ran successfully on the two independent staging directories and the three replay logs. It calls `compare.py` for each staging directory. No proof checker is invoked by either comparison script.

1. Read the original ten files at October revision `3456e5e75cf8d4cd558955a5c7638fba2d68f464` and eight earlier evidence files. Regenerate from `YM-R134L/stage.py` into two separate absent output directories. Both sets of sixteen staged files matched byte for byte. The six ordered cut pairs, three split markers and the two measurable-function replacements have the expected occurrences. Other one-time replacements are guarded in the stage. In particular the generated code uses the updated measurable-function syntax and resolves the finite product and positive-side equality proofs. This checks a selected port of the pinned mathematics.
2. Rebuild with `check.sh`, `semantic.sh` and `axis.sh` in separate empty compilation directories inside the prescribed offline image. Each takes the evidence directory and the staged directory as arguments. All 26 shared source digests and 58 requested reports matched the submission, apart from the driver status label on completion lines. All 13 additional reports use subsets of `propext`, `Classical.choice` and `Quot.sound`.
3. Run `python3 -I -B verify.py OCTOBER STAGE1 STAGE2 LOG27 LOG28 LOG29` from the audit evidence directory using these input directories and logs. The short form with just `OCTOBER` checks the paired cuts, archived digests and added probes only.

### Reading the statements

- The endpoint test restates the integral over all positive links, including its sign and all four sizes. The first report questioned the last step of `graph_trace_limit` because an excerpt had ended early. The complete source finishes by conversion using the limit and reflexivity. The second reader saw the completed attachment, and the replay includes it. The graph margin is a fact about sampled matrices. No assertion of eigenvalue convergence, centered decay or uniform resolution follows.
- `actual_price` unfolds to \(1-\operatorname{Re}\operatorname{Tr}(g)/\dim\). `actual_probability` unfolds the full product law. `zero_coupling` checks normalization for every index. It cannot detect an error in the action at positive coupling.
- A field with a single marked positive link of direction \(k\) and group value \(g\) costs \(6\,\mathrm{price}(g)\) if each other side is at least two. The marked side itself may have period one. For each of the three transverse axes the two contributing base points are the marked vertex and its backward neighbor. The ordered plane has \(g,g^{-1}\) when \(k\) is the first slot, with the signs exchanged in the second slot. `first_slot` and `second_slot` inspect the loop before using the price. The simplifications use `Gauge.price_one` and `Gauge.price_inv`. A side of two is allowed because the two base points are distinct.
- For a concrete witness take all sides two, the origin and \(g=-I\) in the fundamental representation of \(SU(2)\). The price is 2 and the energy is 12, whereas counting each orientation twice gives 24. Taking only the marked side down to one preserves the witness. These are paper instantiations. The theorems for general gauge data include the trivial group and make the exclusion of twelve prices conditional on a positive price.

### A separate paper check of factor order

The six-price check cannot distinguish a swap of neighboring factors. To distinguish the group-valued loops, take a base point \(z\), distinct axes \(i<j\), all sides two, and set \(U_i(z)=i_{\mathbb C}\sigma_1,\ U_j(z+e_i)=i_{\mathbb C}\sigma_2\). Every other link is the identity. The ordered product is \(-i_{\mathbb C}\sigma_3\) by \(\sigma_1\sigma_2=i_{\mathbb C}\sigma_3\), while the swap gives \(+i_{\mathbb C}\sigma_3\). The two prices coincide. For a price-sensitive check add \(U_i(z+e_j)=i_{\mathbb C}\sigma_3\). Its inverse is the third factor. The two products become \(-I\) and \(I\), of prices 2 and 0. These explicit examples concern the single plaquette at \(z\). They do not compute the rest of the action and are outside the kernel replay.

### Referee records

| Scope | SHA-256 of original response |
|---|---|
| Two-calibration derivation, missing excerpt and margin scope | `c37b5f4bfbf337e445041a60315a9c12fd9d86fc3dcc825cf16c2f7d905ed142` |
| Wilson attachment, full trace ending, regeneration requirement | `71fe51e3ffbb6cc9faa78ca02b9335840d5baca025f3b8cc58b4bfc03298a806` |
| Axis zero, required second slot and normalization | `d2cb238748d692d4a42bed26abb5c8d333a3656ef955392b87228330ca49f985` |
| All-axis link placement and residual blind spots | `c022b920376d7187ce08d449a4eebebda86bb0e5d89de3ddef7d3721c8d2ff57` |

## Not done / not checked

A single nonidentity factor cannot test general noncommutative factor ordering. A period-one transverse direction is outside the six-price claim, including a marked spatial link with time extent one. The scalar bounds and graph margins are proved through the full source chain independently of this diagnostic. The audit does not compile the entire original project in its original environment or employ a second independent kernel. The physical seed, observable attachment and continuum reconstruction are open.

## Resume here

Formalize the noncommuting diagnostic at group and price level. When quoting a calibration, keep its minimum side, endpoint, prefactor and rate together. For a returning-scale application, verify the scale, frequent seed and matching hypotheses separately.
