# YM-R67 evidence

Exact finite control for [the note](../../../notes/YM-R67-periodic-cover.md): three-dimensional Z2 lattice gauge theory on B = C_t x T^2_m and its time double D = C_{2t} x T^2_m, expanded in u = tanh(beta).

| File | Content |
|---|---|
| `cover_z2.rs` | Standard-library Rust. Method A: exact transfer trace Tr T^n as integer polynomials truncated at order K, then n[u^n] log Z. Method B: all connected closed plaquette sets (polymers) up to K plaquettes, one- and two-polymer clusters with Ursell coefficients, classified by covering monodromy in B and by deck-meeting link support in D. Optional: Gray-code enumeration of the whole two-cycle space of B; dense floating transfer trace (m = 3). |
| `m3t2k17.txt`, `m3t3k17.txt`, `m4t2k13.txt` | Outputs of the three runs in the note. |
| `kp_constants.rs`, `kp-constants.txt` | Constants of the Kotecky-Preiss tail bound of the note, item 3. |

Build and run from the plan directory (any scratch directory for the binaries):

    rustc --edition 2021 -O -C overflow-checks=on ledger/evidence/YM-R67/cover_z2.rs -o <scratch>/cover_z2
    <scratch>/cover_z2 3 2 17 gray full=0.05,0.1,0.15,0.2
    <scratch>/cover_z2 3 3 17 gray full=0.1,0.15,0.2,0.25
    <scratch>/cover_z2 4 2 13
    rustc --edition 2021 -O ledger/evidence/YM-R67/kp_constants.rs -o <scratch>/kp_constants
    <scratch>/kp_constants

Each `cover_z2` run asserts, order by order through K:

1. `transfer trace = slice enumeration` for B and D (and, with `gray`, `= Gray-code enumeration` of the two-cycle space of B, which does not use the slice decomposition);
2. `cluster sum over all clusters = log transfer trace` (completeness of the one- and two-polymer expansion below order 3 x minimal polymer size = 18);
3. `lifting bijection`: deck-free D clusters sum to twice the trivial-monodromy B clusters, also when restricted to clusters meeting the cut (slice 0 of B, slices 0 and t of D);
4. `kappa(transfer) = 2 R_B - R_D`.

It prints `CHECK ... pass` for each and exits with status 1 on any failure. Table columns are explained in the output header; cluster sums are printed in units of 1/2 so that they are integers.

The integer arithmetic uses i128 with overflow checks enabled. The m = 4 run holds the truncated transfer powers in hash maps and needs a few GB of memory.
