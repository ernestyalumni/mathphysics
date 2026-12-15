# YM-R492. Temperature-exchange scout on the full Wilson seam

R482 bfff97e4 attained flat occupancy and mode agreement
while both trajectories drifted between halves. This
short scout changes the whole-state moves, using the
same gauge system and frozen stage bias on the \(4^4\) box.

Use betas \(1.75,1.85,1.95,2.05,2.15,2.25,2.32,2.3898\).
Use the R482 joint sampler on every rung, with the
common frozen bias. Every 16 composite updates propose
disjoint adjacent swaps with alternating lower-rung parity,
starting even. Exchange the entire (field, stage, origin)
while preserving each slot's beta, independent RNG
streams, GPU handle pool, and sweep counts. For
\(S(U,k)=\sum_p\eta_{p,k}\tau(U_p)\), the log ratio is
\[
 L=(\beta_{i+1}-\beta_i)[S(U_i,k_i)-S(U_{i+1},k_{i+1})].
\]
The stage biases cancel. Accept when \(\log V<\min(0,L)\).
Use the native Philox swap stream
\((9492000000+\mathrm{chain},\mathrm{global\ update},
 i,\mathrm{chain})\). Native rung sequence seed is
\(9492100000+10000\mathrm{chain}+100i\), with replica
\(\mathrm{chain}\cdot8+i\). Four independent chains,
0,1 on desktop, 2,3 on laptop. Hot at even chain+rung
and cold otherwise, with initial stage 0 and 16 respectively.

Burn 1024 composite updates, then record 1024 exchange
barriers. Keep the parity schedule and tag propagation
continuous. Each attempt logs:

    SWAP chain barrier update rung stage_i stage_j tag_i tag_j S_i S_j log_ratio uniform accept

Store the two pre-swap full fields in the existing
R491 little-endian quaternion convention at postburn
ordinals 15 and 16 of each consecutive sixteen barriers,
for all their attempted swaps. The consecutive pair
audits both pairing parities, including the high rung.
Give each field a unique chain/barrier/rung/slot key.
At postburn ordinals 3, 7, ..., 1023 report the high-rung
stage and raw and joint conditional endpoint weights
after exchange, using color zero with no new update.
Every sixteenth-block ordinal 15 audits the pre-swap
fields of both parties to the active high-rung exchange.
The independent reader recomputes the high posterior
there on the selected post-swap field.
Retain high-rung occupancy and log odds with the
-0.9 correction. Independently recompute all swaps
from their energies and Philox, and all audited
energies from the companion fields via complex matrices.
Require exact decisions, parity and tag permutation,
and energies within absolute 2e-10.

Predict minimum adjacent acceptance .08, one complete
temperature excursion per chain, and both seam stage
endpoints visited in each chain at the high rung.
Freeze both readers and binaries before collecting data.
If any prediction fails, preserve it before considering
a longer run. Budget up to one hour per RTX with fresh
claims. Only descriptive finite-trajectory diagnostics
are registered. This is not the official N22 measurement.
