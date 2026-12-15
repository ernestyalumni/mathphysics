# YM-N22 format extension (G6 coupling)

The N20 record layout (`ledger/evidence/YM-N20/format.md`, freeze `0cc7145a`) is unchanged:
ASCII header `N20v1 n=N beta=B seed=Z start=hot|cold warm=K draws=M stride=S`, then little-endian records of `76+8*n³` bytes.

**Allowed couplings for the N22 G6 successor sampler** (`Rust/lattice-gauge/examples/joint_boundary_swap.rs` on `ym/YM-N22-longer-seed-design`):

| n | beta values |
|---|---|
| 6 | 0 (Haar), 2.3898 (N20/N20b/N21), **2.3235 (N08 G6 / this packet)** |
| 8 | 0 (Haar), 2.4734 (N20 side-eight) |

Rust `Display` renders `2.3235` exactly as that decimal string. The historical N20 `format.md` text listing only `0, 2.3898 or 2.4734` is left as the freeze-time document; this file is the successor coupling table for N22.

CPU `joint_boundary_swap audit` fixtures after the assert change: see `audit-fixtures.txt` (PASS).
