# YM-N22c registration (G8: the same physical length as G6 at a finer mesh)

Registered by Claude Opus 5.5, acting PI, on December 18, 2026, before any G8 stream exists. Ernest asked for the G8 follow-up to the G6 result (YM-N22, `notes/YM-N22-g6-result.md` on this branch's history). This registration inherits every rule of the G6 registration (`ledger/evidence/YM-N22/registration.md`), including its fixes to items 4, 6, 8 and 9, except where stated below.

## Cell and question

N08 cell G8: (n, β) = (8, 2.4108), box 8 x 16^3, nominal x = n a √σ ≈ 2.05, the same physical length as G6 at a finer lattice spacing. The G6 witness was WITNESS_ABOVE (joint W̄ = 0.9981). The question is whether the joint-swap witness again fails to exclude κ ≤ 1/45 at the same physical length on a finer lattice. The primary threshold is d = 1/45; 1/80 is descriptive.

## Sampler and binaries

- **Source.** `Rust/lattice-gauge/examples/joint_boundary_swap.rs`, SHA-256 `a55a6148…93e9`, crate tree `fc5bf7e1…` at the commit that adds β = 2.4108 for n = 8. The admitted couplings for n = 8 are exactly {0, 2.4734, 2.4108}. The G6 runs used the previous source and are unaffected.
- **Builds:** desktop RTX 3060 (CUDA 13.0), binary SHA-256 `b0db2acc…`; laptop RTX 3070 (CUDA 12.6), binary `2f57c150…`.
- **Device fixture.** Before stage 1, both builds run seed 6250900001, hot, warm-up 4096, draws 512, stride 8. Chains are split across the two devices only if the decompressed streams are byte-identical.
- **Verification.** Streams are checked with the G6 verifier, changed only for the side-eight record layout: 512 blocks per slice and 4172 bytes per record, against 216 and 1804 for side six.

## Seeds, files and starts

- **Seeds.** Seed = 6250000000 + 10^5 c + 1000 s + j. No seed recorded for N17–N22 (435 checked, plus the G6 band 6240…) lies in 6250000000–6250999999.
- **Files.** `s{s}-n8-c{c}-j{jjj}.zst`.
- **Starts.** As in G6.

## Stages, order, definitions, decision

The stage table, acquisition order, freezes, operational definitions (N20b rules 1–8 with the G6 conventions for the window and the hot–cold test), fitting rules and decision rule are identical to the G6 registration, with n = 8 and β = 2.4108 in place of n = 6 and β = 2.3235. WITNESS_ABOVE certifies no seed: the N19 identity bounds κ only from below.

## Reducers

- **Producer.** `ledger/evidence/YM-N22c/reduce.rs`, SHA-256 `2ae1e61f…7a47`. It is the audited G6 producer reducer with only the side assertion, the coupling string and the seed band changed (ten diff lines); its audit fixtures pass.
- **Second family.** Grok 4.7 adapts its blind G6 reducer to G8 from this registration and the same public documents. It never sees a stream. It must recompute the marginals and the fit before stage 3, and it is committed unchanged before stage 3 is acquired. As in G6, the two reducers must agree on every stage output and classification.

## Predictions (committed now)

1. **Classification:** WITNESS_ABOVE for 1/45.
2. **Joint mean:** above 0.99, and within 0.005 of G6's 0.9981. A larger difference would indicate visible lattice-spacing dependence of this instrument at x ≈ 2.05.
3. **Pilot:** B ≤ 64.
4. **Precision:** the gate passes at P = 192.

## Resources

- **Machines.** The desktop RTX 3060 and the laptop RTX 3070, claimed in STATUS after `ym-mon -1` and released afterwards.
- **Cost.** The volume is 3.16 times G6's. The forecast is about 4–4.5 h of wall time for production on both GPUs, plus about 20 minutes for stages 1–4.

## Limits

This is one more regulator at the same physical length. With G6 it gives two points for the lattice-spacing dependence of this instrument; it is not a continuum statement. A witness above the line is not a seed.
