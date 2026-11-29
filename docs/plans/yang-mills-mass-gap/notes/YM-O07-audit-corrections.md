# YM-O07 — audit corrections implementation

Date: 2026-11-28 UTC. Tracker: `local:28`.

## Result

Implemented the YM-O07 corrections and the follow-up findings in `REVIEW-2.txt`. Codex reviewed the corrections and then integrated them with the newer spectral section on master. The implementation and initial review evidence below precede that rebase.

The corrected spectral direction is:

\[
 \kappa(n)\ge F(\min(s_{\rm low},1)),\qquad
 F(s)=\log\frac{(1+s)^2}{1+s^2}.
\]

A certified lower bound \(F(\min(s_{\rm low},1))\) strictly above \(1/80\) therefore excludes a seed; a value at or below the threshold does not decide. Any subset of distinct excited eigenstates with justified multiplicities and genuine energy upper bounds suffices for \(s_{\rm low}\); neither an exhaustive spectrum nor operator normalization is required. Certifying existence instead requires an upper bound on \(\kappa\), for example control of the entire excited trace. Archived numerical output neither certifies nor excludes a seed.

## Labels

- **Implementation:** complete pending independent Codex final validation; **not accepted**.
- **N06 archived replay:** exploratory central values and fixed statistical offsets, not certified energy bounds, confidence intervals, or production uncertainties.
- **N06 resampling:** synthetically validated reusable tooling only. Production streams, correlations, and alignment remain unresolved.
- **Crossings:** sampled-range heuristic statistics; neither crossing nor non-crossing establishes seed existence or nonexistence.
- **Statement audit:** finite seeded instance search, not semantic-equivalence proof or Lean kernel verification.
- **Historical outputs:** preserved unchanged. Archived N05/N06 frozen-vector/frozen-\(W\) uncertainties were not regenerated.

## Evidence

### Source corrections

- `notes/YM-N06-spectral-seed.md`, `tasks/YM-N06.md`, `analyze.py`, `analyze2.py`, and `resample.py` now use the corrected exclusion direction and included-state trace inequality, withdraw the blanket \(n=4,6\) exclusion, retain sampled ranges, distinguish statistical offsets from bounds, and distinguish same-energy scales from independent Teper-scale comparisons. The crossing spread is descriptive, not a scaling-precision measurement.
- `yang-mills-status.tex`, `yang-mills-finite-torus.tex`, and `yang-mills-lattice.tex` state that \(n\mathsf m(2n)\ge K_*\approx5.07\) is a necessary consequence of a short-side seed on the transverse spatial torus of side \(2n\), not a premise of the reduction. The main equation introduces \(K_*\) and the exact value \(5.068759099897536862\ldots\). The old whole-defect number remains only in historical research records.
- Complex-observable centering retains \(-|\langle\Omega_k,A\Omega_k\rangle|^2\); the absolute square cancels the vacuum term for complex \(A\). The focused check \(A=iI\), \(t=0\), gives zero rather than the incorrect value \(2\) obtained by omitting the modulus.
- SU(2) character sums include every positive \(n=2j+1\), including half-integer-spin sectors, and preserve \(Z_{\rm abs}=e^{-\beta V}Z_{\rm shifted}\). Prompt, implementation, manuscript, and tests agree.
- `glueball_fit` refits variational vectors and covariances at every outer/double deletion, requires equal pooled block sizes, and rejects invalid fits/covariances without forming an error bar from successful deletions only. It reports `cfgs.len() - bins_per * size` trailing measurements, requires positive values before either mass ratio, marks bad diagnostics/windows `unavailable` while preserving valid output, and errors if no fit window is valid. Input and full/delete/double-delete GEVP failures remain fatal; successful output syntax is unchanged.
- N06 replay/bootstrap outputs use separate caller-supplied locations, exclusive creation, exact-manifest-byte SHA-256 binding, explicit synthetic/production labels, and no inferred cross-ensemble alignment. Invalid resampled correlators/GEVP fits are fatal.
- Capability, PDD ownership, README, BOARD, HANDOFF, and statement-audit limitations were refreshed without deleting historical records or claiming prompt regeneration.

### Commands and receipts

Let

```bash
OUT=/home/propdev/.openclaw/workspace/workspace2/Data/Reviews/mathphysics-corrections-2026-11-28
export TMPDIR="$OUT/tmp"
export CARGO_TARGET_DIR=/home/propdev/.openclaw/workspace/workspace2/Data/Reviews/mathphysics-audit-2026-11-28/cargo-target
export PYTHONDONTWRITEBYTECODE=1
```

The full default lattice suite completed before the final standalone-example/documentation/Python changes:

```bash
taskset -c 0 cargo test --offline --locked --manifest-path Rust/lattice-gauge/Cargo.toml
```

Result: **62 integration tests passed, 0 failed**; log `logs/lattice-tests-final.log`. This includes **5/5 character tests**. It was not rerun after Review 2, as requested.

Final standalone example tests:

```bash
taskset -c 0 cargo test --offline --locked --manifest-path Rust/lattice-gauge/Cargo.toml --example glueball_fit
```

Result: **7 passed, 0 failed**, including negative-pair rejection and late-bad-window/earlier-fit coverage; log `logs/glueball-fit-tests-review2.log`.

Corrected archived replay:

```bash
python3 docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N06/analyze.py \
  --output-dir "$OUT/n06-replay-review2"
python3 docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N06/analyze2.py \
  --reduction "$OUT/n06-replay-review2/reduction-audit.json" \
  --output-dir "$OUT/n06-replay-review2"
```

It reproduced conditional fixed-offset crossings \((n,x,\beta)=(4,1.890,2.208),(6,1.856,2.353),(8,1.839,2.442)\). The momentum models have no sampled crossing for \(n=4,6\); for \(n=8\), the glueball and transverse models give \((2.354,2.372)\) and \((2.422,2.363)\). Logs: `logs/n06-reduction-review2.log`, `logs/n06-crossings-review2.log`.

Synthetic validation:

```bash
python3 docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N06/validate_resample.py \
  --output-dir "$OUT/n06-synthetic-review2" --replicates 24
```

Result: **PASS**, all 12 listed checks; paired correlation `1.0`, maximum central constant-shift difference `1.4432899320127035e-15`. Receipt `n06-synthetic-review2/validation.json`; log `logs/n06-synthetic-validation-review2.log`.

The earlier reviewer-supplied NumPy/SciPy periodic fixture matched the nested fitter at printed precision (`am = 0.4357(285)`, `chi2/dof = 1.10`), and the constant-shifted fixture gave byte-identical analysis output. Those fixture runs preceded the final diagnostic/window-validation changes; Codex will rerun targeted end-to-end validation. Prior receipts remain under `reviewer/` and `logs/periodic-*.out`.

`git diff --check` passed. Generated artifacts remain under `$OUT`, outside Git.

## Not done/not checked

- Production N06 raw paired correlator streams are absent. Production uncertainties, correlations, block alignment, crossing intervals, and regenerated production crossings remain **not done**; synthetic PASS does not supply them.
- No new Monte Carlo, CUDA, production fit, or continuum mass-gap claim was made. Autocorrelation/block-length sensitivity, thermalization, finite-time and spectral-model systematics remain separate.
- The final independent NumPy/SciPy and constant-shift fixture rerun is assigned to Codex after the final fitter changes.
- Per Codex instruction, this round did **not** rerun the full lattice suite or build PDFs. Final master/screen PDFs, page/warning/overflow inspection, and matching build receipt remain for Codex; no final PDF verification is claimed here.
- Statement-audit PASS remains a finite-search result, not semantic-equivalence proof. No Lean kernel verification of the manuscript corrections is claimed.
- Codex acceptance is pending. All source changes are intentionally uncommitted for independent review.

## Independent review completed

Codex accepted the working changes after the two review rounds. The final Rust CLI matched the independent SciPy fixture and passed the constant-shift, trailing-measurement, incomplete-input, and unequal-block checks. The archive replay and synthetic bootstrap passed, including interpolation between adjacent sampled couplings. Both PDF editions rebuilt with zero LaTeX warnings. The 647-page master has 47 overfull boxes and the 347-page screen edition has three. Every build input and both PDF hashes matched the receipt. The final evidence is in `Data/Reviews/mathphysics-corrections-2026-11-28/CODEX-REVIEW.md` on Expansion. The source remains uncommitted for integration review.

## Rebase integration

The spectral section added in `6222fdb` supplies the sharp trace threshold \(s_*=(1-\sqrt{1-y^2})/y\), with \(y=e^{1/80}-1\). The rebased manuscript uses \(K_*=-\log s_*\approx5.06888\). The initial audit above used a slightly weaker necessary bound. The direct measurements and exploratory crossings from master retain the corrected interpretation, and the November 28 preregistration for \(n=16\) is preserved verbatim after a separate interpretation note.

The rebase check reproduced the sharp threshold and verified the archived crossings to absolute tolerance \(10^{-12}\). The paired bootstrap validator passed all 12 synthetic checks. The offline Rust rerun passed five character tests, seven fitter tests, and one statement-audit test. The rebased Rust and numerical analysis files are identical to the versions in the initial independent review. Rebase receipts are in `Data/Reviews/mathphysics-corrections-2026-11-28/rebase-0e11f8a/` on Expansion.
