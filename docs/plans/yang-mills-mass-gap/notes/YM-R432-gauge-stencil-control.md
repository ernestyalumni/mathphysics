# YM-R432. Exact local-transfer controls on an interacting finite gauge cube

## Result

The exact orbit reader and independently authored Claude Opus 5.5 character reader agree byte for byte on all 74 registered rows of the interacting periodic \(\mathbb Z_2\) control on a spatial \(1\times1\times2\) slice. This includes all eight center sectors, five inserted periodic traces, and the vacuum-normalized transfer moments. The calibrated periodic inequality detects both registered single-pair violations that pass the ordinary finite-period sign. The mixed and omitted-direction controls exhibit different ways a restricted measurement can miss a slow mode.

## Labels

**Reproduced** for the deterministic finite gauge transfer, its registered signs, and the directed normalization check. The two contractions used separately authored implementations frozen before any execution. **Inconclusive** for the interacting SU(2) contraction and for the continuum mass gap.

## Evidence

Use the absolute normalization, geometry, and couplings in `ledger/evidence/YM-R432/design.md`. The reader schema and hand predictions were frozen before execution at `3edcf5e9`. The orbit source was frozen at `871de415` and the blinded Opus character source at `41f7248c`. The exact decision code was frozen at `bbfa45e6`. It initially failed to parse a starred subscript under Python 3.10. Commit `b9297491` fixed the parser syntax. Both original reader files were preserved and passed the unchanged decision rule.

### Periodic readings

Both contractions preserve the six spatial plaquettes, including the collapsed-direction multiplicities, and the noncommuting temporal and spatial factors. In the raw period-six traces the registered neutral plaquette ratio is \(D_2/D_1=64/561\). At \(q=1/8\) the uncalibrated three-time sign is positive, and calibration makes it negative. At the exact target transition ratio it is zero. The winding loop gives together
\[
  \big(C(1),C(2),C(3)\big)=\frac{(1028,272,128)}{4097},
  \qquad D_2/D_1=4/21 .
\]
At \(q=1/5\) the uncalibrated and calibrated signs are positive and negative, respectively. Calibration gives zero at \(q=1/4\). For the mixed insertion, the \(\mathbb Z_2\) center cancels the cross terms, and the sum remains positive despite the slower winding transition. The one-direction insertion gives a positive apparent pass at \(q=1/5\), while symmetrization with its adjoint restores the negative sign. The independently authored reader rejects dropping any duplicate nonconstant face and checks that no center sector can be omitted from a trace.

### Vacuum-normalized readings

On the one-column mixed dictionary the direct three-time signs at \(q=1/16,7/100,1/12\) are negative, negative, positive. The respective cubic enclosures verify failure, are unresolved despite a known positive cubic value, and verify a restricted pass. All three have relative width below \(1/250\). Enriching to the two exact eigenvector columns makes the width zero. Omitting the slow neutral column gives a restricted pass at \(q=1/10\) while that column fails. The full centered neutral sector passes at \(q=1/2\), while the lowest charged modes fail. The independently enclosed normalizer using a \(10^{-12}\) square-root grid preserves the three strict endpoint decisions and the unresolved interval. All decisions use exact arithmetic.

### Reproduction

From `ledger/evidence/YM-R432` with an existing scratch directory:
```sh
python3 -I -B orbit.py > "$OUT/orbit.jsonl"
python3 -I -B character_opus.py > "$OUT/character.jsonl"
python3 -B verify.py "$OUT/orbit.jsonl" "$OUT/character.jsonl" > "$OUT/verify.txt"
(cd "$OUT" && sha256sum -c "$MANIFEST")
```
Set `MANIFEST` to the absolute path of the checked-in `seal.sha256`. The manifest records the pooled raw agreement and final reducer output. The experiment used one CPU. No device-specific arithmetic was needed.

## Not done / not checked

GAP: This fixture has two collapsed spatial directions, a finite gauge group, and a small exact transfer. Raw calibrated signs still aggregate transitions from all initial states. The local and sector-restricted tests yield no all-sector continuum lower bound. The error of a large interacting SU(2) tensor contraction, the dictionary limit, and the Wilson return remain unverified.
