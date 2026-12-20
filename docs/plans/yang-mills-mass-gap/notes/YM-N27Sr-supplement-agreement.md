# YM-N27Sr — Supplement S agreement audit

## Result

**REVIEW changes** for the supplement in `notes/YM-N27-crossover-regulator.md`, lines 56–99, at `365c97ce9`.

1. Withdraw the claim that the two reducers agree to all printed digits. Four distinct selected G0 energy comparisons in S1 exceed the registered relative tolerance. Resolve and record the discrepancy under N27 §13 before treating the supplement as having passed independent reduction. Keep the registered threshold and both original outputs.
2. Distinguish new streams at (d) and (e) from an independent repeat of the crossover. Both estimates of the crossover use the same N26 endpoint (c). Retain the registered replication scores, with the covariance qualification below.
3. The registered trend signs and replication score decisions survive this paper check. The discrepancies do not establish a change of label, a new physical bound, or an explanation for the error.

## Labels

**Reproduced** from published estimates only — decision arithmetic, table differences, retained bin totals, and class-time selections. **Source-claims** for the underlying Monte Carlo estimates. **Inconclusive** for the origin of the discrepancies and the full independent-reduction gate. The covariance calculation is a first-order sensitivity check under the papers' error model.

## Evidence

Paths below use `ledger/evidence/YM-N27/` relative to the program plan. The first eight characters of the registration blob are `ebf3741f` both before gathering and on the reviewed tree. The original pre-gather commit metadata put addendum C at 15:29:27 UTC on December 19, before the first fixture receipt at 15:30:02 in `supplement/run-record-excerpt.txt`. The gathered registration commit retained the author time but has a later commit time. The second reader blob is `1896e06984aec30d018dd64038cb55d9f423fbb0`, identical to the freeze named in C3. File names in `supplement/streams.sha256` match the 15 registered new seed labels. I checked consistency of records only. I did not authenticate the streams.

### Registered comparison

`registration.md:314–318,380–397` and `second/PI-RESOLUTIONS.md` specify two reducers, the energy threshold of \(10^{-8}\) relative, and resolution of disagreements before reporting. In each of these examples the selected time is the indicated time, and even the producer standard error is below 0.1. The producer table row is line 3 of the named file in `supplement/`. Insert `second-` after `S1-` for the other file.

| Producer file | Time | Second line | Producer | Second | Relative difference |
|---|---:|---:|---:|---:|---:|
| S1-d.txt | 3 | 284 | 0.9227229850 | 0.9227229634085913 | 2.34e-8 |
| S1-e-t2345.txt | 2 | 1 | 0.7876657051 | 0.7876656101570451 | 1.21e-7 |
| S1-e-t2345.txt | 3 | 354 | 0.7449067269 | 0.7449065834797878 | 1.93e-7 |
| S1-e-t2345.txt | 4 | 707 | 0.7168836609 | 0.7168833765173542 | 3.97e-7 |

For example, at (e), time 4, subtracting even \(5.01\times10^{-11}\) for producer printing leaves a difference over \(2.84\times10^{-7}\). Either denominator gives a violation. The same time 2 and 3 differences recur in S1-e.txt. S3-e-macmini.txt line 3 at time 4 gives 0.6784678129 against 0.6784682524730389 in S3-second-e-macmini.txt line 707, or \(6.48\times10^{-7}\) relative.

I compared the 11 paired supplement tables by matching `CLASS` entries to producer class rows, checking the selected time and indexing the energy column by **selected time**, starting at zero. Across 10,526 choices all selected times agree. Of 10,501 displayed selected energies, 23 fail the threshold after allowing for printing. This counts repeated rows and fallback times. All failures occurred in G class 0. The five collections (S1 including both e files, S2, S3 desktop, S3 laptop, S3 Mac) have respectively 6, 3, 6, 4, 4 failures. The other 25 selections use time 5, outside the producer's printed 0–4 range. The corresponding four primary production tables c, d, e, e-t2345 had no such displayed failure.

All 11 labels match. Among printed variant costs, interpolated costs, their errors and interval endpoints the maximum absolute discrepancy is about \(5.74\times10^{-8}\) (S1-e-t2345.txt:463 and S1-second-e-t2345.txt:1424, MB time 5), within the separate \(10^{-7}\) tolerance. The physical interpretation of M0 as a lower bound remains withdrawn.

For a compact independent replay of the decisive row, from the plan directory run

```sh
cd ledger/evidence/YM-N27
sed -n '318p;392,397p' registration.md
sed -n '2,3p;463p' supplement/S1-e-t2345.txt
sed -n '1p;354p;707p;1424p' supplement/S1-second-e-t2345.txt
```

For the complete paper tally, the following is an equivalent comparison of the published numbers. It uses no streams.

```python
from pathlib import Path
import re

def columns(path, independent):
    time, energy, value = {}, {}, {}
    for line in path.read_text().splitlines():
        fields = line.split()
        if independent and line.startswith("CLASS "):
            key = tuple(fields[1:4])
            time[key] = fields[4]
            energy[key] = float(fields[5])
        if not independent and re.match(r"^[GEP] +[0-9]+ ", line):
            name, grid, choices = line.split("|")
            for t, chosen in enumerate(choices.split(), 2):
                key = (str(t), *name.split()[:2])
                time[key] = chosen
                if chosen.isdigit() and int(chosen) < len(grid.split()):
                    energy[key] = float(grid.split()[int(chosen)].split("(")[0])
        if line.startswith(("VARIANT ", "INTERPOLATED M", "INTERVAL ")):
            parts = line.replace("t*=", "").replace(": kappa =", "")
            words = parts.replace("+-", "").replace("[", "").replace(",", "").replace("]", "").split()
            n = {"VARIANT": 3, "INTERPOLATED": 2, "INTERVAL": 1}[words[0]]
            value[tuple(words[:n])] = list(map(float, words[n:n+2]))
        if line.startswith("LABEL "):
            label = line
    return time, energy, value, label

def compare(first, second):
    t, e, a, label = columns(first, False)
    u, f, b, other = columns(second, True)
    assert t == u and a.keys() == b.keys() and label == other
    bad = [k for k in e if abs(e[k] - f[k]) > 1e-8 * abs(f[k]) + 5.01e-11]
    worst = max(abs(x-y) for k in a for x, y in zip(a[k], b[k]))
    print(first, len(t), len(e), bad, worst)

for second in sorted(Path("supplement").glob("S*-second-*.txt")):
    compare(Path(str(second).replace("second-", "")), second)
for suffix in ["c-tau0", "d", "e", "e-t2345"]:
    compare(Path(f"production/reduction-{suffix}.txt"), Path(f"production/second-{suffix}.txt"))
```

### Source sensitivity

In `Rust/lattice-gauge/examples/dispersion_fit.rs:171–187,371–389,781–800` the producer divides sums by the count. The second reader in `second/reduce_independent.rs:986–1053,1239–1252` multiplies by a rounded reciprocal. G0 is the channel where a product of means is subtracted before the variational solve. Those operations may amplify rounding. This is a candidate diagnostic. The cause remains unverified. Check the ordered stream inputs, totals, centered matrices, variational vector and projected ratios in that order, with a higher precision reference. Include the unprinted energies and the leave-one-group samples. The archived discrepancy by itself does not tell which reducer is more accurate.

### Crossover dependence and registered scores

N27 addendum C3 explicitly combines the two standard errors in quadrature for the replication rule. `supplement/S1-trends.txt` gives −0.5237, −0.0652, −0.2342 and +0.6839. All pass the stated limit of 3. The regulator and shift comparisons report −7.5883, −3.7510 and −7.4258, −8.0508. Direct subtraction and division by the hypotenuse of the printed errors reproduce these decisions. The shared-endpoint issue concerns **replication of the crossover**. It does not call for subtracting the same covariance in either comparison between different couplings.

For each model write \(c\) for the N26 cost and \(d_i\) for the old or new cost at (d). Set \(w=0.25625,\ a=\log(45c),\ b_i=\log(c/d_i)\). By the registered interpolation (`dispersion_fit.rs:971–989`),

\[
 X_i=2.05+w a/b_i,\quad
 P_i=w(b_i-a)\sigma_c/(b_i^2c),\qquad
 Q_i=w a\sigma_{d_i}/(b_i^2 d_i).
\]

The individual variance is \(P_i^2+Q_i^2\). If the three underlying costs are independent, then the two crossover estimates have first-order covariance \(P_1P_2\), so
\[
 {\rm SE}(X_2-X_1)=\sqrt{(P_2-P_1)^2+Q_1^2+Q_2^2}.
\]

Using the interpolated rows in `production/reduction-c-tau0.txt`, `production/reduction-d.txt` and `supplement/S1-d.txt` gives

| Model | Correlation | SE of difference | Adjusted score |
|---|---:|---:|---:|
| M0 | 0.6081 | 0.0111291 | −0.7758 |
| MA | 0.3708 | 0.0128410 | −0.0784 |

The M0 discrepancy thus exceeds 0.7 standard errors under a covariance-aware comparison but stays well within 3. The original rule is conservative here. Even directly comparing the two (d) endpoints gives about −0.81 and −0.079. A shared fluctuation at (c) can shift both crossovers in the same direction with little effect on this replication check.

The two S1 bin receipts give 612 and 435 complete bins. Retaining \(8\lfloor B/8\rfloor\) per stream gives 592 and 408 bins, hence 59,200 and 40,800 analyzed measurements, consistent with the pooling instruction in N26 §6 and `dispersion_fit.rs:341–354`. At the specified M0 time 2 the largest separate CPU versus GPU contrast is about 1.57 standard errors, (e) laptop against Mac.

## Not done / not checked

No raw-stream access, rerun, new measurement, tuning or change to the source results. The comparison of archived summary columns leaves unselected energies, equilibrium, error coverage and actual trajectory limits unchecked. No physical mass-gap or continuum inference follows.

## Resume here

Resolve the G0 discrepancy at the existing tolerance before relying on the independent-reduction claim. Report any unrecoverable gate or missing header check explicitly. Keep the registered replication decisions separate from the covariance-aware sensitivity check.
