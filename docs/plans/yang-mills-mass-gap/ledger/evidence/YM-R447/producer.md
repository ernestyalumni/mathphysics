# Running the R447 even-flow producer

The electric reader requires Python 3.10 or later and the standard library. It uses the even-flow and center-charge representation of R413. It constructs a neutral binary basis from indexed spatial face masks, retains all masks of length-one planes, and uses a fresh exact Walsh autocorrelation for the period-two electric coefficients in each charge sector. The first three twist bits act only through the final sector character sum. The remaining bits change the marked spatial face coefficients before either trace.

Use an external output directory and follow the registration in design.md before executing any mode. Freeze both independent sources and the rational reducer before starting the pilot.

```sh
python3 -I -B electric.py pilot > "$OUTPUT/electric-pilot.rows"
python3 -I -B electric.py full > "$OUTPUT/electric-full.rows"
python3 -I -B electric.py full --mutant swap-01-23 > "$OUTPUT/electric-swap-01-23.rows"
```

The pilot emits 384 rows for the first and last shapes. The full and mutant modes emit 960 rows each. The full run checks one-site indexed face multiplicity, the constant-weight case, the inverse Walsh autocorrelation normalization, and the distinct single-plane responses at shape (1,1,2,2). The implementation prints row timings to stderr.

For the mixed shape, let \(r=(c_0-c_1)/(c_0+c_1)\). A single 01 twist changes four identity faces and has ratio \(r^4\). A single 23 twist changes one face and has ratio at least \(r\), since the changed positive pointwise weight divided by the ordinary weight is at least \(r\). Thus the two rows are strictly distinct for cases A and B. The mutant exchanges their mask assignments and leaves other shapes and the constant-weight case fixed.
