# YM-N17. Two-layer Wilson heat-bath calibration, pilot result

## Result

**HOLD at the preregistered pilot gate.** On the periodic $16^3\times2$ lattice at $\beta=1.87331$, the signed Polyakov loop had an integrated autocorrelation time of 57.322 readings from the hot start and 31.660 from the cold start. The registered rule selected a block of 1,024 readings. Its maximum permissible block was 512. The moment comparisons between starts passed. Acquisition ended after both planned pilots. The finite-volume calibration has no production verdict.

## Labels

**Inconclusive** for the production calibration. The raw pilot measurements and gate decision await independent reduction. The values concern two excluded pilot time series at a single size. The finite-volume reference values are **source-claims** from A. Velytsky, *Finite temperature SU(2) gauge theory: critical coupling and universality class*, Int. J. Mod. Phys. C **19** (2008), 1079–1093, Eq. (1), Table 3, DOI 10.1142/S0129183108012741. The paper gives a fitted $10^3$–$16^3$ crossing at $\beta=1.87331(2)$ and $g_4=0.4558(3)$. [Source, Table 3](https://arxiv.org/pdf/0711.0748#page=9).

## Evidence

The registered design and measurement driver are at commit `9ec9e1c3`. The registered data reduction was implemented at `c9678777` before either pilot was analyzed. Time is direction 3 in the storage order $(L,L,L,2)$. For each of the $L^3$ sites at $t=0$, the driver multiplies its outgoing temporal link by the outgoing temporal link of its forward neighbor at $t=1$. The fundamental half-trace of that product is summed over space and divided by $L^3$. Each production update method call executes one heat bath followed by two overrelaxation sweeps. Each pilot thermalized for 2,048 updates, then recorded 4,096 measurements four updates apart. The dimensionless autocorrelation times below are in units of those measurements.

| Start | Seed | $P$ | $\lvert P\rvert$ | $P^2$ | $P^4$ |
|---|---:|---:|---:|---:|---:|
| Hot | 17001601 | 57.322122 | 6.871479 | 5.838104 | 4.077655 |
| Cold | 17001602 | 31.659649 | 5.540136 | 5.331195 | 4.313715 |

All eight covariance windows closed. A separate direct-lag calculation found the first nonpositive successive pair for signed $P$ at lags 173–174 (hot) and 103–104 (cold). Thus $16\tau_*=917.153952$, whose next power of two is 1,024. The eight contiguous 512-reading blocks per start gave the following means and standard errors.

| Moment | Hot mean (SE) | Cold mean (SE) | Absolute difference | Four combined SE |
|---|---:|---:|---:|---:|
| $P^2$ | 0.02191369 (0.00063473) | 0.02163213 (0.00075880) | 0.00028156 | 0.00395710 |
| $P^4$ | 0.00078699 (0.00002851) | 0.00077105 (0.00004330) | 0.00001594 | 0.00020736 |

Each raw text file contains the registered metadata header and reading indices 1 through 4096. The original files are archived separately. Their SHA-256 values are `7c9f698968af54e5c3242af1b89acc80182a5d75eac3436968c4979b7c8327d1` (hot) and `9f83af0344379cd78bbd2c468323b7bf2383f9c8969644f1e6c6fca66b6ea9ca` (cold). With `OUT` denoting an external build directory and `RAW` the directory containing these two files, the acquisition and reduction commands from the repository root were equivalent to

```sh
cargo build --offline -j 1 --release --manifest-path Rust/lattice-gauge/Cargo.toml \
  --features cuda --example two_layer_binder --target-dir "$OUT"
"$OUT/release/examples/two_layer_binder" 16 17001601 hot  2048 4096 > "$RAW/pilot-L16-hot-17001601.txt"
"$OUT/release/examples/two_layer_binder" 16 17001602 cold 2048 4096 > "$RAW/pilot-L16-cold-17001602.txt"
rustc --edition=2021 -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N17/reduce.rs -o "$OUT/reduce"
"$OUT/reduce" pilot "$RAW"
```

## Not done / not checked

The pilot decision precluded the twelve calibration chains. Consequently these two pilot files cannot establish either agreement or tension with Velytsky's crossing. An independent family can reproduce the pilot gate directly from the design and the two raw files. The seed, the physical decay rate and the continuum mass gap receive no evidence from this test.
