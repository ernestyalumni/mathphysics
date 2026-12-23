# YM-GLUE6r exact-target maximal T1 follow-up result

The prospective adaptive packet 349059ec7 reused the already
verified GLUE6r source 4b56583dc and exact successful CUDA binary
675486ec94be3906b83565033bb195a346ecaf6a808f1209ef2f84bb1af1412e,
with four fresh seed cells 7326060700..7326060703, each N128.
The independent reduction wrapper 3016ee09 (base bd7300f8)
was frozen before acquisition with the same output, stage and
comparison checks. All four registered cells ran once, exit0,
with no cap-hit or dropped trial, and no source repair.
The raw inventory SHA-256 is

    962fad0c3af26939bc21a2f1026e0e0ee93d71636c2ed0e2111b7619000b6963

covering all 4608 raw rows (512 independent trials and all
nine checkpoints per trial). Wall per cell 0.43–0.55 s,
peak RSS105940 KiB, max explicit GPU bytes42520680.
The device claim was released after successful completion.
No further primary physical acquisition has occurred.

After a reader-turn infrastructure failure, the PI ran the
independently authored frozen reader unchanged against the
sealed raw data. All hashes, rows and stage/counter checks
passed. Independent reader output SHA-256

    a57eb1350d69e17542807dbd93e507ff8914e2c5ee45b5425902e1f1feb52b09

The reported terminal raw Hamming means and independent-trial
SEs (rounded), alongside previously frozen mixture values:

| Base start, root class | Mixture mean ± SE | Maximal mean ± SE | Maximal extinction count /128 |
|---|---:|---:|---:|
| cold (0,1) | 53.21 ± 3.17 | 14.0078 ± 1.2735 | 37 |
| cold (3,1) | 45.32 ± 2.02 | 21.3984 ± 1.0708 | 0 |
| Haar (0,1) | 344.45 ± 7.27 | 172.3125 ± 4.6294 | 1 |
| Haar (3,1) | 212.05 ± 6.11 | 95.3516 ± 3.0774 | 0 |

The independently registered prediction passed in all four cells:
maximal mean is below its corresponding mixture mean by more
than three combined independent SEs, and maximal mean remains
above one. All maximal means minus three SEs also exceed one.
Report these as descriptive sampling diagnostics, without
pooling across coupling modes, starts or root classes.

At the mathematical level the maximal construction has the
normalized one-link conditional marginals and realizes the
optimal one-link equality probability. Its repeated global
heatbath histories need not form an optimal coupling of the
terminal configurations. The raw terminal Hamming identity-gauge
cost on the finite cone only provides an upper coupling cost
for these sampled initial pair classes. These relatively large
costs furnish no lower bound on the quotient Wasserstein distance
or on GLUE6's supremum global rho_T. The finite T1 experiment
does not establish a uniform contraction or a physical spectral
gap.

The preregistered nontrivial T2 geometry cap failure is preserved;
no T2 sample, added primary seed or pooled estimator was acquired.
The separate held-out collar snapshot source 998220fe3 has
a different fresh seed and geometry. Its possible gauge-chord
diagnostic is a one-trial feasible gauge computation, gated by
its own independent reader and source/geometry validation.
