# R511 nested ordinary and fixed-coarse Wilson covariance result

## Result

**Reproduced.** Eight chains completed on the ordinary periodic
fine \(4^4\) SU(2) Wilson lattice at \(\beta=0,8\). At each
of the 64 contexts per chain, two masked trajectories used the
same fixed straight coarse field and fresh cold and Haar free-link
starts. All registered arithmetic, Haar, closure, initialization,
early/late and half-chain gates passed.

The table gives the pooled ordinary estimate and the late inner
decomposition after 512 composites. Lag two refers to two fine
time steps, the midpoint of this temporal torus.

| \(\beta\) | Lag | Ordinary | Within fixed \(W\) | Between \(W\) | Reconstructed total |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0 | .0633789494293 | .0619542992319 | .0009680744095 | .0629223736415 |
| 0 | 2 | .0010318693839 | −.0039214520229 | .0019589776416 | −.0019624743813 |
| 8 | 0 | .0015406798690 | .0014518229435 | .0000439010015 | .0014957239449 |
| 8 | 2 | \(1.6765167678\cdot10^{-5}\) | \(3.0448681945\cdot10^{-6}\) | \(-6.8840904490\cdot10^{-7}\) | \(2.3564591496\cdot10^{-6}\) |

At \(\beta=0\) the pooled ordinary and late inner mark means
are .4978905753 and .5022755293. At \(\beta=8\) they are
.0480170023 and .0482656414. The \(\beta=8\) late contact
within estimate exceeds the registered .0003 threshold.
The signed estimates in the table are retained. At \(\beta=8\),
the early midpoint reconstructed total was
\(4.5163590443\cdot10^{-5}\), and the observed differences
between early, late and ordinary midpoint estimates are much
smaller than the registered tolerances. Passing those tolerances
gives no inference about the sign or relative size of the true
midpoint pieces at this resolution.

## Evidence

The design is `b9331ede` and the common source and binary seal
is `8ee9cf72`. The RTX 3060 and RTX 3070 each acquired four
chains. The C++ primary reader and Mac ARM Python reader
matched 2560 moment rows, 1024 paired rows, 1920 marked-link
audit rows and 24 relative quaternion rows. Their maximum
absolute differences in those four record classes were
\(1.1102230246251565\cdot10^{-16}\),
\(5.551115123125783\cdot10^{-17}\),
\(2.220446049250313\cdot10^{-16}\), and
\(1.1102230246251565\cdot10^{-16}\), respectively.

The independent reader and comparator were frozen at
`c38c2c78`. A local Qwen model supplied the 16-entry
paired moment arithmetic from an abstract array prompt. The
frozen source records a return annotation correction and
whitespace removal. The independent complex Pauli matrix
audit, binary decoding and joint comparator were supplied
separately. The independent audit checked the rooted gauge
transformation and prescribed products, both branch starts,
and the R507 copied reference curvature at all 1536 fine
plaquettes in each of 24 audited contexts. It also checked
the selected relative free-link quaternion in every audited
context.

The report retains unrounded moments, all chain and pooled
halves, early and late decomposition pieces, and the gate
decisions. The original sealed report is copied byte for byte
to `report.json`. Its SHA-256 is
`e3d1fe6fbcbf292fb4c57c669199b6b5bf1c09bd6d4945087733267d36c670c5`.
The `raw.sha256` and `reader-streams.sha256` receipts use relative
names. A read-only verification matched all eight raw digests,
925792 payload bytes per chain, both reader counts and empty
stderr logs. Both GPUs and the desktop and Mac reader CPUs
were released before writing the result.

With `R511_EVIDENCE` set to the frozen evidence directory,
the comparison command from the receipt directory was

```sh
python3 -I -B "$R511_EVIDENCE/compare.py" primary independent > report.json
```

## Not done / not checked

The two conditional starts and subsequent comparisons give
descriptive checks at finite trajectory lengths and one finite
box. The gates were set before data and provide no calibrated
equilibrium confidence. The pilot gives no spectral inference,
uniform spatial or temporal estimate, or validation of a
cutoff-continuum argument.
