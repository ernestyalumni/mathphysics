# GLUE6q exact finite harmonic-overlap controls — result

## Result

All 12 registered positive finite-table control certificates pass exact replay, and nine altered certificates or invalid inputs were rejected. The asymmetric weighted and source-weighted targets meet the 10^-8 width tolerance around their known rational minima. Exact diagonal/proportional, symmetric, multiple-column and column-scale controls agree. Interval and resource-cap fixtures produce their expected valid unresolved enclosures. The relative-error correction and directed binary64 host mass exports pass. No actual Wilson table or GPU behavior is certified.

## Evidence and labels

Reproduced exact finite arithmetic from the preregistered same-family implementation. The direct certificate replay does not call the optimization routine. Independent fixture reader and paper audit remain requested. The source/prediction freeze is `691682df8d9dc3517004b8c4f9fb92098214cf7d` on the branch containing GLUE6j and GLUE6m.

- Run `timeout 60s nice -n 19 python3 -B harmonic_overlap_controls.py harmonic_overlap_fixtures.json OUTPUT` within `ulimit -v 131072`. Exit 0, wall 0.15 seconds, max RSS 14312 KiB. One desktop CPU claimed and released with fresh `ym-mon -1` sample. All certificate JSON files and run log are in the PI local archive. Summary SHA256 `37662f540f4ba4900f367dc98864c719c391a323fdbb02ea296ec48cd13928ed`.
- Exact oracle source SHA256 `d9b0b7cf1609162d836e735aa9317f519219585b781cac7e1a655cfeb195e3a3`, fixture table `179861281478522086c0381537cac05a03094b64c5b09bb13d9387fd6df597ae`, controls `6213670f3d5efdcf1fe8938504cc0a0cb14baf39850e208e8b2d9995200037db`, binary64 host export `bafaf9862cfe1b74258f03e51d4f49e76bde05ecbe209885441f683fa9cdc188`.

| Fixture | Certified finite odds or rigorous bracket description | Status |
|---|---|---|
| proportional-columns | exactly 0 | Certified |
| symmetric | exactly 1/3 | Certified |
| asymmetric-weighted | encloses 1/9, width <10^-8, 26 leaves | Certified |
| source-factor-retained | encloses 3/25, width <10^-8, 26 leaves | Certified |
| column-rescaling | exactly 1/3, identical certificate to symmetric | Certified |
| multi-column | exactly 1/3, all six pairs included | Certified |
| rare-event | q upper <1/999, valid cap-zero bracket | Unresolved width |
| interval-input | encloses 1/3 with input uncertainty | Unresolved width |
| zero-split-cap | exact bracket [1/3,1] | Unresolved width |
| pair-cap-floor | exact bracket [0,1] | Unresolved width |
| relative-error-transfer | finite q exactly 1/3, corrected [37/363,46/75] | Certified |
| one-column-interval | exactly 0 despite interval uncertainty | Certified |

All exact rational leaf partitions and witness endpoints are preserved in the CSV-free certificate JSONs. The replay recomputes each normalized mass interval, derivative sign, interval lower bound, pair coverage, global lower floor, witness upper and transfer-factor charge. The directed binary64 mass exports enclose every exact normalized endpoint on all fixtures.

The nine deliberate rejections cover fabricated lower bound, fabricated monotonicity proof, false witness, floating-point weight, missing leaf, missing column pair, omitted relative error, missing source-only factor, and zero table entry. All registered predictions hold with no corrective rerun.

## Pending independent review and prospective GPU scope

The `harmonic_overlap_cuda.cu` file is a prospective batched FP64 directed endpoint/witness kernel, using the host's certified normalized mass intervals. It has not been compiled or launched. A separate registration and frozen independent fixture reader are required before GPU validation. No claim is made for a physical Wilson F table, its continuous source/separator net envelope, shell moment, or GLUE6m thermal integrals.
