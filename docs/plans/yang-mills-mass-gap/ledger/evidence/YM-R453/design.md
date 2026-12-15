# YM-R453. Registered actual Wilson active-overlap pilot

## Cell family and acquisition

Use fundamental isotropic SU(2) Wilson, even sides, and the existing checkerboard heat bath followed by two overrelaxation sweeps per update. Twist \(c=1\) flips the canonical 01 stack at \(x_0=L_0-1,\ x_1=L_1-1\) over all transverse sites. \(c=0\) uses all plus weights. Fix four chains per c at each cell:

| Cell id | Sides with time axis zero | Beta | Burn-in updates | Frames | Stride |
|---:|---|---:|---:|---:|---:|
| 0 | 4,4,4,4 | 0 | 64 | 32 | 4 |
| 1 | 2,2,2,2 | 0.5 | 512 | 128 | 8 |
| 2 | 4,4,4,4 | 2.3898 | 4096 | 128 | 16 |
| 3 | 6,12,12,12 | 2.3235 | 4096 | 128 | 16 |

Seed \(9453000000+10000\,\mathrm{cell}+1000c+100r\), replica \(r=0,1,2,3\). Hot for even r, cold for odd r. Desktop does r=0,1 and laptop r=2,3. The seeds are separate from N22. Check existing tracked seed manifests before sealing. For activation use Philox with seed XOR 0x52c7f2e91a6bd1d0, sweep index equal to frame id, link index equal to face id, and the same replica. At each frame after one further stride, form the indexed plaquette traces on host, and mark each independently with probability \(1-\exp(-2\beta t_p)\) when its signed half-trace \(t_p>0\), otherwise zero. Probability outside the valid interval due to roundoff must fail or be recorded with a clamp. Beta zero is uniformly inactive.

The research driver uses the existing CUDA sampler in a dedicated build directory against the crate, with evidence source outside the crate. Freeze the exact sampler tree and record binary digests on both devices. Use offline cargo. Stage 0 and then 1 are technical validations before releasing 2–3. There are no affine updates, fits or automatic extensions.

## Mask records

Header \`R453 CELL C R SEED L0 L1 L2 L3 FRAMES STRIDE\`. Emit \`ID UPDATE COUNT PLANE_WITNESS HEX\` per frame with ID from zero, UPDATE counting complete updates (not raw sweeps), COUNT active faces, PLANE_WITNESS 0 or 1, and HEX bytes in face order with two lowercase hex digits per byte and least-significant-first face bits. Unused high bits are zero. External face order is site-major in lexicographic coordinates (last axis fastest) then 01,02,03,12,13,23. Use exact reindexing if the repository layout is different. A plane witness means all 01 faces active at one pair of fixed transverse coordinates. End with \`DONE FRAMES\`. Other diagnostics go to stderr.

## Compatibility and planning gates

Primary and independent reducers must agree on raw records and plane witnesses at stages 0–2. Compute exact compatibility using different GF(2) representations. If a resource limit is hit the solver returns unknown. Any disagreement between two exact results is fatal. At G6 require independently checked exact classifications on the first 16 frames per chain and independent plane witnesses for every frame. Primary may attempt every nonwitness frame with 25 million additions of XOR input lengths or a registered comparable work allowance. A proved incompatible frame counts 0, exactly compatible counts 1, and unresolved contributes 0 in the lower and 1 in the upper count. A plane witness proves incompatibility. Freeze the independent validation budget before data. If the G6 exact subset is insufficient, report only a plane-witness empirical upper cap on G6.

Report per-chain compatible count interval, half-sequence diagnostics, witness and active fractions, and solver timings. Average chains equally within c and form the harmonic mean of the two lower endpoints and the two upper endpoints. These describe correlated trajectories without a statistical confidence or equilibrium guarantee. Predict exactly all compatible at Cell 0, lower harmonic fraction over 0.70 at Cell 1, and G6 upper harmonic fraction below 0.25 if sufficiently many exact checks return. A high cap from unresolved constraints calls for a better solver and does not establish high overlap. An empirical lower harmonic fraction above 0.25 supports a follow-up timing pilot, with chain mixing tested separately. There is no seed threshold prediction.

Freeze sampler, both implementations and manifest before any measurement. Use both GPUs and one niced CPU per exact reduction, with fresh ym-mon snapshots and claims/releases. Limit each launch to 20 minutes per GPU. A different model family reduces the masks independently before interpretation. Keep all private paths, raw fields and host records outside the public repository.
