# YM-N37 registered arithmetic receipt

- Registration 6fe628093.
- Frozen modular and directed rational reader 9c022e66e.
- Frozen independently authored Opus reader 5d7c995bb, SHA256 6cb208625a3845ea20a6aae5cf1cdb8c4198225692323d19f22a30d2fa6232c1.
- The Opus reader ran on the ARM Mac mini and returned 0, checking all 990 exact tensor rows. Its CSV is `opus-mac.csv`, SHA256 b6ad8afbb27c2b768712ee3567e7413948ce1f128b7813c34a776c450795ebd0.
- The CUDA source was compiled with `nvcc -std=c++17 -O3 -arch=sm_86 moments.cu -o n37_moments` under a nice-19 one-core claim, 1000000 KiB virtual cap, 120-second timeout. Executable SHA256 76a4c676e0e44fa777de4077ecf6e7d9174d3384b105c567fb5b9c3d05777464.
- The same executable was run on RTX3060 desktop and RTX3070 laptop, with explicit GPU selection, nice-19 feeder and 60-second timeout. Both returned 0. All 1980 modular rows matched byte-for-byte, SHA256 513b8f707f0c5428f440c0ddc6b320688127f8e36d1ea954f02b15a7b9cf2c7f, retained once as `desktop.csv`.
- Run `python3 -s reduce.py --reference opus-mac.csv --cuda desktop.csv > pencils.csv` with nice-19 CPU, 262144 KiB virtual cap and 120-second timeout. Return 0: all 990 reconstructed fractions exactly equaled the independent reference; all 108 normalized full Gram constant identities and exact strict Schur pencil tests passed. `pencils.csv` SHA256 116b60a5d1edeefdd12ff5953b960ca16db410d40394a03c54b3b6342dde74a6.

All hardware claims were recorded in STATUS and released on December 20, 2026, ending 16:17 UTC.

The largest directed upper ceilings over each 18-pin-period group, taking all three reciprocal matrices, are:

| beta | n=1 | n=2 |
|---|---:|---:|
| 0 | 0 | 0 |
| 1/10 | 0.000000076187 | 0.000000000001 |
| 1/2 | 0.000057340781 | 0.000000003288 |

All 108 finite polynomial pencils passed at q0=1/2 with the prescribed eta=1/50 included. All 36 Haar records passed the original-ring Hellinger budget, and all 72 nonzero-coupling records failed that coarse budget, as predicted. This is exact arithmetic evidence for the finite degree-one polynomial geometry. The separate all-pin bound follows analytically as shown in the N37 note. No ordinary nonzero-coupling angle, physical limit or mass gap follows from the registered numerical control.

Independent downstream normalized reader was commissioned by the coordinator after the primary result; source review of the frozen reducer accepted its formulas. A separate numerical comparison is pending.
