# YM-N33A — GPU and independent CPU pinned-star quadrature results

Registered December 19, 2026 at f9bc1c10c, with pre-data stretch predictions 713b052f2 and independent source freeze 67524fffd. One positive three-angle CUDA tensor contraction was replayed on both RTX 3060 and RTX 3070. Both GPUs returned byte-identical CSV (all 54 values: 18 pin/coupling cells and three quadrature orders). The independent Opus nested adaptive two-angle CPU integral with scaled Bessel angular factor completed all cells with zero warnings. The two highest CUDA orders and the independent CPU values agree with maximum relative difference 3.279e-15. All 18 primary decisions and all four subleading stretch decisions passed. These are floating-point agreement checks, not directed numerical enclosures.

The scaled partition divided by its analytically predicted constant is:

| beta | Good pin, beta^(9/2) A/C | Bad pin, beta^(15/4) A/C |
| ---: | ---: | ---: |
| 64 | 0.999991297964 | 0.997287710101 |
| 256 | 0.999999461718 | 0.999341924451 |
| 1024 | 0.999999966444 | 0.999837711814 |
| 4096 | 0.999999997904 | 0.999959691610 |

For the stretch comparison, beta^2 times the good-pin relative deviation was -0.03564353966 at 64 and -0.03527682332 at 256, approaching the proposed -9/256. Beta times the bad-pin relative deviation was -0.17358655352 and -0.16846734044, approaching -21/128. Both fixed windows passed, with the scaled agreement gates satisfied. See N33s for the corresponding candidate subleading analytic derivation.

The first CPU import attempt failed before numerical data because user-site NumPy 2.2.6 was binary-incompatible with system SciPy 1.8.0. The retry used unchanged frozen code with system Python -s, NumPy 1.21.5 and SciPy 1.8.0; no package install. The raw CPU CSV SHA-256 is a7baf3ce67923346b457e8a6c01865fcd1a66b6f605a9333b06dbca9b5b44668. The checked-in CPU CSV uses LF line endings. Both raw and checked-in GPU CSV SHA-256 are 2b4db8c6c0691caa51ae7ac961af7ecf3f2a1fd6f6059e29d3f2866a950e2209. Each GPU was released after its short registered run.

The results distinguish local conditional quartic and quadratic scales in an exact pinned finite SU(2) star. The proof of the radial formula and asymptotic limit has a same-family independent check at fe6adf714; further cross-family analytic review is pending. The numerical data have an independently generated different-family reader. No physical block spectral gap, large-volume estimate or continuum conclusion follows.
