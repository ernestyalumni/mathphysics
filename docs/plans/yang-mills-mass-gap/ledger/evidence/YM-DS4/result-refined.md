# DS4b refined exact certificate results

Analytic refinement 10c2d24b0, registration 5ee43eedb, code 7d0b41d6a. One niced CPU and single-thread BLAS, released after completion, no GPU. Exact side-four and side-six rows agreed at every selected candidate, including the fixed perfect universal pattern. The original results remain frozen at e28e444a2.

| Pattern | beta | Refined exact upper alpha | Sufficient condition |
|---|---:|---:|---|
| universal | .29 | .883813029122934 | passes |
| universal | .30 | .916428271238213 | passes |
| universal | .31 | .949438288533118 | passes |
| universal | .32 | .982890364738808 | passes |
| universal | .33 | 1.047811295891319 | no pass |
| universal | .34 | 1.116703695485391 | no pass |
| universal | .35 | 1.188564300153679 | no pass |
| universal | .36 | 1.263561149143227 | no pass |
| G116 | .30 | .888064102594495 | passes |
| G116 | .31 | .922523609215543 | passes |
| G116 | .32 | .961025361119170 | passes |
| G116 | .33 | 1.007881338970624 | no pass |
| G116 | .34 | 1.062621915414854 | no pass |
| G116 | .35 | 1.123398423127761 | no pass |
| G116 | .36 | 1.187451489777389 | no pass |
| W4F | .35 | .882497515201887 | passes |
| W4F | .36 | .922030762987326 | passes |
| W4F | .37 | .964402900196516 | passes |
| W4F | .38 | 1.010810355607797 | no pass |
| W4F | .39 | 1.061718946838669 | no pass |
| W4F | .40 | 1.117126784749390 | no pass |

All predicted passes held, universal .32 also passed and W4F .37 passed. The predicted high failures remained failures. Full fractions and weights in output-refined.txt.

The universal even-torus pattern is the same 16-class perfect independent set as DS4; each original plaquette contains exactly one chosen eliminated link. All survivor weights are one. Its simple exact formula agrees on all rows with the geometric column checker at both stencil sizes. At .32 the exact certificate is 71514686332288526827641528/72759576141834259033203125<1. Here t=.081907530394901, C=.031904000183736, D=.006654503919191 and the mediated replacement difference 2(C-t)+15D is negative: the sufficient hereditary maximum is 12t. This is a full Wilson specification comparison on even fitting tori, including arbitrary further fixed links (except the conditioned variables), not a criterion only for the fixed temporal strip of R552w at the same beta. It relies on the new analytic DS4/DS4b response bounds.

The weighted W4F .37 exact certificate is 17490118007687825148854160541936880874512218725066083119849682717/18135696195152319357376266240000000000000000000000000000000000000<1, with a thirteen-class eliminated set and printed integer survivor weights. Conditional on DS4/DS4b and the already reviewed augmented forest dictionary DS2d, it would extend the fixed-coupling even-factor split to .37. The G116 .32 certificate is 24797205579282464609704378222570743845489/25802862840585876256227493286132812500000<1.

The new coefficient proofs and arithmetic require independent-family review. No physical running-coupling or continuum mass-gap result is implied. Failure at larger points is not a lower bound on actual mixing. Reproduction: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 refined_search.py from this directory.
