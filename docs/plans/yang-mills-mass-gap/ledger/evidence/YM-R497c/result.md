# YM-R497c. Linkwise replay on the five sealed cells

Both readers completed the 20,480-frame replay. The old
baseline is reproduced exactly on every frame. Independent
matrix and cutoff contributions match within
\(1.848\cdot10^{-13}\) on 160 checked frames. The largest
absolute recomposition difference is \(1.990\cdot10^{-13}\).

| Dimension | \(\beta\) | Product variance ratio | Linkwise variance ratio | Linkwise half-mean difference |
| --- | --- | --- | --- | --- |
| 2 | 8 | 0.204201 | 0.204530 | 0.033270 |
| 2 | 32 | 0.029211 | 0.029211 | 0.011183 |
| 4 | 8 | 1.734287 | 1.735529 | 0.867722 |
| 4 | 32 | 0.291298 | 0.291298 | 0.104005 |
| 4 | 128 | 0.064722 | 0.064722 | 0.064873 |

The primary \(d=4,\beta=8\) prediction of at most 1.7343
fails, as does the stretch target below one. The high-beta
variance and half-mean gates pass. The \(d=4,\beta=8\)
link window had 185 free-link occurrences in the cutoff
shoulder out of 2,949,120, and none in the exterior.
The \(d=4,\beta=32,128\) windows stayed on the plateau on
all replayed fields. The lack of variance improvement at
low beta is therefore evidence against attributing the
baseline failure chiefly to the product cutoff in these
particular cells. The complete ordered-chain block
variance summaries and window counts accompany this note.

The reported positive result remains a fixed-box
conditional variance reduction at high beta.
The data do not measure a physical mass gap.
