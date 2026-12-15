# Running the R454 electric-character producer

Use Python 3.10 or later. Freeze both producers and the reduction, then record the low-priority CPU claim according to design.md. From this directory write the rows to an external output directory.

```sh
python3 -I -B electric.py > "$OUTPUT/r454-electric.rows"
```

The file contains 160 rows in case, period and center-charge order, with the three axis bits in \(x,y,z\) order. The two \(xy\) plaquettes are retained as separate scalar factors. Each of the other two face masks occurs twice. The \(z\) cut consists of the second positive intersite bond.

The one-link Fourier coefficients on probability Haar are \(c_0,c_1\). The reader multiplies all six indexed magnetic factors before forming the \(4\times4\) blocks of \(MD\). Cyclicity gives
\[
 \operatorname{Tr}[(MD)^p]
 =\operatorname{Tr}[(D^{1/2}M D^{1/2})^p]
\]
even when \(D\) is singular. The code checks the squared traces separately using the direct two-current formula. In case Z only the neutral constant remains, with period-\(p\) trace \(2^{12p}\).
