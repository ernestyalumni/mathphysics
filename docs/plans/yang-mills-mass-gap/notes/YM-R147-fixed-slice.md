# YM-R147 | Fixed spatial tests and the two Wilson periods

## Result

For each proposed word fix one family of continuous complex functions on the spatial links. Use the same function for all delays and both time periods at that regulator. The long comparison becomes a difference of ordinary two-slice correlations and the short bound becomes a second moment. With the returning seed, suitable comparison to supplied positive measures excludes the same strict interval as YM-R142. Identifying the words with physical states is open.

## Labels

**kernel-checked** for YMR147.Test.tag_mark, rotation, square_rotation, actual_delay, short_second, fixed_ordinary, fixed_band, all_words, second_integral, pair_integral and from_integrals. **reproduced** for the shared YM-R142 replay. **source-claims** for the statement review.

## Evidence

### The observations

At one regulator let all three spatial lengths be \(2n\), and write \(T\) for the graph transfer with spatial half weights. Given \(f\), use the degree-one pulse \(A(x,y)=f(x)T(x,y)\). In tagged quadrature it is exactly \(D_f K\), with \(D_f\) diagonal and \(K\) the sampled transfer. For an integer period \(N\) and \(0\le t\le N-2\), Hermiticity and cyclicity give
\[
 \operatorname{tr}(A^* K^t A K^{N-2-t})=
 \operatorname{tr}(D_f^* K^t D_f K^{N-t}) .
\]
This includes \(t=0\) and \(t=N-2\), without dividing by any eigenvalue.

Write \(\langle G\rangle_N\) for the real part of the integral of \(G(X)\) against the Wilson weight divided by its partition function. The spatial variables are \(X_i\), the time links are \(u_i\), and the weight under product probability Haar is
\[
 \exp\left(-\beta\sum_{i=0}^{N-1}
 [V(X_i)+C(X_i,X_{i+1},u_i)]\right),\qquad X_N=X_0 .
\]
Here \(V\) counts spatial prices and \(C\) counts the mixed prices across the next step. These are spaceEnergy and priceAcross. In meanOn the numerator is written as the iterated integral, with the denominator graphPart defined by the identical integral at \(G=1\) in the staged GraphTrace source. YMR142.box_complex identifies this denominator with the positive Wilson integral for positive sizes.

At nonnegative coupling the two-point Gram test for the transfer gives Hermiticity. The reversed first step carries \(\bar f\) on its **second** endpoint. The other mark is at \(t+1\). Thus on the full period the long pair of YM-R142 is exactly
\[
 C(t)=\langle\overline{f(X_1)} f(X_{t+1})\rangle_{2n}.
\]
At lag zero the two marks see the same configuration. On the short period \(n\ge2\), trace rotation followed by the fixed-geometry quadrature limit gives the normalized tight pair
\[
 B_0=\langle |f(X_0)|^2\rangle_n .
\]
This is a different time period at unchanged spatial size and coupling. The unmarked seed is tested on yet another spatial size.

### Quantifiers of from_integrals

Let \(M,P\to\infty,\ 2n=PM\) eventually, \(L\) a fixed positive integer and \(m=LM\). The theorem assumes \(\beta\to+\infty\), used only for eventual nonnegativity. Frequently require both nonnegative coupling and \(50 Z(m,2m)^2\le53 Z(2m,2m)\), using time followed by the common spatial length. This is the direct partition inequality RawSeed in YM-R134S/RawWilson. It includes no assumed limit of either partition function.

For each word \(w\), require the following.

* One given \(f_{w,r}\) at each regulator \(r\), and an eventual short bound \(B_0\le B_w\), with \(B_w\ge0\). There is no assumed supremum of the functions over all regulators or words.
* A finite full-support law \(\mu\) and supplied finite positive measures \(\sigma_{w,i}\) on nonnegative energies. For each \(j\), the differences
\[
 D_{w,j}(i)=\int e^{-2LjE}(1-e^{-2LE})\,d\sigma_{w,i}(E)
\]
are continuous and integrable in \(i\).
* At unboundedly many fixed \(j\), the regulator limit of \(C(2jm)-C(2(j+1)m)\) is \(\int D_{w,j}\,d\mu\). Each \(j\) is chosen before the regulator tends to its limit. Arbitrary default values assigned on boxes too small to fit the marks are eventually irrelevant.

Then for all \(w,i\), \(\sigma_{w,i}((0,b])=0\) whenever \((99/100)^2<e^{-2Lb}\). Equivalently \(0\le b<\log(100/99)/L\). Neither the endpoint nor the atom at zero is excluded. A one-sided form fixed_band uses eventual nonnegativity, separated scales and a bracket \(X_j\le C(2jm)-C(2(j+1)m)+e\) eventually for every \(e>0\) at the selected indices. Its statement uses pulse words. The separate identities pair_integral and second_integral give their values. The simultaneous from_integrals statement uses ordinary limits. Although the simultaneous form has a common law, fixed_band can be applied separately with different index spaces or laws for different words.

### Reproduction and independent review

Design 844bf43d, source 8354dc86. From ledger/evidence use a fresh staging directory and the October pin 3456e5e75cf8d4cd558955a5c7638fba2d68f464. Run the middle command inside the prescribed offline image. The arguments are symbolic.

```sh
python3 -B YM-R134S/stage.py OCTOBER STAGED
sh YM-R147/check.sh EVIDENCE STAGED
python3 -I -B YM-R147/verify.py EVIDENCE STAGED YM-R147/lean-audit.txt YM-R142/lean-audit.txt
```

All 65 shared sources and 194 reports matched the YM-R142 record. The clean build covered 72 modules and 212 reports, with transcript SHA-256 ea30a2faec53f8286c1a018d1e7d2231b6aec5b5f577224fa079bdab6376fe0a. New modules passed without warnings. The checked declarations depend only on subsets of propext, Classical.choice and Quot.sound.

The degree-one tag and rotation adapt YM-R134B SpatialInsertions and DiagonalWords. The single mark and cycle weight adapt its MarkedCycle and the staged GraphTrace. The second, delayed mark uses the reversed kernel directly. Opus 5.5 independently read the seven source files, report d31d34f22e309b1c330383858ce4342ffd82540456f9c295a67ad394bae17825. It accepted the lag, normalization, fixed choices and conditional inference, requested explicit one-sided and denominator corollaries, and noted that cold coupling and a common law are unnecessary. Its description of RawSeed as a log hypothesis is corrected above by the actual definition. The clean run is separate from this source reading.

## Not done / not checked

GAP: no derivation of the frequent seed or the required approximation for any nontrivial physical family. The time calibration is an input. Cold coupling alone specifies no relation between the cutoff and a physical scale. The mark need not be gauge invariant. Only a real part is tested. There is no proof of a continuum limit, nontriviality, a total family, vacuum uniqueness or a physical mass gap. The zero word with zero target differences can pass all observable tests.

## Resume here

Test whether the short moment can be replaced by uniform control of square tails on the long torus. Separate this from a plain bounded long second moment.
