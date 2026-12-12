# YM-R139 | From sparse Wilson autocorrelations to a conditional support interval

## Result

Three uncentered autocorrelations of one pulse can furnish the raw difference estimate at step \(2L\) in the scalar premise of YM-R106. The estimate needs no one-point limit. For positive, log-convex target differences, unboundedly many such windows suffice. For a continuous family of differences of supplied finite positive measures, the conclusion applies to every character of a full-support averaging law, including characters of zero singleton mass. The physical seed and matching are assumptions.

## Labels

**kernel-checked** for `YMR139.return_step`, `raw_difference_decay`, `delayed_decay`, `sparse_decay`, `sparse_character`, `exclude_interval` and `every_measure_band` in the same namespace. **reproduced** for the shared replay of YM-R134S. **source-claims** for the separate referee readings.

## Evidence

### Quantifiers and units

Let \(F\) be the regulator filter. Fix a positive integer \(L\). Assume \(M,P\to\infty\), and \(2n=PM\) eventually. Set \(m=LM\) and \(q=99/100\). One time unit is *assumed* to correspond to \(M\) steps. Denote by \(Z(t,s)\) the Wilson integral on sides \(t,s,s,s\) at that regulator's coupling.

* **Seed.** Frequently along \(F\), the coupling is nonnegative and \(50Z(m,2m)^2\le53 Z(2m,2m)\). This is `YMR134S.RawSeed`. The rational Taylor comparison gives a log cost below \(99/1699\). The wider finite estimate uses \(m\ge512,\ n\ge m\), which hold eventually, and \(1699(99/1699)/100=q\).
* **Window.** At a selected \(j\), for every \(\varepsilon>0\), eventually there is a common pulse of width \(aM\) on the torus of spatial and temporal side \(2n\). Let \(C_i\) be its real closed Haar pair ratio at gap \(2im\). Require \(C_j-C_{j+1}<x+\varepsilon\) and \(y-\varepsilon<C_{j+1}-C_{j+2}\). For autocorrelation differences \(A_j\), take \(x=A_j,\ y=A_{j+1}\). No bound on an absolute value of the comparison error is used.
* **Thermal error.** Each of the three corresponding reflected fourth ratios has real part strictly below a common \(J>0\). For \(i=j,j+1,j+2\), the reflection distance is \(2(k_i-a)M\), with \(k_i>a\), \(M>0\) and \(2(k_i+2iL+a)<P\). Require \(9q^{2n/m}J/16\le\varepsilon^2\). Width, offsets, pulse and budget can vary with \(j,\varepsilon\) and the regulator. `triple_of_bounded` gives a sufficient version with fixed choices of \(a,k_i,J\) at each \(j,\varepsilon\), and eventual pulse existence.
* **Joint choice.** The seed is frequent and the other tests are eventual at fixed \(j,\varepsilon\), so they meet. Two unrelated frequent sets would not suffice. At that regulator the quadrature resolution increases on the fixed torus. All three pairs have the same sample, transfer basis, scale, distinguished index and pulse. The separate offsets affect only the error tests.

### Calculations

For the normalized transfer eigenvalues \(0\le w_i\le1\), \(w_o=1\), the leading exterior column of a pulse \(D\) at gap \(2jm\) is
\[
 U_j=\sum_i ((w_i^m)^2)^j |D_{io}|^2 .
\]
The term \(i=o\) cancels in the difference and all other \(w_i^m\le q\). Thus \(U_{j+1}-U_{j+2}\le q^2(U_j-U_{j+1})\). The common basis is essential. For each of the three pairs the absolute real error is at most \(\varepsilon\) by the thermal variance bound with that word's reflected ratio. The comparison therefore incurs at most \(4\varepsilon\) before the window error. `return_step` rules out \(y>q^2x\) by choosing \(\varepsilon=(y-q^2x)/8\). With a window at every index this gives \(A_j\le A_0(q^2)^j\) for each supplied word. `delayed_decay` allows a fixed nonnegative offset.

For a nonnegative sequence with \(A_{j+1}^2\le A_j A_{j+2}\), any strictly excessive ratio persists. An unbounded set of successful indices, allowed to vary with the word, rules this out. `convex_mean` proves that integration preserves the required log convexity using a quadratic with nonpositive discriminant. For nonnegative continuous integrable character differences \(D_j(i)\), each log convex in \(j\), apply the window test just to their integrals. A bad ratio at a single point persists on an open set with positive mass and contradicts the exponential bound on the integral. The real-variable proofs `persistent` and `every_ratio` reuse `ledger/evidence/YM-R106/PhaseSupport.lean`, lines 23–89. The target scalar decay shape is in that file, lines 175–213. No attachment to its completed physical objects is claimed.

In particular let \(\sigma_i\) be finite positive measures on the nonnegative reals and
\[
 D_j(i)=\int e^{-2LjE}(1-e^{-2LE})\,d\sigma_i(E).
\]
Require continuity and integrability in \(i\) for each \(j\), a finite full-support law and the sparse windows for the averages. For every \(b\ge0\) with \(q^2<e^{-2Lb}\) the theorem gives \(\sigma_i((0,b])=0\) for every \(i\). On that interval the \(j\)-th weight dominates \(e^{-2Lbj}\) times the zeroth weight. Letting \(j\) grow kills its integral and the zeroth weight is strictly positive there. At \(b_*=\log(100/99)/L\) a point mass at \(b_*\) saturates the ratio bound. A mass at zero gives identically zero differences. Neither atom is excluded by that bound.

### Audit trail

Registrations `23829929`, `3bb1d773` and `f053ff3a`, initial comparison `b049b0a3` and final source `3e1f2de1`. Files are under `ledger/evidence/YM-R139`. From the evidence directory, take the source at the October pin `3456e5e75cf8d4cd558955a5c7638fba2d68f464` and a fresh absent staging directory. The commands below use symbolic directory arguments. Run the shell driver only in the prescribed offline image with read-only inputs and temporary build storage.

```sh
python3 -B YM-R134S/stage.py OCTOBER STAGED
sh YM-R139/check.sh EVIDENCE STAGED
python3 -I -B YM-R139/verify.py EVIDENCE STAGED YM-R139/lean-audit.txt YM-R134S/lean-audit.txt
```

The last argument is the separate reference transcript, SHA-256 `ea9df805017c28b07dedca29669874c9d70b99f398b9f72827ee14770df1eeba`. Omit that argument when only the local record is available. All 50 common modules, 143 axiom reports and the version matched after translating the driver's completion labels. The clean 57-file transcript has 168 reports and SHA-256 `e6898e720f060226f7114027dc2396b13ce8ddc7e4d710c3935776e1e0da9ee8`. The seven additions compile without warnings. Requested declarations use only subsets of `propext`, `Classical.choice` and `Quot.sound`.

The original Opus 5.5 referee report, digest `1eff5864a07c23e5a5568bbae1fa6cc989dccbbe0da61834b37a0a6e0e712983`, prompted the generalized fourth budget. A new session inspected all seven final modules. Report `a1b2bb964f26363c596ab2b6d4498ed39e98e77d387943b0e632fcda3a252118` accepted the conditional argument subject to the compiled imports, stressed common physical units and pointed out the sharp endpoint. The separate reading of the R134S source, `25fb77408a4635015587c9d8149b6a5a202a12924f4de5199bc7da49162e4f28`, accepted its finite and returning implications conditional on import checks. These are statement reviews. The fresh builds used the same frozen Lean toolchain.

## Not done / not checked

GAP: no proof of the frequent seed on a physical trajectory. No construction here identifies any pulse, its normalization, width and placement with a fixed continuum word. A pulse chosen just to meet a scalar inequality does not supply that identification. The input measures are arbitrary finite positive measures. The indexing space need not even be a character space. Interpreting them as spectral measures, obtaining a total family of states, extending by density, identifying the vacuum and proving the continuum theory with the required covariance remain separate obligations. There is no cross-limit uniqueness claim.

## Resume here

Seek a bound from a shorter-period norm that uses only two autocorrelations, and identify physical words whose lattice approximants have such bounds without becoming constant.
