# YM-R141r | Independent checks of the shear obstruction

## Result

Three independent readers inspected the manuscript and its appendices. Opus 5.5 accepted the component estimates and emphasized that the ratio comparison is a stronger expression for the original target.
Kimi K3.1 Pro questioned the low-\(\beta\) factor in (T1). Expanding the full Gram determinant and using a second argument at \(k=1\) both preserve the stated constant.
Grok 4.7 questioned the multiplicities behind (S2). Their sum of squares is exactly ten, within the stated bound of twelve.
The revised manuscript spells out those steps and the missing signed cancellation. No physical initial bound follows.

## Labels

**source-claims** for the reports of the three readers. **conjectured** for the paper arguments under the program's standard. This is the author's disposition of external readings. It does not constitute a new independent review of the revised text.

## Evidence

### 1. Sources and scope

Each reader received the same three texts. The original SHA-256 digests are

| File in the plan folder | SHA-256 |
|---|---|
| `notes/YM-R141-signed-shear.md` | `9578dc2a87c52fffdd1572fd73c7b2edda586d35ba1d26de2c4d1eb2ae270379` |
| `ledger/evidence/YM-R141/terminal.md` | `8c72cc6c1ca11e2cce250a013e0bd2428916da453aa27b890e482de13d8733a4` |
| `ledger/evidence/YM-R141/singleton.md` | `bb3f99b8d151549f792d8d5fa77a569a9d46f2bd9a2c1c93429463b72b6f4e3c` |

The originals were checked in the parent revision before author edits by running the following from the plan folder.

```sh
sha256sum notes/YM-R141-signed-shear.md ledger/evidence/YM-R141/{terminal,singleton}.md
```

The readers worked from the embedded manuscripts without tool execution. The response digests are

| Reader | SHA-256 of response |
|---|---|
| Opus 5.5 | `e56f7e1353ac35e4eabc6e3e6576c818953a2b0ea553b76f0992cb115b3cfc5c` |
| Grok 4.7 | `992b1c4d0cfe8c0ad2e94c0d6d1d3a4d32b8780e41ccfd7a47d98cb9cd965606` |
| Kimi K3.1 Pro | `46636232689376791b680a8103e57e9a8a687ceb4581c699fc36621e3b7422df` |

The full reports are held outside the repository. Opus checked the quotient, successive removals, trace estimate, terminal and singleton proofs and regime of the cancellation estimate. Grok challenged both appendices and the middle insertion. Kimi concentrated on the terminal appendix.

### 2. What remains after cancellation

Opus correctly observed that \(S_m/R_m=O_m/F_m\) and
\[
           J_m+U_m=K_m+a_{2m}+(U_m-E_m).
\]
Thus (7) is an equivalent expression for the **strengthened** right-hand inequality in the revision. The two extra terms are nonnegative. The claimed implication to the original target has no formal circularity, but establishing (7) includes the full difficulty of that target. No separate estimate of the signed residual is available. This is the reason for the revised title and summary.

The middle insertion shortens \(e_1\) after \(e_2\) is already twisted by \(e_3\). Removing the latter gives \((B,m,B,B)\). The input bound is \(y\le K_m+4K_m^2\) at that step. The \(8K_m^2\) correction is a worst-case bound for the final insertion. The manuscript now derives the complementary trace bound by summing the absolute values of diagonal entries of the unitary weighted by the transfer powers.

The relative cancellation estimate uses the defining \(\mathrm{SU}(2)\) group. Grok's discussion describes the lower bound (10) with two-sided asymptotic notation. Only a lower bound is known at that scale, which suffices for the relative-error denominator.

### 3. The factor in the terminal calculation

Kimi obtained \(1-z^2\ge e^{-24\beta_*}/2\) from (T5) at \(k=2\), with \(z=\lambda_1/\lambda_0\), and suggested either a smaller constant or checking \(k=1\). The squared determinant of the two endpoint values integrates to \(2\) on the full product. The factor \(1/2\) in (T5) is consumed **once** to make this the Gram determinant \(1\). The kernel lower bound \(e^{-24\beta_*}\) and \((\psi_0(X)\psi_0(Y))^{-1}\ge\lambda_0^2\) then give \(1-z^2\ge e^{-24\beta_*}\). The original coefficient of \(1-z\) follows since \(1+z\le2\). Opus and Grok also found the determinant argument valid.

To avoid depending on any interpretation of that factor, the revision adds the \(k=1\) check. Even retaining only half of the full Gram determinant would give
\(1-z\ge e^{-12\beta}\lambda_0/2\ge e^{-24\beta_*}/2\)
for the low-\(\beta\) branch. The high-\(\beta\) branch always restricts a nonnegative integrand. Half the restricted integral of the squared numerator equals the restricted Gram determinant, which is at least \((7/8)^2-(1/8)^2=3/4\). No contribution with unknown sign was dropped. A zero second eigenvalue belongs to the trivial branch.

### 4. Singleton price and density

After the time links are restored, a chosen loop is in two distinct ring-plane words once each and in two distinct singleton-plane words twice each. Thus \(1^2+1^2+2^2+2^2=10\). The real trace divided by two is the quaternion scalar. No additional factor multiplies its second derivative. The price derivatives therefore obey (S2) with room to spare. Opus independently obtained ten.

For \(0<r\le1\), \((r-\sin r)/2\ge19r^3/240>r^3/14\). The density bound sums both angular preimages of an interior scalar value. The interval of radius \(\delta\) then has conditional probability at most \(2\delta\,56\,\mathrm e(1+6\beta)=1/2\), exactly as required in (S3). Grok's request to lock down the normalization is addressed without changing the final prefactor.

## Not done / not checked

No independent reader proved the small signed comparison or checked the entire continuum attachment. There was no numerical evaluation or formal proof. The result concerns the component estimates, especially the obstruction to separate budgets for the two extensive magnitudes.
