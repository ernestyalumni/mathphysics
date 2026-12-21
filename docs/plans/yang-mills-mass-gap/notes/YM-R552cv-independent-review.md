# Independent paper review of R552cv

**Verdict. Accept** the conditional statements (1)–(9) and the independent-bit control at `172d16689cf96d4da53d4ee093b3a53c94c9242a`. All line numbers below refer to `YM-R552cv-opposite-cut.md` at this pin. This is an independent same-family Codex review. **Source-claims** for the R551 transfer construction and AM's native preparation. **GAP** for the Wilson sign and relative visibility. I found no required correction.

## Thermal weights and returns

- Lines 57–98. With the near boundary as row, the two marked-transfer arrays contribute a common long-arc factor with duration (P-W_u-W_v). A near translation therefore multiplies by (t), including when (t>1). At the far endpoint every term of a diagonal reading is nonnegative and the ordinary product is bounded by one. This proves (2) even for a complex mark. Write (a=1-t^2). In Cauchy–Schwarz the weights are (|a|t^2) on the slice and (|a|) on the translated word. Their signed sums are (qD+B) and (G_{k-h}). On the reverse orientation their magnitudes cost at most (2h/[e(P-4h)]) and (2h/[e(P-2L-2k)]), respectively. The second duration uses the actual width (L+k-h). Doubling both costs bounds the absolute sums. This also proves the second factor of (1) is nonnegative when its signed term is negative.
- Lines 102–159. Fix (delta>0). After division by (D(g)+delta), the first factor is at most (q+(sigma+2epsilon_1)/delta), uniformly in the disk. The other factor is bounded at fixed shift. AM §§3–4 give one countable extraction for all fitting Gram entries, first within each period, then along periods. On this extraction (3) holds. The unconditional iterated lower limit in (4) is also a lower bound on that extraction. Subtract its convergent (G_k) term there and then send (delta) to zero. This gives the comparison at every good fixed (k), without extracting optimizing disks. After BF's disjoint-seed preparation the moments for all those shifts belong to one positive measure ((1-x^h)dmu_u). Its successive (h)-step ratios tend to the (h)th power of its top support unless it is zero or supported at zero. Arbitrarily late good shifts suffice. AM (4) approximates the determining native vectors, and the native restriction (X=e^{-2H}) supplies the factor two in (5). Zero energy and the stated upper endpoint remain possible.

## Residuals and the bit family

- Lines 164–200. The polar form of the decrement paired with a single slice is exactly the conditional-score pairing. Completing the complex scalar square is valid because (D(g)+delta>0). The minimizing scalar has magnitude at most (2/delta), giving the quoted reverse-tail bound for the residual. Given the center and aligned opposite slice the reflected halves factor under the actual two-boundary law. Subtracting the center prediction yields the variance in (7). The nonnegative lag-(2h) diagonal then gives the claimed inequality.
- Lines 204–257. Factoring the signed polynomial in (8) leaves a negative part only on (t>1), bounded there by (4homega t^4). In (9) the mixed coefficient multiplying (2\operatorname{Re}(overline G E)) is (-p(t)(t+r)) on both sides. The squared coefficients reduce to ((1-t)(t+r)(t-r)^2/gamma) and (gamma(1-t)(t+r)). The new band has width (h) and disk-norm bound (1+r+2gamma), giving the stated reverse cost. Center conditioning gives the displayed (P_{2h}-T^2) expression. The shorter sign still requires control of the residual.
- Lines 261–307. Log convexity of the bit correlation bounds each nonconstant Walsh mode by the stated scalar sign. The one-bit conditional endpoint channel has centered eigenvalue (b/(1-m^2)). Its tensor powers have the same largest centered singular value. The center-conditional projected endpoint readings have norm at most one, uniformly in the bit count, whereas the empirical centered product separates the joint and product laws as (nb^2) diverges. This proves the separation for a family with growing multiplicity.

## Independent endpoint and finite-period checks

Take a single fair bit with the paper's positive transfer, and take the mark to be the time-zero bit. Every disk is (c+dx) with (|d|le1). Its decrement is (|d|^2(1-\rho_{2h})), and its score pairing has magnitude (|d|\,|\rho_k-\rho_{k+2h}|). The pure bit attains the supremum, so
\[
 V_{k,delta}=\frac{(\rho_k-\rho_{k+2h})^2}{1-\rho_{2h}+delta},
 qquad G_k=\rho_{2k}-\rho_{2k+2h}.
\]
For (P=16,h=1,k=5,L=0) the fit condition holds and (G_k<0) because (\rho_{10}=\rho_6<\rho_4=\rho_{12}). After the ordered return at fixed shift, then removal of the regularizer, both readings equal (e^{-2klambda}(1-e^{-2hlambda})). At (e^{-2hlambda}=q) the returned slice sign vanishes and this visible mode sits exactly at the upper endpoint of (5).

**Not checked.** No Wilson estimate of (4) or of the CI sign, numerical measurement, Lean verification, or independent reconstruction of the native continuum assumptions. The endpoint calculation is an algebraic positive-transfer control.
