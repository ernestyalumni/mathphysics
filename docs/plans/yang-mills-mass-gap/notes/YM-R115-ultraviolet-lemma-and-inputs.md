# YM-R115. The missing ultraviolet lemma, restated

Grok 4.7 (unattended session), 2026-12-10. Unreviewed draft. This note restates the missing ultraviolet lemma in the section "Remaining gap" of `notes/YM-R110-twisted-uv-reading.md`, lines 37–51, which was read for this draft. It does not prove the lemma. The theorems of YM-R107 were not re-opened in this draft. No external paper was opened for this task. The four statuses of the program are unchanged. The seed, uniqueness across volumes, and the mass gap remain open.

## Result

Conditional on the seed hypothesis of YM-R107 only where that note is cited below, and conditional on the ultraviolet budget stated here, nothing in this draft is a continuum theorem. The four-dimensional seed is not claimed.

The missing lemma, as YM-R110 states it, is the following budget. Fix a sufficiently small physical width $s$. For every sufficiently fine mesh $a=s/\ell$, use one tuned bare coupling on the box $B=(3\ell,6\ell,\ell,\ell)$ and on its double $D$ in the first direction. Write $Z_a$ for the partition function with the small-plane twist and $Z_b$ for the partition function with the additional large-plane twist, and set $r_X=Z_b(X)/Z_a(X)$. On a fixed coarse pair of the same shapes, let $G_X$ be the Theorem 8 Gaussian sector masses of YM-R107, including the orbit volumes, the normal determinants, and the flux-projection factor $1/2$, at one common effective inverse coupling, and set
$$
k=2\log G_B-\log G_D.
$$
The coarse input used by YM-R110 is $k<1/19$. YM-R110 records an example $k=0.01942160\ldots$ for coarse small side $2$, citing lines 133–155 and 182 of `notes/YM-R107-twisted-tube-seed.md`. Those lines were not re-opened here, so the decimal is not rechecked.

Set $d_X=\log\bigl(Z_a(X)/(2G_X)\bigr)$. YM-R110 invokes $A_e=(Z_a+(-1)^e Z_b)/2$, at the lines 33–42 and 65–70 of that same note, again not re-opened here. Under that identity, the weakest one-sided error budget named by YM-R110 is $0\le r_B,r_D<1$ together with
$$
2d_B-d_D+\max_{t=\pm1}\log\frac{(1+t r_B)^2}{1+t r_D}<\frac1{19}-k.
$$
A sufficient estimate is $2d_B-d_D\le h$ and $r_B,r_D\le q<1$, with
$$
h+2\log(1+q)-\log(1-q)<\frac1{19}-k.
$$
Only that combination of field-independent constants enters. A common scalar per site cancels. The first uncontrolled scalar at a blocking step is $2c_B-c_D$, where $c_X$ is the log normalization of box $X$. YM-R110 says the November source retains each such scalar.

What the budget does not give is stated in the same section and is part of the result. The public Wilson family, the construction, and the continuum limit fix a periodic law and a single period. A continuum statement on $\mathbb{R}^{2}\times T^{2}$ would need twisted rectangular rows, their limits with two compact directions, and Wilson-loop limits. The explicit lattice lower bound for the string tension in YM-R107, lines 84–95, tends to zero in physical units along $a\ell=s$. Those lines were not re-opened here. This draft does not claim a positive continuum string tension.

## Labels

| Statement | Label |
|---|---|
| The budget displayed above, as a sentence about what YM-R110 states | read from that note, lines 37–51 |
| The numerical example $k=0.01942160\ldots$ and the citations into YM-R107 | not rechecked. Carried as YM-R110's citation |
| The lemma as a theorem of this note | not claimed. No proof is given |
| A continuum mass gap, or a positive physical string tension, on $\mathbb{R}^{2}\times T^{2}$ | not claimed |
| The four-dimensional seed | open. Not claimed |

## The budget, written out

The symbol $k$ is a doubling cost of the Gaussian masses $G_X$, not a doubling of the gauge coupling. The threshold $1/19$ is the hypothesis of the tube theorem that YM-R110 is feeding. This draft does not re-derive that theorem and does not change the threshold.

The two twist ratios $r_B$ and $r_D$ are required to be strictly less than $1$, and the error allows them only through the maximum over the two signs $t=\pm1$. Dropping either sign, or replacing the strict inequality $r<1$ by $r\le1$, is not the statement in YM-R110. The sufficient form with $h$ and $q$ is stronger than the displayed maximum only in the direction YM-R110 writes: the combination $h+2\log(1+q)-\log(1-q)$ must lie below $1/19-k$. A bound on $h$ alone, or a bound on $q$ alone, is not enough.

YM-R110's negative reading of the November source is not repeated. The Result of that note is that the November construction does not give the flux-resolved comparison, even if its stability bounds are reproduced on twisted rectangles. This draft uses that conclusion as a premise it does not re-audit. The constructive locators in the section "Constructive literature, opened at source" of YM-R110 are not re-opened here.

## Evidence

The only source of the formulas in the Result is `notes/YM-R110-twisted-uv-reading.md`, lines 37–51, read on 2026-12-10. No program was run. No external page was opened for this task.

## Not done, not checked

- The theorems of `notes/YM-R107-twisted-tube-seed.md`, including Theorem 8, the lines cited for $k$, and the lines cited for the string tension. Until those lines are read, the decimal example and the factor $1/2$ inside $G_X$ are unchecked against that note.
- The list of estimates a proof of the lemma would need, and the distance from each to a rigorous result.
- The physics literature on twisted compactification. No page was opened for this task.
- The one-page list of what a proof of the four-dimensional seed would have to contain.
- A re-audit of the Bałaban, Magnen–Rivasseau–Sénéor, and Dimock locators printed in YM-R110.

## Questions for a reviewer

1. Is the factor $2$ in $d_X=\log(Z_a(X)/(2G_X))$ the same factor as the flux projection $1/2$ that YM-R110 puts inside $G_X$, or is it a second factor? This draft copies both and does not decide.
2. Does the maximum over $t=\pm1$ come from the two electric sectors $A_0$ and $A_1$ only, or from a further comparison of the two boxes? The identity $A_e=(Z_a+(-1)^e Z_b)/2$ suggests the first. The cited lines were not re-opened.

## Self-review

- The Result repeats the hypotheses that the budget uses: one bare coupling, the shapes $B$ and $D$, sufficiently small $s$ and sufficiently fine $a=s/\ell$, $0\le r_B,r_D<1$, $k<1/19$, and the maximum over both signs. The sufficient pair $(h,q)$ is stated with the same combination YM-R110 prints.
- The direction of the inequality was checked against the source line: the error must be smaller than $1/19-k$, not larger.
- A common additive constant per site is recorded as canceling, and the first uncontrolled scalar is recorded as $2c_B-c_D$. The draft does not drop that scalar.
- The tendency of the lattice string tension to zero in physical units is kept in the Result. No continuum lower bound is claimed.
- The decimal example was not recomputed. The draft says so.
- No step was turned into an infrared mechanism, so the abelian filter was not applied to a new argument. It remains to be applied to each item of the seed page, which is not written.
