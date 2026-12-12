# YM-R185 | A formal conditional certificate for the binary strip test

## Result

Given the real-valued data below on a finite nonempty chain of cuts, a tested set of measure at least \(m/4\) with variance defect \(1/144\) and gradient coefficient \(m/10\) forces the strict inequality
\[
            50 Z_t(m,2m,2m,2m)^2<53 Z_t(2m,2m,2m,2m).
\]
Here \(Z_t\) is the Wilson integral of YM-R168. At a nonnegative parameter this gives its Six predicate. The conditional implication preserves the multiplier in the frequent-hit test.

## Labels

**kernel-checked** for the numerical and integral implications in sections 1–3. **conjectured** for use of those hypotheses on the physical observations of YM-R180 and YM-R181. The existence of suitable tests in the physical regime is open. An independent replay and statement audit are recorded separately in YM-R185r.

## Evidence

### 1. Numerical inputs

Use the real gradient energy convention of YM-R181. In BinaryCuts.lean a Cut consists of functions \(H,E,A:\mathbb R\to\mathbb R\) with
\[
    H'=2E,\quad E\text{ continuous},\quad E\ge0,\quad H\le1,
                   \qquad 1-A\le H .
\]
All these assumptions hold on the entire real line in \(s\). For numbers \(a>0,b\) the predicate Tracks also requires \(A(s)^4 a^2\le b\) everywhere. It permits \(A\) to vary with \(s\). Good uses the half-open window \((-1,1]\) directly.

In CutTest.lean a Strip has \(r\) such cuts, indexed by \(0\le j<r\), and boundary values \(B_j\) with
\[
  B_0\le1,\qquad H_j(1)\le B_j,\qquad B_{j+1}=H_j(-1).
\]
Thus the test can discard any monotone decrease between two windows. Given \(m>0\), let \(S_j\subset(-1,1]\) be measurable and require
\[
   \sum_{j<r}|S_j|\ge m/4,\qquad
   H_j(s)\le 1/144+(m/10)E_j(s)\quad(s\in S_j).
\]
The latter conditions comprise Good. The assumption that Tracks holds on each used cut is Captures.

### 2. Strict threshold

If \(53b\le50a^2\), the fourth-power inequality makes \(A<71/72\). Set \(d=1/144\). Then \(H-d>d\) throughout. Integrating the derivative of \(\log(H-d)\) on \([-1,1]\) pays at least \(20|S_j|/m\) since the derivative is nonnegative throughout and at least \(20/m\) on the test. The proof uses the interval fundamental theorem of calculus and set integral comparisons for arbitrary measurable test sets. The sign here follows from outward traversal in **decreasing** tilt.

Assume \(r>0\). Summing these estimates gives
\[
             \log(B_0-d)-\log(B_r-d)\ \ge\ 5 .
\]
This contradicts \(B_0\le1,\ B_r-d>d,\ e^5>144\). The strict exponential comparison uses the first thirteen terms including the constant. Thus binary_strict proves \(50a^2<53b\).

### 3. Wilson instance and later thresholds

WilsonCuts.lean takes \(a=Z_t(m,2m,2m,2m)\) and \(b=Z_t(2m,2m,2m,2m)\), with positive integer \(m\). The same compact matrix Gauge and same parameter occur throughout. The formal positivity theorem supplies \(a>0\). WilsonTracks is exactly Captures at these values. The implication wilson_strict requires neither evenness nor nonnegativity of the parameter once the numerical data exist. The posterior construction motivating these inputs uses even lengths and \(t>0\).

For \(t\ge0\), wilson_six gives Six. If \(m\ge512\), wilson_later uses the YM-R168 result at the same coupling to bound the pure-cube excess at \(1200m\) by \(1/320\) and the strip excess at \(600m\) by \(1/40\). The theorem frequent says that if at one fixed positive integer length multiplier the numerical Witness holds frequently along an arbitrary filter, then Six holds frequently at the very same multiplier. A witness may depend on the index of the hit.

### 4. Intended physical interpretation

The intended \(H\) is the variance of the binary posterior mean under a mixture, averaged over the source. The intended \(E\) is its mean squared gradient under that same law. One can use the affinity of the source and opposite slice against the product of their marginals as \(A\), constant in \(s\). The lower estimate on \(H\) and the fourth-power comparison then come from the affinity and transfer arguments of YM-R181. The first boundary can be one and the others the successive values at \(-1\). The paper argument uses different lifts on successive cuts and identical physical endpoint laws.

The formal witness is numerical. It has no fields enforcing a probability law, being a posterior, a Gaussian channel, or even spatial geometry of the observable. The theorem does not assert that a numerical witness comes from these operations. In particular neither the affinity inequality nor the gradient test has been obtained by computing the Wilson law in Lean.

The YM-R185r referee supplied a simple paper example. Whenever \(b\ge(143/144)^4a^2\), take \(r=m\) identical cuts with \(H=1/144,\ E=0,\ A=143/144\) everywhere and \(S_j=(-1,1]\). Use \(B_0=1\) and \(B_j=1/144\) at positive indices. The test holds with equality on total measure \(2m\), and all bounds hold. Thus a sufficiently strong ratio bound already gives a purely numerical witness with no assigned observation. The example has no separate Lean check.

### 5. Reproduction

Under ledger/evidence/YM-R185 see corollaries.md, release.md, three Lean files, check.sh, verify.py and lean-audit.txt. Use the 37 inputs of YM-R168, regenerating the public YM-R134L stage against October pin 3456e5e75cf8d4cd558955a5c7638fba2d68f464. The driver takes the combined evidence tree and the stage as read-only inputs in the pinned offline Lean 4.35.0 mathlib image. Pass the same directories and the transcript to verify.py. The release records the source hashes and six altered-log checks.

The clean author compilation and audit passed 40 modules and 136 reports. The restored 37-source transcript matches SHA-256 6fbd24ea6f65c31a3eb353fb17103277adc49494ae56f9c244437968d222f8f9. All 13 added reports list propext, Classical.choice and Quot.sound only. The complete 218-line transcript has SHA-256 ba9cfd1fe09f37a9707b6238302d3500faec6df1cecac30e3b6ecdcd1a5cd45c. Each of the six registered changes to the log was rejected. The driver checks the axiom lists at compilation. The verifier also pins the entire earlier transcript by hash and checks the added reports individually. A clean compilation remains essential even with these transcript checks.

## Not done / not checked

GAP: constructing the physical cut data and verifying the variance test on sufficiently many cuts remain outside this certificate. The physical seed, a uniform continuum construction, uniqueness and a mass gap do not follow unconditionally.

## Resume here

A further formal bridge would construct the fourth-power inequality directly from the opposite transfer kernel and verify the comparison of the binary discrimination with affinity. For a physical proof one still needs the estimate on the tested sets.
