# YM-CMV5. Further defect comparisons in the reverse block criterion

## Proposed result

Two return-order observations sharpen the averaged-information variant
of CMV2/CMV4. A sufficiently small coarse oscillation defect can be
paid using a global range bound with an explicit physical-period
factor. In addition, fine variance inequalities from arbitrarily
fine *fixed* intermediate levels, with common physical constants
and vanishing returned defects as that level increases, imply a
single fine weak inequality along the ordered returns. The latter
does not require a superexponential decay rate of the posterior
defect in the intermediate level.

No physical variance, posterior-coupling or information estimate
has been established here. Paper candidate for independent review.

## 1. Paying the coarse oscillation defect without pairwise coupling

Use the notation of CMV2, including coarse side \(m\),
fine side \(Lm\), fine cube side \(u\), coarse cube side \(v\),
and the actual bounded real fine test \(f\).
Its total oscillation on the full fine configuration space is
\(O_f=\sup_{F,F'}|f(F)-f(F')|\).
For \(M=\lceil Lm/u\rceil\), the cover of the fine lattice by
\(M^4\) cubes of side \(u\), with bases \(x+u j\) for
\(0\le j_i<M\), gives
\[
         O_f^2\le M^4\sum_{j} \mathrm{osc}_{V_{x+uj}}(f)^2.       \tag{1}
\]
Indeed partition any overlaps and telescope changes of the
coordinates of each partition piece; use Cauchy–Schwarz with
the number \(M^4\) of pieces. This holds for every translate \(x\)
of that cover. Average over all \((Lm)^4\) fine bases. For
each fixed \(j\) the translation \(x+uj\) is a permutation.
Consequently
\[
     O_f^2\le M^8(u/(Lm))^4\,\mathcal J_f(f)
                      \le16 M^4\,\mathcal J_f(f),                \tag{2}
\]
because \(1\le Mu/(Lm)\le 2\).
There is no hidden fine-coordinate count besides the number of
physical-size cubes covering the torus.

For every shifted channel of CMV2, the coarse conditional mean
\(g_q(y)\) of \(f\) lies between the minimum and maximum of \(f\).
Thus \(\mathrm{osc}_{W_y}(g_q)\le O_f\) for all coarse bases,
and
\[
     \mathbb E_q\mathcal J_c(g_q)
        \le 16 (m/v)^4 \lceil Lm/u\rceil^4\mathcal J_f(f).        \tag{3}
\]
This is weaker than CMV2 (13) with a pointwise coupling.
It requires no such coupling and applies with the
averaged-information hypothesis of CMV4 alone.
Substitution in CMV2 (7) gives the same positive fine variance
constant, with its defect coefficient now obeying
\[
 \frac{\varepsilon}{\omega}
  \le \frac{\varepsilon_p}{\omega_p}
        +\frac{a\delta K_\alpha^2}{\omega_c}
        +\frac{16\varepsilon_c}{\omega_c}
                    (m/v)^4 \lceil Lm/u\rceil^4 .                \tag{4}
\]
When a coarse defect requires worst-case oscillations, the
period factors in (4) are explicit.

At any fixed issued physical period \(P\), box-size
bounds \(u a_{k+1}\ge\ell_{f,-}>0\) and
\(v a_k\ge\ell_{c,-}>0\) give
\[
            (m/v)^4 \lceil Lm/u\rceil^4
       \le (P/\ell_{c,-})^4(P/\ell_{f,-}+1)^4 .
\]
In particular this factor is independent of the later fine cutoff
at fixed issued period. If the nonnegative coarse defect tends
to zero in each fixed period's inner cutoff return, then the last
term of (4) also vanishes there. The subsequent outer return
cannot reintroduce that term. If only the outer return of the
coarse defect is zero, the corresponding weighted return in
(4) must be checked since the displayed period factor can grow
like the eighth power of the physical period. A vanishing
outer defect alone is insufficient for this comparison.

## 2. Selecting intermediate levels in the ordered return

Use the same unselected fine law at each fitting regulator
\((N,p)\). Suppose, for arbitrarily large fixed intermediate
levels \(k\), the reverse comparison (or any other valid
estimate) proves the original fine weak inequality at all
sufficiently late fitting regulators:
\[
 \omega_0 \mathrm{Var}(f)\le
       \mathcal E_{f,k,N,p}(f)+d_{k,N,p}\mathcal J_{f,k,N,p}(f),
                                                                    \tag{5}
\]
for every bounded continuous real invariant fine function.
The chosen fine cube side \(u_{k,N,p}\) may depend on these
indices, but it satisfies common physical box-size bounds
\(\ell_-\le u_{k,N,p}a_N\le\ell_+\);
\(\omega_0>0\) is common. The nonnegative defects in (5)
can include the posterior, coarse and coupling terms of
CMV2/CMV4 and (4), evaluated at that regulator.
Assume
\[
      d_k^\star=\limsup_{\text{outer }p}\limsup_{N\to\infty}
                                      d_{k,N,p}\ \longrightarrow 0
                 \quad\text{along these fixed }k.                \tag{6}
\]

For a fitting \((N,p)\), among its available levels from that
sequence select one with minimal bound in (5), or within
\(1/N\) of the infimum. Use its corresponding cube side
and defect \(d_{N,p}\), increasing the latter by this
approximation allowance if needed. Since all members of (5)
are inequalities valid on the same original fine law,
all fine test functions simultaneously satisfy
\[
       \omega_0\mathrm{Var}(f)\le
          \mathcal E_{f,N,p}(f)+d_{N,p}\mathcal J_{f,N,p}(f).
\]
The chosen cube sides still satisfy the common physical bounds.
For each fixed level \(k\) in the sequence, its inequality
is available eventually at sufficiently late fitting regulators.
Thus
\[
       \limsup_{\text{outer }p}\limsup_{N\to\infty}d_{N,p}
                             \le d_k^\star .
\]
Let \(k\) increase along the sequence in (6).
The original fine defect has zero ordered upper return.
This is exactly the defect condition for the physical W5
inequality, with the common constant and size bounds in (5).

This selection uses inequalities valid at the finite regulator,
not replacement tests whose norms or returns are allowed to
diverge before the fixed-\(k\) proof. It therefore requires no
estimate uniform in the approximation degree or the
pointwise amplitude of native marked word approximations.
It also does not assume any relationship between the rate
in (6) and those amplitudes. The difficult hypotheses are
the actual finite fine inequalities of (5), obtained for
example from genuine posterior conditional variance, ordinary
coarse conditional variance, and local posterior coupling
or its averaged conditional-information substitute.
The diagonal selection is a consequence once these physical
inputs have been proved, rather than a way to prove them.
