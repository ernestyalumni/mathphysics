# YM-R552ce. What fixing both boundaries costs

## Result

The single-pin objection in the CD review is correct.
A threshold of \(49/100\) separates either single-pin
test from the two-pin test on the same bit. A spectral
gap alone cannot guarantee that two-pin test, even
after changing the stride. The averaged R552bp comparison
has a separate long-arc estimate.

## Labels

**Conjectured** pending review of the checks.
**Source-claims** for the R552bs and R552bp native
implications. This follows the independent Codex CD
review `7669d5fb` and Opus CC review `2910ff7d` Section 9.
The examples are reversible transfer controls outside Wilson.

## Evidence

### 1. Single endpoint in R552cd Section 6

Let \(P=(I+\Pi)/2\) with \(\Pi\) the stationary redraw
of a bit of one probability \(1/16\). Fix the first
endpoint \(x\) of the six-step loop, summing the opposite
one. For bit readings the unnormalized second moments of
the two differences and their product are respectively
\[
\begin{split}
 A_x&=2P(x,1)P^4(1,0)P(0,x),\\
 B_x&=2P^2(x,1)P^2(1,0)P^2(0,x),\\
 C_x&=2P(x,1)\big[P(1,1)P^4(1,x)-P^3(1,1)P^2(1,x)\big].
\end{split}
\]
Indeed the squared differences require opposite bits
and the mixed moment subtracts lags three from one.
Loop reversal supplies the factors two. Substitution of
\(P^k=2^{-k}I+(1-2^{-k})\Pi\) gives, in common units
\(368640/32^6\), rows \((155,183,62)\) and
\((85,57,34)\) for \(x=0,1\).
At \(9/20\) even equal slopes detect the second row
since \(2C_1/(A_1+B_1)=34/71\).
All bit tests are affine, and in each row
\(100^2 C_x^2<49^2 A_x B_x\).
Thus every single-endpoint subset and both arbitrary
test slopes pass at \(49/100\), also at the opposite
end by reversal and exchange of the inner roles.
Fixing both ends at one still gives \(34/57\).

### 2. Independent check of the stronger obstruction

For \(P=zI+(1-z)\Pi\), \(0<z<1\), and one probability
\(0<p<1\), the inner table at both endpoints one has
entries proportional to \(P(1,u)P(u,v)P(v,1)\).
Its determinant divided by the product of the row
sums equals the correlation by reversal. Canceling
the two row factors gives
\[
 c=\frac{zP(1,1)P(0,1)}{P^2(1,1)P^2(0,1)}
  =\frac{z(z+(1-z)p)}{(1+z)(z^2+(1-z^2)p)}.
\]
Hence \(c>1/2\) exactly when \(p<z^2/(1+z^2)\).
For \(m\ge6\) the event has ring weight
\[
 \frac{(p+(1-p)z^3)(p+(1-p)z^{m-3})}{1+z^m}
 \ \ge\ p^2
\]
since the product minus \(p^2(1+z^m)\) is nonnegative
for \(p\le1/2\), as in the example. A signed bit test
contributes \(4\kappa(1-\kappa)(c-\rho)>0\) there,
where \(\kappa\) is the inner conditional one probability.

At base stride \(h\) take \(J\) independent coordinates
with \(z=1/2,\ p_i=2^{-3i}\). Let \(J\) grow with the
outer periods, fixed through each cutoff. At any fixed
stride \(s>0\), substitute \(2^{-s/h}\) for \(z\)
and choose one fixed index with \(p_i\) below the
threshold. All sufficiently late periods contain that
index. Aligned approximations preserve the strict
margin. The trace at duration \(u>0\) is
\((1+2^{-u/h})^J\) and the gap is \(\log(2)/h\).
This proves the claimed separation at every fixed
stride with period-dependent heat bounds.

### 3. What the averaged test buys

In the stationary ground transform with a simple vacuum,
assume the positive stride operator \(K\) on centered
functions has norm at most \(\sqrt q\). For the two
outer arcs of durations \(l,r\) surrounding the two
strides in R552bp, write their kernels relative to the
stationary law as \(1+r_i\). Their squared residual
norms are \(\eta_i=S(2l_i)-1\), \(l_1=l,l_2=r\).
Under an independent stationary early cut and stationary
two-step chain each residual retains that norm. Therefore
the unnormalized return density \((1+r_1)(1+r_2)\)
differs from one in mean absolute value by at most
\(\beta=\sqrt{\eta_1}+\sqrt{\eta_2}+\sqrt{\eta_1\eta_2}\).
Normalizing costs at most another \(\beta\).

Each conditional variance is an infimum of losses in
\([0,4]\) for tests and predictors in the unit disk.
Its change is at most \(4\beta\) by total variation.
Under the independent early cut the signed difference
averages the form of \((1-K^2)(K^2-q)\) on the terminal
test at fixed early cut, hence is nonpositive.
The original R552bp defect is thus at most
\(4(2+q)\beta\), also for complex tests. This supports
the looser Opus estimate. Trace convergence to one
on **both** arcs is extra. The early arc stays fixed
during the outer return at each fixed offset, while
the spatial volume can grow. The growing product in
Section 2 need not have small early-arc trace excess.

Source checks from the worktree with `N` the notes directory
and `FCD` the path to R552cd:

```sh
git show 7669d5fb
git show 2910ff7d:"$N/YM-R552cc-opus-review.md" | sed -n '223,278p'
sed -n '370,417p' "$FCD"
```

## Not done / not checked

**GAP:** no Wilson sign, thermal bound, persistence
estimate or native gap proof. No measurements.

## Resume here

Approximate the original four-slice law for R552bp
against bounded squared prediction losses. Retain the
common terminal test and average over the ancestors.
