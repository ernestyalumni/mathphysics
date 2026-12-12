# YM-R199 | Conditional heat variances at the diffusive scale

## Result

We give a sufficient test for a first seed using only averaged heat variances of **one-link** conditional densities. It does not require a Poincaré inequality, a bound uniform over all pin values, a count of the entire Dirichlet spectrum or a logarithmic improvement in the length of relaxation. There is a price for each of the order \(m^3\) links. The variance in the test is for the ordinary partly pinned four-dimensional Wilson measure.

Here is one possible sufficient input, with exact quantifiers in Section 5. Put \(m=LM\), spatial periods \(2m\), \(t\sim a\log M,\ a>0\), \(V=(2m)^3\). Write \(\mathcal B(s)\) for the **sum**, not the mean, in (2) below. It would suffice that for some fixed \(A<\infty,\ \eta>0\)
\[
             \mathcal B(s)\le
           A\,\frac{V}{(ts)^{3/2}}
                 \left(1+\frac{ts}{M^2}\right)^{-\eta}               \tag{1}
\]
on a specified dyadic list of heat times between constant multiples of \(m^2/(t(\log m)^2)\) and \(m^2/t\). An arbitrarily slow common decrease in place of the last factor works as well. One large **fixed** \(L\) then suffices. The factor at time \(s\asymp M^2/t\) need not vanish as the mesh is refined at fixed \(L\). The missing task is to prove such a bound, or to meet a finite weighted budget at a single \(L\).

## Labels

**conjectured**. Paper estimate using the positive transfer, one-link disintegration and weighted one-form evolution of YM-R196. The dyadic argument is included. The scaling condition (1) is a target, with no presumption about its validity. No measurements, formal replay or physical gap.

## Evidence

### 1. The tests and the need for an average

Use the periodic fundamental \(SU(2)\) Wilson law with face weight \(e^{-t(1-\operatorname{ReTr}U_p/2)}\), \(t>0\), time period \(m\ge8\) even, even spatial periods at least four and spatial volume \(V\). Take the separating list \(U_1,\ldots,U_N\) in YM-R196 Section 3, at time distance at most \(w\) from zero. For example use the entire spatial slice at zero, in a fixed order. Use the opposite spatial field \(Y\) and put \(D=m/2-w-1\ge1\). We will use integer \(w\) for convenience. Time is circular and temporal link indices have half-integer times. Identify each link with a unit three-sphere.

At index \(i\) condition on the prefix of \(i-1\) links. For each prefix value let \(\mu_i\) be the Wilson law after substitution of these pinned values, including \(U_i\) as a free variable. Write \(P_s^i\) for its reversible scalar heat flow with the ordinary gradient energy. Use \(F_{i,z}\) for the density of the one free link \(U_i=z\) against Haar after conditioning on every other link. As a function on the free product it does not depend on \(U_i\). Set \(p_i(z)=\int F_{i,z}\,d\mu_i>0,\ f_{i,z}=F_{i,z}-p_i(z)\). Define
\[
 \mathcal B(s)=\sum_{i=1}^N\mathbb E_{\rm prefix}
         \int_{S^3} \frac{\|P_s^i f_{i,z}\|_{L^2(\mu_i)}^2}{p_i(z)}
                                                        d\sigma(z). \tag{2}
\]
Each expectation uses the true marginal of that prefix. The conditional heat flows are measurable, for example by the smooth dependence of their coefficients on the finite compact parameter space. Equivalently, conjugate to Haar. The resulting scalar Laplacian has a bounded potential continuous in the pins, so continuity of the heat operators follows by the integral formula for the difference of two heat flows. All bounds on a single fixed box may depend on its size and \(t\).

With \(H_t=\sup_{0\le r\le6t}e^r/\int e^{ry_1}\,d\sigma(y)\), the one-link estimates give
\[
  \mathcal B(0)\le N(H_t-1),\qquad
  \mathcal E_0:=
   \sum_i\mathbb E_{\rm prefix}\int
      \frac{\|df_{i,z}\|_2^2}{p_i(z)}\,d\sigma(z)\le72t^2 NH_t.        \tag{3}
\]
Indeed \(F_{i,z}\le H_t\), \(\int F_{i,z}\,d\sigma(z)=1\) pointwise and \(|dF_{i,z}|\le2t\sqrt{18}F_{i,z}\). In addition \(H_t=O((1+t)^{3/2})\) by the cap estimate of YM-R196. As in YM-R198 Section 2, the chain rule and comparison of relative entropy with chi-squared divergence imply
\[
       K_m/2\le
          \sum_i\mathbb E_{\rm prefix}\int
           \frac{\|\mathbb E_{\mu_i}[f_{i,z}\mid Y]\|_2^2}{p_i(z)}
                                                       d\sigma(z),    \tag{4}
\]
where \(K_m=2\log Z_m-\log Z_{2m}\) at the fixed spatial periods and coupling. In particular nobody may remove the number of links when passing to a per-link bound.

The uniform Poincaré criterion of YM-R198, with coefficient \(m^2/(c t\log^2 m)\) at the unpinned first index, would already force every normalized correlation between time supports separated by \(\delta m\), fixed \(\delta>0\), to tend to zero. Indeed \(\kappa\delta m\sim\sqrt{2c/3}\,\delta\log m\) in its (1). This is incompatible along a common sequence with any such surviving correlation, even if it is very small. The same conclusion holds if the sum of the exceptional probabilities tends to zero, since the empty prefix is deterministic. This objection applies to that **uniform** hypothesis. It motivates the average in (2).

### 2. Propagating one-forms with arbitrary initial data

Suppress the index and prefix. Let \(L=d^*d\) on functions and \(\mathcal H=dd^*+d^*d\) on one-forms with adjoints in the conditional law. Use \(U_s=e^{-s\mathcal H}\). The multiplier in YM-R196 Section 2 can be based on any set of link times. If the initial one-form \(h\) is supported in coordinates with times in \(A\), choose \(M\) with component multipliers
\(\exp(\kappa\min(r,\operatorname{dist}(u,A)))\). For \(\kappa\ge0\), let \(b=3t(\cosh\kappa-1)\). The same calculation applies to \(M U_s h\), since it only uses the evolution on **all** one-forms. The error is the symmetric mixed-Hessian term with row bound \(b\). Thus
\[
 \|M U_s h\|\le e^{bs}\|h\|,\qquad
     \int_0^s e^{-2bu}\|d^* M U_u h\|^2 du\le\tfrac12\|h\|^2 .
\]
If \(\Pi\) projects onto link components at distance at least \(r\) from \(A\), and \(G\) is a smooth scalar of norm one depending only on such links, then
\[
 \begin{split}
          \|\Pi U_s h\|&\le e^{-\kappa r+bs}\|h\|,\\
  \left|\int_0^s\langle U_u h,dG\rangle du\right|
            &\le\sqrt{s/2}\ e^{-\kappa r+bs}\|h\|.                 \tag{5}
 \end{split}
\]
For the second bound move \(M\) from \(dG\), where it is constant \(e^{\kappa r}\), to the other argument and use adjunction followed by Cauchy. At \(\kappa=0\) the estimates hold with no separation. Projecting a smooth form onto a subset of coordinate components preserves smoothness. All components here refer to the product factors and never to a subset of field values.

### 3. Spending the separation over time intervals

Take any \(S>0\), integer \(J\ge1\), and
\[
  s_j=2^{-j} S,\qquad r_j=2^{-j/4}D,\qquad
  L_j=\min\{r_j/16,\ r_j^2/(768t s_j)\}
                   \quad(0\le j\le J).
\]
Use the formula for \(s_j\) also at \(J+1\). For propagation over any time at most \(s_j\) and gap at least \(r_j/8\), choose \(\kappa=\min(1,r_j/(48t s_j))\). Then \(\cosh\kappa-1\le\kappa^2\) and
\[
             -\kappa r_j/8 + b s_j\le-\kappa r_j/16=-L_j .
\]
Also \(r_j-r_{j+1}\ge r_j/8\).

Fix \(f=f_{i,z}\) and let \(A\) be the times of its coordinate support. The distance to every link of \(Y\) is at least \(D\). A constant centered test is zero and may be skipped. Put \(a_s=dP_s f\), so \(a_{s+u}=U_u a_s\). Let
\[
         R_j=\|\mathbf 1_{\{{\rm dist}(\cdot,A)\ge r_j\}}a_{s_j}\|.
\]
Equation (5) from time zero gives \(R_J\le e^{-L_J}\|df\|\). For \(j<J\), split \(a_{s_{j+1}}\) into the part at distance less than \(r_{j+1}\) and its complement. The near part has distance at least \(r_j-r_{j+1}\) to the projection defining \(R_j\). Use (5) on it and ordinary contractivity on the other part. This proves
\[
                      R_j\le R_{j+1}+e^{-L_j}\|a_{s_{j+1}}\| .
\]
For a smooth test \(G\) of \(Y\) with norm one, the near part also has distance at least \(D-r_{j+1}\ge r_j/8\) to the coordinates of \(G\). Thus its contribution and the remaining part on this interval satisfy
\[
 \left|\int_{s_{j+1}}^{s_j}\langle a_u,dG\rangle du\right|
      \le \frac{\sqrt{s_j}}{2}
                  ( R_{j+1}+e^{-L_j}\|a_{s_{j+1}}\|).
\]
For the initial interval \([0,s_J]\) we get \(\sqrt{s_J/2}\, e^{-L_J}\|df\|\). Each parenthesis is bounded by \(e^{-L_J}\|df\|+\sum_{j<J}e^{-L_j}\|a_{s_{j+1}}\|\) by the recursion. The sum of the prefactors including the initial one is at most \(2\sqrt S\), by the geometric series. Finally,
\[
        \|a_{s_{j+1}}\|\le\sqrt{2/s_j}\ \|P_{s_{j+2}} f\|.
\]
This follows by integrating the nonincreasing squared gradient norm on \([s_{j+2},s_{j+1}]\), using the scalar energy identity. The ordinary remainder after all intervals has size at most \(\|P_S f\|\). Pass by approximation to all unit \(L^2\) tests of \(Y\) and take the supremum. We have proved
\[
 \|\mathbb E[f\mid Y]\|\le
     \|P_S f\| + 2\sqrt2\sum_{j<J}2^{j/2} e^{-L_j}\|P_{s_{j+2}} f\|
                       +2\sqrt S\,e^{-L_J}\|df\|.                    \tag{6}
\]
There is no derivative of the distant test, and there is no uniform-in-time gap hypothesis.

### 4. A finite budget on the original box

Apply the triangle inequality in the direct sum of the spaces indexed and weighted as in (2). By (3), (4) and (6),
\[
 \boxed{\displaystyle
   \sqrt{K_m/2}\ \le\
    \sqrt{\mathcal B(S)}
     +2\sqrt2\sum_{j<J} 2^{j/2} e^{-L_j}\sqrt{\mathcal B(s_{j+2})}
     +2\sqrt{72 S t^2 N H_t}\ e^{-L_J}.}                             \tag{7}
\]
In particular the right side at most \(1/7\) implies \(K_m\le2/49<1/20<\log(53/50)\). This gives a one-sided test at a single box, with every coefficient specified. It is also a lower constraint on the weighted relaxation sum when the cost is appreciable. There is no converse asserting that small \(K_m\) implies small heat variances.

A second form gives a criterion in terms of a weighted spectral measure. Let \(\mathcal N\) be the positive measure obtained by replacing the squared heat norm in (2) by the squared norm of the projection of \(f_{i,z}\) onto a Borel set of eigenvalues of the nonnegative scalar generator for that prefix. The spectral measures use the same prefix averages and the same density divisor. They can equivalently be defined by bounded continuous spectral calculus, since the semigroup is measurable and has finite total averaged mass at time zero. Thus \(\mathcal B(s)=\int e^{-2s\lambda}d\mathcal N(\lambda)\), with total mass bounded in (3). No mass at zero occurs, by connectedness of each free product and centering at its own prefix.

Set \(S=D^2/t\), and suppose \(r_j/16\ge2^{j/2}/768\) for \(0\le j\le J\). Then \(L_j=2^{j/2}/768\). Put
\[
     B_*=\int\exp[-(S\lambda)^{1/3}/768]\,d\mathcal N(\lambda),\qquad
     A_*=2+2\sqrt2\sum_{j\ge0}2^{j/2}\exp[-2^{j/2}/1536] .
\]
The first two terms of (7) sum to at most \(A_*\sqrt{B_*}\). Indeed with \(x=S\lambda\),
\[
           2^{j/2}/1536 + x/2^{j+2} \ \ge\ x^{1/3}/1536
\]
by splitting at \(2^{j/2}=x^{1/3}\). Apply it to the unsquared exponential in the heat norm, keeping the other half of \(L_j\) for the summable series. The term at \(S\) uses \(e^{-x}\le 2e^{-x^{1/3}/1536}\), separately on \(x\le1\) and \(x>1\). This version is conservative. It makes explicit that eigenvalues are charged with their overlap on the one-link density tests. A count with unit weight on every mode is not required.

### 5. Physical lengths with a cutoff at short heat times

Let \(V=(2m)^3\) with \(N=O(V)\), \(w=O(1)\), and \(t\sim a\log M,\ a>0\). For each fixed integer \(L>0\) let \(m=LM\) be even and take
\[
            S=D^2/t,\qquad J=\left\lceil 2\log_2(3072\log m)\right\rceil .
\]
Throughout the list for sufficiently large \(m\),
\(2^{3j/4}\le2^{3J/4}=O((\log m)^{3/2})\le48D\). Thus \(L_j=2^{j/2}/768\) and \(e^{-L_J}\le m^{-4}\). The last term of (7) is
\[
        O\big(m^{-4}D\sqrt{tN H_t}\big)
                       =O(m^{-3/2}(\log m)^{5/4})=o(1).
\]
Only \(S\) and the \(J\) times \(s_{j+2}\) for \(0\le j<J\) need an input. The smallest is \(S/2^{J+1}\), of order \(m^2/(t(\log m)^2)\). This uses a logarithmic cutoff in the list of earlier times, while the largest heat time is of order \(m^2/t\).

Suppose for arbitrarily large fixed \(L\), at arbitrarily fine applicable meshes for each such \(L\), the **same mesh** satisfies (1) on this whole list with common \(A,\eta\). Here and in this quantifier, \(N\le C_0 V,\ w\le w_0\) with common finite \(C_0,w_0\). All four constants \(A,\eta,C_0,w_0\) are independent of the running \(t\), the mesh and the multiplier. For \(D\ge m/4\) we have \(\sqrt V/D^{3/2}\le\sqrt{512}\). For \(s=S/2^k\) the square root in (1) is bounded by
\[
        \sqrt{512 A}\, 2^{3k/4}
                   \left(1+\frac{L^2}{16\cdot 2^k}\right)^{-\eta/2}.
\]
The \(S\) term tends to zero as \(L\to\infty\). For the sum use \(k=j+2\) and dominate by a fixed multiple of
\[
             \sum_{j\ge0} 2^{5j/4}\exp[-2^{j/2}/768]<\infty .
\]
For each fixed \(j\) the extra factor tends to zero as \(L\to\infty\). Dominated convergence gives a single fixed \(L\) for which the first two terms of (7) sum to less than \(1/8\) at all its sufficiently fine hits. The explicit last term is then less than \(1/7-1/8\) eventually. Hence we obtain the six-percent test at arbitrarily fine meshes at that fixed multiplier. The same proof works for a common bounded nonnegative nonincreasing function tending to zero in place of \((1+x)^{-\eta}\). Conversely a positive lower bound on \(K_m\) over those lengths and meshes precludes this joint profile.

The proof separates two requirements. The power \(3/2\) absorbs the number of observations at scale \(\sqrt{ts}\). Without the final decrease in (1) it gives a bounded estimate at time comparable to \(m^2/t\), with no reason for the absolute constant to be small. Some extra evidence is needed for the last decrease or directly for the finite budget.

## Not done / not checked

GAP: neither the scale power nor the final decrease is established on the physical Wilson law. The estimate is an implication from autocorrelations of the specified local densities in conditional reversible heat dynamics. Monte Carlo update counts are not the heat time in (2). An unconditioned spectral gap, or a decay estimate on a fixed list of gauge-invariant observables alone, does not verify this input. The proof gives no continuum construction, uniqueness or physical mass gap.

## Resume here

Choose an order of the links and study whether the boundary created by the prefix suppresses the long-wave part of each successive local density. Check the normalization on an exactly solvable field first. Compute the exponent and the contribution of the first few indices, which may be very different from those in a typical long prefix.
