# YM-SEED45b. A heat reading with quadratic information loss

## Result

Apply independent round heat with generator \(\Delta/2\) for time \(t\ge0\) to the m links of a Wilson separator Z. Write \(T_t\) for the noisy reading. For the original unselected periodic SU(2) law at \(\beta\ge1\),
\[
             \boxed{I(X;Y\mid T_t)\le(135/2)m\beta^2t^2 .}          \tag{1}
\]
Here X and Y are readings strictly on opposite sides. For SEED45 this pays the entire error input \(J_T\) over both lists of fresh squares. At \(t=\sqrt{\rho/(135m)}/\beta,\ 0<\rho<1\), the cost is at most \(\rho/2\).

The comparison uses two full field laws. The clean law separates the ends at the **observed value** of the middle argument. Testing the heat derivative against the original Wilson score reduces the estimate to derivatives of the raw action. No Hessian bound on a marginal density is needed.

## Labels

**Conjectured** pending independent review. **Source-claims** for the geometry and signed comparison. SEED35 uses the same raw Laplacian expression to study a partially observed score. An author-side reader checked the heat argument and supplied the sharper diagonal and off-diagonal count used below. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED35-square SEED44-reveals SEED45-separator
do
    git show 09a285f36:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Full-field relative entropy

Use \(X=S_0,\ Z=S_{\lfloor s/4\rfloor},\ Y=S_s\) of SEED45 on the \(4s,8s,8s,8s\) torus, \(s\ge8\). Each skin reads the four positive links at each boundary anchor. Let m count the middle links. Write f for the normalized Wilson density relative to product probability Haar on **every** link. Its log is
\[
                  \ell=\mathrm{constant}+\beta\sum_p u_p,\qquad
                  u_p=\operatorname{ReTr} U_p/2 .
\]
Use \(\Delta,\nabla\) on just the m unit three-spheres, with \(\Delta\) spectrally nonpositive. In the law with density \(f_t=e^{t\Delta/2} f\) the middle coordinate is \(T_t\) and all other links retain their original values. This follows by symmetry of the heat kernel.

At fixed value of this coordinate, f makes the two sides independent by the anchor range of a plaquette. Thus
\[
                         I(X;Y\mid T_t)\le D(f_t\Vert f).            \tag{2}
\]
First forget everything except X, the middle and Y. Disintegrate the remaining divergence at the middle. The conditional divergence to a product is the conditional mutual information plus the two marginal divergences. The middle marginal divergence is also nonnegative. This argument does not require conditional independence under \(f_t\).

Let \(E_t\) denote the law of density \(f_t\). Put \(a=\Delta\ell+|\nabla\ell|^2=\Delta f/f\), so \(E_0a=0\). At the fixed regulator all functions are smooth and the densities strictly positive. Integration by parts gives
\[
 \begin{split}
 \frac{d}{dt}D(f_t\Vert f)
     &=-\tfrac12 E_t\big(|\nabla\log f_t|^2+\Delta\ell\big)\\
     &=\tfrac12 E_t a-\tfrac12 E_t|\nabla\log f_t-\nabla\ell|^2 .
 \end{split}                                                       \tag{3}
\]
The cross term uses \(E_t\nabla\log f_t\cdot\nabla\ell=-E_t\Delta\ell\). Since \(dE_ta/dt=E_t\Delta a/2\),
\[
                    D(f_t\Vert f)\le (t^2/8)\sup\Delta a.           \tag{4}
\]
Only an upper bound on the raw expression is needed. The exact leading term at fixed cutoff is \(t^2E_0a^2/8\), by Taylor expansion. Equation (4) controls all higher terms uniformly.

### 2. A local upper bound

Let \(n_p\) count active links among the four on p. The linear dependence on each quaternion gives
\[
     \Delta u_p=-3n_pu_p,\qquad
     \Delta^2\ell=9\beta\sum_p n_p^2 u_p\le216\beta m ,
\]
since \(n_p\le4\) and \(\sum_p n_p=6m\). The product of unit three-spheres has Ricci tensor \(2I\), so
\[
 \Delta|\nabla\ell|^2
   =2\|\nabla^2\ell\|_{\rm HS}^2+
                    2\nabla\ell\cdot\nabla\Delta\ell+4|\nabla\ell|^2 .
                                                                    \tag{5}
\]
Count (5) one active link row e at a time in units of \(\beta^2\). Two distinct links share at most one face on this torus. Its mixed Hessian block is the restriction of the quaternion inner product after orthogonal transformations on the two arguments. The squared Hilbert–Schmidt norm is at most three. There are at most \(6\cdot3=18\) other active links on faces through e. The off-diagonal part therefore costs at most 108 per row, including the factor two. Rows count ordered blocks.

On faces through e set \(v_p=\nabla_e u_p,\ A=\sum v_p,\ V=\sum|v_p|^2\). We have \(|v_p|^2=1-u_p^2\) and \(\nabla_e^2u_p=-u_p I_3\). Twice the diagonal squared norm is bounded by
\[
                  6\Big(\sum u_p\Big)^2\le216-36V .
\]
The remaining two terms of (5) on this row give
\[
    4|A|^2-6A\cdot\sum n_p v_p
       \le -11|A|^2+9|A|\sqrt{6V}\le(486/44)V .
\]
Subtract \(5/2\) from the coefficients \(n_p\in[1,4]\) before Cauchy–Schwarz. This expense fits inside the diagonal bound 216. Summing gives
\[
            \sup\Delta a\le m(216\beta+324\beta^2)
                                      \le540m\beta^2 .              \tag{6}
\]
Equations (2)–(4) prove (1). In particular (4) and the first bound in (6) apply to any active list on this torus. Separation is used only for (2).

### 3. Signed test and scale check

Use the **same** reading channel for all pairs of prefixes in SEED45. For either \((\theta,c)=(0,19)\) or \((1/2,42)\), its equation (5) gives
\[
           \mathcal T\le\mathcal B_{T_t}(\theta)+\eta+
                                    (135/2)c\,m\beta^2t^2 .
\]
The squared Gram bound of SEED45 (7) is available by the same substitution. The endpoint directions are unchanged. The conditional means use the original joint prefix posterior followed by this heat channel. The error bound is averaged over the prefixes.

For comparison take m independent scalar triples with \(Z\sim N(0,1/\beta)\) and \(X=Z+E,\ Y=Z+E'\), where the two independent centered Gaussian noises have this same variance and are independent of Z. Observe \(T=Z+\sqrt t\,G\) with an additional independent standard Gaussian. Then \(\operatorname{Var}(Z\mid T)=t/(1+\beta t)\) on each coordinate. The conditional two-dimensional determinant gives
\[
       I(X;Y\mid T)=-\frac m2\log\left[
                       1-\left(\frac{\beta t}{1+2\beta t}\right)^2\right].
\]
The leading term is \(m(\beta t)^2/2\). Thus the scale in (1) can be necessary in a local product model. This control has no long intervening annulus and gives no lower bound on Wilson loss.

## Not done / not checked

**GAP:** At fixed error the sufficient noise amplitude per link in (1) is only of order \(\beta^{-1/2}m^{-1/4}\). The argument uses no decay across either half of the annulus. Small loss of the separator does not give smallness of \(\mathcal B_{T_t}\). The ordered limits use \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), cutoff first at the issued outer index and then the same outer returns. No later-mask or continuum conclusion follows.

## Resume here

Make the channel finite by local positive cubature for heat translates. In tree frames the fresh square values can be concentrated on a small cap. Pay any failure output in conditional information under the original field law.
