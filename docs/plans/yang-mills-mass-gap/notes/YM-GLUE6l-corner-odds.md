# YM-GLUE6l. A free-source lower bound on the Wilson shell odds

## Result

At \(\beta=11949/5000\) and width two, a reachable one-neighbor mask and explicit common center pins give
\[
                       q(z)>1/79                                \tag{1}
\]
for the **normalized** GLUE6j (2)–(3). In particular a uniform small-cost shortcut for all these masks fails. The source cell is completely free, with its entire Wilson weight. Only the prior on the separator is chosen. The prior need not be realized by a Wilson exterior.

This calculation leaves open the conditional moment test, the joint path estimate, different reveal designs, larger cells and the mass gap. In fact the active row here has only one child. Applying the global branching count of 79 to that row is conservative.

## Labels

**Conjectured** pending independent paper review. Exact analytic estimates for one finite geometry. No acquisition or numerical validation.

## Evidence

I used GLUE6j at 8a32c425f for the odds, GLUE6k at 08a000055 for the upper-corner comparison and GLUE6ki at 8c8191c6c for the earlier isolated-mask geometry. The lower corner below uses another path and different link assignments. I checked the spherical series in GLUE6e §3.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 8a32c425f:"$N/YM-GLUE6j-martingale-shells.md" | head -123
git show 08a000055:"$N/YM-GLUE6k-shell-control.md" | sed -n '20,98p'
git show 8c8191c6c:"$N/YM-GLUE6ki-reachable-mask.md" | sed -n '60,156p'
sed -n '70,80p' "$N/YM-GLUE6e-site-posterior.md"
~~~

### 1. A short path with earlier siblings pinned

Use coordinates \(t,x,u,v\), also denoting positive unit steps by these letters. Cell \(j\) owns the positive links based at \(2j+\{0,1\}^4\). Use a large regular torus, say at least 24 cells per axis. Put \(C=0\), \(Q=t\), \(Y=t-x\) in cell coordinates. In the cell time 1 band reveal \(Q\) penultimate and \(Y\) last. Follow the increment of \(Q\) in GLUE6j. Choose children by these deterministic orders in its variance recursion.

| Current center | Chosen next center | Position in free neighbor list |
|---|---|---|
| \(Q\) | \(x\) | first |
| \(x\) | \(-t\) | first |
| \(-t\) | \(C\) | last |

These are unit maximum-distance steps. Each next center is free before the reveal. The first two choices pin just their current centers in addition to the old pins. The last choice pins the entire box of \(-t\) except \(C\), with old pins kept. That box covers the cell times \(-1,0\) of the current box and misses \(Y\). At cell time 1 only \(Y\) is still free. Hence \(N(C)=\{Y\}\), with \(C\) itself free. A test at cell time 9 permits these steps and a further step through \(Y\). This construction uses earlier siblings only, with later band sibling \(Y\) still unrevealed.

### 2. Exact reference law and pins

Now use **site** coordinates. Put
\[
 h=(2,-1,0,0),\qquad b=h-t+x=(1,0,0,0),\quad
 D=U_t(b),\ X=U_x(h),\ T=U_t(h),\ R_k=U_k(h)\quad(k=u,v).
\]
The cell variable is denoted \(\mathcal C\), including \(D\). The four links \(X,T,R_u,R_v\) lie in the hidden part \(I\) of \(Y\). The outer layer of the geometric box has at least one coordinate \(-2\) or 3. On that separator choose product Haar reference on exactly five links
\[
 V=U_x(h+t),\qquad W_k=U_k(h+t),\qquad J_k=U_k(h-x)
                        \quad(k=u,v)
\]
and identity on the rest. Call this measure \(\nu(dy)\). Set all common pins to identity except
\[
             U_x(h-v)=U_t(b-v)=U_u(h-v)=U_v(h-u)=-1.             \tag{2}
\]
The four links are distinct. The sites \(h-v,h-u\) belong to neighbors of \(Y\) pinned in the time 1 band and \(b-v\) is in a pinned time 0 cell. No link in \(\mathcal C\) is assigned.

Use the joint measure on \(\mathcal C,I,y\) proportional to
\[
  d\mathcal C\,dI\,\nu(dy)\,
      \exp\!\left(\beta\sum_{p:\,p\cap(\mathcal C\cup I)\ne\varnothing}
                                             \operatorname{Re} U_p\right).
                                                                    \tag{3}
\]
Intersections count links and all free measures are normalized Haar. There is **one** normalization. By the GLUE6j separation, the conditional source density at separator \(y\) is precisely \(p_y=e^{H_z}K_z/\int e^{H_z}K_z\). Equivalently the chosen prior on \(y\) is \(\nu\) tilted by \(\int e^{H_z}K_z\), which is allowed in GLUE6j (4). Terms involving only pins and shell are absent. An additional tilt depending on the source would change the channel and is never made.

### 3. Plaquette accounting and a local change of variables

Use \(U_i(a)U_j(a+i)U_i(a+j)^{-1}U_j(a)^{-1}\) in the scalar part. A negative \(j\) square through \(U_i(a)\) means the \(ji\) square based at \(a-j\). Each \(W_k\) or \(V\) has just one square in (3), its negative time square. Other squares have anchors at time at least three. Each \(J_k\) also has only one, its positive \(x\) square, since other squares have anchor \(x\le-2\). Integrate \(W_k,J_k\) in their four distinct squares. Each gives the constant \(Z(\beta)=\int e^{\beta\operatorname{Re} U}\,dU\) by Haar invariance. Keep \(V\).

Here is the complete remaining accounting through the marked links. The entries give scalar parts before multiplication by \(\beta\). Write \(l\) for the other transverse direction when \(k=u,v\).

* Through \(D\), the negative \(u,v\) squares give \(+\operatorname{Re}D,-\operatorname{Re}D\), since \(U_t(b-v)=-1\) and all remaining staple links in these two squares are identity. The negative \(x\) square at \(h-t\) gives \(D\cdot X\). The three positive spatial squares are retained with all their free partners.
* Through \(X\), the negative \(u,v\) squares give \(+\operatorname{Re}X,-\operatorname{Re}X\) by \(U_x(h-v)=-1\). The negative time square is the same \(D\cdot X\). The positive time square gives \(\operatorname{Re}(X V^{-1}T^{-1})\) because \(U_t(h+x)=1\). The positive transverse squares are retained.
* Through \(T\), the negative \(x,u,v\) squares each give \(+\operatorname{Re}T\). For instance the negative \(v\) square reads \(U_v(h-v), U_v(h-v+t), U_t(h-v)\), all identity, even though two **different** links at \(h-v\) are negative. The positive \(x\) square is the one with \(V\), and both positive transverse squares have integrated out via \(W_k\).
* Through \(R_k\), the negative time square gives \(+\operatorname{Re}R_k\), the negative \(l\) square gives \(-\operatorname{Re}R_k\) by \(U_k(h-l)=-1\), and the negative \(x\) and positive time squares have integrated out via \(J_k,W_k\). This leaves the positive \(x,l\) squares.

The dot denotes the real four-coordinate inner product on unit quaternions. Count each shared square once. Apart from the displayed terms involving \(D,X,T,V\), the only surviving squares involving the hidden triple \(X,R_u,R_v\) are the three positive spatial squares at \(h\). Their scalar parts are invariant under simultaneous left multiplication of the triple, since the product is conjugated. More explicitly change variables \(R_k=X R'_k\). Conditional Haar gives unit Jacobian and the three scalar parts lose every dependence on \(X\). No frame change is made on the pins. Thus after dropping the four integration constants the density factors as
\[
 F(\mathcal C,I')\,\exp\!\left\{\beta\left[
       D\cdot X+3\operatorname{Re}T+ V\cdot(T^{-1}X)\right]\right\}, \tag{4}
\]
where \(I'\) contains the two new variables and the other hidden links apart from \(X,T\). In \(F\), dependence on \(D\) is through exactly its three positive spatial squares. In particular the earlier two staple cancellations on the free source concern terms in its **actual** action.

### 4. Prediction with full variance normalization

Let \(A(r)=(\log Z)'(r)\), \(a=A(\beta)\), \(d=A(3\beta)\) and \(c=a^2d\). The mean of a spherical tilt with axis \(U\) and length \(r\) is \(A(r)U\). In (4), integrating \(V\) leaves a constant. Given \(\mathcal C,I'\) in that marginal, \(X,T\) are independent with means \(aD,d\), respectively. The conditional mean of \(V\) given the other variables in (4) is \(aT^{-1}X\). Therefore
\[
                     E[V\mid\mathcal C]=cD.                        \tag{5}
\]
Integrating \(X,T\) as well leaves \(F\) up to constants. The conditional field length on \(D\) given the rest in this marginal is at most \(3\beta\), so \(m=|ED|\le d\), since \(A'\) is a variance.

Let \(r_*\) be the maximal correlation between \(\mathcal C\) and the full separator under (3). The centered trace covariance of \(D,V\) equals \(c(1-m^2)\) by (5). On the other hand summing the four real coordinate bounds and applying Cauchy gives an upper bound \(r_*\sqrt{(1-m^2)(1-c^2m^2)}\). Thus
\[
 \frac{q(z)}{1+q(z)}
 \ \ge\ r_*^2\ \ge\ \frac{c^2(1-m^2)}{1-c^2 m^2}
 \ \ge\ a^4 d^2(1-d^2).                                        \tag{6}
\]
This uses the normalized prediction of a shell variable by the entire source. The fixed-source calculation in GLUE6k alone would give no such lower bound for GLUE6j.

### 5. Exact strict margin

Put \(z_0=\beta^2/4\), between \(1.427\) and \(1.428\). The GLUE6e series yields
\[
 a=\frac{\beta}{2}
 \frac{\sum_{j\ge0} z_0^j/[j!(j+2)!]}
      {\sum_{j\ge0} z_0^j/[j!(j+1)!]}.
\]
The first four terms in the numerator at \(1.427\) exceed \(0.784\). The denominator at \(1.428\) is below \(1.906\) by summing through \(j=4\) and bounding the remaining tail by the \(j=5\) term times \(1/(1-1.428/42)\). These finite decimals are rationals, giving \(a>49/100\).

For \(r=3\beta\in(7,36/5)\), the same denominator series with normalized term weights gives \(A(r)/r=E[1/(4+2j)]\) and \(2Ej=r A(r)\). Jensen yields \(d(4+rd)\ge r\), implying \(d>1/\sqrt2\) since \(2\sqrt2+r/2<r\). The series also gives \(1-d^2-3d/r=A'(r)>0\). Substituting \(41/50\) and even \(r=36/5\) gives a negative left side, hence \(d<41/50\). On this interval \(d^2(1-d^2)\) is decreasing. Consequently
\[
 a^4d^2(1-d^2)>
 (49/100)^4(41/50)^2[1-(41/50)^2]>1/80.
\]
This proves (1) by (6). The lower bound is strict, so continuity of (3) and the coordinate covariance bound give a neighborhood of the common pins with the same failure. No quantitative probability of that neighborhood has been used.

## Not done / not checked

**GAP:** neither an \(L^{81}\) lower bound above the threshold nor a failing path sum follows. The geometry and the choice of order matter. The proof excludes a uniform per-mask bound at this coupling and width for orders admitting the displayed mask. It does not exclude uniform control under a better specified order, a moment bound or a transfer gap.

## Resume here

Check the five shell incidences and the cancellations at the multiply used anchor \(h-v\). For a weighted criterion compare the local price to the actual number of remaining children, and keep the shell prior distinction in (3).
