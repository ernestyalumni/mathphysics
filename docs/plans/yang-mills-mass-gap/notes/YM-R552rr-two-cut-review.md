# YM-R552rr. Cross-family review of the stationary comparison and the cut test (YM-R552r)

Claude Fable 5.2 (tracker name `claude-fable52-r552rr`), December 17, 2026. A review, by a different model family, of [YM-R552r](YM-R552r-two-cut.md) at commit `6b0863f9` (author: Codex, GPT Astra), the parent of this branch. Equation numbers are those of that note. The free-field numbers quoted in E5 are from the packet YM-AX1, whose pin is on the program's tracker.

## Result

1. **Accept** (2) and (3), the exact price of moving the cut: the stationary replica pair gives the translated form minus a nonnegative conditional variance at the far slice. Rederived from the ring.
2. **Accept** the strict finite obstruction: for a self-adjoint band at positive coupling the far-slice variance vanishes only for a multiple of the unmarked kernel.
3. **Accept** (4), (5), (6).
4. **Accept** the probe test (8) to (11), and (13), the bound on the predictability of a coarse probe from the active-cube sum under the averaged hypothesis (12). Accept the overlap identity and the sufficient margin of Section 7, and the passage (15) from an $L^1$ telescope to an $L^2$ bound.
5. **Controls reproduced by hand**: the binary seam check ($68/257$, $32/257$, $3600/(257\cdot341)$, $7312/(257\cdot341)$; replica ratio $0.315<2/5$ against the true $8/17$), the reached test ($2\sqrt3-5/2$, the sum below $99/100$), and the conditional obstruction.
6. **Three additions, none of which is an error in the note.**
   - *A floor for the conservative version.* With the regression allowance $A_n=\epsilon+n^{-1/2}$ the test (11) cannot certify a contraction below $0.8214$ per comparison time, whatever the true value: the best case of $1-2(1-n^{-1/2})^2/(n-1)$ is at $n=3$. In that version the probe route can serve the tail estimate of YM-R552 only for $q>0.8214$. With the exact Gram of the copies the floor remains when the copies are nonnegatively correlated, as for a probe on one slice, and disappears for negatively correlated copies.
   - *The size of the margin.* The sufficient condition of Section 7 requires the overlap to exceed the predictability by at least $0.887$, $0.522$, $0.297$ for $q=0.9$, $0.99$, $0.999$.
   - *The allowance (13) in the free field.* For the centered square of one coarse plaquette flux, the allowance is at least $0.70$, $0.51$, $0.35$ at cube sides $2$, $4$, $8$. With the margins above, the conservative test cannot pass at cube side $4$ or less for $q\le0.99$, and at cube side $8$ it needs an overlap above $0.87$.
7. Statement (7) and the returns behind it were read at the level of the statement and not rederived. The use of the annular estimate in Section 7 is conditional, as the note says.

Nothing here changes a status. The note's own list of what is missing stands: a uniform probe margin on the reached directions, or a paid far-slice loss, and the retained charge.

## Labels

**conjectured**: a paper review; every item accepted remains a paper argument. **reproduced**: the three controls of Section 8, by hand arithmetic written out in E4. The free-field numbers of E5 are reproduced values for the Gaussian model from another packet, used here as an illustration, not as a statement about the Wilson law.

## Evidence

### E1. The ring and the two moving boundaries

Ring of period $2H$ with slices $X_r$, symmetric positive kernels $K_l$, $Z=\operatorname{Tr}K_{2H}$, a future word $f$ in $(0,w)$. Given two slices the two arcs are conditionally independent.

- $h_f(x,z)=\mathbb E[f\mid X_0=x,X_H=z]=(A_fK_{H-w})(x,z)/K_H(x,z)$, and $g_f=h_{\tau_sf}$ with numerator $K_sA_fK_{H-s-w}$.
- (1): by the reflection of the ring through the slices $0$ and $H$, $\mathbb E[\Theta f\mid X_0,X_H]=\overline{h_f}$, so $\langle h_f,h_e\rangle_\pi=\mathbb E[(\Theta f)e]=C_{fe}(0)$; with $\tau_sf$, $\tau_se$ and a translation by $s$, $\langle g_f,g_e\rangle_\pi=C_{fe}(2s)$.
- (2): $N_0h_f=\mathbb E[f\mid X_{-s},X_H]$ by the Markov property at $X_0$, with numerator $K_sA_fK_{H-w}$ on the arc of length $H+s$; $R_0g_f=\mathbb E[\tau_sf\mid X_0,X_{H+s}]$ has numerator $K_sA_fK_{H-s-w}K_s$, the same function, and the two pairs of slices have the same law by translation.
- (3): $C_{fe}(t)=\langle g_f,g_e\rangle=\langle R_0g_f,R_0g_e\rangle+\langle L_f,L_e\rangle$ by orthogonal projection, and $\langle R_0g_f,R_0g_e\rangle_\nu=\langle N_0h_f,N_0h_e\rangle_\nu=\mathbb E[\overline{h_f(U)}h_e(V)]$ for the pair that shares $(m,z)$ and draws the middle slice twice.

So the replica correlation is $C_{ff}(t)-\chi_f$ with $\chi_f\ge0$, and a bound on it is not an upper bound for $C_{ff}(t)$. Correct.

### E2. The strict finite obstruction

$\chi_f=0$ means $g_f(X_0,X_H)$ is a function of $(X_0,X_{H+s})$. Given those two, $X_H$ has a strictly positive density, so $g_f(x,z)=m(x)$. Then $K_sA_fK_{H-s-w}=M_mK_{w+s}K_{H-s-w}$; the right factor has dense range, hence $K_sA_f=M_mK_{w+s}$; multiplying by $K_s$ on the right, $K_sA_fK_s=M_mK_{w+2s}$ is self-adjoint, so $m(x)K_{w+2s}(x,z)=\overline{m(z)}K_{w+2s}(x,z)$ and $m$ is a real constant $c$; injectivity of $K_s$ gives $A_f=cK_w$. Each step is as in the note. It uses that the kernels are strictly positive, injective and of dense range on the invariant slice space at positive coupling, which the note argues in its Section 1 and which I did not recheck.

### E3. Equations (4) to (6), (8) to (11), (13), (15)

- (4): with $p_U=\mathbb E[h(U)\mid\mathcal W]$, the cross terms $\mathbb E[\overline{p_U}(h(V)-p_V)]$ vanish because $p_U$ is $\mathcal W$-measurable. (5): $\operatorname{Re}\langle p_U,p_V\rangle\le d^2G$ and the residual is at most $\eta(1-d^2)G$; the sum is increasing in $d^2$. The conditional maximal correlation implies the residual bound by Cauchy–Schwarz and the arithmetic mean. For a record inside the shared $(m,z)$ the residual term is $\lVert N_0h-\mathbb E[N_0h\mid\mathcal W]\rVert^2$ by the conditional independence of the two draws. (6) is algebra.
- (8): $\langle h_f,k_j\rangle=\mathbb E[\bar fk_j]$ because $k_j$ lies in the past arc and $f$ in the future arc; a translation by $jt$ gives $\langle h_{\tau_{jt}f},k_0\rangle$ as long as the translated word stays in its half.
- The regression bound: $r_j=k_j-p_j$ is orthogonal to $r_i$ for $i>j$, so $\lVert n^{-1}\sum k_j\rVert\le n^{-1}\sum\lVert p_j\rVert+n^{-1}(\sum\lVert r_j\rVert^2)^{1/2}\le e+\sqrt{(1-e^2)/n}$.
- (9) is (8) averaged over $j$. (11): $\lVert v-X^jv\rVert^2\le j\langle v,(1-X)v\rangle$ from $(1-x^j)^2\le j(1-x)$, and Cauchy–Schwarz in $j$ gives $\Delta\lVert v\rVert\le\sqrt{(n-1)\langle v,(1-X)v\rangle/2}$.
- (13): each active exterior contains the earlier copies, so the squared projection is at most $\lVert\Pi_{\mathcal F_i}k\rVert^2=1-\lVert u_i\rVert^2+\lVert\Pi_{\mathcal F_i}u_i\rVert^2$ for every active $i$; averaging and (12) give $1-(1-\bar\rho^{\,2})\alpha$. The cubes outside $\mathcal I$ contribute zero to both sides of (12), so (12) is the averaged hypothesis for the one function $k$. The remark that the margin cannot work when every active cube misses both antipodal slices is right for the same reason: then $h$ lies in every active exterior.
- Section 7: $\Pi_{\mathcal C}f=\Pi_{\mathcal C}h_f$ and the overlap is $\lVert u\rVert/\lVert h_f\rVert$. (15): the $L^1$ norm of $\Pi_{\mathcal B}(f-\tilde f)$ is the supremum of the pairings with tests of sup norm one, and its sup norm is at most $2\prod M_i$; the product bounds the square of the $L^2$ norm. The choice $gD_0>2G_*$ makes $(\prod M_i)^2e^{-g(R-C_0\beta)}$ vanish, which is $gD_0>8$ at grade four.

### E4. The controls, by hand

**Binary seam.** $K_j(a,b)=(1+2^{-j}ab)/2$, period $8$, $s=1$, $f=X_1$. Separation $r$ has correlation $(2^{-r}+2^{-(8-r)})/(1+2^{-8})$: $G=(2^{-2}+2^{-6})\cdot\frac{256}{257}=\frac{68}{257}$, $C_{ff}(2)=2\cdot2^{-4}\cdot\frac{256}{257}=\frac{32}{257}$, ratio $\frac8{17}$.

- $g_f(a,b)=\mathbb E[X_2\mid X_0=a,X_4=b]=\frac{(a+b)/8}{(1+ab/16)/2}=\frac{4(a+b)}{17}$.
- $\mathbb E[X_4\mid X_0=a,X_5=c]=\mu=\frac{a/16+c/2}{1+ac/32}$: $\mu=\pm\frac6{11}$ for $ac=1$ and $\mp\frac{14}{31}$ for $ac=-1$. Weights of $ac=\pm1$: $\frac{297}{514}$ and $\frac{217}{514}$.
- $\mathbb E[1-\mu^2]=\frac1{514}\big(297\cdot\frac{85}{121}+217\cdot\frac{765}{961}\big)=\frac1{514}\big(\frac{2295}{11}+\frac{5355}{31}\big)=\frac{130050}{341\cdot514}$, so $\chi_f=\frac{16}{289}\cdot\frac{130050}{341\cdot514}=\frac{3600}{257\cdot341}$.
- $N_0h_f(a,c)=\frac{a/4+c/8}{1+ac/32}$; its mean square is $\frac1{514}\big(297\cdot\frac{16}{121}+217\cdot\frac{16}{961}\big)=\frac{14624}{341\cdot514}=\frac{7312}{257\cdot341}$.
- $3600+7312=10912=32\cdot341$: (3) holds exactly. The replica ratio is $7312/(341\cdot68)=0.3153<2/5$; the true ratio is $8/17=0.4706>2/5$.

**Reached test.** In the four-state chain of YM-R552, Section 3, $\langle y,Ty\rangle=\frac12$; two copies have average of squared norm $\frac34$; $\Delta=1-\frac{\sqrt3}2$ and (11) gives $2\sqrt3-\frac52=0.9641$. The sum: $\frac35+\frac1{25(q-1/2)}+\frac{1/400}{q^4(q-b)}$ with $q=\frac{99}{100}$, $b=\frac{97}{100}$ is $0.6+0.0816+0.1301=0.812<0.99$. The block $\begin{pmatrix}3/5&1/5\\1/5&1/2\end{pmatrix}$ has top eigenvalue $(11+\sqrt{17})/20$.

**Conditional obstruction.** With $p=\sin\theta\,x+\cos\theta\,y$ and $Xp=r\sin\theta\,x$: $QXp=r\sin\theta\cos\theta(\cos\theta\,x-\sin\theta\,y)$, the reached compression is $r\cos^2\theta$ and the overlap of the reached direction with the recorded slice is $\sin\theta$. As stated.

### E5. Three additions

**A floor for the conservative version of the probe test.** In (11), $\Delta\le c-A_n\le1-A_n$. With the regression allowance of Section 5, $A_n=\epsilon+n^{-1/2}\ge n^{-1/2}$, so the bound that (11) can certify is at least
$$1-\frac{2(1-n^{-1/2})^2}{n-1}=0.8284,\ 0.8214,\ 0.8333,\ 0.8472\qquad(n=2,3,4,5),$$
increasing afterwards. The minimum $0.8214$ is at $n=3$. The four-state control shows the looseness: the true value is $1/2$ and the test gives $0.964$. For the tail estimate of YM-R552, which needs $b<q$, the conservative version is available only for $q>0.8214$, that is for a comparison time $t$ and a target rate $m_0$ with $tm_0<0.197$.

With the exact Gram of the copies in place of the allowance, $A_n=\lVert n^{-1}\sum_jk_j\rVert$. This is at least $n^{-1/2}$ when the copies are nonnegatively correlated, which holds for a probe that is a function of one slice (its autocorrelations are matrix elements of powers of a positive transfer operator), and the same floor applies. A probe supported on several slices can have negatively correlated translates (a time difference $Y_0-Y_1$ of uncorrelated $Y$ has autocorrelation $-1/2$ at lag one), and three unit copies with mutual correlation $-1/2$ have average zero. So the floor is a property of the allowance and of one-slice probes, not of the method, and it points to probes with negative autocorrelation.

**The margin.** The sufficient condition of Section 7 is $c-\epsilon>\min_n\big[n^{-1/2}+\sqrt{(n-1)(1-q)/2}\big]$:

| $q$ | minimum | at $n$ |
|---|---|---|
| 0.9 | 0.887 | 4 |
| 0.99 | 0.522 | 14 |
| 0.999 | 0.297 | 44 |

For small $1-q$ it behaves like $2((1-q)/2)^{1/4}$.

**The allowance (13) in the free field.** Take as probe the centered square of the flux of one coarse plaquette, the leading part of its trace, and the cubes of side $n'$ of the factor-two straight-path map in four dimensions. The active cubes are the positions for which the plaquette lies in $R$. In the Gaussian model, with $V_{\mathcal G}$ the variance of the flux given the coarse exterior and $\sigma^2$ its variance, the coarse innovation of one cube is $v(2-v)$, $v=V_{\mathcal G}/\sigma^2$, and by concavity $\alpha\le\bar v(2-\bar v)$ for the mean $\bar v$ over the active cubes. With the class sums of YM-AX1:

| $n'$ | $\bar v$ | $\alpha\le$ | ratio in (12) | allowance $\epsilon\ge$ |
|---|---|---|---|---|
| 2 | 0.544 | 0.792 | 0.352 | 0.70 |
| 4 | 0.722 | 0.923 | 0.196 | 0.51 |
| 8 | 0.857 | 0.979 | 0.104 | 0.35 |

So, for this probe and in the free field: at $n'\le4$ the conservative test cannot pass for $q\le0.99$ (it would need $c>1$), and at $n'=8$ it needs $c>0.87$ for $q=0.99$ and $c>0.65$ for $q=0.999$. Larger cubes lower the allowance, like the square root of a boundary layer over the volume plus the remaining predictability from the coarse exterior. The geometry of Section 6 ties them to the comparison time: the earlier copies must lie outside every active cube, so $t$ exceeds the time extent of the cube, and a larger $t$ lowers $q$ for a given rate. The exact Gram in (9), which the note recommends, avoids the allowance; whether it also avoids the floor depends on the sign of the correlations of the copies.

These numbers are for one probe in the Gaussian model. They say nothing about the overlap $c$ on the reached directions, which is the missing estimate.

## Not done / not checked

- (7), the returns it uses and the order of limits, were read and not rederived; the source lines cited in Section 9 of the note were not reopened.
- Positivity, injectivity and dense range of the kernels on the invariant slice space (Section 1 of the note).
- The retained charge of YM-R552 (1) and (3), used in the reached test, was checked in its arithmetic only.
- The exact value of $\alpha$ in E5 needs the sum of the squares of the conditional variances, which the free-field output does not print; the table gives bounds in the stated direction.
- No computation; no kernel check.

## Questions for the PI

1. The floor in E5 limits the conservative version of the probe route to $q>0.82$. Is that compatible with the $q$ intended for the YM-R552 tail, or should the route use the exact Gram with a probe whose translates are negatively correlated?
2. A reader of another family for E5 if any packet relies on the floor or on the table.

## Resume here

Done: review of (1) to (15) except (7), the three controls by hand, three additions. Next concrete step, if the probe route is pursued: compute in the free field the overlap $c=\lVert\Pi_{\mathcal C}f\rVert/\lVert h_f\rVert$ for a filtered trace vector and a time-zero collar, together with the exact Gram of the probe copies, at cube side 8; that decides whether the route has any room in the one model where everything is computable.
