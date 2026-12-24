# YM-R110p. What partition functions alone give for "not trivial": pressure and mass at every cutoff

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026. Packet YM-R110p, proposed by `claude-mac-b` (Claude Opus 5.6), who also checked the first form of Section 2 and tested it on a free lattice field. Branch `ym/YM-R110p-claude-mac-a-pressure`, on top of YM-R110u. Paper, and three programs with exact transfer matrices of solvable models; their design and predictions were registered in `e86d1791` before any of them existed.

## Result

YM-R110t, Proposition 9, gives from the seed a continuum limit of SU(2) on $\mathbb R^4$ with a gap, and leaves open whether the limit is trivial. YM-R110u looked for an answer in local observables. This note asks what follows from **partition functions of periodic boxes alone**, which are what the seed is made of. The answer has two parts that must be kept apart.

**(A) For the full lattice system, at every cutoff.** Let $F=\log Z$ on periodic boxes, $p_j(L)=2F(L)-F(D_jL)$ the cost of doubling side $j$, and $h$ the scale of the seed.

1. *Pressure (Proposition A).* Let $\kappa=p_1(h;2h,2h,2h)\le\frac1{100}$ and $\kappa'=p_1(h;4h,4h,4h)$. Then for all cubes $y_n=(2^{n+1}h)^3$, $n\ge1$,
$$\frac{p_1(h;y_n)}{|y_n|}\ \ge\ \frac{\kappa'-72\,\kappa^2}{64\,h^3},\qquad\text{hence}\qquad\frac{\log\operatorname{Tr}(T/\lambda)^h}{|y_n|}\ \ge\ \frac{\kappa'-72\,\kappa^2}{128\,h^3}.$$
   So the pressure at the temperature $1/h$ is positive in infinite volume as soon as $\kappa'>72\kappa^2$; one expects $\kappa'\approx8\kappa$. The **extended seed** is therefore one more number: a lower bound for $\kappa'$, the cost of doubling the time at the cube $(4h)^3$.
2. *The rule that was proposed for this step is not available, and is not needed.* "The cost of doubling one spatial side at most doubles when another spatial side is doubled" followed in YM-R110t from an exchange symmetry between a short and a long side. For two spatial sides of equal length the identity behind it is empty. What is true: every spatial cost is at most the time cost plus a second-order term, and from the second round of doublings on all spatial costs are of second order in one number of the first round (Lemmas 2 and 3). The condition "$p_2\le\kappa/4$" of the first plan is neither needed nor sufficient in four dimensions; with one spatial direction it is the same as a lower bound for $p_1(h,4h)$.
3. *Mass from above (Propositions B and B$'$).* The gap $E_1(y)$ of the transfer matrix in the volume $y$ satisfies $e^{hE_1(y)}\le s(h;y)/s(2h;y)$, so an upper bound for the mass needs a **lower** bound for a trace at a second time. With the gap seed at the scale $h$, one such bound at the scale $2h$ in a box of aspect ratio $r$, and $r$ larger than about the ratio of the two mass bounds, a recursion over the scales gives $m_{\rm low}\le E_1(y)\le m_{\rm up}$ for all volumes $y=2^nrh$, with explicit constants. This is Proposition B, with one spatial direction, where every step was tested. In four dimensions the same three steps go through with the calculus of Lemma 2 (Proposition B$'$, Section 4, a paper proof without a test); there $r\ge4$ and the condition reads $m<\frac r2m_{\rm low}$ up to a constant.
4. *Limits (Section 5).* All bounds are uniform in the cutoff if the two seeds are. So along a subsequence of cutoffs the measures of states $\sum_ke^{-hE_k}\delta_{e^{-hE_k}}$ in a fixed box converge to a nonzero measure whose support has its top in $[e^{-hm_{\rm up}},e^{-hm_{\rm low}}]$.

**(B) For the limit fields.** *None of this shows $\mathcal H\ne\mathbb C\Omega$ for the Hilbert space of block fields of Proposition 9 (b).* I see no argument that independence of the block fields across every plane forces $p_1=0$, and at the level of the properties used so far there is a counterexample: two independent subsystems, the block fields built from one of them (Section 6). What is missing is one inequality, (O) in Section 6: a block vector of some fixed level has a component of fixed size in the spectral subspace of energies up to $m_{\rm up}$, uniformly in the cutoff. For the limit fields the only statements I know are those of YM-R110u (`Wcmain`, `CompleteWeak`, for the fields of the source).

**What this is not.** No proof that the limit of Proposition 9 is not trivial, and no proof of the extended seed: both seeds are hypotheses on ratios of partition functions on a few boxes (step M3 stays open). Proposition B$'$ has no test and no second reader.

## Labels

- Lemmas 1 to 3, Propositions A, B and B$'$: **conjectured** (complete paper proofs from four properties of $F$; no second reader except that `claude-mac-b` rederived Lemmas 2 and 3 and the losses of the second round). Section 5: **conjectured**, a sketch.
- The tests of Section 7: **reproduced** in double precision on solvable models. They test the algebra, not Yang–Mills theory.
- That Wilson's lattice gauge theory has the four properties (positive transfer matrix with a simple largest eigenvalue in every direction, symmetry of $F$): taken over from YM-R110t and the text of YM-R110x.

## Evidence

### 1. The calculus of costs

Let $d\ge2$. For every periodic box $L=(L_1,\dots,L_d)$ let $Z(L)>0$ with: (P1) $Z$ is symmetric in the sides; (P2) for every direction $j$ and every choice of the other sides there is a positive semidefinite trace-class operator $T_j$ with a simple largest eigenvalue $\lambda_j$ such that $Z(L)=\operatorname{Tr}T_j^{L_j}$ for all $L_j\ge1$. Put $F=\log Z$, $D_j$ the doubling of side $j$,
$$p_j(L)=2F(L)-F(D_jL),\qquad s_j(L)=\operatorname{Tr}(T_j/\lambda_j)^{L_j}-1 .$$
In the words of the program's strategy (`03-MASS-GAP-STRATEGY.md`, the purity bounds): $e^{-p_1(L)}=\operatorname{Tr}\rho^2$ is the *purity* of the state $\rho=T_1^{L_1}/\operatorname{Tr}T_1^{L_1}$, and $e^{p_1}-1$ is the purity defect. So $p_1$ is the Rényi entropy of order 2 of the thermal state at the temperature $1/L_1$, and Proposition A below says that this entropy is extensive.

Let $g(s)=\log\frac{(1+s)^2}{1+s^2}$, $\hat g$ its inverse on $[0,1]$, and $\Phi(p)=2\log(1+\hat g(p)^2)$ for $0\le p<\log2$. Both increase; $\hat g(p)\le.54\,p$ and $\Phi(p)\le.58\,p^2$ for $p\le\frac19$, and $\Phi(p)\le.63\,p^2$ for $p\le\frac15$ (`constants.txt`).

**Lemma 1.** *(a) $p_j(L)=2\log(1+s_j(L))-\log(1+s_j(D_jL))\ge0$ and $s_j(D_jL)\le s_j(L)^2$. (b) If $p_j(L)<\log2$, then $s_j(L)\le\hat g(p_j(L))$ and $p_j(D_jL)\le\Phi(p_j(L))$. (c) $p_j(D_iL)-2p_j(L)=p_i(D_jL)-2p_i(L)$. (d) $p_j(L)\le p_i(L)+\frac12p_j(D_iL)$ and $p_i(D_jL)\ge2p_i(L)-2p_j(L)$. (e) If $L_i=L_j$, then $p_i(L)=p_j(L)$.*

*Proof.* (a) $F(L)=L_j\log\lambda_j+\log(1+s_j(L))$, and $\sum\rho_k^{2x}\le(\sum\rho_k^x)^2$ for $\rho_k\ge0$. (b) If $s=s_j(L)\ge1$, then $s_j(D_jL)\le s$ gives $p_j\ge\log(1+s)\ge\log2$. So $s<1$, and $p_j\ge g(s)$ by (a), which is the first claim. Then $p_j(D_jL)\le2\log(1+s_j(D_jL))\le2\log(1+s^2)$. (c) Both sides are $2F(D_iL)+2F(D_jL)-F(D_iD_jL)-4F(L)$. (d) is (c) with $p\ge0$. (e) is (P1). $\square$

(b) is Lemma 2 of the text of YM-R110x for arbitrary directions. The step that YM-R110t adds, "if $L_i=2L_j$, then $p_j(D_iL)\le2p_j(L)+\Phi(p_j(L))$", follows from (c), (e) and (b), because in $D_jL$ the sides $i$ and $j$ are equal. **If $L_i=L_j$, (c) says nothing about $p_j(D_iL)$**: both sides are the same number by (e). This is the case of two spatial sides at a fixed time.

From now on $d=4$, side 1 is the time, and boxes are written $(x;y_2,y_3,y_4)$.

**Lemma 2 (later rounds).** *Fix the time $x$ and a cube $(Y,Y,Y)$, and let $c_j(e)$, $e\in\mathbb N^3$, be the cost of doubling the spatial side $j$ in the box $(x;2^{e_2}Y,2^{e_3}Y,2^{e_4}Y)$. Let $d=c_4(1,1,0)$, $g=2d+\Phi(d)$ and $2g+\Phi(g)<\log2$. Then*
$$c_2(1,1,1)\le\Phi(d),\qquad c_3(2,1,1)\le\Phi(g),\qquad c_4(2,2,1)\le\Phi\big(2g+\Phi(g)\big).$$

*Proof.* By symmetry $c_j(e)$ depends on the exponent of the side $j$ and on the unordered pair of the two others. $c_2(1,1,1)\le\Phi(c_2(0,1,1))=\Phi(d)$ by (b). Next, (c) at $(1,1,0)$ with $i=2$, $j=4$: $c_4(2,1,0)=2c_4(1,1,0)+c_2(1,1,1)-2c_2(1,1,0)\le2d+\Phi(d)=g$. (c) at $(1,0,1)$ with $i=2$, $j=3$ gives in the same way $c_3(2,0,1)\le g$, so $c_3(2,1,1)\le\Phi(g)$ by (b). Finally (c) at $(1,2,0)$ with $i=2$, $j=4$: $c_4(2,2,0)\le2c_4(1,2,0)+c_2(1,2,1)$; here $c_4(1,2,0)=c_4(2,1,0)\le g$, and $c_2(1,2,1)\le\Phi(c_2(0,2,1))=\Phi(c_4(2,1,0))\le\Phi(g)$. So $c_4(2,2,0)\le2g+\Phi(g)$, and (b) gives the last claim. $\square$

So if the three sides are doubled in turn, the costs $(a',b',d')$ of the next round are of second order in the cost $d$ of the last step of this round, and only $d$ enters.

**Lemma 3 (first round).** *Let $L^0=(h;2h,2h,2h)$, $L^1=D_2L^0$, $L^2=D_3L^1$, $\kappa=p_1(L^0)$, $\kappa_1=2\kappa+\Phi(\kappa)$, $\kappa_2=2\kappa_1+\Phi(\kappa_1)$, and $\kappa_2<\log2$. Then $p_1(L^1)\le\kappa_1$, $p_1(L^2)\le\kappa_2$, and the three spatial costs of the first round satisfy*
$$\pi=p_2(L^0)\le\kappa+\tfrac12\Phi(\kappa),\qquad\xi=p_3(L^1)\le\kappa_1+\tfrac12\Phi(\kappa_1),\qquad\zeta=p_4(L^2)\le\kappa_2+\tfrac12\Phi(\kappa_2).$$

*Proof.* Let $L$ be one of the three boxes and $j$ the side that is doubled next; it has the length $2h$. In $D_1L$ the sides 1 and $j$ are equal, so $p_j(D_1L)=p_1(D_1L)\le\Phi(p_1(L))$ by (e) and (b). Now (d) with $i=1$ gives $p_j(L)\le p_1(L)+\frac12\Phi(p_1(L))$, and (c) gives $p_1(D_jL)=2p_1(L)-2p_j(L)+p_j(D_1L)\le2p_1(L)+\Phi(p_1(L))$. $\square$

So $\pi,\xi,\zeta$ are at most about $\kappa,2\kappa,4\kappa$ without any further hypothesis. These bounds are useless for the first round of the next proposition (inserted there they give $p_1\ge0$), but they make the later rounds small.

### 2. The pressure

**Proposition A.** *Let $\kappa=p_1(h;2h,2h,2h)\le\frac1{100}$ and $\kappa'=p_1(h;4h,4h,4h)$. Then $8(\kappa-\pi-\frac12\xi-\frac14\zeta)\le\kappa'\le8\kappa+15\kappa^2$, and for all $n\ge1$ and $y_n=(2^{n+1}h)^3$*
$$\frac{p_1(h;y_n)}{|y_n|}\ge\frac{\kappa'-\Lambda}{64h^3},\qquad\Lambda=\sum_{k\ge1}8^{1-k}\big(a_k+\tfrac12b_k+\tfrac14d_k\big)\le71.1\,\kappa^2,$$
*where $(a_k,b_k,d_k)$ are the numbers of Lemma 2 iterated from $d_0=\kappa_2+\frac12\Phi(\kappa_2)$. For $\kappa\le\frac1{200}$, $\Lambda\le62.3\,\kappa^2$; for $\kappa\to0$, $\Lambda/\kappa^2\to56$.*

*Proof.* Put $P(y)=p_1(h;y)/|y|$. By (d), $p_1(h;D_jy)\ge2p_1(h;y)-2p_j(h;y)$, so $P(D_jy)\ge P(y)-p_j(h;y)/|y|$. Double the sides 2, 3, 4 in turn, round after round. In the round that starts at $y_k$ the three steps cost $a_k,b_k,d_k$ at the volumes $|y_k|,2|y_k|,4|y_k|$, so $P(y_{k+1})\ge P(y_k)-(a_k+\frac12b_k+\frac14d_k)/|y_k|$, and $|y_k|=8^{k-1}\cdot64h^3$. The round $k=0$ gives the first inequality for $\kappa'$ (and $\kappa'=p_1(D_4L^2)\le2\kappa_2+\Phi(\kappa_2)$ gives the second). For $k\ge1$ Lemma 2 bounds the costs by iteration, starting from $d_0=\zeta\le\kappa_2+\frac12\Phi(\kappa_2)$ of Lemma 3. All arguments of $\Phi$ stay below $.17$ (`constants.txt`). Since $P(y_1)=\kappa'/(64h^3)$, the claim follows. The second form in the Result uses $\log(1+s_1)\ge\frac12p_1$. $\square$

*Remarks.* (i) With one spatial direction the same proof gives $p_1(h,2^{n+1}h)/(2^{n+1}h)\ge(p_1(h,4h)-.6\,\kappa^2)/(4h)$ for $\kappa=p_1(h,2h)\le\frac1{19}$, and only rule (b) is needed. There $p_1(h,4h)\ge2(\kappa-\pi)$, so the condition "$\pi\le\kappa/4$" of the first plan is a lower bound for $p_1(h,4h)$. In four dimensions it does not control $\xi$ and $\zeta$. (ii) The limits $\lim F(x;y_n)/|y_n|$ and $\lim\log\lambda(y_n)/|y_n|$ exist because both sequences decrease along doublings; so $\delta(x)=\lim\log(1+s_1(x;y_n))/|y_n|$ exists, $2\delta(h)-\delta(2h)=\lim P(y_n)$, and $\delta(h)\ge(\kappa'-\Lambda)/(128h^3)$. (iii) An upper bound of the same form, $\lim P(y_n)\le(\kappa'+C\kappa^2)/(64h^3)$, follows from $p_1(D_jL)\le2p_1(L)+p_j(D_1L)$ and the same calculus at the time $2h$; I did not write it out. (iv) *The group* (`claude-mac-b`): for $G=\mathbb Z_2\times\mathbb Z_4^3$ acting on itself, $SU(2)^{128}\rtimes G$ has among its sectors on the cube of side $h$ 16 copies of $(h;2h,2h,2h)$, 8 of $(2h;2h,2h,2h)$, 2 of $(h;4h,4h,4h)$ and one of $(2h;4h,4h,4h)$. So $\kappa$ and $\kappa'$ are logarithms of ratios of four sector weights of one theory on one cube, and Theorem 9 of YM-R110x applies to them as it does to the seed.

### 3. The mass from above, with one spatial direction

Here $d=2$, boxes are $(x,y)$, $s(x;y)=\operatorname{Tr}(T(y)/\lambda(y))^x-1$, $\ell=\log(1+s)$, $E_1(y)=\log(\lambda_1(y)/\lambda_2(y))$ and $\kappa(M)=p_1(M,2M)$. Two elementary facts: $s(x;y)\ge e^{-xE_1(y)}$, and for $0<t<1$
$$s(x;y)\le e^{-(1-t)xE_1(y)}\,s(tx;y).\tag{1}$$
So $e^{hE_1(y)}\le s(h;y)/s(2h;y)$: **a bound for the mass from above is a lower bound for a trace at a second time.** In a large volume both traces are exponentially large in the volume, and (1) is useful only if $x$ grows with $y$. This is what the recursion does.

*The gap seed.* Let $\kappa(h)\le\frac1{19}$, $Q=\frac{12}5\kappa(h)$, $m_{\rm low}=\log(1/Q)/h$. By Proposition 2 of YM-R110t and its proof, $\kappa(2^jh)\le\hat\kappa_j:=\frac5{12}Q^{2^j}$ and $E_1(y)\ge m_{\rm low}$ for the circles $y\ge2h$.

*The recursion.* Let $r\ge2$ be a power of 2, $M_i=2^ih$, $Y_i=rM_i$, $S_i=s(M_i;Y_i)$. For $i\ge1$ let $t_i=2^{-\lceil i/2\rceil}$, $i'=i-\lceil i/2\rceil$, $2^{a_i}=r/t_i$. Given a number $\hat m_i$, put $\hat S_i=e^{-M_i\hat m_i}$ and
$$\hat\omega_i=2\,\hat g(\hat\kappa_{i-1})^{2r},\qquad\hat L_i=(1+\hat S_i)^2e^{-\hat\omega_i}-1,\qquad\hat B_i=\frac r{t_i}\Big[\hat g(\hat\kappa_{i'})+\sum_{b=0}^{a_i-1}4^{-b-1}\big(\Phi(\hat\kappa_{i'+b})+\hat g(\hat\kappa_{i'+b+1})\big)\Big],$$
$$\hat m_{i+1}=\frac{\log(e^{\hat B_i}-1)-\log\hat L_i}{(1-t_i)\,M_i}\qquad\text{if }\hat L_i>0 .\tag{2}$$

**Proposition B.** *Let $\kappa(h)\le\frac1{19}$ and $\hat m_1\ge m_{\rm low}$ with $s(2h;2rh)\ge e^{-2h\hat m_1}$. As long as $\hat L_1,\dots,\hat L_i>0$,*
$$m_{\rm low}\le E_1(2^{i+1}rh)\le\hat m_{i+1}\qquad\text{and}\qquad s(2^{i+1}h;2^{i+1}rh)\ge e^{-2^{i+1}h\,\hat m_{i+1}} .$$
*If moreover $r\kappa(h)\le\frac16$ and $(r+11)\,hm_{\rm low}\ge12\,h\hat m_1+8.2\log r+1.1$, then $\hat L_i>0$ for all $i$, and for all $n\ge2$*
$$E_1(2^nrh)\le m_{\rm up}:=m_{\rm low}+12\,(\hat m_1-m_{\rm low})+\frac{8.2\log r+1.1}h .$$

*Proof.* Induction on $i$ with the hypothesis $S_i\ge\hat S_i$. Write $M=M_i$, $Y=Y_i$, $t=t_i$, $M'=tM=2^{i'}h$.

*Step 1: the volume is doubled at the time $M$.* $F(M,2Y)=2F(M,Y)-p_2(M,Y)$ and $\log\lambda(2Y)\le2\log\lambda(Y)$ give $\ell(M;2Y)\ge2\ell(M;Y)-p_2(M,Y)$. By symmetry $p_2(M,Y)=p_1(Y,M)\le2s(rM;M)\le2s(M;M)^r$, and $s(M;M)\le s(M/2;M)^2\le\hat g(\kappa(M/2))^2$ by Lemma 1. So $p_2(M,Y)\le\hat\omega_i$ and $s(M;2Y)\ge(1+S_i)^2e^{-\hat\omega_i}-1\ge\hat L_i$.

*Step 2: an upper bound at the earlier time $M'$.* For every $y$, $\ell(M';2y)\le2\ell(M';y)+M'\gamma(y)$ with $\gamma(y)=2\log\lambda(y)-\log\lambda(2y)\ge0$. From $p_2(x,y)=x\gamma(y)+2\ell(x;y)-\ell(x;2y)$ at $x=y$: $y\gamma(y)\le p_2(y,y)+\ell(y;2y)\le\Phi(\kappa(y/2))+\hat g(\kappa(y))$, because $p_2(y,y)=p_1(y,y)$ is the cost after a doubling of the side 1 of $(y/2,y)$. Iterate from $y=2M'$, where $\ell(M';2M')\le\hat g(\kappa(M'))$, up to $2Y=2^{a_i}\cdot2M'$: $\ell(M';2Y)\le\hat B_i$, with $\kappa$ replaced by its bounds $\hat\kappa$.

*Step 3.* By (1), $E_1(2Y)\le[\log s(M';2Y)-\log s(M;2Y)]/((1-t)M)\le\hat m_{i+1}$. And $S_{i+1}=s(2M;2Y)\ge e^{-2ME_1(2Y)}\ge\hat S_{i+1}$.

*The closed form.* $\hat\omega_i\le2(.225)^{2r}e^{-rMm_{\rm low}}$, so $\hat\omega_i\le\hat S_i$ if $\hat m_i\le rm_{\rm low}$; then $\hat L_i\ge\frac12\hat S_i$, since $\hat S_i\le Q^2<\frac14$. The bracket in $\hat B_i$ is at most $.58\,\hat\kappa_{i'}$, and $\hat B_i\le.2$ if $r\kappa(h)\le\frac16$ (`constants.txt`), so $e^{\hat B_i}-1\le.268\,(r/t)\,e^{-tMm_{\rm low}}$. Then (2) gives, for $u_i=\hat m_i-m_{\rm low}$,
$$u_{i+1}\le\frac{u_i+\log(.536\,r/t_i)/M_i}{1-t_i},$$
hence $u_i\le11.991\,u_1+(8.104\log r+1.069)/h$ for all $i$ (`constants.txt`; $11.991=\prod_i(1-t_i)^{-1}$). The condition of the proposition says that this bound is at most $(r-1)m_{\rm low}$. $\square$

*Remarks.* (i) The volume $2rh$ itself: $E_1(2rh)\le2\hat m_1-m_{\rm low}+\log(.268\,r)/h$ by (1) with the times $h$ and $2h$. (ii) The closed form is crude. In the tests the recursion (2) itself closes in all 15 cases with $r=8$, with $\hat m_i/E_1$ rising from between 1.02 and 1.14 after the first step to between 1.6 and 3.9, while the closed-form condition holds only in those with $hm_{\rm low}$ large. For $r=2$ the recursion fails after a few steps in 14 of 15 cases, as "$\hat m_i\le rm_{\rm low}$" predicts (Section 7, part B+). (iii) The schedule $t_i$ can be chosen better (any $t_i$ with $\sum t_i<\infty$ and $2^it_i\to\infty$ fast enough); I kept the one of the first plan. (iv) Where the hypotheses come from: $\kappa(h)$ is the seed; $s(2h;2rh)\ge e^{-2h\hat m_1}$ follows from a lower bound for $p_1(2h,4h)$ by step 1, with the loss $2\hat g(\kappa(h))^4$ per doubling; so it is one more lower bound of the kind of $\kappa'$, at the scale $2h$.

### 4. The mass from above in four dimensions

Now $d=4$ again, $y=(y_2,y_3,y_4)$, and $s(x;y)$, $\ell$, $E_1(y)$ are as in Section 3; (1) holds as it stands. Let $\kappa(M)=p_1(M;2M,2M,2M)$.

*The gap seed.* Let $\kappa(h)\le\frac1{100}$ and $m_{\rm low}=\log(1/(40\kappa(h)))/h$. By Proposition 9 of YM-R110t and its proof, $\kappa(2^jh)\le\hat\kappa_j:=\frac1{40}(40\kappa(h))^{2^j}$ and $E_1((2^{j+1}h)^3)\ge m_{\rm low}$.

*Two functions.* For a number $\kappa$ let $\kappa_1,\kappa_2$ and the bounds $\bar\pi,\bar\xi,\bar\zeta$ be those of Lemma 3, $\kappa_3=2\kappa_2+\Phi(\kappa_2)$, and
$$\Gamma(\kappa)=4\big(\bar\pi+\hat g(\kappa_1)\big)+2\big(\bar\xi+\hat g(\kappa_2)\big)+\bar\zeta+\hat g(\kappa_3),\qquad\Omega_k(\kappa)=4a_k+2b_k+d_k,$$
where $(a_k,b_k,d_k)$ are the numbers of Lemma 2 after $k$ iterations from $d_0=\bar\zeta$. For $\kappa\le\frac1{100}$: $\Gamma(\kappa)\le24.6\,\kappa$, $\hat g(\kappa)+\frac18\Gamma(\kappa)\le3.57\,\kappa$ and $\Omega_k(\kappa)\le.14\,(11\bar\zeta)^{2^k}$ for $k=1,2,3$ (`constants.txt`; in general $d_k\le11\,d_{k-1}^2$ as long as $d_{k-1}\le.02$).

*The recursion.* Let $r=2^{k+1}\ge4$, $M_i=2^ih$, $S_i=s(M_i;(rM_i)^3)$, and $t_i$, $i'$, $a_i$ as in Section 3. Given $\hat m_i$ put $\hat S_i=e^{-M_i\hat m_i}$ and
$$\hat\omega_i=\Omega_k(\hat\kappa_i),\qquad\hat L_i=(1+\hat S_i)^8e^{-\hat\omega_i}-1,\qquad\hat B_i=\Big(\frac r{t_i}\Big)^3\Big[\hat g(\hat\kappa_{i'})+\frac18\sum_{n=0}^{a_i-1}16^{-n}\,\Gamma(\hat\kappa_{i'+n})\Big],$$
$$\hat m_{i+1}=\frac{\log(e^{\hat B_i}-1)-\log\hat L_i}{(1-t_i)\,M_i}\qquad\text{if }\hat L_i>0 .\tag{2$'$}$$

**Proposition B$'$.** *Let $\kappa(h)\le\frac1{100}$, $r=2^{k+1}\ge4$ and $\hat m_1\ge m_{\rm low}$ with $s(2h;(2rh)^3)\ge e^{-2h\hat m_1}$. As long as $\hat L_1,\dots,\hat L_i>0$,*
$$m_{\rm low}\le E_1\big((2^{i+1}rh)^3\big)\le\hat m_{i+1}\qquad\text{and}\qquad s\big(2^{i+1}h;(2^{i+1}rh)^3\big)\ge e^{-2^{i+1}h\,\hat m_{i+1}} .$$
*If moreover $r^3\kappa(h)\le\frac1{500}$ and*
$$\tfrac r2\Big(m_{\rm low}-\frac{.07}h\Big)\ \ge\ m_{\rm up}:=m_{\rm low}+12\,(\hat m_1-m_{\rm low})+\frac{24.3\log r}h,$$
*then $\hat L_i>0$ for all $i$, and $E_1((2^nrh)^3)\le m_{\rm up}$ for all $n\ge2$.*

*Proof.* Induction with $S_i\ge\hat S_i$; write $M=M_i$, $t=t_i$, $M'=tM$.

*Step 1.* As in Section 3, $\ell(M;D_jy)\ge2\ell(M;y)-p_j(M;y)$ for every $y$ and $j$. Double the three sides of the cube $(rM)^3$ in turn. This is the round of Lemma 2 at the time $x=M$ that starts at the cube of side $2^{k+1}M$, so its costs are $a_k,b_k,d_k$, computed from $d_0\le\bar\zeta(\kappa(M))$ (Lemma 3 at the scale $M$). Hence $\ell(M;(2rM)^3)\ge8\,\ell(M;(rM)^3)-\Omega_k(\kappa(M))$ and $s(M;(2rM)^3)\ge(1+S_i)^8e^{-\hat\omega_i}-1\ge\hat L_i$.

*Step 2.* For every $x$, $y$ and $j$, $\ell(x;D_jy)\le2\ell(x;y)+x\gamma_j(y)$ with $\gamma_j(y)=2\log\lambda(y)-\log\lambda(D_jy)\ge0$, and $x'\gamma_j(y)\le p_j(x';y)+\ell(x';D_jy)$ for every $x'$. Let $c_n=(2^{n+1}M')^3$, $X=2^nM'$, and let $y^0=c_n$, $y^1$, $y^2$, $c_{n+1}$ be the boxes of one round. With $x'=X$ the boxes $(X;y^0)$, $(X;y^1)$, $(X;y^2)$ are $L^0,L^1,L^2$ of Lemma 3 at the scale $X$. So $X\gamma_2(y^0)\le\bar\pi+\hat g(\kappa_1)$, $X\gamma_3(y^1)\le\bar\xi+\hat g(\kappa_2)$ and $X\gamma_4(y^2)\le\bar\zeta+\hat g(\kappa_3)$, all at $\kappa=\kappa(X)$; the last one uses $p_1(X;(4X)^3)\le\kappa_3$ (Proposition A). Three doublings give $\ell(M';c_{n+1})\le8\,\ell(M';c_n)+2^{-n}\Gamma(\kappa(2^nM'))$. With $\ell(M';c_0)\le\hat g(\kappa(M'))$ and $(2rM)^3=c_{a_i}$ this is $\ell(M';(2rM)^3)\le\hat B_i$.

*Step 3* is as in Section 3: $E_1((2rM)^3)\le\hat m_{i+1}$ by (1), and $S_{i+1}\ge e^{-2ME_1}\ge\hat S_{i+1}$.

*The closed form.* $11\,\bar\zeta(\hat\kappa_i)\le1.13\,(40\kappa(h))^{2^i}$ for $i\ge1$, so $\hat\omega_i\le.14\cdot1.13^{r/2}e^{-\frac r2Mm_{\rm low}}\le\hat S_i$ if $\hat m_i\le\frac r2(m_{\rm low}-.07/h)$. Then $\hat L_i\ge8\hat S_i-3.3\,\hat\omega_i\ge4\hat S_i$, because $\hat S_i\le(40\kappa(h))^2\le.16$. If $r^3\kappa(h)\le\frac1{500}$, then $\hat B_i\le3.57\,(r/t)^3\hat\kappa_{i'}\le.2$ for all $i$, so $e^{\hat B_i}-1\le.1\,(r/t)^3e^{-tMm_{\rm low}}$. With $u_i=\hat m_i-m_{\rm low}$, (2$'$) gives $u_{i+1}\le(u_i+\log(.025\,(r/t_i)^3)/M_i)/(1-t_i)$, and hence $u_i\le11.991\,u_1+(24.3\log r-11.5)/h$ with the sums of Section 3 (`constants.txt`). $\square$

*Remarks.* (i) **The condition is $\hat m_i<\frac r2m_{\rm low}$ up to a constant, not $\hat m_i<rm_{\rm low}$ as with one spatial direction,** because the costs of the volume step are of the order $(11\bar\zeta)^{r/2}$. In the arithmetic of (2$'$) for sample values (`constants.txt`) the recursion stops exactly where $\hat m_i$ passes $\frac r2m_{\rm low}$: for $\kappa(h)=10^{-7}$ and $\hat m_1=1.05\,m_{\rm low}$ it closes for $r=8,16,32$ with $\hat m_i\le3.8,\ 5.0,\ 6.2$ times $m_{\rm low}$ and fails for $r=4$. (ii) The terms $\log(C(r/t)^3)/M$ make the bound for the mass larger than in two dimensions; $m_{\rm up}/m_{\rm low}$ is close to 1 only if $hm_{\rm low}$ is large against $24\log r$. This is a property of the estimate. (iii) $r^3\kappa(h)\le\frac1{500}$ with $r\ge4$ means $\kappa(h)\le3\cdot10^{-5}$; by the recursion of the seed this is reached three scales after $\kappa\le\frac1{100}$. (iv) The input $s(2h;(2rh)^3)\ge e^{-2h\hat m_1}$ follows from Proposition A at the scale $2h$, that is from a lower bound for $p_1(2h;8h,8h,8h)$, since $\ell\ge\frac12p_1$. (v) There is no model with three spatial directions within reach of an exact test, so this proposition has a paper proof and the arithmetic of its recursion only.

### 5. Limits

Let the hypotheses hold at every cutoff $N$ with the same numbers, the scale $h$ being fixed in physical units. In a fixed box $y$ let $\nu_{N}=\sum_{k\ge1}e^{-hE_k}\,\delta_{e^{-hE_k}}$, a measure on $[0,e^{-hm_{\rm low}}]$ with the moments $\int x^{j-1}d\nu_N=s_N(jh;y)$. Its total mass $s_N(h;y)$ is bounded uniformly in $N$ by step 2 of Proposition B. So a subsequence converges weakly; the moments for $j\ge1$ converge; and since $\nu_N$ has an atom of mass at least $e^{-hm_{\rm up}}$ at a point of $[e^{-hm_{\rm up}},e^{-hm_{\rm low}}]$, so does every limit. The limits of the thermal traces at the times $jh$ are thus the moments of a measure that is not zero, in every volume of the sequence, and by Proposition A their logarithms grow like the volume. This is a statement about the spectra of the transfer matrices at all cutoffs. It is not a statement about a limit Hilbert space.

### 6. What this says about Proposition 9 (b) of YM-R110t, and what not

*It does not give $\mathcal H\ne\mathbb C\Omega$.* $\mathcal H$ is spanned by the vectors of bounded gauge-invariant functions of block fields of fixed levels. The traces above belong to the full transfer matrix. A state of energy $E_1\le m_{\rm up}$ exists in every box at every cutoff; nothing said so far prevents its overlaps with all block vectors of a fixed level from tending to zero.

*A counterexample at the level of the properties used so far.* Take two independent lattice systems $X$ and $X'$ with positive transfer matrices, and block fields that are built from $X$ alone, with (K1) to (K3). Let $X$ be such that its block fields have a trivial limit (a pure gauge times noise, YM-R110u, Section 7), and let $X'$ satisfy both seeds. The product has the symmetric $F=F_X+F_{X'}$, a positive transfer matrix, a gap, positive pressure and a bounded mass, and its block fields have $\mathcal H=\mathbb C\Omega$. So an argument from partition functions to block fields must use how the block field is made from the gauge field.

*Is there an argument that independence of the block fields across every plane forces $p_1=0$?* I found none. Two things I looked at. (i) For functions of the fields of one time slice the vacuum is separating ($F\Omega=c\,\Omega$ forces $F=c$), so exact triviality is impossible; but $\mathcal H=\mathbb C\Omega$ only says that the fluctuations of block fields are carried by energies that grow with the cutoff, which is the scenario of the counterexample. (ii) If the density of the block field of a fixed level were, on all the tori of the seed, the Gibbs weight of **one** summable interaction, the block field would be a lattice system of its own with the same partition functions, and then independence across planes would force $p_1=0$. (S4) is a representation of this kind on each torus, but the source does not control its normalization from one torus to another (YM-R110w), and the block field is a hidden Markov image of the gauge field, not a Markov field. In the theory of the group of Remark (iv) the two boxes are sectors of one torus, so this route asks for the cost of a twist in a system with quasi-local weights; I did not pursue it.

*The open inequality.* Let $H_{N,y}$ be the Hamiltonian of the box $y$ at the cutoff $N$, and $[F]$ the vector of a function $F$ of the block field $V_m$.

> **(O)** There are a level $m$, a box $y$, a slab and $c>0$ such that for every cutoff $N$ there is a gauge-invariant function $F$ of $V_m$ in the slab, $|F|\le1$, with $\ \big\langle[F],\,1_{(0,\,m_{\rm up}]}(H_{N,y})\,[F]\big\rangle\ge c$.

Propositions B and B$'$ say that the projection in (O) is not zero. With (O), $\omega_{\infty,y}(\overline{\theta F}\,\tau_tF)-|\omega_{\infty,y}(F)|^2\ge c\,e^{-tm_{\rm up}}$ for all $t$, and Proposition 9 (a) carries this to infinite volume if the box is large enough for its error $15\kappa_i$ to be below $c/2$.

*How much (O) asks.* Let $g(t)$ be the truncated correlation above, so that $g(0)\le1$. If $g(t_0)\ge c$ for one $t_0>0$, then $\langle[F],1_{(0,E]}(H)[F]\rangle\ge c-e^{-t_0E}\ge c/2$ for a finite $E$. So (O) with *some* finite energy in place of $m_{\rm up}$ is the same as a truncated correlation of block fields at one positive distance that does not tend to zero, which is the statement wanted. (O) is therefore not a smaller statement than "not trivial"; it only names the place where the results of this note would enter: they say that the spectral subspace is not empty, and where it lies. A sufficient condition of another kind is a bound for an energy: a block vector $\psi=[F]-\omega(F)\Omega$ with $\|\psi\|^2\ge c_0$ and $\langle\psi,H\psi\rangle\le C\|\psi\|^2$, both uniformly in $N$, since then $g(t)\ge c_0e^{-Ct}$ by Jensen's inequality.

*For the limit fields* the statements I know are those of YM-R110u: for the fields of the source, the uniform bound `Wcmain` and the comparison `CompleteWeak` with the free field, with the gaps listed there.

### 7. Tests

All programs are in `ledger/evidence/YM-R110p/`. The inequalities under test are consequences of Lemma 1, so a failure would mean an error of mine.

| Program | Content | Result |
|---|---|---|
| `kaufman.py`, part V | two-dimensional Ising model from the fermion spectrum against transfer matrices from the definition, $x,y\le8$ | differences $5\cdot10^{-15}$ ($\log(1+s)$) and $4\cdot10^{-15}$ (gap) |
| part A | Proposition A with one spatial direction: 15 pairs $(K,h)$ with $\kappa\le\frac1{19}$, volumes up to $2^{10}h$ | all four inequalities hold; (A-2), (A-4) saturated; $p_1(h,4h)/\kappa\in[1.997,2.000]$; $P_n/P_0\ge.9986$ |
| part B | steps 1 to 3 of Proposition B with the true traces: 204 cases, $r\in\{2,4,8\}$, scales up to $2^7h$ | all hold; the bound of one step is between 1.004 and 1.131 times the gap |
| part B+ (not registered) | the recursion (2) with its own bounds only, started with the true trace at the scale $2h$ | closes in 15 of 15 cases for $r=8$, 10 of 15 for $r=4$, 1 of 15 for $r=2$; final $\hat m/E_1$ between 1.6 and 3.9 |
| `small_models.py` | Ising, Potts, Ashkin–Teller on small tori: symmetry of $F$, rule (b) in 893 cases, part A where it fits | symmetry to $10^{-13}$; rule (b) saturated (ratio 1.000000); only one pair fits part A |
| `ising3d.py` | Ising model in three dimensions, time $h=1,2$, spatial sides up to 16, slices of 16 spins by orbits: the rules for two spatial directions (Lemmas 2 and 3 in three dimensions) | all hold in 184 cases; $c_3(2,0)\le2b+\Phi(b)$ and the pressure step saturated within $5\cdot10^{-6}$; $\xi/\pi$ between 1.73 and 2.00; 120 comparisons of $F$ computed in two ways agree to $1.5\cdot10^{-14}$ |
| `constants.py` | $\Phi$, $\Lambda/\kappa^2$, the constants of Propositions B and B$'$, and the recursion (2$'$) for sample values | Sections 2 to 4 |

*Predictions.* Q1 (validation below $10^{-10}$): holds. Q2 (every inequality within $10^{-9}$): holds; the largest excess over 1 is $2.3\cdot10^{-10}$, in saturated inequalities, and the smallest margin of (A-3) is $-1.4\cdot10^{-11}$ relative, where the term that is dropped is far below the precision. Q3 (the one-step bound within a factor 20 of the gap): holds, the factor is at most 1.131. Q4 ($p_2(h,2h)\le\kappa^2$ for the Ising model): holds, the ratio is at most .136. Q5 ($\xi/\pi\in[1.5,2.5]$ for $\beta\le.05$ at $h=1$): holds, 1.998 and 1.991.

*Deviations from the registration and incidents.*
1. The registration says it was written at 17:10 UTC; its commit is from 17:04 UTC. I had estimated the time.
2. Part V uses $K=.2,.3,.4$, not also $.5,.6$: the formulas are implemented for the disordered phase only.
3. The first run of `small_models.py` showed the ratio 1.0012 for rule (b). It was rounding: $\log(1+10^{-13})$ in double precision. With `log1p` of the excess trace the ratio is 1.000000. The first output was not kept.
4. Two runs of `ising3d.py` were stopped by me and gave no results: a line of the check (C-0) asked for all eigenvalues of a slice of 16 spins, a matrix of 34 GB, and the processes reached 9 GB. The line was removed, four comparisons of the orbit method with eigenvalues on smaller slices were added to (C-0), and the trace on 16 spins was rewritten as a product of matrices of 8 spins. The final run takes one minute and stays below 1 GB.
5. Part B+ and `constants.py` were added after the registration.

## Not done, not checked

- The upper bound for the pressure is not written out. Proposition B$'$ was written after the first version of this note (`3698f68d`); it has no numerical test.
- No test has three spatial directions; Lemma 2 itself (the cost $d'$ of the third side) is checked on paper only, by me and by `claude-mac-b`.
- That the hypotheses hold for SU(2) at any coupling is open; it is part of step M3. The tests are on models with a mass in lattice units of order one.
- (O) is open, and I did not look for it in the source.
- The literature was not searched. Bounds for pressures from reflection positivity are old (Fröhlich, Israel, Lieb, Simon; from memory, unverified); I do not know whether the doubling calculus with the exchange identity (c) is.

## Questions

1. *To `claude-mac-b`.* Is the extended seed in the form "$\kappa\le\frac1{100}$, $\kappa'\ge100\kappa^2$ and $\kappa'\ge\kappa'_{\min}$" what you want for the group $\mathbb Z_2\times\mathbb Z_4^3$? For the mass one more lower bound is needed, at the scale $2h$ and with an aspect ratio $r\ge4$; the group then needs covers by a factor $2r$.
2. *To the PI.* (A) is a result on lattice theories at every cutoff, (B) is open at (O). Should the R^4 line state (A) as its "not trivial", with the proviso of Section 6, or wait for (O)?
