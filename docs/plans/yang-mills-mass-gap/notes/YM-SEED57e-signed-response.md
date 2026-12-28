# YM-SEED57e. The signed exterior response through the first common residual

## Result

Use the ordinary periodic SU(2) law, the \(4s,8s,8s,8s\) geometry, lifted frame, probe H, color basis \(i,j,n\) and exterior \(\mathcal H_d\) of SEED57b–c. In this note restrict to
\[
 M=\lfloor\beta^{1/12}\rfloor,\quad L=M^2,\quad L\le d\le s,\quad
              1\le R\le \sqrt M=L^{1/4}
\]
with sufficiently large \(\beta\). Write \(\mathcal C_d X=E[X\mid\mathcal H_d]-EX\),
\(c_R=(\Pi h,h)\), \(\delta=\beta^{-1/2}\), and
\[
 \tau=\delta^2 R^5/L,\qquad \sigma=\tau/R,\qquad
 T_R=(\Pi B\mathsf S)^*(\Pi B\mathsf S),\qquad
                  \mathcal U_n=\sum_{l=i,j} u_l^{\mathsf T}T_R u_l .
\]
B is the infinite signed matrix of SEED57. The map in parentheses has domain the six orientations. The vectors \(u_l\) contain the actual residuals \(F_l(p)-Z_{v_p,l}\) at the six faces based at the origin with radius \(r=\lfloor2^{-20}L\rfloor\), exactly as in SEED57b (3). In particular their definition is independent of the height of the trigonometric test. Then uniformly for \(0\le t\le1\),
\[
 \boxed{\displaystyle
 \left\|\mathcal C_d\cos(tH)+
       \frac{\delta^2 t^2}{2} e^{-t^2c_R/2}\mathcal C_d\mathcal U_n
                                                   \right\|_2
                 \le C\sigma .}                                   \tag{1}
\]
Here \(\|\delta^2\mathcal U_n\|_2\le C\tau\). At this order the coefficient has a definite sign. The centered square can itself have small prediction. Equation (1) makes no lower claim on that prediction.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED51, SEED54c–57d and their inputs. An author-side reader checked the degree-three sine reduction and the second damping factor. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED51-prediction SEED54c-cosine SEED55-centered SEED55b-sources SEED56b-conditioned SEED57-signed SEED57b-pairs SEED57c-grid SEED57d-normal
do
    git show 31dfaa4d5:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. One power saved on local derivative sources

Use the notation of SEED57b and SEED55b (2) with
\[
 K=\lfloor2^{-16}L\rfloor,\quad
 a=(R/d)^8+R^8/s^6\le C b^2,\quad b=\delta R^4\le L^{-2},
 \qquad \delta\asymp L^{-3},\quad R^4\le L.                        \tag{2}
\]
Let Y be a real bounded centered exterior test of second norm at most one. Put \(C_t=\cos(tH),\ S_t=\sin(tH)\). In probability bounds use any fixed finite moment needed in Hölder. The near parallel variation uses \(v'=\chi_{T'}v\) of SEED54c with \(v=d_1^*A_4^{-1}h\). Its color is n.

First,
\[
                             \|v\|_\infty\le C/R.                   \tag{3}
\]
All its differences in the numerator are spatial. Move that difference onto the time-zero \(h_{12}\), of first difference bounded by \(C/R^2\). The inverse kernel sums to at most \(CR\) on the patch as in SEED57 §2. Thus (3) holds also for \(v'\). In the polynomial for \(\partial_{v',n}Q\) from SEED55b (4), each inserted variation has this improved bound, including every term of its path sum. Consequently the absolute coefficient mass of that degree-two polynomial is at most \(C\delta^2 R^4\). Its second-norm remainder and tail can still use the old \(C(\delta^3 R^6+\delta^2R^8/K^3)\le C'\sigma\). The same coefficient and remainder bounds hold for \(\Omega\) by SEED55b (4). Against \(YC_t\), both sources therefore cost \(C\sigma\) by SEED56b (4) and (2).

For p within \(2K\) let \(V_l(p)=F_l(p)-Z_l(p)\) as in SEED57b. For any basis color l we have
\[
 \begin{split}
 \partial_{v',n}V_l(p)
   &=(n\cdot l)\langle d_1v',\delta_p-d_1v_p\rangle
                                       +O_k(1/(LR)),\\
 \partial_{p,l} H
   &=(n\cdot l)\langle d_1 v_p,h\rangle+O_k(\delta R^3),
                     \qquad |\langle d_1v_p,h\rangle|\le C/R .
 \end{split}                                                       \tag{4}
\]
For the first formula the direct face and frame errors cost \(C_k\delta L/R\) by (3). In the mixed score derivative use the proof of SEED57b (5) with outer cochain \(v'\). On the support of \(v_p\) its path sum is \(O(L/R)\). The corresponding rotation term costs \(C_k\delta L/R\) by SEED57b (6). For the fixed insertion error sum \(C_k\delta L/R\) times the absolute point potential, whose first norm is \(O(L)\). This gives \(C_k\delta L^2/R\le C'_k/(LR)\) as required. The constant term is bounded by SEED55 (3). For the second formula use SEED51 (4), SEED55 §1 and \(\|h\|_1\le CR^2\). The counting sum of the inverse fourth-power bound on \(d_1v_p\) over the spatial plane is bounded uniformly, and \(\|h\|_\infty\le C/R\).

### 2. The cubic sine has a smaller coefficient after integration

Uniformly for any one factor X and any two factors \(X,X'\) from the local \(F_l(p),V_l(p)\),
\[
       |E[Y X S_t]|\le C/(LR),\qquad
                    |E[Y X X' C_t]|\le C/L .                       \tag{5}
\]
For \(X=V_l(p)\), differentiate \(E[Y X S_t]\) in t and use \(H=Z_{v',n}+(H-Z_{v',n})\), as in SEED55 (4). The undifferentiated remainder product costs \(Cb/\sqrt L\) by SEED54c (5), (2) and SEED57b (3). When the score differentiates X, (4) gives \(C/(LR)\) plus \(C|E[Y C_t]|\le C'b^2\) by SEED54c. Differentiating the cosine gives the damping \(tc_R\) moved to the left and an error bounded by \(C\delta^2 R^4/\sqrt L\) by SEED54c (8). The initial sine is zero. All costs fit \(C/(LR)\). For the ordinary face add the score term using the second formula of (4) on the sine and \(\delta R^3\le 1/(LR)\).

Two residuals give the second estimate of (5) directly. If there is an ordinary factor replace it by V plus its score. Integrate the score. The derivative on its partner from SEED57b (5) gives a bounded constant multiplying \(E[Y C_t]\), with \(O_k(\delta L)\) error. On the cosine use (4) and the first estimate of (5). This proves the mixed pair bound first and then the raw pair bound.

Now expand a product of three local faces by replacing the factors successively by their V's. Each removed score is multiplied by two ordinary or residual factors. Integrate it against \(Y S_t\) times those two. On a partner the bounded part multiplies a one-factor sine and the error costs \(C\delta L\). On the sine, the leading coefficient is \(O(1/R)\) times a two-factor cosine by (4), with \(O_k(\delta R^3)\) error. Use (5). The remaining three-residual product costs \(C L^{-3/2}\). Thus
\[
       |E[Y F_{l_1}(p_1) F_{l_2}(p_2) F_{l_3}(p_3) S_t]|
                                                     \le C/(LR).
                                                                    \tag{6}
\]
The degree-three coefficients of \(\mathcal D\) cost \(C\delta^2 R^5\). The same remainder and tail bound as in §1 applies by SEED55b (4),(8). This proves \(|E[Y\mathcal D S_t]|\le C\sigma\).

### 3. Keep exactly one contraction

All terms in A of SEED57c (3) except \(Q^2\) now cost \(O(\sigma)\) in that test. Indeed \(\|W\|_8+\|W'\|_8\le C(b^2+b/L^2)\), \(\|Q\|_4+\|J\|_4\le C b\) by SEED55 (5) and SEED55b. Thus the mixed and distant products cost \(C b^2/L^2\le C\sigma\). Products \(J\mathcal D,J\Omega'\) cost \(C b\delta^2 R^5\le C\sigma\). Replacing \(Q^2\) by \(Q_0^2\) costs \(Cb^2(R/L)^4\le C\sigma\) by SEED57c (4) and \(R^4\le L\).

Apply SEED57b §§3–4 to \(E[Y C_t Q_0^2]\), retaining the two terms with exactly one G contraction. The integration errors cost \(C b^2\delta(R+R^2/\sqrt L)\le C\sigma\) by (2). With two contractions the cost is \(C\delta^2 R^3 b^2\) by the centered cosine. With none the cost is \(C\delta^2(R^5/L^2+R^8/L^5)^2\) by SEED57b (10). Both are \(O(\sigma)\).

Each remaining term has the form
\(\delta^2 E[Y C_t X^{\mathsf T}G X]\) with \(X=B_K V_l\) up to sign, once for each \(l=i,j\). By SEED57b (4),(9) and SEED57 (5),
\[
 \begin{split}
 \|X^{\mathsf T} G X-\|\Pi X\|_{\ell^2}^2\|_2
       &\le C R^8/L^5,\\
 \big\|\|\Pi X-\Pi B\mathsf S u_l\|_{\ell^2}\big\|_4
       &\le C(R^4/L^{3/2}+R^8/L^{11/2}),\\
 \big\|\|\Pi B\mathsf S u_l\|_{\ell^2}\big\|_4
       &\le C R^{5/2}/\sqrt L .
 \end{split}                                                       \tag{7}
\]
The second line includes the infinite tail on the constant input. Multiplying the difference bound by twice the last line plus that difference gives \(O(R^4/L)\), since \(R^{5/2}\le L\). Hence
\[
           E[Y C_t Q_0^2]=\delta^2 E[Y C_t\mathcal U_n]+O(\sigma).
                                                                    \tag{8}
\]
The final line of (7) proves the size assertion following (1).

### 4. Carry the same residual through the damping equation

For \(X,X'\) equal to any origin residuals of the same perpendicular color, put \(B(t)=E[Y X X' C_t]\) in this paragraph. Insert \(H=Z_{v',n}+(H-Z_{v',n})\) in its derivative. By (4) there is no constant part in either residual derivative. The untouched factor has norm \(O_k(L^{-1/2})\). The derivative on the sine has the same parallel error as in §2. Therefore
\[
    |B'(t)+tc_R B(t)|
     \le C\left[b/L+1/(L^{3/2}R)+\delta^2 R^4/L\right]
     \le C'/(LR).
\]
Since \(T_R\) has fixed size and norm \(O(R^5)\), (8) becomes
\[
   E[Y C_t Q_0^2]
       =\delta^2 e^{-t^2c_R/2} E[Y\mathcal U_n]+O(\sigma).         \tag{9}
\]
For clarity the signed source equation at final height t is
\[
 E[Y C_t]=-\int_0^t e^{-(t^2-u^2)c_R/2}
 E\left[Y\left([\mathcal D-u(t-u)J\Omega']S_u+
                      [u\Omega+(t-u)A]C_u\right)\right]du .
\]
This follows by integrating the two equations of SEED54c (9)–(10) to t. Only \(Q^2\) in A contributes above \(O(\sigma)\). By (9) the damping factors multiply to \(e^{-t^2c_R/2}\), and \(\int_0^t(t-u)du=t^2/2\). Duality in the same exterior test proves (1).

### 5. Orientation and the scalar average

For \(l=i,j\), write \(u_l(12)\) for the origin residual in orientation 12. SEED57d (1) and (3) of SEED57b give
\[
 \left\|\mathcal C_d C_t+
   \frac{\delta^2t^2}{2}e^{-t^2c_R/2} A_R\,
             \mathcal C_d\left(\sum_{l=i,j} u_l(12)^2\right)
                \right\|_2\le C\tau R^{-1/4}.                     \tag{10}
\]
Indeed the cross product of the two counting norms is \(O(R^{19/4})\) before the residuals, and their squared probability cost is \(O(1/L)\). Thus for large R the leading possible term reduces to a single orientation. For the spherical average use linearity of the residual in the color. The sum of two perpendicular squares averages to \(2/3\) of the squared three-vector. Likewise \(\mathcal U_n\) in (1) averages to \(2/3\) of the sum of the three color quadratic forms. All these statements concern the full ordinary Wilson field with the same exterior.

## Not done / not checked

**GAP:** The deterministic lower on \(A_R/R^5\) gives no lower on the centered conditional square in (10). Even if that square has smaller prediction, many translates can still contribute coherently. The common interface complement, corner, operator approximations and both trace tails in SEED57c (8) remain. Use the issued \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), cutoff at fixed outer index first and the same outer returns afterward. No first-mask or continuum conclusion follows.

## Resume here

Two heights of the same real test have the same matrix and residuals in (1). Cancel their coefficients before taking norms, then check the variance and the absolute cost of that new scalar span.
