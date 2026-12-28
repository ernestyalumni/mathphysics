# YM-SEED71qo. Signed gain of reattachment blocks at the actual messages

## Result

Use the original one-bit Wilson experiment, \(\mathcal C=(B,D_{\partial,k})\), \(s\ge\beta,\ 2\le k\le s/2\), and the separated local threshold experiment Z of SEED71qm §§2–3. Its initial reading \(H_0\) includes the supplied levels at spacing d. Keep all parameters there, including \(r=\lfloor\beta^{1/4}/16\rfloor\) and \(d\le\beta^\zeta,\ 0<\zeta<1/33\). Use the actual sign S. Keep the independent public tape in Z throughout. For the sent variables at individual sites use the decoded flags and sent bits or indices. No sampled test coordinate depending on undisclosed data is included.

Here is a reattachment order for \(H_0\) **after** Z. First supply the tangent levels at multiples of \(2d\), then restore the tangents at odd multiples of d. Other readings of \(H_0\) may be placed anywhere after the initial \(2d\) levels, with all choices fixed in advance. Use only genuine restoration coordinates of SEED71f §4. Let \(R_i\) be this entire list, with prefix \(h_i=(\mathcal C,R_{<i})\). Z is still the original output built using the complete \(H_0\). No flag, frame or bit is rebuilt at a shorter prefix.

Take any deterministic subset J after the \(2d\) levels, consisting of tangents still unobserved at their step, satisfying both margins of SEED71qm §2. For each \(i\in J\) let \(A_i\) include the sites of Z with centers at periodic maximum distance at most \(6r\) from the tail of \(R_i\). Put \(w=|\bigcup_{i\in J} A_i|\). For sufficiently large coupling,
\[
 \begin{split}
  {\cal B}_J
   &=\sum_{i\in J} E\big(E[S\mid h_i,Z,R_i]-E[S\mid h_i,Z]\big)^2\\
   &\le 2\sum_{i\in J} I(S;R_i\mid h_i,Z)\\
   &\le C\,|J|\,d^9/\sqrt\beta
                   +C_{K_0}w\big(\alpha+\beta^{-K_0}\log(2\beta)\big).
 \end{split}                                                       \tag{1}
\]
Here \(\alpha\) is SEED71qk (2) and \(K_0\) is its fixed flag exponent. The output count w can be much smaller than the number of affected rows. Formula (1) keeps all true intervening prefix readings. In particular it applies inside a forecast window even though the current link may participate in a previously disclosed flag.

For example take \(d=\lfloor\beta^{1/40}\rfloor,\ \eta=1/80\) as in SEED71qk and a square of side \(\lfloor\beta^{1/8}\rfloor\) of the two tangent orientations on one odd multiple of d inside the margins. Its rows need not be consecutive. The \(10r\) packing of transcript sites gives \(w=O(1)\), including when the block lies next to a tested link. Then
\[
                             {\cal B}_J=O(\beta^{-1/40}).            \tag{2}
\]
This is a summed signed bound at growing block size. The estimate leaves the cost of the \(2d\) levels and large collections of blocks open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the two-sided score, conditional chart, moment estimates, local messages and their length. The PI checked the joint entropy charge for overlapping outputs. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qb-dense SEED71qh-early-levels SEED71qh2-retained-normals SEED71qk-threshold-bits SEED71qm-blind-windows
do
    git show ff59f4b86:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The conditional sign law and the near-output price

Let \(\omega\) be the public tape and \(Z_j\) the discrete sent data of output site j. At fixed \((\mathcal C,\omega)\), write \(\pi\) for the actual conditional law of the whole field and write \(p_z\) for the mass of a transcript value z. The signed law of the reattached readings on any cylinder E is
\[
   E[S{\bf1}_{R\in E}\mid\mathcal C,\omega,z]
        =\frac{\int S{\bf1}_{R\in E}\prod_j{\bf1}_{Z_j=z_j}\,d\pi}
               {\int \prod_j{\bf1}_{Z_j=z_j}\,d\pi}
                         \qquad(p_z>0).                            \tag{3}
\]
This uses the full \(H_0\) inside each local output map. Conditioning on a prefix in (3) means using the same likelihood in the disintegration at that prefix. The numerator and denominator are not computed by sampling the remaining raw coordinates separately at the earlier history.

For a tested row let \(F_i\) consist of \(\omega\) and all sent data outside \(A_i\). Write \(A=\bigcup_{i\in J} A_i\). By the chain rule,
\[
 I(S;R_i\mid h_i,Z)
   \le I(S;R_i\mid h_i,F_i)
                   +I(R_i;Z_{A_i}\mid h_i,F_i,S).
\]
The last term is bounded by \(I(R_i;Z_A\mid h_i,\omega,Z_{A^c},S)\), by first adding \(Z_{A\setminus A_i}\) inside this latter information. Sum over J and enlarge that sum of nonnegative terms to the entire reattachment order. Its bound is
\[
                   H(Z_A\mid\omega)
               \le C_{K_0} w(\alpha+\beta^{-K_0}\log(2\beta)).      \tag{4}
\]
Indeed each flag costs at most the binary entropy at \(\beta^{-K_0}\). On a flag the index has conditional expected prefix length \(O(\log(2\beta))\) after averaging the independent proposals as in SEED71qk §5. Conditioning on the tape does not increase that entropy. Off a flag the public selection is independent of the field with probability \(\alpha\), and there is at most one bit when selected. This prices even the flag positions themselves. The sites can have dependent flags. A single codeword for all flags should first be decoded into its site variables.

All maps of \(F_i\) except the independent seeds are supported at anchor distance greater than \(3r\) from row i. This includes their inputs from the final \(H_0\), the canonical root squares and all data used to define their local envelopes. The sign and chart use the original target and earlier pins. The moving box misses Q by the outside normal and misses P by its j margin within the free j interval. At \(x_j\) only \(6r\) from zero the distance to P can be of order r, which still suffices. No output function of the near sites is frozen in the next calculation. Its full contribution is already covered by (4).

### 2. Localization of the plane inverse

Use the notation of SEED71qh §§1–3 at this row e, replacing its spacing by \(a=2d\). The remaining holes U within \(r/8\) are deterministic. In this section D is the plane operator, unrelated to the shell reading. Write \(D_U\) for the principal restriction,
\[
 v=(D_U^{-1})_{ee},\qquad c=D_U^{-1}{\bf e}_e/\sqrt v .
\]
We have \(c^{\mathsf T}D_U c=1,\ \|c\|_2\le Ca,\ 1/14\le v\le Ca^2\). The entries of D are bounded by \(C(1+\operatorname{dist})^{-4}\) on the three-dimensional plane, with bounded orientation multiplicity. We first prove
\[
 \|c\|_1\le C a^4,\qquad
       \sum_{\operatorname{dist}(x,e)\ge R}|c_x|
                   \le C a^4 (a^2/R)^{1/4}\quad (R\ge a^2).       \tag{5}
\]

Put \(C_2(R)=\|{\bf1}_{\operatorname{dist}\ge R}c\|_2\) and \(L_1(R)=\sum_{\operatorname{dist}<R}|c_x|\). Use a real cutoff \(\psi\) vanishing through \(R/2\), equal to one from R on and Lipschitz with constant \(C/R\). Since \(\psi^2 c\) pairs to zero with \(D_U c\), symmetry gives
\[
 \langle\psi c,D_U\psi c\rangle
     =-\tfrac12\sum_{x,y\in U} c_x c_y (D_U)_{xy}(\psi_x-\psi_y)^2.
\]
The absolute kernel on the right has row and column sums \(O(1/R)\) by the squared cutoff difference. If both indices are outside \(R/4\), this gives \(O(C_2(R/4)^2/R)\). If one is inside \(R/4\), the other must be beyond \(R/2\) to contribute. The far part of each such column has second norm \(O(R^{-5/2})\). By the lower stiffness in SEED71qh (3),
\[
 C_2(R)^2\le C a^2
       \left[R^{-1}C_2(R/4)^2+
                   R^{-5/2} L_1(R/4) C_2(R/2)\right].             \tag{6}
\]
All estimates will use \(R\ge1\).

Set \(t=R/a^2\). A bound \(C_2(R)\le C_p a(1+t)^{-p}\) for \(0\le p<3/2\) yields \(L_1(R)\le C_p a^4(1+t)^{3/2-p}\) by dyadic shells and Cauchy. At \(p=3/2\) the last factor becomes \(\log(2+t)\). Starting at \(p=0\), (6) raises p successively to \(1/2,1,3/2\), using the global second norm for \(t\le4\). The next step gives \(C_2(R)\le C a (1+t)^{-2}\sqrt{\log(2+t)}\), hence the exponent \(7/4\). Summing with the shell volume square roots proves (5).

### 3. A tapered inverse column in the actual score

Choose a deterministic scalar cutoff \(\chi\) equal to one through \(r/32\), zero beyond \(r/16\), with Lipschitz constant \(C/r\). Use \(\widetilde c=\chi c\) in the combination of SEED71qh (7). In particular \(\widetilde c_e=\sqrt v\). Here \(a\le 2\beta^{1/33}\), so \(a^2/r\) decays by a fixed power. From (5) we have
\[
 \sum_y|\widetilde c_y|\big[1+
      (a+\operatorname{dist}(e,y))\log(2r)/r\big]\le C a^4 .       \tag{7}
\]
Indeed the first distance moment up to r is at most \(C a^4 r(a^2/r)^{1/4}\) by integrating the tail estimate.

Let \(\lambda\) be the plane coefficients of the combined cochain with these weights. On U the coefficient operator is exactly \(D_U\), since all these stencils are on the translation plateaus. Thus
\[
 \lambda_U-{\bf e}_e/\sqrt v=[D_U,\chi]c .
\]
For y within \(r/64\) of e the absolute column sum of this commutator is at most \(C/r\) because of the plateau. Elsewhere it is at most \(C\log(2r)/r\) by the entry bound with one cutoff difference. The second part meets a mass bounded by (5), which absorbs the logarithm. On other unobserved plane links outside U each active cochain has absolute coefficient sum \(O(1/r)\) by the distance \(r/16\) and the actual cutoff coefficient bound in SEED71qh §3. Consequently
\[
     \sum_{l\ {\rm unsupplied}}
                 |\lambda_l-{\bf1}_{l=e}/\sqrt v|\le C a^4/r .     \tag{8}
\]
The e entry **can** have an error in (8). Treat its excess coefficient by the same supplied detour as any other hole.

Use the j rail detours through preceding multiples of a as in SEED71qh. All such multiples needed here are at positive levels strictly below k by the two margins. Let \(\widetilde A_l\) be the scaled imaginary part of each such framed detour and \(A'_l\) the unmodified version. Define
\[
 B_i=-\sum_{l\ {\rm supplied}}\lambda_l A'_l
       -\sum_{l\ {\rm unsupplied}}
              (\lambda_l-{\bf1}_{l=e}/\sqrt v)\widetilde A_l .
\]
It is measurable at \(h_i\). The ordinary \(L^q\) norm of each detour discrepancy is at most \(C_q\sqrt a\) by the width-one strip bound. If \(Z_*\) is the combined three-component score, (7), (8) and SEED71qh (7) give
\[
            \|A'_e/\sqrt v-B_i-Z_*\|_q\le C_q a^{9/2}/r .         \tag{9}
\]
All moments in this step are ordinary Wilson moments. No assumption about concentration under the flags was used.

The scaled generator still acts on the stereographic coordinate X of e with coefficient \(\sqrt v\) times the chart derivative, since this uses \(\widetilde c_e\), not \(\lambda_e\). The other varied plane links are unobserved. It fixes \(h_i,S,F_i\). The conditional relative score against \(N(\sqrt v B_i,v I_3)\) is therefore given by SEED71qh (11) with this common shift and score and with \(F_i\) included. In the bound of (12) there, the ordinary score moment is now \(O_q(a^4)\) by (5). Its inverse distortion term is \(O_q(\beta^{-1/2}a^{9/2})\), the Haar term \(O(\beta^{-1/2}a)\), and the positive-cap cubic error \(O_q(\beta^{-1}a^{3/2})\). The full-chart pole still uses only an order strictly between two and three and the ordinary exceptional probability \(Ce^{-c\beta/a}\). The retained data of \(F_i\) miss the link, so conditioning on them preserves the one-link peak bound by mixture. Applying Gaussian logarithmic Sobolev and conditional Jensen now yields
\[
               2 I(S;R_i\mid h_i,F_i)\le C a^9/\sqrt\beta .        \tag{10}
\]
Here the indicated conditional information is averaged over the history. Summing and applying (4) proves (1), with the first inequality by binary Pinsker. At the parameters of (2) the first term of (1) costs \(O(\beta^{1/4+9/40-1/2})\) and the second costs \(O(\beta^{-3/40}\log^{9/2}(2\beta))\).

### 4. The sign budget at the cut

Let \(\Pi(G)=E[E(S\mid G)^2]\) as in SEED71qm, and let \({\cal B}_{J^c}\) denote the sum of squared gains on the complementary steps of this **same** reattachment order, including the initial \(2d\) levels. Then
\[
 \begin{split}
  \Pi(H_0,Z)&=\Pi(\mathcal C,Z)+{\cal B}_J+{\cal B}_{J^c},\\
  E m_f^2 &\le U(3k/10)^2+C|J|d^9/\sqrt\beta
      +C_{K_0}w(\alpha+\beta^{-K_0}\log(2\beta))
                        +{\cal B}_{J^c}+{\cal R}_{\rm after}.      \tag{11}
 \end{split}
\]
This uses the SEED71qm comparison with no additional observation Y beyond Z. The last term is still the original gain after the raw tested list at \(H_0\). The shorter-cut first term \(O(s^{-4/3})\) is also available at \(k=\lceil5(1+6\beta)\log s\rceil\).

For example, at the parameters of (2) the summed price vanishes for any deterministic sublist with \(|J|=o(\beta^{11/40})\) and \(w=o(\beta^{3/40}/\log^{9/2}(2\beta))\). Even when every row in a square block contributes, the common output cost is paid only once. These estimates are valid at actual finite cutoffs including \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) with logarithmically running coupling, before all subsequent returns.

## Not done / not checked

**GAP:** The number of blocks and windows at physical width can be exponential in the coupling. The displayed upper bound summed over the entire order can be much larger than one. The earlier supplied levels in \({\cal B}_{J^c}\) and the subsequent true gain remain. Neither a physical full sign bound nor a continuum gap is established.

## Resume here

A comparison without a linear count of reattached rows needs to retain the geometry of the separated outputs and the common sign. In particular, try placing a second family of comparison windows in the spaces between the original ones while keeping private edges on every rail.
