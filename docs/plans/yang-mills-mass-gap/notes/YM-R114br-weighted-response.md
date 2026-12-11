# YM-R114br. Independent review of the corrected sector bounds

## Result

**Review verdict — accept the eight revised dispositions, with the local corrections below.** The previous rejection of the two bounds for arbitrary positive weights stands. The later finite class with \(c_i\ge1\), the same single-box comparisons, symmetry and the vacuum contraction does satisfy both bounds.
The fixed-cost counterexample to a sign-free bound works with integer multiplicities. The transverse inequality with an additional cost and the November recurrence with its terminal \(3/16\) hypothesis both survive.
The sharp oriented numerator found in YM-R114r for ordinary traces also extends to the revised finite weighted class. Its rank-one equality witness is already an ordinary trace. This is an independent consequence of the revised hypotheses.
Three corrected and six original archived controls matched fresh executions byte for byte.

## Labels

The mathematical dispositions and the sharp extension are **conjectured** paper arguments under the program's truth standard. The finite arithmetic checks are **reproduced**. The earlier formal vacuum floor is a **source-claim** in this review. The earlier paper's proof status and physical assumptions carry through to its Wilson application.

## Evidence

The Result at `b0b31e23`, lines 7–10 of `notes/YM-R114-area-law-extensions.md`, requires \(c_i>0\); the same location at `762e5980` requires \(c_i\ge1\). Both source versions were opened. The original review in `notes/YM-R114r-codex-review.md`, §§1–6, rejects the first statement, reconstructs the oriented bound for ordinary traces, and supplies the fixed-cost sign family. The revision in `notes/YM-R114b-corrected-extensions.md`, §§2–8, is the deliverable reviewed here. The replay procedure for both generations is in `ledger/evidence/YM-R120r/replay.md`.

| R114b item | Check and disposition |
|---|---|
| 1. Arbitrary positive weights | Withdrawn correctly. With \(A_0=1+2^{-xy}\), \(A_1=2^{-12}\), \(n=2\), the anchor comparisons hold and \(0<\rho<1\) globally. At \((5,11)\), \(U<13\log2<9.1\), below even the proposed signed bound \(333(55)/(800)-333/50>16\). |
| 2. Real weights at least one | Accepted. Removing zero eigenvalues and writing \(w_i=c_i\lambda_i^s/A(s)\) gives \(sf'-f=\sum w_i\log(w_i/c_i)\le0\). Also \(f-s\log\lambda_{\max}\ge0\) decreases. The comparison lemma, log-convexity, and exchange proof in R114 §§1–3 now apply. The oriented coefficient \(v_0-5\kappa-(29/25)\kappa^2\) is valid. |
| 3. Whole signed quadrant | Accepted with the additional sign; it suffices to know \(U\ge0\) on the missing square. On the two oriented cones item 2 applies. The square has \(xy<4n^2\), so subtracting \(2\alpha\) from \(\alpha xy/(2n^2)\) suffices there. The numerical coefficient and subtraction use \(\alpha(1/19)>333/100\), checked in the archived Taylor control. |
| 4. Exact common cost and absence of sign | Accepted. At fixed \(n\), \(d=2n^2,\ b=1/1024,\ K=33/32\), \(A_1=a^{xy/d}+N(b/N)^{xy/d}\) has integer multiplicities and \(A_0=1\). The equation \((1+a+b)^2=K(1+a^2+b^2/N)\) has a root in \((0,961/65536)\), because its residual increases there, is negative at 0 and positive at the upper endpoint already for \(N=1\). Consequently \(\kappa=\log K,\ h=0,\ r=a+b<1025/65536\) meet both comparisons at every \(N\). Choosing \(N=1024M^2\) gives \(U(n,n)=-\log(\sqrt a+M)\to-\infty\). |
| 5. Transverse widths | Accepted. The gas gives a positive linear transverse cost and refutes the square bound whenever the original cost is below two. \(1+2^{-V}\) gives strict decrease. For the four-face sum at \((2,4,\ell,4)\), \(e^{P(2)}<5,\ e^{P(3)}>K^{32}/4\); hence \(K=5^M\) gives \(P(3)>M P(2)\) without a small cube seed. The additional-cost inequality follows independently from \(F(X_\ell)\le(\ell/L)F(X_L)\) and \(F(D_1X_\ell)\ge(\ell/2L)F(D_1X_{2L})\) in the varied slicing. Its nonintegral predecessor at \(D=13/10\) had eigenvalue-one coefficient \(39/5\). |
| 6. November gate | Accepted. With \(\varphi(E)=2E+29E^2/50\), the third exact iterate at \(1/45\) lies in \((1/9,3/16)\); at \(1/80\) it lies below \(1/9\). This tests the applicability of the terminal contraction in that proof. |
| 7. November recurrence | Accepted under (T), (P), (M), (S), (W), \(\kappa(t)\le\kappa_0\le1/45\) and the specified dyadic widths. Three successive majorants are \(2.013E,4.08E,8.38E\). The first two stay within the \(1/9\) gate, the third within \(3/16\); \((5/8)(8.38)^2=175561/4000<44\). The short axis and the side to be enlarged coincide after doubling the short axis, so symmetry applies with arbitrary other lengths. A frozen side contributes no enlargement. Together these give \(E_{k+1}=44E_k^2\); the two growth factors are those of YM-R112. The conditional Wilson application retains its own hypotheses, including \(z>0\) for the logarithmic coefficient. |
| 8. Model-uniform upper bound | Accepted. At the reference box of the rank-one family, \(U=\delta\to\infty\), \(h=0\), \(z=e^{-\delta}\), and \(\eta=e^\kappa-1=2z/(1+z^2)\). Thus \(0<\kappa<1/19\) for \(\delta\ge4\), and \(2z=\eta(1+z^2)\le\eta(1+\eta^2)\) is the seed floor. This family varies \(\kappa\); the stronger fixed-cost upper-bound obstruction is a different family in R114r §5. The cited multiplicity-five example correctly refutes the old constant-\(U\) inference. |

### The interpolation and the sharp constant

At fixed transverse sides, write \(B=(n,2n)\), \(d=2n^2\), \(F_e=\log A_e\), \(h=p_1(F_0;B)\), and \(U=F_0-F_1\). The exchange estimate gives \(B'=2\kappa+29\kappa^2/50\), and \(r_0=\kappa+29\kappa^2/100\) bounds the other directional cost. For \(L=2^jn\le x\le2L\), the vacuum quantity \(G(x)=2\log A_0(x,2n)-\log A_0(x,4n)\) obeys
\[
G(x)\le (x/L)[G(L)+p_1(F_0;L,4n)/2]
\le (x/n)(r_0+3B'/2).
\]
This follows by dividing the log trace in each slicing by the side length before comparing it, and applies regardless of the sign of either logarithm. Subtracting this cost and the initial \(h\le\kappa\) gives precisely R114b's loss \(5\kappa+29\kappa^2/25\).

A second derivation gives the sharp numerator for this same finite weighted class. For \(s'>s>0\) normalize the eigenvalues by \(A(s)^{1/s}\). Each normalized eigenvalue lies in \([0,1]\), since \(c_i\ge1\), and the \(c_i\)-weighted sum of their \(s\)-powers is one. Their \(s'\)-power sum is therefore at most one. Thus \(H_e=F_e/(xy)\) decreases separately in both lengths, and \(A_e(2s)\le A_e(s)^2\).

Apply the existing `YMR107.area_law_at` floor to the vacuum against the zero free energy at \(k=0,\ q=12h/5,\ v=F_0(B)\); the declaration was opened at `ledger/evidence/YM-R107/TwoDirectionAt.lean:269`. Its hypotheses are the assumed vacuum contraction, nonnegative costs, symmetry, and \(h\le1/19\). It gives \(H_0(2^jB)\ge[F_0(B)-(17/25)h]/d\). A sufficiently large \(2^jB\) dominates any chosen finite plane. On a plane dominating \(B\), use the preceding monotonicity once for each sector to obtain \(U(x,y)/(xy)\ge[U(B)-(17/25)h]/d\).

Set \(p=e^{-\kappa}\), \(\eta=e^\kappa-1\), and \(r=A_1(B)/A_0(B)<1\), the last inequality following from the specified anchor floor. The actual total cost and the charged square-trace inequality give
\[
1\ge e^{-h}\ge D(r)=p(1+r)^2-r^2 .
\]
Consequently \(2r\le\eta(1+r^2)\), and \(0<r\le r_*=\eta/(1+\sqrt{1-\eta^2})\). On this interval \(D>0\) since \(p>1/2\) and \(r<1\). For \(c=17/25\), \(U(B)-ch\ge-\log r+c\log D(r)\). This last function decreases: \(D-crD'=(1-c)D+c[p+(1-p)r^2]>0\). At \(r_*\), \(D=1\). Hence throughout the two oriented cones
\[
U(x,y)\ \ge\ \frac{xy}{2n^2}\operatorname{arcosh}\!\frac{1}{e^\kappa-1}.
\]
The rank-one pair \(A_0=1,\ A_1=r_*^{xy/d}\) realizes any allowed \(\kappa\), satisfies the anchor floor since \(r_*\le\eta\), and gives equality everywhere. This extends the existing R114r proof to R114b's real weights at least one. As an additional test, the independent arithmetic control used the nonintegral charged multiplicity \(3/2\) and checked four oriented rectangles by rational powers.

### Local corrections

1. In §3 omit \(\lambda_i=0\) before logarithmic differentiation. The sign of the diagonal remainder \(\sum_i c_i(c_i-1)\lambda_i^{2s}\) follows termwise from \(c_i\ge1\). Its total sign does not characterize that condition: \(c=(1/2,2),\lambda=(1,2)\) gives \(-1/4+2\cdot4^s>0\) for all positive \(s\).
2. In item 4, retaining the original anchor contribution \(e^{-40}\) gives \(\log N=2M+40\) and \(\gamma n^2=M+40\). The extra raw charged term at area \(4n^2\) is \(e^{-2M-120}\). Dividing by the vacuum \(e^{16}\) gives \(e^{-2M-136}\). Both depend on \(M\). The new exact-common-cost family is unaffected.
3. In §8 the earlier review's short proof of the anchor floor also works in context. It already has \(0<r<1\). Thus \(2r\le\eta(1+r^2)\) first gives \(r\le\eta\), then \(2r\le\eta(1+\eta^2)\). The independent residual certificate in the revision gives the same conclusion.
4. The example \(A\le1\) used to explain the scale-rounding caveat in §6 lies outside \(\Lambda\ge2t\), which implies \(A\ge2\). An admissible choice is \(\Lambda=2t,\theta=1/16,\kappa_0=1/704\), giving \(A=2,\ r=1/4,\ k=0,\ n=t\). Then \(n<2tr\) fails. A positive-cost gas at \(u=1/65536,t=1\) meets this seed ceiling. The correction attaching the bound to the \(A>1/\theta\) branch is valid.

## Not done / not checked

No new kernel verification or independent derivation of the Wilson transfer representation was performed. The weighted sharp extension is a paper result. Acceptance of the eight corrected finite and conditional statements leaves the physical seed open.
