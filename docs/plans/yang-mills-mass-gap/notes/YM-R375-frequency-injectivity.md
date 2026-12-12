# YM-R375 | Injectivity by separating the low gauge frequencies

## Result

Use the four-dimensional periodic quaternion chart of YM-R351,
\[
            U_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\qquad g_0=1,
                                                                    \tag{1}
\]
on periods \(b\le N_i\le2b,\ W=\prod_i N_i\). Write \(d k\) for the array \(k_x-k_{x+i}\). The ordinary imaginary quaternion slice is
\[
                \mathscr V=\{v:\ d^*v=0,\quad\sum_x v_{x,i}=0\}.
\]
Use counting second norms and the maximum of the Euclidean link lengths. For any \(0<r\le1\), decompose \(v=v_L+v_H\) by the Fourier sets
\[
          \rho_\infty(p)=\max_i |1-e^{\mathrm i p_i}|<r,\qquad
          \rho_\infty(p)\ge r,\qquad p_i=2\pi n_i/N_i ,
\]
respectively. We propose that (1) is one-to-one for sufficiently large \(b\) under the conditions
\[
       \max_i N_i |a_i|\le0.55\pi,\qquad v\in\mathscr V,\qquad
           b\|v_L\|_\infty+r^{-1}\|v_H\|_\infty\le\eta               \tag{2}
\]
for a sufficiently small fixed absolute \(\eta>0\). Both the smallness threshold and the estimates are independent of \(r\). In particular (2) applies to the whole product domain in YM-R373 with sufficiently small fixed size constants, since there \(\|v_L\|_\infty<\epsilon_*/b\) and \(\|v_H\|_\infty<d_* r^2\).

## Labels

**conjectured**. Deterministic paper argument. It uses the fundamental quaternion representation, the ordinary co-closed slice and exact exponential identities. The proof is independent of any pressure or probability comparison.

## Evidence

### 1. A bound on a skew field paired with a gradient

Let \(B_e\) be a real skew-symmetric endomorphism of \(\mathbb R^4\) at each positive link, with mean zero in every direction and \(d^*B=0\) componentwise. Split its entries by the same frequencies as above. Suppose
\[
                  b\|B_L\|_\infty+r^{-1}\|B_H\|_\infty\le\alpha ,
\]
where the link norms for matrices are operator norms. For any quaternion array \(k\) on sites, set \(l_e=B_e k_x\) on \(e=(x,i)\) and let \(\Pi_0\) denote projection onto constant arrays in the site index, retaining all direction and component indices. We claim
\[
        \|\Pi_0 l\|_2\le C\alpha\|dk\|_2,\qquad
                |\langle dk,l\rangle|\le C\alpha\|dk\|_2^2 .        \tag{3}
\]

For the first bound the constant part of \(k\) drops out of the average since \(B\) has mean zero. Use \(\|k-\Pi_0 k\|_2\le C b\|dk\|_2\) for \(B_L\). For \(B_H\) only site frequencies with \(\rho_\infty\ge r\) can contribute to the mean by Fourier support. Their second norm is at most \(r^{-1}\|dk\|_2\). These estimates follow by Parseval since the squared symbol of \(d\) is \(\sum_i |1-e^{\mathrm i p_i}|^2\).

For the second bound consider
\[
    \mathcal A_B(p,q)=\tfrac12\sum_{e=(x,i)}
                 \langle p_x-p_{x+i},B_e(q_x+q_{x+i})\rangle .
\]
Here \(p,q\) denote site arrays. Skew symmetry gives \(\mathcal A_B(k,k)=\langle dk,l\rangle\), since the alternative endpoint changes each summand by a skew pairing of the difference with itself. Moreover
\[
  \mathcal A_B(p,q)-\mathcal A_B(q,p)
        =\sum_{e=(x,i)}
          \big(\langle p_x,B_e q_x\rangle
                   -\langle p_{x+i},B_e q_{x+i}\rangle\big)=0
\]
by the co-closed condition. Thus \(\mathcal A_B\) is symmetric and either slot may be centered. These properties hold separately for \(B_L,B_H\) because \(d^*\) commutes with the Fourier cut. For \(B_L\), Cauchy and the centered site estimate give the claim.

For \(B_H\), decompose \(k=k_<+k_\ge\) by \(\rho_\infty< r/3\) and its complement. The two-low pairing vanishes since the frequency of a product of two such entries has \(\rho_\infty<2r/3\). This uses the triangle inequality for each circular chord and also holds for translated entries. Use symmetry to place \(k_\ge\) in the undifferenced slot of every remaining term. Since \(\|k_\ge\|_2\le 3 r^{-1}\|dk\|_2\) and both gradient norms are at most \(\|dk\|_2\), this proves (3).

### 2. The exact relative frame equation

Suppose two triples \((g,v,a)\), \((g',v',a')\) both satisfying (1)–(2) for the same fixed \(r\) give the same links. Put
\[
      k_x=(g'_x)^{-1}g_x,\qquad A_i=e^{a_i},\qquad A_i'=e^{a_i'},
              \qquad R_i q=A_i' q A_i^{-1}.
\]
Each \(R_i\) is real orthogonal on quaternions. The equality of links gives
\[
      k_x e^{v_e} A_i=e^{v'_e} A_i' k_{x+i},\qquad
       E_e:=k_x-R_i k_{x+i}=k_x-e^{-v'_e}k_x e^{v_e}.
                                                                    \tag{4}
\]
Define \(B_e q=v'_e q-q v_e\). Left and right quaternion multiplications commute as operators, and multiplication on either side by an imaginary quaternion is skew-symmetric for the real Euclidean product. Consequently \(B_e\) satisfies the hypotheses of (3) with \(\alpha=2\eta\). Also \(e^{-B_e}q=e^{-v'_e}q e^{v_e}\). Equation (4) implies
\[
            E_e=(I-e^{-B_e})k_x=B_e k_x+R_e^{\rm err},
                  \qquad |R_e^{\rm err}|\le C\eta |E_e|.          \tag{5}
\]
Indeed \(I-e^{-B_e}=(\int_0^1e^{-sB_e}ds)B_e\), and the integral factor is within \(C\eta\) of the identity since \(\|B_e\|\le C\eta\) by (2). Write \(J_e\) for this integral factor. It has uniformly bounded inverse and \(R_e^{\rm err}=(J_e-I)J_e^{-1}E_e\). The error in (5) is proportional to the actual link discrepancy. A bound by the squared sizes of the two fields alone would lose this property.

### 3. The twisted difference and the constant mode

The angular cap gives \(\|R_i-I\|\le|a_i|+|a_i'|\le1.1\pi/N_i\). At any frequency with \(p_i\ne0\), \(|1-e^{\mathrm i p_i}|\ge4/N_i\). Since
\[
          \widehat E_i(p)=(1-e^{\mathrm i p_i})\widehat k(p)
                                  +(I-R_i)e^{\mathrm i p_i}\widehat k(p),
\]
taking real parts in the Hermitian Fourier pairing shows
\[
             \langle dk,E\rangle\ge(1-1.1\pi/4)\|dk\|_2^2 .        \tag{6}
\]
A frequency with \(p_i=0\) contributes zero to that directional pairing. On the nonconstant site frequencies, even if \(p_i=0\) for some axes, Poincaré gives
\[
          \|(I-\Pi_0)E\|_2
              \le \|dk\|_2+C b^{-1}\|k-\Pi_0 k\|_2
              \le C'\|dk\|_2 .
\]
The constant term uses (3) and (5),
\[
                      \|\Pi_0 E\|_2\le C\eta(\|dk\|_2+\|E\|_2).
\]
First take \(\eta\) sufficiently small for inversion and absorption to obtain \(\|E\|_2\le C_E\|dk\|_2\), with \(C_E\) independent of \(r\). Then reduce \(\eta\) so that the upper coefficient \(C\eta(1+C_E)\) in the pairing below is strictly less than \(1-1.1\pi/4\). This step allows the two angular backgrounds to be different without assuming that the relative frame has a large average.

Now (3) and (5) give \(|\langle dk,E\rangle|\le C\eta\|dk\|_2^2\). Comparing with (6) forces \(dk=0\) for \(\eta\) small enough. The frame is constant on the connected torus and equals one by the pin. The bound on \(\|E\|_2\) then gives \(A'_i=A_i\) in every direction. The angle cap fixes their logarithms. Equation (4) gives \(e^{v'_e}=e^{v_e}\), and (2) puts both fields inside the injective exponential ball. All coordinates agree, proving the claim.

## Not done / not checked

GAP: The argument proves uniqueness within the displayed domain. It does not prove existence of a representative of a given field in that domain. For use with YM-R373 the required placement is more specific, namely the two individual norm bounds in that note, together with \(b\,{\rm dist}(a,\mathcal C)<\kappa\) and the stated angle cap. A placement after wrapping signs suffices for an unsigned covering union. An integral weighted by a chosen sign sector needs placement in the correct sector on its support, with a separate bound for the exceptional fields.

GAP: The original Wilson probability must supply that event. Concentration within the local product chart is conditional on already using its coordinates. No statement is made here about the pressure error or a physical mass gap.

## Resume here

Check the skew identity (3) and the error relative to \(E\) in (5). For coverage, seek a frame with small maximum deviations and smaller smoothed low deviations, then control the gauge velocity by moving the smoothing past the endpoint rotations.
