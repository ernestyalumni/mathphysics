# YM-R438. Ordered charged energies and finite-period Wilson suppression

## Result

Assume the finite-step Wilson expansion of K3b and its charged extension in YM-R436b. Let \(c=1-\delta>0\) be the relative drift margin. The ordered log energies in each charged sector above the ordinary vacuum supermajorize its free electric energies times \(c\). This bounds the entire vacuum-normalized charged trace at every positive power. On the even spatial \(L^3\) torus with period \(n\), two normalized fundamental Polyakov lines at distance \(R\) satisfy
\[
 0\le\mathbb E_{\rm per}[\ell(a)\overline{\ell(b)}]
 \le e\,\exp[-R(cn\kappa-\log(5N))],\qquad N=3L^3 ,
\]
if \(cn\kappa\ge\log(5N)\), where \(\kappa\) is the fundamental electric cost. For a winding sector the exponent uses \(L|\sigma|_1\) instead of \(R\). These are strong-electric results with the spatial mesh held fixed.

## Labels

**Conjectured**, conditional on the stated K3 and charged inputs. The exterior-power proof independently checks the related argument of YM-R428c K4b. The distinct application here concerns external charges, winding sectors, and their finite-period Wilson readings. No run or formal replay.

## Evidence

### 1. Comparison of ordered sums

Use the \(\ell^1\)-sum of finite-dimensional Fourier blocks \(X_\alpha\) of one preserved sector. Gauge covariance and center character hold blockwise. If external color indices are present, use the sum of the component trace norms. The free multiplier \(A=\mathcal L\) is a nonnegative scalar \(a_\alpha\) on \(X_\alpha\). Its increasing energies \(a_1,a_2,\ldots\) use multiplicity \(\dim X_\alpha\). In the uncharged quotient the constant block is removed.

The projective tensor power with \(m\) factors is again an \(\ell^1\)-sum over ordered tuple blocks. For one inequality concatenate block decompositions and sum their costs. For the reverse inequality expand each simple tensor into its blocks. The sum of tuple norms is at most the product of the full factor norms. Taking the infimum over decompositions and completing gives equality. With \(A_j\) acting in slot \(j\), the sum \(A^{[m]}=\sum A_j\) multiplies each tuple by its total free cost. These costs are nonnegative, hence \(\sum_j\|A_j z\|_\pi=\|A^{[m]}z\|_\pi\). The drift \(B_\tau\) has \(\|B_\tau A^{-1}\|\le\delta\), so
\[
 \Big\|\sum_j B_{\tau,j}z\Big\|_\pi
    \le\delta\sum_j\|A_jz\|_\pi
    =\delta\|A^{[m]}z\|_\pi .
\]
On alternating tensors a tuple with more than \(\dim X_\alpha\) slots in a given block vanishes. Every surviving tuple therefore costs at least \(\sum_{j=1}^m a_j\).

Choose the lowest \(m\) charged energies of the actual compact transfer with independent eigenvectors, and form their normalized phase curves \(f_j\) as in K3b and R436b. They have graph-domain values, and their differential equation is \(f_j'=-Af_j+B_\tau f_j\). The alternating tensor \(z=f_1\wedge\cdots\wedge f_m\) starts nonzero: division by the positive vacuum is invertible. In the uncharged quotient a vanishing combination modulo constants would identify a combination of nonvacuum eigenvectors with the vacuum. The product rule gives the sum equation for \(z\). The free norm right derivative is \(-\|A^{[m]}z\|_\pi\) by dominated convergence on the scalar tuple costs. Thus \(D^+\|z\|_\pi\le-c\|A^{[m]}z\|_\pi\le-c(\sum_{j=1}^m a_j)\|z\|_\pi\). The phase endpoints differ by \(\prod_{j=1}^m\lambda_j/\lambda_0\). With \(E_j=-\log(\lambda_j/\lambda_0)\) this yields \(\sum_{j=1}^m E_j\ge c\sum_{j=1}^m a_j\). No self-adjointness of the Fourier drift is required. The same argument with exponential eigen-solutions applies to the autonomous K1 Hamiltonian.

For each \(x\ge0\), \(\sum_j(x-E_j)_+=\sup_m(mx-\sum_{j=1}^mE_j)\le\sum_j(x-ca_j)_+\). Integrate against \(n^2e^{-nx}dx\) to obtain
\[
   \operatorname{Tr}_{\rm sector}(T/\lambda_0)^n
        \le \operatorname{Tr}_{\rm sector} e^{-cn\mathcal L}
        \qquad(n>0).
 \tag{1}
\]
Here \(\int_E^\infty(x-E)n^2e^{-nx}\,dx=e^{-nE}\), and the uncharged version omits the vacuum on each side. Prefix order is weaker than ordered termwise bounds. For example \((2,2)\) supermajorizes \((1,3)\) but its second energy is lower.

### 2. Finite-period charged traces

For external fundamental sources at distance \(R\), an odd-label path joins the two sources, so every free cost in their sector is at least \(\kappa R\) by YM-R436b. In the winding sector \(\sigma\ne0\), use instead \(\kappa L|\sigma|_1\). Set \(q_0=1/(5N)\) and \(v_0=\kappa^{-1}\log(5N)\). Since \(L_i\ge i\kappa\) for each twice-spin label,
\[
 \operatorname{Tr}_{\rm full\ link\ space} e^{-v_0\mathcal L}
  \le \left(\sum_{i\ge0}(i+1)^2 q_0^i\right)^N
  =\left(\frac{1+q_0}{(1-q_0)^3}\right)^N
  \le e .
\]
The last inequality uses \(\log(1+q)-3\log(1-q)\le 5q\) at \(0\le q\le1/5\), from \(\log(1+q)\le q\) and \(-\log(1-q)\le q/(1-q)\). For external sources the corresponding ambient space has an extra color dimension four. For either sector, factor its free trace into the weights at \(v_0\) and at \(cn-v_0\). Use the free minimum on the latter factor and assume \(cn\ge v_0\). Equation (1) yields
\[
\begin{aligned}
 \operatorname{Tr}_{a,b}(T/\lambda_0)^n
      &\le 4e\, e^{-(cn\kappa-\log(5N))R},\\
 \operatorname{Tr}_{\sigma}(T/\lambda_0)^n
      &\le e\, e^{-(cn\kappa-\log(5N))L|\sigma|_1}.
\end{aligned}
\tag{2}
\]
One may replace the ambient trace bound \(e\) with an independently certified free sector count or a smaller entropy estimate. The finite factor four in the first line is the source color dimension.

### 3. Wilson normalization and scope

Let \(Z_n=\operatorname{Tr}_{\rm physical}T^n\) and \(Z_n^{a,b}=\operatorname{Tr}_{a,b}T^n\). The normalized line is \(\ell(a)=\frac12\chi_1(g_{a,0}\cdots g_{a,n-1})\). Averaging a temporal gauge rotation on the external color factors inserts the fundamental and conjugate fundamental representation at the two sites. The transfer commutes with site gauges, so one may insert this projection on every cut. On closing the period the trace on each color space gives its unscaled character of the ordered temporal holonomy. The uncharged transfer trace has scalar color factors. Thus \(\mathbb E_{\rm per}[\ell(a)\overline{\ell(b)}]=Z_n^{a,b}/(4Z_n)\ge0\). This is the external charge transfer convention reviewed in YM-R123, Section II of Borgs–Seiler. All ordinary weight scalars cancel between numerator and denominator. Since \(Z_n\ge\lambda_0^n\), (2) proves the claimed Polyakov bound. Likewise \(Z_{n,\sigma}/Z_n\) is at most the second bound in (2).

The condition \(cn\kappa\ge\log(5N)\) comes from this simple entropy budget. It is compatible with the fixed-aspect geometry and \(t=O(\log n)\) inside the stated anisotropic window. This argument does not imply a bound uniform in spatial volume at a fixed finite temporal period. Also, the existence of charge suppression does not by itself bound neutral excitations at the weak-coupling spatial continuum.

## Not done / not checked

GAP: Independent source audits of K3a, K3b, and the charged extension remain prerequisites. The external color trace matching, majorization, and finite entropy comparison should be reviewed as distinct steps. An entropy penalty independent of the spatial volume, and any estimate on the isotropic weak-coupling family, are open.

## Resume here

Red-team the source color trace for \(n=2\) with both site gauges and exact spin multiplicity factors, and compare the winding estimate with the K4a free counting envelope. Use a charged-sector free character count to test whether the volume-logarithm loss is an artifact of the ambient trace comparison.
