# YM-R451. Certify the excitation weight after removing one positive direction

## Result

For a positive transfer \(K\) with finite Hilbert–Schmidt norm, a single trial wave function \(v\) leads to a positive Schur residual whose Hilbert–Schmidt norm bounds the full vacuum-normalized excited trace at the squared period. The denominator can use a filtered vacuum Rayleigh quotient. This is an alternative route to the input of YM-R21 and YM-R411. It explicitly prices missed neutral excitations even when the full trace is nearly captured by a vacuum-only approximation.

Status: author operator derivation. A finite electric–magnetic gauge calibration and cross-family review are pending.

## Operator and contractions

Take \(v\) unit, and \(b=\langle v,Kv\rangle>0,\ c=\langle v,K^2v\rangle,\ d=\langle v,K^3v\rangle\). Put
\[
 E=K-\frac{|Kv\rangle\langle Kv|}{b},\qquad
 \eta=\frac cb,\qquad \rho=\frac dc .
\]
Cauchy–Schwarz for the positive form of \(K\) gives \(E\ge0\). The same formula is the positive Schur complement after eliminating the line of \(v\). It annihilates \(v\), and, after removing a positive rank-one summand, \(\lambda_{j+1}(K)\le\lambda_j(E)\) by min–max. The normalized vector \(Kv/\sqrt c\) has Rayleigh quotient \(\rho\) for \(K\), and \(\lambda_0(K)\ge\rho\ge\eta\ge b\). The last two inequalities follow by log-convexity of the vector moments. Thus
\[
 \sum_{j\ge1} \left(\frac{\lambda_j(K)}{\lambda_0(K)}\right)^2
      \le \frac{\operatorname{Tr}E^2}{\rho^2},\qquad
 \operatorname{Tr}E^2=\operatorname{Tr}K^2-2d/b+(c/b)^2 .       \tag{1}
\]
A direct upper bound on \(\operatorname{Tr}K^2\) permits the still tighter replacement \( (\operatorname{Tr}K^2-\rho^2)/\rho^2\). Its numerator is less than the Schur expression by precisely \((\rho-\eta)^2\). When the full trace is already accurately enclosed, use that tighter version. The advantage of the Schur form is that its residual can instead be estimated without first enclosing the full trace at the same accuracy:
\[
 E=QKQ-\frac{|QKv\rangle\langle QKv|}{b},\qquad Q=1-|v\rangle\langle v|,
 \qquad
 \operatorname{Tr}E^2\le \operatorname{Tr}(QKQ)^2-\frac{(c-b^2)^2}{b^2}.
                                                                    \tag{2}
\]
For (2), write \(QKQ=E+X\) with \(X\) the positive rank-one term. Expanding the square and using \(\operatorname{Tr}(EX)\ge0\) proves the subtraction. The bound is invariant under a common rescaling of \(K\). If \(K=T^{n/2}\) for the ordinary positive transfer at an even period n, the left side of (1) is exactly the excited weight at period n. An upper endpoint at most \(1/90\) gives the R21 sufficient seed test on the required geometry.

## Positive kernel interpretation

If \(K(x,y)\) is a real symmetric nonnegative kernel on a reference probability space and \(v(x)>0\), write \(a=Kv\). Define joint density \(J(x,y)=v(x)K(x,y)v(y)/b\) and marginal density \(\mu(x)=v(x)a(x)/b\). Then
\[
 \operatorname{Tr}E^2=
 \int \frac{a(x)}{v(x)}\frac{a(y)}{v(y)}
       \left|\frac{J(x,y)}{\mu(x)\mu(y)}-1\right|^2
       d\mu(x)d\mu(y).                                            \tag{3}
\]
Restrict the ratio to the common density support. The identity follows directly from the pointwise Schur residual and positivity. It is useful when a tensor contraction can bound this weighted residual of an explicitly chosen product boundary law. If \(v\) is the true positive vacuum, the two factors equal \(\lambda_0(K)\) and (3) becomes the exact normalized excited trace. For approximate \(v\), a uniform upper bound on \(a/v\) gives the analogous upper estimate from the usual chi-square divergence. The estimate still requires a quantitative full-boundary result. Purely local agreement or accuracy of one measured correlator does not establish it.

Equations (1)–(2) use standard Schur complements and min–max. The comparison to the exact-trace Rayleigh bound shows where there is and is not a stronger mathematical claim. The new research target is the certified cost of the complementary tensor, not a general claim of better conditioning from formal subtraction.
