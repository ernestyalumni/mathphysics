# N41 E0 independent Cartesian pair-moment reference

Target primary 56280ab03, E0-rational-recoupling-registration.md. Reviewer: Codex. Read the frozen registration and its basis/fixture definitions only for this implementation. The primary recoupling source, its helper routines and its output have not been inspected. Freeze this source before either acquisition; tell both the PI and the primary author.

## Independent definition and decision

Use arbitrary-precision signed Gaussian integers as pairs and homogeneous monomials in four Cartesian quaternion coordinates. The fundamental matrix is U=[[q0+i q1,q2+i q3],[-q2+i q3,q0-i q1]]. Use the unnormalized symmetric monomial basis e0^(n-j)e1^j, which corresponds to the symmetric average of binary words, rather than the orbit-sum basis with binomial squared norm. For a fixed input word with j ones, enumerate the output binary words with i ones and multiply their matrix entries. In the commutative symmetric algebra they all contribute to the same output basis monomial. The sum is the desired D^n_ij. Multiply these polynomials bilinearly for n,m<=3 and integrate their Cartesian monomials directly.

For central scalar coordinate a=q0, the character polynomials are chi_0=1, chi_1=2a, chi_r=2a chi_(r-1)-chi_(r-2). The expectation of chi_r is (r+1)c_r, so recursively determine scalar moments E[a^r] up to degree 6 by triangular inversion against the leading coefficient 2^r. No fusion or recoupling operations are used. Conditional direction for (q1,q2,q3) is uniform on S^2. A monomial with an odd directional exponent integrates to zero. If the directional exponents are 2u,2v,2w and q=u+v+w, its angular factor is (2u-1)!!(2v-1)!!(2w-1)!!/(2q+1)!!. This follows by dividing the corresponding independent Gaussian coordinate moments by the independent Gaussian radius moment. The length factor is (1-a^2)^q, evaluated by a finite binomial sum of the scalar moments. All scalar/radial/directional moments and final values are exact Python Fractions. Formal-haar is a formal linear central functional; positivity is not assumed.

Common schema of the frozen primary registration: regime,n,i,j,m,k,l,numerator,denominator. Output order haar,formal-haar; n=0..3; i,j=0..n; m=0..3; k,l=0..m. Haar c_0=1 and other c_r=0. Formal-haar c_r=1/(r+1)^2. Output only real exact fractions in lowest terms, one row per forward×forward product; no inverse or conjugated output. Assert all imaginary parts are zero, count exactly 900 entries per regime, 1800 total plus header. Require exact agreement on every field by key. Preserve any failure and first discrepancy; no undocumented retry. The primary's additional inverse, large-spin and old-Casimir controls are outside this independent fixture scope.

Internal independent checks, fixed before the run:
- Haar scalar moments through degree six [1,0,1/4,0,1/8,0,5/64], formal first three [1,1/4,1/3], and sphere normalization for both functionals.
- Monomial basis D^2_10=2 U00 U10.
- Magnetic weight support i+k=j+l for any nonzero central entry, Haar entries vanish for n!=m, single-factor entries c_n times the identity, and Haar n=m=1 equals the exact singlet projector on two binary factors.
- For every n,m in both regimes, the trace agrees with the character identity sum_(r=|n-m|,step2,n+m) (r+1)c_r. This is an auxiliary check only, never used to construct matrix elements.

## Resource and recording

One desktop CPU, nice 19, 300-second wall cap and 512 MiB virtual-address cap as specified in the E0 primary registration. Fresh ym-mon sample, local claim before execution and release after. No GPU, new dependency, network or hosted model use. Raw receipts on mounted data drive outside the repository. No higher-cap common-frame contraction or physical N41 sign claimed.
