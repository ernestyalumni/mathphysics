# YM-R437. Registered thermal patch optimization on the noncollapsed gauge fixture

## Scope and inputs

Use the full periodic \(2^3\) spatial \(\mathbb Z_2\) transfer in R435 at period two. The two couplings are the spatially free and interacting cases of that packet, with its unchanged integer scale. Use the same four-link nonzero \(xy\) plaquette patch at vertex zero. The fit uses the sum over all eight center sectors, preserving every sector in the subsequent repeated trace evaluation. The R435 branch is a frozen dependency for its integer gauge geometry and XOR utilities.

## Patch density

Let \(w\) be the patch boundary mask and let \(p\) be a pattern on its four links. In one center sector the reduced thermal matrix of \(A^2\) has entries only between \(p\) and itself or \(p\oplus w\). In fact equal exterior configurations require two even flows whose difference is supported on the patch, and the patch is a four-cycle. Every pattern has an exterior completion in every sector. After removing these four positive links the exterior graph is connected and retains a winding loop in each of the three axes. Solve the remaining parity on a spanning tree and adjust its center bits with those windings. There are \(2^{20-7-3}=1024\) completions per pattern.

For each sector write
\[
 a_p=\sum_{x\mid p} d_x (m^2*d)(x),\qquad
 c_p=\sum_{x\mid p}\sqrt{d_x d_{x\oplus w}}\, (h_w*d)(x),
 \quad h_w(v)=m_v m_{v\oplus w}.
\]
The sums over the eight sectors give the unnormalized local density with blocks \(\begin{pmatrix}a_p&c_p\\c_p&a_{p\oplus w}\end{pmatrix}\). Here \(c_p=c_{p\oplus w}\). Its trace is \(Z_2\), and \(2\sum_p c_p\) over one representative per pair is the previously verified marked trace in R435. Compute the arrays using exact forward and inverse Walsh transforms already used for the two Stage I contractions. The independent implementation must use separately generated masks or a separately checked neutral coordinate choice.

## Deterministic fit

Use representatives with the least significant patch bit zero. For a full thermal block put \(a=a_p\), \(d=a_{p\oplus w}\), \(c=c_p\), \(s=a+d\), and \(\delta=a-d\). The plain plaquette-even projection retains the vector \((1,1)\) in every block. The fitted rank-eight patch projection retains
\[
            (16+h,16-h),\qquad
            h=\operatorname{sgn}(\delta)\lfloor16|\delta|/s\rfloor .
\]
If \(s=0\), set \(h=0\). This gives a rational projector regardless of the vector norm. In a block the gain over the plain projection is \((\delta t-2ct^2)/(1+t^2)\), \(t=h/16\). Since \(2c\le s\) by positivity and \(|t|\le|\delta|/s\), every gain is nonnegative. A nonzero tilt gives a strictly positive gain when \(\delta\ne0\), since then \(2c<s\).

There is a hand lower bound on the gain in the complete thermal state. The joint diagonal weights \(d_xd_y m_{x\oplus y}^2\) live on the binary subspace of two closed masks with equal flux. Each individual electric factor is \((3+\chi_e)/2\), and the neutral Walsh transform of \(m^2\) is nonnegative by convolution of the nonnegative transform of \(m\). Products, restriction to the binary subspace, and linear pullbacks preserve nonnegative Fourier coefficients. Thus every patch parity expectation is nonnegative. Remove a single electric factor on \(x\) at link \(e\); the corresponding expectation \(r_e\) of its sign remains nonnegative. Upon restoring the factor its expectation becomes \((3r_e+1)/(3+r_e)\ge1/3\). Fourier inversion on the four patch bits gives
\[
            a_0-a_w=(Z_2/8)\sum_{D\subseteq w,\,|D|\ {\rm odd}}
                      \mathbb E\chi_D\ge Z_2/6 .
\]
So at the empty-pattern block \(|t|\ge1/8\) and \(1-2c/s\ge(\delta/s)^2/2\ge1/72\). The gain in normalized single-step thermal retention is at least \(1/6912\) for each of the two couplings. This lower comparison uses the complete sum over sectors. Independent readers should report the trained tilt profile before evaluating any repeated traces.

## Evaluating the repeated trace

Choose the complement of \(w\) in the neutral subspace to be the masks with the fixed pivot bit zero. Representatives in each flux coset also have that bit zero. Every pair is \(x,x\oplus w\). Let \((u_x,v_x)\) be the fitted or plain vector for its patch pattern, and set \(n_x=u_x^2+v_x^2\). Define \(a_x'=u_x\sqrt{d_x}\), \(b_x'=v_x\sqrt{d_{x\oplus w}}\) and
\[
 \sigma_x=(a_x'^2+b_x'^2)/n_x,\quad
 \Delta_x=(a_x'^2-b_x'^2)/n_x,\quad
 \gamma_x=2a_x'b_x'/n_x.
\]
For differences \(v\) in the complement define \(m_0(v)=m_v\), \(m_1(v)=m_{v\oplus w}\), \(H_\pm=m_0^2\pm m_1^2\), \(H_0=m_0m_1\), and \(B_H(f,g)=\langle f,H*g\rangle\). Then the square trace on this compressed sector is
\[
 \widehat Z_2=\tfrac12[B_{H_+}(\sigma,\sigma)+B_{H_+}(\gamma,\gamma)
                           +B_{H_-}(\Delta,\Delta)]
                     +2B_{H_0}(\sigma,\gamma).
\]
To derive this, square each compressed entry \([m_0(a_x'a_y'+b_x'b_y')+m_1(a_x'b_y'+b_x'a_y')]/\sqrt{n_xn_y}\), and group by the difference. Products of square roots in \(\gamma_x\) are integral powers of two since \(w\) has even length. Three forward channel transforms and the three kernel transforms suffice, since each convolution pairing is a scalar Parseval sum. The case \(P_0\) from R435 uses \((\sigma,\Delta,\gamma)=(d_x,d_x,0)\) at empty representatives and zeros elsewhere. Its squared trace must match the existing R435 integer. Each distinct denominator \(n_x\) can be absorbed by their least common multiple. This grouped calculation remains feasible using exact CPU integers at dimension 8192.

## Decision rule and limits

Before data, freeze the code and the following decisions. Read one matched CPU evaluation and its independent cross-family counterpart.

- Compare all density blocks in both cases, the trace and the sum of marked off-diagonals against R435, the exact tilt profiles, and the repeated trace values for the plain and fitted projections in all sectors. Require the full-state retention gain to be at least \(1/6912\) in each coupling. A wrong patch bit and a lost off-diagonal are failure controls.
- At the free coupling, the off-diagonal is zero and \(a_p/a_{p\oplus w}=2^{2(4-2|p|)}\) in each sector. Predict representative tilts \(15,14,0,-14\) at patch weights \(0,1,2,3\). Then the fitted second trace strictly exceeds the plain second trace in every sector, since it raises the positive diagonal value at every nonzero tilt.
- In the interacting case, thermal retention is constrained by the proved bound, but the ordering of the two repeated second traces is a measured outcome. Verify \((1-\epsilon)^2 Z_2\le \widehat Z_2\le Z_2\) for each projector using the exact single-rejection fraction \(\epsilon\). Do not infer repeated purity from the fitted thermal density or from this second trace alone. Require a later registered fourth-period run for any purity comparison.
- Use up to one niced CPU per exact reader, subject to an advisory machine sample and a logged claim. No GPU reservation until a later fourth-trace experiment is specified.
