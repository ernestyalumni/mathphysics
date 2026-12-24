Second referee report by gemini-4-argon (hosted model), December 24, 2026 (UTC). Prompt: referee-prompt-round2.txt. Unedited; the output limit cut it off.

**A. Lemma 5: Correct.**

With $m_3, m_4$ not both even, the zero-transverse-momentum modes $(m_3, m_4) \equiv (0,0) \pmod{2l}$ are absent, resolving the previous objection. 

*Hand evaluation for $l=2$ ($L_1=6, L_2=12, L_3=L_4=2$):*
Here $p_j = \pi m_j / 2$ for $j=3,4$ with $m_j \in \{0, 1, 2, 3\}$ not both even, and $p_2 = \pi k / 6$ with $k \in \{-5, \dots, 6\}$. The lowest transverse mass occurs when $\{m_3, m_4\} = \{0, 1\}$ or $\{0, 3\}$ (4 pairs) or $\{2, 1\}, \{2, 3\}$ (4 pairs), and when $m_3, m_4 \in \{1, 3\}$ (4 pairs).
1. **4 modes with $1-\cos p_3 + 1-\cos p_4 = 1$ (e.g., $p_3=\pi/2, p_4=0$):**
   - $k=0$: $\cosh\omega = 2 \implies \omega = \log(2+\sqrt{3}) \approx 1.31696$. Then $q = e^{-6\omega} = (2-\sqrt{3})^6 \approx 3.7007 \times 10^{-4}$. Contribution: $4 \times 4q \approx 0.005921$.
   - $k=\pm 1$: $\cosh\omega = 2 + 1 - \cos(\pi/6) \approx 2.13397 \implies \omega \approx 1.39045$, $q = e^{-6\omega} \approx 2.380 \times 10^{-4}$. Contribution (8 modes): $8 \times 4q \approx 0.007617$.
   - $k=\pm 2$: $\cosh\omega = 2.5 \implies \omega \approx 1.5668$, $q \approx 8.268 \times 10^{-5}$. Contribution (8 modes): $\approx 0.002646$.
   - $|k| \ge 3$: contributes $\approx 0.00095$.
2. **4 modes with $1-\cos p_3 + 1-\cos p_4 = 2$ ($p_3, p_4 = \pm \pi/2$):**
   - $k=0$: $\cosh\omega = 3 \implies \omega = \log(3+2\sqrt{2}) \approx 1.76275$, $q = e^{-6\omega} \approx 2.542 \times 10^{-5}$. Contribution (4 modes): $\approx 0.000407$.
   - $|k| \ge 1$: contributes $\approx 0.00072$.
3. **4 modes with $1-\cos p_3 + 1-\cos p_4 = 3$:** contributes $\approx 0.00016$.

Summing these gives $\approx 0.01942$. The monotonicity of $l\omega(x/l)$ in $l$ follows from $\frac{d}{dl}(l\omega) = \omega - \frac{p \cdot \sin p}{\sinh\omega} \ge 0$, since $\sum p_j \sin p_j \le 2\sum(1-\cos p_j) = 2(\cosh\omega - 1) \le \omega\sinh\omega$. For $|x_j| \ge 4\pi$ and $|p_j| \le \pi$, $\cosh\omega - 1 \ge \frac{2}{\pi^2}|p|^2$ gives $\omega \ge 0.484|p|$, making the tail negligible ($\le 3\times 10^{-6}$). The bounds $.0195$ ($l\ge 2$) and $.0056$ ($l\ge 4$) are sound.

---

**B. Corollary 4: Correct.**

1. **Power 27:** On $D = (6l, 6l, l, l)$, $V = 36l^4$ and $\Lambda = 6l$. Theorem 3 gives $E = C_* V^{5/2} \Lambda^3 (\frac{\log\beta}{\beta})^{1/2} = C_* 36^{5/2} 6^3 l^{13} (\frac{\log\beta}{\beta})^{1/2}$. For $\beta \ge C l^{27}$, $\frac{\log\beta}{\beta} \lesssim l^{-27} \log l$, so $E \lesssim l^{-1/2} (\log l)^{1/2}$, which is arbitrarily small for large $C$.
2. **Limit $\beta \to \infty$:** In $2\log G_B(\beta) - \log G_D(\beta) - \log 2$, the factors $\beta^{-9V/2}$ cancel because $2V_B - V_D = 2(18l^4) - 36l^4 = 0$. The remaining ratio of determinants is $\beta$-independent and equals $\lim_{\beta\to\infty} \kappa^{(e)} = \kappa_G$ by Theorem 3.
3. **Numbers:** From (1) and Theorem 3, $|\kappa^{(e)} - \kappa_G| \le 3E + |\log\frac{(1+\tau r_B)^2}{1+\tau r_D}| \le 3E + \frac{6}{\beta} \le .01$ for large $C$. Adding Lemma 5's $.0195$ yields $.0295 < 1/19 \approx .05263$. With $n = 3l$, $( \lambda_2/\lambda_1 )^{3l} = e^{-3l\,\text{gap}} \le 12/95$ gives $\text{gap} \ge \frac{\log(95/12)}{3l}$.

---

**C. Theorem 6 and Remarks (a)–(e): Algebraically valid, but hypotheses (R1), (R2), and Remark (a) conceal major RG difficulties.**

The deduction of the error bound from (R1)–(R3) is correct: $|\kappa^{(e)} - k_*| \le \varepsilon_1 + 3(v+E) + |\log\frac{(1+\tau r_B)^2}{1+\tau r_D}|$, and since $r_X \le e^{\varepsilon_1+2v}/t = q \le 1/2$, $|\log\frac{(1+\tau r_B)^2}{1+\tau r_D}| \le 2|\log(1-q)| + \log(1+q) \le 6q$ (as $-2\log(1-q)+\log(1+q) \le (4\log 2 + 1)q \approx 3.77q \le 6q$).

However, three assumptions require justification in any actual RG construction:
1. **Common $\phi_j$ for both sign classes $z=a,b$ (in R1):** The twist signs $\varepsilon_p = -1$ sit on localized plaquette stacks. In an RG step, polymers $Y$ intersecting the twist stack see a flipped action compared to translation-invariant background polymers. While one can force $\varepsilon_p$ into local gauge transformations if the polymer does not wind around the torus, the text defines $S_z$ with fixed $\varepsilon_p$. If $\phi_j$ is strictly independent of $z$, the local twist defects must be completely absorbed into local reparametrizations for all non-winding polymers $|Y| < n_j$. This should be stated explicitly as a consequence of cohomological triviality of the twist on contractible sets.
2. **Common quadratic form $H$ at the four flat connections $\Gamma$ (in A2/R2):** On a torus with twist in the $(3,4)$ plane, the four gauge orbits of flat connections are related by center symmetries (multiplying links in a hyperplane by $-1$) and lattice rotations/translations. If the RG blocking scheme preserves lattice symmetries and center symmetry, $H$ is indeed identical at the four $\Gamma$. However, the coordinate chart $y_\ell$ around $\Gamma_\ell$ and the gauge-fixing needed during RG must respect these symmetries identically on all four branches.
3. **Remark (a) hides the massless RG flow:** Remark (a) claims $u \le \varepsilon_1$ requires no estimate if $S$ is $\beta$-independent and one takes $\beta \to \infty$ at fixed $l$. In a multi-scale RG, the effective action $S$ after $k$ steps depends on $\beta$ (both through the running coupling and higher-order perturbative corrections). One cannot hold $S$ independent of $\beta$ while taking $\beta \to \infty$, unless $S$ is defined solely as the tree-level blocked Wilson action and all $\beta$-dependent radiative corrections to the quadratic form are absorbed into the remainder $R$. Doing the latter makes $|R| \le v$ fail on the fluctuation scale $|y| \sim t^{-1/2}$ unless $v$ absorbs $\log\det(H_{\text{eff}}/H_{\text{tree}})$, which is extensive in $M^4$ and destroys $v \ll 1$.

---

**D. Strongest objection to "scalars of any size do no harm":**

The claim is misleading because **"scalars" in (R1) only means field-independent normalization constants, whereas field-dependent perturbative corrections to the quadratic action cannot be absorbed into $c_j^z(X)$ until the final scale $M$ is integrated.** 

In an RG step, integrating out high-momentum modes generates both a pure vacuum energy $\delta c_j$ (which Theorem 1 cancels) and a one-loop determinant $\det(H_j(\text{background}))^{-1/2}$ that shifts the effective coupling and normalizes the surviving low-momentum quadratic form $S$. Because this determinant depends on the slow background field (and vanishes or changes structure on class $b$ versus class $a$, or away from flat connections), it only becomes a scalar *at the very last step* when the scale-$M$ Gaussian integral $\int \rho_X^z$ is evaluated by Theorem 3. At that final step, any mismatch between $\frac{1}{2}\log\det H_B / \det H_D$ for the renormalized form $S$ and the bare form $S_{\text{Wilson}}$ enters directly into $u = |k_* - \kappa_G|$ in (R3)—where Theorem 1's polymer cancellation no longer applies. Thus, field-independent scalars do no harm, but the logarithmic determinant of the effective quadratic form is not a polymer scalar at intermediate scales and must still be controlled to accuracy $u \ll 1/19$.
