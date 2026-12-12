# YM-R134L | Verify one-unit growth in Lean

## Objective

Formalize the finite part of YM-R134 with unambiguous hypotheses. Write \(g\) for the logarithm of a positive rectangular partition, symmetric in four axes. A short-side cost is \(K(m)=2g(m,2m,2m,2m)-g(2m,2m,2m,2m)\). For every \(128\le m\le n\), seek the bound
\[
K(m)\le 1/18 \quad\Longrightarrow\quad 17K(n)\le(17K(m))^{n/m}.
\]
The power is real. The target transfer input is a common positive-spectrum trace approximation on each fixed transverse box, independent of the time length on that box. The zero-cost case must remain admissible.

## Expected checks and decision rule

1. Expect rationally certified \(3.5263<\log34<3.53\), the mixed-box bootstrap below \(68/1191\), and the upper loss \(138/1000\) in the one-axis step to fit together with strict slack.
2. Expect the exchange identity with a **positive** last term. Check all three transverse steps and the change of axes explicitly.
3. Expect the stated uniform integer conclusion from the previous steps. Track any additional spectral or geometric assumptions in the formal statement. Attempt the one-axis calculations on finite spectra and their passage to trace limits.
4. Use Lean 4.35.0 with Mathlib in a fresh offline container, one CPU and 6 GiB, recording the files, declaration names, type statements and axiom checks. Require successful elaboration with no admitted results and no axioms except the standard Lean foundations. Count only what the kernel accepts. An incomplete argument must report the missing obligations. Submit for independent review.

## Boundary

This is a proof check. It uses no new lattice observations, fits or finite precision tests. No assumption about a flow of physical couplings follows. The mathematical attachment to the gauge system and the continuum reconstruction require their own checks. Do not claim a physical gap from this packet.
