import PiLimit
import PiMain
/-!
# YM-R110xo: the lowest mass is near `π / l` on every lattice and in the limit of zero spacing, without a hypothesis

* `small_torus_pi_limit : OnePage.TheoremPiLimit`.
* `small_torus_mass_limit_six`: the same with numbers, on the circle of 6 units: `|m l - π| ≤ 4 / (3 q)` for the coupling `b₀ / (72 q)` on the
  coarsest lattice, `b₀` large; on every lattice, and for the first level of the limit.

The bounds on every lattice are `theorem_pi` and `theorem_mass_six` of YM-R110xu (`PiMain.lean`).  The statements are on the page
`PiLimitPage.lean`.  They are about SU(2) lattice gauge theory on `ℤ² × (small torus with an 't Hooft twist)` and not about `ℝ⁴`.
-/
set_option autoImplicit false
namespace YM.Pairs

theorem small_torus_pi_limit : OnePage.TheoremPiLimit := OnePage.piLimit_of theorem_pi

theorem small_torus_mass_limit_six (q : ℕ) (hq : 1 ≤ q) :
    OnePage.TheoremMassLimit (72 * q) 1 (Real.pi - 4 / (3 * q)) (Real.pi + 4 / (3 * q)) := OnePage.massLimit_of (theorem_mass_six q hq)

end YM.Pairs
#print axioms YM.Pairs.small_torus_pi_limit
#print axioms YM.Pairs.small_torus_mass_limit_six
