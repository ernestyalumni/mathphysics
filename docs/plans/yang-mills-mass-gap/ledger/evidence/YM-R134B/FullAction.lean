import Entropy

/-!
The product Haar event that every edge lies in the same small open ball
provides a lower bound exponential in the number of sites. The constants
are independent of every side length.
-/
set_option autoImplicit false
set_option maxHeartbeats 1800000
noncomputable section
namespace YMR134B

open Set Function Filter Matrix MeasureTheory YM YM.Lattice YM.Slice YM.GraphWilson YM.TimeKernel
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

namespace Cold

variable {d : Axis → Side} {H : Gauge} {δ β : ℝ}

def sites (d : Axis → Side) : ℝ := Fintype.card (Vertex d)
def density (β : ℝ) (U : FullField d H) := Real.exp (-β * spaceEnergy U)
def small (H : Gauge) (δ : ℝ) := {g : H.El | H.chord g < Real.sqrt δ / 4}
def fraction (H : Gauge) (δ : ℝ) := H.probHaar.real (small H δ)
def cost (H : Gauge) (δ : ℝ) := -4 * Real.log (fraction H δ)
def near (d : Axis → Side) (H : Gauge) (δ : ℝ) : Set (FullField d H) :=
  Set.univ.pi (fun _ => small H δ)

theorem sites_pos (d : Axis → Side) : 0 < sites d := by
  unfold sites
  exact_mod_cast Fintype.card_pos

@[fun_prop] theorem continuous_energy :
    Continuous (spaceEnergy (G := H) (d := d)) := by
  unfold spaceEnergy
  apply continuous_finsetSum; intro x _
  apply continuous_finsetSum; intro i _
  apply continuous_finsetSum; intro j _
  by_cases h : i < j <;> simp only [h,ite_true,ite_false] <;>
    first | exact continuous_const | unfold loop; fun_prop

@[fun_prop] theorem continuous_density (β : ℝ) :
    Continuous (density (H := H) (d := d) β) := by unfold density; fun_prop

theorem density_integrable (d : Axis → Side) (H : Gauge) (β : ℝ) :
    Integrable (density β) (fullLaw d H) :=
  (continuous_density β).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)

theorem small_open (H : Gauge) (δ : ℝ) : IsOpen (small H δ) :=
  isOpen_lt H.continuous_chord continuous_const

theorem fraction_pos (H : Gauge) (hp : 0 < δ) : 0 < fraction H δ := by
  have ne : (small H δ).Nonempty :=
    ⟨1,by simp only [small,mem_ofPred_eq,Gauge.chord_one]; positivity⟩
  exact ENNReal.toReal_pos ((small_open H δ).measure_pos H.probHaar ne).ne' (measure_ne_top _ _)

theorem near_mass (d : Axis → Side) (H : Gauge) (δ : ℝ) :
    (fullLaw d H).real (near d H δ) = (fraction H δ)^(Fintype.card (Spatial d)) := by
  unfold fullLaw linksLaw near fraction
  rw [measureReal_def, Measure.pi_pi, ENNReal.toReal_prod]
  simp only [Finset.prod_const, Finset.card_univ,measureReal_def]

theorem small_loop (hp : 0 < δ) {U : FullField d H} (hu : U ∈ near d H δ)
    (x : Vertex d) (i j : Axis) : H.price (loop U x i j) ≤ δ := by
  have b (e) : H.chord (U e) < Real.sqrt δ / 4 := hu e (mem_univ _)
  let u := U (x,i)
  let v := U (next x i,j)
  let w := U (next x j,i)
  let z := U (x,j)
  have limit : H.chord (loop U x i j) ≤ Real.sqrt δ := by
    have p := H.chord_triangle u v
    have q := H.chord_triangle (u*v) w⁻¹
    have r := H.chord_triangle (u*v*w⁻¹) z⁻¹
    rw [H.chord_inv] at q r
    change H.chord (u*v*w⁻¹*z⁻¹) ≤ _
    have bu : H.chord u < Real.sqrt δ/4 := b _
    have bv : H.chord v < Real.sqrt δ/4 := b _
    have bw : H.chord w < Real.sqrt δ/4 := b _
    have bz : H.chord z < Real.sqrt δ/4 := b _
    linarith only [p,q,r,bu,bv,bw,bz]
  have sq := pow_le_pow_left₀ (H.chord_nonneg _) limit 2
  rw [Real.sq_sqrt hp.le, H.chord_price] at sq
  linarith only [sq,hp]

theorem small_action (hp : 0 < δ) {U : FullField d H} (hu : U ∈ near d H δ) :
    spaceEnergy U ≤ sites d * (16*δ) := by
  calc
    _ ≤ ∑ _x : Vertex d, ∑ _i : Axis, ∑ _j : Axis, δ := by
      refine Finset.sum_le_sum fun x _ => Finset.sum_le_sum fun i _ =>
        Finset.sum_le_sum fun j _ => ?_
      split
      · exact small_loop hp hu x i j
      · exact hp.le
    _ = _ := by
      simp only [Finset.sum_const,Finset.card_univ,nsmul_eq_mul,sites,Axis,
        Fintype.card_fin,Nat.cast_ofNat]
      ring

theorem partition_lower (d : Axis → Side) (H : Gauge) (hp : 0 < δ) (bp : 0 ≤ β) :
    Real.exp (-(sites d * (16*δ*β + cost H δ))) ≤ realBox d H β := by
  have meas : MeasurableSet (near d H δ) :=
    MeasurableSet.univ_pi fun _ => (small_open H δ).measurableSet
  have h := event_lower (fullLaw d H) (spaceEnergy (d := d) (G := H)) bp
    (density_integrable d H β) (near d H δ) meas (sites d * (16*δ)) (fun _ => small_action hp)
  have eq : fraction H δ ^ Fintype.card (Spatial d) =
      Real.exp (Fintype.card (Spatial d) * Real.log (fraction H δ)) := by
    rw [Real.exp_nat_mul,Real.exp_log (fraction_pos H hp)]
  rw [near_mass,eq,← Real.exp_add] at h
  apply le_trans _ h
  apply le_of_eq
  congr 1
  simp only [cost,sites,Spatial,Fintype.card_prod,Axis,Fintype.card_fin,Nat.cast_mul,Nat.cast_ofNat]
  ring

theorem budget (d : Axis → Side) (H : Gauge) (hp : 0 < δ) (bp : 0 ≤ β) :
    β * (∫ U : FullField d H, spaceEnergy U * density β U ∂fullLaw d H) ≤
      (sites d * (16*δ*β + cost H δ)) * realBox d H β := by
  have cont : Continuous (fun U : FullField d H => spaceEnergy U * density β U) :=
    continuous_energy.mul (continuous_density β)
  exact entropy (fullLaw d H) _ _ _ (density_integrable d H β)
    (cont.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _))
    (partition_lower d H hp bp)

#print axioms sites_pos
#print axioms fraction_pos
#print axioms near_mass
#print axioms small_loop
#print axioms small_action
#print axioms partition_lower
#print axioms budget
end Cold
end YMR134B
end
