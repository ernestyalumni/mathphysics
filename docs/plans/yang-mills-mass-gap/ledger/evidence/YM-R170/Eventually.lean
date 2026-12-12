import AllRectangles
import CubeAction

set_option autoImplicit false
set_option maxHeartbeats 1200000

noncomputable section
namespace YMR170
open YM YMR134 YMR168 Filter

variable (G : Gauge) {ι : Type*} (l : Filter ι) (β : ι → ℝ) (M : ι → ℕ)

lemma change_length (large : Tendsto M l atTop)
    {P Q : ℝ → ℕ → Prop} {k : ℕ} (hk : 0 < k)
    (step : ∀ {t m}, 512 ≤ m → P t m → Q t (k*m)) :
    Often l β M P → Often l β M Q := by
  rintro ⟨L,hL,h⟩
  refine ⟨k*L,by positivity,(h.and_eventually (large.eventually
    (eventually_ge_atTop 512))).mono ?_⟩
  rintro i ⟨test,hM⟩
  rw [Nat.mul_assoc]
  exact step (hM.trans (Nat.le_mul_of_pos_left _ hL)) test

theorem cubes_iff (large : Tendsto M l atTop) :
    Often l β M (YMR168.Six G) ↔ Often l β M (Cubes G) := by
  refine ⟨change_length l β M large (show 0 < 1200 by decide)
    (fun hm h => cubes_of_six G hm h), ?_⟩
  apply change_length l β M large (show 0 < 1 by decide)
  intro t m hm h
  rw [one_mul]
  exact six_of_cubes G (by omega) h

theorem signed_iff (large : Tendsto M l atTop) :
    Often l β M (YMR168.Six G) ↔ Often l β M (SignedCubes G) := by
  refine ⟨change_length l β M large (show 0 < 1200 by decide)
    (fun hm h => integral_of_six G hm h), ?_⟩
  apply change_length l β M large (show 0 < 1 by decide)
  intro t m hm h
  rw [one_mul]
  exact six_of_cubes G (by omega) (cubes_of_integral G (by omega) h)

theorem tail_iff (large : Tendsto M l atTop) :
    Often l β M (YMR168.Six G) ↔ Often l β M (Tail G) :=
  ⟨change_length l β M large (show 0 < 600 by decide)
     (fun hm h => tail_of_six G hm h),
   change_length l β M large (show 0 < 2 by decide)
     (fun hm h => six_of_tail G hm h)⟩

/-- The two signed tests may use different, fixed multipliers. -/
theorem two_integrals (large : Tendsto M l atTop) :
    Often l β M (YMR157.Net G) ↔ Often l β M (SignedCubes G) := by
  have h : Often l β M (YMR157.Six G) ↔ Often l β M (YMR157.Net G) :=
    YMR157.net_iff G l β M large
  rw [six_bridge] at h
  exact h.symm.trans (signed_iff G l β M large)

#print axioms change_length
#print axioms cubes_iff
#print axioms signed_iff
#print axioms tail_iff
#print axioms two_integrals

end YMR170
end
