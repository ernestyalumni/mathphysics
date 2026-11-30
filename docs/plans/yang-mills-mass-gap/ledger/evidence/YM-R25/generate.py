"""Generate a companion audit from exact Git objects; leave the pinned source checkout read-only."""
import argparse
import subprocess
from pathlib import Path

PIN = "3456e5e75cf8d4cd558955a5c7638fba2d68f464"
CLOCK = "allFactorWithTreasuryPeriod_preselected_quote_orders_postnumeric"
RUN = "selectRunWithTreasuryPeriod_preselected_quote_orders_postnumeric"
CNS = "YM.PhysicalNext.Repeat.Legato.R2I.RG05Joint"
ENGINE = "YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Pane/Divisors.lean"


def one(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"expected exactly one pinned source fragment: {old}")
    return text.replace(old,new)


def parts(repo):
    def read(name):
        return subprocess.check_output(["git","-C",str(repo),"show",PIN+":"+name],text=True)

    engine = read(ENGINE)
    engine = engine[engine.index("set_option autoImplicit"):]
    engine = engine[:engine.index("def AsDivisors")] + engine[engine.index("variable (B : Wait Y)"):]
    engine = one(engine,
        "theorem Wait.engine : ∃ a : Levels G, Paid B a ∧ AsDivisors a.S := by",
        "theorem Wait.engine_with_exact_periods : ∃ a : Levels G, Paid B a ∧ AsDivisors a.S ∧\n"
        "    ∃ M : ℕ, ∀ i : ℕ, (a.S.period i).val = 4*(M+i+1) := by")
    engine = one(engine,"  intro c z","  refine ⟨?_, M, fun i => rfl⟩\n  intro c z")
    yield "Engine",engine+"\nend\n"

    clock = read("YM/Integration/NativePreselectedPostnumericPeriodClock.lean")
    clock = clock[clock.index("set_option autoImplicit"):clock.index("/-- Retain the established postnumeric clock interface.")]
    clock = clock.replace(CLOCK+"_of_prediction","periodFactor")
    clock = one(clock,"    prediction X ∧ s.floorL",
                "    (∃ M0 : ℕ, ∀ i, (A.B.a.S.period i).val = 4*(M0+i+1)) ∧ prediction X ∧ s.floorL")
    clock = one(clock,"obtain ⟨a,ha,hp⟩:= Wait.engine Y hG",
                "obtain ⟨a,ha,hp,hShape⟩:= Wait.engine_with_exact_periods Y hG")
    clock = one(clock,"c,hPrediction,hOriginalFloor","c,hB.symm ▸ hShape,hPrediction,hOriginalFloor")
    yield "Clock",clock+"\nend "+CNS+"\nend\n"

    run = read("YM/Integration/NativePreselectedPostnumericPeriodRun.lean")
    run = run[run.index("set_option autoImplicit"):]
    run = run[:run.index("/-- The original Sheet")] + run[run.index("/-- The same original Run"):]
    run = run.replace(RUN+"_of_prediction","periodRunPrediction").replace(RUN,"periodRun")
    run = run.replace(CLOCK+"_of_prediction","periodFactor")
    run = one(run,"prediction R.kit ∧ R.family.path.levels.clock.kernel.penalty=b",
              "prediction R.kit ∧ (∃ M0 : ℕ, ∀ i, (R.family.S.period i).val=4*(M0+i+1)) ∧ R.family.path.levels.clock.kernel.penalty=b")
    run = one(run,"(T:Campaign R), R.family.path.levels.clock.kernel.penalty=b",
              "(T:Campaign R), (∃ M0 : ℕ, ∀ i, (R.family.S.period i).val=4*(M0+i+1)) ∧ R.family.path.levels.clock.kernel.penalty=b")
    run = one(run,"X,Y,K,c,hPrediction,hFloor","X,Y,K,c,hShape,hPrediction,hFloor")
    run = one(run,"at hB hF hHalo","at hShape hB hF hHalo")
    run = one(run,"R, T, hPredictionR, hB,","R, T, hPredictionR, hShape, hB,")
    yield "Run",run

    funded = read("YM/Independent/ConstructionRun.lean")
    funded = funded[funded.index("set_option autoImplicit"):funded.index("/-- Choose the funded run")]
    funded = one(funded,"theorem constructionRun","theorem constructionRunPeriod")
    funded = one(funded,"      R.family.path.levels.clock.kernel.penalty = b ∧",
                 "      (∃ M0 : ℕ, ∀ i, (R.family.S.period i).val=4*(M0+i+1)) ∧ R.family.path.levels.clock.kernel.penalty = b ∧")
    funded = one(funded,"R,T,hb',hSelected","R,T,hShape,hb',hSelected")
    funded = one(funded,"R,T,W,hb',hf","R,T,W,hShape,hb',hf")
    funded = one(funded,RUN,"periodRun")
    funded = one(funded,"(W : Campaign.Pillars R T)","(_W : Campaign.Pillars R T)")
    yield "Funded",funded+"\nend YM.Independent\nend\n"


def public(repo):
    def read(path):
        return subprocess.check_output(["git","-C",str(repo),"show",PIN+":"+path],text=True)
    def body(path):
        s=read(path)
        return s[s.index("set_option autoImplicit"):]
    c=body("YM/Nonperturbative/Continuum.lean")
    c=c[:c.index("/-- The ordinary OPE")] + c[c.index("theorem continuum_with_position_tests"):c.index("theorem continuum {")]
    c=c[:c.rindex("/--")] + "\nend YM.Nonperturbative\nend\n"
    c=c.replace("continuum_with_position_tests","continuumPeriods").replace("let R := fundedRun hG hb","let R := (constructionRunPeriod hG hb).choose")
    c=one(c,"    R.family.path.levels.clock.kernel.penalty = b ∧","    (∃ M : ℕ, ∀ i, (R.family.S.period i).val=4*(M+i+1)) ∧ R.family.path.levels.clock.kernel.penalty = b ∧")
    c=one(c,"⟨T,W,penalty,funded,_⟩ := (constructionRun hG hb).choose_spec","⟨T,W,shape,penalty,funded,_⟩ := (constructionRunPeriod hG hb).choose_spec")
    c=one(c,"refine ⟨penalty,?_⟩","refine ⟨shape,penalty,?_⟩")
    h=body("YM/Nonperturbative/Headlines.lean").replace("private theorem wightman","private theorem wightmanPeriod").replace("wightman F.","wightmanPeriod F.").replace("=> wightman (","=> wightmanPeriod (")
    h=one(h,"/-- One Wilson family has", "/- One Wilson family has")
    spec=read("YM/Nonperturbative/HeadlineSpec.lean").split("def WilsonExistence (",1)[1].split("end YM.Nonperturbative.Headline")[0]
    spec=one(spec,"C.path.levels.clock.kernel.penalty = b ∧","(∃ M : ℕ, ∀ i, (C.S.period i).val=4*(M+i+1)) ∧ C.path.levels.clock.kernel.penalty = b ∧")
    h=one(h,"theorem existence (","namespace Headline\nopen Spec OPE.Orbits\ndef WilsonPeriods ("+spec+"\nend Headline\ntheorem existencePeriods (")
    h=h.replace("Headline.WilsonExistence","Headline.WilsonPeriods").replace("Independent.fundedRun hG hb","(Independent.constructionRunPeriod hG hb).choose").replace("⟨penalty, allOrders⟩ := continuum_with_position_tests","⟨shape,penalty, allOrders⟩ := continuumPeriods").replace("⟨R.family, penalty,","⟨R.family, shape, penalty,")
    k=body("Construction.lean").replace("theorem constructed (","theorem constructedPeriods (")
    k=one(k,"∃ C : YM.Family g.core, C.path","∃ C : YM.Family g.core, (∃ M : ℕ, ∀ i, (C.S.period i).val=4*(M+i+1)) ∧ C.path")
    k=k.replace("⟨C,penalty,makes,orders⟩ := Nonperturbative.existence","⟨C,shape,penalty,makes,orders⟩ := Nonperturbative.existencePeriods").replace("⟨C,penalty,makes,regular","⟨C,shape,penalty,makes,regular")
    k=k.replace("end YangMills","end YangMills\nend")
    j=read("Solution.lean").split("  obtain ⟨C,",1)[1]
    j="  obtain ⟨C,"+j.replace("_,_,reg,orders⟩ := YangMills.constructed","shape,_,_,reg,orders⟩ := YangMills.constructedPeriods").replace("wilsonFamily C,reg,fun","wilsonFamily C,reg,shape,fun")
    head="""theorem YangMills.jointExistence_regular_periods (g : YangMills.GaugeGroup) (hg : g.IsSimple) :
    ∃ C : YangMills.WilsonFamily g, YangMills.WilsonRegularity C ∧
      (∃ M : ℕ, ∀ i, (C.period i).val = 4*(M+i+1)) ∧
      ∀ p : ℕ → ℕ, StrictMono p → ∃ q : ℕ → ℕ, StrictMono q ∧
        ∃ T : YangMills.Hierarchy C, T.Properties (p ∘ q) := by
"""
    return ("#print axioms YM.Independent.constructionRunPeriod\n" + c + h + "\nend\n" + k + "\n" + head + j +
            "\n#print axioms YangMills.jointExistence_regular_periods\n")

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    text = "import Construction\nimport DyadicFamily\n\n"
    for _,part in parts(args.repo):
        text += part+"\n"
    conclusion = """
namespace YangMills
theorem jointExistence_dyadic_periods (g : GaugeGroup) (hg : g.IsSimple) :
    ∃ C : WilsonFamily g, WilsonRegularity C ∧
      ∀ L : ℕ, 0 < L → ∃ K : ℕ, ∃ r j : ℕ → ℕ, StrictMono r ∧ StrictMono j ∧
        (∀ k, (C.period (r k)).val = 4*L*2^(K+j k)) ∧
        ∃ T : Hierarchy C, T.Properties r := by
  obtain ⟨C,regular,shape,orders⟩ := jointExistence_regular_periods g hg
  exact ⟨C,regular,fun L hL => dyadic_period_family C shape orders L hL⟩
#print axioms jointExistence_dyadic_periods
end YangMills
"""
    args.output.write_text(text+public(args.repo)+conclusion)


if __name__=="__main__":
    main()
