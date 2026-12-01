"""Extract the named unchanged F03 declarations for the original Wilson toolchain."""
import argparse
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
FORMAL = HERE.parents[2] / "formal" / "YMFormal"
SOURCES = {
    "Rectangle": ("Exps", "dbl", "cost", "dbl_comm", "cost_swap", "dbl_apply",
                  "dbl_update_zero", "twos", "twos_update_one", "sideDouble", "sideCost",
                  "atScale", "atScale_dbl", "cost_atScale"),
    "ShortSide": ("exp_sub_one_le_ninth", "OneShort", "shortE", "oneShort_twos_zero",
                  "oneShort_step", "shortBox", "shortCost", "shortCost_eq", "atScale_shortE",
                  "atScale_shortE_succ"),
    "CollisionSeed": ("exp_small_three_sixteenths", "log_collision_small",
                      "wide_short_side_recurrence", "wide_box_short_recurrence"),
}

def source():
    sections = ["import Mathlib", "set_option format.width 200",
                "namespace YMFormal", "open Real Finset"]
    for file, names in SOURCES.items():
        text = (FORMAL / (file + ".lean")).read_text()
        for name in names:
            start = re.search(r"^(?:noncomputable )?(?:theorem|def|abbrev) " + name + r"\b", text, re.M)
            if start is None:
                raise ValueError(f"missing {file}.{name}")
            body = text[start.start():].split("\n\n", 1)[0]
            sections.append(body)
    sections += ["#print axioms exp_sub_one_le_ninth", "#print axioms log_collision_small",
                 "#print axioms wide_box_short_recurrence", "end YMFormal"]
    return "\n\n".join(sections) + "\n"

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = HERE / "BoxRules.lean"
    if args.write:
        path.write_text(source())
    elif path.read_text() != source():
        raise SystemExit("BoxRules.lean differs from its named F03 sources")
