"""Stage only the declared source inputs from the pinned public Wilson project.

Run with the pinned Wilson checkout, the plan's ledger/evidence directory,
and an empty external output directory. Reads just the hash-listed files.
No prior compiled module is loaded.
"""
from hashlib import sha256
from pathlib import Path
from sys import argv

pin, evidence, out = map(Path, argv[1:])
out.mkdir(parents=True, exist_ok=True)
pin_sha = {
    "YM/Space/Index.lean": "49779c79540a93832f2bf2beffeb17a993f2a1d7439c16cdbf66b2d5dc2778ad",
    "YM/Slice/Levels.lean": "c3620787179ea1b7b5179b28845b95155477c145ab7a994c339b343c9150fb66",
    "YM/Gauge/MatrixGroup.lean": "6f711c96a30764ead7e4ceced4fd76a18c3ee307879945699b5059f3361a59d8",
    "YM/Analysis/Nonnegative.lean": "8e6ae06b2393d7f64fcd12f6039695cae730490a227ae0f545e65c1c1152e0a3",
    "YM/Analysis/Quadrature.lean": "96ecfaec47abf64130818d64f3324d3d2851cf94b9b608f9c5894ff8563b2bd6",
    "YM/Analysis/MomentPD.lean": "8fb68daca997d415455bf7a78a17a091b930280b9a5c7e28bd7d7433151c9e49",
    "YM/Analysis/Projected.lean": "c1b2ca2c5f9c7aaea280c351ffe8c70a1f34b1850ec497092ff38b20f9694b29",
    "YM/TimeKernel/Trace.lean": "c97cb717900bc1360493577e21fc54fcb305e1e77ebbf4a643a1b7fbb07a8956",
    "YM/Complex/Holder.lean": "785ee7e445df04b8f6b74157a58f65fb0bc599574552f35c4438fedd2c5ec506",
    "YM/Lattice/Site.lean": "daf78e4bd02a72954fba53a309d4ae9f636cddfa5505a0ab71e3177a2007e58c",
    "YM/Next/FOUNDATIONS/SU2.lean": "9d2808c000b76ed1c47943e0d09cc832b0bb4b4d537055aae885cc826079192b"
}

def read_pin(path):
    raw = (pin / path).read_bytes()
    if sha256(raw).hexdigest() != pin_sha[path]:
        raise ValueError(f"revision mismatch: {path}")
    return raw.decode()

def without_imports(text):
    return "\n".join(line for line in text.splitlines() if not line.startswith("import ")) + "\n"

def put(name, imports, source):
    opts = "set_option maxHeartbeats 8000000\n" if name.startswith(("Graph", "Axis")) else ""
    (out / f"{name}.lean").write_text("".join(f"import {i}\n" for i in imports) + opts + without_imports(source))

put("PinGauge", ["Mathlib"], read_pin("YM/Gauge/MatrixGroup.lean"))
put("PinNN", ["Mathlib"], read_pin("YM/Analysis/Nonnegative.lean"))
# Mathlib 4.35 infers the function argument of .of_eval.
put("PinQuad", ["PinNN"], read_pin("YM/Analysis/Quadrature.lean").replace(
    "measurable_pi_lambda _ fun", "Measurable.of_eval fun"))
put("PinMoment", ["PinQuad"], read_pin("YM/Analysis/MomentPD.lean"))
put("PinProjected", ["PinMoment"], read_pin("YM/Analysis/Projected.lean"))
holder = read_pin("YM/Complex/Holder.lean")
keep = holder[holder.index("abbrev M ("):holder.index("/-- Multiplicative inputs")] + holder[holder.index("def combine"):holder.index("lemma ",holder.index("lemma stem")+7)]
put("PinList", ["Mathlib"], "noncomputable section\nnamespace YM.Holder\nvariable {ι : Type*} [DecidableEq ι] [Fintype ι]\n" + keep + "\nend YM.Holder\nend\n")
put("PinTrace", ["PinList","PinQuad"], read_pin("YM/TimeKernel/Trace.lean"))
site = read_pin("YM/Lattice/Site.lean")
put("PinSite", ["Mathlib"], "namespace YM.Lattice\n"+site[site.index("abbrev Side"):site.index("abbrev Site")]+"end YM.Lattice\n")
su2 = read_pin("YM/Next/FOUNDATIONS/SU2.lean")
su2 = su2[su2.index("namespace YM.Next.Foundations"):su2.index("private abbrev M")]
put("PinSU2", ["PinGauge"], "noncomputable section\n" + su2 + "end YM.Next.Foundations\nend\n")
local_sha = {
    "YM-R57/IsotropicBox.lean": "67e94b91bcfcfa928f11911ce9a5dfee22b41a310b729070144543808b26680e",
    "YM-R54/GraphHeat.lean": "eb44a41fd2014bada77c569660a2df9248b3f466d3d1161ff0e3ed6ede4c5e0c",
    "YM-R54/GraphTorus.lean": "0bd4818ff0b17f0d89e4d87dd67ceb0f21d7d397cecc483dce78fab06631405a",
    "YM-R54/GraphTrace.lean": "aff6597fd463edcd52f17bbde471134a9c43631bdc06a2a6bf5fcf3064e9f744",
    "YM-R55/AxisCut.lean": "d7af828dcb07021e8d2fcbdfdf0253bc335a49f0d77f1d552d99f2b6df5d52c1",
    "YM-R55/AxisEnergy.lean": "4f1f2cee1093d7bcb619ffd5cbaff2a06995ab16b08e417c8edf38145b1eea75",
}

def read_local(path):
    raw = (evidence / path).read_bytes()
    if sha256(raw).hexdigest() != local_sha[path]:
        raise ValueError(f"evidence mismatch: {path}")
    return raw.decode()

heat = read_local("YM-R54/GraphHeat.lean")
put("GraphHeat",["PinSite","PinGauge","PinProjected","PinTrace"],heat)
tor = read_local("YM-R54/GraphTorus.lean")
tor=tor[:tor.index("/-- On a cubic transverse slice")].replace("Lattice Wilson Slice TimeKernel","Lattice TimeKernel")
put("GraphTorus",["GraphHeat"],tor+"\nend YM.GraphWilson\nend\n")
put("GraphTrace",["GraphTorus"],read_local("YM-R54/GraphTrace.lean"))
index = read_pin("YM/Space/Index.lean")
levels = read_pin("YM/Slice/Levels.lean")
put("PinAxis", ["PinSite"], "namespace YM\n" +
    index[index.index("abbrev Axis"):index.index("abbrev SpaceAxis")] +
    "namespace Slice\n" + levels[levels.index("abbrev Flat"):levels.index("abbrev Row")] +
    "end Slice\nend YM\n")
put("AxisCut", ["PinAxis", "GraphTrace"], read_local("YM-R55/AxisCut.lean"))
# 4.35 can infer two extensionally equal Fintype instances for a
# subtype-indexed product. Finish the energy split by congruence.
put("AxisEnergy", ["AxisCut"], read_local("YM-R55/AxisEnergy.lean").replace(
    "  rfl\n\ndef boxPart", "  congr!\n\ndef boxPart"))
rotation = read_local("YM-R57/IsotropicBox.lean")
rotation = rotation[:rotation.index("theorem rotated_box")].replace("Lattice YMFormal", "YM.Lattice")
put("AxisRotation", ["AxisEnergy"], rotation + "\nend YM.GraphWilson\nend\n")
