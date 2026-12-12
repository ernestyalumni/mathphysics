"""Extract the Wilson dependencies from the October source and the evidence tree.

Invoke with the pinned project root and an absent external output directory.
Both input trees are read-only. Build from source in the offline image.
The R54 and R55 portion follows the staging strategy used for YM-A10.
"""
from hashlib import sha256
from pathlib import Path
from sys import argv

PIN = {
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
}

PLAN = {
    "YM-R57/IsotropicBox.lean": "67e94b91bcfcfa928f11911ce9a5dfee22b41a310b729070144543808b26680e",
    "YM-R54/GraphHeat.lean": "eb44a41fd2014bada77c569660a2df9248b3f466d3d1161ff0e3ed6ede4c5e0c",
    "YM-R54/GraphTorus.lean": "0bd4818ff0b17f0d89e4d87dd67ceb0f21d7d397cecc483dce78fab06631405a",
    "YM-R54/GraphTrace.lean": "aff6597fd463edcd52f17bbde471134a9c43631bdc06a2a6bf5fcf3064e9f744",
    "YM-R55/AxisCut.lean": "d7af828dcb07021e8d2fcbdfdf0253bc335a49f0d77f1d552d99f2b6df5d52c1",
    "YM-R55/AxisEnergy.lean": "4f1f2cee1093d7bcb619ffd5cbaff2a06995ab16b08e417c8edf38145b1eea75",
    "YM-R54/GraphCollision.lean": "343435ced10ed5cdc805acc1c08ea66f9f692209d2582187768ef8acd58a9296",
    "YM-R56/WilsonRecursion.lean": "422422c511b4820a2f0ca156777f4d27423ee4ed8f34b891191d1185b2af6375",
}


def checked(root, expected):
    result = {}
    for path, digest in expected.items():
        data = (root / path).read_bytes()
        if sha256(data).hexdigest() != digest:
            raise ValueError(f"Input mismatch for {path}")
        result[Path(path).stem] = data.decode()
    return result


def cut(source, first, last):
    start = source.index(first)
    return source[start:source.index(last, start)]


def replace_once(source, old, new):
    if source.count(old) != 1:
        raise ValueError(f"Unexpected number of occurrences of {old}")
    return source.replace(old, new)


def stage(pin, out):
    src = checked(pin, PIN)
    src.update(checked(Path(__file__).resolve().parent.parent, PLAN))
    out.mkdir(parents=True, exist_ok=False)

    def put(module, imports, source):
        lines = [f"import {dep}" for dep in imports.split()]
        lines.append("set_option maxHeartbeats 8000000")
        lines.extend(line for line in source.splitlines() if not line.startswith("import "))
        path = out / (module + ".lean")
        path.write_text("\n".join(lines) + "\n")
        print(sha256(path.read_bytes()).hexdigest(), path.name)

    put("PinGauge", "Mathlib", src["MatrixGroup"])
    put("PinNN", "Mathlib", src["Nonnegative"])
    # The measurable function argument is implicit in this Mathlib version.
    put("PinQuad", "PinNN", src["Quadrature"].replace(
        "measurable_pi_lambda _ fun", "Measurable.of_eval fun"))
    put("PinMoment", "PinQuad", src["MomentPD"])
    put("PinProjected", "PinMoment", src["Projected"])
    put("PinList", "Mathlib", "noncomputable section\nnamespace YM.Holder\n"
        "variable {ι : Type*} [DecidableEq ι] [Fintype ι]\n"
        + cut(src["Holder"], "abbrev M (", "/-- Multiplicative inputs")
        + cut(src["Holder"], "def combine", "lemma contract_mul")
        + "\nend YM.Holder\nend\n")
    put("PinTrace", "PinList PinQuad", src["Trace"])
    put("PinSite", "Mathlib", "namespace YM.Lattice\n"
        + cut(src["Site"], "abbrev Side", "abbrev Site") + "end YM.Lattice\n")
    put("PinAxis", "PinSite", "namespace YM\n"
        + cut(src["Index"], "abbrev Axis", "abbrev SpaceAxis") + "namespace Slice\n"
        + cut(src["Levels"], "abbrev Flat", "abbrev Row") + "end Slice\nend YM\n")
    put("GraphHeat", "PinSite PinGauge PinProjected PinTrace", src["GraphHeat"])
    # The cubic-kernel comparison uses a second, unnecessary presentation.
    finish = "\nend YM.GraphWilson\nend\n"
    torus = src["GraphTorus"].split("/-- On a cubic transverse slice")[0]
    put("GraphTorus", "GraphHeat",
        replace_once(torus, "Lattice Wilson Slice TimeKernel", "Lattice TimeKernel") + finish)
    put("GraphTrace", "GraphTorus", src["GraphTrace"])
    put("AxisCut", "PinAxis GraphTrace", src["AxisCut"])
    # Resolve two extensionally equal finite product instances by congruence.
    put("AxisEnergy", "AxisCut", replace_once(
        src["AxisEnergy"], "  rfl\n\ndef boxPart", "  congr!\n\ndef boxPart"))
    real = src["WilsonRecursion"].split("theorem native_moments")[0]
    real = replace_once(real, "Slice YMFormal Real", "Slice Real")
    # In 4.35 strip the proof component of positive sides explicitly.
    real = replace_once(real, "funext i; simp [lengths,natDims,i.property]",
                        "funext i; apply Subtype.ext; simp [lengths,natDims,i.property]")
    z = cut(src["GraphCollision"], "abbrev Z ", "theorem rectangular_collision")
    put("AxisReal", "AxisEnergy",
        replace_once(real, "def realBox ", z + "def realBox ") + finish)
    iso = src["IsotropicBox"].split("theorem short_isotropic")[0]
    put("AxisRotation", "AxisReal", replace_once(iso, "Lattice YMFormal", "YM.Lattice") + finish)


if __name__ == "__main__":
    stage(Path(argv[1]), Path(argv[2]))
