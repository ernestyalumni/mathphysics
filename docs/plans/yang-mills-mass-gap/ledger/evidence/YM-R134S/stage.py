"""Stage the finite-variance sources and the one-step growth proof.

Run with the October pin and a new external directory. The hash-checked
R42 extractor supplies exactly the finite SlabComparison lemmas.
"""
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from sys import argv

PLAN = Path(__file__).resolve().parents[3]
INPUTS = {
    "formal/YMFormal/SlabComparison.lean": "593d8f2edd9f21df9966c4844585c65df096f8eeee6a56cbd2d65784aeedb4cb",
    "ledger/evidence/YM-R42/portable.py": "39c50f69880d824d078fce9117853cb3d051e39f72b36c731c1380e32e7d6521",
    "ledger/evidence/YM-R134L/stage.py": "e11a852866e6782d333bfb1b18030f01a52f5c43e746ff339b89332cb8976740",
    "ledger/evidence/YM-R134L/GrowthBase.lean": "e63440c885c85938a3f2f16eca8083422d2429c980bc59e2bcf09fa72e7e3786",
    "ledger/evidence/YM-R134L/Boxes.lean": "b270284e327acebcff28054efaa8dbb3bbe9fb04438a762be592c22f9f100ac9",
    "ledger/evidence/YM-R134L/Calibration.lean": "3f29fce50a4f8a122ae40124ceee93962062262458e2dba29cc229a50dd14881",
    "ledger/evidence/YM-R134L/Spectrum.lean": "3b676758f61459b72426ca852991d00b7137207427a682e644cccc4734d72e45",
    "ledger/evidence/YM-R134L/Derivative.lean": "a0643ff532bb2fbcefeaf0aaef06f9cbcdcd188290e206943641550022ccde84",
    "ledger/evidence/YM-R134L/Raw.lean": "83732abbb64ee100c1d779862a90f27a6ad586c8a4873182a52591a45040c5e7",
    "ledger/evidence/YM-R134L/Limits.lean": "2f0373ead080de3d75f844d58075b0ebd0add4fce274bd6e759dfba650238523",
    "ledger/evidence/YM-R134L/Matrix.lean": "46abf6718b71e61cf54841c1db5e800c448786bc6b504b4a2412a66a4443560d",
    "ledger/evidence/YM-R134L/Native.lean": "d2dc7c2920c2a4859c8e69559bef8ac864330a703a4a245457ba3d2116219391",
    "ledger/evidence/YM-R42/TraceWords.lean": "dc0f4385e06cce7496dc0839d81c8ec224a197c9cbf92a8262eeafaaddfabc20",
    "ledger/evidence/YM-R42/Scale.lean": "32700a2ad425dd955348608c86d66297a15a5ac18facf9cd6ec6e810b6490318",
    "ledger/evidence/YM-R42/KernelSlab.lean": "2521370c0da2556c23d51ed29bb074de4dcad50f4082d322f1a3302afdf05956",
    "ledger/evidence/YM-R42/TopBasis.lean": "1bb8af7b0890313932aab8959f4d1a1588d3a1b60cf964bd44ecf3aeb1da405a",
    "ledger/evidence/YM-R43/FiniteMargin.lean": "45720ea1edafaa2b623f2d857b237c3b72f41f94130542b018f0afe52585c601",
    "ledger/evidence/YM-R45/Coherent.lean": "76fd261dd9329323f41a37a79c0bca79ecfcb659647b81aa85c78d35028982ec",
    "ledger/evidence/YM-R45/Limit.lean": "9d1b871e1c68af3b3133babd5c9d10223efff28137c898ee6f1d8ba1e980b876",
    "ledger/evidence/YM-R46/Common.lean": "b96137d1064c96403c396d7475841a6cd959e3f407c30840e51fa413e17d9b50",
    "ledger/evidence/YM-R48/Rows.lean": "1628fd0bfb2d7da72bcb8d25576e35707470b2f47b5136d1a7b1345c5015763b",
    "ledger/evidence/YM-R134L/Realization.lean": "2b48fa7fa5e0f086a7b2ae105540b4b9e5856d9b7e0960c64ecfa99196953bac",
}


def main(pin, out):
    for path, expected in INPUTS.items():
        raw = (PLAN / path).read_bytes()
        if sha256(raw).hexdigest() != expected:
            raise ValueError(f"Source mismatch: {path}")
    run_path(str(PLAN / "ledger/evidence/YM-R134L/stage.py"))["stage"](pin, out)
    portable = run_path(str(PLAN / "ledger/evidence/YM-R42/portable.py"))["portable_source"]()
    (out / "Portable.lean").write_text(portable)
    for path in INPUTS:
        if not path.startswith("ledger/evidence/") or not path.endswith(".lean"):
            continue
        body = (PLAN / path).read_text()
        (out / Path(path).name).write_text(body)


if __name__ == "__main__":
    main(Path(argv[1]), Path(argv[2]))
