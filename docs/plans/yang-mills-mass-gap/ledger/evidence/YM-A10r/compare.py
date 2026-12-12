"""Compare a fresh replay with the A10 author's transcript and all input bytes.

Pass the author's lean-audit.txt, the fresh staged folder and the full new log.
No commands in the files being audited are executed.
"""
from pathlib import Path
from hashlib import sha256
import re
import sys


def check(ok, what):
    if not ok:
        raise ValueError(what)


def read(path, expected):
    data = path.read_bytes()
    check(sha256(data).hexdigest() == expected, path.name)
    return data.decode("utf-8")


def verify(author_log, staged, replay):
    root = Path(__file__).resolve().parent
    source = root.parent
    author = read(author_log, "99c8824c002c84c8cdc1e331bab5511fa98b6b2ccdf0c4a3a03143a1a05ba272")
    audit = read(replay, "1fb9d7b1966d5a3544efd0e239c1ebb320ae18f658034426e987a45f09156b2b")
    body, end = author.rsplit("PASS ", 1)
    check(end == "YM-A10\n", "missing author terminal line")
    common = re.sub(r"^COMPILED (\w+)\.lean$", r"CHECKED \1", body, flags=re.MULTILINE)
    check(audit == common + (root / "extra.txt").read_text(), "changed report")
    check(common.count("\nCHECKED ") == 52 and audit.endswith("PASS 53 files\n"), "file counts")
    check(audit.count("depends on axioms:") + audit.count("does not depend on any axioms") == 153,
          "axiom count")
    digest = re.findall(r"^([0-9a-f]{64})  (\w+\.lean)$", audit, re.MULTILINE)
    check(len(digest) == len({name for _, name in digest}) == 53, "source count")
    groups = ["R56", "A07", "R107", "R112", "R118", "A08", "A10", "A10r"]
    directories = [staged] + [source / ("YM-" + name) for name in groups]
    bound = []
    for value, name in digest:
        matches = [path / name for path in directories if (path / name).is_file()]
        check(len(matches) == 1, "missing or ambiguous module " + name)
        path = matches[0]
        text = read(path, value)
        if re.search(r"\b(axiom|admit|sorry|sorryAx|unsafe|opaque|macro|syntax|elab|run_cmd|"
                     r"implemented_by|extern|native_decide|skipKernelTC)\b|debug\.", text):
            raise ValueError("review source manually for " + name)
        location = "staged/" + name if path.parent == staged else str(path.relative_to(source))
        bound.append(f"{value}  {location}\n")
    check("".join(bound) == (root / "modules.sha256").read_text(), "manifest mismatch")
    print("PASS 53 source digests including A07 and A08, 149 common plus 4 additional reports")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit("Usage: compare.py AUTHOR_LOG STAGED REPLAY")
    verify(*(Path(arg) for arg in sys.argv[1:]))
