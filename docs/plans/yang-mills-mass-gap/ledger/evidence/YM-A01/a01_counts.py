#!/usr/bin/env python3
"""YM-A01: counts from the two build logs, compared with the review group's record.

    python3 -I a01_counts.py SESSION1.log[.gz] SESSION2.log[.gz] GROUP_BUILD_DIR

SESSION1 is the log of the first build session (ended by a reboot), SESSION2 the log of the resumed
build. GROUP_BUILD_DIR is `evidence/historical/build` of the review group's package; it holds
`warning-details.json` (one entry per warning of their Apple Silicon build) and `warning-summary.json`.

A module counts as built by the session whose log has a `Built <module>` line for it. A `Replayed`
line repeats the stored warnings of a module built earlier, so warnings are taken from `Built`
blocks only. A warning is the tuple (file, line, column, first line of the message).
"""
import collections
import gzip
import json
import os
import re
import sys

HEAD = re.compile(r"^(\S) \[(\d+)/(\d+)\] (Built|Replayed|Building|Running|Fetched|Ran) (\S+)")
WARN = re.compile(r"^(warning|error): (\S+?\.lean):(\d+):(\d+): (.*)$")


def read(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        return handle.read().splitlines()


def scan(path):
    built, warnings, errors, mode = [], [], [], None
    for line in read(path):
        head = HEAD.match(line)
        if head:
            mode = head.group(4)
            if mode == "Built":
                built.append(head.group(5))
            continue
        hit = WARN.match(line)
        if hit and mode == "Built":
            kind, file, row, col, message = hit.groups()
            (warnings if kind == "warning" else errors).append((file, int(row), int(col), message))
        elif line.startswith("error:"):
            errors.append(line)
    return built, warnings, errors


def main():
    first, second, group_dir = sys.argv[1:4]
    b1, w1, e1 = scan(first)
    b2, w2, e2 = scan(second)
    modules = collections.Counter(b1 + b2)
    ours = collections.Counter(w1 + w2)
    print(f"modules built, session 1      {len(b1)}")
    print(f"modules built, session 2      {len(b2)}")
    print(f"distinct modules built        {len(modules)}")
    print(f"modules built more than once  {sum(1 for n in modules.values() if n > 1)}")
    print(f"error lines                   {len(e1) + len(e2)}")
    print(f"warnings                      {sum(ours.values())}")
    print(f"files with warnings           {len({k[0] for k in ours})}")
    print(f"deprecation warnings          {sum(n for k, n in ours.items() if 'deprecated' in k[3])}")
    print(f"`sorry` warnings              {[k[:3] for k in ours if 'sorry' in k[3]]}")

    details = json.load(open(os.path.join(group_dir, "warning-details.json")))
    summary = json.load(open(os.path.join(group_dir, "warning-summary.json")))
    theirs = collections.Counter((d["file"], d["line"], d["column"], d["message"].splitlines()[0]) for d in details)
    print(f"group: warnings               {sum(theirs.values())} (summary says {summary['total']})")
    print(f"group: files with warnings    {len({k[0] for k in theirs})} (summary says {summary['affected_files']})")
    only_ours, only_theirs = ours - theirs, theirs - ours
    print(f"warnings only in our build    {sum(only_ours.values())}")
    print(f"warnings only in the group's  {sum(only_theirs.values())}")
    for label, extra in (("ours", only_ours), ("group", only_theirs)):
        for key in sorted(extra)[:10]:
            print(f"  only {label}: {key}")

    # the assessment's table (section 9.1) groups the categories of warning-summary.json like this
    category = {(d["file"], d["line"], d["column"], d["message"].splitlines()[0]): d["category"] for d in details}
    groups = {
        "Unused variables, section variables, or simp arguments":
            ["linter.unusedVariables", "linter.unusedSectionVars", "linter.unusedSimpArgs"],
        "Unused/unreachable tactics, unnecessary focus or simpa":
            ["linter.unusedTactic", "linter.unreachableTactic", "linter.unnecessarySeqFocus", "linter.unnecessarySimpa"],
        "Deprecated declarations": ["deprecated"],
        "Other linter messages and tactic suggestions":
            ["linter.dupNamespace", "tactic_suggestion", "linter.defProp", "unused_name", "linter.overlappingInstances"],
        "Exponentiation left unevaluated at a configured threshold": ["exponentiation_threshold"],
        "Challenge.lean sorry": ["reference_sorry"],
    }
    by_category = collections.Counter()
    for key, n in ours.items():
        by_category[category.get(key, "UNMATCHED")] += n
    print("warning group (ours, classified by the group's category of the same warning)")
    for name, members in groups.items():
        print(f"  {sum(by_category[m] for m in members):5d}  {name}")
    print(f"  {by_category['UNMATCHED']:5d}  not in the group's list")


if __name__ == "__main__":
    main()
