"""Compare the independent receipt with every field in the PI's printed reduction."""
from collections import defaultdict
from decimal import Decimal
from pathlib import Path
import re
import sys


def audit(registered, pi):
    rows, roots, candidates, tests = {}, {}, defaultdict(list), {}
    for line in registered.read_text().splitlines():
        fields = line.split()
        tag, *values = fields
        if tag == "chain":
            l, beta, *obs = values
            rows[int(l), Decimal(beta)] = list(map(Decimal, obs))
        elif tag == "crossing":
            roots[tuple(map(int, values[:2]))] = list(map(Decimal, values[2:]))
        elif tag == "candidate":
            candidates[tuple(map(int, values[:2]))].append(Decimal(values[-1]))
        elif tag == "reference":
            reference = Decimal(values[0])
        elif tag in {"C", "S1", "S2", "S3", "decision"}:
            tests[tag] = values[0]
    counts, worst = defaultdict(int), defaultdict(Decimal)
    seen, s1_seen, ends_seen, roots_seen, peaks_seen = set(), set(), set(), set(), set()
    verdict = None

    def compare(label, own, printed, places=None):
        value = Decimal(printed)
        unit = Decimal(10) ** (-places if places is not None else value.as_tuple().exponent)
        delta = abs(own - value)
        if delta > unit / 2:
            raise ValueError(f"{label}: {own} differs from {printed}")
        counts[label] += 1
        worst[label] = max(worst[label], delta)

    def check(condition, msg):
        if not condition:
            raise ValueError(msg)

    def record(keys, key):
        check(key not in keys, f"duplicate record {key}")
        keys.add(key)

    def peak(l):
        return max((b for size, b in rows if size == l), key=lambda b: rows[l, b][5])

    lines = pi.read_text().splitlines()
    check(lines[0] == "# YM-N16 reduction: 20 blocks of 1000 sweeps per chain; jackknife errors",
          "unexpected blocking")
    check(lines[1].split() == "# L beta acc <|M|> U4 chi a_spatial a_temporal".split(),
          "unexpected table header")
    columns = [("acceptance", 0), ("absM", 1), ("se_absM", 2), ("U4", 3),
               ("se_U4", 4), ("chi", 5), ("se_chi", 6), ("spatial", 7), ("temporal", 9)]
    for line in lines[2:]:
        words = line.split()
        if words[0].isdigit():
            l, beta = int(words[0]), Decimal(words[1])
            obs = rows[l, beta]
            record(seen, (l, beta))
            for (label, i), token in zip(columns, line.replace("±", "").split()[2:], strict=True):
                compare(label, obs[i], token)
        elif words[0] == "S1":
            l = int(words[2].rstrip(":"))
            record(s1_seen, l)
            obs = rows[l, Decimal("0.600")]
            for label, own, token in [("S1_spatial", obs[7], words[4]),
                                      ("S1_temporal", obs[9], words[6]),
                                      ("I2/I1", reference, words[10].rstrip(":"))]:
                compare(label, own, token)
            check(words[8] == "I2/I1(0.6)" and words[-1] == "ok" and
                  max(abs(obs[i] - reference) for i in (7, 9)) <= Decimal("0.01"), line)
        elif words[0] in {"S2", "S3"}:
            test = words[0]
            record(ends_seen, test)
            b, sign, threshold = ("0.600", "<", "0.2") if test == "S2" else ("1.200", ">", "0.6")
            check(words[1:4] == ["U4(16,", b + ")", "="] and
                  words[5:] == [sign, threshold + ":", "ok"] and tests[test] == "PASS", line)
            compare(test, rows[16, Decimal(b)][3], words[4])
        elif words[0] == "crossing":
            m = re.fullmatch(r"crossing \((\d+), (\d+)\): beta_x = (\S+) ± (\S+) "
                             r"\(candidates \[(.*?)\]; chi\((\d+)\) largest at beta ([\d.]+)\); "
                             r"window \[([\d.]+), ([\d.]+)\]: (\w+)", line)
            check(m, line)
            a, b, x, se, cs, larger, pk, lo, hi, inside = m.groups()
            pair = int(a), int(b)
            record(roots_seen, pair)
            check(larger == b and (lo, hi) == ("0.70588", "1.01092")
                  and inside == "inside" and tests["C"] == "PASS", line)
            compare("crossing", roots[pair][0], x)
            compare("se_crossing", roots[pair][1], se)
            compare("selection_peak", peak(int(b)), pk)
            for own, token in zip(candidates[pair], cs.split(", "), strict=True):
                compare("candidate", own, token, places=4)
        elif words[:2] == ["chi", "max"]:
            l = int(words[3].rstrip(":"))
            record(peaks_seen, l)
            b = peak(l)
            compare("peak_chi", rows[l, b][5], words[4])
            compare("peak_beta", b, words[7])
        elif words[0] == "DECISION:":
            check(verdict is None and len(words) == 2, line)
            verdict = words[1]
        else:
            raise ValueError(f"unrecognized PI line: {line}")
    sizes = {8, 12, 16}
    check(len(rows) == 75 and seen == rows.keys(), "incomplete chain table")
    check(s1_seen == peaks_seen == sizes and ends_seen == {"S2", "S3"}, "incomplete checks")
    check(roots_seen == roots.keys() == {(8, 12), (12, 16)}, "incomplete crossings")
    check(verdict == tests["decision"] and tests["S1"] == "PASS", "decision mismatch")
    print("PI comparison at printed precision")
    print("field count max_absolute_difference_from_printed_value")
    for label in counts:
        print(label, counts[label], format(worst[label], "f"))
    print("chain_keys", len(seen), "matched")
    print("chain_numeric_fields", sum(counts[label] for label, _ in columns), "matched")
    print("C S1 S2 S3 matched")
    print("decision", verdict, "matched")
    print("PI plaquette standard errors absent (150 independent errors in registered.txt)")


if __name__ == "__main__":
    audit(Path(sys.argv[1]), Path(sys.argv[2]))
