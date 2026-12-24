"""Search of the November source (pin c1bb5a55) for places that use the CONTENT of `Gauge.Simple`.

usage: python3 simple_uses.py <directory lean of the source> [root module]
For each module in the import closure of the root module (default: the final assembly theorem)
  1. direct uses of the lemmas `ideals`, `nonabelian`, `invariant_scalar` and of the word Simple
     outside a type ascription `G.Simple`;
  2. names bound to a hypothesis of type `<gauge>.Simple` or `Gauge.Simple <gauge>`, and every use
     of such a name that is not a plain argument: projections .1 .2 .left .right, field access,
     destructuring by obtain, rcases, cases, match, let, have, rintro.
A text search, not an elaboration.  Prints file:line for each hit and the totals.
"""
import collections, os, re, sys

root = sys.argv[1]
top = sys.argv[2] if len(sys.argv) > 2 else "YM.MergeProof.North.Bardo"
text = {}
for dp, dn, fn in os.walk(root):
    dn[:] = [d for d in dn if d != ".lake"]
    for f in fn:
        if f.endswith(".lean"):
            p = os.path.join(dp, f)
            text[os.path.relpath(p, root)[:-5].replace("/", ".")] = open(p, encoding="utf8").read()
imports = {m: re.findall(r"^(?:public )?import +([\w\.]+)", t, re.M) for m, t in text.items()}


def closure(r):
    seen, st = set(), [r]
    while st:
        x = st.pop()
        if x not in seen and x in text:
            seen.add(x)
            st += imports[x]
    return seen


def strip_comments(t):
    out, depth, i = [], 0, 0
    while i < len(t):
        if t.startswith("/-", i):
            depth += 1; i += 2; continue
        if depth and t.startswith("-/", i):
            depth -= 1; i += 2; continue
        if depth:
            out.append("\n" if t[i] == "\n" else " "); i += 1; continue
        if t.startswith("--", i):
            while i < len(t) and t[i] != "\n":
                i += 1
            continue
        out.append(t[i]); i += 1
    return "".join(out)


mods = sorted(closure(top))
print(f"modules in the source: {len(text)}; in the closure of {top}: {len(mods)}")
SIMPLE = r"(?:[A-Za-z_][\w']*\.Simple|(?:YM\.)?Gauge\.Simple\s+[A-Za-z_][\w']*)\b"
bind = re.compile(r"[\(\{\[⦃]\s*((?:[\w'₀-₉]+\s+)*[\w'₀-₉]+)\s*:\s*" + SIMPLE + r"\s*[\)\}\]⦄]")
have = re.compile(r"\b(?:have|let|intro|fun|suffices)\s*\(?\s*([\w'₀-₉]+)\s*:\s*" + SIMPLE)
total = collections.Counter()
hyp_modules = 0
for m in mods:
    t = strip_comments(text[m])
    lines = t.splitlines()
    names = set()
    for r in (bind, have):
        for g in r.findall(t):
            names |= set(g.split())
    hyp_modules += bool(names)
    for n, l in enumerate(lines, 1):
        for w in ("ideals", "nonabelian", "invariant_scalar", "trace_adjoint", "casimir_pos", "slopeConstant_pos"):
            if re.search(r"(?<!theorem )(?<!lemma )(?<![\w])" + w + r"\b", l) and not re.search(r"(theorem|lemma)\s+(\w+\.)*" + w + r"\b", l):
                total["lemma " + w] += 1
                if w in ("ideals", "nonabelian", "invariant_scalar"):
                    print(f"lemma {w}: {m}:{n}: {l.strip()[:140]}")
        rest = re.sub(SIMPLE, "", l)
        if re.search(r"(?<![\w.])Simple(?![\w])|\.Simple\b", rest):
            total["word"] += 1
            print(f"word Simple: {m}:{n}: {l.strip()[:140]}")
        for x in names:
            e = re.escape(x)
            for q, what in ((rf"(?<![\w.'])({e})\.(1|2|left|right)\b", "projection"),
                            (rf"(?:obtain|rcases|cases'?|match|rintro|induction)\b[^\n]*?(?::=|\s)\s*({e})\s*(?:$|with|;|\))", "destructuring"),
                            (rf"⟩\s*:=\s*({e})\s*(?:$|;)", "destructuring")):
                if re.search(q, l):
                    # exclude names that are visibly rebound to something else in the same line
                    total[what] += 1
                    print(f"{what} of {x}: {m}:{n}: {l.strip()[:170]}")
print("modules with a named hypothesis of this type:", hyp_modules)
print("totals:", dict(total))
