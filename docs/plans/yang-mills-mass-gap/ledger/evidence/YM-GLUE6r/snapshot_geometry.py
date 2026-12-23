#!/usr/bin/env python3
"""Held-out GLUE6r collar geometry for a single terminal gauge diagnostic."""
import csv
import json
from pathlib import Path
import argparse

from geometry import active, construct, move, neighbors, staples

ROUNDS, MU, PARITY = 1, 3, 1


def endpoints(link):
    return link[:4], move(link[:4], link[4], 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    root, _, _, forward = construct(ROUNDS, MU, PARITY)
    free = {v for link in forward[-1] for v in endpoints(link)}
    collar = {e for v in free for mu in range(4)
              for e in ((*v, mu), (*move(v, mu, -1), mu))}
    assert forward[-1] <= collar
    # Same exact forward sets as primary, with all terminal collar
    # links additionally retained in the backward dependency closure.
    needed = set(collar)
    events = [None]*8
    for s in reversed(range(8)):
        needed.update(forward[s+1])
        event = {e for e in needed if active(e, s)}
        events[s] = event
        dep = {e for link in event for e in neighbors(link)}
        assert not any(active(e, s) for e in dep)
        needed = (needed-event) | dep
    links = set(needed) | collar | {root}
    for event in events:
        links.update(event)
        links.update(e for l in event for e in neighbors(l))
    for f in forward:
        links.update(f)
    links = sorted(links)
    ids = {e: i for i, e in enumerate(links)}
    vertices = sorted({v for e in collar for v in endpoints(e)})
    vertex_id = {v: i for i, v in enumerate(vertices)}
    args.output.mkdir(exist_ok=False)
    with (args.output/"geometry.txt").open("x") as out:
        print("GLUE6R1", ROUNDS, MU, PARITY, len(links), ids[root], file=out)
        for i, e in enumerate(links):
            print(i, *e, file=out)
        for s, event in enumerate(events):
            m, p = divmod(s, 2)
            print("STAGE", s+1, m, p, len(event), len(forward[s+1]), file=out)
            for e in sorted(event):
                print(ids[e], *(ids[k] for path in staples(e) for k in path), file=out)
            print("FORWARD", *(ids[e] for e in sorted(forward[s+1])), file=out)
        print("END", file=out)
    with (args.output/"collar.txt").open("x") as out:
        print("GLUE6R_COLLAR1", len(collar), len(vertices), file=out)
        for e in sorted(collar):
            a, b = endpoints(e)
            print(ids[e], vertex_id[a], vertex_id[b], file=out)
        print("END", file=out)
    with (args.output/"vertices.csv").open("x", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(("vertex", "x0", "x1", "x2", "x3", "gauge_free"))
        for i, v in enumerate(vertices):
            writer.writerow((i, *v, int(v in free)))
    coordinates = [v for e in links for v in endpoints(e)]
    lo = [min(v[i] for v in coordinates) for i in range(4)]
    hi = [max(v[i] for v in coordinates) for i in range(4)]
    with (args.output/"geometry.json").open("x") as out:
        json.dump({"schema": "GLUE6R_COLLAR1", "rounds": ROUNDS, "mu": MU, "parity": PARITY,
                   "links": len(links), "root_id": ids[root], "initial_link": list(root),
                   "event_counts": [len(e) for e in events],
                   "forward_counts": [len(f) for f in forward],
                   "collar_links": len(collar), "vertices": len(vertices), "free_vertices": len(free),
                   "endpoint_min": lo, "endpoint_max": hi,
                   "even_period_min": [2*((hi[i]-lo[i]+2)//2) for i in range(4)]},
                  out, indent=2, sort_keys=True)
        out.write("\n")


if __name__ == "__main__":
    main()
