#!/usr/bin/env python3
"""Exact forward mismatch and backward staple dependency closure on Z^4."""
import argparse
import json
from pathlib import Path

D = 4


def move(x, mu, sign):
    return tuple(a + (sign if i == mu else 0) for i, a in enumerate(x))


def active(link, stage):
    mu, parity = divmod(stage % 8, 2)
    return link[4] == mu and sum(link[:4]) % 2 == parity


def staples(link):
    x, mu = link[:4], link[4]
    paths = []
    for nu in range(D):
        if nu == mu:
            continue
        z = move(x, nu, -1)
        paths.extend([
            ((*x, nu), (*move(x, nu, 1), mu), (*move(x, mu, 1), nu)),
            ((*z, nu), (*z, mu), (*move(z, mu, 1), nu)),
        ])
    return tuple(paths)


def neighbors(link):
    return {e for path in staples(link) for e in path}


def construct(rounds, mu, parity):
    root = (parity, 0, 0, 0, mu)
    forward = [{root}]
    for stage in range(8*rounds):
        old = forward[-1]
        updated = {e for link in old for e in neighbors(link) if active(e, stage)}
        forward.append({e for e in old if not active(e, stage)} | updated)

    events = [None]*(8*rounds)
    needed = set()
    for stage in reversed(range(8*rounds)):
        needed.update(forward[stage+1])
        event = {e for e in needed if active(e, stage)}
        events[stage] = event
        dependencies = {e for link in event for e in neighbors(link)}
        assert not any(active(e, stage) for e in dependencies)
        needed = (needed - event) | dependencies
    needed.update(forward[0])
    links = set(needed)
    for event in events:
        links.update(event)
        links.update(e for link in event for e in neighbors(link))
    for subset in forward:
        links.update(subset)
    return root, sorted(links), events, forward


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("rounds", type=int, choices=(1, 2))
    p.add_argument("mu", type=int, choices=range(4))
    p.add_argument("parity", type=int, choices=(0, 1))
    p.add_argument("output", type=Path)
    args = p.parse_args()
    root, links, events, forward = construct(args.rounds, args.mu, args.parity)
    ids = {link: i for i, link in enumerate(links)}
    endpoints = [e[:4] for e in links] + [move(e[:4], e[4], 1) for e in links]
    lo = [min(x[i] for x in endpoints) for i in range(D)]
    hi = [max(x[i] for x in endpoints) for i in range(D)]
    # Period strictly larger than coordinate diameter; even in each direction
    # to preserve the checkerboard classes. Includes every endpoint.
    period = [2*((hi[i]-lo[i]+2)//2) for i in range(D)]
    args.output.mkdir(exist_ok=False)
    with (args.output/"geometry.txt").open("x") as out:
        print("GLUE6R1", args.rounds, args.mu, args.parity, len(links), ids[root], file=out)
        for i, e in enumerate(links):
            print(i, *e, file=out)
        for stage, event in enumerate(events):
            m, p = divmod(stage % 8, 2)
            print("STAGE", stage+1, m, p, len(event), len(forward[stage+1]), file=out)
            for e in sorted(event):
                print(ids[e], *(ids[k] for path in staples(e) for k in path), file=out)
            print("FORWARD", *(ids[e] for e in sorted(forward[stage+1])), file=out)
        print("END", file=out)
    receipt = {"schema": "GLUE6R1", "rounds": args.rounds, "mu": args.mu, "parity": args.parity,
               "links": len(links), "root_id": ids[root], "initial_link": list(root),
               "event_counts": [len(e) for e in events],
               "forward_counts": [len(f) for f in forward],
               "endpoint_min": lo, "endpoint_max": hi, "even_period_min": period}
    with (args.output/"geometry.json").open("x") as out:
        json.dump(receipt, out, indent=2, sort_keys=True)
        out.write("\n")


if __name__ == "__main__":
    main()
