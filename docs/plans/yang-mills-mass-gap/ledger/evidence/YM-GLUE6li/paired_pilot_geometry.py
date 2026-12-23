#!/usr/bin/env python3
"""Exact compact C+I mask geometry for GLUE6li, no physical data."""
import argparse
import csv
import itertools as it
import json
from pathlib import Path

D = 4
H = (2, -1, 0, 0)
B = (1, 0, 0, 0)
C_CELL = (0, 0, 0, 0)
Y_CELL = (1, -1, 0, 0)


def move(anchor, direction, sign):
    return tuple(v + (sign if i == direction else 0) for i, v in enumerate(anchor))


def cell_links(cell):
    for offset in it.product((0, 1), repeat=D):
        anchor = tuple(2*c+o for c, o in zip(cell, offset, strict=True))
        for direction in range(D):
            yield (*anchor, direction)


def kind(link):
    t, x, u, v, _ = link
    cell = tuple(a//2 for a in (t, x, u, v))
    if cell == C_CELL:
        return "free"
    if cell == Y_CELL:
        return "shell0" if t == 3 or x == -2 else "free"
    if all(-1 <= c <= 1 for c in cell):
        return "z"
    raise ValueError("link outside registered buffer " + str(link))


def staples(link):
    anchor, mu = link[:4], link[4]
    for nu in range(D):
        if nu == mu:
            continue
        z = move(anchor, nu, -1)
        yield ((*anchor, nu), (*move(anchor, nu, 1), mu), (*move(anchor, mu, 1), nu))
        yield ((*z, nu), (*z, mu), (*move(z, mu, 1), nu))


def plaquette(base, i, j):
    return ((*base, i), (*move(base, i, 1), j),
            (*move(base, j, 1), i), (*base, j))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    all_links = sorted(link for cell in it.product(range(-1, 2), repeat=D) for link in cell_links(cell))
    free = [link for link in all_links if kind(link) == "free"]
    assert len(free) == 80
    assert sum(kind(link) == "shell0" for link in all_links) == 48
    assert sum(kind(link) == "z" for link in all_links) == 5056
    active_anchors = {link[:4] for link in free}
    squares = []
    for i, j in it.combinations(range(D), 2):
        bases = active_anchors | {move(x, i, -1) for x in active_anchors} | {
            move(x, j, -1) for x in active_anchors}
        for base in bases:
            square = plaquette(base, i, j)
            assert any(kind(edge) == "free" for edge in square)
            squares.append((base, i, j, square))
    squares.sort()
    assert len(squares) == 248
    links = sorted(set(free) | {edge for target in free for path in staples(target) for edge in path})
    ids = {link: i for i, link in enumerate(links)}
    assert {edge for _, _, _, square in squares for edge in square} == set(links)
    d_id = ids[(*B, 0)]
    v_id = ids[(*move(H, 0, 1), 1)]
    assert kind(links[d_id]) == "free" and kind(links[v_id]) == "shell0"
    classes = [[link for link in free if link[4] == mu and sum(link[:4]) % 2 == par]
               for mu in range(D) for par in range(2)]
    codes = {"free": 0, "z": 1, "shell0": 2}
    args.output.mkdir(exist_ok=False)
    with (args.output/"geometry.txt").open("x") as out:
        print("GLUE6LI1", len(links), len(free), len(squares), d_id, v_id, file=out)
        for index, link in enumerate(links):
            print(index, *link, codes[kind(link)], file=out)
        for stage, selected in enumerate(classes):
            mu, par = divmod(stage, 2)
            print("STAGE", stage, mu, par, len(selected), file=out)
            for link in selected:
                deps = tuple(edge for path in staples(link) for edge in path)
                assert all(not (edge[4] == mu and sum(edge[:4]) % 2 == par) for edge in deps)
                print(ids[link], *(ids[edge] for edge in deps), file=out)
        print("PLAQUETTES", len(squares), file=out)
        for base, i, j, square in squares:
            print(*base, i, j, *(ids[edge] for edge in square), file=out)
        print("END", file=out)
    with (args.output/"pin_keys.csv").open("x", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(("kind", "t", "x", "u", "v", "dir"))
        for k in ("z", "shell0"):
            writer.writerows((k, *link) for link in all_links if kind(link) == k)
    with (args.output/"geometry.json").open("x") as out:
        json.dump({"schema": "GLUE6LI1", "state_links": len(links), "free_links": len(free),
                   "compact_pins": sum(kind(link) == "z" for link in links),
                   "compact_shell": sum(kind(link) == "shell0" for link in links),
                   "full_pins": 5056, "full_shell": 48, "plaquettes": len(squares),
                   "class_counts": [len(c) for c in classes],
                   "D_id": d_id, "V_id": v_id,
                   "D_key": [*B, 0], "V_key": [*move(H, 0, 1), 1]}, out,
                  indent=2, sort_keys=True)
        out.write("\n")


if __name__ == "__main__":
    main()
