"""N41 B0: exact connected double-corner physical ranks."""
import csv
from itertools import product
import sys

EDGES = ((0, 1), (0, 2), (0, 3), (0, 4), (0, 5),
         (1, 2), (1, 3), (2, 3), (1, 4), (1, 5), (4, 5))
INDEX = {edge: i for i, edge in enumerate(EDGES)}
CAPS = (0, 1, 2)
OUTER_VERTICES = (2, 3, 4, 5)
THETA_ZERO = ((0, 3), (0, 5), (1, 3), (2, 3), (1, 5), (4, 5))
CONTROL_ZERO = ((0, 1), (2, 3), (4, 5))


def coupling(a, b):
    return range(abs(a-b), a+b+1, 2)


def admissible(a, b, c):
    return c in coupling(a, b)


def endpoint_channels(labels, vertex):
    shared = labels[INDEX[(0, 1)]]
    pair_a = (labels[INDEX[(vertex, 2)]],
              labels[INDEX[(vertex, 3)]])
    pair_b = (labels[INDEX[(vertex, 4)]],
              labels[INDEX[(vertex, 5)]])
    return tuple((a, b)
                 for a in coupling(*pair_a)
                 for b in coupling(*pair_b)
                 if admissible(a, b, shared))


def trivalent_mask(labels):
    mask = 0
    for shift, vertex in enumerate(OUTER_VERTICES):
        local = [n for n, e in zip(labels, EDGES) if vertex in e]
        if len(local) != 3:
            raise ValueError("expected trivalent vertex")
        if admissible(*local):
            mask |= 1 << shift
    return mask


def encode(channels):
    return ";".join(f"{a},{b}" for a, b in channels)


def channel_mutation(channels, cap):
    return sum(a <= cap and b <= cap for a, b in channels)


def is_theta(labels):
    return all(labels[INDEX[e]] == 0 for e in THETA_ZERO)


def is_control(labels, cap):
    return all(n == (0 if e in CONTROL_ZERO else cap)
               for n, e in zip(labels, EDGES))


def run_cap(cap, writer):
    total = 0
    admissibles = 0
    rank = 0
    mutation_rank = 0
    theta_labels = 0
    theta_rank = 0
    max_fusion0 = 0
    max_fusion1 = 0
    control_rank = None
    control_mutation = None
    consistent = True
    for labels in product(range(cap+1), repeat=len(EDGES)):
        mask = trivalent_mask(labels)
        channels0 = endpoint_channels(labels, 0)
        channels1 = endpoint_channels(labels, 1)
        local_rank = len(channels0)*len(channels1) if mask == 15 else 0
        local_mutation = (channel_mutation(channels0, cap)
                          * channel_mutation(channels1, cap)
                          if mask == 15 else 0)
        writer.writerow((cap, "".join(map(str, labels)), mask,
                         len(channels0), len(channels1), local_rank,
                         encode(channels0), encode(channels1), local_mutation))
        total += 1
        rank += local_rank
        mutation_rank += local_mutation
        consistent &= 0 <= local_mutation <= local_rank <= (cap+1)**4
        if local_rank:
            admissibles += 1
            max_fusion0 = max(max_fusion0, *(n for pair in channels0 for n in pair))
            max_fusion1 = max(max_fusion1, *(n for pair in channels1 for n in pair))
            if is_theta(labels):
                theta_labels += 1
                theta_rank += local_rank
        if is_control(labels, cap):
            if control_rank is not None:
                raise ValueError("duplicate control label")
            control_rank = local_rank
            control_mutation = local_mutation
    summary = (cap, total, admissibles, rank, mutation_rank,
               theta_labels, theta_rank, max_fusion0, max_fusion1,
               control_rank, control_mutation)
    consistent &= total == (cap+1)**11
    consistent &= control_rank == (cap+1)**2
    consistent &= control_mutation == (cap//2+1)**2
    consistent &= max_fusion0 == max_fusion1 == 2*cap
    consistent &= theta_labels == theta_rank == (1, 4, 11)[cap]
    if cap == 0:
        consistent &= rank == admissibles == 1
    else:
        consistent &= mutation_rank < rank
    return summary, consistent


def run(labels_fp, summary_fp):
    labels_writer = csv.writer(labels_fp)
    labels_writer.writerow(("cap", "labels", "trivalent_mask", "M0", "M1",
                            "rank", "channels0", "channels1", "mutation_rank"))
    summary_writer = csv.writer(summary_fp)
    summary_writer.writerow(("cap", "label_rows", "admissible_labels", "rank",
                             "mutation_rank", "theta_labels", "theta_rank",
                             "max_fusion0", "max_fusion1", "control_rank",
                             "control_mutation"))
    passed = True
    previous = None
    for cap in CAPS:
        summary, consistent = run_cap(cap, labels_writer)
        summary_writer.writerow(summary)
        labels_fp.flush()
        summary_fp.flush()
        passed &= consistent
        if previous is not None:
            passed &= previous[2] < summary[2]
            passed &= previous[3] < summary[3]
        previous = summary
    return passed


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: rank_only.py LABEL_CSV SUMMARY_CSV")
    with open(sys.argv[1], "x", newline="") as labels_fp:
        with open(sys.argv[2], "x", newline="") as summary_fp:
            passed = run(labels_fp, summary_fp)
    sys.exit(0 if passed else 1)
