"""Qwen-generated signed per-cube formulas, pre-data aggregation repairs."""
import math


def calculate(rows):
    """One observable; rows are (observed, [(weight,F1,F2,G1,G2), ...])."""
    per_config = []
    keys = ("lower", "upper", "gap", "old", "change1", "change2")
    for O, cubes in rows:
        terms = []
        for w, F1, F2, G1, G2 in cubes:
            # These six formulas are the local model's independent output.
            lower = w * (F1 - F2) ** 2 / 2.0
            upper = w * (O - G1) * (O - G2)
            gap = upper - lower
            old = w * ((O - F1) ** 2 + (O - F2) ** 2) / 4.0
            change1 = w * (F1 - O)
            change2 = w * (F2 - O)
            terms.append((lower, upper, gap, old, change1, change2))
        assert terms
        per_config.append(tuple(math.fsum(col)/len(terms) for col in zip(*terms)))
    N = len(rows)
    assert N >= 2
    B = min(25,N)

    def summarize(indices):
        count = len(indices)
        result = {
            key: math.fsum(per_config[i][j] for i in indices)/count
            for j,key in enumerate(keys)
        }
        average = math.fsum(rows[i][0] for i in indices)/count
        variance = (math.fsum((rows[i][0]-average)**2 for i in indices)/(count-1)
                    if count>=2 else None)
        result["variance"] = variance
        for key in keys[:4]:
            result[key+"_ratio"] = result[key]/variance if variance and variance>0 else None
        return result

    result = summarize(list(range(N)))
    reps = [summarize([i for i in range(N) if B*i//N != b]) for b in range(B)]
    se = {}
    for key in result:
        vals = [rep[key] for rep in reps]
        if any(v is None for v in vals):
            se[key] = None
        else:
            avg = math.fsum(vals)/B
            se[key] = math.sqrt((B-1)/B * math.fsum((v-avg)**2 for v in vals))
    return {"mean":result, "se":se}
