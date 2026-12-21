"""Prospective pure bookkeeping checks for staged F11 replay merging."""
from copy import deepcopy
from hashlib import sha256
from f11_merge_receipts import CHARTS, MAP_SHA, HELDOUT_SHA, merge, outcomes


def receipt(chart,key,tag,root=None):
    if root is None:
        root={"status":"PASS","P":1,"U":0,"minimum_control":"1/7","upper_witness":None}
    group={chart:{key:{"status":root["status"],"roots":[dict(root) for _ in range(12)]}}}
    targets,allocations,_=outcomes(group)
    data={"fourier_sha256":"a"*64,"conversion_sha256":MAP_SHA,
          "heldout_moments_sha256":HELDOUT_SHA,
          "chart_results":group,"whole_domain_targets":targets,
          "allocation_status":allocations}
    return sha256(tag.encode("ascii")).hexdigest(),data


def must_reject(items,label):
    try:
        merge(items)
    except ValueError:
        return
    raise ValueError(f"accepted invalid fixture {label}")


def main():
    stages=[receipt(chart,f"combined/{target}",chart+target)
            for chart in CHARTS for target in ("u","ell","S")]
    result=merge(stages)
    if result["allocation_status"]["combined"]!="PASS":
        raise ValueError("complete three-target cover should pass")
    for target in ("u","ell","S"):
        count=result["coverage_counts"][f"combined/{target}"]
        if count["passed_roots"]!=96 or count["charts"]!=8:
            raise ValueError("wrong complete coverage count")
    partial=merge(stages[:-1])
    if partial["allocation_status"]["combined"]!="UNRESOLVED":
        raise ValueError("partial chart mistaken for full cover")
    failed=receipt(CHARTS[-1],"combined/S","negative",
                   {"status":"FAIL","P":0,"U":1,
                    "minimum_control":None,"upper_witness":"-1/10"})
    if merge(stages[:-1]+[failed])["allocation_status"]["combined"]!="FAIL":
        raise ValueError("strict witness not retained")
    must_reject(stages+[stages[0]],"duplicate receipt")
    must_reject(stages+[receipt(CHARTS[0],"combined/u","changed digest")],"duplicate chart/target")
    wrong=deepcopy(stages)
    wrong[0][1]["fourier_sha256"]="b"*64
    must_reject(wrong,"Fourier mismatch")
    wrong=deepcopy(stages)
    wrong[0][1]["chart_results"][CHARTS[0]]["combined/u"]["roots"].pop()
    must_reject(wrong,"partial root")
    wrong=deepcopy(stages)
    wrong[0][1]["heldout_moments_sha256"]="c"*64
    must_reject(wrong,"held-out gate mismatch")
    print("PASS 96 roots per combined target; partial and witness outcomes; five invalid stages rejected")


if __name__ == "__main__":
    main()
