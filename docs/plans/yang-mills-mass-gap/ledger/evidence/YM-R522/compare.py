"""Collect every R522 case and preserve failed numerical decisions."""

import argparse
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case_directory", type=Path)
    args = parser.parse_args()

    rows = []
    for index, denominator in enumerate((0, 64, 32, 16)):
        path = args.case_directory / f"c{index}.json"
        case = json.loads(path.read_text())
        if (case["case"], case["denominator"]) != (index, denominator):
            raise ValueError("case identity mismatch")
        if len(case["gauges"]) != 2 or any(len(g["controls"]) != 7 for g in case["gauges"]):
            raise ValueError("incomplete gauge or control receipt")
        rows.append(case)

    gauges = [g for case in rows for g in case["gauges"]]
    controls = [control for gauge in gauges for control in gauge["controls"]]
    failures = [
        {"case": case["case"], "gauge": index, "gate": name}
        for case in rows for index, gauge in enumerate(case["gauges"])
        for name, passed in gauge["gates"].items() if not passed
    ]
    failures.extend({"case": case["case"], "gate": "gauge_transport"}
                    for case in rows if not case["transport"]["passed"])
    summary = {
        "gauges": len(gauges),
        "controls": len(controls),
        "directional_gradients_audited": len(gauges) * 2 * 12 * 3,
        "max_finite_difference_error": max(g["finite_difference_error"] for g in gauges),
        "max_gauge_field_error": max(c["transport"]["field_error"] for c in rows),
        "max_gauge_gradient_error": max(c["transport"]["gradient_error"] for c in rows),
        "sampled_ratio_range": [min(c["ratio"] for c in controls),
                                max(c["ratio"] for c in controls)],
        "failures": failures,
    }
    print(json.dumps({"summary": summary, "cases": rows}, indent=2))


if __name__ == "__main__":
    main()
