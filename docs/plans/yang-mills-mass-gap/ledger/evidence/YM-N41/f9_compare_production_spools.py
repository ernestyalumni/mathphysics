"""Independent exact comparison of sealed GPU batches and CPU replay residues."""
from fractions import Fraction
import json
from pathlib import Path
import sys

from compare_center_pair_pilot import digest, label_groups, keys
from f9_full_cpu_replay import (
    combined_inventory, verify_campaign, prime_directory, COMBINED_SHA, PAIR_SHA,
    F6_SHA, E2C_SHA, BIN_SHA, PILOT_RAW_SHA, NUM_SLOTS, NBYTES, write_json,
)
from f9_independent_combined_crt import verified_files

SCHEMA = "N41F9-combined-unscaled-pairs-v1"
PRIMARY_SOURCE = "ca621938600ecc2e13641592c105b3e483e94e0a"
PILOT_COMPARISON = "822ab25ad8c186502f56374206f33c24629d131cac78f06ee8e3703d4536116c"


def require(flag, message):
    if not flag:
        raise ValueError(message)


def sealed(path, seal):
    require(digest(path) == seal, "external input seal")
    return json.loads(path.read_text())


def inventory(primary, inv_sha, expected_budget, primes, primary_budget_sha,
              map_manifest_sha, source_seal_path, source_seal_sha):
    inv = sealed(primary / "inventory.json", inv_sha)
    source = sealed(source_seal_path, source_seal_sha)
    expected = {
        "schema": SCHEMA,
        "primes": primes,
        "prime_count": 54,
        "batch_size": 4,
        "entries_per_prime": NUM_SLOTS,
        "raw_bytes_per_prime": NBYTES,
        "total_raw_bytes": 54*NBYTES,
        "F6_manifest_sha256": F6_SHA,
        "E2c_manifest_sha256": E2C_SHA,
        "pair_preflight_sha256": PAIR_SHA,
        "combined_receipt_sha256": primary_budget_sha,
        "projection_map_manifest_sha256": map_manifest_sha,
        "source_commit": PRIMARY_SOURCE,
        "source_seal_sha256": source_seal_sha,
        "library_sha256": source["library_sha256"],
        "pilot_prime": primes[0],
        "pilot_binary_sha256": PILOT_RAW_SHA,
        "pilot_prime_in_combined": True,
        "slot_order": "M,R0,center;Z,U,V,U0,V0,R,left_center_flat,right_center_flat",
        "binary_encoding": "little-endian uint32 re,im; unscaled residues",
    }
    require(all(inv.get(k) == v for k,v in expected.items()), "GPU inventory metadata")
    require(source["commit"] == PRIMARY_SOURCE and source["all_gates_passed"] is True
            and source["pilot_comparison_receipt_sha256"] == PILOT_COMPARISON,
            "GPU source and pilot gates")
    numerics = {
        "prime_product": expected_budget["inventories"]["combined"]["prime_product"],
        "reduced_clearing": expected_budget["D_red"],
        "reduced_scaled_bound": expected_budget["B_red"],
        "fourier_clearing": expected_budget["D_F"],
        "fourier_scaled_bound": expected_budget["B_F"],
        "prime_exclusion_lcm": expected_budget["prime_exclusion_lcm"],
    }
    require(all(int(inv[k]) == int(v) for k,v in numerics.items()), "GPU exact budget")
    for k, source_k in (("reduced_scalar_clearings", "scalar_clearings"),
                        ("reduced_raw_component_bounds", "raw_component_bounds")):
        require({n:Fraction(v) for n,v in inv[k].items()} ==
                {n:Fraction(v) for n,v in expected_budget[source_k].items()},
                "GPU per-moment budget")
    return inv


def compare_bytes(p, cpu, gpu, label_order):
    count = 0
    with cpu.open("rb") as c, gpu.open("rb") as g:
        while True:
            left,right = c.read(32768),g.read(32768)
            if left != right:
                first = next((j for j,(a,b) in enumerate(zip(left,right)) if a != b),
                             min(len(left),len(right)))
                slot = (count + first)//8
                raise ValueError(f"prime {p} differs at slot {slot}: {label_order[slot]}")
            if not left:
                break
            count += len(left)
    require(count == NBYTES, "binary comparison byte extent")


def compare_batch(primary, cpu_root, inv_sha, primes, b, label_order):
    start, stop = 4*b, min(54, 4*(b+1))
    require(0 <= b < 14, "batch index")
    batch_path = primary / "batches" / f"{b:06d}.json"
    batch = json.loads(batch_path.read_text())
    expected = {"schema": SCHEMA, "inventory_sha256": inv_sha,
                "batch_index": b, "start": start, "stop": stop}
    require(all(batch.get(k) == v for k,v in expected.items())
            and set(batch["prime_manifest_sha256"]) == {str(i) for i in range(start, stop)},
            "GPU batch manifest coverage")
    entries = []
    for i in range(start, stop):
        p = primes[i]
        gpu_dir = prime_directory(primary,i,p)
        gm = sealed(gpu_dir/"manifest.json",batch["prime_manifest_sha256"][str(i)])
        want = {"schema": SCHEMA,"inventory_sha256": inv_sha,
                "index": i,"prime": p,"entries": NUM_SLOTS,"binary_bytes": NBYTES,
                "means": 99,"zero_means_checked": 531,"pair_entries_per_moment": 96068,
                "transpose_check": True,"imaginary_zero_check": True,"charge_sector_calls": 1015}
        require(all(gm.get(k)==v for k,v in want.items()),"GPU prime metadata")
        cpu_dir = prime_directory(cpu_root,i,p)
        cm = json.loads((cpu_dir/"manifest.json").read_text())
        want = {"index":i,"prime":p,"combined_preflight_sha256":COMBINED_SHA,
                "binary_sha256":BIN_SHA,"status":0,"bytes":NBYTES}
        require(all(cm.get(k)==v for k,v in want.items()),"CPU prime metadata")
        cpu_path = cpu_dir/"canonical"/"raw.bin"
        cpu_receipt = sealed(cpu_dir/"canonical"/"receipt.json",cm["canonical_receipt_sha256"])
        require(cpu_receipt["logical_slots"]==NUM_SLOTS
                and cpu_receipt["exact_sample_slots"]==344
                and cpu_receipt["imaginary_zero"] is True
                and cpu_receipt["symmetry_groups"]==35
                and cpu_receipt["raw_sha256"]==cm["raw_sha256"], "CPU canonical receipt")
        gpu_path = gpu_dir/"residues.bin"
        compare_bytes(p,cpu_path,gpu_path,label_order)
        require(digest(gpu_path)==gm["binary_sha256"]==cm["raw_sha256"]==digest(cpu_path),
                "GPU/CPU binary seals")
        entries.append({"index":i,"prime":p,"binary_sha256":cm["raw_sha256"],
                        "CPU_manifest_sha256":digest(cpu_dir/"manifest.json"),
                        "GPU_manifest_sha256":batch["prime_manifest_sha256"][str(i)]})
    return {"batch":b,"GPU_batch_sha256":digest(batch_path),"entries":entries}


def main(primary, inv_sha, cpu_root, budget_path, primary_budget_sha,
         map_manifest_sha, source_path, source_sha, batch, output):
    budget, primes = combined_inventory(budget_path)
    verify_campaign(cpu_root,primes)
    inventory(primary,inv_sha,budget,primes,primary_budget_sha,map_manifest_sha,source_path,source_sha)
    _, groups=label_groups()
    label_order=tuple(keys(groups))
    require(len(label_order)==NUM_SLOTS,"slot metadata")
    if batch=="all":
        verified_files(cpu_root,primes)
        batches=range(14)
    else:
        batches=(int(batch),)
    receipts=[compare_batch(primary,cpu_root,inv_sha,primes,b,label_order) for b in batches]
    count=sum(len(r["entries"]) for r in receipts)
    write_json(output,{"GPU_inventory_sha256":inv_sha,"CPU_budget_sha256":COMBINED_SHA,
                       "CPU_GPU_binary_match_count":count,"matched_slots":count*NUM_SLOTS,
                       "matched_bytes":count*NBYTES,"batches":receipts})
    print(f"PASS {count} complete GPU/CPU prime binaries, {count*NUM_SLOTS} exact logical slots")


if __name__=="__main__":
    if len(sys.argv)!=11:
        sys.exit("usage: f9_compare_production_spools.py GPU_ROOT GPU_INVENTORY_SHA CPU_ROOT CPU_BUDGET GPU_BUDGET_SHA MAP_MANIFEST_SHA SOURCE_SEAL SOURCE_SHA BATCH_OR_all NEW_RECEIPT")
    _,gpu,inv,cpu,budget,gpu_budget,map_manifest,source,source_sha,batch,out=sys.argv
    main(Path(gpu),inv,Path(cpu),Path(budget),gpu_budget,map_manifest,Path(source),
         source_sha,batch,Path(out))
