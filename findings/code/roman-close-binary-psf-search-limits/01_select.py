import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1"); os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
# Step 1: exposure selection per frozen RULES (2026-12-12). Deterministic, no star stats.
import csv, json
from collections import defaultdict, Counter

PLAN = [("1054", "F146", 8, "2026-09-29"), ("1018", "F146", 6, None),
        ("1055", "F146", 6, None), ("1049", "F062", 8, None), ("1049", "F158", 8, None)]

def main():
    out = []
    report = {}
    for prog, filt, nwant, datemin in PLAN:
        rows = list(csv.DictReader(open(f"data/index/exposures_{prog}.csv")))
        rows = [r for r in rows if r["filt"] == filt and r["quality"] == "OK"]
        if datemin:
            rows = [r for r in rows if r["start"] >= datemin]
        if prog == "1049":  # amendment 2026-12-12 (RULES.md): mosaic, take all
            chosen = sorted(rows, key=lambda r: r["start"])
            for r in chosen:
                out.append(dict(prog=prog, filt=filt, exp=r["exp"], start=r["start"],
                                target_ra=r["target_ra"], target_dec=r["target_dec"],
                                roll_ref=r["roll_ref"], exptime=r["exptime"]))
            report[f"{prog}_{filt}"] = {"n_ok": len(rows), "chosen": [r["exp"] for r in chosen],
                                        "chosen_starts": [r["start"] for r in chosen]}
            print(prog, filt, "MOSAIC all exposures:", len(chosen))
            continue
        groups = defaultdict(list)
        for r in rows:
            key = (round(float(r["target_ra"]), 3), round(float(r["target_dec"]), 3))
            groups[key].append(r)
        inv = {str(k): len(v) for k, v in sorted(groups.items(), key=lambda kv: -len(kv[1]))}
        if not groups:
            report[f"{prog}_{filt}"] = {"n_ok": 0, "groups": inv, "chosen": []}; continue
        gkey = max(groups, key=lambda k: len(groups[k]))
        g = sorted(groups[gkey], key=lambda r: r["start"])
        if len(g) <= nwant:
            chosen = g
        else:
            idx = sorted({round(i * (len(g) - 1) / (nwant - 1)) for i in range(nwant)})
            chosen = [g[i] for i in idx]
        for r in chosen:
            out.append(dict(prog=prog, filt=filt, exp=r["exp"], start=r["start"],
                            target_ra=r["target_ra"], target_dec=r["target_dec"],
                            roll_ref=r["roll_ref"], exptime=r["exptime"]))
        report[f"{prog}_{filt}"] = {"n_ok": len(rows), "groups": inv,
                                    "main_group": str(gkey), "chosen": [r["exp"] for r in chosen],
                                    "chosen_starts": [r["start"] for r in chosen]}
        print(prog, filt, "OK rows:", len(rows), "groups:", inv)
        print(" chosen:", [r["exp"] for r in chosen])
    os.makedirs("work/muse_binaries", exist_ok=True)
    with open("work/muse_binaries/exposures_selected.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    json.dump(report, open("work/muse_binaries/exposure_inventory.json", "w"), indent=1)
    print("total exposures selected:", len(out))

if __name__ == "__main__":
    main()
