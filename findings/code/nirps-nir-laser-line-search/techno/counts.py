"""Candidate accounting and date spans quoted in the finding's Measured section.

usage: counts.py OUT [OUT_JSON]      (OUT = run.sh's out/ directory)

Per target: observation date span (from main.npz bjd), the post-hoc D7 classes of the single-exposure (S1c)
survivors of rules 1-6 (vet_s1c.json), and the rule 7 / rule 8 / D7 / D9 split of the S1c candidates in final.json.
"""
import sys, json, pathlib, collections
import numpy as np
from astropy.time import Time

T = ["proxima", "barnard_all", "gj581", "gj317", "l98-59"]


def main():
    O = pathlib.Path(sys.argv[1]).expanduser()
    res = {}
    for t in T:
        z = np.load(O / t / "main.npz"); jd = z["bjd"]; jd = jd if jd.min() > 2.4e6 else jd + 2.4e6
        iso = Time(jd, format="jd").iso
        r = dict(n_epochs=len(jd), first=min(iso)[:10], last=max(iso)[:10],
                 per_year=dict(sorted(collections.Counter(x[:4] for x in iso).items())))
        V = json.load(open(O / t / "vet_s1c.json"))
        r["d7_classes"] = dict(collections.Counter(v["diag_class"] for v in V))
        aside = [v for v in V if v["diag_class"] != "isolated"]
        S = [v["S"] for v in aside]
        r["d7_set_aside"] = len(aside)
        r["d7_set_aside_S_ge_10"] = sum(s >= 10 for s in S)
        r["d7_set_aside_S_max"] = round(max(S), 1) if S else None
        r["topo_recurrent_with_atm_lt_0.9"] = sum(v["diag_class"] == "topocentric-recurrent" and v["atm"] < 0.9 for v in V)
        F = json.load(open(O / t / "final.json"))
        s1 = [c for c in F if c["ch"] == "S1c"]
        notv = [c for c in s1 if c["prereg_stage"] != "vetted"]
        r["s1c_vetted"] = len(s1) - len(notv)
        r["s1c_failed_rule7"] = sum(c.get("rule7") is False for c in notv)
        r["s1c_failed_rule8"] = sum(c.get("rule7") is True and c.get("rule8") is False for c in notv)
        r["s1c_held_by_d7"] = sum(c.get("rule7") is True and c.get("rule8") is None for c in notv)
        r["s1c_rejected_d9"] = sum(c["ledger_stage"] == "rejected" for c in notv)
        r["s2_vetted"] = sum(c["ch"] == "S2" and c["prereg_stage"] == "vetted" for c in F)
        r["s2_vetting"] = sum(c["ch"] == "S2" and c["prereg_stage"] != "vetted" for c in F)
        r["unresolved"] = []
        for c in notv:
            if c["ledger_stage"] != "vetting":
                continue
            inj = c.get("inj_chi2dof") or []
            ratio = c["chi2dof_lsf"] / max(inj) if c.get("chi2dof_lsf") and inj else None
            r["unresolved"].append(dict(lam=round(c["lam"], 2), S=round(c["S"], 1), A=round(c["A"], 3) if c.get("A") else None,
                                        rule7=c.get("rule7"), n_pos3=c.get("n_pos3"), n_neg3=c.get("n_neg3"),
                                        chi2dof_lsf=round(c["chi2dof_lsf"], 2) if c.get("chi2dof_lsf") else None,
                                        d9_ratio=round(ratio, 2) if ratio else None))
        res[t] = r
        print(t, json.dumps({k: v for k, v in r.items() if k != "unresolved"}))
        for u in r["unresolved"]:
            print("   unresolved", u)
    if len(sys.argv) > 2:
        json.dump(res, open(sys.argv[2], "w"), indent=1)


if __name__ == "__main__":
    main()
