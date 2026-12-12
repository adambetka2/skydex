"""Final candidate table for one target (PREREG-techno §4 stages + D7/D8/D9 labels; labels can only lower a stage).

usage: finalize.py OUTDIR -> OUTDIR/final.json and a printed table

Inputs: vet.json (rules 1-6), vet2.json (rules 7-8), s2diag.json (D8), profile_fit.json (D9).
ledger_stage: 'vetted' / 'vetting' as the pre-registered rules give, or 'rejected' with the label that explains it.
"""
import sys, json, pathlib


def main():
    od = pathlib.Path(sys.argv[1])
    V2 = json.load(open(od / "vet2.json"))
    s2d = {d["k"]: d for d in json.load(open(od / "s2diag.json"))} if (od / "s2diag.json").exists() else {}
    pf = {(d["epoch"], d["k"]): d for d in json.load(open(od / "profile_fit.json"))} if (od / "profile_fit.json").exists() else {}
    vl = {round(d["lam_frame"], 3): d for d in json.load(open(od / "vetted_look.json"))} if (od / "vetted_look.json").exists() else {}
    out = []
    for v in V2:
        r = dict(ch=v["ch"], lam=v["lam_frame"], S=v["S"], epoch=v.get("i"), rule7=v["rule7"], rule8=v.get("rule8"),
                 S_alt=v.get("S_alt"), prereg_stage=v["stage"])
        label, stage = None, v["stage"]
        if v["ch"] == "S2":
            d = s2d.get(v["k"])
            if d:
                r.update(t_rel=d["t_rel"], r_depth=d["r_depth"], s2class=d["cls"])
                if d["cls"] == "ref-absorption-mismatch":
                    label, stage = "natural: line in reference star absent/weaker in target (no emission above continuum)", "rejected"
        else:
            r.update(n_pos3=v.get("n_pos3"), n_neg3=v.get("n_neg3"), sig_redetect=v.get("sig_redetect"), dp_id=None)
            p = pf.get((v.get("i"), v["k"]))
            if p and p.get("cand"):
                r.update(chi2dof_lsf=p["cand"]["chi2dof_lsf"], fwhm_free=p["cand"]["fwhm_free_over_lsf"], A=p["cand"]["A"],
                         inj_chi2dof=[x["chi2dof_lsf"] for x in p["injected"]])
                if p["sub_lsf"]:
                    label, stage = "not light: profile narrower/spikier than the LSF (detector event)", "rejected"
                elif p["cand"]["fwhm_free_over_lsf"] > 1.6:
                    label, stage = "broader than LSF (stellar-line wing / continuum mismatch), not a laser line", "rejected"
            L = vl.get(round(v["lam_frame"], 3))
            if label is None and L and L.get("atm_redetect") is not None and L["atm_redetect"] < 0.9 <= L["atm_others"]:
                r.update(atm_redetect=L["atm_redetect"], atm_others=L["atm_others"])
                label, stage = "telluric: re-detections only where a telluric line overlaps the pixel (ATM-correction residual)", "rejected"
            if label is None and not v.get("sig_redetect"):
                label = "single epoch, no significant re-detection: cannot pass rule 7"
        r["label"], r["ledger_stage"] = label, stage
        out.append(r)
    json.dump(out, open(od / "final.json", "w"), indent=1, default=float)
    from collections import Counter
    print(Counter((r["ch"], r["ledger_stage"]) for r in out))
    for r in out:
        if r["ledger_stage"] != "rejected" or r["prereg_stage"] == "vetted":
            print(f"{r['ch']} {r['lam']:.3f} ep {r['epoch']} S {r['S']:.1f} prereg {r['prereg_stage']} -> {r['ledger_stage']}: {r['label']}")


if __name__ == "__main__":
    main()
