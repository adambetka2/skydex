"""Compare a re-run against committed results. usage: compare.py REFDIR NEWOUT NAME [NAME ...]

REFDIR/{summary,final}.json are the committed results, keyed by target (REFDIR/<NAME>/{summary,final}.json, a
run's own out layout, is also accepted); NEWOUT/<NAME>/ the re-run's out directory.
Prints, per target: peak counts and vetting tallies (exact match expected), gate numbers and limits (relative
difference), and the final candidate table (channel, wavelength, S', stage). Exit status 1 if anything differs.
"""
import sys, json, pathlib


def flat(d, pre=""):
    out = {}
    if isinstance(d, dict):
        for k, v in d.items():
            out.update(flat(v, f"{pre}{k}."))
    elif isinstance(d, list) and all(isinstance(x, (int, float)) for x in d):
        for i, v in enumerate(d):
            out[f"{pre}{i}"] = v
    elif isinstance(d, (int, float)) and not isinstance(d, bool):
        out[pre[:-1]] = d
    else:
        out[pre[:-1]] = d
    return out


def load(d, n, stage):
    p = d / n / f"{stage}.json"
    return json.load(open(p)) if p.exists() else json.load(open(d / f"{stage}.json"))[n]


def main():
    ref, new = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
    bad = 0
    for n in sys.argv[3:]:
        a = load(ref, n, "summary"); b = load(new, n, "summary")
        print(f"== {n}")
        for key in ("null", "tally", "gate", "limits", "berv_span_kms"):
            fa, fb = flat(a.get(key)), flat(b.get(key))
            worst, nd = 0.0, 0
            for k in sorted(set(fa) | set(fb)):
                x, y = fa.get(k), fb.get(k)
                if isinstance(x, (int, float)) and isinstance(y, (int, float)) and not isinstance(x, bool):
                    if x != x and y != y:  # both NaN
                        continue
                    r = abs(x - y) / max(abs(x), 1e-30)
                    worst = max(worst, r)
                    if r > 1e-9:
                        nd += 1
                elif x != y:
                    nd += 1
                    print(f"   {key}.{k}: {x!r} -> {y!r}")
            print(f"  {key}: {len(fa)} values, {nd} differ, worst relative difference {worst:.2e}")
            bad += nd
        fa = [(r["ch"], round(r["lam"], 3), round(r["S"], 3), r["ledger_stage"]) for r in load(ref, n, "final")]
        fb = [(r["ch"], round(r["lam"], 3), round(r["S"], 3), r["ledger_stage"]) for r in load(new, n, "final")]
        same = fa == fb
        print(f"  final candidates: {len(fa)} committed, {len(fb)} re-run, identical: {same}")
        if not same:
            bad += 1
            for x in sorted(set(fa) ^ set(fb)):
                print("   only in", "committed" if x in fa else "re-run", x)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
