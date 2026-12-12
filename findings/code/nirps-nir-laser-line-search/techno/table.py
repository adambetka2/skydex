"""Markdown tables of gates, limits and candidates across targets. usage: table.py NAME [NAME ...] (reads $TECHNO_DATA/out/NAME)"""
import os, sys, json, pathlib
from collections import Counter

T = pathlib.Path(os.environ.get("TECHNO_DATA", "data")).expanduser() / "out"
rows_g, rows_l, rows_c = [], [], []
for n in sys.argv[1:]:
    s = json.load(open(T / n / "summary.json"))
    meta = json.load(open(T.parent / n / "meta.json"))
    nights = len({round(m["mjd"] - 0.5) for m in meta})
    g = s["gate"]
    s1c = g.get("S1c", {}); s2 = g.get("S2", {})
    rows_g.append(f"| {n} | {len(meta)} | {nights} | {s.get('berv_span_kms', float('nan')):.1f} | "
                  f"{s1c.get('rec_at_T+2', float('nan')):.3f} {'pass' if s1c.get('pass') else 'FAIL'} | "
                  f"{s2.get('A50', float('nan')):.3f} / {s2.get('A90', float('nan')):.3f} | "
                  f"{s['null']['S1c']['n_pos']} / {s['null']['S1c']['n_neg']} | {s['null']['S2']['n_pos']} / {s['null']['S2']['n_neg']} |")
    for ch in ("S1c", "S2", "S1b"):
        for b, v in s["limits"].get(ch, {}).items():
            rows_l.append(f"| {n} | {s['d_pc']:.2f} | {ch} | {b} | {v['A50']:.3f} | {v['F50_Wm2']:.2e} | {v['P50_touch10m_W']:.3g} | {v['EIRP50_W']:.2e} |")
    F = s.get("final", [])
    c = Counter((r["ch"], r["ledger_stage"]) for r in F)
    keep = [f"{r['ch']} {r['lam']:.1f} Å (ep {r['epoch']}, S′ {r['S']:.1f})" for r in F if r["ledger_stage"] != "rejected"]
    rows_c.append(f"| {n} | {s['tally'].get('tally_S1c', {}).get('pass16', 0)} | {s['tally'].get('tally_S2', {}).get('pass16', 0)} | "
                  f"{sum(1 for r in F if r['prereg_stage'] == 'vetted')} | {sum(v for (ch, st), v in c.items() if st == 'rejected')} | "
                  f"{'; '.join(keep) or '—'} |")
print("| target | epochs | nights | BERV span km/s | S1c recovery at T+2 | S2 A50 / A90 | S1c peaks +/− | S2 peaks +/− |")
print("|---|---|---|---|---|---|---|---|")
print("\n".join(rows_g))
print()
print("| target | d (pc) | channel | band | A50 (frac. local flux) | F50 (W m⁻²) | P50 touchstone 10 m (W) | EIRP50 (W) |")
print("|---|---|---|---|---|---|---|---|")
print("\n".join(rows_l))
print()
print("| target | S1c pass 1–6 | S2 pass 1–6 | pre-reg `vetted` | rejected by D8/D9 | left at `vetting` |")
print("|---|---|---|---|---|---|")
print("\n".join(rows_c))
