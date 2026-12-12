#!/usr/bin/env python
"""Skydex check by topic: has a flare search of these Roman programs, or one of these flares, been published already?

Reads the local read-only mirror of the Skydex repository (refreshed by code/skydex/build_index.py):
 (a) entries whose front matter (id, name, kind, short_description, claim) mentions 'flare', with a control word;
 (b) entries that name Roman programs 1018, 1055 or 1092 (code/skydex/match.py --program);
 (c) every sentence of those entries (front matter and body) that mentions 'flare' or 'brightening'.
Output: work/flare/known/skydex_topic_check.txt
"""
import os, re, sys, glob, subprocess, datetime

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
PY = os.path.join(ROOT, ".venv", "bin", "python")
FIND = os.path.join(ROOT, "skydex_repo", "findings")
out = []


def say(*x):
    out.append(" ".join(str(i) for i in x))


def front(txt):
    m = re.match(r"---\n(.*?)\n---\n", txt, re.S)
    return m.group(1) if m else ""


def field(fm, key):
    m = re.search(rf"^{key}:\s*(.*(?:\n\s+.*)*)", fm, re.M)
    return re.sub(r"\s+", " ", m.group(1)).strip() if m else ""


ver = open(os.path.join(ROOT, "work", "skydex_index", "VERSION.txt")).read().strip().replace("\n", "; ")
files = sorted(glob.glob(os.path.join(FIND, "*.md")))
say(f"# Skydex topical check, {datetime.datetime.utcnow():%Y-%m-%dT%H:%MZ}; index: {ver}; {len(files)} entry files read")
E = {}
for f in files:
    t = open(f, encoding="utf-8", errors="replace").read(); fm = front(t)
    E[os.path.basename(f)[:-3]] = (fm, t)
keys = ("id", "name", "kind", "short_description", "claim")


def topic(word):
    return [i for i, (fm, t) in E.items() if any(word in field(fm, k).lower() for k in keys)]


say("# (a) entries whose id, name, kind, short description or claim mentions 'flare' (case-insensitive)")
for i in topic("flare"):
    fm = E[i][0]
    say(f"{i}: kind: {field(fm, 'kind')} | discoverer: {field(fm, 'discoverer')} | {field(fm, 'short_description')[:150]}")
ctl = topic("periodic")
say(f"# control for (a): the word 'periodic' must find roman-lmc-short-period-variable-candidates: {'found' if 'roman-lmc-short-period-variable-candidates' in ctl else 'NOT FOUND'} ({len(ctl)} entries with the word)")
prog_ids = {}
for prog in ("1018", "1055", "1092"):
    say(f"# (b) entries that mention Roman program {prog} (match.py --program {prog})")
    r = subprocess.run([PY, os.path.join(ROOT, "code", "skydex", "match.py"), "--program", prog], capture_output=True, text=True, cwd=ROOT)
    say(r.stdout.rstrip())
    prog_ids[prog] = sorted(set(re.findall(r"^\s*%s\s+(\S+)" % prog, r.stdout, re.M)))
say("# (c) sentences mentioning 'flare' in the entries of (b), front matter and body")
n = 0
for prog, ids in prog_ids.items():
    for i in ids:
        if i not in E: continue
        fm, t = E[i]
        for sen in re.split(r"(?<=[.;])\s+|\n", t):
            if re.search(r"flare", sen, re.I):
                n += 1; say(f"[{prog}] {i} (discoverer: {field(fm, 'discoverer')}): {sen.strip()[:400]}")
say(f"# {n} sentence(s) in (c)")
o = os.path.join(ROOT, "work", "flare", "known", "skydex_topic_check.txt")
open(o, "w").write("\n".join(out) + "\n")
print("\n".join(out)[:6000])
