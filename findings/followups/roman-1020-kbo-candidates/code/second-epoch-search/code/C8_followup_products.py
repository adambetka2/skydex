"""Tables of the second-epoch-search follow-up for SH-R1020-007, copied or cut down from the outputs of C1 to C7 and A16 into the
draft folder (skydex/satellite/sh-r1020-007-second-epoch-search/). Nothing is computed here. Changes made while copying:
 - attributable_and_families.txt: the cloud-size lines of family A are blanked where its 1-sigma axis exceeds 30 deg (a tangent-plane
   ellipse means nothing for a set spread over the sky; rule amendment C-3 f) and A's growth line is dropped for the same reason;
 - ground_frames_covering.csv: only the frames that hold a sample of T, M or B (the full list of 9,693 frames is rebuilt by C3 and C4);
 - ssois_frames_large_cameras.csv: only DECam, MegaCam, HSC and Suprime-Cam images (the full list is rebuilt by C3 and C5);
 - query_log.txt: the request log with a heading that explains the columns.
usage: C8_followup_products.py"""
import os, re, shutil, sys, pandas as pd
W = "work/satellite/C"; O = "skydex/satellite/sh-r1020-007-second-epoch-search"; OBJ = "SH-R1020-007"
os.makedirs(O + "/code", exist_ok=True)
# 1. attributable and families
out = []
for ln in open("%s/%s_attributable.txt" % (W, OBJ)):
    if ln.startswith("  growth of the 1-sigma semi-major axis, A:"): continue
    m = re.match(r"(  \d{4}-\d\d-\d\d \(\s*[+-]?\d+ d\): )A (\S+) (\S+),\s*(\S+) x\s*(\S+),\s*(\S+) deg2 \| (.*)", ln)
    if m and float(m.group(4)) > 30: ln = m.group(1) + "A spread over the sky (not an ellipse) | " + m.group(7) + "\n"
    out.append(ln)
open(O + "/attributable_and_families.txt", "w").write("".join(out) + "Lines of A with a 1-sigma axis above 30 deg are blanked: beyond about a month from the discovery A covers the sky.\n")
# 2. copies under public names
for src, dst in [("%s/%s_obs.csv" % (W, OBJ), "positions_used.csv"), ("%s/%s_cloud_daily.csv" % (W, OBJ), "cloud_daily.csv"), ("%s/%s_cloud_10d.csv" % (W, OBJ), "cloud_10d_2015_2026_two_body.csv"),
                 ("%s/%s_roman_cover.txt" % (W, OBJ), "roman_coverage.txt"), ("%s/%s_roman_step1.csv" % (W, OBJ), "roman_step1.csv"), ("%s/%s_roman_step2.csv" % (W, OBJ), "roman_step2.csv"),
                 (W + "/ground_cover.txt", "ground_coverage.txt"), (W + "/ground_groups.csv", "ground_groups.csv"), (W + "/ground_stack_groups.csv", "ground_stack_groups.csv"), (W + "/ground_pairs.csv", "ground_pairs.csv"),
                 (W + "/ssois_cover.txt", "ssois_coverage.txt"), (W + "/ssois_groups.csv", "ssois_groups.csv"), (W + "/ssois_orbits.csv", "ssois_orbits_sent.csv"), (W + "/ssois_mc_orbits.csv", "ssois_mc_orbits_sent.csv"),
                 (W + "/C7_hsc_nights.txt", "hsc_nights.txt"), (W + "/C7_hsc_nights.csv", "hsc_nights.csv"), (W + "/C6_sh007_2019-01-01_setup.txt", "decam_2019-01-01_setup.txt"), (W + "/C6_sh007_2019-01-01_ccds.csv", "decam_2019-01-01_ccds.csv"),
                 ("work/satellite/A16_latent_check.txt", "latent_check.txt"), ("work/satellite/A16_latent_check.csv", "latent_check.csv"), ("work/satellite/RULES_C_2026-12-12.txt", "rules_second_epoch.txt"),
                 (W + "/second_epoch_coverage_note.txt", "coverage_note.txt"), (W + "/where_to_look_2021-02-17.csv", "where_to_look_points.csv"), (W + "/where_to_look_2021-02-17.webp", "sh-r1020-007_where_to_look.webp")]:
    shutil.copyfile(src, O + "/" + dst)
# 3. cut-down frame lists
g = pd.read_csv(W + "/ground_frames.csv"); g[(g.w_T > 0) | (g.w_M > 0) | (g.w_B > 0)].drop(columns=["rawband"]).to_csv(O + "/ground_frames_covering.csv", index=False)
s = pd.read_csv(W + "/ssois_frames_cover.csv"); s[s.tel.isin(["Subaru/HSC", "CTIO-4m/DECam", "CFHT/MegaCam", "Subaru/SuprimeCam"])].drop(columns=["key", "night"]).to_csv(O + "/ssois_frames_large_cameras.csv", index=False)
# 4. request log
head = """Requests made to outside services for this follow-up, 2026-12-12 UTC. Client name sent: archive-coverage-check/1.0. All read-only, no account.
Columns: time (UTC) | service | what was asked | HTTP status | rows returned | duration.
  noirlab   NOIRLab Astro Data Archive, advanced search (files, DECam, a sky box, one half-year per request; year and months given)
  cadc      CADC TAP service (CAOM observations of CFHT and Subaru in the sky box, one year per request; the last request asked for the
            files of one HSC exposure and returned none)
  ssois     CADC Solar System Object Image Search: one control by object name, then 36 test orbits of the families (set and sample number);
            the orbital elements sent are in ssois_orbits_sent.csv
  ssois-mc  the same service, 60 random samples of B and 120 of T (elements in ssois_mc_orbits_sent.csv), one at a time
  smoka     the Subaru archive's front page: the connection was refused three times; nothing was read
Not in this log: the DECam files fetched from the NOIRLab archive (1 whole exposure and CCD extensions of 27 more, all deleted) and the
Roman files read from the public bucket.
"""
open(O + "/query_log.txt", "w").write(head + "\n" + open(W + "/C3_queries.log").read())
# 5. code
for f in ["clib.py", "C1_ranging.py", "C2_roman_cover.py", "C3_frames.py", "C4_ground_cover.py", "C5_ssois_cover.py", "C6_fetch_decam.py", "C6a_setup.py", "C7_hsc_2021.py", "A16_latent_check.py", "C8a_where_plot.py", "C8_followup_products.py"]:
    shutil.copyfile("code/satellite/" + f, O + "/code/" + f)
big = [(f, os.path.getsize(os.path.join(d, f))) for d, _, fs in os.walk(O) for f in fs if os.path.getsize(os.path.join(d, f)) > 450000]
n = sum(len(fs) for _, _, fs in os.walk(O)); tot = sum(os.path.getsize(os.path.join(d, f)) for d, _, fs in os.walk(O) for f in fs)
print("files", n, "bytes", tot, "over 450 KB:", big); sys.exit(1 if big else 0)
