"""Read-only catalogue queries (VizieR TAP, SIMBAD TAP).  Every query is logged with its
UTC time and status; a failed query raises / is recorded as FAILED, never as 'no match'.
No identifying information is sent (generic User-Agent, no contact fields)."""
import io, os, sys, json, time, datetime
import requests
import pandas as pd

VIZ_TAP = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
SIMBAD_TAP = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"
HDR = {"User-Agent": "python-requests"}


def tap(url, adql, timeout=180, retries=2, maxrec=2000000):
    """Synchronous TAP query -> (DataFrame or None, status string)."""
    last = "FAILED: unknown"
    for a in range(retries + 1):
        try:
            r = requests.post(url, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=str(maxrec), QUERY=adql),
                              headers=HDR, timeout=timeout)
            if r.status_code != 200:
                last = f"FAILED: HTTP {r.status_code}: {r.text[:200]!r}"
            elif r.text.lstrip().startswith("<"):
                last = f"FAILED: non-CSV response: {r.text[:200]!r}"
            else:
                df = pd.read_csv(io.StringIO(r.text))
                return df, "OK"
        except Exception as e:      # noqa
            last = f"FAILED: {e!r}"
        time.sleep(3 * (a + 1))
    return None, last


def now():
    return datetime.datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ")


def viz_tables(pattern):
    return tap(VIZ_TAP, f"SELECT table_name, description FROM TAP_SCHEMA.tables WHERE table_name LIKE '{pattern}'")


def viz_columns(table):
    return tap(VIZ_TAP, f"SELECT column_name, unit, description FROM TAP_SCHEMA.columns WHERE table_name = '{table}'")


def viz_cone(table, ra, dec, radius_deg, racol="RAJ2000", deccol="DEJ2000", cols="*", top=None):
    t = f"TOP {top} " if top else ""
    q = (f'SELECT {t}{cols} FROM "{table}" WHERE 1=CONTAINS(POINT(\'ICRS\', {racol}, {deccol}), '
         f"CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, {radius_deg:.7f}))")
    return tap(VIZ_TAP, q)
