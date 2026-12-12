"""ESA Gaia archive sync TAP (anonymous jobs die at 60 s: keep queries small)."""
import io, time, requests, pandas as pd
BASE = "https://gea.esac.esa.int/tap-server/tap/sync"
UA = {"User-Agent": "nearby-bh/0.1 (research)"}


def q(query, tries=4, fmt="csv"):
    err = None
    for t in range(tries):
        try:
            r = requests.post(BASE, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT=fmt, QUERY=query), headers=UA, timeout=150)
            if r.status_code == 200 and not r.text.lstrip().startswith("<"):
                return pd.read_csv(io.StringIO(r.text), low_memory=False)
            err = r.text[:500]
        except Exception as e:
            err = str(e)
        time.sleep(4 * (t + 1))
    raise RuntimeError(err)
