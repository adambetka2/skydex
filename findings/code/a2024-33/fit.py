"""Simultaneously fit the two response-folded spectra; do not subtract the background."""

from sherpa.astro import ui as u, xspec as xs
from sherpa.utils.logging import SherpaVerbosity
import pandas as pd
import numpy as np

lum = 4 * np.pi * (780 * 3.08567758149e21) ** 2
xs.set_xsabund("wilm")
xs.set_xsxsect("vern")
visits = [27423, 27421]
results = []
predictions = []


def setup(r, lo, hi, group):
    u.clean()
    u.set_stat("wstat")
    u.set_method("neldermead")
    for i, v in enumerate(visits, 1):
        label = f"o{v}r{r}"
        u.load_pha(i, label + ".pi")
        assert u.get_arf(i).name.endswith(".corr.arf")
        u.notice_id(i, lo, hi)
        if group:
            u.group_counts(i, group)
        if r == 30 and lo == 0.5 and hi == 7:
            assert u.get_data(i).get_dep(True).sum() == [438, 314][i - 1]


def run(kind, tag, fix=False, tie=False):
    h = xs.XSTBabs("gal")
    h.nH.min = 0.067
    h.nH = 0.11
    if fix:
        h.nH = 0.067
        h.nH.freeze()
    models = []
    for i in [1, 2]:
        name = f"m{i}"
        if kind == "PL":
            m = xs.XSpowerlaw(name)
            m.PhoIndex = 1.75
            m.norm = 7.5e-5
        elif kind.startswith("nth"):
            m = xs.XSnthComp(name)
            m.kT_e = float(kind[3:])
            m.kT_e.freeze()
            m.kT_bb = 0.2
            m.norm = 7.5e-5
        elif kind == "disk":
            m = xs.XSdiskbb(name)
            m.Tin = 1.4
            m.norm = 0.004
        elif kind == "BB":
            m = xs.XSbbodyrad(name)
            m.kT = 0.8
            m.norm = 0.07
        elif kind == "thermal":
            m = xs.XSbremss(name)
            m.kT = 7
            m.norm = 8e-5
        if i == 2 and tie:
            m.pars[0].link = models[0].pars[0]
        u.set_source(i, h * m)
        models.append(m)
    u.fit()
    res = u.get_fit_results()
    assert res.succeeded
    print(
        tag, kind, round(res.statval, 3), res.dof, np.round(res.parvals, 6), flush=True
    )
    for i, m in enumerate(models, 1):
        absorbed = u.calc_energy_flux(0.5, 7, id=i)
        intrinsic = u.calc_energy_flux(0.5, 7, id=i, model=m)
        broad = u.calc_energy_flux(0.3, 10, id=i, model=m)
        results.append(
            dict(
                tag=tag,
                model=kind,
                obsid=visits[i - 1],
                W=res.statval,
                dof=res.dof,
                NH_1e22=h.nH.val,
                shape=m.pars[0].val,
                norm=m.norm.val,
                absorbed_05_7=absorbed,
                intrinsic_05_7=intrinsic,
                L05_7_780kpc=lum * intrinsic,
                L03_10_780kpc=lum * broad,
            )
        )
        if tag == "standard":
            pha = u.get_data(i)
            mu = pha.eval_model(u.get_model(i))
            n = pha.counts
            b = u.get_bkg(i).counts
            alpha = pha.backscal / u.get_bkg(i).backscal
            edges = np.arange(34, 480, 16).tolist() + [480]
            for left, right in zip(edges, edges[1:]):
                sl = slice(left, right)
                predictions.append(
                    dict(
                        model=kind,
                        obsid=visits[i - 1],
                        lo=left * 0.0146,
                        hi=right * 0.0146,
                        on=sum(n[sl]),
                        bg=alpha * sum(b[sl]),
                        expected=sum(mu[sl]),
                    )
                )
            if kind == "PL":
                table = pd.DataFrame(
                    dict(
                        PI=pha.channel,
                        on=n,
                        off=b,
                        alpha=alpha,
                        PL=mu,
                        group=pha.grouping,
                        mask=pha.get_mask(),
                    )
                )
                table.to_csv(f"pi{visits[i - 1]}.csv", index=False)


with SherpaVerbosity("ERROR"):
    setup(30, 0.5, 7, 5)
    for kind in ["PL", "thermal", "nth3", "nth50", "disk", "BB"]:
        run(kind, "standard")
    run("PL", "fixed", fix=True)
    run("PL", "shared_index", tie=True)
    for args, tag in [
        ((45, 0.5, 7, 5), "wide"),
        ((30, 1, 7, 5), "above1"),
        ((30, 0.5, 8, 5), "through8"),
        ((30, 0.5, 7, 1), "group1"),
        ((30, 0.5, 7, 10), "group10"),
    ]:
        setup(*args)
        run("PL", tag)
        run("PL", tag + "_tied", tie=True)
pd.DataFrame(results).to_csv("fits.csv", index=False)
pd.DataFrame(predictions).to_csv("spectra.csv", index=False)
