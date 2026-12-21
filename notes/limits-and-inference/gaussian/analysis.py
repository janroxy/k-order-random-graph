"""Convergence screening, conditional Gaussian checks, and edge-count histograms."""
import csv
from math import comb, sqrt

import numpy as np
from scipy.special import ndtr, ndtri
from scipy.stats import rankdata

from sampler import HERE, WORK, null_moments
from simulate import RHO_STAR, SEED, cases

BLOCK = 32
RHAT_MAX = 1.01
ESS_MIN = 100
REPS = 2000


def save(name, rows):
    with (HERE / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.10g}" if isinstance(v, (float, np.floating)) else v
                             for k, v in row.items()})


def split_rhat(x):
    """Larger of rank-normalized and folded rank-normalized split R-hat."""
    def statistic(a):
        ranks = rankdata(a)
        z = ndtri((ranks-3/8)/(ranks.size+1/4)).reshape(2*len(x), -1)
        within = z.var(axis=1, ddof=1).mean()
        if within == 0:
            return np.inf
        return sqrt(1 - 1/z.shape[1] + z.mean(axis=1).var(ddof=1)/within)
    return max(statistic(x), statistic(abs(x-np.median(x))))


def mcse(x):
    means = x.reshape(-1, BLOCK).mean(axis=1)
    return means.std(ddof=1)/sqrt(means.size)


def diagnostic(case, index, m, w, s2, rates):
    burn, stride, draws = case.schedule()
    row = dict(setting=case.name, seed_1=SEED+2*index, seed_2=SEED+2*index+1,
               burn=burn, stride=stride, draws_per_chain=draws, rate_1=rates[0], rate_2=rates[1])
    ok = True
    for name, x in (("s2", s2), ("W", w), ("M", m)):
        if name == "M" and case.family != "line":
            row.update(rhat_M="", ess_M="")
            continue
        r = split_rhat(x)
        se = mcse(x)
        ess = min(x.size, x.var(ddof=1)/se**2) if se > 0 else 0
        row["rhat_"+name], row["ess_"+name] = r, ess
        ok = ok and r <= RHAT_MAX and ess >= ESS_MIN
    row["kept"] = int(ok)
    return row


def ks_normal(x):
    """Both sides of every empirical CDF jump, without fitting any parameters."""
    y = ndtr(np.sort(x.ravel()))
    a = np.arange(y.size)/y.size
    return max(np.max(y-a), np.max(a+1/y.size-y))


def conditional(case, m, w, s2):
    n = case.n
    rho = m/comb(n, 2)
    q = rho*(1-rho)
    weight = {"P3": 1, "K3": rho, "K13": rho, "P4": 2*rho, "P3+K2": rho/2}
    two_d = weight[case.orbit]*case.beta
    assert 1+two_d*q > 0
    tau = 1/(1+two_d*q)
    ratio = s2/(n*q)
    row = dict(setting=case.name, n=n, rho=rho, M=m, family=case.family,
               orbit=case.orbit, beta=case.beta, c=case.value if case.family == "local" else "",
               two_D=two_d, tau=tau, ratio=ratio.mean(), ratio_se=mcse(ratio),
               ratio_error=abs(ratio.mean()-tau), ratio_ddof0=ratio.mean()*(n-1)/n)
    if case.family == "cubic":
        return row, None
    y = sqrt(n)*(ratio-tau)
    target_var = 2*tau**2
    standardized = y/sqrt(target_var)
    ew, vw = null_moments(n, m)
    z = (w-float(ew))/sqrt(float(vw))
    delta = (tau-1)*sqrt(n/2)
    residual = z-delta
    row.update(y_mean=y.mean(), y_mean_se=mcse(y), y_var=y.var(ddof=1),
               y_var_se=mcse((y-y.mean())**2), y_var_target=target_var,
               y_mean_abs=abs(y.mean()), y_var_rel_error=abs(y.var(ddof=1)/target_var-1),
               y_ks=ks_normal(standardized), null_mean=float(ew), null_var=float(vw),
               delta=delta, z_mean=z.mean(), z_mean_se=mcse(z), z_var=z.var(ddof=1),
               z_var_se=mcse((z-z.mean())**2), z_mean_error=abs(residual.mean()),
               z_var_error=abs(z.var(ddof=1)-1), z_ks=ks_normal(residual),
               z_var_alt=tau**2, z_ks_alt=ks_normal(residual/tau),
               z_var_rel_error_alt=abs(z.var(ddof=1)/tau**2-1),
               power_alt=ndtr((delta-ndtri(.95))/tau),
               reject_05=(z > ndtri(.95)).mean(), power_unit=ndtr(delta-ndtri(.95)),
               power_local=ndtr(case.value*q/sqrt(2)-ndtri(.95)) if case.family == "local" else "")
    return row, (standardized.ravel(), residual.ravel())


def hist_blocks(x, width, lo, bins):
    # A common grid with a boundary at zero, including every tail observation.
    y = np.floor(x/width).astype(int).reshape(-1, BLOCK)-lo
    return np.array([np.bincount(block, minlength=bins) for block in y])


def histogram(a, b, width, rng=None):
    lo = int(np.floor(min(a.min(), b.min())/width))
    hi = int(np.floor(max(a.max(), b.max())/width))
    ha, hb = [hist_blocks(x, width, lo, hi-lo+1) for x in (a, b)]
    diff = ha.sum(axis=0)/a.size - hb.sum(axis=0)/b.size
    tv = np.abs(diff).sum()/2
    if rng is None:
        return tv
    # Draw independent non-overlapping blocks within each chain, retaining
    # the number of blocks in each chain and each law.
    def bootstrap(h, x):
        k = x.shape[1]//BLOCK
        weights = rng.multinomial(k, np.full(k, 1/k), size=(REPS, len(x)))
        return weights.reshape(REPS, -1).astype(float) @ h.astype(float) / x.size
    draws = abs(bootstrap(ha, a)-bootstrap(hb, b)).sum(axis=1)/2
    return tv, draws.std(ddof=1)


def edge_count(n, a, b):
    rng = np.random.default_rng(SEED+1000+n)
    sa, sb = a.std(ddof=1), b.std(ddof=1)
    diff = a.mean()-b.mean()
    tv, se = histogram(a, b, .25, rng)
    return dict(n=n, rho_star=RHO_STAR, mean_A=a.mean(), mean_B=b.mean(),
                sd_A=sa, sd_B=sb, diff=diff, diff_se=np.hypot(mcse(a), mcse(b)),
                diff_over_sd_A=diff/sa, diff_over_sd_B=diff/sb,
                diff_over_pooled=diff/sqrt((sa**2+sb**2)/2),
                tv=tv, tv_bootstrap_se=se, tv_half_bin=histogram(a, b, .125),
                tv_double_bin=histogram(a, b, .5))


ERRORS = ("ratio_error", "y_mean_abs", "y_var_rel_error", "y_ks", "z_mean_error",
          "z_var_error", "z_ks", "z_ks_alt", "z_var_rel_error_alt")


def power_fits(rows):
    results = []
    for family in ("fixed", "local", "cubic"):
        subset = [r for r in rows if r["family"] == family]
        groups = {"all": subset}
        for r in subset:
            label = f"{r['rho']} {r['orbit']} " + (f"c={r['c']}" if r["c"] else f"b={r['beta']}")
            groups.setdefault(label, []).append(r)
        for group, cells in groups.items():
            sizes = (100, 200, 400) if family == "cubic" else (100, 200, 400, 800)
            for key in ERRORS if family != "cubic" else ERRORS[:1]:
                errors = [np.mean([r[key] for r in cells if r["n"] == n])
                          if any(r["n"] == n for r in cells) else np.nan for n in sizes]
                keep = np.isfinite(errors) & (np.array(errors) > 0)
                if keep.sum() < 3:
                    continue
                x, y = np.log(np.array(sizes)[keep]), np.log(np.array(errors)[keep])
                slope, intercept = np.polyfit(x, y, 1)
                results.append(dict(family=family, group=group, metric=key,
                                    n100=errors[0], n200=errors[1], n400=errors[2],
                                    n800=errors[3] if len(errors) == 4 else "",
                                    exponent=slope, factor=np.exp(intercept)))
    return results


def edge_histograms(line, c4):
    rows = []
    for row in c4:
        n = row["n"]
        a, b = line[n, "A"], line[n, "B"]
        lo = int(np.floor(min(a.min(), b.min())/.25))
        hi = int(np.floor(max(a.max(), b.max())/.25))
        pa = hist_blocks(a, .25, lo, hi-lo+1).sum(axis=0)/a.size
        pb = hist_blocks(b, .25, lo, hi-lo+1).sum(axis=0)/b.size
        assert np.isclose(abs(pa-pb).sum()/2, row["tv"])
        rows.extend(dict(n=n, left=.25*i, right=.25*(i+1), prob_A=x, prob_B=y)
                    for i, x, y in zip(range(lo, hi+1), pa, pb))
    return rows


def analyze():
    diagnostics, k2, k3, line, qq = [], [], [], {}, {}
    for i, case in enumerate(cases()):
        with np.load(WORK / (case.name+".npz")) as f:
            traces, rates = f["traces"], f["rates"]
        m, w = traces[:, :, 0], traces[:, :, 1]
        n = case.n
        s2 = (2*n*(w+m)-4*m*m)/(n*(n-1))  # I3 uses ddof=1
        info = diagnostic(case, i, m, w, s2, rates)
        diagnostics.append(info)
        if not info["kept"]:
            continue
        if case.family == "line":
            line[n, case.orbit] = n*(m/comb(n, 2)-RHO_STAR)
            continue
        fixed_m = round(case.rho*comb(n, 2))
        assert np.all(m == fixed_m)
        row, scores = conditional(case, fixed_m, w, s2)
        if scores is None:
            k3.append(row)
        else:
            k2.append(row)
            qq[case] = scores
    c4 = [edge_count(n, line[n, "A"], line[n, "B"]) for n in (60, 120, 240, 480)
          if (n, "A") in line and (n, "B") in line]
    fits = power_fits(k2+k3)
    for name, rows in zip(("mixing", "k2", "k3", "edge_count", "errors"),
                          (diagnostics, k2, k3, c4, fits)):
        save(name+".csv", rows)
    hist = edge_histograms(line, c4)
    save("histograms.csv", hist)
    return diagnostics, k2, k3, c4, fits, qq, hist
