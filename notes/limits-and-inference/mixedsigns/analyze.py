"""Diagnostics and nonoverlapping block bootstrap. Simulations are independent by cell."""
from math import comb
from time import perf_counter
import numpy as np
from scipy.special import ndtr
from model import E, AUT, alpha, parameters, targets, tau, write, majorant, johnson
from simulate import CELLS, EVERY, filename

REPS = 256
NAMES = ("adj","dis","mean","qplus","qminus","iat_m","iat_w","ks","local",
         "wm","ws","wks","bias_z","sd_ratio")
METRICS = {"adj":-1, "dis":-2, "mean":-1, "qplus":-2, "qminus":-2,
           "iat_m":0, "iat_w":0, "ks":0, "local":0, "wks":0,
           "bias_z":0, "sd_error":0}


def rhat(x):
    halves = x.reshape(4,-1)
    m = halves.shape[1]
    return np.sqrt(1-1/m+halves.mean(1).var(ddof=1)/halves.var(1,ddof=1).mean())


def distances(pm,k,means,sig):
    # The nearest omitted cell on each side maximizes its own normal tail.
    edges = np.r_[k-.5,k[-1]+.5]
    cdf = ndtr((edges[None,:]-means[:,None])/sig[:,None])
    ks = np.abs(np.cumsum(np.pad(pm,((0,0),(1,0))),axis=1)-cdf).max(1)
    local = np.maximum.reduce((np.abs(pm-np.diff(cdf,axis=1)).max(1),
                                cdf[:,0]-ndtr((k[0]-1.5-means)/sig),
                                ndtr((k[-1]+1.5-means)/sig)-cdf[:,-1]))
    return ks,local


def reference(observed,cell):
    # Independent rounded normals. This calibrates histogram noise, without
    # simulating the dependence of a chain or assuming an ERGM rate.
    rng = np.random.default_rng(9542355+CELLS.index(cell))
    means, sd = observed.mean(), observed.std()
    z = np.rint(rng.normal(means,sd,(128,observed.size))).astype(int)
    k = np.arange(z.min(),z.max()+1)
    pm = np.array([np.bincount(r-k[0],minlength=len(k)) for r in z])/observed.size
    ks, local = distances(pm,k,z.mean(1),z.std(1))
    return dict(sample_mean=means, sample_sd=sd,
                iid_ks=ks.mean(), iid_local=local.mean(),
                iid_ks_se=ks.std(ddof=1)/np.sqrt(len(ks)),
                iid_local_se=local.std(ddof=1)/np.sqrt(len(ks)))


def summarize(raw, n, rho, b, name):
    # Resample whole segments. All time products for the correlation estimate
    # are evaluated inside a segment, never across concatenation seams.
    free, fixed = raw["free"], raw["fixed"]
    blocks = 32
    M, W = free[:,:,0], free[:,:,1]
    plus, minus = [free[:,::EVERY,i] for i in (2,3)]
    N = comb(n,2)
    m = round(N*rho)
    mu, sd = targets(b,n,m)
    wz = (fixed-mu)/sd
    u = W-2*rho*(n-2)*M + N*(n-2)*rho**2
    centered = M-N*rho
    chunks = [z.reshape(blocks,-1) for z in (M,W,plus,minus)]
    rhats = [rhat(v) for v in (M,W,plus,minus,wz)]
    def avg(z):
        return z.reshape(blocks,-1).mean(1)
    def cov_lags(z):
        # Fixed 10-lag truncation. No correlations between independent chains.
        z = z-z.mean()
        return np.stack([(z[:, :z.shape[1]-k]*z[:,k:]).mean(1) for k in range(11)],axis=1)
    def hist(z):
        vals, idx = np.unique(z,return_inverse=True)
        return vals,np.array([np.bincount(i,minlength=len(vals)) for i in idx.reshape(blocks,-1)])
    k = np.arange(int(M.min()),int(M.max())+1)
    mass = np.array([np.bincount(row.astype(int)-k[0],minlength=len(k)) for row in chunks[0]])
    v, freq = hist(wz)
    rng = np.random.default_rng(180299 + CELLS.index((name,rho,n)))
    weights = np.vstack((np.ones(blocks),rng.multinomial(blocks,np.ones(blocks)/blocks,REPS)))/blocks
    def var(z):
        c = z-z.mean()
        return weights@avg(c*c)-(weights@avg(c))**2
    def iat(z):
        lag = weights@cov_lags(z)
        lag -= (weights@avg(z-z.mean()))[:,None]**2
        return 2*lag.sum(1)/lag[:,0]-1
    p = rho+weights@avg(centered)/N
    sig = np.sqrt(var(centered))
    # These are E[W]/#wedges-p_tilde^2 and E[C(M,2)-W]/#matchings-p_tilde^2,
    # rearranged before floating-point evaluation to cancel the linear part.
    ca = (weights@avg(u))/(N*(n-2))-(p-rho)**2
    cd = (sig**2/N-p*(1-p)-2*(n-2)*ca)/comb(n-2,2)
    pm = weights@mass/(M.size/blocks)
    ks,local = distances(pm,k,N*p,sig)
    f = weights@freq/(wz.size/blocks)
    right = f.cumsum(1)
    wks = np.maximum(abs(right-ndtr(v)),abs(right-f-ndtr(v))).max(1)
    bias = weights@avg(wz)
    ratio = np.sqrt(var(wz))
    values = np.column_stack((n*ca,n*n*cd,n*(p-rho),n*n*var(plus),n*n*var(minus),
                              iat(chunks[0]),iat(chunks[1]),ks,local,mu+sd*bias,sd*ratio,wks,bias,ratio))
    return dict(zip(NAMES,values.T)),rhats,mu,sd


def fit(rows):
    ans = []
    for group in ("D1-D4","D5"):
        for key,power in METRICS.items():
            batch = {}
            for (name,rho,n), vals in rows.items():
                if (name=="D5") != (group=="D5"):
                    continue
                z = vals["sd_ratio"]-1 if key=="sd_error" else vals[key]
                batch.setdefault(n,[]).append(abs(z)*float(n)**power)
            sizes = np.array(sorted(batch))
            x = np.log(sizes)
            xc = x-x.mean()
            y = np.log(np.array([np.mean(batch[n],axis=0) for n in sizes]))
            slopes = xc@y/(xc@xc)
            residual = y[:,0]-y[:,0].mean()-xc*slopes[0]
            ans.append(dict(group=group, metric=key, slope=slopes[0],
                            bootstrap_se=np.std(slopes[1:],ddof=1),
                            regression_se=np.sqrt((residual@residual)/((len(x)-2)*(xc@xc))),
                            **{f"n{n}":np.exp(y[i,0]) for i,n in enumerate(sizes)}))
    return ans


def main():
    start = perf_counter()
    rows, data = [], {}
    for cell in CELLS:
        name, rho, n = cell
        b = parameters(name,rho)
        q = rho*(1-rho)
        with np.load(filename(*cell)) as raw:
            vals, rhats, mu, sd = summarize(raw,n,rho,b,name)
            noise = reference(raw["free"][:,:,0],cell)
            samples = raw["fixed"].size
            accept = raw["rates"].mean()
        data[cell]=vals
        lam = -2*q*np.sum((E[1:]-1)*E[1:]*b[1:]/AUT[1:]*rho**(E[1:]-2))
        adjlim = q*(tau(b,rho)-1)
        dislim = 2*(q/(1-lam)-q-2*adjlim)
        a,c = majorant(b)
        r = johnson(n,a/n,c/n**2) if alpha(b)<1 else (None,None,None)
        row = dict(model=name,rho=rho,n=n,N=comb(n,2),M=round(comb(n,2)*rho),draws=samples,
                   q_draws=samples//EVERY, alpha=alpha(b),beta_edge=b[0],phi_prime=lam,
                   tau=tau(b,rho),adj_limit=adjlim,dis_limit=dislim,
                   adj_bound=n*r[1]/4 if r[1] else "",dis_bound=n*n*r[2]/4 if r[2] else "",
                   target_mean=mu,target_sd=sd,swap_accept=accept,
                   **dict(zip(("rhat_m","rhat_w","rhat_plus","rhat_minus","rhat_fixed"),rhats)))
        row.update(noise)
        for key,v in vals.items():
            row[key]=v[0]
            row[key+"_se"]=v[1:].std(ddof=1)
        row["mean_abs"]=abs(row["mean"])
        row["mean_abs_se"]=abs(vals["mean"][1:]).std(ddof=1)
        rows.append(row)
        print(cell, "max split Rhat", max(rhats),flush=True)
    write("simulation.csv",rows)
    write("fits.csv",fit(data))
    print("analysis seconds",perf_counter()-start)


if __name__ == "__main__":
    main()
