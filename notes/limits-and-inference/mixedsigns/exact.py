"""Exhaustive sums, not Markov chain estimates. Float64 arithmetic, integer combinatorics."""
from itertools import combinations
from math import comb
from time import perf_counter
import numpy as np
from scipy import sparse
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh
from scipy.special import expit
from model import ORB, V, parameters, phi2, alpha, bounds, majorant, connected, write


def copies(n):
    edges = list(combinations(range(n), 2))
    ans = [[] for _ in ORB]
    for k in (1, 2, 3):
        for ids in combinations(range(len(edges)), k):
            deg = np.bincount([v for i in ids for v in edges[i]])
            code = tuple(sorted(deg[deg > 0]))
            j = {(1,1):0, (1,1,2):1, (2,2,2):2, (1,1,1,3):3, (1,1,2,2):4,
                 (1,1,1,1,2):5, (1,1,1,1):6, (1,)*6:7}[code]
            ans[j].append(sum(1 << i for i in ids))
    return edges, ans


def transform(v, upper=False):
    a = v.copy()
    for i in range(len(a).bit_length()-1):
        left, right = a.reshape(-1, 2, 1 << i).transpose(1, 0, 2)
        if upper:
            left += right
        else:
            right += left
    return a


def all_counts(n):
    edges, masks = copies(n)
    size = 1 << len(edges)
    counts = np.zeros((8, size), dtype=np.int16)
    for i, support in enumerate(masks):
        counts[i, support] = 1
        counts[i] = transform(counts[i])
    return edges, masks, counts


def spectral(energy, N):
    # Symmetric conjugate of the heat-bath transition matrix.
    ids = np.arange(len(energy), dtype=np.int32)
    diag = np.zeros_like(energy)
    part = []
    for i in range(N):
        lo = ids[(ids & (1 << i)) == 0]
        hi = lo+(1 << i)
        p = expit(energy[lo]-energy[hi])
        diag[lo] += 1-p
        diag[hi] += p
        part.append((lo, hi, np.sqrt(p*(1-p))))
    r, c, data = (np.concatenate(z) for z in zip(*part))
    upper = sparse.csr_matrix((data, (r, c)), shape=(len(ids),)*2)
    H = (upper+upper.T+sparse.diags(diag))/N
    if N == 10:
        val, vec = eigh(H.toarray(), subset_by_index=[len(ids)-2, len(ids)-1])
    else:
        val, vec = eigsh(H, k=2, which="LA", tol=1e-11, ncv=40,
                         v0=np.random.default_rng(576).normal(size=len(ids)))
    assert abs(val[-1]-1) < 1e-10
    return 1-val[0], np.linalg.norm(H@vec[:, 0]-val[0]*vec[:, 0])


def influences(energy, edges, n):
    # Every ordered edge pair. For n=7 exploit vertex relabelling for the sup.
    N = len(edges)
    adj = np.array([[len(set(x)&set(y)) == 1 for y in edges] for x in edges])
    C = np.zeros((N, N))
    ids = np.arange(len(energy), dtype=np.int32)
    cache = {}
    for i in range(N):
        lo = ids[(ids & (1 << i)) == 0]
        field = energy[lo+(1 << i)]-energy[lo]
        probs = expit(-field)
        for j in range(N):
            if i == j:
                continue
            typ = adj[i, j]
            if n < 7 or typ not in cache:
                halves = probs.reshape(-1, 2, 1 << (j-(j > i)))
                cache[typ] = np.abs(halves[:, 1]-halves[:, 0]).max()
            C[i, j] = cache[typ]
        if n == 7 and len(cache) == 2:
            C = np.where(adj, cache[True], cache[False])
            np.fill_diagonal(C, 0)
            break
    return C, adj


def covariance(weights, W, masks, C):
    # Every labelled edge, wedge, triangle, plus W, including the diagonal.
    N = len(C)
    support = np.array(sum(masks[:3], []), dtype=int)
    names = [name for name, group in zip(ORB, masks[:3]) for _ in group]+["W"]
    inc = ((support[:, None] >> np.arange(N)) & 1).astype(float)
    osc = np.vstack((inc, inc[N:N+len(masks[1])].sum(axis=0)))
    sup = transform(weights, True)
    avg = np.r_[sup[support], weights@W]
    raw = np.empty((len(avg),)*2)
    raw[:-1, :-1] = sup[support[:, None] | support]
    sw = transform(weights*W, True)
    raw[-1, :-1] = raw[:-1, -1] = sw[support]
    raw[-1, -1] = (weights*W)@W
    bound = osc@np.linalg.inv(np.eye(N)-C.T)@osc.T/4
    ratio = np.abs(raw - np.outer(avg, avg))/bound
    i, j = np.unravel_index(ratio.argmax(), ratio.shape)
    worst = ratio[i, j]
    np.fill_diagonal(ratio, 0)
    return worst, names[i]+"-"+names[j], ratio.max(), len(names)


def assess(n, name, rho, edges, masks, counts):
    N = len(edges)
    b = parameters(name, rho)
    mu = b*n**(2.-V)
    energy = sum(x*row for x, row in zip(mu, counts))
    weights = np.exp(energy.min()-energy)
    weights /= weights.sum()
    C, adj = influences(energy, edges, n)
    a, d = bounds(b, n)
    x, y = C[adj].max(), C[~adj].max()
    assert x <= a+1e-12 and y <= d+1e-12
    assert np.max(abs(C-C.T)) < 1e-12 and C.sum(axis=1).max() <= alpha(b)+1e-12
    M, W = counts[:2]
    ratio, who, off, funcs = covariance(weights, W, masks, C)
    assert ratio < 1+1e-10
    gap, err = spectral(energy, N) if n < 7 else (None, None)
    if gap is not None:
        assert gap >= (1-alpha(b))/N-1e-11 and err < 1e-9
    # Compare independently counted orbit energies with the four-term reduction.
    coeff = np.array([connected(b, n, m) for m in range(N+1)])*n**(2.-V[1:5])
    reduced = sum(coeff[M, j]*counts[j+1] for j in range(4))
    delta = energy-reduced
    mx = np.full(N+1, -np.inf)
    mn = -mx
    np.maximum.at(mx, M, delta)
    np.minimum.at(mn, M, delta)
    def cond(en):
        v = np.exp(-en)
        # Pairwise summation avoids a long sequential bincount roundoff.
        z = np.array([v[M == m].sum() for m in range(N+1)])
        return v/z[M]
    diff = np.abs(cond(energy)-cond(reduced))
    tv = np.bincount(M, diff).max()/2
    assert (mx-mn).max() < 5e-12 and tv < 5e-13, ((mx-mn).max(), tv)
    p = (weights@M)/N
    field = energy[1::2]-energy[::2]
    mean = field@(weights[1::2]+weights[::2])
    A, B = majorant(b)
    print(n, name, "C2", ratio, "C3", gap, "C4", tv, flush=True)
    return dict(n=n, model=name, rho=rho, alpha=alpha(b), beta_edge=b[0], states=2**N,
                C_adj=x, finite_adj=a, coarse_adj=A/n, C_dis=y, finite_dis=d, coarse_dis=B/n**2,
                functions=funcs, max_ratio=ratio, maximizer=who, off_diagonal=off,
                gap=gap, gap_lower=(1-alpha(b))/N, eig_residual=err,
                max_energy_spread=(mx-mn).max(), max_conditional_tv=tv, max_atom_diff=diff.max(),
                mean_delta=mean, leading=-phi2(b,p), n_delta_err=n*(mean+phi2(b,p)),
                p_tilde=p, phi=expit(phi2(b,p)), n_self_err=n*(p-expit(phi2(b,p))),
                n_mean_err=n*(p-rho))


def main():
    start = perf_counter()
    rows = []
    for n in (5, 6, 7):
        items = all_counts(n)
        for name, rho in (("D1", .3), ("D2", .5), ("D3", .5), ("CX", .3)):
            rows.append(assess(n, name, rho, *items))
        write("exact.csv", rows)
        del items
    print("C seconds", perf_counter()-start)


if __name__ == "__main__":
    main()
