"""Portable NumPy implementation of the same swap and heat-bath chains."""
from math import exp
import numpy as np


def random_words(seed):
    """The standard mt19937_64 recurrence. NumPy's built-in MT uses 32-bit words.

    Matching the C++ stream lets the tests compare entire trajectories.
    """
    state = [int(seed)]
    for i in range(1, 312):
        prev = state[-1]
        state.append((6364136223846793005*(prev ^ (prev >> 62))+i) % 2**64)
    x = np.array(state, dtype=np.uint64)
    while True:
        # The second half depends on the refreshed first half, including
        # the wrap-around low bits in the last word.
        for start in (0, 156):
            part = x[start:start+156]
            other = x[156-start:312-start]
            nxt = np.append(part[1:], other[0])
            z = (part & 0xFFFFFFFF80000000) | (nxt & 0x7FFFFFFF)
            part[:] = other ^ (z >> 1) ^ ((z & 1)*0xB5026F5AA96619E9)
        z = x ^ ((x >> 29) & 0x5555555555555555)
        z ^= (z << 17) & 0x71D67FFFEDA60000
        z ^= (z << 37) & 0xFFF7EEE000000000
        yield from (z ^ (z >> 43)).tolist()


def index(words, count):
    limit = 2**32 % count
    while True:
        z = (next(words) >> 32)*count
        if z % 2**32 >= limit:
            return z >> 32


def numpy_sample(n, state, b, seed, burn, stride, draws, fixed):
    """Row-major upper triangle as in I5. Mutate state and return counts and move rate."""
    words = random_words(seed)
    i, j = np.triu_indices(n, 1)
    a = np.zeros((n, n), dtype=np.int64)
    a[i, j] = a[j, i] = state
    deg = a.sum(axis=1)
    m = int(state.sum())
    w = int((deg*(deg-1)//2).sum())
    changes = 0
    if not fixed:
        # I3_k2_simulation.glauber_k2, with a fixed scan order for replay.
        out = np.empty((draws, 2), dtype=np.int64)
        edges = list(zip(i.tolist(), j.tolist()))
        for step in range(burn+stride*draws):
            for k, (u, v) in enumerate(edges):
                old = int(state[k])
                r = int(deg[u]+deg[v])-2*old
                df = b[0]+b[1]*r/n+b[2]*(m-old-r)/(n*n)
                new = int((next(words) >> 11)*2**-53 < 1/(1+exp(df)))
                if new != old:
                    state[k] = new
                    deg[u] += new-old
                    deg[v] += new-old
                    m += new-old
                    w += (new-old)*r
                    changes += step >= burn
            if step >= burn and (step+1-burn) % stride == 0:
                out[(step-burn)//stride] = m, w
        return out, changes/(stride*draws*len(state))

    yes, no = np.flatnonzero(state).tolist(), np.flatnonzero(1-state).tolist()
    paths = bool(b[3] or b[4])
    triangles, stars = paths or bool(b[1]), paths or bool(b[2])
    # Full initial counts, with P4 counted by its central edge.
    t = int(((a @ a)*a).sum()//6) if triangles else 0
    h = int((deg*(deg-1)*(deg-2)//6).sum()) if stars else 0
    p = int(((deg[i]-1)*(deg[j]-1)*state).sum())-3*t if paths else 0
    out = np.full((draws, 6), -1, dtype=np.int64)

    def cost(u, v):
        x, y = int(deg[u]), int(deg[v])
        dt = int(a[u] @ a[v]) if triangles else 0
        dh = (x*(x-1)+y*(y-1))//2 if stars else 0
        dp = x*y+int((a[u]+a[v]) @ (deg-1))-3*dt if paths else 0
        return x+y, dt, dh, dp

    for step in range(burn+stride*draws):
        left, right = index(words, m), index(words, len(no))
        old, new = yes[left], no[right]
        u, v, r, s = i[old], j[old], i[new], j[new]
        a[u, v] = a[v, u] = 0
        deg[u] -= 1
        deg[v] -= 1
        dw, dt, dh, dp = (x-y for x, y in zip(cost(r, s), cost(u, v)))
        ds = (m-2)*dw-3*dt-3*dh-2*dp
        df = (b[0]/n-b[5]/n**2)*dw + b[1]*dt/n + (b[2]*dh+b[3]*dp)/n**2 + b[4]*ds/n**3
        if (next(words) >> 11)*2**-53 < exp(min(0, -df)):
            yes[left], no[right] = new, old
            state[old], state[new] = 0, 1
            w, t, h, p = w+dw, t+dt, h+dh, p+dp
            u, v = r, s
            changes += step >= burn
        a[u, v] = a[v, u] = 1
        deg[u] += 1
        deg[v] += 1
        if step >= burn and (step+1-burn) % stride == 0:
            row = out[(step-burn)//stride]
            row[:2] = m, w
            if triangles:
                row[2] = t
            if stars:
                row[3] = h
            if paths:
                row[4:] = p, (m-2)*w-3*t-3*h-2*p
    return out, changes/(stride*draws)
