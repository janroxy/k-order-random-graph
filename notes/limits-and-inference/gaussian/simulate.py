"""Generate the full grid with fixed independent seeds, caching each pair of chains."""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from math import comb, exp, sqrt
from time import perf_counter

import numpy as np

from sampler import ORBITS, WORK, sample

SEED = 20261221
RHO_STAR = 0.5
for _ in range(80):  # contraction for A, logit(p) = -0.5 + 2p
    RHO_STAR = 1/(1+exp(0.5-2*RHO_STAR))


@dataclass(frozen=True)
class Case:
    family: str
    n: int
    rho: float
    orbit: str
    value: int

    @property
    def name(self):
        return f"{self.family}_{self.n}_{self.rho:.1f}_{self.orbit}_{self.value}"

    @property
    def beta(self):
        return -self.value/sqrt(self.n) if self.family == "local" else self.value

    def params(self):
        if self.family == "line":
            return [0.5, -1, 0] if self.orbit == "A" else [0.5+RHO_STAR, -1, -2]
        return [self.beta if o == self.orbit else 0 for o in ORBITS]

    def schedule(self):
        size = comb(self.n, 2)
        if self.family == "line":
            return 48, 1, 1536
        if self.family == "cubic":
            return 10*size, round(0.12*size), 1024
        return 10*size, round((0.22 if self.n <= 400 else 0.13)*size), 1536


def cases():
    for n in (100, 200, 400, 800):
        for rho in (0.3, 0.5):
            for b in (-2, -1, 0, 1, 2):
                yield Case("fixed", n, rho, "P3", b)
            for c in (4, 8, 16):
                yield Case("local", n, rho, "P3", c)
    for n in (100, 200, 400):
        for orbit in ORBITS[1:5]:
            for b in (-2, 2):
                yield Case("cubic", n, 0.5, orbit, b)
    for n in (60, 120, 240, 480):
        for label in "AB":
            yield Case("line", n, RHO_STAR, label, -1)


def generate(lib, index, case):
    start = perf_counter()
    fixed = case.family != "line"
    size = comb(case.n, 2)
    result, rates = [], []
    for chain in range(2):
        seed = SEED + 2*index + chain
        graph = np.zeros(size, np.uint8)
        if fixed:
            graph[:round(case.rho*size)] = 1
            if chain:
                np.random.default_rng(seed).shuffle(graph)
        else:
            graph.fill(chain)
        out, rate = sample(lib, case.n, graph, case.params(), seed, *case.schedule(), fixed)
        result.append(out)
        rates.append(rate)
    elapsed = perf_counter()-start
    tmp = WORK / (case.name+".tmp.npz")
    np.savez(tmp, traces=result, rates=rates, seconds=elapsed)
    tmp.replace(WORK / (case.name+".npz"))
    print(f"{case.name}  {elapsed:.2f} s", flush=True)


def simulate(lib, resume=False):
    grid = list(enumerate(cases()))
    # Run the larger cases first to balance the two workers.
    grid.sort(key=lambda pair: -pair[1].n**2 * (5 if pair[1].family in ('line','cubic') else 1))
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(generate, lib, i, c) for i, c in grid
                if not (resume and (WORK / (c.name+".npz")).exists())]
        for job in jobs:
            job.result()
