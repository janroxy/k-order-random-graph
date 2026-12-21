"""Build yeast protein-interaction edge lists from a BioGRID tab3 organism file.

Input: BIOGRID-ORGANISM-Saccharomyces_cerevisiae_S288c-<release>.tab3.txt
Kept rows: Experimental System Type == 'physical', both interactors from
taxon 559292 (S. cerevisiae S288c), A != B. Proteins are identified by
BioGRID ID; pairs are unordered.

Outputs (whitespace edge lists 'u v'):
  yeast_physical_all.txt   every pair with at least one physical record
  yeast_physical_hc.txt    'high confidence': pairs reported in at least two
                           distinct publications (Publication Source)
Usage: python I5_biogrid_yeast.py <tab3 file> <output dir>
"""
import collections
import csv
import os
import sys


def build(path, outdir):
    pubs = collections.defaultdict(set)
    systems = collections.Counter()
    n_rows = 0
    with open(path, newline="") as fh:
        rd = csv.reader(fh, delimiter="\t")
        header = next(rd)
        col = {h: i for i, h in enumerate(header)}
        iA, iB = col["BioGRID ID Interactor A"], col["BioGRID ID Interactor B"]
        it, ip = col["Experimental System Type"], col["Publication Source"]
        oA, oB = col["Organism ID Interactor A"], col["Organism ID Interactor B"]
        isys = col["Experimental System"]
        for row in rd:
            if row[it] != "physical" or row[oA] != "559292" or row[oB] != "559292":
                continue
            a, b = row[iA], row[iB]
            if a == b:
                continue
            n_rows += 1
            systems[row[isys]] += 1
            pubs[(a, b) if a < b else (b, a)].add(row[ip])
    os.makedirs(outdir, exist_ok=True)
    out = {}
    for name, keep in (("all", lambda s: True), ("hc", lambda s: len(s) >= 2)):
        p = os.path.join(outdir, f"yeast_physical_{name}.txt")
        k = 0
        with open(p, "w") as fh:
            for (a, b), s in pubs.items():
                if keep(s):
                    fh.write(f"{a} {b}\n"); k += 1
        out[name] = (p, k)
    return n_rows, systems, out


if __name__ == "__main__":
    n_rows, systems, out = build(sys.argv[1], sys.argv[2])
    print("physical yeast-yeast rows (no self):", n_rows)
    for s, c in systems.most_common(8):
        print(f"  {s}: {c}")
    for name, (p, k) in out.items():
        print(name, k, "pairs ->", p)
