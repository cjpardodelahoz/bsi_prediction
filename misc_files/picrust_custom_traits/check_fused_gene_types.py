#!/usr/bin/env python3
"""Check whether Gene Type for fused CAZyme+TC/TF genes is arbitrary, by
counting how the same kind of fused annotation gets typed."""
import os
import re
import sys
from collections import Counter

PUL_DIR = "analyses/picrust_custom_traits/bacref_pul_prediction"
GENOME_LIST = "misc_files/picrust_custom_traits/bacteria_genomes.txt"
DIGESTIVE_RE = re.compile(r"^(GH|PL|CE)\d+")

limit = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
with open(GENOME_LIST) as f:
    genomes = [l.strip() for l in f if l.strip()][:limit]

type_of_fused = Counter()
fused_examples = {}
sp_gain = 0

for acc in genomes:
    gdir = os.path.join(PUL_DIR, acc)
    cgc = os.path.join(gdir, "cgc_standard_out.tsv")
    if not os.path.isfile(cgc):
        continue
    sp = set()
    sp_path = os.path.join(gdir, "signalp", "prediction_results.txt")
    if os.path.isfile(sp_path):
        with open(sp_path) as f:
            lines = f.readlines()[2:]
        for line in lines:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2 and p[1] != "OTHER":
                fl = p[0].split("|")
                if len(fl) >= 3:
                    sp.add(fl[2])

    with open(cgc) as f:
        h = f.readline().rstrip("\n").split("\t")
        gi, pi, ai = h.index("Gene Type"), h.index("Protein ID"), h.index("Gene Annotation")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) <= max(gi, pi, ai):
                continue
            gtype, pid, ga = p[gi], p[pi], p[ai]
            if "+" not in ga:
                continue
            # a fused annotation that contains a digestive CAZyme domain
            toks = [x.split("+")[0] for x in ga.split("|")[1:]]
            has_dig = any(DIGESTIVE_RE.match(t) for t in toks)
            if not has_dig:
                continue
            type_of_fused[gtype] += 1
            fused_examples.setdefault(gtype, ga)
            if gtype != "CAZyme" and pid in sp:
                sp_gain += 1

print("Gene Type assigned to FUSED annotations containing a digestive CAZyme domain:")
for t, n in type_of_fused.most_common():
    print("  %-8s %7d   e.g. %s" % (t, n, fused_examples[t]))
print()
print("Fused digestive CAZyme genes currently SKIPPED (type != CAZyme) that")
print("are also signal-peptide positive (i.e. counts we are losing): %d" % sp_gain)
