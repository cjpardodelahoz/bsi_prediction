#!/usr/bin/env python3
"""Find compact genomes (few trait-contributing genes) that still exhibit the
exact-match vs family-match discrepancy, for use as walkthrough examples."""
import os
import sys
from collections import defaultdict

sys.path.insert(0, "misc_files/picrust_custom_traits")
from audit_trait_table import (
    PUL_DIR, load_signalp_positive, load_dbcan_sub, parse_ec_field,
    gene_domain_tokens, resolve_family_ec, DIGESTIVE_RE,
)

with open("misc_files/picrust_custom_traits/bacteria_genomes.txt") as f:
    genomes = [l.strip() for l in f if l.strip()]

best = []
for acc in genomes[:6000]:
    gdir = os.path.join(PUL_DIR, acc)
    cgc = os.path.join(gdir, "cgc_standard_out.tsv")
    if not os.path.isfile(cgc):
        continue
    sp, _ = load_signalp_positive(os.path.join(gdir, "signalp", "prediction_results.txt"))
    if not sp:
        continue
    sub = load_dbcan_sub(os.path.join(gdir, "dbCANsub_hmm_results.tsv"))
    kept = diff = 0
    with open(cgc) as f:
        h = f.readline().rstrip("\n").split("\t")
        gi, pi, ai = h.index("Gene Type"), h.index("Protein ID"), h.index("Gene Annotation")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) <= max(gi, pi, ai) or p[gi] != "CAZyme":
                continue
            if p[pi] not in sp:
                continue
            ft = defaultdict(list)
            for t in gene_domain_tokens(p[ai]):
                m = DIGESTIVE_RE.match(t)
                if m:
                    ft[m.group(0)].append(t)
            if not ft:
                continue
            rows = sub.get(p[pi], [])
            for fam, toks in ft.items():
                kept += 1
                ts = set(toks)
                m1, m2 = {}, {}
                for n, e in rows:
                    if n in ts:
                        for ec, c in parse_ec_field(e):
                            m1[ec] = m1.get(ec, 0) + c
                    if n.split("_")[0] == fam:
                        for ec, c in parse_ec_field(e):
                            m2[ec] = m2.get(ec, 0) + c
                if resolve_family_ec(list(m1.items()))[0] != resolve_family_ec(list(m2.items()))[0]:
                    diff += 1
    if diff >= 1 and kept <= 5:
        best.append((acc, kept, diff))
    if len(best) >= 10:
        break

for b in best:
    print(b)
