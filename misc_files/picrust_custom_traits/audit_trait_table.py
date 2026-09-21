#!/usr/bin/env python3
"""Ground-truth audit of build_custom_trait_table.py.

For a small set of genomes this prints the complete decision trail for every
CAZyme gene (tokens -> families -> matched dbCAN-sub rows -> EC candidates ->
threshold decision -> final trait column), independently recomputes the
genome's trait-table row, and diffs that against the committed table.

It reports the CURRENT family-level matching used in production and, side by
side, what the older exact-subfamily-name rule would have given, so the effect
of the matching rule stays visible per gene.

Usage: python3 audit_trait_table.py ACC [ACC ...]
"""
import csv
import os
import re
import sys
from collections import defaultdict

PUL_DIR = "analyses/picrust_custom_traits/bacref_pul_prediction"
TRAIT_TABLE = "analyses/picrust_custom_traits/custom_trait_table.tsv"

DIGESTIVE_RE = re.compile(r"^(GH|PL|CE)\d+")
RATIO_THRESHOLD = 0.70
MIN_MULTI_SUPPORT = 5


def load_signalp_positive(path):
    """Mirrors the production loader exactly, but also returns the OTHER calls
    so the audit can show why a gene was dropped."""
    positive, other = set(), set()
    if not os.path.isfile(path):
        return positive, other
    with open(path) as f:
        header = f.readline()
        if not header.startswith("# ID"):
            header = f.readline()
        cols = header.rstrip("\n").split("\t")
        id_idx = cols.index("# ID") if "# ID" in cols else 0
        pred_idx = cols.index("Prediction") if "Prediction" in cols else 1
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(id_idx, pred_idx):
                continue
            fields = parts[id_idx].split("|")
            if len(fields) < 3:
                continue
            pid = fields[2]
            if parts[pred_idx] == "OTHER":
                other.add(pid)
            else:
                positive.add(pid)
    return positive, other


def load_dbcan_sub(path):
    by_protein = defaultdict(list)
    if not os.path.isfile(path):
        return by_protein
    with open(path) as f:
        next(f, None)  # header row
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            by_protein[parts[5]].append((parts[0], parts[2]))
    return by_protein


def parse_ec_field(ec_field):
    if ec_field in ("-", ""):
        return []
    pairs = []
    for item in ec_field.split("|"):
        if ":" not in item:
            continue
        ec, cnt = item.rsplit(":", 1)
        try:
            pairs.append((ec, int(cnt)))
        except ValueError:
            continue
    return pairs


def gene_domain_tokens(gene_annotation):
    return [x.split("+")[0] for x in gene_annotation.split("|")[1:]]


def resolve_family_ec(candidates):
    """Returns (suffix, reason) so the audit can explain each decision."""
    if not candidates:
        return "unresolved", "no EC candidates"
    if len(candidates) == 1:
        return candidates[0][0], "single candidate (support=%d)" % candidates[0][1]
    total = sum(c for _, c in candidates)
    top_ec, top_count = max(candidates, key=lambda x: x[1])
    ratio = top_count / total
    if total >= MIN_MULTI_SUPPORT and ratio >= RATIO_THRESHOLD:
        return top_ec, "multi: top %d/%d = %.2f >= %.2f and total >= %d" % (
            top_count, total, ratio, RATIO_THRESHOLD, MIN_MULTI_SUPPORT)
    why = []
    if total < MIN_MULTI_SUPPORT:
        why.append("total %d < %d" % (total, MIN_MULTI_SUPPORT))
    if ratio < RATIO_THRESHOLD:
        why.append("ratio %.2f < %.2f" % (ratio, RATIO_THRESHOLD))
    return "unresolved", "multi: " + " and ".join(why)


def audit_genome(acc, verbose=True):
    gdir = os.path.join(PUL_DIR, acc)
    cgc_path = os.path.join(gdir, "cgc_standard_out.tsv")
    sp_path = os.path.join(gdir, "signalp", "prediction_results.txt")
    sub_path = os.path.join(gdir, "dbCANsub_hmm_results.tsv")

    print("=" * 78)
    print("GENOME:", acc)
    print("=" * 78)

    if not os.path.isfile(cgc_path):
        print("  no cgc_standard_out.tsv -> production returns {} (all-zero row)")
        return {}, {}

    sp_pos, sp_other = load_signalp_positive(sp_path)
    sub = load_dbcan_sub(sub_path)
    print("  signal-peptide-positive proteins: %d" % len(sp_pos))
    print("  OTHER (no signal peptide) proteins: %d" % len(sp_other))
    print("  proteins with dbCAN-sub rows: %d" % len(sub))

    if not sp_pos:
        print("  -> production returns {} (all-zero row)")
        return {}, {}

    counts, counts_exact = {}, {}
    n_rows = n_digestive = n_kept = 0

    with open(cgc_path) as f:
        header = f.readline().rstrip("\n").split("\t")
        gt_idx = header.index("Gene Type")
        pid_idx = header.index("Protein ID")
        ga_idx = header.index("Gene Annotation")
        cgc_idx = header.index("CGC#")

        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(gt_idx, pid_idx, ga_idx, cgc_idx):
                continue
            gtype, pid, ga, cgc = parts[gt_idx], parts[pid_idx], parts[ga_idx], parts[cgc_idx]
            n_rows += 1

            tokens = gene_domain_tokens(ga)
            family_tokens = defaultdict(list)
            for t in tokens:
                m = DIGESTIVE_RE.match(t)
                if m:
                    family_tokens[m.group(0)].append(t)
            if family_tokens:
                n_digestive += 1

            has_sp = pid in sp_pos
            if not (family_tokens and has_sp):
                continue
            n_kept += 1

            gene_rows = sub.get(pid, [])
            if verbose:
                print("\n  GENE %s  (%s)  Gene Type=%s" % (pid, cgc, gtype))
                print("    Gene Annotation : %s" % ga)
                print("    tokens          : %s" % tokens)
                print("    digestive fams  : %s" % dict(family_tokens))
                print("    signal peptide  : YES")
                print("    dbCAN-sub rows  : %s" % (gene_rows if gene_rows else "(none)"))

            for fam, toks in family_tokens.items():
                merged = {}
                matched_fam = []
                for name, ecf in gene_rows:
                    if name.split("_")[0] == fam:
                        matched_fam.append(name)
                        for ec, c in parse_ec_field(ecf):
                            merged[ec] = merged.get(ec, 0) + c
                suffix, reason = resolve_family_ec(list(merged.items()))
                col = "%s_%s" % (fam, suffix)
                counts[col] = counts.get(col, 0) + 1

                tok_set = set(toks)
                merged_x = {}
                for name, ecf in gene_rows:
                    if name in tok_set:
                        for ec, c in parse_ec_field(ecf):
                            merged_x[ec] = merged_x.get(ec, 0) + c
                suffix_x, reason_x = resolve_family_ec(list(merged_x.items()))
                col_x = "%s_%s" % (fam, suffix_x)
                counts_exact[col_x] = counts_exact.get(col_x, 0) + 1

                if verbose:
                    flag = "   <-- fixed by family-level matching" if col != col_x else ""
                    print("    family %s:" % fam)
                    print("      [production] family match %s -> EC candidates %s"
                          % (matched_fam if matched_fam else "(none)", merged if merged else "{}"))
                    print("      [production] -> %-24s (%s)%s" % (col, reason, flag))
                    print("      [old exact ] -> %-24s (%s)" % (col_x, reason_x))

    print("\n  SUMMARY for %s" % acc)
    print("    CGC gene rows (any Gene Type)          : %d" % n_rows)
    print("    ... carrying a digestive (GH/PL/CE) fam: %d" % n_digestive)
    print("    ... AND signal-peptide positive (kept) : %d" % n_kept)
    print("    trait counts [production]: %s" % dict(sorted(counts.items())))
    print("    trait counts [old exact ]: %s" % dict(sorted(counts_exact.items())))
    print("    row total [production]=%d  [old exact]=%d"
          % (sum(counts.values()), sum(counts_exact.values())))
    return counts, counts_exact


def compare_to_table(acc, recomputed):
    """Diff the independently recomputed row against the committed table."""
    with open(TRAIT_TABLE) as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        for row in reader:
            if row[0] != acc:
                continue
            actual = {header[i]: int(row[i]) for i in range(1, len(row)) if int(row[i]) != 0}
            print("\n  TABLE CHECK for %s" % acc)
            print("    committed table row : %s" % dict(sorted(actual.items())))
            print("    recomputed here     : %s" % dict(sorted(recomputed.items())))
            print("    MATCH" if actual == recomputed else "    *** MISMATCH ***")
            return
    print("\n  %s not found in trait table" % acc)


if __name__ == "__main__":
    for acc in sys.argv[1:]:
        cur, _ = audit_genome(acc)
        compare_to_table(acc, cur)
        print()
