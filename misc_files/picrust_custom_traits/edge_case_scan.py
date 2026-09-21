#!/usr/bin/env python3
"""Probe the format assumptions made by build_custom_trait_table.py across the
reference genomes, to surface edge cases the filtering may not account for.

Each check reports counts plus concrete examples, so a violation points
straight at the offending genome/gene. Run from the HPC project root.

Usage: python3 edge_case_scan.py [n_genomes]   (0/omitted = all)
"""
import os
import re
import sys
from collections import Counter, defaultdict

PUL_DIR = "analyses/picrust_custom_traits/bacref_pul_prediction"
GENOME_LIST = "misc_files/picrust_custom_traits/bacteria_genomes.txt"

# Mirrors the production script's family regex (anchored at token start).
DIGESTIVE_RE = re.compile(r"^(GH|PL|CE)\d+")
# Deliberately unanchored: catches digestive families the tokeniser may drop.
DIGESTIVE_ANYWHERE_RE = re.compile(r"(GH|PL|CE)\d+")

limit = int(sys.argv[1]) if len(sys.argv) > 1 else 0

with open(GENOME_LIST) as f:
    genomes = [l.strip() for l in f if l.strip()]
if limit:
    genomes = genomes[:limit]

stats = Counter()
examples = defaultdict(list)


def note(key, example=None, cap=5):
    stats[key] += 1
    if example is not None and len(examples[key]) < cap:
        examples[key].append(example)


for acc in genomes:
    gdir = os.path.join(PUL_DIR, acc)
    cgc_path = os.path.join(gdir, "cgc_standard_out.tsv")
    sp_path = os.path.join(gdir, "signalp", "prediction_results.txt")
    sub_path = os.path.join(gdir, "dbCANsub_hmm_results.tsv")

    has_cgc = os.path.isfile(cgc_path)
    has_sp = os.path.isfile(sp_path)
    has_sub = os.path.isfile(sub_path)

    stats["genomes_scanned"] += 1
    if not has_cgc:
        note("A_no_cgc_file", acc)
        continue
    if not has_sp:
        note("A_cgc_but_no_signalp_file", acc)
    if not has_sub:
        note("A_cgc_but_no_dbcansub_file", acc)

    # ---- dbCAN-sub file structure ----
    sub_by_protein = defaultdict(list)
    sub_families_by_protein = defaultdict(set)
    if has_sub:
        with open(sub_path) as f:
            for lineno, line in enumerate(f):
                parts = line.rstrip("\n").split("\t")
                if lineno == 0 and parts:
                    looks_like_data = re.match(r"^(GH|PL|CE|CBM|GT|AA)\d", parts[0])
                    if not looks_like_data:
                        note("B_dbcansub_possible_header", (acc, parts[:3]))
                if len(parts) < 6:
                    note("B_dbcansub_short_row", (acc, len(parts), parts[:3]))
                    continue
                name, ecf, pid = parts[0], parts[2], parts[5]
                sub_by_protein[pid].append((name, ecf))
                sub_families_by_protein[pid].add(name.split("_")[0])
                if ecf not in ("-", ""):
                    for item in ecf.split("|"):
                        if ":" not in item:
                            note("C_ec_item_without_colon", (acc, name, ecf))
                        else:
                            ec, cnt = item.rsplit(":", 1)
                            if not cnt.isdigit():
                                note("C_ec_count_not_int", (acc, name, ecf))
                            if not re.match(r"^[\d\.\-]+$", ec):
                                note("C_ec_weird_chars", (acc, name, ecf))

    # ---- SignalP structure ----
    if has_sp:
        with open(sp_path) as f:
            lines = f.readlines()
        if len(lines) < 2:
            note("D_signalp_file_too_short", acc)
        else:
            hdr = lines[1].rstrip("\n").split("\t")
            if hdr[0] != "# ID":
                note("D_signalp_header_unexpected", (acc, hdr[:3]))
            for line in lines[2:]:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2:
                    continue
                fields = parts[0].split("|")
                if len(fields) < 3:
                    note("D_signalp_id_too_few_fields", (acc, parts[0][:80]))
                    continue
                if " " in fields[2]:
                    note("D_signalp_pid_contains_space", (acc, fields[2][:60]))

    # ---- cgc_standard_out structure ----
    with open(cgc_path) as f:
        header = f.readline().rstrip("\n").split("\t")
        try:
            gt_idx = header.index("Gene Type")
            pid_idx = header.index("Protein ID")
            ga_idx = header.index("Gene Annotation")
            cgc_idx = header.index("CGC#")
        except ValueError:
            note("E_cgc_header_missing_cols", (acc, header))
            continue

        seen_protein = defaultdict(set)
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(gt_idx, pid_idx, ga_idx, cgc_idx):
                note("E_cgc_short_row", (acc, len(parts)))
                continue
            gtype, pid, ga, cgc = parts[gt_idx], parts[pid_idx], parts[ga_idx], parts[cgc_idx]

            if "|" in pid:
                note("E_protein_id_contains_pipe", (acc, pid))
            seen_protein[pid].add(cgc)

            if gtype != "CAZyme":
                if DIGESTIVE_ANYWHERE_RE.search(ga):
                    note("F_digestive_family_on_non_cazyme_row", (acc, gtype, ga[:80]))
                continue

            if not ga.startswith("CAZyme|"):
                note("G_cazyme_ga_unexpected_prefix", (acc, ga[:80]))

            fields_ga = ga.split("|")[1:]
            tokens = [x.split("+")[0] for x in fields_ga]
            kept = set()
            for t in tokens:
                m = DIGESTIVE_RE.match(t)
                if m:
                    kept.add(m.group(0))

            raw_fams = set(m.group(0) for m in DIGESTIVE_ANYWHERE_RE.finditer(ga))
            missed = raw_fams - kept
            if missed:
                note("H_digestive_family_lost_by_tokenisation", (acc, ga[:100], sorted(missed)))

            for x in fields_ga:
                for piece in x.split("+")[1:]:
                    if DIGESTIVE_RE.match(piece):
                        note("H_digestive_token_after_plus", (acc, ga[:100], piece))

            if not kept:
                continue

            # ---- the EC-matching assumption ----
            gene_rows = sub_by_protein.get(pid, [])
            sub_names = set(n for n, _ in gene_rows)
            for fam in kept:
                fam_toks = set(
                    t for t in tokens
                    if DIGESTIVE_RE.match(t) and DIGESTIVE_RE.match(t).group(0) == fam
                )
                exact_match = fam_toks & sub_names
                fam_level_rows = [
                    (n, e) for n, e in gene_rows if n.split("_")[0] == fam
                ]
                if not exact_match and fam_level_rows:
                    has_ec = any(e not in ("-", "") for _, e in fam_level_rows)
                    note(
                        "I_family_only_matched_at_family_level"
                        + ("_WITH_EC" if has_ec else "_no_ec"),
                        (acc, pid, fam, sorted(fam_toks),
                         sorted(n for n, _ in fam_level_rows)),
                    )
                if not exact_match and not fam_level_rows:
                    note("I_no_dbcansub_row_for_family", (acc, pid, fam))

        for pid, cgcs in seen_protein.items():
            if len(cgcs) > 1:
                note("E_protein_in_multiple_cgcs", (acc, pid, sorted(cgcs)))

print("=" * 72)
print("EDGE CASE SCAN")
print("=" * 72)
for key in sorted(stats):
    print("%10d  %s" % (stats[key], key))

print()
print("=" * 72)
print("EXAMPLES")
print("=" * 72)
for key in sorted(examples):
    print("\n--- %s ---" % key)
    for ex in examples[key]:
        print("   ", ex)
