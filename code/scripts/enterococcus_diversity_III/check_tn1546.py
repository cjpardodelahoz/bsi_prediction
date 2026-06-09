#!/usr/bin/env python3
"""
check_tn1546.py
Phase IX-E (local): Assess Tn1546 (VanA transposon) completeness in all 9
complete Plasmidsaurus isolates.

For each isolate:
  1. Parse Prokka GBK to locate van operon genes (vanR, vanS, vanH, vanA,
     vanX, vanY, vanZ) and their positions on each contig.
  2. Confirm canonical order and co-localisation on a single contig.
  3. Overlay ISEScan results to flag IS elements within the van cluster.
  4. Report inter-gene gaps and IS insertions.

Canonical Tn1546 structure (~10.8 kb):
  orf1(transposase) – orf2(resolvase) – vanR – vanS – vanH – vanA – vanX – vanY – vanZ – orf3

Inputs (local, produced by prokka_isolates.sh and isescan_isolates.sh):
  analyses/enterococcus_diversity_III/prokka_isolates/cp{N}/cp{N}.gbk
  analyses/enterococcus_diversity_III/isescan_isolates/cp{N}/tmp.*/cp{N}.fasta.tsv

Output:
  analyses/enterococcus_diversity_III/tn1546/tn1546_summary.tsv
  (printed report to stdout)

Run locally:
  conda activate biopython
  python3 code/scripts/enterococcus_diversity_III/check_tn1546.py
"""

import csv
import glob
import sys
from pathlib import Path
from Bio import SeqIO

# ── Config ────────────────────────────────────────────────────────────────────
LOCAL_ROOT  = Path('/Users/pardodc/projects/bsi_prediction')
PROKKA_BASE = LOCAL_ROOT / 'analyses/enterococcus_diversity_III/prokka_isolates'
ISESCAN_BASE = LOCAL_ROOT / 'analyses/enterococcus_diversity_III/isescan_isolates'
OUT_DIR     = LOCAL_ROOT / 'analyses/enterococcus_diversity_III/tn1546'

LABELS = ['cp18', 'cp19', 'cp20', 'cp21', 'cp23',
          'cp30', 'cp31', 'cp32', 'cp33']

# Canonical van gene order (core operon; orf1/orf2/orf3 not from Prokka names)
VAN_ORDER = ['vanR', 'vanS', 'vanH', 'vanA', 'vanX', 'vanY', 'vanZ']
VAN_SET   = set(VAN_ORDER)

# Maximum inter-gene gap to be considered within the same cluster (bp)
MAX_GAP = 20_000

# Prokka uses alternate names for several van genes; match by gene OR product
# Each entry: canonical_name -> [(field, [substrings_to_match])]
# Any substring match (case-insensitive) in the specified field is accepted.
VAN_MATCH = {
    'vanA': [('gene',    ['vana', 'ddla', 'ddl']),
             ('product', ['d-alanine--d-alanine ligase', 'd-ala:d-lac'])],
    'vanH': [('gene',    ['vanh', 'ldha']),
             ('product', ['d-lactate dehydrogenase'])],
    'vanS': [('gene',    ['vans', 'sasa']),
             ('product', ['sensory-kinase', 'sensor kinase', 'histidine kinase'])],
    # vanR is only matched by gene name; generic 'response regulator' is too
    # broad — instead we find it positionally (see extract_van_genes).
    'vanR': [('gene',    ['vanr'])],
    'vanX': [('gene',    ['vanx']),
             ('product', ['d-alanyl-d-alanine dipeptidase'])],
    'vanY': [('gene',    ['vany']),
             ('product', ['d-alanyl-d-alanine carboxypeptidase'])],
    'vanZ': [('gene',    ['vanz']),
             ('product', ['teicoplanin resistance protein vanz'])],
}


# ── Helper: find ISEScan TSV ──────────────────────────────────────────────────
def find_isescan_tsv(label: str) -> Path | None:
    pattern = str(ISESCAN_BASE / label / 'tmp.*' / f'{label}.fasta.tsv')
    hits = glob.glob(pattern)
    if not hits:
        return None
    return Path(hits[0])


# ── Helper: load IS element positions from ISEScan TSV ───────────────────────
def load_is_elements(tsv_path: Path) -> list[dict]:
    """
    Return list of IS element dicts with keys: seqID, family, isBegin, isEnd.
    ISEScan seqID column uses the sanitised contig IDs (e.g. contig_1),
    which may differ from the gnl|Prokka|EFMCP18_1 IDs in the GBK.
    We store both for cross-referencing.
    """
    elements = []
    if tsv_path is None or not tsv_path.exists():
        return elements
    with open(tsv_path) as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        for row in reader:
            elements.append({
                'seqID':   row['seqID'],
                'family':  row['family'],
                'start':   int(row['isBegin']),
                'end':     int(row['isEnd']),
            })
    return elements


# ── Helper: extract van genes from a GBK record ──────────────────────────────
def _match_van_gene(feat) -> str | None:
    """Return canonical van gene name for a CDS feature, or None."""
    g = feat.qualifiers.get('gene',    [''])[0].lower()
    p = feat.qualifiers.get('product', [''])[0].lower()
    for canonical, rules in VAN_MATCH.items():
        for field, patterns in rules:
            text = g if field == 'gene' else p
            if any(pat in text for pat in patterns):
                return canonical
    return None


def extract_van_genes(record) -> list[dict]:
    """
    Return list of CDS features corresponding to van operon genes.
    Uses VAN_MATCH for product-based detection (handles Prokka alternate names:
    ddlA→vanA, ldhA→vanH, sasA→vanS) plus positional detection for vanR
    (look for 'response regulator' immediately upstream of the vanS hit).
    """
    van_genes = []
    all_cds   = []  # all CDS features for positional vanR detection

    for feat in record.features:
        if feat.type != 'CDS':
            continue
        s  = int(feat.location.start)
        e  = int(feat.location.end)
        st = feat.location.strand
        lt = feat.qualifiers.get('locus_tag', [''])[0]
        all_cds.append({'feat': feat, 'start': s, 'end': e, 'strand': st, 'lt': lt})

        canonical = _match_van_gene(feat)
        if canonical:
            van_genes.append({'gene': canonical, 'start': s, 'end': e,
                               'strand': st, 'locus_tag': lt})

    # Positional vanR detection: find CDS annotated as 'response regulator'
    # that is immediately upstream of a detected vanS hit and within 3 kb.
    van_s_hits = [v for v in van_genes if v['gene'] == 'vanS']
    if van_s_hits and not any(v['gene'] == 'vanR' for v in van_genes):
        for vs in van_s_hits:
            for cds in all_cds:
                prod = cds['feat'].qualifiers.get('product', [''])[0].lower()
                if 'response regulator' not in prod:
                    continue
                # Must be on the same strand, within 3 kb upstream of vanS
                gap = vs['start'] - cds['end']
                if 0 <= gap <= 3000 and cds['strand'] == vs['strand']:
                    van_genes.append({'gene': 'vanR', 'start': cds['start'],
                                      'end': cds['end'], 'strand': cds['strand'],
                                      'locus_tag': cds['lt']})
                    break

    return van_genes


# ── Main ──────────────────────────────────────────────────────────────────────
def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rows = []

    for label in LABELS:
        gbk_path = PROKKA_BASE / label / f'{label}.gbk'
        if not gbk_path.exists():
            print(f'[WARN] GBK not found: {gbk_path}', file=sys.stderr)
            continue

        is_tsv = find_isescan_tsv(label)
        is_elements = load_is_elements(is_tsv)

        # Parse GBK: find van genes across all contigs
        all_van = {}   # contig_id -> [van_gene_dicts]
        for rec in SeqIO.parse(gbk_path, 'genbank'):
            van = extract_van_genes(rec)
            if van:
                all_van[rec.id] = van

        if not all_van:
            print(f'[WARN] {label}: no van genes found in GBK', file=sys.stderr)
            rows.append({
                'isolate': label,
                'contig': 'none',
                'van_genes_found': '',
                'missing_genes': ','.join(VAN_ORDER),
                'operon_span_bp': 0,
                'is_elements_in_span': '',
                'canonical_order': 'no',
                'notes': 'no van genes detected',
            })
            continue

        # Select the contig that has the most UNIQUE van gene names AND the
        # smallest span.  Using unique count avoids false wins from chromosomal
        # contigs that have many generic ddlA / ldhA / response-regulator
        # annotations scattered over megabases (not part of Tn1546).
        def contig_score(cid):
            vgs   = all_van[cid]
            uniq  = len({g['gene'] for g in vgs})
            starts = [g['start'] for g in vgs]
            ends   = [g['end']   for g in vgs]
            span   = max(ends) - min(starts) if starts else 0
            return (uniq, -span)   # maximise unique genes; break ties by smallest span

        best_contig = max(all_van, key=contig_score)
        van_genes   = all_van[best_contig]

        found_names = {g['gene'] for g in van_genes}
        missing     = [g for g in VAN_ORDER if g not in found_names]
        positions   = {g['gene']: (g['start'], g['end'], g['strand'])
                       for g in van_genes}

        # Check canonical order (by start position on reference strand)
        found_in_order = [g for g in VAN_ORDER if g in found_names]
        starts = [positions[g][0] for g in found_in_order]
        strands = [positions[g][2] for g in found_in_order]
        dominant_strand = 1 if strands.count(1) >= strands.count(-1) else -1
        if dominant_strand == 1:
            canonical_order = starts == sorted(starts)
        else:
            canonical_order = starts == sorted(starts, reverse=True)

        # Operon span
        all_starts = [positions[g][0] for g in found_names]
        all_ends   = [positions[g][1] for g in found_names]
        span_start = min(all_starts)
        span_end   = max(all_ends)
        span_bp    = span_end - span_start

        # IS elements overlapping the van cluster span on the same contig
        # ISEScan seqID uses different format (contig_1 vs gnl|Prokka|EFMCP18_1)
        # Match by stripping gnl|Prokka| prefix from GBK record ID
        clean_contig = best_contig.split('|')[-1] if '|' in best_contig else best_contig
        # Also try Prokka index: EFMCP18_1 → contig index 1 → ISEScan "contig_1"
        idx = clean_contig.split('_')[-1]
        is_aliases = {clean_contig, f'contig_{idx}', best_contig}

        is_in_span = [
            e for e in is_elements
            if e['seqID'] in is_aliases
            and e['start'] <= span_end
            and e['end']   >= span_start
        ]
        is_desc = '; '.join(
            f"{e['family']}@{e['start']}-{e['end']}" for e in is_in_span
        )

        notes_parts = []
        if missing:
            notes_parts.append(f'missing: {",".join(missing)}')
        if not canonical_order:
            notes_parts.append('non-canonical order')
        if is_in_span:
            notes_parts.append(f'{len(is_in_span)} IS element(s) in span')
        if len(all_van) > 1:
            other = [c for c in all_van if c != best_contig]
            notes_parts.append(f'van genes also on: {",".join(other)}')

        rows.append({
            'isolate':             label,
            'contig':              best_contig,
            'van_genes_found':     ','.join(sorted(found_names)),
            'missing_genes':       ','.join(missing),
            'operon_span_bp':      span_bp,
            'is_elements_in_span': is_desc,
            'canonical_order':     'yes' if canonical_order else 'no',
            'notes':               '; '.join(notes_parts) if notes_parts else 'intact',
        })

        # Per-gene positions
        gene_pos = []
        for g in found_in_order:
            s, e, st = positions[g]
            strand_sym = '+' if st == 1 else '-'
            gene_pos.append(f'{g}:{s}-{e}({strand_sym})')

        print(f'\n── {label} ─────────────────────────────────')
        print(f'  Contig:      {best_contig}')
        print(f'  van genes:   {", ".join(found_in_order)}')
        if missing:
            print(f'  MISSING:     {", ".join(missing)}')
        print(f'  Positions:   {"; ".join(gene_pos)}')
        print(f'  Span:        {span_bp:,} bp ({span_start}-{span_end})')
        print(f'  Canonical order: {"YES" if canonical_order else "NO"}')
        print(f'  IS in span:  {is_desc if is_desc else "none"}')

    # Write TSV
    out_tsv = OUT_DIR / 'tn1546_summary.tsv'
    fieldnames = ['isolate', 'contig', 'van_genes_found', 'missing_genes',
                  'operon_span_bp', 'is_elements_in_span', 'canonical_order', 'notes']
    with open(out_tsv, 'w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)

    print(f'\n[OK] Wrote {out_tsv}')


if __name__ == '__main__':
    main()
