from pathlib import Path
from collections import defaultdict
import csv, re

ROOT = Path('H:/博士课题数据/基因组与比较基因组学项目/基因组')
OUT = Path('manuscript_tables/te_current_fasta_reconciliation')
OUT.mkdir(parents=True, exist_ok=True)
SOURCES = {
    'EgG3': ('EgranulosusG3/基因组上传数据/EgG3_genome.fna', 'EgranulosusG3/基因组上传数据/G3_without_trf.gff3'),
    'EcG6': ('EgranulosusG6/基因组上传数据/EgG6_genome.fna', 'EgranulosusG6/基因组上传数据/G6_without_trf.gff3'),
    'Emul': ('Emultilocularis/基因组提交数据/Emul_genome.fna', 'Emultilocularis/基因组提交数据/Em_without_trf.gff3'),
    'Eshi': ('Eshiquicus/基因组上传数据/Eshi_genome.fna', 'Eshiquicus/基因组上传数据/Es_without_trf.gff3'),
}

def fasta_lengths(path):
    lengths = {}
    seqid = None
    with path.open('r', encoding='ascii', errors='replace') as f:
        for line in f:
            if line.startswith('>'):
                seqid = line[1:].split()[0]
                if seqid in lengths:
                    raise ValueError(f'Duplicate FASTA ID {seqid} in {path}')
                lengths[seqid] = 0
            elif seqid is not None:
                lengths[seqid] += len(line.strip())
    return lengths

def union_length(intervals):
    if not intervals:
        return 0
    intervals = sorted(intervals)
    start, end = intervals[0]
    total = 0
    for a, b in intervals[1:]:
        if a <= end + 1:
            end = max(end, b)
        else:
            total += end - start + 1
            start, end = a, b
    return total + end - start + 1

summary_rows = []
class_rows = []
for species, (fa_rel, gff_rel) in SOURCES.items():
    fa = ROOT / fa_rel
    gff = ROOT / gff_rel
    if not fa.is_file() or not gff.is_file():
        raise FileNotFoundError(f'Missing input: {fa} or {gff}')
    lengths = fasta_lengths(fa)
    kept = 0
    dropped_missing_seq = 0
    dropped_bad_coords = 0
    raw_bp = 0
    by_seq = defaultdict(list)
    by_class = defaultdict(lambda: {'n': 0, 'raw_bp': 0, 'by_seq': defaultdict(list)})
    filtered_gff = OUT / 'filtered_gff3' / f'{species}.current_fasta_only.gff3'
    filtered_gff.parent.mkdir(parents=True, exist_ok=True)
    with gff.open('r', encoding='utf-8', errors='replace') as src, filtered_gff.open('w', encoding='utf-8', newline='') as dst:
        for line in src:
            if line.startswith('#') or not line.strip():
                dst.write(line)
                continue
            fields = line.rstrip('\n\r').split('\t')
            if len(fields) < 9:
                dropped_bad_coords += 1
                continue
            seqid = fields[0]
            if seqid not in lengths:
                dropped_missing_seq += 1
                continue
            try:
                start, end = int(fields[3]), int(fields[4])
            except ValueError:
                dropped_bad_coords += 1
                continue
            if start < 1 or end < start or end > lengths[seqid]:
                dropped_bad_coords += 1
                continue
            span = end - start + 1
            attrs = fields[8]
            m = re.search(r'(?:^|;)Class=([^;]+)', attrs)
            repeat_class = m.group(1) if m else 'Unclassified_attribute'
            dst.write(line)
            kept += 1
            raw_bp += span
            by_seq[seqid].append((start, end))
            by_class[repeat_class]['n'] += 1
            by_class[repeat_class]['raw_bp'] += span
            by_class[repeat_class]['by_seq'][seqid].append((start, end))
    unique_bp = sum(union_length(v) for v in by_seq.values())
    summary_rows.append({
        'Species': species,
        'Current_FASTA': str(fa),
        'Current_FASTA_sequences': len(lengths),
        'Current_FASTA_bp': sum(lengths.values()),
        'Input_GFF3': str(gff),
        'Input_GFF3_records': kept + dropped_missing_seq + dropped_bad_coords,
        'Retained_records_on_current_FASTA': kept,
        'Dropped_GFF3_records_seqid_absent_from_FASTA': dropped_missing_seq,
        'Dropped_invalid_or_out_of_bounds_records': dropped_bad_coords,
        'Retained_interval_bp_sum_overlap_included': raw_bp,
        'Retained_interval_union_bp_unique_covered': unique_bp,
        'Overlap_excess_bp': raw_bp - unique_bp,
        'Unique_coverage_pct_of_current_FASTA': 100 * unique_bp / sum(lengths.values()),
        'Summed_interval_pct_of_current_FASTA_overlap_included': 100 * raw_bp / sum(lengths.values()),
        'Unannotated_FASTA_sequences': len(set(lengths) - set(by_seq)),
        'Filtered_GFF3': str(filtered_gff),
    })
    for repeat_class, data in sorted(by_class.items()):
        class_union = sum(union_length(v) for v in data['by_seq'].values())
        class_rows.append({
            'Species': species,
            'Repeat_class_from_GFF3': repeat_class,
            'Retained_records': data['n'],
            'Interval_bp_sum_overlap_included': data['raw_bp'],
            'Class_specific_union_bp': class_union,
            'Class_specific_union_pct_current_FASTA_nonadditive': 100 * class_union / sum(lengths.values()),
        })

for path, rows in [(OUT / 'current_fasta_te_summary.tsv', summary_rows), (OUT / 'current_fasta_te_by_class.tsv', class_rows)]:
    with path.open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
print('Summary:', OUT / 'current_fasta_te_summary.tsv')
print('Class detail:', OUT / 'current_fasta_te_by_class.tsv')
for r in summary_rows:
    print(r['Species'], r['Current_FASTA_sequences'], r['Current_FASTA_bp'], r['Input_GFF3_records'], r['Retained_records_on_current_FASTA'], r['Dropped_GFF3_records_seqid_absent_from_FASTA'], r['Retained_interval_bp_sum_overlap_included'], r['Retained_interval_union_bp_unique_covered'], f"{r['Unique_coverage_pct_of_current_FASTA']:.4f}%", 'unannotated_FASTA_sequences='+str(r['Unannotated_FASTA_sequences']))
