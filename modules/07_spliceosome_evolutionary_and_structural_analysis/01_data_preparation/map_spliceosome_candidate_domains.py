#!/usr/bin/env python3
"""Prepare exact residue-screen references and map verified InterProScan TSV hits.

Domain hits are annotations, not evidence that a substitution changes splicing.
"""
import argparse
import csv
import hashlib
from collections import Counter
from pathlib import Path

from screen_spliceosome_lineage_residues import fasta


DOMAIN_ANALYSES = {"Pfam", "SMART", "CDD", "CATH-Gene3D", "CATH-FunFam",
                   "SUPERFAMILY", "PROSITE profiles"}
FAMILY_ANALYSES = {"PANTHER", "NCBIFAM"}
OTHER_FEATURE_ANALYSES = {"COILS", "MobiDB-lite", "Phobius", "InterPro-N"}


def feature_class(analysis):
    if analysis in DOMAIN_ANALYSES:
        return "DOMAIN_SIGNATURE"
    if analysis in FAMILY_ANALYSES:
        return "FAMILY_SIGNATURE"
    if analysis in OTHER_FEATURE_ANALYSES:
        return "OTHER_PREDICTED_FEATURE"
    return "UNCLASSIFIED_SIGNATURE"


def rows(path):
    with open(path, encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, records, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        raise FileExistsError(f"Existing output not overwritten: {path}")
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(records)


def md5(seq):
    return hashlib.md5(seq.encode("ascii")).hexdigest()


def required_references(candidates):
    refs = {}
    for row in candidates:
        if row["Component"] not in {"SF3B1", "U2AF2"}:
            continue
        refs.setdefault(row["Component"], set()).update((
            row["Anchor_species"], row["Cestoda_reference_species"],
            row["Trematoda_reference_species"],
        ))
    if set(refs) != {"SF3B1", "U2AF2"}:
        raise ValueError("Both SF3B1 and U2AF2 candidate rows are required")
    return refs


def prepare(args, datasets, candidates):
    primary = {(r["Component"], r["Orthogroup"]): r for r in datasets
               if r["Scope"] == "PRIMARY" and r["Component"] in {"SF3B1", "U2AF2"}}
    refs = required_references(candidates)
    manifest, sequences = [], []
    for component, orthogroup in sorted({(r["Component"], r["Orthogroup"]) for r in candidates}):
        dataset = primary.get((component, orthogroup))
        if not dataset:
            raise ValueError(f"Missing PRIMARY dataset: {component} {orthogroup}")
        source = Path(dataset["Protein_FASTA"])
        proteins = fasta(source)
        for species in sorted(refs[component]):
            if species not in proteins:
                raise ValueError(f"Reference {species} absent from {source}")
            sequence = proteins[species].rstrip("*")
            if not sequence or any(c not in "ACDEFGHIKLMNPQRSTVWY" for c in sequence):
                raise ValueError(f"Invalid protein sequence: {component} {species}")
            accession = f"{component}_{species}"
            sequences.append((accession, sequence))
            manifest.append({"Scan_accession": accession, "Component": component,
                             "Orthogroup": orthogroup, "Species": species,
                             "Protein_length": len(sequence), "Protein_md5": md5(sequence),
                             "Source_PRIMARY_FASTA": str(source.resolve())})
    out = Path(args.outdir)
    fasta_path = out / "All_50_species_spliceosome_domain_reference_proteins.faa"
    if fasta_path.exists():
        raise FileExistsError(fasta_path)
    out.mkdir(parents=True, exist_ok=True)
    with open(fasta_path, "w", encoding="ascii") as handle:
        for accession, sequence in sequences:
            handle.write(f">{accession}\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start:start + 80] + "\n")
    write(out / "All_50_species_spliceosome_domain_reference_manifest.tsv", manifest,
          list(manifest[0]))
    write(out / "All_50_species_spliceosome_domain_prepare_run_qc.tsv", [
        {"Metric": "Run_status", "Value": "PASS"},
        {"Metric": "Reference_proteins", "Value": len(manifest)},
        {"Metric": "Candidate_rows", "Value": len(candidates)},
    ], ["Metric", "Value"])
    print(f"Prepared {len(manifest)} verified reference proteins: {fasta_path}")


def interpro_hits(path, manifest):
    known = {r["Scan_accession"]: r for r in manifest}
    hits, seen, errors, unique_matches = [], set(), [], set()
    with open(path, encoding="utf-8-sig", newline="") as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n\r").split("\t")
            if len(parts) < 11:
                errors.append(f"line {number}: fewer than 11 TSV columns")
                continue
            accession = parts[0].split()[0]
            if accession not in known:
                errors.append(f"line {number}: unknown accession {accession}")
                continue
            m = known[accession]
            seen.add(accession)
            if parts[1].lower() != m["Protein_md5"].lower() or parts[2] != str(m["Protein_length"]):
                errors.append(f"line {number}: sequence MD5/length mismatch for {accession}")
                continue
            try:
                start, stop = int(parts[6]), int(parts[7])
            except ValueError:
                errors.append(f"line {number}: non-integer coordinates")
                continue
            if start < 1 or stop < start or stop > int(m["Protein_length"]):
                errors.append(f"line {number}: out-of-range coordinates")
                continue
            # InterProScan 5 writes T here. InterProScan 6 web TSV writes
            # the application or InterPro-N provenance for prediction rows.
            if parts[9] not in {"T", parts[3], "InterPro-N"}:
                errors.append(f"line {number}: unexpected column-10 value {parts[9]}")
                continue
            match_key = (accession, parts[3], parts[4], start, stop)
            if match_key in unique_matches:
                continue
            unique_matches.add(match_key)
            hits.append({"Scan_accession": accession, "Analysis": parts[3],
                         "Feature_class": feature_class(parts[3]),
                         "Signature_accession": parts[4], "Signature_description": parts[5],
                         "Start": start, "End": stop,
                         "InterPro_accession": parts[11] if len(parts) > 11 and parts[11] != "-" else "",
                         "InterPro_description": parts[12] if len(parts) > 12 and parts[12] != "-" else ""})
    if errors:
        raise ValueError("InterProScan input QC failed: " + "; ".join(errors[:10]))
    if not hits:
        raise ValueError("No valid InterProScan matches; an empty file cannot establish domain absence")
    return hits, seen


def map_hits(args, candidates):
    out = Path(args.outdir)
    manifest = rows(out / "All_50_species_spliceosome_domain_reference_manifest.tsv")
    if not manifest:
        raise ValueError("Missing reference manifest; run prepare first")
    refs = {r["Scan_accession"]: r for r in manifest}
    scan_fasta = fasta(out / "All_50_species_spliceosome_domain_reference_proteins.faa")
    for accession, m in refs.items():
        seq = scan_fasta.get(accession)
        if seq is None or len(seq) != int(m["Protein_length"]) or md5(seq) != m["Protein_md5"]:
            raise ValueError(f"Prepared FASTA changed: {accession}")
    hits, seen = interpro_hits(Path(args.interpro_tsv), manifest)
    by_accession = {}
    for hit in hits:
        by_accession.setdefault(hit["Scan_accession"], []).append(hit)
    output, per_ref = [], Counter()
    for candidate in candidates:
        for role, species_field, position_field in (
            ("ANCHOR", "Anchor_species", "Anchor_position_1based"),
            ("CESTODA_REFERENCE", "Cestoda_reference_species", "Cestoda_reference_position_1based"),
            ("TREMATODA_REFERENCE", "Trematoda_reference_species", "Trematoda_reference_position_1based"),
        ):
            accession = f"{candidate['Component']}_{candidate[species_field]}"
            position_text = candidate[position_field]
            if accession not in refs:
                raise ValueError(f"Candidate reference missing from manifest: {accession}")
            if position_text == "NA":
                position, status, matches = "NA", "REFERENCE_GAP", []
            else:
                position = int(position_text)
                if not 1 <= position <= int(refs[accession]["Protein_length"]):
                    raise ValueError(f"Candidate protein position outside sequence: {accession} {position}")
                matches = [h for h in by_accession.get(accession, [])
                           if h["Start"] <= position <= h["End"]]
                status = ("MATCHED_DOMAIN_SIGNATURE" if any(
                    h["Feature_class"] == "DOMAIN_SIGNATURE" for h in matches) else
                    "MATCHED_NON_DOMAIN_FEATURE" if matches else
                    "NO_MATCH_FOR_PROTEIN" if accession not in seen else "NO_REGION_AT_POSITION")
            per_ref[(candidate["Component"], role, status)] += 1
            shared = {k: candidate[k] for k in ("Component", "Orthogroup", "Scope",
                                               "Alignment_column_1based", "Total_variation_distance")}
            common = {**shared, "Reference_role": role, "Reference_species": candidate[species_field],
                      "Scan_accession": accession, "Protein_position_1based": position,
                      "Mapping_status": status}
            for hit in (matches or [None]):
                output.append({**common,
                               "Analysis": hit["Analysis"] if hit else "",
                               "Feature_class": hit["Feature_class"] if hit else "",
                               "Signature_accession": hit["Signature_accession"] if hit else "",
                               "Signature_description": hit["Signature_description"] if hit else "",
                               "Region_start_1based": hit["Start"] if hit else "",
                               "Region_end_1based": hit["End"] if hit else "",
                               "InterPro_accession": hit["InterPro_accession"] if hit else "",
                               "InterPro_description": hit["InterPro_description"] if hit else ""})
    fields = list(output[0])
    write(out / "All_50_species_spliceosome_domain_candidate_mapping.tsv", output, fields)
    summary = [{"Component": c, "Reference_role": role, "Mapping_status": status,
                "Candidate_positions": count} for (c, role, status), count in sorted(per_ref.items())]
    write(out / "All_50_species_spliceosome_domain_mapping_summary.tsv", summary,
          ["Component", "Reference_role", "Mapping_status", "Candidate_positions"])
    write(out / "All_50_species_spliceosome_domain_mapping_run_qc.tsv", [
        {"Metric": "Run_status", "Value": "PASS"},
        {"Metric": "Reference_proteins", "Value": len(manifest)},
        {"Metric": "Proteins_with_hits", "Value": len(seen)},
        {"Metric": "InterProScan_hits", "Value": len(hits)},
        {"Metric": "Candidate_rows", "Value": len(candidates)},
        {"Metric": "Mapped_rows_including_overlapping_signatures", "Value": len(output)},
    ], ["Metric", "Value"])
    print(f"Mapped {len(candidates)} candidates against {len(hits)} validated matches")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("prepare", "map"), required=True)
    parser.add_argument("--dataset-manifest")
    parser.add_argument("--candidates", required=True)
    parser.add_argument("--interpro-tsv")
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()
    candidates = rows(Path(args.candidates))
    if not candidates:
        raise ValueError("Empty candidate table")
    if args.mode == "prepare":
        if not args.dataset_manifest:
            parser.error("--dataset-manifest is required in prepare mode")
        prepare(args, rows(Path(args.dataset_manifest)), candidates)
    else:
        if not args.interpro_tsv:
            parser.error("--interpro-tsv is required in map mode")
        map_hits(args, candidates)


if __name__ == "__main__":
    main()
