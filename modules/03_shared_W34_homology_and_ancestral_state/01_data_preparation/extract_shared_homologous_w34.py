#!/usr/bin/env python3
"""Extract W34 introns at high-confidence homologous sites shared by Cestoda/Trematoda.

Join is by exact genomic intron coordinates. Same-species multi-copy site mappings
and coordinates assigned to multiple homologous sites are excluded from the primary
member table and recorded as conflicts. This is an extraction/QC step, not a claim
that DNA sequence is homologous merely because intron positions are homologous.
"""
from __future__ import annotations

import argparse
import csv
import gzip
from collections import defaultdict
from pathlib import Path


GROUPS = {"Cestoda", "Trematoda"}
FEATURES_TO_JOIN = [
    "Intron_ID", "Donor_dinucleotide", "Acceptor_dinucleotide", "Splice_class",
    "Canonical_GT_AG", "PPT20_Y_fraction", "PPT20_C_fraction", "PPT20_T_fraction",
    "PPT30_Y_fraction", "PPT30_C_fraction", "PPT30_T_fraction",
    "Branchpoint_YTNAY_motif", "Branchpoint_A_to_3SS_distance",
    "Branchpoint_candidate_n", "Intron_GC_fraction", "Intron_N_fraction",
    "Full_intron_sequence", "Sequence_status",
]
COORD = ("Species", "Chr", "Strand", "Intron_start", "Intron_end")


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--homologous", type=Path, required=True)
    p.add_argument("--features", type=Path, required=True)
    p.add_argument("--outdir", type=Path, required=True)
    p.add_argument("--prefix", default="All_50_species_shared_homologous_W34")
    return p.parse_args()


def reader(path):
    with path.open("r", encoding="utf-8-sig", newline="") as h:
        yield from csv.DictReader(h, delimiter="\t")


def coord_key(row):
    return tuple(str(row.get(c, "")).strip() for c in COORD)


def write_tsv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=fields, delimiter="\t", lineterminator="\n",
                            extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main():
    a = parse_args()
    for path in (a.homologous, a.features):
        if not path.is_file() or path.stat().st_size == 0:
            raise SystemExit(f"ERROR: missing/empty input: {path}")
    a.outdir.mkdir(parents=True, exist_ok=True)

    # site -> species -> coordinate -> representative source row
    site_species_coords = defaultdict(lambda: defaultdict(dict))
    source_rows = 0
    high_w34_rows = 0
    for r in reader(a.homologous):
        source_rows += 1
        if r.get("Group") not in GROUPS or r.get("Homology_confidence") != "HIGH":
            continue
        if r.get("AA_map_status") != "OK" or r.get("Alignment_map_status") != "OK":
            continue
        try:
            length = int(r.get("Intron_length", ""))
        except ValueError:
            continue
        if not 30 <= length <= 39:
            continue
        site, species = r.get("Homologous_site_ID", ""), r.get("Species", "")
        key = coord_key(r)
        if not site or not species or any(not x for x in key):
            continue
        high_w34_rows += 1
        # Multiple protein/transcript rows at the same genomic intron collapse here.
        site_species_coords[site][species].setdefault(key, r)

    conflicts = []
    site_summary = []
    kept_coords_to_members = defaultdict(list)
    ambiguous_species_site = 0
    both_lineage_sites = 0
    # First remove within-species multi-copy mappings, then remove genomic coordinates
    # assigned to more than one homologous site. Shared status is decided only after
    # both filters, avoiding sites that appear shared before conflict removal.
    single_copy_rows_by_site = defaultdict(list)
    for site in sorted(site_species_coords):
        for species, coords in site_species_coords[site].items():
            if len(coords) != 1:
                ambiguous_species_site += 1
                conflicts.append({"Homologous_site_ID": site, "Species": species,
                                  "Reason": "MULTIPLE_DISTINCT_W34_INTRONS_AT_SITE",
                                  "Coordinate_count": len(coords)})
                continue
            single_copy_rows_by_site[site].append(next(iter(coords.values())))
    coordinate_sites = defaultdict(set)
    for site, rows in single_copy_rows_by_site.items():
        for row in rows:
            coordinate_sites[coord_key(row)].add(site)
    ambiguous_coords = {key for key, sites in coordinate_sites.items() if len(sites) > 1}
    for key in sorted(ambiguous_coords):
        sites = coordinate_sites[key]
        conflicts.append({"Homologous_site_ID": ";".join(sorted(sites)),
                          "Species": key[0], "Reason": "GENOMIC_INTRON_ASSIGNED_TO_MULTIPLE_SITES",
                          "Coordinate_count": len(sites)})

    retained_rows_by_site = defaultdict(list)
    for site, rows in single_copy_rows_by_site.items():
        retained_rows_by_site[site] = [r for r in rows if coord_key(r) not in ambiguous_coords]
    shared_sites = set()
    for site, rows in retained_rows_by_site.items():
        groups = {r.get("Group") for r in rows}
        if {"Cestoda", "Trematoda"}.issubset(groups):
            shared_sites.add(site)
            both_lineage_sites += 1
            kept_coords_to_members.update({coord_key(r): [r] for r in rows})
            valid_by_group = {
                g: [r for r in rows if r.get("Group") == g]
                for g in ("Cestoda", "Trematoda")
            }
            all_rows = valid_by_group["Cestoda"] + valid_by_group["Trematoda"]
            phases = sorted({str(x.get("Intron_phase", "")) for x in all_rows})
            site_summary.append({
                "Homologous_site_ID": site,
                "Orthogroup": all_rows[0].get("Orthogroup", ""),
                "Alignment_position": all_rows[0].get("Alignment_position", ""),
                "Intron_phase_values": ";".join(phases),
                "Cestoda_species": len(valid_by_group["Cestoda"]),
                "Trematoda_species": len(valid_by_group["Trematoda"]),
                "Cestoda_species_list": ";".join(sorted(x["Species"] for x in valid_by_group["Cestoda"])),
                "Trematoda_species_list": ";".join(sorted(x["Species"] for x in valid_by_group["Trematoda"])),
                "Ambiguous_species_excluded": sum(
                    1 for x in conflicts
                    if x["Homologous_site_ID"] == site
                    and x["Reason"] == "MULTIPLE_DISTINCT_W34_INTRONS_AT_SITE"
                ),
            })

    target_coords = set(kept_coords_to_members)
    feature_by_coord = {}
    feature_duplicate_conflicts = 0
    conflicting_feature_coords = set()
    feature_rows_scanned = 0
    for r in reader(a.features):
        feature_rows_scanned += 1
        key = coord_key(r)
        if key not in target_coords:
            continue
        old = feature_by_coord.get(key)
        if old is None:
            feature_by_coord[key] = r
        elif any(old.get(c, "") != r.get(c, "") for c in FEATURES_TO_JOIN):
            feature_duplicate_conflicts += 1
            conflicting_feature_coords.add(key)
            conflicts.append({"Homologous_site_ID": ";".join(x.get("Homologous_site_ID", "")
                                                                for x in kept_coords_to_members[key]),
                              "Species": key[0], "Reason": "DUPLICATE_FEATURE_ROWS_DISAGREE",
                              "Coordinate_count": 2})

    member_fields = [
        "Homologous_site_ID", "Orthogroup", "Species", "Group", "Protein_ID", "Transcript_ID",
        "Chr", "Strand", "Intron_start", "Intron_end", "Intron_length", "Intron_phase",
        "AA_position", "Alignment_position", "Cestoda_species_at_site", "Trematoda_species_at_site",
        *FEATURES_TO_JOIN,
    ]
    joined = []
    expected_members = 0
    for site in sorted(shared_sites):
        valid = retained_rows_by_site[site]
        group_counts = {
            g: sum(1 for r in valid if r.get("Group") == g)
            for g in ("Cestoda", "Trematoda")
        }
        for r in valid:
            key = coord_key(r)
            expected_members += 1
            feat = feature_by_coord.get(key)
            if (not feat or key in conflicting_feature_coords
                    or feat.get("Sequence_status") not in {"PASS", "PASS_WITH_AMBIGUOUS_BASES"}):
                continue
            out = {c: r.get(c, "") for c in member_fields}
            out["Cestoda_species_at_site"] = group_counts["Cestoda"]
            out["Trematoda_species_at_site"] = group_counts["Trematoda"]
            for c in FEATURES_TO_JOIN:
                out[c] = feat.get(c, "")
            joined.append(out)

    # Write only retained, unambiguous site-member sequences; gzip keeps the transfer small.
    member_path = a.outdir / f"{a.prefix}_members.tsv.gz"
    with gzip.open(member_path, "wt", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=member_fields, delimiter="\t", lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(joined)
    write_tsv(a.outdir / f"{a.prefix}_site_summary.tsv",
              ["Homologous_site_ID", "Orthogroup", "Alignment_position", "Intron_phase_values",
               "Cestoda_species", "Trematoda_species", "Cestoda_species_list",
               "Trematoda_species_list", "Ambiguous_species_excluded"], site_summary)
    write_tsv(a.outdir / f"{a.prefix}_conflicts.tsv",
              ["Homologous_site_ID", "Species", "Reason", "Coordinate_count"], conflicts)
    matched = len(joined)
    qc = [
        ("Run_status", "PASS" if matched else "REVIEW_REQUIRED"),
        ("Homologous_input_rows_scanned", source_rows),
        ("High_confidence_W34_rows", high_w34_rows),
        ("Shared_Cestoda_Trematoda_W34_sites", both_lineage_sites),
        ("Shared_site_members_expected_after_copy_filter", expected_members),
        ("Shared_site_members_with_sequence_features", matched),
        ("Feature_join_rate", f"{matched / expected_members:.6f}" if expected_members else "NA"),
        ("Feature_rows_scanned", feature_rows_scanned),
        ("Species_site_multi_copy_exclusions", ambiguous_species_site),
        ("Genomic_introns_assigned_to_multiple_sites", len(ambiguous_coords)),
        ("Conflicting_duplicate_feature_rows", feature_duplicate_conflicts),
        ("Interpretation", "positional homology defines site membership; sequence conservation is tested separately downstream"),
    ]
    write_tsv(a.outdir / f"{a.prefix}_run_qc.tsv", ["Metric", "Value"],
              [{"Metric": k, "Value": v} for k, v in qc])
    for k, v in qc:
        print(f"{k}\t{v}")
    print(f"Members: {member_path}")


if __name__ == "__main__":
    main()
