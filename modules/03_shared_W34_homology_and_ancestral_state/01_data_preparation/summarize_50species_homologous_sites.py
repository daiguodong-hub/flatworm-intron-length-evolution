#!/usr/bin/env python3
"""QC summary for strict 50-species homologous intron sites."""

from __future__ import annotations

import argparse
import csv
import sqlite3
from pathlib import Path


EXPECTED_SPECIES = 50
EXPECTED_OBSERVATIONS = 4_193_174


def occupancy_bin(n: int) -> str:
    if n == 1:
        return "01"
    if n == 2:
        return "02"
    if n <= 5:
        return "03-05"
    if n <= 10:
        return "06-10"
    if n <= 20:
        return "11-20"
    if n <= 30:
        return "21-30"
    if n <= 40:
        return "31-40"
    if n < 50:
        return "41-49"
    return "50"


def write_tsv(path: Path, header, rows) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True, type=Path)
    ap.add_argument("--outdir", required=True, type=Path)
    ap.add_argument("--prefix", default="All_50_species_homologous_sites")
    a = ap.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)

    con = sqlite3.connect(str(a.db))
    cur = con.cursor()
    n_sites = cur.execute("SELECT COUNT(*) FROM sites").fetchone()[0]
    n_ids = cur.execute(
        "SELECT COUNT(*) FROM sites WHERE homologous_site_id IS NOT NULL AND homologous_site_id != ''"
    ).fetchone()[0]
    n_stats = cur.execute("SELECT COUNT(*) FROM site_stats").fetchone()[0]
    n_obs = cur.execute("SELECT COALESCE(SUM(intron_count),0) FROM site_stats").fetchone()[0]
    n_species = cur.execute("SELECT COUNT(DISTINCT species) FROM site_species").fetchone()[0]
    min_occ, max_occ = cur.execute(
        "SELECT MIN(n), MAX(n) FROM (SELECT COUNT(*) AS n FROM site_species GROUP BY homologous_site_id)"
    ).fetchone()
    bad_phase = cur.execute("SELECT COUNT(*) FROM sites WHERE intron_phase NOT IN (0,1,2)").fetchone()[0]
    bad_stats = cur.execute(
        "SELECT COUNT(*) FROM site_stats WHERE intron_count <= 0"
    ).fetchone()[0]

    species_rows = cur.execute(
        """
        SELECT species, COUNT(DISTINCT homologous_site_id), COUNT(*)
        FROM site_species GROUP BY species ORDER BY species
        """
    ).fetchall()
    write_tsv(
        a.outdir / f"{a.prefix}_species_qc.tsv",
        ["Species", "Homologous_sites_present", "Unique_site_memberships", "Status"],
        [(sp, sites, memberships, "PASS" if sites > 0 and sites == memberships else "FAIL")
         for sp, sites, memberships in species_rows],
    )

    phase_rows = cur.execute(
        "SELECT intron_phase, COUNT(*) FROM sites GROUP BY intron_phase ORDER BY intron_phase"
    ).fetchall()
    write_tsv(
        a.outdir / f"{a.prefix}_phase_counts.tsv",
        ["Intron_phase", "Homologous_sites"], phase_rows,
    )

    occ = {}
    for (n,) in cur.execute(
        "SELECT COUNT(*) FROM site_species GROUP BY homologous_site_id"
    ):
        label = occupancy_bin(n)
        occ[label] = occ.get(label, 0) + 1
    order = ["01", "02", "03-05", "06-10", "11-20", "21-30", "31-40", "41-49", "50"]
    write_tsv(
        a.outdir / f"{a.prefix}_occupancy_counts.tsv",
        ["Species_occupancy_bin", "Homologous_sites", "Fraction"],
        [(x, occ.get(x, 0), f"{occ.get(x, 0) / max(1, n_sites):.8f}") for x in order],
    )

    multi_copy = cur.execute(
        """
        SELECT COUNT(*) FROM (
          SELECT p.homologous_site_id
          FROM site_proteins p GROUP BY p.homologous_site_id
          HAVING COUNT(*) > COUNT(DISTINCT p.species)
        )
        """
    ).fetchone()[0]
    con.close()

    species_fail = sum(1 for _, sites, memberships in species_rows if sites == 0 or sites != memberships)
    status = "PASS"
    if (n_sites == 0 or n_ids != n_sites or n_stats != n_sites or
            n_obs != EXPECTED_OBSERVATIONS or n_species != EXPECTED_SPECIES or
            bad_phase or bad_stats or species_fail or (max_occ or 0) > EXPECTED_SPECIES):
        status = "FAIL"

    metrics = [
        ("Expected_OK_observations", EXPECTED_OBSERVATIONS),
        ("Observed_site_observations", n_obs),
        ("Expected_species", EXPECTED_SPECIES),
        ("Observed_species", n_species),
        ("Unique_homologous_sites", n_sites),
        ("Site_IDs_assigned", n_ids),
        ("Site_stats_rows", n_stats),
        ("Minimum_species_occupancy", min_occ if min_occ is not None else "NA"),
        ("Maximum_species_occupancy", max_occ if max_occ is not None else "NA"),
        ("Same_species_multicopy_sites", multi_copy),
        ("Invalid_phase_sites", bad_phase),
        ("Invalid_site_stat_rows", bad_stats),
        ("Species_QC_fail", species_fail),
        ("Run_status", status),
    ]
    write_tsv(a.outdir / f"{a.prefix}_run_qc.tsv", ["Metric", "Value"], metrics)
    print(f"Sites={n_sites:,}; observations={n_obs:,}; species={n_species}; status={status}", flush=True)


if __name__ == "__main__":
    main()
