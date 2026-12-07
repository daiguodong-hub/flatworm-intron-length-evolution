#!/usr/bin/env python3
"""Stream-QC the 50-species homologous-intron matrices."""

from __future__ import annotations

import argparse
import csv
from itertools import zip_longest
from pathlib import Path


EXPECTED_SITES = 1_882_301
EXPECTED_SPECIES = 50
EXPECTED_PRESENT_CELLS = 3_763_138
EXPECTED_MULTICOPY_SITES = 149_044
META_COLUMNS = 5
MISSING = {"", "NA", ".", "N/A"}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prefix", required=True, type=Path)
    args = parser.parse_args()
    prefix = str(args.prefix)
    paths = {
        "length": Path(prefix + "_homologous_intron_length_matrix.tsv"),
        "copy": Path(prefix + "_homologous_intron_copy_number_matrix.tsv"),
        "protein": Path(prefix + "_homologous_intron_protein_matrix.tsv"),
        "metadata": Path(prefix + "_homologous_intron_site_metadata.tsv"),
    }
    handles = {
        key: path.open("r", encoding="utf-8-sig", newline="", buffering=32 * 1024 * 1024)
        for key, path in paths.items()
    }
    failures: list[str] = []
    try:
        readers = {key: csv.reader(handle, delimiter="\t") for key, handle in handles.items()}
        headers = {key: next(reader) for key, reader in readers.items()}
        matrix_keys = ("length", "copy", "protein")
        species = headers["length"][META_COLUMNS:]
        if len(species) != EXPECTED_SPECIES or len(set(species)) != EXPECTED_SPECIES:
            failures.append("length_header_species")
        for key in ("copy", "protein"):
            if headers[key] != headers["length"]:
                failures.append(f"{key}_header_mismatch")

        rows = 0
        present_cells = {key: 0 for key in matrix_keys}
        row_errors = 0
        multicopy_sites = 0
        metadata_multi_index = headers["metadata"].index("Same_species_multi_copy")
        iterables = [readers[key] for key in ("length", "copy", "protein", "metadata")]
        for records in zip_longest(*iterables):
            if any(record is None for record in records):
                row_errors += 1
                break
            length_row, copy_row, protein_row, metadata_row = records
            rows += 1
            if rows % 250_000 == 0:
                print(f"[QC] {rows:,} sites checked", flush=True)
            ids = {row[0] for row in records}
            if len(ids) != 1:
                row_errors += 1
            for key, row in zip(matrix_keys, records[:3]):
                if len(row) != len(headers[key]):
                    row_errors += 1
                    continue
                if key == "copy":
                    # The matrix builder deliberately encodes absence as 0 in
                    # the copy-number matrix, whereas the other two matrices
                    # use the requested missing-value token (normally NA).
                    present_cells[key] += sum(
                        value.strip() not in MISSING and value.strip() != "0"
                        for value in row[META_COLUMNS:]
                    )
                else:
                    present_cells[key] += sum(
                        value.strip() not in MISSING
                        for value in row[META_COLUMNS:]
                    )
            if len(metadata_row) != len(headers["metadata"]):
                row_errors += 1
            elif metadata_row[metadata_multi_index].strip().upper() == "YES":
                multicopy_sites += 1
    finally:
        for handle in handles.values():
            handle.close()

    if rows != EXPECTED_SITES:
        failures.append("site_count")
    if row_errors:
        failures.append("row_alignment_or_width")
    for key, count in present_cells.items():
        if count != EXPECTED_PRESENT_CELLS:
            failures.append(f"{key}_present_cells")
    if multicopy_sites != EXPECTED_MULTICOPY_SITES:
        failures.append("multicopy_site_count")

    output = Path(prefix + "_homologous_matrices_run_qc.tsv")
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["Metric", "Value"])
        writer.writerows([
            ("Expected_sites", EXPECTED_SITES),
            ("Observed_sites", rows),
            ("Expected_species", EXPECTED_SPECIES),
            ("Observed_species", len(species)),
            ("Expected_present_cells", EXPECTED_PRESENT_CELLS),
            ("Length_matrix_present_cells", present_cells["length"]),
            ("Copy_matrix_present_cells", present_cells["copy"]),
            ("Protein_matrix_present_cells", present_cells["protein"]),
            ("Expected_multicopy_sites", EXPECTED_MULTICOPY_SITES),
            ("Observed_multicopy_sites", multicopy_sites),
            ("Row_errors", row_errors),
            ("Failure_reasons", ";".join(failures) if failures else "NONE"),
            ("Run_status", "FAIL" if failures else "PASS"),
        ])
    print(f"Sites={rows:,}; species={len(species)}; present cells={present_cells['length']:,}; "
          f"status={'FAIL' if failures else 'PASS'}")


if __name__ == "__main__":
    main()
