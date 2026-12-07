import fs from "node:fs/promises";
import path from "node:path";
import { createRequire } from "node:module";
import { fileURLToPath } from "node:url";
const require = createRequire("C:/Program Files/WindowsApps/OpenAI.CodexPrimaryRuntime.v26-1112-737-0_26.1112.737.0_x64__3k8sg7r9htsxt/dependencies/node/bin/runtime.cjs");
const { SpreadsheetFile, Workbook } = require("@oai/artifact-tool");

const here = path.dirname(fileURLToPath(import.meta.url));
const projectTables = "D:/daiguodong/博后/博后课题/基因组研究/结果/绦虫73bp内含子的演化机制/起源/manuscript_tables";
const dataPath = path.join(projectTables, "four_genome_reconciliation_data.json");
const outputPath = path.join(projectTables, "Four_genome_results_current_data.xlsx");
const data = JSON.parse(await fs.readFile(dataPath, "utf8"));
const wb = Workbook.create();

function addSheet(name, title, subtitle, headers, rows, widths) {
  const sheet = wb.worksheets.add(name);
  const endCol = String.fromCharCode(64 + headers.length);
  sheet.showGridLines = false;
  sheet.getRange(`A1:${endCol}1`).merge();
  sheet.getRange("A1").values = [[title]];
  sheet.getRange(`A2:${endCol}2`).merge();
  sheet.getRange("A2").values = [[subtitle]];
  sheet.getRange(`A4:${endCol}4`).values = [headers];
  if (rows.length) sheet.getRange(`A5:${endCol}${4 + rows.length}`).values = rows;
  sheet.getRange(`A1:${endCol}1`).format = {
    fill: "#17324D",
    font: { bold: true, color: "#FFFFFF", size: 15 },
    verticalAlignment: "center",
  };
  sheet.getRange(`A2:${endCol}2`).format = {
    fill: "#EAF0F5",
    font: { color: "#34495E", italic: true, size: 10 },
    wrapText: true,
    verticalAlignment: "center",
  };
  sheet.getRange(`A4:${endCol}4`).format = {
    fill: "#2D7185",
    font: { bold: true, color: "#FFFFFF", size: 10 },
    wrapText: true,
    verticalAlignment: "center",
    borders: { preset: "outside", style: "thin", color: "#C7D5DF" },
  };
  if (rows.length) {
    const body = sheet.getRange(`A5:${endCol}${4 + rows.length}`);
    body.format = {
      font: { color: "#203040", size: 10 },
      wrapText: true,
      verticalAlignment: "center",
      borders: { insideHorizontal: { style: "hair", color: "#DCE4EA" } },
    };
    body.format.autofitRows();
  }
  sheet.getRange(`A1:${endCol}1`).format.rowHeight = 30;
  sheet.getRange(`A2:${endCol}2`).format.rowHeight = 34;
  sheet.getRange(`A4:${endCol}4`).format.rowHeight = 34;
  widths.forEach((w, i) => {
    const col = String.fromCharCode(65 + i);
    sheet.getRange(`${col}:${col}`).format.columnWidth = w;
  });
  sheet.freezePanes.freezeRows(4);
  return sheet;
}

const assemblyRows = data.current_genome_summary.map((r) => [
  r.Species_code,
  r.Scientific_name,
  r.Assembly_version,
  r.BioProject_accession,
  r.Species_code === "Emul" ? "Resequenced, reassembled, and reannotated" : "Newly sequenced, assembled, and annotated",
  r.Genome_sequence_count,
  r.Current_genome_Mb,
  r.N50_bp / 1e6,
  r.L50,
  r.GC_fraction * 100,
  r.N_fraction * 100,
  data.te_statistics.reported_totals[r.Species_code],
  data.te_statistics.current_version_ratios.find((x) => x.Species_code === r.Species_code).Provisional_TE_fraction_percent,
  "Current assembly confirmed; totals interpreted as bp; overlap basis not stated",
  r.BUSCO_gene_set_complete_percent,
]);
const current = addSheet(
  "Assembly summary",
  "Four Echinococcus genomes: current assembly data",
  "Current assembly metrics, TE summaries, and BUSCO results. The author confirmed the TE table uses these assembly versions. TE totals are interpreted as bp and divided by exact assembly length; the table does not specify whether totals are summed repeat length or unique genome coverage.",
  ["Code", "Species", "Assembly version", "BioProject", "Study contribution", "FASTA records", "Genome size (Mb)", "N50 (Mb)", "L50", "GC (%)", "N (%)", "Summed TE length (bp*)", "TE length / assembly (%)", "TE data status", "BUSCO complete proteome (%)"],
  assemblyRows,
  [12, 31, 21, 18, 39, 14, 16, 12, 8, 10, 10, 21, 22, 46, 29],
);
current.getRange("G5:G8").setNumberFormat("0.000");
current.getRange("H5:H8").setNumberFormat("0.000");
current.getRange("J5:K8").setNumberFormat("0.00");
current.getRange("F5:F8").setNumberFormat("#,##0");
current.getRange("L5:L8").setNumberFormat("#,##0");
current.getRange("M5:M8").setNumberFormat("0.00");
current.getRange("O5:O8").setNumberFormat("0.0");

const teSummaryRows = data.te_statistics.current_version_ratios.map((r) => [
  r.Species_code, r.Scientific_name, r.Reported_TE_total, r.TE_table_unit,
  r.Current_assembly_bp, r.Provisional_TE_fraction_percent,
  r.Legacy_manuscript_repeat_percent, r.Difference_vs_legacy_pp,
  r.Assembly_version, r.Provenance_status,
]);
const teSummarySheet = addSheet(
  "TE summary",
  "Repeat totals and fractions for the current assemblies",
  "The author confirmed the source table corresponds to the current assemblies. Fractions treat the class totals as bp and divide by exact assembly length. The earlier manuscript describes RepeatMasker 4.1.2, Repbase, and a custom library built with LTR_FINDER, RepeatModeler, and TRF, but the source workbook does not confirm that this exact pipeline or the same overlap convention produced these totals.",
  ["Code", "Species", "TE total (bp*)", "Unit interpretation", "Current assembly (bp)", "TE fraction (%)", "Legacy manuscript (%)", "Difference (percentage points)", "Current assembly version", "Status"],
  teSummaryRows,
  [12, 31, 18, 44, 23, 22, 22, 27, 24, 76],
);
teSummarySheet.getRange("F5:H8").setNumberFormat("0.00");
teSummarySheet.getRange("C5:C8").setNumberFormat("#,##0");
teSummarySheet.getRange("E5:E8").setNumberFormat("#,##0");

const teClassRows = data.te_statistics.class_rows.map((r) => [
  r.Repeat_class, r.Emul ?? null, r.Eshi ?? null, r.EgG3 ?? null, r.EcG6 ?? null,
]);
addSheet(
  "TE class counts",
  "Repeat-class values from the supplied workbook",
  "Values are reproduced from ALL_speccies_TE_statistics.xlsx. Assembly versions are author-confirmed; totals are treated as bp for the fraction calculations. The source workbook does not label units or state whether overlapping annotations were merged.",
  ["Repeat class", "E. multilocularis", "E. shiquicus", "E. granulosus G3", "E. canadensis G6"],
  teClassRows,
  [29, 22, 22, 24, 24],
);

const buscoRows = data.busco_results.map((r) => [
  r.Species_code,
  r.Scientific_name,
  path.basename(r.Input_proteome),
  r.BUSCO_version,
  r.Lineage_dataset,
  r.BUSCO_mode,
  r.Complete_percent,
  r.Single_copy_percent,
  r.Duplicated_percent,
  r.Fragmented_percent,
  r.Missing_percent,
  r.N,
  r.Complete_count,
  r.Single_copy_count,
  r.Duplicated_count,
  r.Fragmented_count,
  r.Missing_count,
]);
const buscoSheet = addSheet(
  "BUSCO summary",
  "BUSCO completeness of the four focal proteomes",
  "All four selected summaries used BUSCO 5.2.1, metazoa_odb10 (954 groups), and proteins mode. Completeness here describes the predicted protein sets, not genome assembly completeness.",
  ["Code", "Species", "Protein input", "BUSCO version", "Lineage", "Mode", "Complete (%)", "Single-copy (%)", "Duplicated (%)", "Fragmented (%)", "Missing (%)", "Groups searched", "Complete (n)", "Single-copy (n)", "Duplicated (n)", "Fragmented (n)", "Missing (n)"],
  buscoRows,
  [12, 31, 28, 14, 19, 12, 14, 15, 15, 15, 13, 15, 13, 15, 14, 14, 12],
);
buscoSheet.getRange("G5:K8").setNumberFormat("0.0");

const annotationRows = data.current_genome_summary.map((r) => [
  r.Species_code, r.Scientific_name, r.Gene_count, r.Gene_count_method,
  r.Transcript_count, r.Exon_records, r.CDS_records, r.Annotation_status,
]);
addSheet(
  "Gene annotation",
  "Four Echinococcus genomes: current annotation data",
  "Counts are taken from the current GFF-based summary. Gene-count method is retained because feature definitions vary across annotations.",
  ["Code", "Species", "Gene features", "Gene-count method", "Transcripts", "Exon records", "CDS records", "GFF status"],
  annotationRows,
  [12, 31, 15, 25, 15, 15, 15, 15],
);

const legacyRows = [];
for (const r of data.current_genome_summary) {
  const sp = r.Species_code;
  legacyRows.push([
    sp, "Genome size (Mb)", r.Legacy_genome_Mb_rounded, r.Current_genome_Mb,
    r.Genome_size_delta_Mb_vs_legacy_rounded,
    sp === "EgG3" ? "Difference is larger than the other rounded-size differences; confirm assembly release/version behind the legacy result." : "Small difference consistent with rounded legacy reporting; current exact bp value should be used.",
  ]);
  legacyRows.push([
    sp, "Gene count", r.Legacy_gene_count, r.Gene_count,
    r.Gene_count_delta_vs_legacy,
    r.Gene_count_delta_vs_legacy === 0 ? "Matches the legacy manuscript." : "Use current annotation count; the difference is two gene features.",
  ]);
  const rr = r.Legacy_repeat;
  const te = data.te_statistics.current_version_ratios.find((x) => x.Species_code === sp);
  legacyRows.push([
    sp, "Repeat content (%)", rr.legacy_manuscript_repeat_pct,
    `Current-version TE total/current assembly fraction: ${te.Provisional_TE_fraction_percent.toFixed(2)}% (totals treated as bp)`,
    "Current assembly confirmed; metric basis differs or is undocumented",
    `The author confirmed these are the current assembly versions. The ratio of summed TE bp to assembly length differs from the old manuscript percentage; old coordinate union was ${rr.legacy_table_union_pct_using_rounded_manuscript_size.toFixed(2)}%. These may be different metrics if the old percentage counts unique masked bases but the table sums repeat lengths. Confirm the overlap/denominator definition before replacing the old percentage.`,
  ]);
  legacyRows.push([
    sp, "BUSCO completeness", ">71% proteome completeness (legacy text; no per-species values)",
    `${r.BUSCO_gene_set_complete_percent.toFixed(1)}% complete proteome`,
    sp === "Emul" ? "Legacy >71% wording not supported at displayed precision" : "Supports legacy >71% statement for this species",
    sp === "Emul" ? "Current fixed/final protein-set summary is 71.0% at one-decimal precision. Report the four-species range (71.0 to 71.9%) unless unrounded output confirms >71%." : "Current fixed/final protein-set summary; BUSCO 5.2.1, metazoa_odb10, proteins mode. See BUSCO summary tab for S/D/F/M breakdown.",
  ]);
}
legacyRows.push([
  "All four", "Chromosome-level assembly", "Legacy manuscript: nine chromosomes per species",
  "Current FASTA sequence counts: 13, 451, 62, 70 for EcG6, EgG3, Eshi, Emul; counts include non-chromosome sequences and do not by themselves verify chromosome number.",
  "Context differs",
  "Retain the original Hi-C/contact and chromosome overview panels only after confirming they correspond to the assembly releases used for the current metrics.",
]);
addSheet(
  "Legacy audit",
  "Legacy manuscript values versus current data",
  "Legacy claims were transcribed from the prior manuscript and its supplementary workbook. Current values come from the current 50-species project tables. Differences are retained for review, not silently reconciled.",
  ["Species", "Metric", "Legacy source value", "Current study value", "Difference / status", "Interpretation and action"],
  legacyRows,
  [13, 25, 42, 50, 23, 86],
);

const gapRows = [
  ["Repeat sequence content and divergence", "Needed for a current repeat-composition subsection and to resolve the difference from the legacy percentages.", "The author confirmed the TE table uses the current four assemblies. It contains 61 repeat-class rows and per-species totals, treated here as bp. The earlier manuscript documents RepeatMasker 4.1.2/Repbase plus a custom library (LTR_FINDER, RepeatModeler, TRF) and repeat-divergence bins, but does not prove this table used the same pipeline or overlap convention.", "Confirm whether the totals are summed repeat lengths or non-overlapping masked bases and which denominator produced the old percentages. If the original divergence figure is retained, verify its source data match this table/build.", "The calculated TE-length/assembly ratios are 34.38%, 23.37%, 12.47%, and 14.17%. Report them explicitly as summed-length ratios; do not call them unique genome coverage until overlap handling is confirmed."],
  ["BUSCO exact values", "Useful for reporting per-species proteome completeness.", "Available for all four focal proteomes; all used BUSCO 5.2.1, metazoa_odb10, and proteins mode. Complete fractions range from 71.0% to 71.9%.", "No further BUSCO number is needed. Retain the four selected summaries and input labels with the submission files.", "Report these as predicted proteome completeness, not genome assembly completeness. At displayed precision, Emul is 71.0%, so avoid saying all four exceed 71%."],
  ["Assembly accessions and versions", "Needed for reproducibility and the genome summary table.", "Present in the current species manifest: LVRI_EgG3_1.0, LVRI_EgG6_1.0, LVRI_EShi_1.0, LVRI_EMul_1.0; BioProject PRJNA1297960.", "No additional data needed for the version/Project fields; verify public assembly accession numbers if they have since been assigned.", "Use current manifest nomenclature; old S Table 18 lists other reference accessions and does not describe all four study resources."],
  ["Chromosome count and Hi-C panels", "Needed only for statements about chromosome-level organization and nine chromosomes.", "Legacy manuscript states nine chromosomes each; original chromosome and Hi-C figures exist.", "Check current assembly release correspondence and retain original panels if they map to the current assembly versions.", "FASTA sequence count is not equivalent to chromosome count because unplaced sequences may be present."],
  ["Gene annotation summary", "Required to describe annotation output.", "Current values available: gene features, transcripts, exon records, and CDS records for all four species.", "Use current values from the first tab; note gene-count method because GFF feature definitions differ.", "EgG3 differs by +2 from legacy (13,222 to 13,224); other gene counts match."],
  ["Old ncRNA and AT-content supplement tables", "Optional; not needed for the current primary genome-resource subsection unless those topics are explicitly discussed.", "Old workbook S Table 2 (ncRNA) and S Table 4 (AT content) are historical results.", "Exclude from the new focal genome summary unless regenerated against current assemblies/annotations and used in the text.", "Do not carry these legacy tables forward by default."],
];
addSheet(
  "Data still needed",
  "Remaining data for the four-genome results",
  "Prioritized checklist of the information needed to complete a current, version-consistent genome-resource subsection and supplementary table.",
  ["Data item", "Why it matters", "What is currently available", "Next data needed", "Reporting boundary"],
  gapRows,
  [31, 52, 70, 75, 75],
);

wb.recalculate();
const check = await wb.inspect({ kind: "sheet,region", maxChars: 5500, tableMaxRows: 8, tableMaxCols: 9 });
console.log(check.ndjson);
const preview = await wb.render({ sheetName: "Assembly summary", range: "A1:O8", scale: 0.8, format: "png" });
await fs.writeFile(path.join(projectTables, "Four_genome_results_current_data_preview.png"), new Uint8Array(await preview.arrayBuffer()));
const file = await SpreadsheetFile.exportXlsx(wb);
await file.save(outputPath);
console.log(`EXPORTED ${outputPath}`);
