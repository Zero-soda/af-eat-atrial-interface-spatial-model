#!/usr/bin/env node

import fs from "node:fs/promises";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { gunzipSync } from "node:zlib";

import { SpreadsheetFile, Workbook } from "@oai/artifact-tool";


const HERE = path.dirname(fileURLToPath(import.meta.url));
const ROOT = path.resolve(HERE, "..");
const SOURCE_DIR = path.join(ROOT, "source_data");
const SUPP_DIR = path.join(ROOT, "supplementary_tables");
const RENDER_DIR = path.join(SOURCE_DIR, "rendered_workbooks");
const OUTPUT_DIR = path.join(ROOT, "outputs", "cross_atlas_submission");

const ACCENT = "#1F4E78";
const HEADER_FILL = "#DCE6F1";
const SUBTLE_FILL = "#F3F6F8";
const GRID = "#CCD6E0";


const sourceSheets = [
  {
    display: "Figure 2",
    panels: "all",
    sheet: "F2 ROI scores",
    file: "data/processed/gse261363_roi_scores.tsv",
    description: "ROI coordinates, annotations and original spatial module scores"
  },
  {
    display: "Figure 3",
    panels: "all",
    sheet: "F3 patient means",
    file: "results/gse261363_patient_level_score_summary.tsv",
    description: "Patient-level mean scores by tissue side and border or distal region"
  },
  {
    display: "Figure 4",
    panels: "all",
    sheet: "F4 patient deltas",
    file: "results/gse261363_border_delta_by_patient.tsv",
    description: "Individual patient border-minus-distal score differences"
  },
  {
    display: "Figure 4",
    panels: "group means",
    sheet: "F4 effect summary",
    file: "results/gse261363_border_delta_effect_summary.tsv",
    description: "Rhythm-group summaries of patient-level border effects"
  },
  {
    display: "Figure 5",
    panels: "primary signal",
    sheet: "F5 model contrasts",
    file: "results/gse261363_model_contrasts.tsv",
    description: "Primary spatial score contrasts used in the robustness overview"
  },
  {
    display: "Figure 5",
    panels: "leave one patient out",
    sheet: "F5 patient omission",
    file: "results/gse261363_leave_one_patient_robustness.tsv",
    description: "Descriptive leave-one-patient leverage diagnostics"
  },
  {
    display: "Figure 5",
    panels: "single gene dropout",
    sheet: "F5 gene dropout",
    file: "results/gse261363_gene_dropout_summary.tsv",
    description: "Summary of single-gene dropout direction preservation"
  },
  {
    display: "Figure 6",
    panels: "a and d",
    sheet: "F6 sample scores",
    file: "data/processed/external_validation_sample_scores.tsv",
    description: "Sample-level module scores and cohort metadata for external validation"
  },
  {
    display: "Figure 6",
    panels: "b to d",
    sheet: "F6 cohort effects",
    file: "data/processed/external_validation_effects.tsv",
    description: "Cohort-specific Hedges' g values and HC3-robust adjusted contrasts"
  },
  {
    display: "Figure 6",
    panels: "b",
    sheet: "F6 meta analysis",
    file: "data/processed/external_validation_meta_analysis.tsv",
    description: "Two-cohort random-effects synthesis and heterogeneity diagnostics"
  },
  {
    display: "Figure 6",
    panels: "e",
    sheet: "F6 matched controls",
    file: "data/processed/external_validation_random_controls.tsv",
    description: "Expression-matched random-module empirical control results"
  },
  {
    display: "Supplementary Figure 2",
    panels: "a and d",
    sheet: "SF2 CITE sample scores",
    file: "data/processed/gse263154_module_scores.tsv",
    description: "Sample-level RNA and ADT module scores for paired EAT and RAA"
  },
  {
    display: "Supplementary Figure 2",
    panels: "b and c",
    sheet: "SF2 paired deltas",
    file: "results/gse263154_eat_raa_paired_deltas.tsv",
    description: "Donor-level EAT-minus-RAA RNA and ADT module-score differences"
  },
  {
    display: "Supplementary Figure 2",
    panels: "e",
    sheet: "SF2 VDJ summary",
    file: "results/gse263154_vdj_summary.tsv",
    description: "Sample-level productive TCR clonotype counts"
  },
  {
    display: "Figure 7",
    panels: "a",
    sheet: "F7 sample cell types",
    file: "results/gse238242_sample_cell_type_module_summary.tsv",
    description: "Donor and cell-type summaries used for sample composition"
  },
  {
    display: "Figure 7",
    panels: "b",
    sheet: "F7 original modules",
    file: "results/gse238242_cell_type_module_means.tsv",
    description: "Cell-type means for the original spatial model axes"
  },
  {
    display: "Figure 7",
    panels: "c",
    sheet: "F7 refined modules",
    file: "results/gse238242_refined_module_enrichment.tsv",
    description: "Cell-type enrichment of refined single-nucleus modules"
  },
  {
    display: "Figure 7",
    panels: "d",
    sheet: "F7 rhythm contrasts",
    file: "results/gse238242_cell_type_af_sr_contrasts.tsv",
    description: "Exploratory donor-level AF-minus-SR cell-type module contrasts"
  },
  {
    display: "Figure 8",
    panels: "b and d",
    sheet: "F8 refined ROI scores",
    file: "data/processed/gse261363_refined_roi_scores.tsv",
    description: "ROI annotations and back-projected refined cell-state scores"
  },
  {
    display: "Figure 8",
    panels: "c",
    sheet: "F8 refined deltas",
    file: "results/gse261363_refined_border_deltas.tsv",
    description: "Patient-level EAT border-minus-distal refined module effects"
  },
  {
    display: "Supplementary Figure 1",
    panels: "b and d",
    sheet: "SF1 random signatures",
    file: "results/gse261363_random_signature_control.tsv",
    description: "One thousand size-matched random-signature control iterations"
  },
  {
    display: "Supplementary Figure 1",
    panels: "c and d",
    sheet: "SF1 label permutations",
    file: "results/gse261363_spatial_label_permutation_control.tsv",
    description: "One thousand within-patient border and distal label permutations"
  },
  {
    display: "Supplementary Figure 1",
    panels: "b",
    sheet: "SF1 negative control",
    file: "results/gse261363_negative_control_summary.tsv",
    description: "Housekeeping-gene negative-control summary"
  },
  {
    display: "Supplementary Table 6",
    panels: "not plotted",
    sheet: "S6 adipocyte adjustment",
    file: "supplementary_tables/Supplementary_Table_6_adipocyte_interface_adjusted_sensitivity.tsv",
    description: "Patient-level adipocyte-interface transcript-adjusted sensitivity results"
  }
];

const supplementarySheets = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11].map((number) => {
  const matches = {
    1: ["dataset inventory", "Supplementary_Table_1_dataset_inventory.tsv"],
    2: ["signature inventory", "Supplementary_Table_2_signature_gene_inventory.tsv"],
    3: ["control summary", "Supplementary_Table_3_control_analysis_summary.tsv"],
    4: ["patient audit", "Supplementary_Table_4_patient_level_border_delta_audit.tsv"],
    5: ["composition sensitivity", "Supplementary_Table_5_tissue_composition_sensitivity.tsv"],
    6: ["adipocyte adjustment", "Supplementary_Table_6_adipocyte_interface_adjusted_sensitivity.tsv"],
    7: ["external cohort effects", "Supplementary_Table_7_external_validation_effects.tsv"],
    8: ["external meta-analysis", "Supplementary_Table_8_external_validation_meta_analysis.tsv"],
    9: ["external gene dropout", "Supplementary_Table_9_external_validation_leave_one_gene_out.tsv"],
    10: ["matched random controls", "Supplementary_Table_10_external_validation_random_controls.tsv"],
    11: ["single-nucleus overlap", "Supplementary_Table_11_hill2024_module_gene_overlap.tsv"]
  };
  const [label, filename] = matches[number];
  return {
    display: `Supplementary Table ${number}`,
    panels: "all",
    sheet: `Table ${number} ${label}`.slice(0, 31),
    file: `supplementary_tables/${filename}`,
    description: label
  };
});

const crossAtlasSourceSheets = [
  { display: "Figure 2", panels: "spatial maps", sheet: "F2 HCA spot scores", file: "data/processed/cross_atlas_hca_left_atrium_spot_scores.tsv.gz", description: "HCA left-atrial spot coordinates, annotations and frozen-axis scores" },
  { display: "Figure 2", panels: "correlations", sheet: "F2 HCA correlations", file: "data/processed/cross_atlas_hca_reference_correlations.tsv", description: "Section-level frozen-axis correlations with source-study cell abundances" },
  { display: "Figure 2", panels: "specificity", sheet: "F2 HCA specificity", file: "data/processed/cross_atlas_hca_reference_specificity.tsv", description: "Target-minus-maximum-off-target concordance" },
  { display: "Figure 2", panels: "Moran's I", sheet: "F2 HCA Moran I", file: "data/processed/cross_atlas_hca_morans_i.tsv", description: "Section-level spatial autocorrelation" },
  { display: "Figure 3", panels: "spatial maps", sheet: "F3 GSE218539 spots", file: "data/processed/cross_atlas_gse218539_spot_scores.tsv.gz", description: "GSE218539 in-tissue coordinates and frozen-axis scores" },
  { display: "Figure 3", panels: "correlations", sheet: "F3 atlas correlations", file: "data/processed/cross_atlas_gse218539_anchor_correlations.tsv", description: "Section-level correlations with non-overlapping anchor modules" },
  { display: "Figure 3", panels: "specificity", sheet: "F3 atlas specificity", file: "data/processed/cross_atlas_gse218539_anchor_specificity.tsv", description: "Target-minus-maximum-off-target anchor concordance" },
  { display: "Figure 3", panels: "Moran's I", sheet: "F3 atlas Moran I", file: "data/processed/cross_atlas_gse218539_morans_i.tsv", description: "Section-level spatial autocorrelation" },
  { display: "Figure 4", panels: "spatial application", sheet: "F4 GeoMx ROI scores", file: "data/processed/frozen_gse261363_roi_scores.tsv", description: "GeoMx region metadata, coordinates and frozen-axis scores" },
  { display: "Figure 4", panels: "patient deltas", sheet: "F4 patient deltas", file: "results/frozen_gse261363_patient_border_deltas.tsv", description: "Patient-level border-minus-distal effects" },
  { display: "Figure 4", panels: "effect summary", sheet: "F4 effect summary", file: "results/frozen_gse261363_effect_summary.tsv", description: "AF and SR means and descriptive enhancement estimates" },
  { display: "Figure 5", panels: "gene omission", sheet: "F5 gene omission", file: "results/frozen_gse261363_leave_one_gene_out.tsv", description: "Complete single-gene omission sensitivity" },
  { display: "Figure 5", panels: "random controls", sheet: "F5 matched controls", file: "results/frozen_gse261363_random_gene_controls.tsv", description: "Expression-matched random-gene empirical controls" },
  { display: "Figure 6", panels: "cohort effects", sheet: "F6 cohort effects", file: "data/processed/frozen_external_validation_effects.tsv", description: "Cohort-specific Hedges' g and adjusted effects" },
  { display: "Figure 6", panels: "meta-analysis", sheet: "F6 meta analysis", file: "data/processed/frozen_external_validation_meta_analysis.tsv", description: "Two-cohort random-effects synthesis" },
  { display: "Figure 6", panels: "matched controls", sheet: "F6 matched controls", file: "data/processed/frozen_external_validation_random_controls.tsv", description: "Expression-matched random-module controls" },
  { display: "Supplementary Figure 5", panels: "a", sheet: "SF5 spatial permutations", file: "data/processed/spatial_moran_permutation.tsv", description: "Within-section Moran permutation nulls and multiplicity-adjusted empirical values" },
  { display: "Supplementary Figure 5", panels: "a", sheet: "SF5 neighbour sensitivity", file: "data/processed/spatial_moran_neighbor_sensitivity.tsv", description: "Moran sensitivity across four, six and eight nearest neighbours" },
  { display: "Supplementary Figure 5", panels: "b", sheet: "SF5 donor summaries", file: "data/processed/spatial_donor_level_summary.tsv", description: "Section metrics averaged within donor and anatomy" },
  { display: "Supplementary Figure 5", panels: "b", sheet: "SF5 donor bootstrap", file: "data/processed/spatial_donor_cluster_bootstrap.tsv", description: "Donor-cluster bootstrap intervals retaining all sections per sampled donor" },
  { display: "Supplementary Figure 5", panels: "c", sheet: "SF5 common gene", file: "data/processed/spatial_common_gene_sensitivity.tsv", description: "Cross-atlas rescoring restricted to GeoMx-detectable module genes" },
  { display: "Supplementary Figure 6", panels: "a-b", sheet: "SF6 UCell sensitivity", file: "data/processed/spatial_ucell_sensitivity.tsv", description: "Alternative rank-based target-correlation and Moran sensitivity results" },
  { display: "Supplementary Figure 6", panels: "c", sheet: "SF6 derivation donor LOO", file: "data/processed/derivation_donor_leave_one_out.tsv", description: "Module reselection and spatial validation after omission of each derivation donor" },
  { display: "Supplementary Figure 6", panels: "d", sheet: "SF6 strict random summary", file: "results/gse261363_multifeature_random_controls.tsv", description: "Expression- and detection-matched, correlation-proximity-constrained random-module summary" },
  { display: "Supplementary Figure 6", panels: "d", sheet: "SF6 strict random null", file: "results/gse261363_multifeature_random_distribution.tsv.gz", description: "Iteration-level multifeature random-module null distribution" }
];

const crossAtlasSupplementarySheets = [
  { display: "Supplementary Table 1", panels: "all", sheet: "T1 frozen modules", file: "data/processed/cross_atlas_frozen_modules.tsv", description: "Final frozen module membership and rank" },
  { display: "Supplementary Table 2", panels: "all", sheet: "T2 derivation stats", file: "data/processed/cross_atlas_frozen_module_gene_statistics.tsv", description: "Donor coverage and target-compartment specificity" },
  { display: "Supplementary Table 3", panels: "all", sheet: "T3 HCA coverage", file: "data/processed/cross_atlas_gene_coverage.tsv", description: "HCA module and anchor gene coverage" },
  { display: "Supplementary Table 4", panels: "all", sheet: "T4 GSE218539 coverage", file: "data/processed/cross_atlas_gse218539_gene_coverage.tsv", description: "Per-section module and anchor coverage" },
  { display: "Supplementary Table 5", panels: "all", sheet: "T5 GeoMx coverage", file: "results/frozen_gse261363_gene_coverage.tsv", description: "Frozen-gene coverage in GeoMx" },
  { display: "Supplementary Table 6", panels: "all", sheet: "T6 external coverage", file: "data/processed/frozen_external_validation_gene_coverage.tsv", description: "Frozen-gene coverage in external cohorts" },
  { display: "Supplementary Table 7", panels: "all", sheet: "T7 external gene omit", file: "data/processed/frozen_external_validation_leave_one_gene_out.tsv", description: "External leave-one-gene-out effects" },
  { display: "Supplementary Table 8", panels: "all", sheet: "T8 CITE paired deltas", file: "results/gse263154_eat_raa_paired_deltas.tsv", description: "Donor-level paired CITE-seq tissue contrasts" },
  { display: "Supplementary Table 9", panels: "all", sheet: "T9 sample scores", file: "data/processed/frozen_external_validation_sample_scores.tsv", description: "External validation sample-level scores" },
  { display: "Supplementary Table 10", panels: "all", sheet: "T10 spatial permutations", file: "data/processed/spatial_moran_permutation.tsv", description: "Formal within-section spatial permutation tests" },
  { display: "Supplementary Table 11", panels: "all", sheet: "T11 donor bootstrap", file: "data/processed/spatial_donor_cluster_bootstrap.tsv", description: "Donor-cluster bootstrap summaries" },
  { display: "Supplementary Table 12", panels: "all", sheet: "T12 common gene", file: "data/processed/spatial_common_gene_sensitivity.tsv", description: "Common-gene transfer sensitivity results" },
  { display: "Supplementary Table 13", panels: "all", sheet: "T13 common inventory", file: "data/processed/spatial_common_gene_inventory.tsv", description: "Module genes retained for common-gene rescoring" },
  { display: "Supplementary Table 14", panels: "all", sheet: "T14 provenance audit", file: "data/processed/dataset_provenance_overlap_audit.tsv", description: "Source-study provenance and possible donor-overlap audit" },
  { display: "Supplementary Table 15", panels: "all", sheet: "T15 UCell sensitivity", file: "data/processed/spatial_ucell_sensitivity.tsv", description: "Alternative UCell-style spatial scoring sensitivity" },
  { display: "Supplementary Table 16", panels: "all", sheet: "T16 derivation donor LOO", file: "data/processed/derivation_donor_leave_one_out.tsv", description: "Leave-one-derivation-donor-out module stability and transfer" },
  { display: "Supplementary Table 17", panels: "all", sheet: "T17 strict random summary", file: "results/gse261363_multifeature_random_controls.tsv", description: "Multifeature random-module control summary and adjusted empirical values" },
  { display: "Supplementary Table 18", panels: "all", sheet: "T18 strict random null", file: "results/gse261363_multifeature_random_distribution.tsv.gz", description: "Iteration-level multifeature random-module null values" }
];


function parseTsv(text) {
  const rows = [];
  let row = [];
  let value = "";
  let quoted = false;

  for (let i = 0; i < text.length; i += 1) {
    const char = text[i];
    const next = text[i + 1];
    if (char === '"') {
      if (quoted && next === '"') {
        value += '"';
        i += 1;
      } else {
        quoted = !quoted;
      }
    } else if (char === "\t" && !quoted) {
      row.push(value);
      value = "";
    } else if ((char === "\n" || char === "\r") && !quoted) {
      if (char === "\r" && next === "\n") i += 1;
      row.push(value);
      if (row.some((cell) => cell !== "")) rows.push(row);
      row = [];
      value = "";
    } else {
      value += char;
    }
  }
  if (value !== "" || row.length > 0) {
    row.push(value);
    rows.push(row);
  }
  return rows;
}


function coerce(value) {
  if (value === "") return null;
  if (/^-?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$/.test(value)) return Number(value);
  if (value === "True") return true;
  if (value === "False") return false;
  return value;
}


function columnName(index) {
  let n = index + 1;
  let name = "";
  while (n > 0) {
    const remainder = (n - 1) % 26;
    name = String.fromCharCode(65 + remainder) + name;
    n = Math.floor((n - 1) / 26);
  }
  return name;
}


function safePreviewName(name) {
  return name.replace(/[^A-Za-z0-9]+/g, "_").replace(/^_+|_+$/g, "");
}


function styleDataSheet(sheet, rows) {
  const rowCount = rows.length;
  const colCount = rows[0].length;
  let needsTallRows = false;
  const all = sheet.getRangeByIndexes(0, 0, rowCount, colCount);
  all.format.font = { name: "Arial", size: 9, color: "#1F2933" };
  all.format.verticalAlignment = "center";

  const header = sheet.getRangeByIndexes(0, 0, 1, colCount);
  header.format.fill = HEADER_FILL;
  header.format.font = { name: "Arial", size: 9, bold: true, color: ACCENT };
  header.format.wrapText = true;
  header.format.rowHeight = 32;
  header.format.borders = { preset: "outside", style: "thin", color: GRID };
  sheet.freezePanes.freezeRows(1);
  sheet.showGridLines = false;

  for (let col = 0; col < colCount; col += 1) {
    const values = rows.slice(0, Math.min(rowCount, 120)).map((current) => current[col]);
    const headerLength = String(values[0] ?? "").length;
    const bodyLength = Math.max(0, ...values.slice(1).map((cell) => String(cell ?? "").length));
    const width = Math.min(42, Math.max(10, Math.min(Math.max(headerLength, bodyLength) + 2, 32)));
    const column = sheet.getRangeByIndexes(0, col, rowCount, 1);
    column.format.columnWidth = width;
    const bodyValues = rows.slice(1).map((current) => current[col]).filter((cell) => cell !== null);
    if (bodyValues.length > 0 && bodyValues.every((cell) => typeof cell === "number")) {
      const hasDecimals = bodyValues.some((cell) => !Number.isInteger(cell));
      column.setNumberFormat(hasDecimals ? "0.000" : "#,##0");
      column.format.horizontalAlignment = "right";
    } else {
      column.format.horizontalAlignment = "left";
      if (rowCount <= 100 && bodyLength > 48) {
        column.format.wrapText = true;
        needsTallRows = true;
      }
    }
  }
  if (needsTallRows && rowCount > 1) {
    sheet.getRangeByIndexes(1, 0, rowCount - 1, colCount).format.rowHeight = 54;
  }
}


async function addTsvSheet(workbook, item) {
  const fullPath = path.join(ROOT, item.file);
  const raw = await fs.readFile(fullPath);
  const text = item.file.endsWith(".gz") ? gunzipSync(raw).toString("utf8") : raw.toString("utf8");
  const parsed = parseTsv(text);
  if (parsed.length < 2) throw new Error(`No data rows found in ${item.file}`);
  const width = parsed[0].length;
  if (!parsed.every((row) => row.length === width)) throw new Error(`Inconsistent TSV width in ${item.file}`);
  const rows = parsed.map((row) => row.map(coerce));
  const sheet = workbook.worksheets.add(item.sheet);
  sheet.getRangeByIndexes(0, 0, rows.length, width).values = rows;
  styleDataSheet(sheet, rows);
  return { rows: rows.length - 1, columns: width };
}


function addReadme(workbook, title, subtitle, mappings) {
  const sheet = workbook.worksheets.add("README");
  sheet.showGridLines = false;
  sheet.getRange("A1:F1").merge();
  sheet.getRange("A1").values = [[title]];
  sheet.getRange("A1:F1").format.font = { name: "Arial", size: 16, bold: true, color: "#FFFFFF" };
  sheet.getRange("A1:F1").format.fill = ACCENT;
  sheet.getRange("A1:F1").format.rowHeight = 30;
  sheet.getRange("A3:F3").merge();
  sheet.getRange("A3").values = [[subtitle]];
  sheet.getRange("A3:F3").format.font = { name: "Arial", size: 10, color: "#334E68" };
  sheet.getRange("A3:F3").format.wrapText = true;
  sheet.getRange("A3:F3").format.rowHeight = 42;

  const header = ["Display item", "Panel", "Worksheet", "Source file", "Description", "Data level"];
  const body = mappings.map((item) => [
    item.display,
    item.panels,
    item.sheet,
    item.file,
    item.description,
    item.display.startsWith("Figure") || item.display.startsWith("Supplementary Figure") ? "figure source data" : "supplementary data"
  ]);
  sheet.getRangeByIndexes(4, 0, body.length + 1, header.length).values = [header, ...body];
  const headerRange = sheet.getRange("A5:F5");
  headerRange.format.fill = HEADER_FILL;
  headerRange.format.font = { name: "Arial", size: 9, bold: true, color: ACCENT };
  headerRange.format.borders = { preset: "outside", style: "thin", color: GRID };
  const bodyRange = sheet.getRangeByIndexes(5, 0, body.length, header.length);
  bodyRange.format.font = { name: "Arial", size: 9, color: "#1F2933" };
  bodyRange.format.verticalAlignment = "top";
  bodyRange.format.wrapText = true;
  bodyRange.format.borders = { preset: "inside", style: "thin", color: "#E6ECF1" };
  sheet.getRange("A5:F5").format.rowHeight = 26;
  sheet.getRangeByIndexes(5, 0, body.length, header.length).format.rowHeight = 36;
  [18, 16, 26, 42, 55, 22].forEach((width, index) => {
    sheet.getRangeByIndexes(0, index, body.length + 5, 1).format.columnWidth = width;
  });
  sheet.freezePanes.freezeRows(5);
}


async function verifyAndRender(workbook, label, mappings) {
  const sheetList = await workbook.inspect({ kind: "sheet", include: "id,name", maxChars: 8000 });
  console.log(sheetList.ndjson);
  const errorScan = await workbook.inspect({
    kind: "match",
    searchTerm: "#REF!|#DIV/0!|#VALUE!|#NAME\\?|#N/A",
    options: { useRegex: true, maxResults: 100 },
    summary: `${label} formula error scan`
  });
  console.log(errorScan.ndjson);

  await fs.mkdir(RENDER_DIR, { recursive: true });
  const names = ["README", ...mappings.map((item) => item.sheet)];
  for (const name of names) {
    const sheet = workbook.worksheets.getItem(name);
    const used = sheet.getUsedRange(true);
    const previewRows = Math.min(22, used.rowCount);
    const previewCols = Math.min(12, used.columnCount);
    const lastCell = `${columnName(previewCols - 1)}${previewRows}`;
    const preview = await workbook.render({
      sheetName: name,
      range: `A1:${lastCell}`,
      scale: 1,
      format: "png"
    });
    const bytes = new Uint8Array(await preview.arrayBuffer());
    await fs.writeFile(path.join(RENDER_DIR, `${label}_${safePreviewName(name)}.png`), bytes);
  }
}


async function buildWorkbook({ title, subtitle, mappings, output, label }) {
  const workbook = Workbook.create();
  addReadme(workbook, title, subtitle, mappings);
  for (const item of mappings) {
    const shape = await addTsvSheet(workbook, item);
    console.log(`${item.sheet}: ${shape.rows} rows x ${shape.columns} columns`);
  }
  await verifyAndRender(workbook, label, mappings);
  const exported = await SpreadsheetFile.exportXlsx(workbook);
  await fs.mkdir(path.dirname(output), { recursive: true });
  await exported.save(output);
  console.log(`Wrote ${output}`);
}


await buildWorkbook({
  title: "Source Data",
  subtitle: "Panel-mapped data underlying the quantitative displays in the atrial fibrillation EAT-atrial interface manuscript. Figure 1 is a conceptual schematic and has no quantitative source-data worksheet.",
  mappings: crossAtlasSourceSheets,
  output: path.join(SOURCE_DIR, "Source_Data.xlsx"),
  label: "SourceData"
});

await buildWorkbook({
  title: "Supplementary Data 1",
  subtitle: "Machine-readable supplementary tables for the public-data spatial modelling framework. Each worksheet preserves the original tabular variables and numeric precision.",
  mappings: crossAtlasSupplementarySheets,
  output: path.join(SUPP_DIR, "Supplementary_Data_1.xlsx"),
  label: "SupplementaryData"
});

await fs.mkdir(OUTPUT_DIR, { recursive: true });
await fs.copyFile(path.join(SOURCE_DIR, "Source_Data.xlsx"), path.join(OUTPUT_DIR, "Source_Data.xlsx"));
await fs.copyFile(path.join(SUPP_DIR, "Supplementary_Data_1.xlsx"), path.join(OUTPUT_DIR, "Supplementary_Data_1.xlsx"));
