#!/usr/bin/env python3
"""Isolated, dependency-free report candidate; not used by pipeline processes."""
import argparse
import csv
import gzip
import html
import io
import json
import re
from datetime import datetime, timezone
from pathlib import Path


HERE = Path(__file__).resolve().parent
MISSING = {"", ".", "NA", "N/A", "None"}
SCORE_FIELDS = (
    ("RankVar", ("RANK_VAR", "RankVar", "RANKVAR")),
    ("RankScore", ("RANK_SCORE", "RankScore", "RANKSCORE")),
    ("PhenoSV event", ("PHENO_SCORE", "PhenoSV", "PHENOSV")),
    ("PhenoSV selected gene", ("PHENOSV_GENE_SCORE",)),
)


def esc(value):
    return html.escape(str(value), quote=True)


def present(value):
    return value is not None and str(value).strip() not in MISSING


def display(value):
    return str(value).strip() if present(value) else "—"


def first(mapping, keys, default="."):
    return next((mapping[k] for k in keys if present(mapping.get(k))), default)


def result(rows=None, warnings=None, meta=None, state=None):
    rows = rows or []
    return {"rows": rows, "warnings": warnings or [], "meta": meta or {},
            "state": state or ("loaded" if rows else "empty")}


def read_text(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", errors="strict", newline="") as handle:
        return handle.read()


def input_reader(reader):
    def wrapped(path, *args):
        if path is None:
            return result(state="not_supplied")
        try:
            return reader(read_text(path), *args)
        except (OSError, UnicodeError, ValueError, csv.Error, TypeError, KeyError) as exc:
            return result(state="error", warnings=[str(exc)])
    return wrapped


def parse_info(text):
    values = {}
    for item in text.split(";"):
        if not item or item == ".":
            continue
        key, sep, value = item.partition("=")
        values[key] = value if sep else "true"
    # Match the producer's recovery of historical SOURCE=a;b values.
    sources = [v for v in re.split(r"[,;]", values.get("SOURCE", "")) if v]
    sources += [name for name in ("clinvar", "rankvar", "rankscore", "phenosv")
                if values.get(name, "").lower() == "true" and name not in sources]
    if sources:
        values["SOURCE"] = ",".join(sources)
    return values


def variant_record(line, header, sample_idx):
    parts = line.split("\t")
    if len(parts) < 8 or not parts[1].isdigit() or int(parts[1]) < 1:
        raise ValueError("Invalid VCF record: expected at least eight fields and a positive POS")
    info = parse_info(parts[7])
    fmt, notes = {}, []
    if sample_idx is not None:
        if len(parts) > sample_idx:
            fmt = dict(zip(parts[8].split(":"), parts[sample_idx].split(":")))
        else:
            notes.append("Selected sample column is absent; genotype unavailable.")
    gt = fmt.get("GT", ".")
    if not re.fullmatch(r"(?:\.|[0-9]+)(?:[/|](?:\.|[0-9]+))*", gt) or any(
            allele != "." and int(allele) > len(parts[4].split(","))
            for allele in re.split(r"[/|]", gt) if allele.isdigit()):
        notes.append("Malformed GT; genotype unavailable. Original FORMAT values are retained in Evidence.")
        gt = "."
    return {"Chrom": parts[0], "Pos": parts[1], "Ref": parts[3], "Alt": parts[4],
            "Rank": info.get("PRIO_RANK", "."),
            "Gene": first(info, ("PHENOSV_GENE", "IMPACTED_GENES", "Gene", "Gene.refGene")),
            "Category": info.get("PRIO_CAT", "."),
            "Scenario score": info.get("PRIO_MAX_SCORE", "."),
            "GT": gt, "FILTER": parts[6], "QUAL": parts[5],
            "Source": info.get("SOURCE", "."), "Model": info.get("MODEL", "."),
            "Scenario members": info.get("PRIO_GROUP_SIZE", "."),
            "_info": info, "_format": fmt, "_record": line, "_warnings": notes}


@input_reader
def load_vcf(text, sample):
    rows, warnings, header = [], [], None
    sample_idx, samples, chosen = None, [], "Not available"
    malformed = 0
    for line_no, line in enumerate(text.splitlines(), 1):
        if not line or line.startswith("##"):
            continue
        if line.startswith("#CHROM\t"):
            header = line.lstrip("#").split("\t")
            if header[:8] != ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]:
                raise ValueError("Unrecognized VCF header")
            samples = header[9:]
            if sample in samples:
                sample_idx = 9 + samples.index(sample)
                chosen = sample
            elif len(samples) == 1:
                sample_idx = 9
                chosen = samples[0]
                warnings.append("Sole-sample fallback: VCF sample '" + chosen +
                                "' used for report sample '" + sample + "'.")
            elif samples:
                warnings.append("Sample-selection issue: multiple VCF samples and no exact match for '" +
                                sample + "'. Genotype unavailable; the first sample was not selected.")
            continue
        if line.startswith("#"):
            continue
        if header is None:
            raise ValueError("Missing #CHROM VCF header")
        try:
            record = variant_record(line, header, sample_idx)
            rows.append(record)
            warnings.extend("Line " + str(line_no) + ": " + note for note in record["_warnings"])
        except ValueError as exc:
            malformed += 1
            warnings.append("Line " + str(line_no) + ": " + str(exc))
    if header is None:
        raise ValueError("Missing #CHROM VCF header")
    return result(rows, warnings, {"VCF samples": ", ".join(samples) or "None supplied",
                                  "VCF sample used": chosen},
                  state="error" if malformed and not rows else None)


@input_reader
def load_gene(text):
    rows, header = [], None
    for line in text.splitlines():
        if line.startswith("#RANK\t") or line.startswith("#RANK "):
            header = [col.strip().lstrip("#") for col in line.split("\t")]
            if not {"RANK", "GENE", "PRIORITY_TIER", "MAX_SCORE", "VCF_LINE"}.issubset(header):
                raise ValueError("Gene report is missing required columns")
            continue
        if not line.strip() or line.startswith("##"):
            continue
        if header is None:
            raise ValueError("Missing #RANK gene/scenario header")
        parts = line.split("\t", len(header) - 1)
        if len(parts) < len(header):
            raise ValueError("Incomplete gene/scenario record")
        rows.append({key: (value if key == "VCF_LINE" else value.strip())
                     for key, value in zip(header, parts)})
    if header is None:
        raise ValueError("Missing #RANK gene/scenario header")
    return result(rows)


def tsv_rows(text, required):
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    if not reader.fieldnames or not required.issubset(reader.fieldnames):
        raise ValueError("Unrecognized tabular header; expected " + ", ".join(sorted(required)))
    rows = []
    for row in reader:
        if not any(present(v) for v in row.values() if not isinstance(v, list)):
            continue
        if None in row or any(value is None for value in row.values()):
            raise ValueError("Tabular row has a different number of fields than its header")
        rows.append(row)
    return rows


@input_reader
def load_mito(text):
    return result(tsv_rows(text, {"chrom", "pos", "ref", "alt", "caller_af", "caller_dp"}))


@input_reader
def load_repeat(text):
    lines = [line for line in text.splitlines() if line.strip()]
    if not lines:
        raise ValueError("Empty repeat input has no recognizable format")
    if lines[0].startswith("Chr\t"):
        rows = tsv_rows(text, {"Chr", "Start", "End", "Motif", "Gene", "Patient_Allele1",
                               "Patient_Allele2", "Pathogenic_Cutoff", "Inheritance"})
        return result(rows, meta={"format": "NanoRepeat", "messages": ""})
    if lines[0].startswith("LocusId\t"):
        return result(tsv_rows(text, {"LocusId", "Genotype", "GenotypeConfidenceInterval"}),
                      meta={"format": "ExpansionHunter", "messages": ""})
    # The producer's result section is authoritative. Brackets in earlier
    # console messages (including INFO []) must never become a finding array.
    marker = "--- Filtered Results ---"
    offset = text.find(marker)
    start = offset + len(marker) if offset >= 0 else 0
    body = text[start:].lstrip()
    prefix = text[:len(text) - len(body)]
    if body.startswith("["):
        data, length = json.JSONDecoder().raw_decode(body)
        if not isinstance(data, list) or any(not isinstance(item, dict) or
                                            "LocusId" not in item or "Genotype" not in item
                                            for item in data):
            raise ValueError("ExpansionHunter result array has unrecognized records")
        messages = (prefix + body[length:]).strip()
        warnings = [line for line in messages.splitlines() if
                    any(token in line.lower() for token in ("error", "warning", "could not", "skipping"))]
        return result(data, warnings, {"format": "ExpansionHunter", "messages": messages})
    if "No genes exceeded their pathogenic thresholds." in body:
        warnings = [line for line in lines if any(token in line.lower() for token in
                    ("error", "warning", "could not", "skipping"))]
        return result([], warnings, {"format": "ExpansionHunter", "messages": text})
    raise ValueError("Could not parse supplied repeat input as NanoRepeat TSV or ExpansionHunter findings")


def fields_html(fields):
    return '<dl class="field-list">' + "".join(
        "<div><dt>" + esc(key) + "</dt><dd>" + esc(display(value)) + "</dd></div>"
        for key, value in fields.items() if not key.startswith("_")) + "</dl>"


def raw_html(label, text):
    return '<section class="raw"><h3>' + esc(label) + "</h3><pre>" + esc(text) + "</pre></section>"


def source_scores(info):
    return {label: first(info, aliases) for label, aliases in SCORE_FIELDS
            if present(first(info, aliases))}


def variant_label(row):
    info = row["_info"]
    svtype = first(info, ("PIPEVAR_SVTYPE", "SVTYPE"), "")
    locus = row["Chrom"] + ":" + row["Pos"]
    alt = row["Alt"]
    if "[" in alt or "]" in alt or svtype == "BND":
        return locus + " BND · " + alt
    if svtype or alt.startswith("<"):
        if present(info.get("END")):
            locus += "–" + info["END"]
        return locus + " " + (svtype or alt.strip("<>"))
    return locus + " " + row["Ref"] + ">" + alt


def gene_view(row):
    members = row["VCF_LINE"].split(" ||| ")
    evidence = fields_html({k: v for k, v in row.items() if k != "VCF_LINE"})
    evidence += '<h3>Scenario members · ' + str(len(members)) + "</h3>"
    for idx, line in enumerate(members, 1):
        evidence += raw_html("Member " + str(idx) + " · complete original VCF record", line)
    return [row["RANK"], row["GENE"], row["PRIORITY_TIER"], len(members), row["MAX_SCORE"]], evidence


def nuclear_view(row):
    evidence = fields_html({k: v for k, v in row.items() if not k.startswith("_")})
    scores = source_scores(row["_info"])
    if scores:
        evidence += "<h3>Individual source scores</h3>" + fields_html(scores)
    evidence += "<h3>All INFO annotations</h3>" + fields_html(row["_info"])
    evidence += "<h3>Selected sample FORMAT fields</h3>" + fields_html(row["_format"])
    evidence += raw_html("Complete original VCF record", row["_record"])
    return [row["Rank"], row["Gene"], variant_label(row), row["GT"], row["Category"],
            row["Scenario score"]], evidence


def percent(value):
    if not present(value):
        return "."
    try:
        return format(float(value) * 100, ".4g") + "%"
    except ValueError:
        return value


def mito_view(row):
    locus = str(row["chrom"]) + ":" + str(row["pos"]) + " " + row["ref"] + ">" + row["alt"]
    scores = "APOGEE2 " + display(row.get("apogee2_score")) + " · MitoTip " + display(row.get("mitotip_score"))
    evidence = "<h3>Complete mitochondrial source fields</h3>" + fields_html(row)
    evidence += raw_html("Original TSV record", "\t".join(row.keys()) + "\n" + "\t".join(row.values()))
    return [locus, row.get("gene_symbol", "."), percent(row.get("caller_af")),
            row.get("caller_dp", "."), scores], evidence


def repeat_view(row, kind):
    if kind == "NanoRepeat":
        values = [row.get("Gene"), row.get("Motif"),
                  display(row.get("Patient_Allele1")) + " / " + display(row.get("Patient_Allele2")),
                  "> " + display(row.get("Pathogenic_Cutoff")), row.get("Inheritance")]
    else:
        values = [row.get("LocusId"), row.get("Genotype"), row.get("GenotypeConfidenceInterval", ".")]
    # The upstream numeric threshold flag is not a clinical classification.
    evidence = "<p>Flagged upstream</p>" + fields_html(row)
    evidence += raw_html("Complete source finding", json.dumps(row, indent=2, ensure_ascii=False))
    return values, evidence


def table_html(table_id, columns, views, noun):
    table = '<div class="toolbar"><label>Search all evidence<input class="search" type="search" data-table="' + table_id + '" placeholder="Gene, variant, annotation…"></label>'
    table += '<span class="result-count" data-for="' + table_id + '" aria-live="polite">Showing all ' + str(len(views)) + " " + noun + "</span></div>"
    table += '<div class="table-scroll" tabindex="0" role="region" aria-label="' + esc(noun) + ' table"><table class="report-table" data-row-label="' + esc(noun) + '" id="' + table_id + '"><caption class="sr-only">' + esc(noun) + "</caption><thead><tr>"
    for label, kind in columns:
        table += '<th scope="col" aria-sort="none"><button type="button" class="sort-button" data-kind="' + kind + '">' + esc(label) + '<span aria-hidden="true"> ↕</span></button></th>'
    table += '<th scope="col">Evidence</th></tr></thead>'
    for index, (values, evidence) in enumerate(views):
        row_id = table_id + "-evidence-" + str(index)
        table += '<tbody class="record-group" data-original="' + str(index) + '"><tr class="summary-row">'
        for value in values:
            sort = str(value).strip() if present(value) else ""
            table += '<td data-sort="' + esc(sort) + '">' + esc(display(value)) + "</td>"
        table += '<td><button type="button" class="evidence-toggle" data-target="' + row_id + '" aria-controls="' + row_id + '" aria-expanded="false">Expand<span class="sr-only"> evidence for record ' + str(index + 1) + '</span></button></td></tr>'
        table += '<tr class="evidence-row" id="' + row_id + '" hidden><td colspan="' + str(len(columns) + 1) + '"><div class="detail-grid">' + evidence + "</div></td></tr></tbody>"
    table += '</table></div><p class="empty-search" data-for="' + table_id + '" hidden>No matching records. Clear the search to show all rows.</p>'
    return table


def status_label(data):
    return {"loaded": str(len(data["rows"])), "empty": "0", "not_supplied": "Not supplied",
            "error": "Input error"}[data["state"]]


def warnings_html(data):
    if not data["warnings"]:
        return ""
    return '<details class="warnings"><summary>Input notes / producer warnings (' + str(len(data["warnings"])) + ")</summary><ul>" + "".join("<li>" + esc(w) + "</li>" for w in data["warnings"]) + "</ul></details>"


def section_html(tab_id, title, data, columns, views, noun, note="", extra=""):
    active = tab_id == "gene"
    body = '<section class="panel" id="' + tab_id + '" role="tabpanel" aria-labelledby="tab-' + tab_id + '"' + ("" if active else " hidden") + '><div class="panel-heading"><h2>' + esc(title) + "</h2></div>"
    if note:
        body += '<p class="note">' + esc(note) + "</p>"
    body += extra + warnings_html(data)
    if data["state"] == "error":
        body += '<div class="status status-error">Could not parse supplied input. Review the input notes above.</div>'
    elif data["state"] == "not_supplied":
        body += '<div class="status">Not supplied. Analysis execution status is not available from these inputs.</div>'
    elif data["state"] == "empty":
        message = "0 loci flagged in supplied report." if tab_id == "repeats" else "0 records in supplied prioritized report."
        body += '<div class="status">' + message + "</div>"
    if data["rows"]:
        body += table_html(tab_id + "-table", columns, views, noun)
    return body + "</section>"


def build_report(args):
    variants = load_vcf(args.prio_vcf, args.sample)
    genes = load_gene(args.prio_gene_vcf)
    mito = load_mito(args.mito_tsv)
    repeats = load_repeat(args.repeat_tsv)
    repeat_kind = repeats["meta"].get("format", "ExpansionHunter")
    gene_columns = [("Rank", "number"), ("Gene", "text"), ("Category", "text"),
                    ("Members", "number"), ("Scenario score", "number")]
    nuclear_columns = [("Rank", "number"), ("Gene", "text"), ("Variant / event", "text"),
                       ("GT", "text"), ("Category", "text"), ("Scenario score", "number")]
    mito_columns = [("Variant", "text"), ("Gene", "text"), ("Caller AF", "number"),
                    ("Depth", "number"), ("Prediction scores", "text")]
    repeat_columns = ([("Gene", "text"), ("Motif", "text"), ("Alleles", "text"),
                       ("Cutoff", "text"), ("Inheritance", "text")] if repeat_kind == "NanoRepeat" else
                      [("Locus", "text"), ("Allele counts", "text"), ("Confidence intervals", "text")])
    rule = '<details class="filter-rules"><summary>Filter rules</summary><p>Current upstream priority rule requires all three: caller AF &gt; ' + esc(args.mito_min_af) + ", APOGEE2 &gt; " + esc(args.mito_min_apogee2) + ", and MitoTip &gt; " + esc(args.mito_min_mitotip) + '. Missing scores are treated as zero upstream. The renderer displays supplied rows; it does not apply these filters.</p><p>Support score/class is a local rule-based annotation, not a clinical classification. Excluded candidates and counts are not supplied.</p></details>'
    repeat_extra = ""
    if repeats["meta"].get("messages"):
        repeat_extra = '<details class="producer-messages"><summary>Producer messages</summary>' + raw_html("Source messages", repeats["meta"]["messages"]) + "</details>"
    sections = [
        section_html("gene", "Gene / Scenario Prioritization", genes, gene_columns,
                     [gene_view(row) for row in genes["rows"]], "scenarios",
                     "One gene can have multiple scenarios. Scenario scores retain source-specific ranking rules."),
        section_html("nuclear", "Prioritized Nuclear Variants", variants, nuclear_columns,
                     [nuclear_view(row) for row in variants["rows"]], "variants",
                     "Scenario score is copied to each member; individual source scores are in Evidence. Distinct records can share a scenario or event."),
        section_html("mito", "Mitochondrial Variants", mito, mito_columns,
                     [mito_view(row) for row in mito["rows"]], "mitochondrial records",
                     "Showing rows from the prioritized input. Caller AF is displayed as a percentage; the original fraction is in Evidence.", rule),
        section_html("repeats", "STR / Repeat Expansions · " + repeat_kind, repeats, repeat_columns,
                     [repeat_view(row, repeat_kind) for row in repeats["rows"]], "repeat records",
                     "Flagged upstream by configured thresholds; this is not a new clinical classification. " +
                     ("NanoRepeat uses a strict > cutoff." if repeat_kind == "NanoRepeat" else
                      "ExpansionHunter uses >= thresholds; machine-readable cutoffs and motifs are not included in the selected input."), repeat_extra),
    ]
    inputs = [("Gene / Scenario", args.prio_gene_vcf, genes), ("Nuclear variants", args.prio_vcf, variants),
              ("Mitochondrial", args.mito_tsv, mito), ("STR / Repeats", args.repeat_tsv, repeats)]
    provenance = {"Report sample": args.sample, "Generated (UTC)": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                  "Renderer": "Isolated review preview; production renderer unchanged",
                  **variants["meta"]}
    sections.append('<section class="panel" id="provenance" role="tabpanel" aria-labelledby="tab-provenance" hidden><div class="panel-heading"><h2>Provenance</h2></div><h3>Run information</h3>' + fields_html(provenance) +
                    '<h3>Supplied inputs</h3><div class="input-list">' + "".join(
                        '<div class="input-item"><strong>' + esc(label) + '</strong><span>' + esc(Path(path).name if path else "Not supplied") + '</span><span>' + esc({"loaded": "Loaded", "empty": "Parsed · zero records", "not_supplied": "Not supplied", "error": "Could not parse"}[data["state"]]) + '</span></div>'
                        for label, path, data in inputs) + '</div><p class="note">Reference assembly, analysis versions, run status and excluded-candidate counts are not inferred. Categories use separate upstream ranking rules. A prioritized mitochondrial TSV does not identify its VCF sample.</p></section>')
    labels = [("gene", "Gene / Scenario", genes), ("nuclear", "Nuclear", variants),
              ("mito", "Mitochondrial", mito), ("repeats", "STR / Repeats", repeats),
              ("provenance", "Provenance", None)]
    nav = '<nav class="tabs" role="tablist" aria-label="Result categories">' + "".join(
        '<button type="button" class="tab' + (' active' if tab_id == "gene" else '') + '" id="tab-' + tab_id + '" role="tab" aria-controls="' + tab_id + '" aria-selected="' + ('true' if tab_id == "gene" else 'false') + '" tabindex="' + ('0' if tab_id == "gene" else '-1') + '">' + esc(label) + (' <span class="badge">' + esc(status_label(data)) + '</span>' if data else '') + '</button>'
        for tab_id, label, data in labels) + '</nav>'
    css = (HERE / "report.css").read_text(encoding="utf-8")
    js = (HERE / "report.js").read_text(encoding="utf-8")
    return '<!doctype html>\n<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><meta http-equiv="Content-Security-Policy" content="default-src \'none\'; style-src \'unsafe-inline\'; script-src \'unsafe-inline\'; img-src data:; base-uri \'none\'; form-action \'none\'"><title>' + esc(args.title) + ' · ' + esc(args.sample) + '</title><style>' + css + '</style></head><body><div class="report"><header class="report-header"><p class="eyebrow">PIPEVAR / VARIANT REVIEW</p><h1>' + esc(args.title) + '</h1><p class="subtitle">Sample <strong>' + esc(args.sample) + '</strong><span class="meta"> · All rows, compact view</span></p></header><aside class="preview-banner">Synthetic review preview · fabricated genes, coordinates and evidence. Populated mitochondrial data is a hypothetical all-fields example. No production output is changed.</aside>' + nav + '<main>' + "".join(sections) + '</main><footer class="report-footer">Categories use separate upstream ranking rules. Missing values (—) mean not supplied, not zero.</footer></div><script>' + js + '</script></body></html>\n'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--prio-vcf", required=True)
    parser.add_argument("--prio-gene-vcf", required=True)
    parser.add_argument("--repeat-tsv")
    parser.add_argument("--mito-tsv")
    parser.add_argument("--output-html", required=True)
    parser.add_argument("--title", default="PipeVar final variant report")
    parser.add_argument("--mito-min-af", default="0.5")
    parser.add_argument("--mito-min-apogee2", default="0.5")
    parser.add_argument("--mito-min-mitotip", default="12.66")
    args = parser.parse_args()
    for path in (args.prio_vcf, args.prio_gene_vcf):
        if not Path(path).is_file():
            parser.error("Missing required input: " + path)
    Path(args.output_html).write_text(build_report(args), encoding="utf-8")


if __name__ == "__main__":
    main()
