#!/usr/bin/env python3
"""Build synthetic, offline examples for the isolated report preview.

All loci, genes, scores and annotations here are fabricated interface fixtures.
This script never reads production data or modifies the production renderer.
"""

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent
FIXTURES = ROOT / "fixtures"
SAMPLE = "DEMO_SYNTHETIC"
GENE_HEADER = ["#RANK", "GENE", "PRIORITY_TIER", "MAX_SCORE", "RANKVAR", "RANKSCORE", "PHENOSV", "VCF_LINE"]
MITO_HEADER = [
    "chrom", "pos", "ref", "alt", "variant_key", "gene_symbol", "feature_type", "variant_class_mito",
    "caller_filter", "caller_qual", "caller_dp", "caller_ref_ad", "caller_alt_ad", "caller_af", "caller_tlod",
    "apogee2_score", "apogee2_probability", "apogee2_pred", "tapogee_score", "tapogee_unbiased_score",
    "mitotip_score", "mitotip_quartile", "mitotip_count", "mitotip_percentage", "mitotip_status",
    "mitomap_entry_count", "mitomap_reported_pathogenic", "mitomap_reported_polymorphism",
    "mitomap_disease_status_summary", "mitomap_disease_name_summary", "mitomap_heteroplasmy_summary",
    "mitomap_homoplasmy_summary", "mitomap_citation_count_max", "mitomap_source_tables", "mitomap_status",
    "embedded_mitomap_status", "embedded_mitomap_clinical_info", "clinvar_clnsig", "hgvs",
    "functional_effect_general", "functional_effect_detailed", "hmtvar_status", "mito_annotation_sources",
    "mt_pass_af", "mt_pass_apogee2", "mt_pass_mitotip", "mt_priority_reason", "mt_support_score", "mt_support_class",
]
REPEAT_HEADER = ["Chr", "Start", "End", "Motif", "Gene", "Patient_Allele1", "Patient_Allele2", "Pathogenic_Cutoff", "Inheritance"]
LONG_EVIDENCE = (
    "SYNTHETIC_ANNOTATION_" * 80
    + '<script>not executable</script> & "quoted" EVIDENCE_END_123'
)


def write_tsv(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def vcf_header():
    lines = ["##fileformat=VCFv4.2", "##source=PipeVar_synthetic_interface_preview"]
    lines += ['##contig=<ID=chr1,length=1000000>', '##contig=<ID=chr2,length=1000000>', '##contig=<ID=chr3,length=1000000>']
    info_fields = [
        ("Gene", "1", "String"), ("PHENOSV_GENE", "1", "String"),
        ("PRIO_RANK", "1", "Integer"), ("PRIO_TIER", "1", "Integer"),
        ("PRIO_CAT", "1", "String"), ("PRIO_MAX_SCORE", "1", "Float"),
        ("PRIO_GROUP_SIZE", "1", "Integer"), ("SOURCE", ".", "String"),
        ("MODEL", "1", "String"), ("RANK_VAR", "1", "Float"),
        ("PHENO_SCORE", "1", "Float"), ("PIPEVAR_SVTYPE", "1", "String"),
        ("SVTYPE", "1", "String"), ("END", "1", "Integer"),
        ("SVLEN", "1", "Integer"), ("PIPEVAR_GNOMAD_AF", "1", "Float"),
        ("PIPEVAR_GNOMAD_SOURCE", "1", "String"), ("NOTE", "1", "String"),
    ]
    lines += [f'##INFO=<ID={key},Number={number},Type={kind},Description="Synthetic {key} fixture">' for key, number, kind in info_fields]
    lines += [
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE",
    ]
    return lines


def variant(chrom, pos, identifier, ref, alt, rank, gene, category, score, source_score, group=1, genotype="0/1", extra=None, source="rankvar", model="Dominant"):
    info = {
        "Gene": gene, "PRIO_RANK": rank, "PRIO_TIER": 1, "PRIO_CAT": category,
        "PRIO_MAX_SCORE": score, "PRIO_GROUP_SIZE": group, "SOURCE": source,
        "MODEL": model, "PIPEVAR_GNOMAD_AF": 0,
        "PIPEVAR_GNOMAD_SOURCE": "GNOMAD41_MISSING_AS_ZERO",
    }
    info["PHENO_SCORE" if source == "phenosv" else "RANK_VAR"] = source_score
    if extra:
        info.update(extra)
    return "\t".join(map(str, [chrom, pos, identifier, ref, alt, 60, "PASS", ";".join(f"{key}={value}" for key, value in info.items()), "GT:DP:PS", f"{genotype}:100:200"]))


def write_nuclear(vcf_name, gene_name, records, scenarios):
    vcf_path = FIXTURES / vcf_name
    vcf_path.write_text("\n".join(vcf_header() + records) + "\n", encoding="utf-8")
    # VCF_LINE deliberately contains literal tabs, matching the actual upstream
    # writer. csv.writer would quote these and change that producer contract.
    gene_path = FIXTURES / gene_name
    lines = ["\t".join(GENE_HEADER)]
    for rank, gene, category, score, rankvar, phenosv, members in scenarios:
        columns = [rank, gene, category, score, rankvar, ".", phenosv, " ||| ".join(members)]
        lines.append("\t".join(map(str, columns)))
    gene_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return vcf_path, gene_path


def build_fixtures():
    FIXTURES.mkdir(parents=True, exist_ok=True)
    dominant = variant("chr1", 100100, "DEMO_AD", "A", "G", 1, "DEMO1", "RankVar_AD", .95, .95, extra={"NOTE": LONG_EVIDENCE})
    category = "RankVar_AR+RankVar_AR"
    pair1 = variant("chr2", 200100, "DEMO_PAIR_A", "C", "T", 2, "DEMO2", category, .85, .9, group=2, genotype="1|0", model="Recessive")
    pair2 = variant("chr2", 200900, "DEMO_PAIR_B", "G", "A", 2, "DEMO2", category, .85, .8, group=2, genotype="0|1", model="Recessive")
    deletion = variant("chr3", 300100, "DEMO_DEL", "N", "<DEL>", 3, "DEMO3", "PhenoSV_AD", .7, .7, source="phenosv", extra={"PHENOSV_GENE": "DEMO3", "END": 305099, "SVLEN": -5000, "SVTYPE": "DEL", "PIPEVAR_SVTYPE": "DEL"})
    vcf, genes = write_nuclear(
        f"{SAMPLE}.prio.vcf", f"{SAMPLE}.prio_gene.vcf", [dominant, pair1, pair2, deletion],
        [(1, "DEMO1", "RankVar_AD", .95, .95, ".", [dominant]),
         (2, "DEMO2", category, .85, ".9,.8", ".", [pair1, pair2]),
         (3, "DEMO3", "PhenoSV_AD", .7, ".", .7, [deletion])],
    )
    mito = {key: "." for key in MITO_HEADER}
    mito.update({
        "chrom": "chrM", "pos": 1000, "ref": "A", "alt": "G", "variant_key": "chrM|1000|A|G",
        "gene_symbol": "DEMO_MT", "feature_type": "hypothetical", "variant_class_mito": "hypothetical",
        "caller_filter": "PASS", "caller_qual": 60, "caller_dp": 250, "caller_ref_ad": 70,
        "caller_alt_ad": 180, "caller_af": .72, "apogee2_score": .83, "mitotip_score": 16.2,
        "functional_effect_detailed": "Hypothetical all-fields example; fabricated predictor combination, not a biological finding. " + LONG_EVIDENCE,
        "mito_annotation_sources": "SYNTHETIC_HYPOTHETICAL_ALL_FIELDS",
        "mt_pass_af": "yes", "mt_pass_apogee2": "yes", "mt_pass_mitotip": "yes",
        "mt_priority_reason": "caller_af>0.5;apogee2_score>0.5;mitotip_score>12.66",
        "mt_support_score": 1.44, "mt_support_class": "low",
    })
    mito_path = FIXTURES / f"{SAMPLE}.mito.prioritized.tsv"
    empty_mito = FIXTURES / f"{SAMPLE}.mito.empty.tsv"
    write_tsv(mito_path, MITO_HEADER, [mito])
    write_tsv(empty_mito, MITO_HEADER, [])
    repeats = [
        {"LocusId": "DEMO_STR_A", "Genotype": "15/72", "GenotypeConfidenceInterval": "14-16/69-75"},
        {"LocusId": "DEMO_STR_B", "Genotype": "22/84", "GenotypeConfidenceInterval": "21-23/80-88"},
    ]
    eh = FIXTURES / f"{SAMPLE}.eh.tsv"
    eh.write_text("FLAGGED: Synthetic demonstration loci meet configured thresholds.\n\n--- Filtered Results ---\n" + json.dumps(repeats, indent=4) + "\n", encoding="utf-8")
    eh_empty = FIXTURES / f"{SAMPLE}.eh.empty.tsv"
    eh_empty.write_text("INFO: No threshold defined for Locus 'DEMO_UNCONFIGURED'. Skipping.\nCould not parse genotype for Locus 'DEMO_PARSE_WARNING': './.'. Error: synthetic example\n\n--- Filtered Results ---\nNo genes exceeded their pathogenic thresholds.\n", encoding="utf-8")
    nano = FIXTURES / f"{SAMPLE}_nanorepeat_result.tsv"
    write_tsv(nano, REPEAT_HEADER, [
        dict(zip(REPEAT_HEADER, ["chr1", 400100, 400160, "CAG", "DEMO_STR_A", 18, 65, 40, "AD"])),
        dict(zip(REPEAT_HEADER, ["chr2", 500100, 500180, "GAA", "DEMO_STR_B", 25, 90, 60, "AR"])),
    ])
    malformed = FIXTURES / "malformed.tsv"
    malformed.write_text("this is not a recognized evidence header\nbroken optional evidence <script>not executable</script>\n", encoding="utf-8")
    many_records, many_scenarios = [], []
    for index in range(1, 81):
        score = round(1 - index / 100, 2)
        record = variant("chr1", 600000 + index * 10, f"DEMO_MANY_{index:03}", "A", "G", index, f"DEMO{index:03}", "RankVar_AD", score, score)
        many_records.append(record)
        many_scenarios.append((index, f"DEMO{index:03}", "RankVar_AD", score, score, ".", [record]))
    many_vcf, many_genes = write_nuclear("many.prio.vcf", "many.prio_gene.vcf", many_records, many_scenarios)
    return {"vcf": vcf, "genes": genes, "mito": mito_path, "empty_mito": empty_mito, "eh": eh, "eh_empty": eh_empty, "nano": nano, "malformed": malformed, "many_vcf": many_vcf, "many_genes": many_genes}


def example_commands(paths):
    cases = [
        ("example-ngs.html", paths["vcf"], paths["genes"], paths["eh"], paths["mito"]),
        ("example-long.html", paths["vcf"], paths["genes"], paths["nano"], paths["empty_mito"]),
        ("example-empty.html", paths["vcf"], paths["genes"], paths["eh_empty"], paths["empty_mito"]),
        ("example-missing.html", paths["vcf"], paths["genes"], None, None),
        ("example-error.html", paths["vcf"], paths["genes"], paths["malformed"], paths["malformed"]),
        ("example-many.html", paths["many_vcf"], paths["many_genes"], paths["eh"], paths["empty_mito"]),
    ]
    for name, vcf, genes, repeat, mito in cases:
        command = [sys.executable, str(ROOT / "render_preview.py"), "--sample", SAMPLE,
                   "--prio-vcf", str(vcf), "--prio-gene-vcf", str(genes),
                   "--output-html", str(ROOT / name), "--title", "PipeVar synthetic report preview",
                   "--mito-min-af", "0.5", "--mito-min-apogee2", "0.5", "--mito-min-mitotip", "12.66"]
        if repeat is not None:
            command += ["--repeat-tsv", str(repeat)]
        if mito is not None:
            command += ["--mito-tsv", str(mito)]
        yield name, command


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixtures-only", action="store_true", help="Write deterministic synthetic inputs without rendering examples")
    args = parser.parse_args()
    paths = build_fixtures()
    if args.fixtures_only:
        print(f"Synthetic fixtures written to {FIXTURES}")
        return
    for name, command in example_commands(paths):
        subprocess.run(command, check=True)
        print(f"Rendered {name}")


if __name__ == "__main__":
    main()
