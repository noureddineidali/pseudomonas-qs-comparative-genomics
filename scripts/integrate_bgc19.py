#!/usr/bin/env python3
"""Inventory completed GECCO predictions and intersect them with antiSMASH regions."""
import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = ROOT / "results/06_bgc/04_integration"


def read_table(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_table(path, records, columns):
    with path.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def bakta_named_genes(strain):
    prefix = strain.replace(" ", "_")
    path = ROOT / "results/04_annotation" / prefix / f"{prefix}.tsv"
    with path.open() as handle:
        lines = (line for line in handle if not line.startswith("#") or line.startswith("#Sequence Id"))
        return {row["Locus Tag"]: row["Gene"] for row in csv.DictReader(lines, delimiter="\t")
                if row["Type"] in {"cds", "sorf"}}


def pathway_annotations(protein_ids, genes):
    pattern = r"(?:phz[A-G]\d*|prn[A-D]|dar[A-C]|hcn[A-C]|phl[A-I]|plt[A-P])"
    return ";".join(f"{genes[protein]}:{protein}" for protein in protein_ids.split(";")
                    if protein in genes and re.fullmatch(pattern, genes[protein])) or "NA"


def contig_lengths(genomes):
    lengths = {}
    for genome in genomes:
        prefix = genome["strain"].replace(" ", "_")
        path = ROOT / "results/04_annotation" / prefix / f"{prefix}.gbff"
        with path.open() as handle:
            for line in handle:
                if line.startswith("LOCUS "):
                    fields = line.split()
                    lengths[genome["strain"], fields[1]] = int(fields[2])
    return lengths


def intervals(start, end, length):
    """Represent a 1-based inclusive interval, splitting a circular origin crossing."""
    if not (1 <= start <= length and 1 <= end <= length):
        raise ValueError(f"Coordinates {start}..{end} outside contig length {length}")
    return [(start, end)] if start <= end else [(1, end), (start, length)]


def intersection(left, right):
    return [(max(a, c), min(b, d)) for a, b in left for c, d in right
            if max(a, c) <= min(b, d)]


def interval_length(parts):
    return sum(end - start + 1 for start, end in parts)


def integrate(output):
    if output.exists():
        raise FileExistsError(f"Use a fresh output directory: {output}")
    genomes = read_table(ROOT / "metadata/genomes.tsv")
    assemblies = {row["strain"]: row["assembly_accession"] for row in genomes}
    if len(genomes) != 19 or len(assemblies) != 19:
        raise ValueError("Expected the curated 19-genome manifest")
    lengths = contig_lengths(genomes)
    antismash = read_table(ROOT / "results/06_bgc/02_inventory/antismash_bgc_inventory.tsv")
    if {row["strain"] for row in antismash} != set(assemblies):
        raise ValueError("antiSMASH inventory does not cover the same 19 genomes")
    gecco = []
    score_columns = []
    for genome in genomes:
        strain = genome["strain"]
        prefix = strain.replace(" ", "_")
        gene_names = bakta_named_genes(strain)
        source = ROOT / "results/06_bgc/03_gecco" / prefix / f"{prefix}.clusters.tsv"
        for prediction in read_table(source):
            start, end = int(prediction["start"]), int(prediction["end"])
            length = lengths[strain, prediction["sequence_id"]]
            if not 1 <= start <= end <= length:
                raise ValueError(f"Unexpected GECCO coordinates: {strain}/{prediction['cluster_id']}")
            scores = [key for key in prediction if key.endswith("_probability")]
            for key in scores:
                if key not in score_columns:
                    score_columns.append(key)
            gecco.append(dict(
                strain=strain, assembly_accession=genome["assembly_accession"],
                contig=prediction["sequence_id"], gecco_cluster_id=prediction["cluster_id"],
                start_1based=start, end_1based=end, length_bp=end - start + 1,
                gecco_type=prediction["type"], average_p=prediction.get("average_p") or "NA",
                max_p=prediction.get("max_p") or "NA",
                **{key: prediction[key] or "NA" for key in scores},
                proteins=prediction["proteins"], domains=prediction["domains"],
                bakta_named_pathway_genes=pathway_annotations(prediction["proteins"], gene_names),
                antismash_length_eligible=str(length >= 1000).lower(), source_tsv=str(source.relative_to(ROOT))))
    gecco_columns = ["strain", "assembly_accession", "contig", "gecco_cluster_id", "start_1based",
                     "end_1based", "length_bp", "gecco_type", "average_p", "max_p", *score_columns,
                     "proteins", "domains", "bakta_named_pathway_genes", "antismash_length_eligible", "source_tsv"]
    for row in gecco:
        for score in score_columns:
            row.setdefault(score, "NA")

    by_contig = defaultdict(list)
    for number, row in enumerate(gecco):
        by_contig[row["strain"], row["contig"]].append(number)
    if len({(g["strain"], g["gecco_cluster_id"]) for g in gecco}) != len(gecco):
        raise ValueError("Duplicate GECCO identifiers within a strain")
    links = []
    antismash_degree, gecco_degree = Counter(), Counter()
    for a_index, region in enumerate(antismash):
        strain, contig = region["strain"], region["contig"]
        if assemblies[strain] != region["assembly_accession"]:
            raise ValueError(f"Assembly mapping differs: {strain}")
        parts = intervals(int(region["start_1based"]), int(region["end_1based"]), lengths[strain, contig])
        if interval_length(parts) != int(region["region_length_bp"]):
            raise ValueError(f"antiSMASH interval length differs: {strain}/{region['region_number']}")
        for g_index in by_contig[strain, contig]:
            prediction = gecco[g_index]
            overlap = intersection(parts, [(prediction["start_1based"], prediction["end_1based"])])
            if overlap:
                links.append((a_index, g_index, overlap))
                antismash_degree[a_index] += 1
                gecco_degree[g_index] += 1
    links.extend((index, None, []) for index in range(len(antismash)) if not antismash_degree[index])
    links.extend((None, index, []) for index in range(len(gecco)) if not gecco_degree[index])

    comparisons = []
    for a_index, g_index, overlap in links:
        a = antismash[a_index] if a_index is not None else {}
        g = gecco[g_index] if g_index is not None else {}
        record = a or g
        status = "overlap" if a and g else "antismash_only" if a else "gecco_only"
        if not a and g["antismash_length_eligible"] == "false":
            status = "gecco_outside_antismash_length_screen"
        overlap_bp = interval_length(overlap)
        a_length = int(a["region_length_bp"]) if a else 0
        g_length = g["length_bp"] if g else 0
        def percent(denominator):
            return round(100 * overlap_bp / denominator, 4) if denominator else "NA"
        comparisons.append(dict(
            strain=record["strain"], assembly_accession=record["assembly_accession"], contig=record["contig"],
            comparison_status=status, antismash_region=a.get("region_number", "NA"),
            antismash_start=a.get("start_1based", "NA"), antismash_end=a.get("end_1based", "NA"),
            antismash_crosses_origin=a.get("crosses_origin", "NA"), antismash_types=a.get("biosynthetic_types", "NA"),
            antismash_protoclusters=a.get("protocluster_count", "NA"),
            gecco_cluster_id=g.get("gecco_cluster_id", "NA"), gecco_start=g.get("start_1based", "NA"),
            gecco_end=g.get("end_1based", "NA"), gecco_type=g.get("gecco_type", "NA"),
            overlap_bp=overlap_bp, antismash_overlap_percent=percent(a_length),
            gecco_overlap_percent=percent(g_length), intersection_over_union_percent=percent(a_length + g_length - overlap_bp),
            overlap_segments=";".join(f"{start}-{end}" for start, end in overlap) or "NA",
            antismash_partner_count=antismash_degree[a_index] if a else "NA",
            gecco_partner_count=gecco_degree[g_index] if g else "NA",
            best_mibig_accession=a.get("best_mibig_accession", "NA"),
            best_mibig_description=a.get("best_mibig_description", "NA")))

    output.mkdir(parents=True)
    write_table(output / "gecco_bgc_inventory.tsv", gecco, gecco_columns)
    write_table(output / "bgc_overlap.tsv", comparisons, list(comparisons[0]))
    print("strain\tantiSMASH\tGECCO\tAS_overlapping\tGECCO_overlapping\tAS_only\tGECCO_only")
    for genome in genomes:
        strain = genome["strain"]
        a_ids = [i for i, row in enumerate(antismash) if row["strain"] == strain]
        g_ids = [i for i, row in enumerate(gecco) if row["strain"] == strain]
        a_shared = sum(antismash_degree[i] > 0 for i in a_ids)
        g_shared = sum(gecco_degree[i] > 0 for i in g_ids)
        print(strain, len(a_ids), len(g_ids), a_shared, g_shared, len(a_ids)-a_shared,
              len(g_ids)-g_shared, sep="\t")
    print(f"Totals: {len(antismash)} antiSMASH regions, {len(gecco)} GECCO predictions, "
          f"{sum(antismash_degree.values())} overlapping pairs; {len(comparisons)} comparison rows.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUTPUT)
    integrate(parser.parse_args().outdir)
