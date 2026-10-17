#!/usr/bin/env python3
"""Prototype: build a standalone, interactive HTML viewer for Arriba fusions.

This is the "computation layer" of a draw_fusions.R replacement. It reads the
same inputs as draw_fusions.R, does the data-dependent work (transcript
candidates, retained protein domains in cDNA coordinates, coverage binning) and
embeds the result as JSON into viewer_template.html. All layout and drawing
happens in the browser, so it can respond to zooming and toggles.

Prototype limitations (see README.md):
  - Arriba fusions.tsv only (no STAR-Fusion input yet)
  - transcript selection is a simplified version of findExons()
  - --simulateCoverage generates fake coverage when no BAM is available
"""

import argparse
import gzip
import json
import random
import re
import sys
import urllib.parse
from collections import defaultdict
from datetime import date
from pathlib import Path

EXON_BIN = 10       # bp per coverage bin inside exons
INTRON_BIN = 400    # bp per coverage bin inside introns/intergenic regions


def remove_chr(contig):
    contig = re.sub(r"^chrM", "MT", contig)
    return re.sub(r"^chr", "", contig)


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def strip_version(gene_id):
    return gene_id.split(".")[0]


# ---------------------------------------------------------------- inputs

def read_fusions(path):
    with open_text(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        if header[0] != "#gene1":
            sys.exit("Unrecognized fusion file format (prototype supports Arriba fusions.tsv only)")
        header[0] = "gene1"
        fusions = []
        for line in f:
            if not line.strip():
                continue
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            fusions.append(row)
    return fusions


GTF_ATTR = re.compile(r'(\S+) "?([^";]*)"?;')


def read_gtf(path, wanted_gene_ids):
    """Return {gene_id: {transcript_id: transcript}} for exon/CDS rows of wanted genes."""
    wanted_plain = {strip_version(g) for g in wanted_gene_ids}
    genes = defaultdict(dict)
    with open_text(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] not in ("exon", "CDS"):
                continue
            attrs, tags = {}, []
            for key, value in GTF_ATTR.findall(cols[8]):
                if key == "tag":
                    tags.append(value)
                else:
                    attrs[key] = value
            gene_id = attrs.get("gene_id", "")
            if gene_id not in wanted_gene_ids and strip_version(gene_id) not in wanted_plain:
                continue
            tx_id = attrs.get("transcript_id", "")
            tx = genes[gene_id].setdefault(tx_id, {
                "id": tx_id,
                "name": attrs.get("transcript_name", tx_id),
                "type": attrs.get("transcript_type", attrs.get("transcript_biotype", "")),
                "geneName": attrs.get("gene_name", gene_id),
                "contig": remove_chr(cols[0]),
                "strand": cols[6],
                "tags": sorted(set(tags)),
                "exons": [],
                "cds": [],
            })
            start, end = int(cols[3]), int(cols[4])
            if cols[2] == "exon":
                tx["exons"].append([start, end, attrs.get("exon_number", "")])
            else:
                tx["cds"].append([start, end])
    for transcripts in genes.values():
        for tx in transcripts.values():
            tx["exons"].sort()
            tx["cds"].sort()
    return genes


def read_protein_domains(path, wanted_gene_ids):
    wanted = {strip_version(g) for g in wanted_gene_ids}
    domains = defaultdict(list)
    with open_text(path) as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            attrs = dict(kv.split("=", 1) for kv in cols[8].split(";") if "=" in kv)
            gene_id = strip_version(attrs.get("gene_id", ""))
            if gene_id not in wanted:
                continue
            domains[gene_id].append({
                "start": int(cols[3]), "end": int(cols[4]), "strand": cols[6],
                "id": attrs.get("protein_domain_id", ""),
                "name": urllib.parse.unquote(attrs.get("Name", "")),
                "color": attrs.get("color", "#cccccc"),
            })
    return domains


def natural_key(contig):
    return (0, int(contig), "") if contig.isdigit() else (1, 0, contig)


def read_cytobands(path):
    bands = defaultdict(list)
    with open_text(path) as f:
        f.readline()
        for line in f:
            contig, start, end, name, giemsa = line.rstrip("\n").split("\t")[:5]
            bands[remove_chr(contig)].append([int(start), int(end), name, giemsa])
    contigs = sorted(bands, key=natural_key)
    for contig in contigs:
        bands[contig].sort()
    return {
        "contigs": [{"name": c, "length": max(b[1] for b in bands[c])} for c in contigs],
        "bands": {c: bands[c] for c in contigs},
    }


# ---------------------------------------------------------------- intervals

def merge_intervals(intervals, touching=1):
    """Merge [start, end] intervals that overlap or are within `touching` bp."""
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1] + touching:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return merged


def clip_at_breakpoint(intervals, breakpoint, direction):
    """Keep the part of each interval that is retained in the fusion."""
    clipped = []
    for start, end in intervals:
        if direction == "upstream" and end >= breakpoint:
            clipped.append([max(start, breakpoint), end])
        elif direction == "downstream" and start <= breakpoint:
            clipped.append([start, min(end, breakpoint)])
    return clipped


def project_to_cdna(intervals, segments, strand):
    """Project genomic intervals onto concatenated segments in 5'->3' order.

    Returns half-open [a, b) cDNA intervals, merged where they touch.
    """
    ordered = sorted(segments, reverse=(strand == "-"))
    pieces, offset = [], 0
    for seg_start, seg_end in ordered:
        for start, end in intervals:
            a, b = max(start, seg_start), min(end, seg_end)
            if a > b:
                continue
            if strand == "-":
                pieces.append([offset + seg_end - b, offset + seg_end - a + 1])
            else:
                pieces.append([offset + a - seg_start, offset + b - seg_start + 1])
        offset += seg_end - seg_start + 1
    return [[a, b] for a, b in merge_intervals(pieces, touching=0)]


def total_length(intervals):
    return sum(end - start + 1 for start, end in intervals)


# ---------------------------------------------------------------- per-transcript analysis

def splice_match(tx, breakpoint, direction):
    key = 1 if direction == "downstream" else 0
    return any(abs(exon[key] - breakpoint) <= 2 for exon in tx["exons"])


def retained_protein(tx, side, gene_domains, merge_overlapping_by):
    """Retained coding part and protein domains of one transcript (mirrors drawProteinDomains)."""
    if not tx["cds"]:
        return {"status": "noncoding"}
    retained_cds = clip_at_breakpoint(tx["cds"], side["bp"], side["direction"])
    retained_len = total_length(retained_cds)
    full_len = total_length(tx["cds"])
    result = {"status": "ok", "length": retained_len, "fullLength": full_len, "domains": [], "boundaries": []}
    if retained_len == 0:
        result["status"] = "none-retained"
        return result
    if side["strandFusion"] == ".":
        result["status"] = "no-strand"
    elif side["strandGene"] != side["strandFusion"]:
        result["status"] = "antisense"

    # exon boundaries inside the retained coding sequence, in cDNA units
    offset = 0
    for start, end in sorted(retained_cds, reverse=(tx["strand"] == "-"))[:-1]:
        offset += end - start + 1
        result["boundaries"].append(offset)

    by_id = defaultdict(list)
    for d in gene_domains:
        if d["strand"] == tx["strand"]:
            by_id[d["id"]].append(d)
    domains = []
    for domain_id, segments in by_id.items():
        genomic = [[d["start"], d["end"]] for d in segments]
        in_full = project_to_cdna(genomic, tx["cds"], tx["strand"])
        full_bases = sum(b - a for a, b in in_full)
        if full_bases == 0:
            continue
        in_retained = project_to_cdna(genomic, retained_cds, tx["strand"])
        retained_bases = sum(b - a for a, b in in_retained)
        if retained_bases == 0:
            continue
        for a, b in in_retained:
            domains.append({
                "id": domain_id, "name": segments[0]["name"], "color": segments[0]["color"],
                "a": a, "b": b,
                "pct": 100 * retained_bases // full_bases,  # floored, like Arriba's retained_protein_domains column
                "aa": [in_full[0][0] // 3 + 1, -(-in_full[-1][1] // 3)],
            })

    # mergeSimilarDomains: drop near-duplicates of bigger domains
    kept = []
    for d in sorted(domains, key=lambda d: d["b"] - d["a"], reverse=True):
        length = d["b"] - d["a"]
        if not any((abs(k["a"] - d["a"]) + abs(k["b"] - d["b"])) / length <= 1 - merge_overlapping_by for k in kept):
            kept.append(d)
    result["domains"] = sorted(kept, key=lambda d: d["a"])
    return result


def default_transcript(transcripts, side, provided_id):
    """Simplified findExons(): provided -> splice-site match -> APPRIS/CCDS -> longest CDS."""
    if provided_id in transcripts:
        return provided_id
    candidates = [t for t in transcripts.values() if t["spliceMatch"]] or list(transcripts.values())

    def rank(t):
        tags = t["tags"]
        appris = max([12 - i for i, tag in enumerate(
            ["appris_principal_1", "appris_principal_2", "appris_principal_3", "appris_principal_4",
             "appris_principal_5", "appris_principal", "appris_candidate_longest", "appris_candidate",
             "appris_alternative_1", "appris_alternative_2", "appris_alternative"]) if tag in tags] + [0])
        return (appris, "CCDS" in tags, total_length(t["cds"]), total_length([e[:2] for e in t["exons"]]))
    return max(candidates, key=rank)["id"]


# ---------------------------------------------------------------- coverage

def bin_region(region_start, region_end, exon_intervals):
    """Split a region into exon and intron bins: [(start, end, kind)]."""
    bins, pos = [], region_start
    for start, end in exon_intervals + [[region_end + 1, region_end + 1]]:
        start, end = max(start, region_start), min(end, region_end)
        for kind, a, b, size in (("intron", pos, start - 1, INTRON_BIN), ("exon", start, end, EXON_BIN)):
            for bin_start in range(a, b + 1, size):
                bins.append((bin_start, min(bin_start + size - 1, b), kind))
        pos = max(pos, end + 1)
    return bins


def simulate_coverage(gene_name, region, exon_intervals, level):
    rng = random.Random(gene_name)
    segments = []
    exon_level = {}
    for start, end in exon_intervals:
        exon_level[(start, end)] = level * rng.lognormvariate(0, 0.45)
    walk = 1.0
    for bin_start, bin_end, kind in bin_region(region[0], region[1], exon_intervals):
        if kind == "exon":
            base = next(v for (s, e), v in exon_level.items() if s <= bin_start <= e)
            walk = min(1.4, max(0.6, walk + rng.gauss(0, 0.04)))
            value = base * walk
        else:
            value = level * 0.015 * rng.random()
        segments.append([bin_start, bin_end, round(value), kind[0]])
    return segments


def bam_coverage(bam_path, contig, region, exon_intervals):
    """Coverage like GenomicAlignments::coverage(): all mapped reads, M/=/X/D operations."""
    import pysam
    counts = [0] * (region[1] - region[0] + 2)
    with pysam.AlignmentFile(bam_path) as bam:
        names = set(bam.references)
        chrom = contig if contig in names else ("chr" + contig if "chr" + contig in names else None)
        if chrom is None:
            return None
        for read in bam.fetch(chrom, region[0] - 1, region[1]):
            if read.is_unmapped:
                continue
            pos = read.reference_start + 1
            for op, length in read.cigartuples:
                if op in (0, 2, 7, 8):  # M, D, =, X
                    for p in range(max(pos, region[0]), min(pos + length, region[1] + 1)):
                        counts[p - region[0]] += 1
                if op in (0, 2, 3, 7, 8):
                    pos += length
    segments = []
    for bin_start, bin_end, kind in bin_region(region[0], region[1], exon_intervals):
        values = counts[bin_start - region[0]:bin_end - region[0] + 1]
        segments.append([bin_start, bin_end, round(sum(values) / len(values)), kind[0]])
    return segments


# ---------------------------------------------------------------- assembly

def build_side(fusion, n, genes, domains, args):
    contig_display, bp = fusion[f"breakpoint{n}"].rsplit(":", 1)
    strand_gene, strand_fusion = (fusion[f"strand{n}(gene/fusion)"].split("/") + ["."])[:2]
    side = {
        "gene": fusion[f"gene{n}"], "geneId": fusion[f"gene_id{n}"],
        "contig": remove_chr(contig_display), "displayContig": contig_display, "bp": int(bp),
        "direction": fusion[f"direction{n}"], "site": fusion[f"site{n}"],
        "strandGene": strand_gene, "strandFusion": strand_fusion,
        "splitReads": int(fusion[f"split_reads{n}"]), "coverage": int(fusion[f"coverage{n}"]),
    }
    transcripts = genes.get(side["geneId"]) or next(
        (t for g, t in genes.items() if strip_version(g) == strip_version(side["geneId"])), {})
    transcripts = {tid: t for tid, t in transcripts.items() if t["contig"] == side["contig"]}
    if not transcripts:  # intergenic or unannotated: show a 2 kb window like draw_fusions.R
        dummy_id = f"{side['contig']}:{side['bp']}"
        transcripts = {dummy_id: {"id": dummy_id, "name": "intergenic", "type": "intergenic", "geneName": side["gene"],
                                  "contig": side["contig"], "strand": ".", "tags": [],
                                  "exons": [[max(1, side["bp"] - 1000), side["bp"] + 1000, ""]], "cds": [],
                                  "intergenic": True}}
    gene_domains = domains.get(strip_version(side["geneId"]), [])
    for tx in transcripts.values():
        tx["spliceMatch"] = splice_match(tx, side["bp"], side["direction"])
        tx["provided"] = tx["id"] == fusion.get(f"transcript_id{n}")
        tx["protein"] = retained_protein(tx, side, gene_domains, args.mergeDomainsOverlappingBy)
    side["selected"] = default_transcript(transcripts, side, fusion.get(f"transcript_id{n}"))
    side["transcripts"] = sorted(transcripts.values(), key=lambda t: (not t["provided"], not t["spliceMatch"], t["name"]))

    exon_union = merge_intervals([e[:2] for t in transcripts.values() for e in t["exons"]])
    region = [min(exon_union[0][0], side["bp"] - 1000), max(exon_union[-1][1], side["bp"] + 1000)]
    side["coverageTrack"] = None
    if args.alignments:
        segments = bam_coverage(args.alignments, side["contig"], region, exon_union)
        side["coverageTrack"] = segments and {"source": "bam", "segments": segments}
    elif args.simulateCoverage:
        level = 140 if n == 1 else 95
        side["coverageTrack"] = {"source": "simulated",
                                 "segments": simulate_coverage(side["gene"], region, exon_union, level)}
    return side


def build_fusion(fusion, index, genes, domains, args):
    return {
        "index": index,
        "name": f"{fusion['gene1']}::{fusion['gene2']}",
        "type": fusion["type"], "confidence": fusion["confidence"],
        "readingFrame": fusion["reading_frame"], "tags": fusion.get("tags", "."),
        "filters": fusion.get("filters", "."), "discordantMates": int(fusion["discordant_mates"]),
        "retainedDomainsColumn": fusion.get("retained_protein_domains", "."),
        "fusionTranscript": fusion.get("fusion_transcript", "."),
        "peptide": fusion.get("peptide_sequence", "."),
        "readIds": fusion.get("read_identifiers", "."),
        "sides": [build_side(fusion, n, genes, domains, args) for n in (1, 2)],
    }


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--fusions", required=True)
    p.add_argument("--annotation", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--alignments", help="coordinate-sorted, indexed BAM (requires pysam)")
    p.add_argument("--cytobands")
    p.add_argument("--proteinDomains")
    p.add_argument("--sampleName", default="")
    p.add_argument("--mergeDomainsOverlappingBy", type=float, default=0.9)
    p.add_argument("--simulateCoverage", action="store_true",
                   help="draw simulated coverage when no BAM is available (demo only)")
    p.add_argument("--template", default=str(Path(__file__).with_name("viewer_template.html")))
    args = p.parse_args()

    fusions = read_fusions(args.fusions)
    gene_ids = {f[f"gene_id{n}"] for f in fusions for n in (1, 2)}
    print("Loading annotation", file=sys.stderr)
    genes = read_gtf(args.annotation, gene_ids)
    domains = {}
    if args.proteinDomains:
        print("Loading protein domains", file=sys.stderr)
        domains = read_protein_domains(args.proteinDomains, gene_ids)

    data = {
        "meta": {
            "sampleName": args.sampleName or Path(args.fusions).name,
            "fusionsFile": Path(args.fusions).name,
            "annotation": Path(args.annotation).name,
            "proteinDomains": Path(args.proteinDomains).name if args.proteinDomains else None,
            "alignments": Path(args.alignments).name if args.alignments else None,
            "generated": date.today().isoformat(),
        },
        "genome": read_cytobands(args.cytobands) if args.cytobands else None,
        "fusions": [build_fusion(f, i, genes, domains, args) for i, f in enumerate(fusions)],
    }
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    template = Path(args.template).read_text()
    if "/*__ARRIBA_DATA__*/null" not in template:
        sys.exit("Template is missing the /*__ARRIBA_DATA__*/null placeholder")
    Path(args.output).write_text(template.replace("/*__ARRIBA_DATA__*/null", payload))
    print(f"Wrote {args.output} ({len(data['fusions'])} fusion(s))", file=sys.stderr)


if __name__ == "__main__":
    main()
