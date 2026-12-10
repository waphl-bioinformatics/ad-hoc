#!/usr/bin/env python3
"""
Subset a VCF to a set of samples, keep only the unfiltered sites (FILTER is
PASS or ".") where those samples have different genotype calls, and write the
result as a CSV.

Each output row is one site, with the site-level info (CHROM, POS, REF, ALT,
QUAL, FILTER, INFO) followed by, for each sample:
    <sample>_GT    raw genotype (e.g. 0/1, 1)
    <sample>_call  genotype as bases (e.g. G/A, A)
    <sample>_AD, <sample>_DP, <sample>_GQ, <sample>_PL   evidence fields
                   (choose which with --fields)

It also summarizes the quality measures across the kept sites (mean, median,
min, max). Per-sample measures come from the FORMAT column, so each sample
gets its own row:
    DP   read depth
    GQ   genotype quality
    MQ, BQ   mapping and base quality, if the caller writes them per sample
Site-level measures are the same for every sample at a site, so they are
reported once, under the sample name "ALL":
    QUAL site (variant call) quality
    MQ   RMS mapping quality from INFO (e.g. GATK HaplotypeCaller)
How the kept sites are spread across the genome is also reported under "ALL":
    SNPS_PER_CONTIG      kept sites per contig, counting only contigs
                         that have at least one
    SNPS_PER_CONTIG_ALL  the same, over every contig in the VCF header
                         (##contig lines), including those with none
    SNP_DISTANCE_BP      distance in bp between neighbouring kept sites on
                         the same contig (contigs with only one site add
                         nothing)
The n column counts the values behind each row: sites for quality
measures, contigs for SNPS_PER_CONTIG*, and gaps for SNP_DISTANCE_BP.
A measure the VCF doesn't contain is skipped and listed on stderr. Use
--summary to write the table as a CSV; otherwise it is printed to stderr.

Usage:
    python script.py input.vcf[.gz] -s S1,S2 -o out.csv --summary summary.csv
    python script.py input.vcf.gz -S samples.txt > out.csv

Notes:
  * Works with haploid (1) and diploid (0/1, 0|1) calls.
  * Genotypes are compared ignoring phase and allele order (0|1 == 1/0 == 0/1).
  * Missing calls (. or ./.) are ignored by default; use --count-missing to
    treat a missing call as its own distinct genotype.
  * Missing or non-numeric values (".") are left out of the summary, so the
    n column can differ between samples and measures.
"""

import argparse
import csv
import gzip
import statistics
import sys

SUMMARY_HEADER = ["sample", "level", "metric", "description",
                  "n", "mean", "median", "min", "max"]

METRIC_DESCRIPTIONS = {
    ("FORMAT", "DP"): "read depth",
    ("FORMAT", "GQ"): "genotype quality",
    ("FORMAT", "MQ"): "mapping quality",
    ("FORMAT", "BQ"): "base quality",
    ("SITE", "QUAL"): "site (variant call) quality",
    ("INFO", "MQ"): "RMS mapping quality",
}


def to_float(value):
    """Return value as a float, or None if missing or not a single number."""
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def parse_info(info):
    """Turn an INFO string like 'DP=30;MQ=60.00;DB' into a dict."""
    out = {}
    if info in ("", "."):
        return out
    for item in info.split(";"):
        key, _, val = item.partition("=")
        out[key] = val
    return out


def describe(values):
    """Return n, mean, median, min, max for a list of numbers."""
    values = [float(v) for v in values]
    return [len(values),
            round(statistics.mean(values), 2),
            round(statistics.median(values), 2),
            round(min(values), 2),
            round(max(values), 2)]


def build_summary(samples, sample_vals, format_fields, site_vals, info_fields):
    """Make summary rows and a list of measures that had no values."""
    rows, absent = [], []
    for f in format_fields:
        found = False
        for s in samples:
            vals = sample_vals[s][f]
            if vals:
                found = True
                rows.append([s, "sample", f, METRIC_DESCRIPTIONS.get(("FORMAT", f), ""),
                             *describe(vals)])
        if not found:
            absent.append(f"FORMAT/{f}")
    for f in ["QUAL"] + info_fields:
        level = "SITE" if f == "QUAL" else "INFO"
        vals = site_vals[f]
        if vals:
            rows.append(["ALL", "site", f if f == "QUAL" else f"INFO/{f}",
                         METRIC_DESCRIPTIONS.get((level, f), ""), *describe(vals)])
        else:
            absent.append(f if f == "QUAL" else f"INFO/{f}")
    return rows, absent


def contig_summary(positions, header_contigs):
    """Make summary rows for how kept sites are spread across contigs.

    positions: {contig: [pos, ...]} for the kept sites
    header_contigs: contig IDs from the ##contig header lines (may be empty)
    """
    rows = []
    counts = [len(p) for p in positions.values()]
    if counts:
        rows.append(["ALL", "genome", "SNPS_PER_CONTIG",
                     "kept sites per contig (contigs with >=1)", *describe(counts)])
    if header_contigs:
        all_counts = [len(positions.get(c, [])) for c in header_contigs]
        # Count any contig that has sites but is missing from the header
        all_counts += [len(p) for c, p in positions.items() if c not in header_contigs]
        rows.append(["ALL", "genome", "SNPS_PER_CONTIG_ALL",
                     "kept sites per contig (all contigs in header)",
                     *describe(all_counts)])
    gaps = []
    for pos in positions.values():
        pos = sorted(pos)
        gaps += [b - a for a, b in zip(pos, pos[1:])]
    if gaps:
        rows.append(["ALL", "genome", "SNP_DISTANCE_BP",
                     "bp between neighbouring kept sites on a contig",
                     *describe(gaps)])
    return rows


def print_summary_table(rows, fh):
    """Print the summary as aligned columns for reading on screen."""
    table = [SUMMARY_HEADER] + [[str(x) for x in r] for r in rows]
    widths = [max(len(r[i]) for r in table) for i in range(len(SUMMARY_HEADER))]
    for r in table:
        print("  ".join(c.ljust(w) for c, w in zip(r, widths)).rstrip(), file=fh)


def open_vcf(path):
    if path == "-":
        return sys.stdin
    if path.endswith(".gz") or path.endswith(".bgz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def normalize_gt(gt):
    """Return a canonical genotype string, or None if missing."""
    alleles = gt.replace("|", "/").split("/")
    if any(a == "." for a in alleles):
        return None
    return "/".join(sorted(alleles, key=int))


def gt_to_bases(gt, ref, alts):
    """Translate a GT like 0/1 into bases like G/A."""
    sep = "|" if "|" in gt else "/"
    alleles = [ref] + alts
    out = []
    for a in gt.replace("|", "/").split("/"):
        if a == ".":
            out.append(".")
        else:
            i = int(a)
            out.append(alleles[i] if i < len(alleles) else a)
    return sep.join(out)


def read_sample_list(args):
    samples = []
    if args.samples:
        samples += [s.strip() for s in args.samples.split(",") if s.strip()]
    if args.sample_file:
        with open(args.sample_file) as fh:
            samples += [line.strip() for line in fh if line.strip()]
    if not samples:
        sys.exit("Error: provide samples with -s and/or -S")
    return samples


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("vcf", help="Input VCF (.vcf or .vcf.gz, '-' for stdin)")
    p.add_argument("-s", "--samples", help="Comma-separated sample names")
    p.add_argument("-S", "--sample-file", help="File with one sample name per line")
    p.add_argument("-o", "--output", default="-", help="Output CSV (default: stdout)")
    p.add_argument("--fields", default="AD,DP,GQ,PL",
                   help="FORMAT evidence fields to report per sample "
                        "(default: AD,DP,GQ,PL)")
    p.add_argument("--count-missing", action="store_true",
                   help="Treat missing calls as a distinct genotype")
    p.add_argument("--summary",
                   help="Write the summary to this CSV "
                        "(default: print it to stderr)")
    p.add_argument("--summary-format-fields", default="DP,GQ,MQ,BQ",
                   help="Per-sample FORMAT fields to summarize "
                        "(default: DP,GQ,MQ,BQ)")
    p.add_argument("--summary-info-fields", default="MQ",
                   help="Site-level INFO fields to summarize, in addition "
                        "to QUAL (default: MQ)")
    args = p.parse_args()

    wanted = read_sample_list(args)
    if len(set(wanted)) != len(wanted):
        sys.exit("Error: a sample is listed more than once")
    ev_fields = [f.strip() for f in args.fields.split(",") if f.strip() and f.strip() != "GT"]
    sum_fmt = [f.strip() for f in args.summary_format_fields.split(",") if f.strip()]
    sum_info = [f.strip() for f in args.summary_info_fields.split(",") if f.strip()]

    # Values collected from the kept sites, for the summary
    sample_vals = {s: {f: [] for f in sum_fmt} for s in wanted}
    site_vals = {f: [] for f in ["QUAL"] + sum_info}
    positions = {}          # contig -> positions of kept sites
    header_contigs = []     # contig IDs from ##contig lines

    out_fh = sys.stdout if args.output == "-" else open(args.output, "w", newline="")
    writer = csv.writer(out_fh)

    idx = None
    n_sites = n_kept = n_filtered = 0

    with open_vcf(args.vcf) as fh:
        for line in fh:
            if line.startswith("##"):
                if line.startswith("##contig=<"):
                    for item in line.strip()[len("##contig=<"):-1].split(","):
                        key, _, val = item.partition("=")
                        if key == "ID":
                            header_contigs.append(val)
                continue

            fields = line.rstrip("\n").split("\t")

            if line.startswith("#CHROM"):
                header_samples = fields[9:]
                missing = [s for s in wanted if s not in header_samples]
                if missing:
                    sys.exit(f"Error: samples not found in VCF: {', '.join(missing)}")
                idx = [9 + header_samples.index(s) for s in wanted]

                header = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
                for s in wanted:
                    header += [f"{s}_GT", f"{s}_call"] + [f"{s}_{f}" for f in ev_fields]
                writer.writerow(header)
                continue

            if idx is None:
                sys.exit("Error: no #CHROM header line found before data")

            n_sites += 1
            chrom, pos, vid, ref, alt, qual, filt, info, fmt = fields[:9]
            if filt not in ("PASS", "."):
                n_filtered += 1
                continue
            fmt_keys = fmt.split(":")
            if "GT" not in fmt_keys:
                continue

            # Parse each selected sample into a {key: value} dict
            parsed = []
            for i in idx:
                vals = fields[i].split(":")
                parsed.append({k: (vals[j] if j < len(vals) else ".")
                               for j, k in enumerate(fmt_keys)})

            calls = set()
            for d in parsed:
                norm = normalize_gt(d["GT"])
                if norm is None:
                    if args.count_missing:
                        calls.add("missing")
                    continue
                calls.add(norm)

            if len(calls) <= 1:
                continue

            n_kept += 1
            alts = alt.split(",")
            row = [chrom, pos, vid, ref, alt, qual, filt, info]
            for d in parsed:
                row += [d["GT"], gt_to_bases(d["GT"], ref, alts)]
                row += [d.get(f, ".") for f in ev_fields]
            writer.writerow(row)
            positions.setdefault(chrom, []).append(int(pos))

            # Collect quality values for the summary
            for s, d in zip(wanted, parsed):
                for f in sum_fmt:
                    v = to_float(d.get(f))
                    if v is not None:
                        sample_vals[s][f].append(v)
            v = to_float(qual)
            if v is not None:
                site_vals["QUAL"].append(v)
            info_d = parse_info(info)
            for f in sum_info:
                v = to_float(info_d.get(f))
                if v is not None:
                    site_vals[f].append(v)

    if out_fh is not sys.stdout:
        out_fh.close()
    print(f"Processed {n_sites} sites; skipped {n_filtered} that failed FILTER; "
          f"kept {n_kept} with differing calls among {len(wanted)} samples.",
          file=sys.stderr)

    rows, absent = build_summary(wanted, sample_vals, sum_fmt, site_vals, sum_info)
    rows += contig_summary(positions, header_contigs)
    if absent and n_kept:
        print(f"Not in the VCF at the kept sites, so not summarized: "
              f"{', '.join(absent)}", file=sys.stderr)
    if args.summary:
        with open(args.summary, "w", newline="") as sfh:
            sw = csv.writer(sfh)
            sw.writerow(SUMMARY_HEADER)
            sw.writerows(rows)
        print(f"Wrote summary to {args.summary}", file=sys.stderr)
    elif rows:
        print("\nSummary across kept sites:", file=sys.stderr)
        print_summary_table(rows, sys.stderr)


if __name__ == "__main__":
    main()