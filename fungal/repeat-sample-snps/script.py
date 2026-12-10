#!/usr/bin/env python3
"""
Subset a VCF to a set of samples, keep only the sites where those samples
have different genotype calls, and write the result as a CSV.

Each output row is one site, with the site-level info (CHROM, POS, REF, ALT,
QUAL, FILTER, INFO) followed by, for each sample:
    <sample>_GT    raw genotype (e.g. 0/1, 1)
    <sample>_call  genotype as bases (e.g. G/A, A)
    <sample>_AD, <sample>_DP, <sample>_GQ, <sample>_PL   evidence fields
                   (choose which with --fields)

Usage:
    python vcf_discordant_sites.py input.vcf[.gz] -s S1,S2 -o out.csv
    python vcf_discordant_sites.py input.vcf.gz -S samples.txt > out.csv

Notes:
  * Works with haploid (1) and diploid (0/1, 0|1) calls.
  * Genotypes are compared ignoring phase and allele order (0|1 == 1/0 == 0/1).
  * Missing calls (. or ./.) are ignored by default; use --count-missing to
    treat a missing call as its own distinct genotype.
"""

import argparse
import csv
import gzip
import sys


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
    args = p.parse_args()

    wanted = read_sample_list(args)
    ev_fields = [f.strip() for f in args.fields.split(",") if f.strip() and f.strip() != "GT"]

    out_fh = sys.stdout if args.output == "-" else open(args.output, "w", newline="")
    writer = csv.writer(out_fh)

    idx = None
    n_sites = n_kept = 0

    with open_vcf(args.vcf) as fh:
        for line in fh:
            if line.startswith("##"):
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

    if out_fh is not sys.stdout:
        out_fh.close()
    print(f"Processed {n_sites} sites; kept {n_kept} with differing calls "
          f"among {len(wanted)} samples.", file=sys.stderr)


if __name__ == "__main__":
    main()