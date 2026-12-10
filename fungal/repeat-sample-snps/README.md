# Repeat sample SNP differences

## Background

Several *Candidozyma auris* (formerly *Candida auris*) isolates were collected
from the same patient over a period of several years. The lab was asked whether
the number of SNP differences between these isolates was reasonable.

To answer this, we needed to look past the SNP count alone. For each SNP that
separates the isolates, we checked how well it is supported and where it falls
in the genome. A SNP difference is easier to trust when it has good depth,
genotype quality and mapping quality, and when the differences are spread out
rather than packed into a small region. Tight clusters can point to mapping
artifacts, repetitive regions or recombination rather than true mutation.

This README is kept broad on purpose. It does not include patient details,
sample IDs, collection dates or results.

## Approach

1. Run all of the repeat isolates through
   [MycoSNP](https://github.com/CDCgov/mycosnp-nf) **together, in the same run**.
   MycoSNP genotypes all samples in a run jointly, so their calls end up in one
   VCF and are made at the same sites. If the isolates are run separately,
   their VCFs can't be compared site by site this way.
2. Run `script.py` on the combined VCF from that run, giving it only the repeat
   isolates. It keeps the sites where those isolates have different genotype
   calls and writes them to a CSV with the evidence for each call.
3. Review the CSV and the summary: the quality of each SNP difference and how
   the differences are spread across contigs.

## Input

The input is the combined, filtered SNP VCF that MycoSNP writes to:

```
<outdir>/combined/finalfiltered/finalfiltered.vcf.gz
```

`<outdir>` is the folder given to MycoSNP with `--outdir`. The same folder also
holds the index (`.tbi`). By the time this file is written, MycoSNP has:

- jointly genotyped all samples in the run (GATK GenotypeGVCFs)
- flagged sites that fail its site filter, `FILTER` = `filter`. The
  default filter is `QD < 2.0 || FS > 60.0 || MQ < 40.0 || DP < 10`
- kept only SNPs (GATK SelectVariants)
- set calls that fail its genotype filter to missing (`.`). By default
  this applies only to calls of the alternate allele, which need GQ ≥ 50,
  DP ≥ 10, and ≥ 80% of reads supporting the called allele. Reference calls
  are kept as they are (`--keep_all_ref`), even if poorly supported

These defaults come from the `mycosnp-nf` source. Check the parameters of your
own run if they were changed.

The sample names to pass to the script are the IDs from the MycoSNP samplesheet.
To list the names in the VCF:

```bash
zcat finalfiltered.vcf.gz | grep -m1 '^#CHROM' | cut -f10- | tr '\t' '\n'
```

## Running the script

Requires Python 3 and nothing beyond the standard library.

```bash
python script.py \
    results/combined/finalfiltered/finalfiltered.vcf.gz \
    -s ISOLATE_1,ISOLATE_2,ISOLATE_3 \
    -o repeat_sample_snps.csv \
    --summary repeat_sample_snps_summary.csv
```

For many isolates, list one sample name per line in a file and use
`-S samples.txt` instead of `-s`. Run `python script.py -h` for all options.

## Output

**`repeat_sample_snps.csv`**: one row per site where the chosen isolates'
calls differ. It has `CHROM`, `POS`, `REF`, `ALT`, `QUAL`, `FILTER` and `INFO`,
then for each isolate:

- the genotype (`GT`)
- the call as a base (`call`)
- the evidence fields `AD`, `DP`, `GQ` and `PL`, which can be changed
  with `--fields`

**`repeat_sample_snps_summary.csv`**: summary statistics (n, mean, median, min,
max) across those sites:

| Metric | Level | What it shows |
| --- | --- | --- |
| `DP` | per isolate | read depth |
| `GQ` | per isolate | genotype quality |
| `QUAL` | site | variant call quality |
| `INFO/MQ` | site | RMS mapping quality (MycoSNP/GATK only writes this per site, not per isolate) |
| `SNPS_PER_CONTIG` | genome | sites per contig, for contigs with at least one |
| `SNPS_PER_CONTIG_ALL` | genome | sites per contig, for every contig in the reference, including those with none |
| `SNP_DISTANCE_BP` | genome | distance in bp between neighbouring sites on the same contig |

If `--summary` isn't given, the summary is printed to the screen instead.

## Things to keep in mind

- **Sites that fail the `FILTER` column are kept.** The `FILTER` column shows
  which sites failed. MycoSNP leaves these sites out of its SNP alignment and
  distance matrix (`combined/vcf-to-fasta`, `snp-dists`). Because of that, the
  script's site count can be higher than MycoSNP's SNP distance for the same
  isolates. To compare the two, count only rows where `FILTER` is `PASS`.
- **Check the reference side of each difference.** MycoSNP filters alternate
  calls but not reference calls. A difference can therefore pair a
  well-supported alternate call with a reference call that has low depth or
  low GQ. The per-isolate `DP`, `GQ` and `AD` columns show this.
- **Missing calls don't count as differences.** If one isolate's call was
  masked by MycoSNP's genotype filter, a site is kept only if the remaining
  isolates differ. Use `--count-missing` to treat a missing call as a
  difference. This shows where low-quality data might be hiding or creating
  differences.
- **Compare isolates from the same run only.** Re-running MycoSNP with a
  different set of samples can change which sites are called and how they're
  filtered.
- **A low `SNP_DISTANCE_BP` minimum or median means SNPs are clustered.**
  Look up those positions in the CSV and check the region (for example, in
  IGV with the BAMs in `samples/<sampleID>/finalbam`) before counting them as
  true differences.
