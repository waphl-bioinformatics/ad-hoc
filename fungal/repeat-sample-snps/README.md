# Repeat sample SNP differences

## Background

Serial *Candidozyma auris* (formerly *Candida auris*) isolates were collected
from a single patient over several years. The question was whether the
observed SNP differences between them are plausible.

The isolates are compared at each differing site for depth, genotype quality,
mapping quality and genomic position. Differences that cluster tightly may
reflect mapping artifacts, repetitive regions or recombination rather than
mutation.

## Approach

1. Process all isolates in a single [MycoSNP](https://github.com/CDCgov/mycosnp-nf)
   run so that they are jointly genotyped at the same sites.
2. Run `script.py` on the combined VCF, restricted to the isolates of
   interest. It retains unfiltered sites (`FILTER` = `PASS` or `.`) where the
   isolates' genotype calls differ.
3. Assess call quality and the distribution of differences across contigs.

## Input

```
<outdir>/combined/finalfiltered/finalfiltered.vcf.gz
```

`<outdir>` is the MycoSNP `--outdir`. Processing applied by MycoSNP
(`mycosnp-nf` defaults; confirm against the run parameters):

- Joint genotyping (GATK GenotypeGVCFs).
- Site filter: `QD < 2.0 || FS > 60.0 || MQ < 40.0 || DP < 10`. Failing sites
  are flagged in `FILTER` and excluded by `script.py`.
- SNPs only (GATK SelectVariants).
- Genotype filter: non-reference calls with GQ < 50, DP < 10 or < 80%
  supporting reads are set to missing. Reference calls are not filtered
  (`--keep_all_ref`).

Sample names are the MycoSNP samplesheet IDs:

```bash
zcat finalfiltered.vcf.gz | grep -m1 '^#CHROM' | cut -f10- | tr '\t' '\n'
```

## Usage

Python 3, standard library only.

```bash
python script.py \
    results/combined/finalfiltered/finalfiltered.vcf.gz \
    -s ISOLATE_1,ISOLATE_2,ISOLATE_3 \
    -o repeat_sample_snps.csv \
    --summary repeat_sample_snps_summary.csv
```

Use `-S samples.txt` (one ID per line) in place of `-s`. See `python script.py -h`.

## Output

`repeat_sample_snps.csv`: one row per differing site. Site fields (`CHROM`,
`POS`, `REF`, `ALT`, `QUAL`, `FILTER`, `INFO`) followed by per-isolate `GT`,
base call, `AD`, `DP`, `GQ` and `PL` (set with `--fields`).

`repeat_sample_snps_summary.csv`: n, mean, median, min and max across those
sites. Printed to stderr if `--summary` is omitted.

| Metric | Level | Description |
| --- | --- | --- |
| `DP` | isolate | Read depth |
| `GQ` | isolate | Genotype quality |
| `QUAL` | site | Variant quality |
| `INFO/MQ` | site | RMS mapping quality (not reported per isolate by GATK) |
| `SNPS_PER_CONTIG` | genome | Differing sites per contig, contigs with ≥ 1 |
| `SNPS_PER_CONTIG_ALL` | genome | Differing sites per contig, all reference contigs |
| `SNP_DISTANCE_BP` | genome | Distance (bp) between adjacent differing sites on a contig |

## Notes

- Reference calls are not quality-filtered by MycoSNP; check per-isolate `DP`,
  `GQ` and `AD` on both sides of each difference.
- Missing calls are not counted as differences. `--count-missing` treats them
  as distinct genotypes.
- Compare only isolates from the same MycoSNP run; site calling and filtering
  depend on the sample set.
- Inspect clustered differences (low `SNP_DISTANCE_BP`) in the alignments
  (`samples/<sampleID>/finalbam`) before interpretation.
