# ad-hoc

Scripts from one-off and custom investigations for public health bioinformatics
at the Washington State Public Health Laboratories (WAPHL).

Some questions don't fit into a standard pipeline: comparing repeat isolates from
one patient, checking a cluster, answering a request from epidemiology. This repo
keeps the code from those analyses so that it can be found, re-run, reviewed and
reused later, instead of sitting on someone's laptop.

These scripts are **not** production workflows. Each one was written for a
particular question and dataset. They are not validated for clinical or
regulatory use. Read the code and check that its assumptions fit your data
before you reuse it.

## Layout

Investigations are grouped by organism or program, then by investigation:

```
<organism-or-program>/
└── <investigation-name>/
    ├── README.md        # what was asked, how it was answered (recommended)
    └── script.py        # the code that was run (any language is fine)
```

Use short, lowercase, hyphenated names that describe the question, such as
`fungal/repeat-sample-snps/`.

## Investigations

| Path | Description |
| --- | --- |
| [`fungal/repeat-sample-snps/`](fungal/repeat-sample-snps/) | Takes a multi-sample VCF, keeps only the chosen samples (for example, repeat isolates from one patient), and writes a CSV of the unfiltered sites (`FILTER` = `PASS`) where their genotype calls differ. Each row includes GT, the call as bases, and evidence fields (AD, DP, GQ, PL). Also summarizes quality across those sites: per-sample read depth (DP) and genotype quality (GQ), plus site QUAL and INFO mapping quality (MQ), SNPs per contig, and distance between neighbouring SNPs. Input is MycoSNP's `combined/finalfiltered/finalfiltered.vcf.gz`; see the folder README. Handles haploid and diploid calls and ignores phase. Run `python script.py -h` for options. |

## Adding an investigation

1. Create a folder at `<organism-or-program>/<investigation-name>/`. Use an
   existing top-level folder if one fits.
2. Add the scripts that were actually used to produce the results.
3. At the top of each script, or in a short `README.md` in the folder, record:
   - the question being answered, and who asked (program or team, not names
     of patients)
   - the inputs the script expects (file types, upstream pipeline and version)
   - how to run it, with an example command
   - dependencies beyond the standard library
   - the date and author
4. Add a row to the **Investigations** table above.
5. Commit with a message that names the investigation, such as
   `fungal - repeat sample snp differences`.

## Data and privacy

Investigation READMEs are kept broad on purpose. Do not include patient
details, sample IDs, collection dates or results.

**Do not commit data.** This includes sequence reads, assemblies, VCFs,
metadata sheets and results tables. Keep them on approved WAPHL storage and
refer to them by description in the README. Never commit protected health
information (PHI), personally identifiable information (PII), patient or
specimen identifiers that can be traced back, credentials or internal hostnames.
If something sensitive is committed by mistake, tell the repo maintainers right
away. Deleting it in a later commit does not remove it from the history.
