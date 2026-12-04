---
title: "concordance"
description: "Measure genotyping and switch error rates against truth data."
---

## Description
Program to compute the genotyping error rate at the sample or marker level.

## Usage
Simple run

```bash
echo "chr20 ukb_white_british_sites.bcf validation_c20_snps.bcf imputed_ligated_c20_rp140k_1.0x.bcf" > concordance.txt

GLIMPSE2_concordance --gt-val \
  --ac-bins 1 5 10 20 50 100 200 500 1000 2000 5000 10000  20000 50000 100000 140119 \
  --threads 2 --input concordance.txt --output concordance_c20_rp140
```
### Sample aliasing

By default, samples are matched between the imputed and validation files by ID. To compare imputed samples against a validation sample with a different ID, for example the same truth sample imputed at several depths, give `--samples` a second column holding the validation sample ID:

```
NA12878.0_5x  NA12878
NA12878.1x    NA12878
NA12878.2x    NA12878
HG00096
HG00097
```
Here the three NA12878 rows are all compared against the validation sample `NA12878`, while `HG00096` and `HG00097` have the same ID in both files and need no second column. Columns are separated by spaces or tabs; blank lines and lines starting with `#` are ignored. Rows naming a sample that is missing from either file are skipped with a warning.

The per-sample outputs (`*.error.spl.txt.gz`, `*.rsquare.spl.txt.gz`) have one row per imputed sample, labelled with its imputed ID. The pooled outputs (`*.error.grp.txt.gz`, `*.error.cal.txt.gz`, `*.rsquare.grp.txt.gz`) combine all imputed samples, so each row that shares a validation sample is counted separately. For pooled metrics of a single condition, run the concordance on that condition alone.

### Confidence interval of r²

With `--out-r2-ci`, the dosage r² of each frequency bin or group comes with a 95% confidence interval: the last two columns of `*.rsquare.grp.txt.gz` and of the `GCs*AF` rows of `*.error.grp.txt.gz` (`imputed_ds_rsquared_lower`, `imputed_ds_rsquared_upper`). It is `nan` when r² cannot be computed or there are fewer than 4 genotypes.

The interval uses Fisher's transformation of r with a standard error estimated from the data's own fourth moments, so it does not assume normally distributed values. This matters for genotypes: the usual Fisher interval covers the true r² only 50-90% of the time at rare variants, while this one covers it about 95% of the time once a bin holds a thousand genotypes or more (simulated genotypes and dosages, allele frequencies 0.5 to 0.005). With fewer genotypes, or only a handful of carriers of the rarer allele, it is narrower than it should be. Computing it makes the run a few percent slower.

The interval treats the genotypes of a bin as independent. Genotypes of the same sample at sites in linkage disequilibrium are not, so the actual uncertainty is somewhat larger than the interval shows.

## Command line options

### Basic options

| Option name 	       | Argument| Default  | Description |
|:---------------------|:--------|:---------|:-------------------------------------|
| \-\-help             | NA      | NA       | Produces help message |
| \-\-seed             | INT     | 15052011 | Seed of the random number generator  |
| \-T \[ \-\-threads \]| INT     | 1        | Number of threads|

### Input parameters

| Option name 	       | Argument| Default  | Description |
|:---------------------|:--------|:---------|:-------------------------------------|
| \-\-input            | FILE    | NA       | File with four columns listing in order: regions frequencies validation and imputed dataset. For genome-wide concordance, add more lines specifying different chromosomes. |
| \-\-samples          | FILE    | NA       | List of samples to process, one per line: the sample ID in the imputed file, optionally followed by the ID of the validation sample to compare it against (default: the same ID). Blank lines and lines starting with # are ignored. |
| \-\-gt-val           | NA      | NA       | Uses hard called genotypes rather than phred-scaled likelihoods for the validation dataset, reading them from FORMAT/GT field. |
| \-\-gt-tar           | NA      | NA       | Uses FORMAT/GT field to determine the best-guess genotype rather than the FORMAT/GP (default). FORMAT/DS are FORMAT/GP fields are still required for calibration and rsquared calculations. |

### Other parameters

| Option name 	      | Argument|  Default  | Description |
|:--------------------|:--------|:----------|:-------------------------------------|
| \-\-af-tag          | STRING  | AF        | Allele frequency INFO tag to use for binning. By default the allele frequency is estimated from the INFO/AF tag.  |
| \-\-use-alt-af      | NA      | NA        | If specified, the metrics work on the ALT allele frequency (range \[0,1\]), rather than minor allele frequency (range \[0,0.5\]).  |
| \-\-bins            | VECTOR  | NA        | Allele frequency bins used for rsquared computations. By default they should as MAF bins \[0-0.5\], while they should take the full range \[0-1\] if --use-alt-af is used.  |
| \-\-ac-bins         | VECTOR  | NA        | User-defined allele count bins used for rsquared computations. |
| \-\-allele-counts   | VECTOR  | NA        | Default allele count bins used for rsquared computations. AN field must be defined in the frequency file. |
| \-\-min-val-gl      | FLOAT   | NA        | Minimum genotype likelihood probability P(G\|R) in validation data \[set to zero to have no filter if using --gt-val\] |
| \-\-min-val-dp      | INT     | NA        | Minimum coverage in validation data. If FORMAT/DP is missing and --minDP > 0, the program exits with an error. \[set to zero to have no filter if using --gt-val\] |
| \-\-min-tar-gp      | VECTOR  | NA        | Minimum GP probabilities to be used as a filter. By default it looks at the GP field to specify the filter, but will try to use FORMAT/PL if gt-tar option is specified. Leave empty if no filter is used. |
| \-\-out-r2-per-site | NA      | NA        | Output r2 at each site. |
| \-\-out-r2-ci       | NA      | NA        | Add the 95% confidence interval of the dosage r² of each frequency bin or group (see below). |
| \-\-out-rej-sites   | NA      | NA        | Output the sites not used for the concordance, where no genotype could be compared (not a biallelic SNP or indel, no frequency bin or group, missing fields, or every genotype rejected), to `<output>_rej_sites.bcf`, with a CSI index.  |
| \-\-out-conc-sites  | NA      | NA        | Output the sites where every compared target genotype is concordant with the truth to `<output>_conc_sites.bcf`, with a CSI index.  |
| \-\-out-disc-sites  | NA      | NA        | Output the sites where at least one compared target genotype is discordant with the truth to `<output>_disc_sites.bcf`, with a CSI index. Each site of the overlap is in exactly one of the three files.  |
| \-\-groups          | FILE    | NA        | Alternative to frequency bins: group bins are user defined, provided in a file.  |

### Output files

| Option name 	       | Argument| Default  | Description |
|:---------------------|:--------|:---------|:-------------------------------------|
| \-O \[\-\-output \]  | STRING  | NA       | Prefix of the output files (extensions are automatically added) |
| \-\-compression-level| INT     | 6        | Compression level for the \-\-out-rej-sites/\-\-out-conc-sites/\-\-out-disc-sites BCFs: 0 = none (still BGZF-framed and indexable), 1 = fastest, 9 = smallest. |
| \-\-log              | STRING  | NA       | Log file  |
