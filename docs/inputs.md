# Common Inputs

These inputs are shared across the main fine-mapping workflows.

| Input | Description |
|---|---|
| `GenotypeDosages` | Genotype dosage file. Can be generated from a VCF using `bcftools dose`. |
| `GenotypeDosageIndex` | Tabix `.tbi` index for the dosage file. |
| `TensorQTLPermutations` | Permutation p-values output from tensorQTL. |
| `PhenotypeBed` | BED file for the gene or phenotype to be fine-mapped. The fine-mapping scripts use the midpoint of columns 2-3 as the feature coordinate. |
| `CisDistance` | Window in bp added to each side of the phenotype BED interval midpoint for fine-mapping. In the full workflow, this same value is used for prep extraction. |
| `WindowSize` | Standalone prep-only window in bp added to each side of the phenotype BED interval midpoint. |
| `PreparedWindowSize` | Optional fine-mapping-only guard for pre-subset dosage inputs. Set this to the prep `WindowSize` to fail early when `CisDistance` asks for variants outside the prepared dosage window. |
| `PhenotypeID` | Legacy single phenotype ID. When substring matching is used, this is used as the output prefix and gene ID to match within splice-junction phenotype IDs. |
| `MatchPhenotypeIDSubstring` | If `true`, select all phenotype IDs containing `PhenotypeID`. Use for splice-junction IDs that embed the gene ID. |
| `ReuseGenotypeMatrix` | If `true`, reuse one residualized genotype matrix when selected phenotype windows merge into a single region. |
| `SelectTopPhenotypePerCluster` | If `true`, reduce matched, FDR-passing LeafCutter phenotypes to the strongest intron per parsed `clu_*` cluster before fine-mapping. Defaults to `false` to preserve all-intron behavior. |
| `TopPhenotypePerClusterPvalueColumn` | Preferred TensorQTL p-value column for selecting the representative intron per cluster. Defaults to `qval`, with fallbacks in the code. |
| `QTLCovariates` | Covariate table used in QTL calling. Use the same file given to tensorQTL. |
| `SampleList` | List of sample IDs used in fine-mapping. Requires a header. |

## Optional Inputs

| Input | Description |
|---|---|
| `MAF` | The default is `0`. A positive threshold requires `AncestryMetadata` unless you supply `VariantList`. A variant must exceed the threshold in at least one population. Samples without a population assignment do not contribute to the calculation. |
| `AncestryMetadata` | Supply unique sample IDs in `research_id` and population assignments in `ancestry_pred_other`. |
| `VariantList` | Supply one variant ID per line in `chr_pos_ref_alt` format. The optional header can be `variant`, `variants`, `variant_id`, `id`, or `snp`, in any letter case. The list takes precedence over `MAF` filtering. |

## Checkpointed Window Inputs

`CheckpointedWindowSusieWorkflow` uses one prepared variant window. The
prepare workflow owns phenotype filtering. The analysis wrapper trusts the
prepared manifest. It does not read a global association table.

Set `window_phenotypes` to `window_phenotypes.tsv`. The file must contain one
row for each phenotype in the prepared window.

| Column | Description |
|---|---|
| `window_id` | Prepared window identifier. It must equal the WDL `window_id`. |
| `outcome_key` | Unique BED row identifier in the form `modality::phenotype_id`. |
| `phenotype_id` | Original phenotype identifier. |
| `modality` | Covariate modality for the phenotype. |
| `phenotype_file` | Prepared phenotype-data file name. All rows must use one value. Its base name must equal the `phenotype_data` base name. |
| `p_value` | Association P value from zero through one. A target-only row has a missing value. |

The wrapper selects rows with a finite `p_value`. It uses `outcome_key` to
match the combined phenotype BED. It orders these rows by `p_value`, modality,
and `outcome_key`. It uses every usable variant in the supplied window. It does
not calculate a phenotype-centered interval. Legacy five-column manifests that
use `phenotype_id` as the BED row identifier remain valid.

Set `checkpoint_root` to a writable `gs://` prefix. Do not use a local path in
the WDL. Give parallel `covariate_files` and `covariate_modalities` arrays. Use
the label `shared` for covariates that apply to every phenotype.

The workflow defaults to the published checkpointed-window image for this
release. You do not need to set `runner_image`. To test another release,
override `runner_image` with an immutable digest in this form:

```text
ghcr.io/aou-multiomics-analysis/susier/checkpointed-window@sha256:<64-lowercase-hex-characters>
```

The WDL rejects tags such as `:main`. Do not use the pinned base image digest
as the runner-image digest. They identify different images.

### Prepared dosage schema

The dosage TSV must contain `CHROM` or `#CHROM`, `POS`, `REF`, and `ALT`. All
other columns are sample IDs. Sample IDs must be unique. Dosage values must be
numeric from zero through two. The exact value `-1` means missing. The runner
imputes missing dosage values inside each exact retained-sample cache.

### Prepared phenotype schema

The phenotype table must contain one chromosome column, `start`, `end`, and
`phenotype_id`. Accepted chromosome names are `chromosome`, `chrom`, `CHROM`,
`#CHROM`, `chr`, and `#chr`. All other columns are sample IDs. A phenotype can
contain a nonfinite value for one sample. The runner removes that sample only
for that phenotype. It does not remove the sample from other phenotypes.

### Covariate and allowlist schemas

Each covariate TSV is a covariate-by-sample table. The first column contains
unique covariate IDs. The other column names are unique sample IDs. All values
must be finite. The runner combines `shared` files and files for the phenotype
modality in WDL array order. It removes constant and dependent covariates for
each retained-sample mask. A sample that is absent from a modality-specific
covariate file is absent only from phenotypes for that modality. It remains
available to phenotypes that do not use that file.

Each phenotype manifest records three sample counts. `raw_dosage_samples` is
the dosage header count. `overlap_samples` is the count after the phenotype
header, optional allowlist, shared covariates, and applicable modality
covariates are aligned. `phenotype_retained_samples` is the count after that
phenotype's finite-value mask is applied.

The optional sample allowlist must have exactly one named column. Its sample
IDs must be unique and nonempty.

### GCS access

The task identity must be able to read, create, and replace objects under
`checkpoint_root`. Exact-path `stat` and download operations require object
read access. Cursor and manifest replacement also require the permissions that
the bucket uses for object replacement. The runner does not require a GCS
prefix listing. Use the smallest bucket or prefix scope that your platform
supports.
