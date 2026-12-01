# Parcel-level PLS and gene-weight bootstrap demonstration

The code fits PLS separately for supplied response groups, generates response-label permutation distributions and estimates PLS1 gene-weight bootstrap ratios by resampling paired-parcel clusters. It starts from processed tables; it does not download or process AHBA data or perform atlas mapping.

## Input schema

| File | Required structure |
|---|---|
| `expression.csv` | First column `parcel_id`; remaining columns are gene/features, with numeric finite values |
| `regional_maps.csv` | First column `parcel_id`; response-group columns in the same parcel order |
| `parcel_labels.csv` | `id`, `label`, `hemisphere`, `structure`; homologous label pairs share a suffix after `L_` and `R_` |

The packaged files are synthetic and use SIM_A/SIM_B, SYNTHETIC_GENE identifiers and fictional parcel labels. A paired cluster must contain one L and one R parcel; singleton clusters are allowed. No study-specific matrix dimensions or fixed parcel memberships are embedded in this public adapter.

## Run order

From this module, after installing `01_code/requirements.txt`:

```bash
python 01_code/01_run_mirrored_pls.py --data-dir example_data --output-dir demo_outputs/pls --groups SIM_A SIM_B --n-components 3 --n-null 50 --seed 1729
python 01_code/02_run_gene_weight_bsr.py --data-dir example_data --weights-dir demo_outputs/pls --output-dir demo_outputs/bsr --groups SIM_A SIM_B --n-components 3 --n-bootstrap 100 --seed 1730
```

The bootstrap component-count argument selects the preceding PLS weight filenames. The three-component demo writes names such as `SIM_A_paired_PLS3_gene_weights.csv`. Demo results are excluded from the publication export.

## Scope and interpretation

The public adapter retains the numerical PLS and bootstrap routines while generalising input names, group selection, dimensions and cluster-count validation. Demo defaults and seeds are illustrative, not a declaration of the unpublished study's final configuration. Historical script filenames are retained for continuity.

Positive/negative weights describe contributions to an oriented spatial axis and do not establish gene up/down-regulation. Response-label permutation does not preserve spatial autocorrelation. Cluster bootstrap addresses explicit pair dependence but does not guarantee a spatial or donor-level null model. Synthetic demonstration results have no biological meaning.

No real expression matrix, study map vector, frozen study weights, BSR table, GO ranked list or enrichment result is included. GO analysis is not rerun by this demonstration.
