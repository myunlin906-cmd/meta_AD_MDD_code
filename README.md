# AD and MDD resting-state imaging meta-analysis

Code and data formats for coordinate-based meta-analyses of resting-state functional imaging in Alzheimer's disease (AD) and major depressive disorder (MDD). The workflow covers study data extraction, SDM-PSI meta-analysis and associations between regional imaging maps and cortical gene expression.

[Repository](#repository-organisation) · [Data extraction](#01-study-data-extraction) · [SDM](#02-coordinate-based-meta-analysis) · [Gene analysis](#03-imaging-transcriptomics) · [Requirements](#software-requirements) · [Availability](#data-availability)

## Repository organisation

| Module | Directory | Contents |
|---|---|---|
| 01 | [Data extraction](01_Data_Extraction/) | Standardised extraction form and field definitions |
| 02 | [SDM inputs](02_SDM/) | Study-table input specification |
| 03 | [Imaging transcriptomics](03_Imaging_Transcriptomics/) | PLS regression, permutation tests and gene-weight bootstrap analysis |

```text
meta_AD_MDD_code/
├── 01_Data_Extraction/
│   ├── extraction_template.tsv
│   └── data_dictionary.tsv
├── 02_SDM/
│   └── input_schema.tsv
├── 03_Imaging_Transcriptomics/
│   ├── 01_run_mirrored_pls.py
│   ├── 02_run_gene_weight_bsr.py
│   └── requirements.txt
└── README.md
```

## 01 Study data extraction

The extraction form records demographic, clinical, imaging and statistical information from each eligible report. Its three columns contain the extraction item, the extracted information and the supporting source location. The accompanying dictionary defines the fields and units.

Completed extraction records should retain the source citation, selected comparison, reporting threshold and any conversion used to prepare the SDM input.

## 02 Coordinate-based meta-analysis

The primary analyses use [SDM-PSI 6.23](https://www.sdmproject.com/manual/). AD and MDD are analysed in separate META working directories, each containing its own `sdm_table.txt` and matching study input files.

`input_schema.tsv` describes the basic study-table fields. Study identifiers must match the corresponding input filenames. Preprocessing, model estimation and permutation correction are performed in SDM-PSI; source-study thresholds and analysis settings must be configured for the selected dataset.

## 03 Imaging transcriptomics

The two Python scripts relate regional imaging values to a processed parcel-by-gene expression matrix. AD and MDD are fitted separately. Parcel labels identify left–right homologous pairs for cluster bootstrap resampling.

### Required inputs

Place the following files in the input directory supplied through `--data-dir`:

| File | Format |
|---|---|
| `expression.csv` | First column: parcel identifier. Remaining columns: numeric gene-expression values |
| `regional_maps.csv` | First column: matching parcel identifier. Response columns: `AD` and `MDD` |
| `parcel_labels.csv` | Columns: `id`, `label`, `hemisphere`, `structure`. Homologous labels share a suffix after `L_` and `R_` |

Expression and imaging tables must have the same parcel order. The first script fits ten PLS components and performs 10,000 response-label permutations. The second reads the PLS1 weights and estimates bootstrap ratios from 5,000 resamples of homologous parcel clusters. Singleton parcels are supported.

### Run the analyses

Run from the repository root after preparing the input files:

```bash
python -m pip install -r 03_Imaging_Transcriptomics/requirements.txt
```

```bash
python 03_Imaging_Transcriptomics/01_run_mirrored_pls.py --data-dir /path/to/inputs --output-dir /path/to/results/pls
```

```bash
python 03_Imaging_Transcriptomics/02_run_gene_weight_bsr.py --data-dir /path/to/inputs --weights-dir /path/to/results/pls --output-dir /path/to/results/bsr
```

PLS outputs include component statistics, regional scores, gene weights and permutation distributions. Bootstrap outputs include gene-level ratios, adjusted P values, diagnostics and cluster membership. The default gene-level threshold is BH-adjusted q < 0.005. Response-label permutations do not preserve cortical spatial autocorrelation; transcriptomic associations are interpreted as exploratory.

## Software requirements

Python 3.12 or 3.14 is used for the gene-analysis scripts; package versions are specified in `requirements.txt`.

| Software | Application | Website or source code |
|---|---|---|
| SDM-PSI 6.23 | Coordinate-based meta-analysis | [sdmproject.com](https://www.sdmproject.com/) |
| ANM | Activation network mapping | [sailingpeng/2021_ActivationNetworkMapping](https://github.com/sailingpeng/2021_ActivationNetworkMapping) |
| NeMo | Normative structural disconnection | [kjamison/nemo](https://github.com/kjamison/nemo) |
| JuSpace | Neurotransmitter receptor and transporter spatial associations | [juryxy/JuSpace](https://github.com/juryxy/JuSpace) |
| Neurosynth | Functional decoding | [neurosynth.org](https://neurosynth.org/) |
| BrainSMASH | Spatially autocorrelated surrogate maps | [murraylab/brainsmash](https://github.com/murraylab/brainsmash) |
| GOrilla | Gene Ontology enrichment | [cbl-gorilla.cs.technion.ac.il](http://cbl-gorilla.cs.technion.ac.il/) |

## Data availability

Study-specific extraction records, SDM inputs, processed expression matrices and analysis results are retained separately during manuscript preparation. These materials will be released with the associated publication according to journal and source-data requirements.
