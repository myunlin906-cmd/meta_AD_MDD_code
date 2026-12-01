# AD and MDD resting-state imaging meta-analysis

Pre-publication code and format preview for a resting-state imaging meta-analysis project. This directory contains generic analysis code, blank extraction templates and an entirely synthetic demonstration dataset. Study-specific inputs, participant summaries, maps, gene weights and enrichment results are not part of this preview.

## Contents

| Module | Public contents |
|---|---|
| [01 Data extraction](01_Data_Extraction/README.md) | Blank template and generic field dictionary |
| [02 SDM](02_SDM/README.md) | Input schema and software workflow overview |
| [03 Imaging transcriptomics](03_Imaging_Transcriptomics/README.md) | PLS/permutation and paired-parcel bootstrap code, pinned dependencies and synthetic examples |
| [Release scope](docs/release_scope.md) | Materials included in this preview and the staged release plan |

## Run the synthetic demonstration

Tested with Python 3.12 and 3.14 using the supplied pinned dependencies. From this directory:

```bash
python -m pip install -r 03_Imaging_Transcriptomics/01_code/requirements.txt
python scripts/run_demo.py
```

The demonstration runs two simulated response groups, three PLS components, 50 response-label permutations and 100 paired-cluster bootstrap resamples. Outputs go to `03_Imaging_Transcriptomics/demo_outputs/` and are excluded from publication exports. These small iteration counts check the example workflow; they do not support scientific inference.

Every bundled gene name and parcel label is fictional. No values were sampled, transformed or fitted from study data. The generator and provenance file are supplied under [synthetic example data](03_Imaging_Transcriptomics/example_data/README_SYNTHETIC.md).

## Check the publication payload

```bash
python scripts/validate_public_preview.py
```

The validator checks the explicit file allowlist, hashes, blank template, synthetic identifiers and example dimensions. The publisher exports only allowlisted files into new Git history. [Windows upload instructions](docs/UPLOAD_CN.md).

## Availability, citation and rights

The full study reproduction materials remain in a separate private workspace/repository during manuscript preparation. Their access and public-release timing will be documented in the associated manuscript under the relevant journal and source-data requirements. This preview is not an end-to-end reproduction of the unpublished study.

Author attribution and a final reuse licence are not yet specified in this local preview. Complete [release metadata](release_metadata.json) and the [citation template](CITATION.cff.template) before assigning the final release. No DOI or publication claim has been invented. See [rights status](RIGHTS.md).
