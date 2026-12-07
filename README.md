# Path-based fingerprint

Encodes a molecule as a 2048-bit path-based fingerprint using RDKits own hashing scheme, an approach inspired by the Daylight fingerprint. The algorithm enumerates linear and branched paths of between one and seven bonds, hashes each into a bit position, and sets that bit. Because bits are hashed rather than assigned, several substructures can collide on the same position, so an individual bit is not attributable to one chemical feature. Fingerprints of this kind remain a strong baseline for similarity and QSAR work.

This model was incorporated on 2021-09-17.
Last packaged on 2026-08-31.

## Information
### Identifiers
- **Ersilia Identifier:** `eos7jio`
- **Slug:** `rdkit-fingerprint`

### Domain
- **Task:** `Representation`
- **Subtask:** `Featurization`
- **Biomedical Area:** `Any`
- **Target Organism:** `Any`
- **Tags:** `Fingerprint`, `Descriptor`

### Input
- **Input:** `Compound`
- **Input Dimension:** `1`

### Output
- **Output Dimension:** `2048`
- **Output Consistency:** `Fixed`
- **Interpretation:** 2048-bit path-based fingerprint where each bit flags hashed substructures of one to seven bonds.

Below are the **Output Columns** of the model:
| Name | Type | Direction | Description |
|------|------|-----------|-------------|
| feat_0000 | integer | high | RDKit fingerprint feature 0 with 2048 bits and path length of 1-7 |
| feat_0001 | integer | high | RDKit fingerprint feature 1 with 2048 bits and path length of 1-7 |
| feat_0002 | integer | high | RDKit fingerprint feature 2 with 2048 bits and path length of 1-7 |
| feat_0003 | integer | high | RDKit fingerprint feature 3 with 2048 bits and path length of 1-7 |
| feat_0004 | integer | high | RDKit fingerprint feature 4 with 2048 bits and path length of 1-7 |
| feat_0005 | integer | high | RDKit fingerprint feature 5 with 2048 bits and path length of 1-7 |
| feat_0006 | integer | high | RDKit fingerprint feature 6 with 2048 bits and path length of 1-7 |
| feat_0007 | integer | high | RDKit fingerprint feature 7 with 2048 bits and path length of 1-7 |
| feat_0008 | integer | high | RDKit fingerprint feature 8 with 2048 bits and path length of 1-7 |
| feat_0009 | integer | high | RDKit fingerprint feature 9 with 2048 bits and path length of 1-7 |

_10 of 2048 columns are shown_
### Source and Deployment
- **Source:** `Local`
- **Source Type:** `External`
- **DockerHub**: [https://hub.docker.com/r/ersiliaos/eos7jio](https://hub.docker.com/r/ersiliaos/eos7jio)
- **Docker Architecture:** `AMD64`, `ARM64`
- **S3 Storage**: [https://ersilia-models-zipped.s3.eu-central-1.amazonaws.com/eos7jio.zip](https://ersilia-models-zipped.s3.eu-central-1.amazonaws.com/eos7jio.zip)
- **Apptainer**: [https://models-sif.s3.eu-north-1.amazonaws.com/eos7jio_v2.sif](https://models-sif.s3.eu-north-1.amazonaws.com/eos7jio_v2.sif)

### Resource Consumption
- **Model Size (Mb):** `1`
- **Environment Size (Mb):** `443`
- **Image Size (Mb):** `505.15`

**Computational Performance (seconds):**
- 10 inputs: `26.49`
- 100 inputs: `25.87`
- 10000 inputs: `54.98`

### References
- **Source Code**: [https://github.com/rdkit/rdkit](https://github.com/rdkit/rdkit)
- **Publication**: [https://www.rdkit.org/docs/RDKit_Book.html](https://www.rdkit.org/docs/RDKit_Book.html)
- **Publication Type:** `Other`
- **Publication Year:** `2010`
- **Ersilia Contributor:** [miquelduranfrigola](https://github.com/miquelduranfrigola)

### License
This package is licensed under a [GPL-3.0](https://github.com/ersilia-os/ersilia/blob/master/LICENSE) license. The model contained within this package is licensed under a [BSD-3-Clause](LICENSE) license.

**Notice**: Ersilia grants access to models _as is_, directly from the original authors, please refer to the original code repository and/or publication if you use the model in your research.


## Use
To use this model locally, you need to have the [Ersilia CLI](https://github.com/ersilia-os/ersilia) installed.
The model can be **fetched** using the following command:
```bash
# fetch model from the Ersilia Model Hub
ersilia fetch eos7jio
```
Then, you can **serve**, **run** and **close** the model as follows:
```bash
# serve the model
ersilia serve eos7jio
# generate an example file
ersilia example -n 3 -f my_input.csv
# run the model
ersilia run -i my_input.csv -o my_output.csv
# close the model
ersilia close
```

## About Ersilia
The [Ersilia Open Source Initiative](https://ersilia.io) is a tech non-profit organization fueling sustainable research in the Global South.
Please [cite](https://github.com/ersilia-os/ersilia/blob/master/CITATION.cff) the Ersilia Model Hub if you've found this model to be useful. Always [let us know](https://github.com/ersilia-os/ersilia/issues) if you experience any issues while trying to run it.
If you want to contribute to our mission, consider [donating](https://www.ersilia.io/donate) to Ersilia!
