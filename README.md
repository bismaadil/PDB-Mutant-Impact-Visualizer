# PDB Mutant Impact Visualizer

A reproducible, DAG-orchestrated workflow for examining the structural and sequence-level context of single amino-acid substitutions in proteins.

The project combines coordinate-derived measurements, amino-acid substitution descriptors, optional sequence-conservation analysis, optional ESM-2 inference, and optional stability backends. Results are reported as separate measurements with execution status and provenance. Unavailable results are represented as unavailable rather than replaced with invented values.

> **Research-use notice:** This software is intended for research and education. It is not a clinically validated pathogenicity classifier, diagnostic tool, or experimentally validated predictor of mutation effects.

---

## Table of contents

- [Overview](#overview)
- [Features](#features)
- [Analysis workflow](#analysis-workflow)
- [Measurements and methods](#measurements-and-methods)
- [Optional research backends](#optional-research-backends)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Command-line interface](#command-line-interface)
- [Streamlit application](#streamlit-application)
- [Docker deployment](#docker-deployment)
- [Docker Compose](#docker-compose)
- [FoldX integration](#foldx-integration)
- [HPC and Apptainer deployment](#hpc-and-apptainer-deployment)
- [Reports and reproducibility](#reports-and-reproducibility)
- [Testing and validation](#testing-and-validation)
- [Scientific limitations](#scientific-limitations)
- [Project structure](#project-structure)
- [References](#references)
- [License](#license)

---

## Overview

The PDB Mutant Impact Visualizer addresses the following question:

**What structural and sequence-level information can help describe a single amino-acid substitution in a protein?**

For a selected mutation, the pipeline can:

1. Load a local PDB coordinate file or retrieve a structure from the RCSB Protein Data Bank.
2. Parse the structure and validate the requested chain, residue, wild-type amino acid, and substitution.
3. Calculate local structural measurements around the mutation site.
4. Calculate amino-acid substitution descriptors.
5. Optionally map the PDB residue to UniProt and run sequence-conservation analysis.
6. Optionally calculate an ESM-2 masked-marginal log-likelihood score.
7. Optionally request a stability estimate from DynaMut2 or run FoldX when a licensed installation is available.
8. Optionally run a trained research model when suitable model weights and data are available.
9. Save a structured JSON report containing measurements, stage statuses, and provenance.

The workflow is organized as a directed acyclic graph (DAG). Dependencies and execution order are explicit. Optional stages can be disabled or can fail without automatically discarding independent measurements.

## Features

- **Structure input:** local PDB coordinate files or RCSB PDB identifiers.
- **Mutation validation:** chain, author residue numbering, wild-type residue, and substitution checks.
- **Residue mapping:** residue-level SIFTS mapping between PDB author residue identifiers and UniProt positions.
- **Local structural analysis:** residue neighborhoods, contacts, interaction candidates, B-factor summaries, and solvent accessibility.
- **Substitution descriptors:** BLOSUM62, hydropathy, side-chain volume, and approximate charge changes.
- **Conservation analysis:** optional EMBL-EBI sequence search and Clustal Omega alignment.
- **Language-model analysis:** optional ESM-2 masked-marginal scoring.
- **Stability analysis:** optional DynaMut2 service or separately installed FoldX.
- **Research ML workflow:** optional training and evaluation utilities; no pretrained project-specific predictor is distributed.
- **Reproducibility:** structure and configuration hashes, dependency information, stage statuses, and report validation.
- **Interfaces:** command-line interface and Streamlit application.
- **Deployment:** Docker, Docker Compose, and Apptainer image definitions with a Slurm batch template.

### Screenshots

**Pipeline architecture**

![Pipeline architecture](docs/assets/pipeline-architecture.png)

**Streamlit interface**

![Streamlit interface](docs/assets/streamlit-interface.png)

## Analysis workflow

The pipeline contains 13 registered stages:

| Stage | Purpose |
|---|---|
| `fetch_structure` | Obtain or load the input structure |
| `parse_structure` | Parse the coordinate file |
| `validate_mutation` | Validate the requested chain, residue, wild type, and mutation |
| `conservation` | Optional sequence-conservation workflow |
| `contacts` | Calculate local contact and interaction candidates |
| `language_model` | Optional ESM-2 inference |
| `local_geometry` | Calculate local structural geometry |
| `solvent_accessibility` | Calculate solvent-accessible surface area |
| `stability` | Optional DynaMut2 or FoldX analysis |
| `structure_warnings` | Record relevant structure-quality warnings |
| `substitution` | Calculate amino-acid substitution descriptors |
| `ml_predict` | Optional trained-model prediction |
| `assemble` | Assemble the final report |

The exact stages executed depend on the selected options.

Stage statuses have distinct meanings:

- `completed`: the stage ran successfully.
- `disabled`: the stage was not requested or was not configured.
- `failed`: the stage was requested but did not complete successfully.
- `skipped`: an upstream dependency prevented the stage from running.

A disabled stage is not a failed stage. A missing optional result is not replaced with zero or another placeholder value.

## Measurements and methods

### Local structure

The local structural analysis can report:

- Nearby residues within a selected distance.
- Site and protein B-factor summaries.
- Side-chain contact residues.
- Geometric hydrogen-bond candidates.
- Salt-bridge candidates.
- Disulfide indicators.
- Interface-residue indicators.
- Solvent-accessible surface area (SASA).
- Relative solvent accessibility.

These are structural observations. A distance-based hydrogen-bond candidate is not proof of an energetically favorable or experimentally confirmed hydrogen bond.

### Amino-acid substitution descriptors

The pipeline reports independent substitution descriptors, including:

- BLOSUM62 substitution score.
- Kyte-Doolittle hydropathy change.
- Approximate side-chain volume change.
- Approximate charge change.

These descriptors summarize amino-acid properties. They do not replace structural or experimental analysis.

### Sequence conservation

The optional conservation workflow uses residue-level SIFTS mapping to connect a PDB author residue to a UniProt position. It then uses sequence-search and alignment services to estimate observed amino-acid frequencies, alignment coverage, and Shannon entropy at the mapped position.

The reported entropy depends on the homologues returned and the resulting alignment. It is not a ConSurf grade, phylogenetic conservation score, or pathogenicity score.

### ESM-2

The optional ESM-2 workflow calculates a masked-marginal log-likelihood ratio (LLR) for the wild-type and mutant amino acids in sequence context.

The score represents evolutionary plausibility. It is not a ΔΔG value, clinical classification, or validated functional prediction.

A negative LLR indicates that the mutant amino acid is less plausible than the wild-type amino acid under the selected model and sequence context.

### Stability

Two optional stability backends are supported:

- **DynaMut2:** a remote prediction service.
- **FoldX:** separately licensed software that must be installed and configured by the user.

The sign convention differs between backends:

- DynaMut2: positive values indicate stabilizing predictions.
- FoldX: positive ΔΔG values indicate destabilizing predictions.

Values from different backends must not be compared without checking their methods and sign conventions. A service prediction is not an experimental measurement.

### No composite impact score

The pipeline does not combine stability, conservation, B-factor, residue-neighbor count, or substitution descriptors into a single mutation-impact score. These measurements estimate different quantities and remain separate for interpretation.

---

## Optional research backends

Optional remote services and model weights are not silently enabled. Select the required backend explicitly.

### ESM-2

Install the machine-learning extra:

```bash
python -m pip install -e ".[ml]"
```

Example:

```bash
pdbmi run \
  --pdb 6OIM \
  --chain A \
  --mutation T50A \
  --esm-model facebook/esm2_t12_35M_UR50D
```

The first run may download model weights. Use persistent storage for the model cache when running inside containers.

The research Docker image uses CPU-only PyTorch in the validated configuration. GPU execution has not been verified.

### DynaMut2

DynaMut2 submits the supplied structure and mutation information to an external service. Do not use this backend for data that is not permitted to be shared with that service.

Example:

```bash
pdbmi run \
  --pdb 6OIM \
  --chain A \
  --mutation T50A \
  --stability dynamut2
```

Remote service availability, queue behavior, and returned predictions are controlled by the service provider.

### EMBL-EBI conservation

The EBI workflow uses remote sequence-search and alignment services. A valid contact email is required for programmatic job submission.

Example:

```bash
pdbmi run \
  --pdb 6OIM \
  --chain A \
  --mutation T50A \
  --conservation ebi \
  --email you@example.org
```

The workflow resolves the PDB author residue through SIFTS, verifies the mapped UniProt sequence, searches for homologues, retrieves hit sequences, and aligns them with Clustal Omega.

For a user-supplied structure without a PDB identifier, provide a curated UniProt accession and 1-based UniProt position when required by the CLI. The program does not guess an uncertain residue mapping.

### FoldX

FoldX is licensed separately and is not bundled with this project. Configure the executable through the `--foldx-exe` option, run configuration, or `FOLDX_EXE` environment variable.

Keep the licensed executable and supporting files such as `rotabase.txt` outside source control. Follow the FoldX licence and installation instructions.

FoldX execution has been tested with simulated executables for software integration. A licensed production FoldX installation has not been used for a validated production run.

### Machine-learning prediction

The `ml_predict` stage requires a trained model and suitable labelled data. No pretrained project-specific model weights are distributed.

Predictive performance must not be claimed without a real experimental dataset and an appropriate evaluation design. Protein- or sequence-cluster-aware splits are recommended to reduce data leakage. Grouping only by PDB ID is not necessarily homology-aware.

---

## Installation

### Requirements

- Python 3.10 or later; Python 3.12 is the tested container runtime.
- A local PDB coordinate file or a four-character RCSB PDB identifier.
- Git, when cloning the repository.
- Docker is optional but recommended for a consistent environment.
- Apptainer is optional for HPC deployment.

Clone the repository:

```bash
git clone https://github.com/bismaadil/PDB-Mutant-Impact-Visualizer.git
cd PDB-Mutant-Impact-Visualizer
```

Create and activate a virtual environment:

```bash
python3 -m venv .venv
source .venv/bin/activate
```

Upgrade pip and install the base project:

```bash
python -m pip install --upgrade pip
python -m pip install -e .
```

For the Streamlit application, development tools, and plotting dependencies:

```bash
python -m pip install -e ".[app,dev,plots]"
```

For the ESM-2 machine-learning dependencies:

```bash
python -m pip install -e ".[ml]"
```

For the application and ESM-2 dependencies together:

```bash
python -m pip install -e ".[app,ml,plots]"
```

The available extras are defined in `pyproject.toml`:

| Extra | Dependencies |
|---|---|
| `app` | Streamlit and Plotly |
| `plots` | Matplotlib |
| `ml` | PyTorch and Transformers |
| `test` | Pytest and Matplotlib |
| `dev` | Pytest, Matplotlib, Mypy, Ruff, pre-commit, and type stubs |

## Quick start

### Analyze a mutation from an RCSB PDB identifier

```bash
pdbmi run \
  --pdb 6OIM \
  --chain A \
  --mutation T50A \
  --stability none \
  --conservation none \
  --output data/results/6OIM_T50A.json
```

### Analyze a local structure

```bash
pdbmi run \
  --structure path/to/structure.pdb \
  --chain A \
  --mutation A50V \
  --stability none \
  --conservation none \
  --output data/results/local_A50V.json
```

Use the author residue numbering present in the coordinate file. For a residue with an insertion code, use the `--insertion-code` option where supported. The FoldX stage rejects insertion-coded mutations rather than risk targeting the wrong residue.

## Command-line interface

Display the available commands:

```bash
pdbmi --help
```

Display the options for a run:

```bash
pdbmi run --help
```

Validate a saved report:

```bash
pdbmi validate data/results/6OIM_T50A.json
```

Reproduce deterministic offline fields from a report:

```bash
pdbmi reproduce data/results/6OIM_T50A.json
```

The research CLI also provides batch and research utilities. Use the installed version's command help to inspect available commands and parameters:

```bash
pdbmi train --help
pdbmi scan --help
```

## Streamlit application

The project includes a Streamlit interface for submitting a structure and mutation through a browser.

Start the application:

```bash
streamlit run app.py
```

The application is commonly available at:

```text
http://localhost:8501
```

For persistent deployment, mount the data directory so uploaded structures, downloaded structures, reports, and model caches are not lost when a container is removed.

Do not expose the application publicly without suitable authentication and network controls.

## Docker deployment

### Build the default image

```bash
docker build -t pdbmi-audit:local .
```

Run the CLI help:

```bash
docker run --rm pdbmi-audit:local pdbmi --help
```

Run the CLI against a local structure while keeping generated data on the host:

```bash
mkdir -p data

docker run --rm \
  -v "$PWD/data:/opt/pdb-mutant-impact-visualizer/data" \
  -v "$PWD/tests/fixtures:/fixtures:ro" \
  pdbmi-audit:local \
  pdbmi run \
    --structure /fixtures/tiny_test.pdb \
    --chain A \
    --mutation A50V \
    --output /opt/pdb-mutant-impact-visualizer/data/results/A50V.json
```

Run the Streamlit application:

```bash
docker run --rm \
  -p 8501:8501 \
  -v "$PWD/data:/opt/pdb-mutant-impact-visualizer/data" \
  pdbmi-audit:local
```

Open `http://localhost:8501` in a browser.

### Build the research image

The research image includes the application and optional ML/plotting dependencies:

```bash
docker build \
  --build-arg EXTRAS=app,ml,plots \
  -t pdbmi-research:local .
```

The validated research image uses CPU-only PyTorch. GPU execution is not verified.

The optional FoldX Compose override requires a real licensed installation directory. A placeholder directory must not be used for an analysis.

## Docker Compose

The base Compose file defines the Streamlit application and optional CLI and research services.

Start the application:

```bash
docker compose up --build app
```

Run a CLI command:

```bash
docker compose --profile cli run --rm cli \
  run --pdb 1AKI \
  --chain A \
  --mutation S50V \
  --output data/results/1AKI_S50V.json
```

Run the research service:

```bash
docker compose --profile research run --rm research \
  scan --pdb 1AKI \
  --chain A \
  --positions 50 \
  --esm-model facebook/esm2_t12_35M_UR50D
```

The Compose configuration mounts `./data` into the container for persistent structures, reports, and caches.

### Optional FoldX Compose override

Set `FOLDX_DIR` to the absolute path of a real, licensed FoldX installation directory:

```bash
FOLDX_DIR=/absolute/path/to/foldx \
docker compose \
  -f compose.yaml \
  -f compose.foldx.yaml \
  up --build app
```

The FoldX directory is mounted read-only at `/opt/foldx`. The executable path can be overridden with `FOLDX_CONTAINER_EXE` when the executable has a different name or location inside that directory.

---

## HPC and Apptainer deployment

The repository includes two Apptainer definition files and a Slurm batch template:

- `hpc/pdbmi.def` — default application image.
- `hpc/pdbmi-research.def` — research image with ML dependencies.
- `hpc/pdbmi.sbatch` — configurable Slurm batch template.

The SIF images and Docker archives are generated build artifacts. They are not stored in the repository and must be created in the deployment environment.

### Build the default Apptainer image

Build and export the Docker image:

```bash
mkdir -p hpc/build

docker build -t pdbmi-audit:local .
docker save -o hpc/build/pdbmi-audit.tar pdbmi-audit:local
```

Build the SIF image:

```bash
apptainer build \
  hpc/build/pdbmi-audit.sif \
  hpc/pdbmi.def
```

### Build the research Apptainer image

Build and export the research Docker image:

```bash
docker build \
  --build-arg EXTRAS=app,ml,plots \
  -t pdbmi-research:local .

docker save \
  -o hpc/build/pdbmi-research.tar \
  pdbmi-research:local
```

Build the research SIF image:

```bash
apptainer build \
  hpc/build/pdbmi-research.sif \
  hpc/pdbmi-research.def
```

### Check the images

```bash
apptainer exec hpc/build/pdbmi-audit.sif pdbmi --help
apptainer exec hpc/build/pdbmi-research.sif pdbmi --help
```

### Run an analysis with Apptainer

```bash
mkdir -p hpc/results

apptainer exec \
  --bind "$PWD:$PWD" \
  --pwd "$PWD" \
  hpc/build/pdbmi-audit.sif \
  pdbmi run \
    --structure "$PWD/tests/fixtures/tiny_test.pdb" \
    --chain A \
    --mutation A50V \
    --stability none \
    --conservation none \
    --output "$PWD/hpc/results/A50V.json" \
    --strict
```

Validate the report:

```bash
apptainer exec hpc/build/pdbmi-audit.sif \
  pdbmi validate hpc/results/A50V.json
```

### Slurm batch execution

The batch template is located at:

```text
hpc/pdbmi.sbatch
```

Example submission from a cluster login node:

```bash
mkdir -p hpc/results

PDBMI_SIF="$PWD/hpc/build/pdbmi-audit.sif" \
PDBMI_STRUCTURE="$PWD/data/input.pdb" \
PDBMI_CHAIN=A \
PDBMI_MUTATION=A50V \
PDBMI_STABILITY=none \
PDBMI_CONSERVATION=none \
PDBMI_DATA_DIR="$PWD/hpc/results" \
sbatch hpc/pdbmi.sbatch
```

The batch template supports these environment variables:

| Variable | Default | Purpose |
|---|---|---|
| `PDBMI_SIF` | `hpc/build/pdbmi-audit.sif` | Apptainer image path |
| `PDBMI_STRUCTURE` | `tests/fixtures/tiny_test.pdb` | Input structure |
| `PDBMI_CHAIN` | `A` | Chain identifier |
| `PDBMI_MUTATION` | `A50V` | Mutation |
| `PDBMI_STABILITY` | `none` | `none`, `dynamut2`, or `foldx` |
| `PDBMI_CONSERVATION` | `none` | `none` or `ebi` |
| `PDBMI_DATA_DIR` | `hpc/results` | Output and cache directory |

The batch script is a template. Adapt CPU, memory, time, partition, GPU, filesystem, and module settings to the target cluster. The SIF image and structure file must be accessible from the compute node. Confirm the cluster's container and network policies before enabling remote services.

**Validation boundary:** Default and research SIF images have been built and executed locally under WSL2. Local Apptainer report validation and deterministic reproduction have been checked. A job has not been submitted to a real Slurm cluster. GPU execution is also unverified.

## Reports and reproducibility

The pipeline writes a structured JSON report containing information such as:

- Mutation and structure identifiers.
- Structure SHA-256.
- Canonical configuration SHA-256.
- Dependency and environment information.
- Individual measurement outputs.
- Stage status, timing, and error information.
- Remote-service metadata when applicable.
- A reproduction command.

The structure hash identifies the exact coordinate file. The configuration hash identifies the analysis settings. These hashes serve different purposes.

The configuration hash excludes machine-specific temporary input paths and other non-canonical values. Remote service results are recorded with service metadata, but remote jobs are not rerun by the deterministic reproduction command because external databases and services can change.

The pipeline does not calculate a composite mutation-impact score. Independent measurements remain separate so they can be interpreted in the relevant scientific context.

## Testing and validation

The automated software checks were run in the Docker-based Python 3.12 development environment. The recorded validation snapshot is from **18 December 2026**.

| Check | Result |
|---|---|
| Automated regression suite | 125 passed, 1 deselected |
| Mypy | No issues in 25 source files |
| Ruff | All checks passed |
| DAG documentation test | 1 passed |
| Offline smoke test | Passed |
| Report validation | Passed |
| Deterministic reproduction | Passed |
| Docker build and CLI smoke test | Passed |
| Docker Compose | Base file and base plus FoldX override configuration validated |
| CLI and Streamlit parity | Matching measurements and configuration/structure hashes on the same test fixture |
| Live SIFTS mapping | Three residue-level examples passed |
| ESM-2 inference | Completed for 6OIM chain A T50A |
| DynaMut2 | Live service job completed for 6OIM chain A T50A |
| EMBL-EBI conservation | BLAST and Clustal Omega jobs completed for 6OIM chain A T50A |
| Apptainer | Default and research SIF images built and executed locally |
| Apptainer report checks | Report validation and deterministic reproduction passed |
| Slurm | Batch script syntax and local execution tested; real cluster submission not tested |

### Reproduced live ESM-2 and DynaMut2 example

For 6OIM, chain A, mutation T50A, the research image completed the ESM-2 and DynaMut2 stages.

- DynaMut2 service prediction: **-0.267 kcal/mol**.
- ESM-2 model: `facebook/esm2_t12_35M_UR50D`.
- ESM-2 masked-marginal LLR: **-1.779342**.
- ESM-2 input sequence length: 169 residues.

These values describe one tested input. They do not establish general predictive accuracy.

### Reproduced live conservation example

For the same mutation, the EMBL-EBI workflow completed BLAST and Clustal Omega jobs.

- UniProt accession: `P01116`.
- UniProt position: `50`.
- Wild-type residue: `T`.
- Homologues returned: `30`.
- Aligned sequences: `30`.
- Column coverage: `30`.
- Shannon entropy: `0.0` bits.

This result describes the returned homologous sequence set and alignment. It is not a ConSurf grade or pathogenicity score.

### Additional validation required

The following work remains separate from the completed software checks:

- Run FoldX using a real licensed production installation.
- Train and evaluate the ML model using a suitable real experimental dataset.
- Test GPU execution if GPU support is required.
- Submit and monitor a batch job on a real Slurm cluster.
- Evaluate biological performance on appropriate independent benchmarks.

The small PDB fixture used for software tests is not a biological benchmark.

## Scientific limitations

This software is not a clinical or experimentally validated mutation-effect predictor.

Important limitations include:

- The pipeline analyzes a supplied structure; it does not generally build and relax a mutant structure.
- Missing residues, alternate locations, model selection, ligands, waters, and biological assembly choices can affect measurements.
- The current mutation-analysis workflow is designed around PDB-format coordinate input; end-to-end mmCIF mutation analysis is not established by the validation snapshot.
- Distance-based contacts and hydrogen-bond candidates are geometric observations, not energetic calculations.
- B-factors are contextual metadata and should not be interpreted as mutation-induced flexibility.
- B-factor interpretation requires care for predicted structures, where the field may contain confidence values such as pLDDT.
- Conservation depends on residue mapping, homolog selection, sequence coverage, and alignment quality.
- ESM-2 evolutionary plausibility scores are not ΔΔG values or clinical predictions.
- ML performance is unknown until a suitable dataset is trained and evaluated using leakage-aware validation.
- Grouping only by PDB identifier does not guarantee homology-aware separation between training and test data.
- Remote services may change, become unavailable, apply rate limits, or return results that cannot be exactly reproduced later.
- A successful software run does not establish biological accuracy.
- FoldX is separately licensed and requires a user-provided installation.

For additional details, see:

- [`docs/scientific-methods.md`](docs/scientific-methods.md)
- [`docs/LIMITATIONS_AND_VALIDATION.md`](docs/LIMITATIONS_AND_VALIDATION.md)
- [`docs/RESEARCH_PROTOCOL.md`](docs/RESEARCH_PROTOCOL.md)

## Project structure

```text
PDB-Mutant-Impact-Visualizer/
├── pdb_mutant_impact_visualizer/
│   ├── commands.py
│   ├── config.py
│   ├── conservation.py
│   ├── dag.py
│   ├── pipeline.py
│   ├── stability.py
│   └── stages.py
├── tests/
│   └── fixtures/
├── docs/
│   ├── assets/
│   ├── ARCHITECTURE.md
│   ├── LIMITATIONS_AND_VALIDATION.md
│   ├── scientific-methods.md
│   ├── RESEARCH_PROTOCOL.md
│   └── RESULTS.md
├── hpc/
│   ├── pdbmi.def
│   ├── pdbmi-research.def
│   └── pdbmi.sbatch
├── compose.yaml
├── compose.foldx.yaml
├── Dockerfile
├── Makefile
├── README.md
├── pyproject.toml
└── LICENSE
```

Generated files such as Apptainer SIF images, Docker archives, model caches, temporary logs, and analysis results are local artifacts and are not required in source control.

## References

- RCSB Protein Data Bank: https://www.rcsb.org/
- RCSB PDB file download services: https://www.rcsb.org/docs/programmatic-access/file-download-services
- PDBe SIFTS mapping service: https://www.ebi.ac.uk/pdbe/coordinates/
- SIFTS documentation: https://www.ebi.ac.uk/pdbe/docs/sifts/
- UniProt: https://www.uniprot.org/
- EMBL-EBI Job Dispatcher: https://www.ebi.ac.uk/jdispatcher/
- ESM repository: https://github.com/facebookresearch/esm
- ESM-2 paper: https://doi.org/10.1126/science.ade2574
- DynaMut2: https://biosig.lab.uq.edu.au/dynamut2/
- FoldX: https://foldxsuite.crg.eu/
- Apptainer documentation: https://apptainer.org/docs/
- Slurm documentation: https://slurm.schedmd.com/

Additional project documentation:

- [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md)
- [`docs/scientific-methods.md`](docs/scientific-methods.md)
- [`docs/LIMITATIONS_AND_VALIDATION.md`](docs/LIMITATIONS_AND_VALIDATION.md)
- [`docs/RESEARCH_PROTOCOL.md`](docs/RESEARCH_PROTOCOL.md)
- [`docs/RESULTS.md`](docs/RESULTS.md)
- [`SECURITY.md`](SECURITY.md)

## License

The project code is distributed under the MIT License. See [`LICENSE`](LICENSE).

External services, model weights, datasets, and separately licensed software such as FoldX remain subject to their own terms and licences.
