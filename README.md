# PDB Mutant Impact Visualizer

I worked on this project to build, audit, and improve a reproducible workflow for examining the structural and sequence-level context of single amino-acid substitutions in proteins.

The tool brings together independent measurements from a protein structure, amino-acid substitution properties, sequence conservation, and optional research backends. My main focus has been to make the workflow transparent: each measurement is reported separately, unavailable results are not replaced with invented values, and the report records enough provenance to help reproduce an analysis.

> **Important:** This software is a research and educational tool. It is not a clinically validated pathogenicity classifier, a diagnostic tool, or a validated predictor of mutation effects.

---

## Table of contents

- [Project overview](#project-overview)
- [What I implemented and improved](#what-i-implemented-and-improved)
- [Analysis workflow](#analysis-workflow)
- [Measurements and methods](#measurements-and-methods)
- [Optional research backends](#optional-research-backends)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Command-line usage](#command-line-usage)
- [Streamlit application](#streamlit-application)
- [Docker deployment](#docker-deployment)
- [HPC and Apptainer deployment](#hpc-and-apptainer-deployment)
- [Reports and reproducibility](#reports-and-reproducibility)
- [Testing and validation](#testing-and-validation)
- [Scientific limitations](#scientific-limitations)
- [Project structure](#project-structure)
- [References](#references)
- [License](#license)

---

## Project overview

I designed this project around a simple question:

**What structural and sequence-level information can help describe a single amino-acid substitution in a protein?**

For a selected mutation, the pipeline can:

1. Obtain a protein structure from a local PDB file or the RCSB Protein Data Bank.
2. Parse the structure and validate the requested residue and substitution.
3. Calculate local structural measurements around the mutation site.
4. Calculate amino-acid substitution descriptors.
5. Optionally run sequence conservation analysis.
6. Optionally calculate an ESM-2 masked-marginal score.
7. Optionally request a stability estimate from DynaMut2 or run FoldX when separately installed.
8. Save a structured JSON report with stage status and provenance.

The pipeline is organized as a directed acyclic graph (DAG). This makes dependencies and execution order explicit and allows optional stages to be skipped or to fail without automatically discarding independent measurements.

## What I implemented and improved

During my development and audit work, I focused on the following areas:

- **Residue-aware PDB-to-UniProt mapping:** I replaced arithmetic residue-number assumptions with residue-level SIFTS XML mapping. The mapping accounts for author residue numbering and insertion codes and rejects ambiguous mappings.
- **Conservation workflow:** I connected residue mapping with UniProt sequence verification, sequence search, multiple sequence alignment, and amino-acid frequency/entropy summaries.
- **Stability integration:** I improved FoldX output-file handling, insertion-code safety, executable configuration, and optional `rotabase.txt` handling. I also exercised the DynaMut2 remote workflow.
- **ESM-2 integration:** I built and tested a separate research container with the optional machine-learning dependencies and ran an actual ESM-2 inference.
- **Reproducibility:** I improved configuration hashing and local-input provenance so temporary upload paths do not incorrectly change the canonical analysis configuration.
- **CLI and Streamlit consistency:** I checked that the command-line and browser workflows report matching measurements for the same test structure.
- **Container deployment:** I built separate default and research Docker images and converted both to Apptainer SIF images.
- **Testing and code quality:** I ran automated tests, type checking, linting, Docker smoke tests, and report validation.

These improvements are documented as software and workflow work. They do not, by themselves, establish biological predictive accuracy.

## Analysis workflow

The main workflow contains 13 stages:

| Stage | Purpose |
|---|---|
| `fetch_structure` | Obtain or load the input structure |
| `parse_structure` | Parse the coordinate file |
| `validate_mutation` | Check the requested chain, residue, wild type, and mutation |
| `conservation` | Optional sequence conservation workflow |
| `contacts` | Calculate local contact and interaction candidates |
| `language_model` | Optional ESM-2 inference |
| `local_geometry` | Calculate local structural geometry |
| `solvent_accessibility` | Calculate solvent-accessible surface area |
| `stability` | Optional DynaMut2 or FoldX analysis |
| `structure_warnings` | Record relevant structure-quality warnings |
| `substitution` | Calculate amino-acid substitution descriptors |
| `ml_predict` | Optional trained-model prediction |
| `assemble` | Assemble the final report |

The exact stages executed depend on the selected options. A stage marked `disabled` was not requested or was not configured. A stage marked `failed` was requested but did not complete successfully. These statuses are not interchangeable.

## Measurements and methods

### Local structure

The local structural analysis includes measurements such as:

- Nearby residues within a defined distance.
- Site and protein B-factor summaries.
- Side-chain contact candidates.
- Geometric hydrogen-bond candidates.
- Salt-bridge candidates.
- Disulfide and interface-residue indicators.
- Solvent-accessible surface area (SASA) and relative SASA.

These are structural observations. For example, a distance-based hydrogen-bond candidate is not proof of an energetically favorable or experimentally confirmed hydrogen bond.

### Amino-acid substitution descriptors

The pipeline reports independent descriptors, including:

- BLOSUM62 substitution score.
- Hydropathy change.
- Approximate side-chain volume change.
- Approximate charge change.

These descriptors summarize amino-acid properties and do not replace structural or experimental analysis.

### Sequence conservation

The conservation workflow uses SIFTS residue-level mapping to connect a PDB residue with a UniProt position. It can then use sequence-search and alignment services to estimate observed amino-acid frequencies and Shannon entropy at the aligned position.

The reported entropy depends on the homologues returned and the alignment. It is not a ConSurf grade or a pathogenicity score.

### ESM-2

The optional ESM-2 workflow calculates a masked-marginal log-likelihood (LLR) score for the wild-type and mutant amino acids in sequence context.

The score is an evolutionary plausibility measure. It is not a ΔΔG value, a clinical classification, or a validated functional prediction.

### Stability

The pipeline supports optional stability backends:

- **DynaMut2:** a remote prediction service.
- **FoldX:** a separately licensed program that must be installed and configured by the user.

The sign convention differs between backends and is recorded in the report. Results from different backends should not be compared without checking their documented conventions and methods.

---

## Optional research backends

Optional services and model weights are not silently enabled.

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

The first run may need to download model weights. Keep the model cache in persistent storage if you use containers.

### DynaMut2

DynaMut2 sends the submitted structure and mutation information to an external service. Do not use this backend for data that you are not permitted to share with that service.

Example:

```bash
pdbmi run \
  --pdb 6OIM \
  --chain A \
  --mutation T50A \
  --stability dynamut2
```

### EMBL-EBI conservation

The EBI workflow uses remote sequence-search and alignment services and requires a contact email.

Example:

```bash
pdbmi run \
  --pdb 6OIM \
  --chain A \
  --mutation T50A \
  --conservation ebi \
  --email you@example.org
```

### FoldX

FoldX is licensed separately and is not bundled with this project. I added support for configuring the executable through `--foldx-exe`, the run configuration, or the `FOLDX_EXE` environment variable.

Keep the licensed executable and supporting files such as `rotabase.txt` outside source control. Follow the FoldX licence and installation instructions.

### Machine-learning prediction

The `ml_predict` stage requires a trained model and suitable labelled data. I have not claimed predictive performance without a real experimental dataset and an appropriate evaluation design.

For research evaluation, use protein- or sequence-cluster-aware splits to reduce data leakage. Grouping only by PDB ID is not necessarily homology-aware.

---

## Installation

### Requirements

- Python 3.12 is the recommended runtime.
- A local PDB coordinate file or a four-character RCSB PDB identifier.
- Git, if cloning the repository.
- Docker is optional but recommended for a consistent environment.

Clone the repository:

```bash
git clone https://github.com/bismaadil/PDB-Mutant-Impact-Visualizer.git
cd PDB-Mutant-Impact-Visualizer
```

Create and activate a virtual environment:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
```

Install the base project:

```bash
python -m pip install --upgrade pip
python -m pip install -e .
```

For development and testing:

```bash
python -m pip install -e ".[dev]"
```

For the Streamlit application and ESM-2 dependencies:

```bash
python -m pip install -e ".[app,ml]"
```

If your project configuration defines these extras separately, install the extras required for your intended workflow.

## Quick start

Run a mutation analysis using a PDB identifier:

```bash
pdbmi run \
  --pdb 6OIM \
  --chain A \
  --mutation T50A \
  --stability none \
  --conservation none \
  --output data/results/6OIM_T50A.json
```

For a local structure:

```bash
pdbmi run \
  --structure path/to/structure.pdb \
  --chain A \
  --mutation A50V \
  --stability none \
  --conservation none \
  --output data/results/local_A50V.json
```

Use the author residue numbering present in the coordinate file. If the residue has an insertion code, provide it using `--insertion-code`.

## Command-line usage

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

The exact options available depend on the installed project version. Use the command help from the image or environment that you are running.

## Streamlit application

The project includes a Streamlit interface for submitting a structure and mutation through a browser.

Start it with:

```bash
streamlit run app.py
```

The application is commonly available at:

```text
http://localhost:8501
```

For a persistent deployment, mount the data directory so uploaded structures, downloaded structures, reports, and model caches are not lost when the container is removed.

## Docker deployment

Build the default image:

```bash
docker build -t pdbmi-audit:local .
```

Run the CLI help:

```bash
docker run --rm pdbmi-audit:local pdbmi --help
```

Run the Streamlit application:

```bash
docker run --rm \
  -p 8501:8501 \
  -v "$PWD/data:/opt/pdb-mutant-impact-visualizer/data" \
  pdbmi-audit:local
```

Build the research image with the application and ML extras:

```bash
docker build \
  --build-arg EXTRAS=app,ml \
  -t pdbmi-research:local .
```

The research image used in my validation contains CPU-only PyTorch. GPU execution has not been verified.

The optional FoldX Compose override requires a real licensed installation directory. Do not use a placeholder directory to run an analysis.

## HPC and Apptainer deployment

I built and tested two Apptainer images locally under WSL2:

- `hpc/build/pdbmi-audit.sif` — default application image.
- `hpc/build/pdbmi-research.sif` — research image with ML dependencies.

Build the default SIF image from the Docker archive:

```bash
docker build -t pdbmi-audit:local .
docker save -o hpc/build/pdbmi-audit.tar pdbmi-audit:local
apptainer build hpc/build/pdbmi-audit.sif hpc/pdbmi.def
```

Build the research SIF image:

```bash
docker build --build-arg EXTRAS=app,ml -t pdbmi-research:local .
docker save -o hpc/build/pdbmi-research.tar pdbmi-research:local
apptainer build hpc/build/pdbmi-research.sif hpc/pdbmi-research.def
```

Check an image:

```bash
apptainer exec hpc/build/pdbmi-audit.sif pdbmi --help
apptainer exec hpc/build/pdbmi-research.sif pdbmi --help
```

A Slurm batch template is provided at:

```text
hpc/pdbmi.sbatch
```

Example submission from a cluster login node:

```bash
mkdir -p hpc/results

PDBMI_STRUCTURE="$PWD/data/input.pdb" \
PDBMI_CHAIN=A \
PDBMI_MUTATION=A50V \
PDBMI_DATA_DIR="$PWD/hpc/results" \
sbatch hpc/pdbmi.sbatch
```

The batch script is a template. Adapt CPU, memory, time, partition, GPU, filesystem, and module settings to the target cluster. The structure file and SIF image must be accessible from the compute node.

**Validation boundary:** I tested Docker-to-SIF conversion, local Apptainer execution, report validation, deterministic reproduction, and local batch-script execution. I did not submit a job to a real Slurm cluster. The WSL environment did not provide a Slurm scheduler. GPU execution is also unverified.

## Reports and reproducibility

The pipeline writes a JSON report containing information such as:

- Mutation and structure identifiers.
- Structure SHA-256.
- Canonical configuration SHA-256.
- Dependency and environment information.
- Individual measurement outputs.
- Stage status, timing, and error information.
- Remote-service metadata when applicable.
- A reproduction command.

The structure hash identifies the coordinate file. The configuration hash identifies the analysis settings. They serve different purposes.

The pipeline does not calculate a composite mutation-impact score. Independent measurements remain separate so that users can interpret them according to their own scientific context.

## Testing and validation

I ran the automated software checks in the Docker-based development environment. The recorded validation snapshot on 18 December 2026 was:

| Check | Result |
|---|---|
| Automated regression suite | 125 passed, 1 deselected |
| Mypy | No issues in 25 source files |
| Ruff | All checks passed |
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

### Live ESM-2 and DynaMut2 example

For 6OIM chain A T50A, the research image completed the ESM-2 and DynaMut2 stages.

- DynaMut2 returned a service prediction of **-0.267 kcal/mol**.
- ESM-2 model: `facebook/esm2_t12_35M_UR50D`.
- ESM-2 masked-marginal LLR: **-1.779342**.
- The ESM-2 input sequence length was 169 residues.

These are outputs from one tested input, not evidence of general predictive accuracy.

### Live conservation example

For the same mutation, the EBI workflow completed BLAST and Clustal Omega jobs.

- UniProt accession: `P01116`.
- UniProt position: `50`.
- Wild-type residue: `T`.
- Homologues returned: `30`.
- Aligned sequences: `30`.
- Column coverage: `30`.
- Shannon entropy: `0.0` bits.

This describes the returned homologous sequence set and alignment. It is not a ConSurf grade or pathogenicity score.

### Remaining validation work

The following work remains separate:

- Run FoldX using a real licensed production installation.
- Train and evaluate the ML model using a suitable real experimental dataset.
- Test GPU execution if GPU support is required.
- Submit and monitor the batch job on a real Slurm cluster.

The small PDB fixture used for software tests is not a biological benchmark.

## Scientific limitations

I do not present this tool as a clinical or experimentally validated predictor.

Important limitations include:

- The pipeline analyzes a supplied structure; it does not generally build and relax a mutant structure.
- Missing residues, alternate locations, model selection, ligands, waters, and biological assembly choices can affect measurements.
- Distance-based contacts and hydrogen-bond candidates are geometric observations, not energetic calculations.
- B-factors are contextual metadata and should not be interpreted as mutation-induced flexibility.
- Conservation depends on residue mapping, homolog selection, sequence coverage, and alignment quality.
- ESM-2 evolutionary plausibility scores are not ΔΔG values or clinical predictions.
- ML performance is unknown until a suitable dataset is trained and evaluated using leakage-aware validation.
- Remote services may change, become unavailable, or return results that cannot be exactly reproduced later.
- A successful software run does not establish biological accuracy.

## Project structure

The main repository contains:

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
├── docs/
├── hpc/
│   ├── build/
│   ├── pdbmi.def
│   ├── pdbmi-research.def
│   └── pdbmi.sbatch
├── compose.yaml
├── compose.foldx.yaml
├── Dockerfile
├── README.md
├── pyproject.toml
└── LICENSE
```

The exact files may change as the project develops.

## References

- RCSB Protein Data Bank: https://www.rcsb.org/
- SIFTS: https://www.ebi.ac.uk/pdbe/docs/sifts/
- UniProt: https://www.uniprot.org/
- EMBL-EBI Job Dispatcher: https://www.ebi.ac.uk/jdispatcher/
- ESM repository: https://github.com/facebookresearch/esm
- ESM-2 paper: https://doi.org/10.1126/science.ade2574
- DynaMut2: https://biosig.lab.uq.edu.au/dynamut2/
- FoldX: https://foldxsuite.crg.eu/
- Apptainer documentation: https://apptainer.org/docs/
- Slurm documentation: https://slurm.schedmd.com/

Please also consult the project documentation in `docs/`, especially:

- `docs/ARCHITECTURE.md`
- `docs/scientific-methods.md`
- `docs/LIMITATIONS_AND_VALIDATION.md`
- `docs/RESEARCH_PROTOCOL.md`
- `docs/RESULTS.md`

## License

The project code is distributed under the MIT License. See [`LICENSE`](LICENSE).

External services, model weights, datasets, and separately licensed software such as FoldX remain subject to their own terms and licences.
