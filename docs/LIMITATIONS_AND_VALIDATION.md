# Limitations and validation status

Read this before presenting results. Stating these plainly is a strength in a methods review.

## What this software is not
- Not a validated pathogenicity or clinical tool.
- Not a new ΔΔG predictor with proven accuracy. The ridge model is a transparent baseline; its accuracy is whatever your grouped-CV report shows on your dataset.
- Does not generate or relax a mutant structure (FoldX `BuildModel` does this internally; the structure is not exposed here).
- Single-point substitutions in the first model of a PDB-format file; no mmCIF, no multi-mutants, no insertions/deletions.

## Known scientific limits
- **Contacts** are distance-based candidates (no hydrogens, angles or energies).
- **SASA** is computed on the supplied chains only (no crystal-contact neighbours, no ligands).
- **Charge** model is approximate (His neutral); **B-factors** are context-dependent and not a mutation-induced-dynamics measure.
- **ESM-2 LLR** measures evolutionary plausibility in sequence context, not stability. Residues missing from the coordinates are absent from the sequence the model sees (reported as a warning). Sequences > 1022 residues are cropped around the site.
- **Conservation entropy** depends on the homolog set BLAST returns (no e-value cutoff, no sequence weighting).
- **AlphaFold models**: B-factor columns hold pLDDT; the tool does not yet detect this, so B-factor outputs are not meaningful for such files.
- **Dataset leakage**: grouping by PDB ID is *not* homology-aware. For publishable numbers use sequence-cluster IDs (≤ 25–30 % identity) in the `group` column.

## Validation status

| Item | Status |
|---|---|
| Automated regression suite | 125 passed, 1 deselected in the Docker-based development environment (18 December 2026). |
| DAG, configuration, contacts, feature extraction, research workflows and FoldX integration | Covered by automated tests; FoldX execution itself was tested with simulated executables, not a licensed production binary. |
| Biopython parsing, SASA, neighbors and descriptors | Covered by automated fixture-based tests. CLI and Streamlit produced matching measurements for `tiny_test.pdb`; this is a software fixture, not a biological benchmark. |
| Live SIFTS XML mapping | Three examples passed: 2AA3 chain D residue 73A → Q4PRK9:55; 1CBS chain A residue 116 → P29373:117; 1TUP chain A residue 94 → P04637:94. This does not establish coverage of every PDB entry. |
| Type checking and lint | Mypy passed on 25 source files; Ruff passed. |
| Docker and Compose | Docker build, CLI smoke test, base Compose and base plus FoldX override configuration validated. |
| External backend validation | Live DynaMut2, EMBL-EBI BLAST/Clustal Omega conservation, and ESM-2 inference completed for 6OIM chain A T50A in the local Apptainer research image. Licensed FoldX production execution remains unverified. |
| HPC / Apptainer | Default and research Apptainer SIF images were built and executed locally under WSL2. Real Slurm cluster submission and GPU execution remain unverified. |
| Scientific accuracy of the ML layer | Unknown until trained and evaluated on a suitable real dataset (`docs/RESEARCH_PROTOCOL.md`). |

## Roadmap (not implemented)
mmCIF input; AlphaFold pLDDT detection; UniProt feature annotations; known-variant lookup (ClinVar/gnomAD); BLAST e-value cutoff + sequence weighting; mutant-structure overlay; resumable remote jobs; Zenodo/PyPI release automation.
