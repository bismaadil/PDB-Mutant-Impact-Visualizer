import json

import pytest

from pdb_mutant_impact_visualizer.config import RunConfig


def cfg(**kw):
    base = dict(chain="A", mutation="S50V", pdb_id="1aki")
    base.update(kw)
    return RunConfig(**base).validate()


def test_validation_normalises_and_rejects():
    assert cfg().pdb_id == "1AKI"
    with pytest.raises(ValueError, match="exactly one"):
        cfg(structure_path="x.pdb")
    with pytest.raises(ValueError, match="valid contact email"):
        cfg(conservation_backend="ebi")
    with pytest.raises(ValueError, match="FoldX"):
        cfg(stability_backend="foldx")
    with pytest.raises(ValueError, match="greater than zero"):
        cfg(neighbor_cutoff=0)


def test_hash_is_stable_and_ignores_email_and_paths():
    a = cfg(conservation_backend="ebi", email="a@b.org", output_root="/tmp/x")
    b = cfg(conservation_backend="ebi", email="other@c.org", output_root="/elsewhere")
    assert a.sha256() == b.sha256()
    assert "email" not in a.public_dict() and a.public_dict()["email_provided"] is True
    assert cfg(neighbor_cutoff=8.0).sha256() != cfg().sha256()


def test_load_json_with_override_and_unknown_field(tmp_path):
    path = tmp_path / "run.json"
    path.write_text(json.dumps({"chain": "A", "mutation": "S50V", "pdb_id": "1AKI"}))
    assert RunConfig.from_file(path, neighbor_cutoff=7.5).neighbor_cutoff == 7.5
    path.write_text(json.dumps({"chain": "A", "mutation": "S50V", "typo_field": 1}))
    with pytest.raises(ValueError, match="Unknown"):
        RunConfig.from_file(path)

@pytest.mark.parametrize(
    "mapping",
    [
        {"uniprot_accession": "P12345"},
        {"uniprot_position": 105},
    ],
)
def test_validation_rejects_partial_uniprot_mapping(mapping):
    with pytest.raises(ValueError, match="must be supplied together"):
        cfg(
            conservation_backend="ebi",
            email="test@example.com",
            **mapping,
        )


@pytest.mark.parametrize("position", [0, -1, 1.5, True])
def test_validation_rejects_invalid_uniprot_positions(position):
    with pytest.raises(ValueError, match="positive 1-based integer"):
        cfg(
            conservation_backend="ebi",
            email="test@example.com",
            uniprot_accession="P12345",
            uniprot_position=position,
        )


def test_validation_accepts_complete_manual_uniprot_mapping():
    config = cfg(
        conservation_backend="ebi",
        email="test@example.com",
        uniprot_accession=" P12345 ",
        uniprot_position=105,
    )

    assert config.uniprot_accession == "P12345"
    assert config.uniprot_position == 105


def test_validation_requires_manual_mapping_for_uploaded_structure():
    config = RunConfig(
        chain="A",
        mutation="A50V",
        structure_path="uploaded.pdb",
        conservation_backend="ebi",
        email="test@example.com",
        uniprot_accession="P12345",
        uniprot_position=50,
    ).validate()

    assert config.uniprot_accession == "P12345"
    assert config.uniprot_position == 50


def test_hash_ignores_local_structure_filename():
    from pdb_mutant_impact_visualizer.config import RunConfig

    cli_config = RunConfig(
        chain="A",
        mutation="A50V",
        structure_path="/workspace/tests/fixtures/tiny_test.pdb",
    )

    browser_config = RunConfig(
        chain="A",
        mutation="A50V",
        structure_path="/tmp/tmp_random_upload_123.pdb",
        source_name="tiny_test.pdb",
    )

    # Filenames remain available in the public report manifest.
    assert cli_config.public_dict()["structure_path"] == "tiny_test.pdb"
    assert browser_config.public_dict()["structure_path"] == "tiny_test.pdb"
    assert browser_config.public_dict()["structure_path"] == cli_config.public_dict()["structure_path"]

    # Temporary local paths must not change the analysis configuration hash.
    assert cli_config.sha256() == browser_config.sha256()
