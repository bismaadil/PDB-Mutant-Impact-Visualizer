
from pathlib import Path

import pytest

from pdb_mutant_impact_visualizer.models import Mutation
from pdb_mutant_impact_visualizer.stability import DYNAMUT2_URL, StabilityError, _parse_foldx_difference, _write_mutation_file, predict_dynamut2, predict_foldx


def test_foldx_mutation_syntax(tmp_path):
    path = _write_mutation_file(tmp_path, "A", Mutation.parse("S50V"))
    assert path.read_text() == "SA50V;\n"


def test_foldx_difference_parser_reads_named_energy_column(tmp_path):
    path = tmp_path / "Dif_test.fxout"
    path.write_text("banner\nPdb\ttotal energy\tvdw\nmutant\t1.25\t.4\n")
    assert _parse_foldx_difference(path) == 1.25


def test_foldx_difference_parser_rejects_malformed_file(tmp_path):
    path = tmp_path / "bad.fxout"
    path.write_text("not a FoldX output\n")
    with pytest.raises(StabilityError, match="header"):
        _parse_foldx_difference(path)


def test_missing_foldx_executable_is_clear(fixture_path, tmp_path):
    with pytest.raises(StabilityError, match="not found"):
        predict_foldx(tmp_path / "missing-foldx", fixture_path, "A", Mutation.parse("A50V"))


class FakeResponse:
    def __init__(self, payload):
        self.payload = payload

    def raise_for_status(self):
        pass

    def json(self):
        return self.payload


class FakeDynaMutSession:
    def post(self, *args, **kwargs):
        assert args[0] == DYNAMUT2_URL
        assert kwargs["data"] == {"mutation": "A50V", "chain": "A"}
        assert "pdb_file" in kwargs["files"]
        return FakeResponse({"job_id": "test-job-42"})

    def get(self, *args, **kwargs):
        assert args[0] == DYNAMUT2_URL
        assert kwargs["data"] == {"job_id": "test-job-42"}
        assert "params" not in kwargs
        return FakeResponse({"prediction": "0.82", "results_page": "https://example.invalid/job/42"})



def test_dynamut2_uses_verified_uq_endpoint():
    assert DYNAMUT2_URL == (
        "https://biosig.lab.uq.edu.au/dynamut2/api/prediction_single"
    )

def test_dynamut_returns_service_result_and_provenance(fixture_path):
    result = predict_dynamut2(fixture_path, "A", Mutation.parse("A50V"), session=FakeDynaMutSession())
    assert result["ddg_kcal_per_mol"] == 0.82
    assert result["job_id"] == "test-job-42"
    assert result["results_url"].endswith("42")


def test_foldx_rejects_insertion_code_mutations(fixture_path, tmp_path):
    with pytest.raises(StabilityError, match="cannot represent PDB insertion codes"):
        predict_foldx(
            tmp_path / "foldx",
            fixture_path,
            "A",
            Mutation.parse("A50V"),
            insertion_code="A",
        )

    assert not (tmp_path / "foldx-runs").exists()




@pytest.mark.parametrize(
    "difference_suffix",
    ["_BM", ""],
    ids=["foldx-modern-output", "foldx-legacy-output"],
)
def test_foldx_accepts_modern_and_legacy_difference_files(
    fixture_path, tmp_path, difference_suffix
):
    executable = tmp_path / "fake-foldx"

    executable.write_text(
        """#!/bin/sh
case "$*" in
  *RepairPDB*)
    cp input_structure.pdb input_structure_Repair.pdb
    ;;
  *BuildModel*)
    printf 'Pdb\\ttotal energy\\tvdw\\nmutant\\t1.25\\t.4\\n' > "Dif_input_structure_Repair"""
        + difference_suffix
        + """.fxout"
    ;;
esac
exit 0
"""
    )
    executable.chmod(0o755)

    result = predict_foldx(
        executable,
        fixture_path,
        "A",
        Mutation.parse("A50V"),
        work_root=tmp_path / "foldx-runs",
    )

    assert result["ddg_kcal_per_mol"] == 1.25
    assert Path(result["output_file"]).name == (
        f"Dif_input_structure_Repair{difference_suffix}.fxout"
    )


@pytest.mark.parametrize("include_rotabase", [True, False])
def test_foldx_copies_optional_rotabase(
    fixture_path, tmp_path, include_rotabase
):
    install = tmp_path / "foldx-install"
    install.mkdir()
    executable = install / "fake-foldx"

    if include_rotabase:
        (install / "rotabase.txt").write_text("FAKE ROTABASE\n")

    executable.write_text("""#!/bin/sh
if [ -f rotabase.txt ]; then touch rotabase_seen; fi
case "$*" in
  *RepairPDB*) cp input_structure.pdb input_structure_Repair.pdb ;;
  *BuildModel*)
    printf 'Pdb\\ttotal energy\\tvdw\\nmutant\\t1.25\\t.4\\n' > Dif_input_structure_Repair_BM.fxout
    ;;
esac
exit 0
""")
    executable.chmod(0o755)

    result = predict_foldx(
        executable,
        fixture_path,
        "A",
        Mutation.parse("A50V"),
        work_root=tmp_path / "runs",
    )

    run_dir = Path(result["work_directory"])

    assert (run_dir / "rotabase.txt").is_file() is include_rotabase
    assert (run_dir / "rotabase_seen").is_file() is include_rotabase
    assert result["ddg_kcal_per_mol"] == 1.25
