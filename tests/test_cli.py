import json

from click.testing import CliRunner

from cli import main
from pdb_mutant_impact_visualizer import commands


def test_cli_runs_local_pipeline_and_writes_complete_json(fixture_path, tmp_path):
    output = tmp_path / "result.json"
    result = CliRunner().invoke(main, [
        "--structure", str(fixture_path), "--chain", "A", "--mutation", "A50V",
        "--stability", "none", "--conservation", "none", "--output", str(output),
    ])
    assert result.exit_code == 0, result.output
    assert "Structure SHA-256:" in result.output
    payload = json.loads(output.read_text())
    assert payload["mutation"] == "A50V"
    assert payload["dependency_versions"]["python"]
    assert payload["dependency_versions"]["biopython"]
    assert payload["stability"] is None
    assert payload["conservation"] is None
    assert payload["software"]["version"]


def test_cli_rejects_mutation_format_without_traceback(fixture_path):
    result = CliRunner().invoke(main, ["--structure", str(fixture_path), "--chain", "A", "--mutation", "bad"])
    assert result.exit_code != 0
    assert "Traceback" not in result.output

def test_cli_uses_foldx_environment_fallback(
    fixture_path, monkeypatch
):
    captured = {}

    def fake_run_pipeline(config, strict=False):
        captured["config"] = config
        return object()

    monkeypatch.setattr(commands, "run_pipeline", fake_run_pipeline)
    monkeypatch.setattr(commands, "render_text", lambda result: "mocked")

    result = CliRunner().invoke(
        main,
        [
            "--structure", str(fixture_path),
            "--chain", "A",
            "--mutation", "A50V",
            "--stability", "foldx",
        ],
        env={"FOLDX_EXE": "/opt/foldx/foldx"},
    )

    assert result.exit_code == 0, result.output
    assert captured["config"].foldx_executable == "/opt/foldx/foldx"


def test_cli_config_file_foldx_path_precedes_environment(
    fixture_path, tmp_path, monkeypatch
):
    config_file = tmp_path / "run.json"
    config_file.write_text(json.dumps({
        "structure_path": str(fixture_path),
        "chain": "A",
        "mutation": "A50V",
        "stability_backend": "foldx",
        "foldx_executable": "/config/foldx",
    }))

    captured = {}

    def fake_run_pipeline(config, strict=False):
        captured["config"] = config
        return object()

    monkeypatch.setattr(commands, "run_pipeline", fake_run_pipeline)
    monkeypatch.setattr(commands, "render_text", lambda result: "mocked")

    result = CliRunner().invoke(
        main,
        ["--config", str(config_file)],
        env={"FOLDX_EXE": "/environment/foldx"},
    )

    assert result.exit_code == 0, result.output
    assert captured["config"].foldx_executable == "/config/foldx"


def test_cli_foldx_option_precedes_config_and_environment(
    fixture_path, tmp_path, monkeypatch
):
    config_file = tmp_path / "run.json"
    config_file.write_text(json.dumps({
        "structure_path": str(fixture_path),
        "chain": "A",
        "mutation": "A50V",
        "stability_backend": "foldx",
        "foldx_executable": "/config/foldx",
    }))

    explicit_executable = tmp_path / "explicit-foldx"
    explicit_executable.write_text("fake executable")

    captured = {}

    def fake_run_pipeline(config, strict=False):
        captured["config"] = config
        return object()

    monkeypatch.setattr(commands, "run_pipeline", fake_run_pipeline)
    monkeypatch.setattr(commands, "render_text", lambda result: "mocked")

    result = CliRunner().invoke(
        main,
        [
            "--config", str(config_file),
            "--foldx-exe", str(explicit_executable),
        ],
        env={"FOLDX_EXE": "/environment/foldx"},
    )

    assert result.exit_code == 0, result.output
    assert captured["config"].foldx_executable == str(explicit_executable)
