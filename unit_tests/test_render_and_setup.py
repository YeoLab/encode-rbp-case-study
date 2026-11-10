"""Notebook creation, synthetic figure rendering, and installer isolation."""
import json
import runpy
import shutil
import sys
from pathlib import Path
from unittest.mock import Mock

import matplotlib as mpl
import matplotlib.pyplot as plt
import nbformat
import numpy as np
import pytest

from conftest import ROOT, U
import figure
import build_notebooks as B
import colab_setup as S


def test_workflow_figure_writes_formats_and_restores_style(tmp_path, locus, knockdown, monkeypatch):
    line = np.linspace(0.0001, 0.0002, 1400)
    maps = [dict(label=label, means={s: line * scale for s, scale in zip(U.SETS, [1.2, 0.8, 1])},
                 band=(line * 0.9, line * 1.1), traces={"exon13": line, "exon24nt": line[::-1]})
            for label in ["K562", "HepG2"]]
    before = dict(mpl.rcParams)
    saved = []
    close = plt.close
    monkeypatch.setattr(plt, "close", lambda f: saved.append(f) if hasattr(f, "axes") else close(f))
    out = tmp_path / "workflow"
    try:
        assert figure.draw_figure(locus, knockdown, maps, out, "synthetic fixtures") == str(out) + ".png"
        assert dict(mpl.rcParams) == before
        assert out.with_suffix(".png").read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
        assert out.with_suffix(".pdf").read_bytes().startswith(b"%PDF")
        texts = [text.get_text() for ax in saved[0].axes for text in ax.texts] + [text.get_text() for text in saved[0].texts]
        assert set("abcde").issubset(texts)
        assert any("synthetic fixtures" in text for text in texts)
        assert any("PICALM-1" in text for text in texts)
        assert len(saved[0].axes) == 22
    finally:
        for f in saved: close(f)


def test_standalone_redraw_uses_bundled_small_inputs(tmp_path, monkeypatch):
    src = ROOT / "data_and_code" / "picalm"
    for name in ["picalm.json", "picalm_locus.json"]: shutil.copyfile(src / name, tmp_path / name)
    monkeypatch.chdir(tmp_path);monkeypatch.setenv("MAP_DIR", str(src / "maps_stranded"))
    monkeypatch.setenv("MAP_NOTE", "offline redraw")
    with plt.rc_context():
        try:
            ns = runpy.run_path(str(src / "make_fig.py"))
            assert (tmp_path / "CS3_PICALM_QKI_draft.pdf").read_bytes().startswith(b"%PDF")
            assert (tmp_path / "CS3_PICALM_QKI_draft.png").stat().st_size > 10000
            assert ns["picalm_trace"]("QKI_K562_5007", "QKI_HepG2", "rep1", "exon13").shape == (1400,)
            assert any("offline redraw" in text.get_text() for text in ns["fig"].texts)
        finally: plt.close("all")


def test_psi_chart_groups_conditions(knockdown):
    fig = U.plot_psi(knockdown)
    try:
        assert len(fig.axes) == 2
        assert all(len(ax.patches) == 4 for ax in fig.axes)
        assert [p.get_height() for p in fig.axes[0].patches] == pytest.approx([0.35, 0.65, 0.35, 0.65])
    finally: plt.close(fig)


def test_notebook_builder_embeds_screenshots_and_compiles_cells(tmp_path):
    B.build(tmp_path)
    assert {p.name for p in tmp_path.glob("*.ipynb")} == set(B.TITLES.values())
    attachments = 0
    for key, name in B.TITLES.items():
        nb = nbformat.read(tmp_path / name, as_version=4);nbformat.validate(nb)
        assert nb.metadata.kernelspec.name == "python3"
        setup = nb.cells[2].source
        assert "colab_setup.setup" in setup
        assert (", rmats=True" in setup) == (key in ["05_differential_splicing", "00_colab_run_all"])
        for i, cell in enumerate(nb.cells):
            if cell.cell_type == "code": compile(cell.source, f"{key}:{i}", "exec")
            for attachment in cell.get("attachments", {}).values():
                attachments += 1
                assert attachment.get("image/jpeg") or attachment.get("image/png")
    assert attachments >= 8
    assert B.shot("s.png", "description") == ("shot", "s.png", "description")


def test_colab_installers_pin_core_and_reuse_success_marker(tmp_path, monkeypatch):
    monkeypatch.setattr(S, "TOOLS", tmp_path / "tools")
    shell = Mock();monkeypatch.setattr(S, "_sh", shell)
    versions = S._core_versions()
    assert set(versions) == set(S.CORE) and all(versions.values())
    S.install_tools(dry_run=True)
    assert not (S.TOOLS / ".done").exists()
    assert (S.TOOLS / "constraints.txt").read_text() == "".join(f"{p}=={v}\n" for p, v in versions.items())
    assert shell.call_count == 4 and all(call.args[1] is True for call in shell.call_args_list)
    S.install_tools();assert (S.TOOLS / ".done").read_text() == "ok\n"
    before = shell.call_count;S.install_tools();assert shell.call_count == before


def test_shell_helper_dry_run_never_executes(monkeypatch):
    command = Mock();monkeypatch.setattr(S.subprocess, "run", command)
    S._sh("echo offline", dry_run=True);command.assert_not_called()
    S._sh("echo offline");command.assert_called_once_with("echo offline", shell=True, check=True)


def test_rmats_installer_sets_command_and_reuses_environment(tmp_path, monkeypatch):
    monkeypatch.setattr(S, "TOOLS", tmp_path / "tools");monkeypatch.setattr(S, "RMATS_ENV", tmp_path / "rmats")
    shell = Mock();monkeypatch.setattr(S, "_sh", shell);monkeypatch.setenv("RMATS_CMD", "old")
    S.install_rmats(dry_run=True)
    assert shell.call_count == 2 and "rmats=4.3.0" in shell.call_args.args[0]
    assert str(S.RMATS_ENV / "bin" / "python") in S.os.environ["RMATS_CMD"]
    script = S.RMATS_ENV / "bin" / "rmats.py";script.parent.mkdir(parents=True);script.touch()
    S.install_rmats();assert shell.call_count == 2


@pytest.mark.parametrize("lite", [True, False])
def test_colab_setup_redirects_outputs_and_preserves_workflow(tmp_path, monkeypatch, lite):
    workflow = tmp_path / "workflow";workflow.mkdir();(workflow / "workflow_utils.py").touch()
    (workflow / "lite_data").mkdir();(workflow / "lite_data" / "MANIFEST.tsv").touch()
    monkeypatch.chdir(tmp_path);monkeypatch.setattr(sys, "path", list(sys.path))
    for key in ["CS3_LITE", "CS3_LITE_DIR", "CASE_STUDY_ROOT", "CASE_STUDY_DATA", "PATH"]:
        monkeypatch.setenv(key, S.os.environ.get(key, ""))
    tools = Mock();rmats = Mock();limit = Mock()
    monkeypatch.setattr(S, "install_tools", tools);monkeypatch.setattr(S, "install_rmats", rmats)
    monkeypatch.setattr(S.resource, "getrlimit", lambda *a: (256, 20000));monkeypatch.setattr(S.resource, "setrlimit", limit)
    output = tmp_path / "output"
    S.setup(workflow, lite=lite, data_on_drive=True, rmats=True, output_folder=output, dry_run=True)
    suffix = "_lite" if lite else ""
    assert Path(S.os.environ["CASE_STUDY_ROOT"]) == output / ("colab_output" + suffix)
    assert Path(S.os.environ["CASE_STUDY_DATA"]) == output / ("colab_data" + suffix)
    assert (S.os.environ.get("CS3_LITE") == "1") is lite
    limit.assert_called_once_with(S.resource.RLIMIT_NOFILE, (10240, 20000))
    tools.assert_called_once_with(True);rmats.assert_called_once_with(dry_run=True)


def test_colab_setup_rejects_missing_workflow(tmp_path):
    with pytest.raises(AssertionError, match="workflow_utils.py not found"): S.setup(tmp_path, dry_run=True)
