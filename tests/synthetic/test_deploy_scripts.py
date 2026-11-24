"""Tests for the deployment scripts (``scripts/install_into_qolab_start.py`` and
``scripts/uninstall_from_qolab_start.py``).

Every test runs against a throw-away ``qolab-start`` tree under ``tmp_path``; the
real checkout is never touched, and nothing here imports ``qm``/``quam`` or
qualibrate. The payload list is imported from the installer instead of being
copied, so a new entry cannot silently escape these tests.

The five properties pinned here are the ones a careless installer breaks:
``--check`` writes nothing, ``--apply`` produces links that resolve into *this*
repo, re-running is idempotent, a foreign file or link is refused without being
modified, and ``uninstall`` removes only our links.
"""

from __future__ import annotations

import hashlib
import os
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SCRIPTS = REPO / "scripts"
INSTALL = SCRIPTS / "install_into_qolab_start.py"
UNINSTALL = SCRIPTS / "uninstall_from_qolab_start.py"

sys.path.insert(0, str(SCRIPTS))
from install_into_qolab_start import PAYLOAD  # noqa: E402

SUPERCONDUCTING = "qualibration_graphs/superconducting"
UPSTREAM_FILE = f"{SUPERCONDUCTING}/calibrations/1Q_calibrations/04b_power_rabi.py"
UPSTREAM_MODULE = f"{SUPERCONDUCTING}/calibration_utils/iq_blobs/analysis.py"
UPSTREAM_JSON = "Tutorials/quam_state_example.json"


def _fake_qolab_start(root: Path) -> Path:
    """Create a minimal but structurally faithful ``qolab-start`` tree.

    Args:
        root (Path): Directory to build the fake checkout in.

    Returns:
        Path: The fake checkout root.
    """
    qolab = root / "qolab-start"
    for rel, text in (
        (UPSTREAM_FILE, "# upstream node\n"),
        (UPSTREAM_MODULE, "# upstream analysis\n"),
        (UPSTREAM_JSON, '{"__class__": "_default"}\n'),
    ):
        path = qolab / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    # The two target directories must already exist upstream.
    (qolab / SUPERCONDUCTING / "calibrations" / "1Q_calibrations").mkdir(parents=True, exist_ok=True)
    (qolab / SUPERCONDUCTING / "calibration_utils").mkdir(parents=True, exist_ok=True)
    return qolab


def _snapshot(root: Path) -> dict[str, tuple[str, int, int, str]]:
    """Describe every entry under ``root`` well enough to detect any write.

    Args:
        root (Path): Directory to snapshot.

    Returns:
        dict[str, tuple[str, int, int, str]]: ``rel_path -> (kind, mtime_ns,
            size, sha256-or-link-destination)``.
    """
    entries: dict[str, tuple[str, int, int, str]] = {}
    for path in sorted(root.rglob("*")):
        stat = path.lstat()
        rel = str(path.relative_to(root))
        if path.is_symlink():
            entries[rel] = ("symlink", stat.st_mtime_ns, 0, os.readlink(path))
        elif path.is_dir():
            entries[rel] = ("dir", stat.st_mtime_ns, 0, "")
        else:
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            entries[rel] = ("file", stat.st_mtime_ns, stat.st_size, digest)
    return entries


def _run(script: Path, qolab: Path, mode: str, extra: tuple[str, ...] = ()) -> subprocess.CompletedProcess[str]:
    """Run a deployment script as the lab and CI would run it.

    Args:
        script (Path): Installer or uninstaller.
        qolab (Path): Fake ``qolab-start`` root.
        mode (str): ``--check`` or ``--apply``.
        extra (tuple[str, ...]): Additional arguments.

    Returns:
        subprocess.CompletedProcess[str]: Finished process.
    """
    env = dict(os.environ)
    env.pop("QOLAB_START", None)
    env.pop("QOLAB", None)
    return subprocess.run(
        [sys.executable, str(script), mode, "--qolab-start", str(qolab), "--repo", str(REPO), *extra],
        capture_output=True,
        text=True,
        env=env,
        cwd=str(REPO),
    )


@pytest.mark.parametrize("script", [INSTALL, UNINSTALL], ids=["install", "uninstall"])
def test_check_writes_nothing(tmp_path: Path, script: Path) -> None:
    """``--check`` must leave every entry (content, size, mtime) untouched."""
    qolab = _fake_qolab_start(tmp_path)
    before = _snapshot(qolab)

    result = _run(script, qolab, "--check")

    assert result.returncode == 0, result.stdout + result.stderr
    assert "check only" in result.stdout
    assert _snapshot(qolab) == before


def test_check_lists_the_payload_that_apply_then_creates(tmp_path: Path) -> None:
    """``--check`` names exactly the entries ``--apply`` links."""
    qolab = _fake_qolab_start(tmp_path)
    check = _run(INSTALL, qolab, "--check")
    assert check.returncode == 0, check.stdout + check.stderr
    for rel_path in PAYLOAD:
        assert rel_path in check.stdout
    assert not any((qolab / rel).is_symlink() for rel in PAYLOAD)

    apply = _run(INSTALL, qolab, "--apply")
    assert apply.returncode == 0, apply.stdout + apply.stderr
    for rel_path in PAYLOAD:
        assert (qolab / rel_path).is_symlink()


def test_apply_links_resolve_into_this_repo(tmp_path: Path) -> None:
    """Every created link resolves to the matching path of this repo, and the
    link itself is relative so both checkouts can be moved together."""
    qolab = _fake_qolab_start(tmp_path)

    result = _run(INSTALL, qolab, "--apply")

    assert result.returncode == 0, result.stdout + result.stderr
    assert "0 verification failure(s)" in result.stdout
    for rel_path in PAYLOAD:
        target = qolab / rel_path
        assert target.is_symlink(), rel_path
        assert target.resolve() == (REPO / rel_path).resolve(), rel_path
        assert not os.path.isabs(os.readlink(target)), rel_path


def test_apply_is_idempotent(tmp_path: Path) -> None:
    """A second ``--apply`` reports success and does not recreate the links."""
    qolab = _fake_qolab_start(tmp_path)
    assert _run(INSTALL, qolab, "--apply").returncode == 0
    first = {rel: (qolab / rel).lstat().st_mtime_ns for rel in PAYLOAD}

    second = _run(INSTALL, qolab, "--apply")

    assert second.returncode == 0, second.stdout + second.stderr
    assert "created 0 link(s)" in second.stdout
    for rel_path in PAYLOAD:
        target = qolab / rel_path
        assert target.is_symlink()
        assert target.resolve() == (REPO / rel_path).resolve()
        assert target.lstat().st_mtime_ns == first[rel_path]
    assert len([p for p in qolab.rglob("*") if p.is_symlink()]) == len(PAYLOAD)


def test_refuses_foreign_target_and_changes_nothing(tmp_path: Path) -> None:
    """A real file or a symlink that is not ours aborts the whole apply."""
    qolab = _fake_qolab_start(tmp_path)
    occupied = qolab / PAYLOAD[0]
    occupied.write_text("upstream owns this name\n", encoding="utf-8")
    foreign_rel = PAYLOAD[2]
    (qolab / foreign_rel).parent.mkdir(parents=True, exist_ok=True)
    foreign_target = qolab / UPSTREAM_MODULE
    os.symlink(os.path.relpath(foreign_target, start=(qolab / foreign_rel).parent),
               qolab / foreign_rel)
    before = _snapshot(qolab)

    check = _run(INSTALL, qolab, "--check")
    result = _run(INSTALL, qolab, "--apply")

    assert check.returncode == 1, check.stdout + check.stderr
    assert result.returncode == 1, result.stdout + result.stderr
    assert "refused" in result.stdout
    assert str(occupied) in result.stdout
    assert _snapshot(qolab) == before
    assert occupied.read_text(encoding="utf-8") == "upstream owns this name\n"
    assert (qolab / foreign_rel).resolve() == foreign_target.resolve()
    # The refusal is atomic: nothing else was linked either.
    assert not (qolab / PAYLOAD[1]).exists()


def test_uninstall_removes_only_our_links(tmp_path: Path) -> None:
    """Foreign entries survive an uninstall; only links into this repo go."""
    qolab = _fake_qolab_start(tmp_path)
    assert _run(INSTALL, qolab, "--apply").returncode == 0
    foreign_rel = f"{SUPERCONDUCTING}/calibration_utils/foreign_pkg"
    foreign_dir = qolab / foreign_rel
    foreign_dir.mkdir(parents=True)
    (foreign_dir / "module.py").write_text("# someone else's\n", encoding="utf-8")
    kept_rel = f"{SUPERCONDUCTING}/calibration_utils/kept_link"
    os.symlink(os.path.relpath(qolab / UPSTREAM_MODULE, start=(qolab / kept_rel).parent),
               qolab / kept_rel)

    check = _run(UNINSTALL, qolab, "--check")
    assert check.returncode == 0, check.stdout + check.stderr
    assert all((qolab / rel).is_symlink() for rel in PAYLOAD), "--check removed something"

    result = _run(UNINSTALL, qolab, "--apply")

    assert result.returncode == 0, result.stdout + result.stderr
    for rel_path in PAYLOAD:
        assert not (qolab / rel_path).is_symlink(), rel_path
        assert not (qolab / rel_path).exists(), rel_path
    assert (qolab / foreign_rel / "module.py").read_text(encoding="utf-8") == "# someone else's\n"
    assert (qolab / kept_rel).resolve() == (qolab / UPSTREAM_MODULE).resolve()
    assert (qolab / UPSTREAM_FILE).is_file()
    assert (qolab / UPSTREAM_MODULE).is_file()


def test_missing_qolab_start_path_is_an_error(tmp_path: Path) -> None:
    """No hardcoded fallback: without the option or the environment variable the
    script refuses instead of guessing a path."""
    env = {k: v for k, v in os.environ.items() if k not in {"QOLAB_START", "QOLAB"}}
    result = subprocess.run(
        [sys.executable, str(INSTALL), "--check"],
        capture_output=True,
        text=True,
        env=env,
        cwd=str(tmp_path),
    )
    assert result.returncode != 0
    assert "qolab-start" in (result.stdout + result.stderr)
