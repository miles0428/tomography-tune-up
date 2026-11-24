#!/usr/bin/env python3
"""Link this repo's calibration payload into a ``qolab-start`` checkout.

The repo mirrors the layout of ``qolab-start/qualibration_graphs/superconducting``,
so deployment is a symlink per payload entry at the *same* relative path. Nothing
is copied and no file of ``qolab-start`` is modified: ``git status`` in
``qolab-start`` only shows untracked symlinks, which ``uninstall_from_qolab_start.py``
removes again.

Usage::

    python scripts/install_into_qolab_start.py --check --qolab-start /path/to/qolab-start
    python scripts/install_into_qolab_start.py --apply --qolab-start /path/to/qolab-start

``--qolab-start`` may be omitted when ``QOLAB_START`` (or ``QOLAB``) is exported.
There is deliberately no hardcoded default path.

Exit codes: ``0`` success / nothing to do, ``1`` refused (pre-flight conflict or
failed verification), ``2`` usage error.
"""

from __future__ import annotations

import argparse
import os
import sys
from dataclasses import dataclass
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]

#: Payload entries, relative to the repo root. They mirror
#: ``<qolab-start>/qualibration_graphs/superconducting/`` one to one.
PAYLOAD = (
    "qualibration_graphs/superconducting/calibrations/1Q_calibrations/20_tomography_prep.py",
    "qualibration_graphs/superconducting/calibrations/1Q_calibrations/21_tomography_analysis.py",
    "qualibration_graphs/superconducting/calibration_utils/tomography_common",
    "qualibration_graphs/superconducting/calibration_utils/tomography_prep",
    "qualibration_graphs/superconducting/calibration_utils/tomography_analysis",
)

CREATE = "create"
ALREADY = "already-linked"
CONFLICT = "CONFLICT"


@dataclass(frozen=True)
class LinkAction:
    """One planned symlink.

    Attributes:
        rel_path (str): Path of the entry relative to the repo root; identical
            on the ``qolab-start`` side.
        source (Path): Absolute path inside this repo.
        target (Path): Absolute path inside ``qolab-start``.
        status (str): One of ``CREATE``, ``ALREADY`` or ``CONFLICT``.
        detail (str): Human readable reason, empty when nothing is noteworthy.
    """

    rel_path: str
    source: Path
    target: Path
    status: str
    detail: str = ""


def resolve_qolab_start(explicit: str | None) -> Path:
    """Return the ``qolab-start`` root, from ``--qolab-start`` or the environment.

    Args:
        explicit (str | None): Value of the ``--qolab-start`` option.

    Returns:
        Path: Absolute, resolved path to a ``qolab-start`` checkout.

    Raises:
        SystemExit: If no path was given or the path is not a ``qolab-start``
            checkout (missing ``qualibration_graphs/superconducting``).
    """
    candidate = explicit or os.environ.get("QOLAB_START") or os.environ.get("QOLAB")
    if not candidate:
        raise SystemExit(
            "error: no qolab-start path. Pass --qolab-start /path/to/qolab-start "
            "or export QOLAB_START=/path/to/qolab-start."
        )
    root = Path(candidate).expanduser().resolve()
    if not root.is_dir():
        raise SystemExit(f"error: qolab-start path is not a directory: {root}")
    if not (root / "qualibration_graphs" / "superconducting").is_dir():
        raise SystemExit(
            f"error: {root} does not look like a qolab-start checkout "
            "(qualibration_graphs/superconducting is missing)."
        )
    return root


def _is_link_to_repo(target: Path, repo_root: Path) -> bool:
    """Return True when ``target`` is a symlink resolving inside ``repo_root``.

    Args:
        target (Path): Candidate path inside ``qolab-start``.
        repo_root (Path): Root of this repository.

    Returns:
        bool: True for a symlink whose resolved destination is inside the repo.
    """
    if not target.is_symlink():
        return False
    resolved = target.resolve(strict=False)
    repo = repo_root.resolve()
    return resolved == repo or repo in resolved.parents


def plan_links(repo_root: Path, qolab_start: Path) -> list[LinkAction]:
    """Build the plan without touching the filesystem.

    Args:
        repo_root (Path): Root of this repository.
        qolab_start (Path): Root of the ``qolab-start`` checkout.

    Returns:
        list[LinkAction]: One action per payload entry, in payload order.

    Raises:
        SystemExit: If a payload entry is missing from this repo.
    """
    actions: list[LinkAction] = []
    for rel_path in PAYLOAD:
        source = repo_root / rel_path
        target = qolab_start / rel_path
        if not source.exists():
            raise SystemExit(f"error: payload entry missing from this repo: {source}")
        if target.is_symlink():
            if _is_link_to_repo(target, repo_root):
                status, detail = ALREADY, f"-> {os.readlink(target)}"
            else:
                status = CONFLICT
                detail = f"symlink points elsewhere: {os.readlink(target)}"
        elif target.exists():
            status = CONFLICT
            detail = "a real file or directory already exists here (not ours)"
        else:
            status, detail = CREATE, ""
        actions.append(LinkAction(rel_path, source, target, status, detail))
    return actions


def print_plan(actions: list[LinkAction], mode: str) -> None:
    """Print the plan in a fixed-width, greppable form.

    Args:
        actions (list[LinkAction]): Plan to print.
        mode (str): ``check`` or ``apply``; only used in the heading.
    """
    print(f"plan ({mode}) for {len(actions)} payload entries:")
    width = max(len(a.rel_path) for a in actions)
    for action in actions:
        line = f"  [{action.status:<14}] {action.rel_path:<{width}}  {action.target}"
        if action.detail:
            line += f"  ({action.detail})"
        print(line)


def apply_links(actions: list[LinkAction]) -> int:
    """Create the planned symlinks and verify each one resolves to its source.

    Args:
        actions (list[LinkAction]): Plan without conflicts.

    Returns:
        int: ``0`` when every link was created or already correct and verifies,
            ``1`` otherwise.
    """
    created = 0
    for action in actions:
        if action.status != CREATE:
            continue
        action.target.parent.mkdir(parents=True, exist_ok=True)
        # Relative link: the pair of checkouts can be moved together.
        relative = os.path.relpath(action.source, start=action.target.parent)
        os.symlink(relative, action.target)
        created += 1
        print(f"  linked {action.target} -> {relative}")

    failures = 0
    for action in actions:
        got = action.target.resolve(strict=False) if action.target.is_symlink() else None
        if got != action.source.resolve():
            failures += 1
            print(f"  VERIFY FAILED {action.target} resolves to {got}, want {action.source}")
    print(f"created {created} link(s); {len(actions) - created} already in place; "
          f"{failures} verification failure(s)")
    return 1 if failures else 0


def main(argv: list[str] | None = None) -> int:
    """Entry point.

    Args:
        argv (list[str] | None): Argument vector, defaults to ``sys.argv[1:]``.

    Returns:
        int: Process exit code.
    """
    parser = argparse.ArgumentParser(
        description="Link this repo's nodes into a qolab-start checkout (same relative paths)."
    )
    parser.add_argument("--qolab-start", help="Path to the qolab-start checkout "
                        "(default: $QOLAB_START or $QOLAB).")
    parser.add_argument("--repo", default=str(REPO_ROOT),
                        help="Path to this repo (default: inferred from the script location).")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true", help="Only list what would be linked; writes nothing.")
    mode.add_argument("--apply", action="store_true", help="Create the symlinks.")
    args = parser.parse_args(argv)

    repo_root = Path(args.repo).expanduser().resolve()
    qolab_start = resolve_qolab_start(args.qolab_start)
    print(f"repo:        {repo_root}")
    print(f"qolab-start: {qolab_start}")

    actions = plan_links(repo_root, qolab_start)
    print_plan(actions, "check" if args.check else "apply")

    conflicts = [a for a in actions if a.status == CONFLICT]
    if conflicts:
        print(f"\nrefused: {len(conflicts)} target(s) exist and are not links to this repo. "
              "Nothing was changed. Move or delete them yourself, then re-run.")
        return 1
    if args.check:
        pending = sum(1 for a in actions if a.status == CREATE)
        print(f"\ncheck only: {pending} link(s) would be created, "
              f"{len(actions) - pending} already correct. Nothing was written.")
        return 0
    return apply_links(actions)


if __name__ == "__main__":
    sys.exit(main())
