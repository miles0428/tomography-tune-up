#!/usr/bin/env python3
"""Remove the symlinks that ``install_into_qolab_start.py`` created.

Only symlinks that resolve *inside* this repo are removed. A real file, a
directory, or a symlink pointing anywhere else is reported and left untouched.

Usage::

    python scripts/uninstall_from_qolab_start.py --check --qolab-start /path/to/qolab-start
    python scripts/uninstall_from_qolab_start.py --apply --qolab-start /path/to/qolab-start

``--qolab-start`` may be omitted when ``QOLAB_START`` (or ``QOLAB``) is exported.

Exit codes: ``0`` success / nothing to do, ``1`` refused (a payload path is
occupied by something that is not ours) — note that "not ours" is skipped
rather than fatal, so ``1`` is only returned when ``--apply`` itself fails,
``2`` usage error.
"""

from __future__ import annotations

import argparse
import os
import sys
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from install_into_qolab_start import (  # noqa: E402  (needs the path fix above)
    PAYLOAD,
    REPO_ROOT,
    _is_link_to_repo,
    resolve_qolab_start,
)

REMOVE = "remove"
SKIP = "skip"
ABSENT = "absent"


@dataclass(frozen=True)
class UnlinkAction:
    """One candidate path inside ``qolab-start``.

    Attributes:
        rel_path (str): Path of the entry relative to the repo root.
        target (Path): Absolute path inside ``qolab-start``.
        status (str): ``REMOVE`` (ours), ``SKIP`` (foreign) or ``ABSENT``.
        detail (str): Link destination or the reason it is skipped.
    """

    rel_path: str
    target: Path
    status: str
    detail: str = ""


def plan_unlinks(repo_root: Path, qolab_start: Path) -> list[UnlinkAction]:
    """Build the removal plan without touching the filesystem.

    Args:
        repo_root (Path): Root of this repository.
        qolab_start (Path): Root of the ``qolab-start`` checkout.

    Returns:
        list[UnlinkAction]: One action per payload entry, in payload order.
    """
    actions: list[UnlinkAction] = []
    for rel_path in PAYLOAD:
        target = qolab_start / rel_path
        if target.is_symlink():
            if _is_link_to_repo(target, repo_root):
                actions.append(UnlinkAction(rel_path, target, REMOVE, os.readlink(target)))
            else:
                actions.append(UnlinkAction(rel_path, target, SKIP,
                                            f"symlink points elsewhere: {os.readlink(target)}"))
        elif target.exists():
            actions.append(UnlinkAction(rel_path, target, SKIP,
                                        "real file or directory, never ours"))
        else:
            actions.append(UnlinkAction(rel_path, target, ABSENT))
    return actions


def main(argv: list[str] | None = None) -> int:
    """Entry point.

    Args:
        argv (list[str] | None): Argument vector, defaults to ``sys.argv[1:]``.

    Returns:
        int: Process exit code.
    """
    parser = argparse.ArgumentParser(
        description="Remove only the symlinks into this repo from a qolab-start checkout."
    )
    parser.add_argument("--qolab-start", help="Path to the qolab-start checkout "
                        "(default: $QOLAB_START or $QOLAB).")
    parser.add_argument("--repo", default=str(REPO_ROOT),
                        help="Path to this repo (default: inferred from the script location).")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true", help="Only list what would be removed.")
    mode.add_argument("--apply", action="store_true", help="Remove the symlinks.")
    args = parser.parse_args(argv)

    repo_root = Path(args.repo).expanduser().resolve()
    qolab_start = resolve_qolab_start(args.qolab_start)
    print(f"repo:        {repo_root}")
    print(f"qolab-start: {qolab_start}")

    actions = plan_unlinks(repo_root, qolab_start)
    width = max(len(a.rel_path) for a in actions)
    print(f"plan ({'check' if args.check else 'apply'}) for {len(actions)} payload entries:")
    for action in actions:
        line = f"  [{action.status:<6}] {action.rel_path:<{width}}  {action.target}"
        if action.detail:
            line += f"  ({action.detail})"
        print(line)

    removable = [a for a in actions if a.status == REMOVE]
    if args.check:
        print(f"\ncheck only: {len(removable)} link(s) would be removed, "
              f"{len(actions) - len(removable)} left alone. Nothing was written.")
        return 0

    failures = 0
    for action in removable:
        try:
            action.target.unlink()
        except OSError as exc:  # pragma: no cover - permission problems only
            failures += 1
            print(f"  FAILED to remove {action.target}: {exc}")
            continue
        print(f"  removed {action.target}")
    print(f"removed {len(removable) - failures} link(s); "
          f"{len(actions) - len(removable)} left alone; {failures} failure(s)")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
