"""Replay-safe provenance helpers shared by the two tomography nodes.

A ``load_data_id`` replay never runs ``create_qua_program``, so every quantity
that the acquisition used as an input must come back from ``node.results``.
Two such quantities are handled here:

* the readout confusion matrix used by ``analyse_data``.  The matrix that is in
  the machine *now* is not necessarily the matrix the run used (07_iq_blobs may
  have rewritten it), so the recorded matrix wins and the machine is only a last
  resort.  Every qubit gets a tier label so the log and the results say where
  the numbers came from.
* the amplitude the write-back multiplies.  Reading it from the machine on a
  replay multiplies an already-corrected amplitude a second time, so the value
  recorded at acquisition time wins.

The module is QUAM-free on purpose: the machine is only reached through the
``read_machine`` callable the node passes in.
"""

from __future__ import annotations

from typing import Any, Callable, Dict, Iterable, Mapping, Optional, Tuple

import numpy as np

#: Fields of one confusion entry, in the order used by the analysis chain.
CONFUSION_FIELDS: Tuple[str, str, str, str] = ("g_g", "g_e", "e_g", "e_e")
#: Tier labels written next to every confusion entry.
TIER_RESULTS = "results"
TIER_NAMESPACE = "namespace"
TIER_MACHINE = "machine"
TIER_MISSING = "missing"


def confusion_from_results(
    recorded: Optional[Mapping[str, Any]],
) -> Tuple[Dict[str, Optional[Tuple[float, float, float, float]]], Dict[str, str]]:
    """Rebuild the confusion mapping stored in ``node.results["confusion"]``.

    Args:
        recorded: ``node.results["confusion"]`` as written by an earlier run,
            i.e. mapping qubit name -> mapping with ``g_g``, ``g_e``, ``e_g``,
            ``e_e`` and ``source``.

    Returns:
        Tuple[dict, dict]: qubit name -> ``(g_g, g_e, e_g, e_e)`` or ``None``,
        and qubit name -> the provenance string stored at acquisition time.
        A recorded ``None`` is kept as ``None``: the run decided the matrix was
        unusable, and a replay must not silently upgrade that decision.
    """
    confusion: Dict[str, Optional[Tuple[float, float, float, float]]] = {}
    notes: Dict[str, str] = {}
    for name, entry in (recorded or {}).items():
        if not isinstance(entry, Mapping):
            confusion[name] = None
            notes[name] = f"recorded entry is not a mapping: {entry!r}"
            continue
        values = [entry.get(field) for field in CONFUSION_FIELDS]
        note = entry.get("source") or "recorded at acquisition"
        if any(value is None for value in values):
            confusion[name] = None
            notes[name] = note if all(value is None for value in values) else (
                f"recorded entry is incomplete: {values}"
            )
            continue
        try:
            numeric = [float(value) for value in values]
        except (TypeError, ValueError):
            confusion[name] = None
            notes[name] = f"recorded entry is not numeric: {values}"
            continue
        if not all(np.isfinite(numeric)):
            confusion[name] = None
            notes[name] = f"recorded entry is not finite: {values}"
            continue
        confusion[name] = (numeric[0], numeric[1], numeric[2], numeric[3])
        notes[name] = note
    return confusion, notes


def resolve_confusion(
    qubit_names: Iterable[str],
    recorded: Optional[Mapping[str, Any]],
    namespace_confusion: Optional[Mapping[str, Any]],
    namespace_notes: Optional[Mapping[str, str]],
    read_machine: Callable[[], Tuple[Mapping[str, Any], Mapping[str, str]]],
    log_callable: Callable[..., None],
) -> Tuple[
    Dict[str, Optional[Tuple[float, float, float, float]]],
    Dict[str, str],
    Dict[str, str],
]:
    """Resolve the confusion elements per qubit, recording which tier answered.

    Tiers, in order: ``results`` (what the run used), ``namespace`` (read by
    ``create_qua_program`` in this process), ``machine`` (read now).  The
    machine is contacted once, and only for qubits the first two tiers cannot
    answer, so a replay never touches it when the results are complete.

    Args:
        qubit_names: Names of the qubits under analysis.
        recorded: ``node.results["confusion"]`` of the run, or ``None``.
        namespace_confusion: ``node.namespace.get("confusion")``, or ``None``.
        namespace_notes: ``node.namespace.get("confusion_note")``, or ``None``.
        read_machine: Callable returning ``(confusion, notes)`` from the machine.
        log_callable: Callable accepting ``(message, level=...)``.

    Returns:
        Tuple[dict, dict, dict]: confusion mapping, provenance notes and the
        tier per qubit.  A qubit no tier can answer maps to ``None`` with tier
        ``"missing"``; the acceptance step then reports it as failed instead of
        correcting with a default matrix.
    """
    from_results, notes = confusion_from_results(recorded)
    from_namespace = dict(namespace_confusion or {})
    namespace_notes = dict(namespace_notes or {})

    confusion: Dict[str, Optional[Tuple[float, float, float, float]]] = {}
    tiers: Dict[str, str] = {}
    machine_cache: Optional[Tuple[Mapping[str, Any], Mapping[str, str]]] = None

    for name in qubit_names:
        if name in from_results:
            confusion[name] = from_results[name]
            tiers[name] = TIER_RESULTS
            continue
        if name in from_namespace:
            confusion[name] = from_namespace[name]
            tiers[name] = TIER_NAMESPACE
            notes[name] = namespace_notes.get(name) or "read by create_qua_program"
            continue
        if machine_cache is None:
            machine_cache = read_machine()
        machine_confusion, machine_notes = machine_cache
        confusion[name] = machine_confusion.get(name)
        if confusion[name] is None:
            # No tier could answer: the label must say so. Writing "machine"
            # here would claim a source that has no value and would keep the
            # ``missing`` list below permanently empty (dead code).
            tiers[name] = TIER_MISSING
            notes[name] = machine_notes.get(name) or (
                "unavailable: no confusion matrix in results, namespace or machine state"
            )
            log_callable(
                f"[{name}] no confusion matrix in results, namespace or machine state; "
                "the qubit will be reported as failed",
                level="warning",
            )
        else:
            tiers[name] = TIER_MACHINE
            notes[name] = machine_notes.get(name) or "machine state (no provenance note)"

    missing = [name for name, tier in tiers.items() if tier == TIER_MISSING]
    if missing:
        log_callable(f"confusion matrix missing for {missing}", level="warning")
    return confusion, notes, tiers


def resolve_amplitude_before(
    recorded_map: Optional[Mapping[str, Any]],
    recorded_result: Any,
    qubit_name: str,
    machine_value: float,
) -> Tuple[float, str]:
    """Return the amplitude to multiply, preferring the value recorded at acquisition.

    The write-back is multiplicative, so on a replay the machine already holds
    the corrected amplitude.  Re-reading it there would apply the factor twice
    (0.25 -> 0.2375 -> 0.225625 for c* = 0.95); the recorded value is the only
    idempotent choice.

    Args:
        recorded_map: ``node.results["amplitude_before"]`` (mapping qubit name ->
            amplitude recorded by ``create_qua_program`` of the original run).
        recorded_result: ``results["fit"][qubit]["amplitude_before"]`` of a
            previous write-back, used when the mapping is absent (legacy results).
        qubit_name: Qubit whose amplitude is being written back.
        machine_value: ``float(operation.amplitude)`` as read now.

    Returns:
        Tuple[float, str]: the amplitude and the tier that supplied it
        (``results``, ``fit`` or ``machine``).
    """
    candidates = (
        ("results", (recorded_map or {}).get(qubit_name) if isinstance(recorded_map, Mapping) else None),
        ("fit", recorded_result),
    )
    for label, candidate in candidates:
        if candidate is None:
            continue
        try:
            value = float(candidate)
        except (TypeError, ValueError):
            continue
        if np.isfinite(value):
            return value, label
    return float(machine_value), TIER_MACHINE


__all__ = [
    "CONFUSION_FIELDS",
    "TIER_MACHINE",
    "TIER_MISSING",
    "TIER_NAMESPACE",
    "TIER_RESULTS",
    "confusion_from_results",
    "resolve_amplitude_before",
    "resolve_confusion",
]
