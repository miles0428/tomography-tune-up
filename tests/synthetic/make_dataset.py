"""Synthetic per-shot datasets for the PHY763 tomography nodes (no hardware).

The generator does NOT reuse the node formulas: every expectation value is
computed from explicit 2x2 unitaries acting on kets,

    <X> = 2 Re(a* b),  <Y> = 2 Im(a* b),  <Z> = |a|^2 - |b|^2

and the Y lines are obtained by actually appending the Rx(+pi/2) projector and
reading Z (BLUEPRINT rule (7)).  The closed forms (3)-(6) and (17) are then
checked against this independent construction, so a mistake in either side shows
up as a mismatch instead of being copied twice.

Readout model (BLUEPRINT section 2, formula (15) context):

    E_meas = (1 - g_e - e_g) E_true + (e_g - g_e)
    p1     = (1 - E_meas) / 2
    shots ~ Bernoulli(p1)

Symbols
-------
delta_y : prep angle error at c = 1, in rad; delta_y = (pi/2)(c (1 + eps_y) - 1)
delta_x : pi-pulse angle error, in rad
k       : true gain of the analysis pulse; ideal a k = 1
g_e     : P(read e | prepared g)   (false positive)
e_g     : P(read g | prepared e)   (false negative)
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Tuple

import numpy as np
import xarray as xr

KET0 = np.array([1.0, 0.0], dtype=complex)
PAULI_X = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
PAULI_Y = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex)
PAULI_Z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)


def ry(angle: float) -> np.ndarray:
    """Return ``R_y(angle) = exp(-i angle Y / 2)``."""
    return np.array(
        [
            [np.cos(angle / 2), -np.sin(angle / 2)],
            [np.sin(angle / 2), np.cos(angle / 2)],
        ],
        dtype=complex,
    )


def rx(angle: float) -> np.ndarray:
    """Return ``R_x(angle) = exp(-i angle X / 2)``."""
    return np.array(
        [
            [np.cos(angle / 2), -1.0j * np.sin(angle / 2)],
            [-1.0j * np.sin(angle / 2), np.cos(angle / 2)],
        ],
        dtype=complex,
    )


def expect(ket: np.ndarray, operator: np.ndarray) -> float:
    """Return ``<ket|operator|ket>``."""
    return float(np.real(np.conj(ket) @ operator @ ket))


@dataclass(frozen=True)
class Injection:
    """A single synthetic scenario."""

    delta_y: float = 0.0
    """Prep angle error at c = 1 (rad)."""
    delta_x: float = 0.0
    """Pi-pulse angle error (rad)."""
    g_e: float = 0.0
    """False positive rate P(read e | prepared g)."""
    e_g: float = 0.0
    """False negative rate P(read g | prepared e)."""
    n_shots: int = 500
    """Shots per state per sweep point."""
    seed: int = 0
    """Seed of the Bernoulli draw."""

    @property
    def eps_y(self) -> float:
        """Intrinsic prep fractional error such that delta_y = (pi/2) eps_y at c = 1."""
        return 2.0 * self.delta_y / np.pi

    def confusion(self) -> Tuple[float, float, float, float]:
        """Return ``(g_g, g_e, e_g, e_e)`` of the injected readout."""
        return (1.0 - self.g_e, self.g_e, self.e_g, 1.0 - self.e_g)


# --------------------------------------------------------------------------- #
# Node A physics
# --------------------------------------------------------------------------- #
def prep_angle(c: float, injection: Injection) -> float:
    """Return the realised prep angle ``pi/2 + delta_y`` at amplitude factor ``c``."""
    return np.pi / 2 + (np.pi / 2) * (c * (1.0 + injection.eps_y) - 1.0)


def prep_lines(c: float, injection: Injection) -> Dict[str, float]:
    """Return the true ``L1..L4`` of node A at amplitude factor ``c``.

    The two prepared states are built with explicit unitaries in the BLUEPRINT
    order: ``|psi_2> = R_y(pi/2 + delta_y) R_x(pi + delta_x)|0>``, i.e. the pi
    pulse is played BEFORE the preparation pulse.

    Args:
        c: Prep amplitude factor.
        injection: Scenario.

    Returns:
        Dict[str, float]: ``{"L1", "L2", "L3", "L4"}``.
    """
    theta = prep_angle(c, injection)
    psi_1 = ry(theta) @ KET0
    psi_2 = ry(theta) @ rx(np.pi + injection.delta_x) @ KET0
    projector = rx(np.pi / 2)
    return {
        "L1": expect(psi_1, PAULI_Z),
        "L2": expect(psi_2, PAULI_Z),
        "L3": expect(projector @ psi_1, PAULI_Z),
        "L4": expect(projector @ psi_2, PAULI_Z),
    }


def closed_form_lines(c: float, injection: Injection) -> Dict[str, float]:
    """Return the frozen closed forms (3)-(6) at amplitude factor ``c``.

    Args:
        c: Prep amplitude factor.
        injection: Scenario.

    Returns:
        Dict[str, float]: ``{"L1", "L2", "L3", "L4"}`` from the closed forms.
    """
    delta_y = (np.pi / 2) * (c * (1.0 + injection.eps_y) - 1.0)
    return {
        "L1": -np.sin(delta_y),
        "L2": +np.sin(delta_y) * np.cos(injection.delta_x),
        "L3": 0.0,
        "L4": +np.sin(injection.delta_x),
    }


# --------------------------------------------------------------------------- #
# Node B physics
# --------------------------------------------------------------------------- #
def analysis_branches(a: float, injection: Injection, k: float) -> Tuple[float, float]:
    """Return the true ``(E_plus, E_minus)`` of node B at amplitude factor ``a``.

    Args:
        a: Analysis amplitude factor.
        injection: Scenario (``delta_y`` and ``delta_x`` are used).
        k: True gain of the analysis pulse.

    Returns:
        Tuple[float, float]: ``<Z>`` of the plus and minus branches.
    """
    theta = np.pi / 2 + injection.delta_y
    psi_plus = ry(theta) @ KET0
    psi_minus = ry(theta) @ rx(np.pi + injection.delta_x) @ KET0
    analysis = ry(-(np.pi / 2) * a * k)
    return expect(analysis @ psi_plus, PAULI_Z), expect(analysis @ psi_minus, PAULI_Z)


def closed_form_contrast(a: float, injection: Injection, k: float) -> float:
    """Return the frozen closed form (17) of ``D_X(a)``.

    Args:
        a: Analysis amplitude factor.
        injection: Scenario.
        k: True gain of the analysis pulse.

    Returns:
        float: ``(1 + cos(delta_x)) cos((pi/2)(a k - 1) - delta_y)``.
    """
    return (1.0 + np.cos(injection.delta_x)) * np.cos(
        0.5 * np.pi * (a * k - 1.0) - injection.delta_y
    )


# --------------------------------------------------------------------------- #
# Shot sampling
# --------------------------------------------------------------------------- #
def measured_expectation(e_true: float, injection: Injection) -> float:
    """Apply the readout model to a true expectation value."""
    return (1.0 - injection.g_e - injection.e_g) * e_true + (injection.e_g - injection.g_e)


def sample_state(e_true: float, injection: Injection, rng: np.random.Generator) -> np.ndarray:
    """Draw ``n_shots`` 0/1 readout results for a true expectation value."""
    p1 = 0.5 * (1.0 - measured_expectation(e_true, injection))
    p1 = float(np.clip(p1, 0.0, 1.0))
    return rng.binomial(1, p1, size=injection.n_shots).astype(np.int8)


def make_prep_dataset(
    injection: Injection,
    factors: np.ndarray | None = None,
    qubit_name: str = "q1",
) -> xr.Dataset:
    """Build the per-shot dataset a perfect node A would acquire.

    Args:
        injection: Scenario.
        factors: Prep amplitude factors; defaults to 0.80-1.20 step 0.01.
        qubit_name: Name used for the ``qubit`` coordinate.

    Returns:
        xr.Dataset: dims ``qubit``, ``shot``, ``common_factor``; variables
        ``stateL1`` .. ``stateL4`` (0/1 per shot).
    """
    if factors is None:
        factors = np.round(np.arange(0.80, 1.20 + 0.005, 0.01), 6)
    rng = np.random.default_rng(injection.seed)
    data = {f"stateL{i}": [] for i in range(1, 5)}
    for c in factors:
        lines = prep_lines(float(c), injection)
        for index, branch in enumerate(("L1", "L2", "L3", "L4"), start=1):
            data[f"stateL{index}"].append(sample_state(lines[branch], injection, rng))
    variables = {
        name: xr.DataArray(
            np.stack(shots, axis=-1)[None, :, :],
            dims=("qubit", "shot", "common_factor"),
            coords={"qubit": [qubit_name], "shot": np.arange(injection.n_shots), "common_factor": factors},
        )
        for name, shots in data.items()
    }
    return xr.Dataset(variables)


def make_analysis_dataset(
    injection: Injection,
    k: float = 1.0,
    amplitude_factors: np.ndarray | None = None,
    qubit_name: str = "q1",
) -> xr.Dataset:
    """Build the per-shot dataset a perfect node B would acquire.

    Args:
        injection: Scenario.
        k: True gain of the analysis pulse.
        amplitude_factors: Analysis amplitude factors; defaults to 0.50-1.50 step 0.025.
        qubit_name: Name used for the ``qubit`` coordinate.

    Returns:
        xr.Dataset: dims ``qubit``, ``shot``, ``amplitude_factor``; variables
        ``state_plus`` and ``state_minus`` (0/1 per shot).
    """
    if amplitude_factors is None:
        amplitude_factors = np.round(np.arange(0.50, 1.50 + 0.0125, 0.025), 6)
    rng = np.random.default_rng(injection.seed)
    plus, minus = [], []
    for a in amplitude_factors:
        e_plus, e_minus = analysis_branches(float(a), injection, k)
        plus.append(sample_state(e_plus, injection, rng))
        minus.append(sample_state(e_minus, injection, rng))
    return xr.Dataset(
        {
            "state_plus": xr.DataArray(
                np.stack(plus, axis=-1)[None, :, :],
                dims=("qubit", "shot", "amplitude_factor"),
                coords={
                    "qubit": [qubit_name],
                    "shot": np.arange(injection.n_shots),
                    "amplitude_factor": amplitude_factors,
                },
            ),
            "state_minus": xr.DataArray(
                np.stack(minus, axis=-1)[None, :, :],
                dims=("qubit", "shot", "amplitude_factor"),
                coords={
                    "qubit": [qubit_name],
                    "shot": np.arange(injection.n_shots),
                    "amplitude_factor": amplitude_factors,
                },
            ),
        }
    )


def closed_form_check() -> None:
    """Print the largest deviation between the unitary model and the frozen forms."""
    factors = np.linspace(0.80, 1.20, 17)
    worst_lines = 0.0
    for injection in (
        Injection(delta_y=0.05, delta_x=0.05),
        Injection(delta_y=-0.08, delta_x=-0.12),
    ):
        for c in factors:
            truth = prep_lines(float(c), injection)
            frozen = closed_form_lines(float(c), injection)
            worst_lines = max(
                worst_lines, max(abs(truth[b] - frozen[b]) for b in ("L1", "L2", "L3", "L4"))
            )

    worst_contrast = 0.0
    for injection in (Injection(delta_y=0.05, delta_x=0.05), Injection(delta_y=0.0, delta_x=0.0)):
        for a in np.linspace(0.5, 1.5, 21):
            p, m = analysis_branches(float(a), injection, 1.0)
            worst_contrast = max(worst_contrast, abs((p - m) - closed_form_contrast(float(a), injection, 1.0)))

    print("[closed-form check] max |unitary - formula| over lines (3)-(6):", f"{worst_lines:.3e}")
    print("[closed-form check] max |unitary - formula| for D_X formula (17):", f"{worst_contrast:.3e}")


if __name__ == "__main__":
    closed_form_check()
