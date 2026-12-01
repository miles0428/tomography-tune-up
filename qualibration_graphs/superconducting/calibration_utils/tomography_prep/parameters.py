"""Parameter classes for ``20_tomography_prep``.

Composition follows ``calibration_utils/power_rabi/parameters.py:40-46``.
"""

from typing import Literal

from qualibrate import NodeParameters
from qualibrate.core.parameters import RunnableParameters
from qualibration_libs.parameters import (
    CommonNodeParameters,
    QubitsExperimentNodeParameters,
)


class NodeSpecificParameters(RunnableParameters):
    """Fields owned by ``20_tomography_prep``."""

    operation_prep: Literal["prep_y90"] = "prep_y90"
    """State-preparation operation whose amplitude is calibrated (frozen name)."""
    operation_x180: Literal["x180"] = "x180"
    """Pi pulse used to build the second state (not written back)."""
    operation_projection: Literal["x90"] = "x90"
    """Rx(+pi/2) projector used for the acceptance-only Y lines (not written back)."""
    num_shots: int = 500
    """Shots per state per sweep point. 500 -> sigma_E = 0.045 at p = 0.5."""
    min_common_factor: float = 0.80
    """Lower end of the prep-amplitude factor sweep."""
    max_common_factor: float = 1.20
    """Upper end of the prep-amplitude factor sweep (inclusive)."""
    common_factor_step: float = 0.01
    """Sweep step; 0.80-1.20 with 0.01 gives 41 points with 1.00 on grid."""
    use_confusion_correction: bool = True
    """Apply the readout confusion correction to every expectation value."""
    min_confusion_contrast: float = 0.10
    """Minimum |e_e - e_g|; below it the qubit is failed instead of corrected."""
    success_tolerance_in_common_factor: float = 0.20
    """Maximum |c* - 1| for a successful calibration."""
    max_abs_sum_at_opt: float = 0.05
    """NOMINAL FLOOR of the corrected-S_Z gate (PHY763-FIX-07). The gate is
    ``min(max_abs_sum_hard_cap, max(this, sum_gate_sigmas * sigma_total))`` where
    ``sigma_total`` combines the sweep error and the confusion matrix's binomial
    error. As a standalone threshold this 0.05 was only 2.0 sigma on the archived
    Q2 matrix (sigma_total = 0.0267), i.e. ~4.5% false failures on perfect data."""
    sum_gate_sigmas: float = 3.0
    """The corrected-S_Z gate allows this many combined sigmas (sweep + confusion
    matrix)."""
    max_abs_sum_hard_cap: float = 0.15
    """Absolute ceiling of both S_Z gates, whatever sigma says. 3x the nominal
    0.05 and ~4x the largest offset the readout model can produce at the
    platform's contrast (2|e_g - g_e| <= 0.04 and a wrong correction numerator
    leaves ~0.036), so a large sigma can never switch the gate off."""
    confusion_num_shots: int = 1000
    """Shots per prepared state of the 07_iq_blobs run that produced the
    confusion matrix. Only the matrix is stored in the state, not its shot count,
    so the sigma of its elements has to be declared here: set it to the real 07
    shot count when that run used another value. Understating it (a smaller N)
    inflates sigma and loosens the gate; overstating it does the opposite."""
    sum_offset_tolerance_sigmas: float = 3.0
    """Acceptance: the measured raw S_Z offset (mean over the sweep) must match
    the confusion prediction 2(e_g - g_e) within this many combined sigma (sweep
    and the prediction's own matrix error)."""
    min_abs_slope: float = 2.5
    """Minimum |dD_Z/dc| (theory pi at delta_x = delta_y = 0)."""
    max_abs_slope: float = 3.7
    """Maximum |dD_Z/dc|."""
    max_abs_x180_deviation: float = 0.10
    """Acceptance: |arcsin(L4)| in rad above which the outcome is a warning."""
    max_abs_control_line: float = 0.10
    """Acceptance: |L3| at c* above which the outcome is a warning."""


class Parameters(
    NodeParameters,
    CommonNodeParameters,
    NodeSpecificParameters,
    QubitsExperimentNodeParameters,
):
    """Parameter set for ``20_tomography_prep``."""
