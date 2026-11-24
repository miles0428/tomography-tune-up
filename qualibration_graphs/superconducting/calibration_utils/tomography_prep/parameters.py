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
    """Acceptance: the sweep mean of the CORRECTED S_Z must stay below this.
    It is a measured mean (sigma ~ 0.01 at 500 shots), so 0.05 is about 5 sigma;
    the old check extrapolated the S_Z line to the D_Z zero and was identically
    zero, i.e. it accepted every readout asymmetry."""
    sum_offset_tolerance_sigmas: float = 3.0
    """Acceptance: the measured raw S_Z offset (mean over the sweep) must match
    the confusion prediction 2(e_g - g_e) within this many sigma of the mean."""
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
