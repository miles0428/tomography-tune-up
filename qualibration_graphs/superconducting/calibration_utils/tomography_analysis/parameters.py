"""Parameter classes for ``21_tomography_analysis``."""

from typing import Literal

from qualibrate import NodeParameters
from qualibrate.core.parameters import RunnableParameters
from qualibration_libs.parameters import (
    CommonNodeParameters,
    QubitsExperimentNodeParameters,
)


class NodeSpecificParameters(RunnableParameters):
    """Fields owned by ``21_tomography_analysis``."""

    operation_prep: Literal["prep_y90"] = "prep_y90"
    """State-preparation operation (kept at its calibrated amplitude)."""
    operation_x180: Literal["x180"] = "x180"
    """Pi pulse used to build the second state; never written back."""
    operation_analysis: Literal["analysis_y90"] = "analysis_y90"
    """Analysis operation whose amplitude is calibrated (written back)."""
    num_shots: int = 500
    """Shots per state per sweep point."""
    min_amplitude_factor: float = 0.50
    """Lower end of the analysis amplitude factor sweep."""
    max_amplitude_factor: float = 1.50
    """Upper end of the analysis amplitude factor sweep (inclusive)."""
    amplitude_factor_step: float = 0.025
    """Sweep step; 0.50-1.50 with 0.025 gives 41 points with 1.000 on grid."""
    use_confusion_correction: bool = True
    """Apply the readout confusion correction to every expectation value."""
    min_confusion_contrast: float = 0.10
    """Minimum |e_e - e_g|; below it the qubit is failed instead of corrected."""
    fit_with_phase: bool = True
    """Three-parameter fit (S, k, phi). The two-parameter result is always reported."""
    min_contrast: float = 1.6
    """Nominal lower bound on the fitted fringe amplitude. 1.6 equals 4f - 2 only
    for f = 0.90 with delta_x = phi = 0; the acceptance rescales it by the
    attenuation expected at the tolerance edge and subtracts a few sigma."""
    min_contrast_sigmas: float = 2.0
    """Number of fit sigmas subtracted from the rescaled contrast bound, so a qubit
    sitting exactly on the tolerance edge is not failed by its own noise."""
    max_abs_x180_deviation: float = 0.10
    """Node A's |delta_x| acceptance, used only to size the contrast allowance
    (the analysis node does not measure delta_x itself)."""
    x180_asymmetry_sigmas: float = 3.0
    """Warning: |E+ + E-| above this many sigma of its own error. E+ + E- measures
    (1 - cos delta_x) cos delta_y, i.e. the x180 residual, not the prep residual,
    so it can never block the node."""
    success_tolerance_in_amplitude_factor: float = 0.20
    """Maximum |k - 1| for a successful calibration."""
    max_abs_phase_offset: float = 0.10
    """Residual prep angle (rad) above which the outcome is a warning only."""


class Parameters(
    NodeParameters,
    CommonNodeParameters,
    NodeSpecificParameters,
    QubitsExperimentNodeParameters,
):
    """Parameter set for ``21_tomography_analysis``."""
