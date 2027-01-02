import numpy as np
from fullflow import (
    Component,
    Network,
    State,
)


class StationForce(Component):
    """Force of the air at each station of a body from its coefficients, in body axes.

    The normal force is along the normal direction of the station, and the axial force is toward the tail."""

    def __init__(
        self,
        name: str,
        network: Network,
        normal_coefficient: State,
        axial_coefficient: State,
        normal_direction: State,
        body_axis: State,
        dynamic_pressure: State,
        reference_area: State,
        force: State = None,
    ):
        self.setup()

    def evaluate_states(self):

        normal = self.normal_coefficient.value[:, None] * self.normal_direction.value
        axial = np.outer(self.axial_coefficient.value, self.body_axis.value)

        self.force.value = self.dynamic_pressure.value * self.reference_area.value * (normal - axial)
