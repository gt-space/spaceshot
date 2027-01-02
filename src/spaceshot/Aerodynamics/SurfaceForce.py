import numpy as np
from fullflow import (
    Component,
    Network,
    State,
    StateArray,
)


class SurfaceForce(Component):
    """Force of the air on a surface beside the body, and its moment about the reference point, in body axes.

    The coefficients are three numbers each, along the directions of SurfaceAngles: forward, outward and
    around the body, so drag is a negative forward force. The moments are about the origin of the body frame, with the
    surface where it was drawn. Both use the reference area, and the moments the reference length.

    The surface is a Part of a Layout, and its force moves with it."""

    def __init__(
        self,
        name: str,
        network: Network,
        surface: Component,
        directions: State,
        force_coefficients: StateArray[3],
        moment_coefficients: StateArray[3],
        dynamic_pressure: State,
        reference_area: State,
        reference_length: State,
        reference_point: StateArray[3],
        body_axis: State,
        force: State = None,
        moment: State = None,
    ):
        self.setup()

    def evaluate_states(self):

        axis = self.body_axis.value
        directions = self.directions.value
        load = self.dynamic_pressure.value * self.reference_area.value

        # ---- As Drawn, About the Center of the Surface ---- #
        center = self.surface.center.value
        ahead = center @ axis
        out = center - ahead * axis
        arm = np.array([ahead, np.sqrt(out @ out), 0.0])

        force = load * self.force_coefficients.value
        moment = load * self.reference_length.value * self.moment_coefficients.value - np.cross(arm, force)

        # ---- Where the Surface Is Now ---- #
        force = directions @ force
        position = self.surface.center_of_gravity.value - self.reference_point.value

        self.force.value = force
        self.moment.value = directions @ moment + np.cross(position, force)
