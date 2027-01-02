import numpy as np
from fullflow import (
    Component,
    Network,
    State,
    StateArray,
)


class SurfaceForce(Component):
    """Force of the air on one fin or canard from its coefficients, and its moment, in body axes.

    The normal force is along the normal direction, and the axial force is toward the tail. They act at
    the center of pressure, which is a distance back along the body axis from the origin and a distance
    out from the axis. Both are as drawn, and move with the surface.

    The center is where the surface was drawn, the position is where that point is now, and the
    orientation is how the surface has been turned. The moment is about the reference point."""

    def __init__(
        self,
        name: str,
        network: Network,
        normal_coefficient: State,
        axial_coefficient: State,
        center_of_pressure_aft: State,
        center_of_pressure_out: State,
        center: StateArray[3],
        position: StateArray[3],
        orientation: State,
        normal_direction: State,
        outward: State,
        body_axis: State,
        reference_point: StateArray[3],
        dynamic_pressure: State,
        reference_area: State,
        force: State = None,
        moment: State = None,
    ):
        self.setup()

    def evaluate_states(self):

        axis = self.body_axis.value
        drawn = self.center_of_pressure_out.value * self.outward.value - self.center_of_pressure_aft.value * axis
        center_of_pressure = self.position.value + self.orientation.value @ (drawn - self.center.value)

        force = self.dynamic_pressure.value * self.reference_area.value * (
            self.normal_coefficient.value * self.normal_direction.value - self.axial_coefficient.value * axis
        )

        self.force.value = force
        self.moment.value = np.cross(center_of_pressure - self.reference_point.value, force)
