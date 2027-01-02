import numpy as np
from fullflow import (
    Component,
    Network,
    State,
    StateArray,
)


class SurfaceAngles(Component):
    """How the air meets a surface beside the body, which can be turned or moved. Angles are in radians.

        angle_of_attack     between the body and the air, where the surface is
        wind_angle          around the body, from the surface to the side that faces the wind
        deflection          of the surface from the body axis. Positive pushes the body into a positive roll.
        directions          three unit vectors, as columns: forward along the body, outward along the surface
                            and around the body. They do not turn with the deflection.

    The surface is a Part of a Layout, which is off the body axis. Rolling changes the angle that the air
    meets it at, as a deflection does, so it is part of the deflection.

    The velocity is through the air, and for the reference point."""

    def __init__(
        self,
        name: str,
        network: Network,
        surface: Component,
        reference_point: StateArray[3],
        body_axis: State,
        velocity_body: StateArray[3],
        angular_velocity: StateArray[3],
        angle_of_attack: State = None,
        wind_angle: State = None,
        deflection: State = None,
        directions: State = None,
    ):
        self.setup()

    def evaluate_states(self):

        axis = self.body_axis.value
        orientation = self.surface.orientation.value
        position = self.surface.center_of_gravity.value - self.reference_point.value
        omega = self.angular_velocity.value

        # ---- Where the Surface Points ---- #
        center = self.surface.center.value
        drawn_outward = center - (center @ axis) * axis
        drawn_outward = drawn_outward / np.sqrt(drawn_outward @ drawn_outward)

        normal = orientation @ np.cross(axis, drawn_outward)
        forward = orientation @ axis
        around = np.cross(axis, orientation @ drawn_outward)
        around = around / np.sqrt(around @ around)
        outward = np.cross(around, axis)

        # ---- How the Air Meets It ---- #
        roll = (omega @ axis) * axis
        velocity = self.velocity_body.value + np.cross(omega - roll, position)
        along = velocity @ axis
        across = velocity - along * axis
        rolling = np.cross(roll, position) @ normal

        self.angle_of_attack.value = np.arctan2(np.sqrt(across @ across), along)
        self.wind_angle.value = np.arctan2(across @ around, across @ outward)
        self.deflection.value = np.arctan2(forward @ around, forward @ axis) - np.arctan2(rolling, abs(along))
        self.directions.value = np.column_stack((axis, outward, around))
