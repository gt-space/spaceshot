import numpy as np
from fullflow import (
    Component,
    Network,
    State,
    StateArray,
)


class SurfaceAirflow(Component):
    """How the air meets one fin or canard, as the three angles that its force depends on, in radians.

        angle_of_attack     between the body and the air, where the surface is
        wind_angle          around the body, from the surface to the side that faces the wind
        deflection          of the surface from the body axis. Positive pushes the body into a positive roll.

    Rolling changes the angle that the air meets a surface at, as a deflection does, so it is part of
    the deflection.

    The velocity is for the reference point. Outward is a unit vector away from the body, as drawn, and
    the orientation is how the surface has been turned since.

    The normal direction is the way that a positive normal force pushes."""

    def __init__(
        self,
        name: str,
        network: Network,
        position: StateArray[3],
        orientation: State,
        outward: State,
        body_axis: State,
        reference_point: StateArray[3],
        velocity_body: StateArray[3],
        angular_velocity: StateArray[3],
        angle_of_attack: State = None,
        wind_angle: State = None,
        deflection: State = None,
        normal_direction: State = None,
    ):
        self.setup()

    def evaluate_states(self):

        axis = self.body_axis.value
        position = self.position.value - self.reference_point.value
        orientation = self.orientation.value
        omega = self.angular_velocity.value

        # Where the surface points now
        normal = orientation @ np.cross(axis, self.outward.value)
        forward = orientation @ axis
        outward = orientation @ self.outward.value
        around = np.cross(axis, outward)
        around = around / np.sqrt(around @ around)
        outward = np.cross(around, axis)

        # The air, without roll
        roll = (omega @ axis) * axis
        velocity = self.velocity_body.value + np.cross(omega - roll, position)
        along = velocity @ axis
        across = velocity - along * axis

        # How much rolling moves the surface into the air
        rolling = np.cross(roll, position) @ normal

        self.angle_of_attack.value = np.arctan2(np.sqrt(across @ across), along)
        self.wind_angle.value = np.arctan2(across @ around, across @ outward)
        self.deflection.value = np.arctan2(forward @ around, forward @ axis) - np.arctan2(rolling, abs(along))
        self.normal_direction.value = normal
