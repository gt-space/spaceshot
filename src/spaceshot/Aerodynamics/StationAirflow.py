import numpy as np
from fullflow import (
    Component,
    Network,
    State,
    StateArray,
)


class StationAirflow(Component):
    """Angle between the body and the air at each station, and the way the air pushes it sideways.

    Rotation adds omega x r, so the nose and tail of a pitching vehicle see different airflow. The
    stations are measured from the same point that the velocity is for."""

    def __init__(
        self,
        name: str,
        network: Network,
        station_position: State,
        body_axis: State,
        velocity_body: StateArray[3],
        angular_velocity: StateArray[3],
        angle_of_attack: State = None,
        normal_direction: State = None,
    ):
        self.setup()

    def evaluate_states(self):

        axis = self.body_axis.value
        velocity = self.velocity_body.value + np.cross(self.angular_velocity.value, self.station_position.value)

        along = velocity @ axis
        across = velocity - np.outer(along, axis)

        speed = np.linalg.norm(across, axis=1)

        # The velocity is the vehicle's through the air, so the push is against it
        self.angle_of_attack.value = np.arctan2(speed, along)
        self.normal_direction.value = -across / np.where(speed > 0.0, speed, 1.0)[:, None]
