import numpy as np
from fullflow import (
    Component,
    Network,
    State,
    StateArray,
)


class StationForce(Component):
    """Force of the air at each station of a body, and the moment of them all, in body axes.

    The coefficients are tables of Mach number, angle of attack and station, in that order. Stations are
    how far behind the origin they are, along the body axis. Angles are in radians, and one past the end
    of the table uses the last one.

    A turning body meets the air at a little different angle at each station. That is added with the
    slope of the normal coefficient at the angle of the whole body.

    The base credit is an axial coefficient that is taken off the last station, as a firing engine
    fills in the low pressure behind the base.

    The velocity is through the air, and for the reference point, which the moment is also about."""

    def __init__(
        self,
        name: str,
        network: Network,
        mach_table: State,
        angle_table: State,
        station_table: State,
        normal_table: State,
        axial_table: State,
        mach_number: State,
        angle_of_attack: State,
        airspeed: State,
        dynamic_pressure: State,
        reference_area: State,
        reference_point: StateArray[3],
        body_axis: State,
        velocity_body: StateArray[3],
        angular_velocity: StateArray[3],
        base_credit: State = 0.0,
        force: State = None,
        moment: State = None,
    ):
        self.setup()

    def evaluate_states(self):

        mach = self.mach_number.value
        machs = self.mach_table.value
        angles = self.angle_table.value
        stations = self.station_table.value

        if not machs[0] <= mach <= machs[-1]:
            raise ValueError(f"{self.name}: Mach {mach:.3f} is outside the map ({machs[0]:g} to {machs[-1]:g})")

        # ---- Coefficients ---- #
        # One row of stations for each Mach number and angle
        normal_rows = self.normal_table.value.reshape(-1, len(stations))
        axial_rows = self.axial_table.value.reshape(-1, len(stations))

        i, u = cell(machs, mach)
        j, v = cell(angles, self.angle_of_attack.value)
        below = (i - 1) * len(angles) + j
        above = i * len(angles) + j

        low = (1.0 - u) * normal_rows[below - 1] + u * normal_rows[above - 1]
        high = (1.0 - u) * normal_rows[below] + u * normal_rows[above]
        normal = (1.0 - v) * low + v * high
        slope = (high - low) / (angles[j] - angles[j - 1])

        low = (1.0 - u) * axial_rows[below - 1] + u * axial_rows[above - 1]
        high = (1.0 - u) * axial_rows[below] + u * axial_rows[above]
        axial = (1.0 - v) * low + v * high
        axial[-1] -= self.base_credit.value

        # ---- Which Way the Body Moves Across the Air ---- #
        axis = self.body_axis.value
        velocity = self.velocity_body.value
        across = velocity - (velocity @ axis) * axis
        speed = np.sqrt(across @ across)
        sideways = across / speed if speed > 0.0 else across

        # Turning moves each station across the air too, as an angle for each meter ahead of the reference point
        reference = self.reference_point.value
        ahead = -stations - reference @ axis
        turning = np.cross(self.angular_velocity.value, axis) / max(self.airspeed.value, 1e-6)

        # ---- Force and Moment ---- #
        force = -self.dynamic_pressure.value * self.reference_area.value * (
            np.outer(normal, sideways) + np.outer(slope * ahead, turning) + np.outer(axial, axis)
        )
        off_axis = reference - (reference @ axis) * axis

        self.force.value = force
        self.moment.value = np.cross(axis, ahead @ force) - np.cross(off_axis, force.sum(axis=0))


def cell(points, value):
    """The place of a value among points that go up: the point after it, and how far it is there from the one before.

    A value past either end is taken as the end."""

    value = min(max(value, points[0]), points[-1])
    i = min(np.searchsorted(points, value, side="right"), len(points) - 1)

    return i, (value - points[i - 1]) / (points[i] - points[i - 1])
