import h5py
import numpy as np
from fullflow import (
    Component,
    Network,
    State,
    StateArray,
)

from .Interpolation import cell


class StationForce(Component):
    """Force of the air at each station of a body, and the moment of them all, in body axes.

    The map is an HDF5 file. Its group has the axes mach, angle_of_attack and station, in that order,
    and the outputs normal and axial. Stations are behind the origin, along the body axis. Angles are
    in radians, and one past the end of the table uses the last one.

    A turning body meets the air at a little different angle at each station. That is added with the
    slope of the normal coefficient at the angle of the whole body.

    The base credit is an axial coefficient that is taken off the last station, as a firing engine
    fills in the low pressure behind the base.

    The velocity is through the air, and for the reference point, which the moment is also about."""

    def __init__(
        self,
        name: str,
        network: Network,
        map_file: str,
        group: str,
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

        with h5py.File(map_file, "r") as file:
            self._machs = file[f"{group}/axes/mach"][()]
            self._angles = file[f"{group}/axes/angle_of_attack"][()]
            self._stations = file[f"{group}/axes/station"][()]
            # One row for each Mach number and angle
            self._normal = file[f"{group}/outputs/normal"][()].reshape(-1, len(self._stations))
            self._axial = file[f"{group}/outputs/axial"][()].reshape(-1, len(self._stations))

        self._at_base = np.zeros(len(self._stations))
        self._at_base[-1] = 1.0

    def evaluate_states(self):

        mach = self.mach_number.value
        machs = self._machs
        angles = self._angles

        if not machs[0] <= mach <= machs[-1]:
            raise ValueError(f"{self.name}: Mach {mach:.3f} is outside the map ({machs[0]:g} to {machs[-1]:g})")

        # ---- Coefficients ---- #
        i, u = cell(machs, mach)
        j, v = cell(angles, min(self.angle_of_attack.value, angles[-1]))
        below = (i - 1) * len(angles) + j
        above = i * len(angles) + j

        low = (1.0 - u) * self._normal[below - 1] + u * self._normal[above - 1]
        high = (1.0 - u) * self._normal[below] + u * self._normal[above]
        normal = (1.0 - v) * low + v * high
        slope = (high - low) / (angles[j] - angles[j - 1])

        low = (1.0 - u) * self._axial[below - 1] + u * self._axial[above - 1]
        high = (1.0 - u) * self._axial[below] + u * self._axial[above]
        axial = (1.0 - v) * low + v * high - self.base_credit.value * self._at_base

        # ---- Which Way the Body Moves Across the Air ---- #
        axis = self.body_axis.value
        velocity = self.velocity_body.value
        across = velocity - (velocity @ axis) * axis
        speed = np.sqrt(across @ across)
        sideways = across / speed if speed > 0.0 else across

        # Turning moves each station across the air too, as an angle for each meter ahead of the reference point
        reference = self.reference_point.value
        ahead = -self._stations - reference @ axis
        turning = np.cross(self.angular_velocity.value, axis) / max(self.airspeed.value, 1e-6)

        # ---- Force and Moment ---- #
        force = -self.dynamic_pressure.value * self.reference_area.value * (
            np.outer(normal, sideways) + np.outer(slope * ahead, turning) + np.outer(axial, axis)
        )
        off_axis = reference - (reference @ axis) * axis

        self.force.value = force
        self.moment.value = np.cross(axis, ahead @ force) - np.cross(off_axis, force.sum(axis=0))
