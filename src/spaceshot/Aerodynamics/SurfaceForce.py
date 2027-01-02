import h5py
import numpy as np
from fullflow import (
    Component,
    Network,
    State,
    StateArray,
)

from .Interpolation import cell


class SurfaceForce(Component):
    """Force of the air on one fin or canard, and its moment about the reference point, in body axes.

    The surface is a Part of a Layout. The force follows it where it is turned or moved.

    The map is an HDF5 file. Its group has these axes, in this order and in radians:

        mach
        angle_of_attack     between the body and the air, where the surface is
        wind_angle          around the body, from the surface to the side that faces the wind
        deflection          of the surface from the body axis

    and these outputs:

        normal              coefficient of the force across the surface
        axial               coefficient of the force toward the tail
        station, radius     where they act, behind the origin and out from the body axis

    A positive deflection or normal force gives a positive roll. Rolling changes the angle that the air
    meets a surface at, as a deflection does, so it is part of the deflection. An angle past the end of
    the table uses the last one.

    The strength multiplies the normal force. The velocity is through the air, and for the reference point."""

    def __init__(
        self,
        name: str,
        network: Network,
        surface: Component,
        map_file: str,
        group: str,
        mach_number: State,
        dynamic_pressure: State,
        reference_area: State,
        reference_point: StateArray[3],
        body_axis: State,
        velocity_body: StateArray[3],
        angular_velocity: StateArray[3],
        strength: State = 1.0,
        force: State = None,
        moment: State = None,
        angle_of_attack: State = None,
        wind_angle: State = None,
        deflection: State = None,
    ):
        self.setup()

        with h5py.File(map_file, "r") as file:
            self._machs = file[f"{group}/axes/mach"][()]
            self._attacks = file[f"{group}/axes/angle_of_attack"][()]
            self._winds = file[f"{group}/axes/wind_angle"][()]
            self._deflections = file[f"{group}/axes/deflection"][()]
            outputs = [file[f"{group}/outputs/{name}"][()] for name in ("normal", "axial", "station", "radius")]

        # One row for each point, with the four outputs in it
        self._table = np.stack(outputs, axis=-1).reshape(-1, 4)

        # Away from the body, as drawn, and the way around it
        axis = np.array(self.body_axis.value, dtype=float)
        center = np.array(self.surface.center.value, dtype=float)
        outward = center - (center @ axis) * axis
        self._outward = outward / np.linalg.norm(outward)
        self._around = np.cross(axis, self._outward)

    def evaluate_states(self):

        axis = self.body_axis.value
        orientation = self.surface.orientation.value
        position = self.surface.center_of_gravity.value - self.reference_point.value
        omega = self.angular_velocity.value

        # ---- Where the Surface Points Now ---- #
        normal = orientation @ self._around
        forward = orientation @ axis
        outward = orientation @ self._outward
        around = np.cross(axis, outward)
        around = around / np.sqrt(around @ around)
        outward = np.cross(around, axis)

        # ---- How the Air Meets It ---- #
        roll = (omega @ axis) * axis
        velocity = self.velocity_body.value + np.cross(omega - roll, position)
        along = velocity @ axis
        across = velocity - along * axis
        rolling = np.cross(roll, position) @ normal

        angle_of_attack = np.arctan2(np.sqrt(across @ across), along)
        wind_angle = np.arctan2(across @ around, across @ outward)
        deflection = np.arctan2(forward @ around, forward @ axis) - np.arctan2(rolling, abs(along))

        self.angle_of_attack.value = angle_of_attack
        self.wind_angle.value = wind_angle
        self.deflection.value = deflection

        # ---- Coefficients ---- #
        mach = self.mach_number.value
        machs, attacks, winds, deflections = self._machs, self._attacks, self._winds, self._deflections

        if not machs[0] <= mach <= machs[-1]:
            raise ValueError(f"{self.name}: Mach {mach:.3f} is outside the map ({machs[0]:g} to {machs[-1]:g})")

        i, a = cell(machs, mach)
        j, b = cell(attacks, min(max(angle_of_attack, attacks[0]), attacks[-1]))
        k, c = cell(winds, min(max(wind_angle, winds[0]), winds[-1]))
        m, d = cell(deflections, min(max(deflection, deflections[0]), deflections[-1]))

        found = np.zeros(4)

        for mach_row, x in ((i - 1, 1.0 - a), (i, a)):
            for attack_row, y in ((j - 1, 1.0 - b), (j, b)):
                for wind_row, z in ((k - 1, 1.0 - c), (k, c)):
                    row = ((mach_row * len(attacks) + attack_row) * len(winds) + wind_row) * len(deflections) + m
                    found = found + x * y * z * ((1.0 - d) * self._table[row - 1] + d * self._table[row])

        # ---- Force and Moment ---- #
        center_of_pressure = found[3] * self._outward - found[2] * axis
        arm = position + orientation @ (center_of_pressure - self.surface.center.value)

        force = self.dynamic_pressure.value * self.reference_area.value * (
            self.strength.value * found[0] * normal - found[1] * axis
        )

        self.force.value = force
        self.moment.value = np.cross(arm, force)
