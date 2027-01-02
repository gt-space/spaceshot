import h5py
import numpy as np
from fullflow import (
    Component,
    Network,
    State,
    StateArray,
)

from .Interpolation import at


class StaticMargin(Component):
    """Center of pressure of a body and its fins at a small angle of attack, and the static margin.

    The margin is how far the center of gravity is ahead of the center of pressure, in reference
    lengths. Positive is stable.

    The map is the one that StationForce and SurfaceForce use. The surfaces are evenly spaced around the
    body, so half of them push against the wind."""

    def __init__(
        self,
        name: str,
        network: Network,
        map_file: str,
        body_group: str,
        surface_group: str,
        surfaces: State,
        mach_number: State,
        center_of_gravity: StateArray[3],
        body_axis: State,
        reference_length: State,
        surface_strength: State = 1.0,
        center_of_pressure: StateArray[3] = None,
        static_margin: State = None,
    ):
        self.setup()

        with h5py.File(map_file, "r") as file:

            body = file[body_group]
            normal = slope(body["outputs/normal"][()], body["axes/angle_of_attack"][()])

            self._machs = body["axes/mach"][()]
            self._body_slope = normal.sum(axis=1)
            self._body_moment = normal @ body["axes/station"][()]

            # One straight surface that is square to the wind
            surface = file[surface_group]
            force, station = (
                at(at(surface[f"outputs/{name}"][()], surface["axes/deflection"][()], 0.0, 3),
                   surface["axes/wind_angle"][()], -np.pi / 2.0, 2)
                for name in ("normal", "station")
            )
            self._surface_machs = surface["axes/mach"][()]
            self._surface_slope = slope(force, surface["axes/angle_of_attack"][()])
            self._surface_moment = self._surface_slope * station[:, 0]

    def evaluate_states(self):

        mach = self.mach_number.value
        axis = self.body_axis.value
        count = 0.5 * self.surfaces.value * self.surface_strength.value

        force = (np.interp(mach, self._machs, self._body_slope)
                 + count * np.interp(mach, self._surface_machs, self._surface_slope))
        moment = (np.interp(mach, self._machs, self._body_moment)
                  + count * np.interp(mach, self._surface_machs, self._surface_moment))
        station = moment / force

        self.center_of_pressure.value = -station * axis
        self.static_margin.value = (self.center_of_gravity.value @ axis + station) / self.reference_length.value


def slope(coefficient, angles):
    """Slope at zero angle of attack, from the first two angles above it. Angles are along axis 1."""

    a, b = angles[1:3]

    return (coefficient[:, 1] * b**2 - coefficient[:, 2] * a**2) / (a * b * (b - a))
