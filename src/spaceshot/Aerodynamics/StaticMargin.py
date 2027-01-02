import numpy as np
from fullflow import (
    Component,
    Network,
    State,
    StateArray,
)

from .Interpolation import cell, interpolate


class StaticMargin(Component):
    """Center of pressure of a body and its fins at a small angle of attack, and the static margin.

    The margin is how far the center of gravity is ahead of the center of pressure, in reference
    lengths. Positive is stable.

    The tables are the ones of StationForce and SurfaceForce. The
    surfaces are evenly spaced around the body, so half of them push against the wind."""

    def __init__(
        self,
        name: str,
        network: Network,
        body: Component,
        surface: Component,
        surfaces: State,
        center_of_gravity: StateArray[3],
        body_axis: State,
        reference_length: State,
        center_of_pressure: StateArray[3] = None,
        static_margin: State = None,
    ):
        self.setup()

    def evaluate_states(self):

        body = self.body
        surface = self.surface
        axis = self.body_axis.value

        # ---- Body ---- #
        stations = body.station_table.value
        angles = body.angle_table.value
        rows = body.normal_table.value.reshape(-1, len(stations))

        i, u = cell(body.mach_table.value, body.mach_number.value)
        below = (i - 1) * len(angles)
        above = i * len(angles)
        first = (1.0 - u) * rows[below + 1] + u * rows[above + 1]
        second = (1.0 - u) * rows[below + 2] + u * rows[above + 2]
        normal = slope(first, second, angles[1], angles[2])

        force = normal.sum()
        moment = normal @ stations

        # ---- One Straight Surface That Is Square to the Wind ---- #
        angles = surface.angle_table.value
        mach = cell(surface.mach_table.value, surface.mach_number.value)
        wind = cell(surface.wind_table.value, -0.5 * np.pi)
        deflection = cell(surface.deflection_table.value, 0.0)

        first = interpolate(surface.table.value, (mach, (1, 1.0), wind, deflection))
        second = interpolate(surface.table.value, (mach, (2, 1.0), wind, deflection))
        normal = 0.5 * self.surfaces.value * surface.strength.value * slope(first[0], second[0], angles[1], angles[2])

        # ---- Together ---- #
        station = (moment + normal * first[2]) / (force + normal)

        self.center_of_pressure.value = -station * axis
        self.static_margin.value = (self.center_of_gravity.value @ axis + station) / self.reference_length.value


def slope(first, second, a, b):
    """Slope at zero angle of attack, from what there is at two small angles."""

    return (first * b**2 - second * a**2) / (a * b * (b - a))
