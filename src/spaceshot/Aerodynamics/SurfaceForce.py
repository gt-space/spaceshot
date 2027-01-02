import numpy as np
from fullflow import (
    Component,
    Network,
    State,
    StateArray,
)

from .Interpolation import cell, interpolate


class SurfaceForce(Component):
    """Force of the air on one fin or canard, and its moment about the reference point, in body axes.

    The surface is a Part of a Layout. The force follows it where it is turned or moved.

    The table is of these, in this order, with the angles in radians:

        mach
        angle       of attack, between the body and the air, where the surface is
        wind        around the body, from the surface to the side that faces the wind
        deflection  of the surface from the body axis

    and its last axis has these four:

        normal      coefficient of the force across the surface
        axial       coefficient of the force toward the tail
        station     how far behind the origin they act
        radius      how far out from the body axis they act

    A positive deflection or normal force gives a positive roll. Rolling changes the angle that the air
    meets a surface at, as a deflection does, so it is part of the deflection. An angle past the end of
    the table uses the last one.

    The strength multiplies the normal force. The velocity is through the air, and for the reference point."""

    def __init__(
        self,
        name: str,
        network: Network,
        surface: Component,
        mach_table: State,
        angle_table: State,
        wind_table: State,
        deflection_table: State,
        table: State,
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

    def evaluate_states(self):

        axis = self.body_axis.value
        orientation = self.surface.orientation.value
        position = self.surface.center_of_gravity.value - self.reference_point.value
        omega = self.angular_velocity.value

        # ---- As Drawn: Away From the Body, and Around It ---- #
        center = self.surface.center.value
        drawn_outward = center - (center @ axis) * axis
        drawn_outward = drawn_outward / np.sqrt(drawn_outward @ drawn_outward)

        # ---- Where the Surface Points Now ---- #
        normal = orientation @ np.cross(axis, drawn_outward)
        forward = orientation @ axis
        outward = orientation @ drawn_outward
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
        machs = self.mach_table.value

        if not machs[0] <= mach <= machs[-1]:
            raise ValueError(f"{self.name}: Mach {mach:.3f} is outside the map ({machs[0]:g} to {machs[-1]:g})")

        cells = (
            cell(machs, mach),
            cell(self.angle_table.value, angle_of_attack),
            cell(self.wind_table.value, wind_angle),
            cell(self.deflection_table.value, deflection),
        )
        normal_coefficient, axial_coefficient, station, radius = interpolate(self.table.value, cells)

        # ---- Force and Moment ---- #
        center_of_pressure = radius * drawn_outward - station * axis
        arm = position + orientation @ (center_of_pressure - center)

        force = self.dynamic_pressure.value * self.reference_area.value * (
            self.strength.value * normal_coefficient * normal - axial_coefficient * axis
        )

        self.force.value = force
        self.moment.value = np.cross(arm, force)
