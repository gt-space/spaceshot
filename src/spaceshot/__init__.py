"""
spaceshot: 6DOF flight simulation for rockets, solved together with its fluid systems.
"""

__version__ = "0.0.1"

from spaceshot.Aerodynamics import AxialForce, Freestream, MachTable, NormalForce, StationAirflow
from spaceshot.Dynamics import Body, Coriolis
from spaceshot.Environment import Earth, Gravity, Location
from spaceshot.Layout import Inertia, Layout, LayoutGenerator
from spaceshot.ProgressBar import ProgressBar


__all__ = [
    "AxialForce",
    "Body",
    "Coriolis",
    "Earth",
    "Freestream",
    "Gravity",
    "Inertia",
    "Layout",
    "LayoutGenerator",
    "Location",
    "MachTable",
    "NormalForce",
    "ProgressBar",
    "StationAirflow",
]
