import h5py
from fullflow import (
    Component,
    Map,
    Network,
    State,
    StateArray,
)


OUTPUTS = (
    "force_forward", "force_outward", "force_around",
    "moment_forward", "moment_outward", "moment_around",
)


class SurfaceCoefficients(Component):
    """Force and moment coefficients of a surface, looked up in a map, along the directions of SurfaceAngles.

    The group of the map has one or more tables for the surface, which are added together. The outputs of a
    table can be force_forward, force_outward, force_around and the same three of moment. One that is left
    out is zero.

        inputs      what the tables can depend on, by the names of their axes, such as
                    {"mach": ..., "angle_of_attack": ..., "wind_angle": ...}. A table can use any of them.
        factors     what to multiply a table by, by its name. One that is not here is used as it is.

    An input past the end of a table uses the last one, but a Mach number there is an error."""

    def __init__(
        self,
        name: str,
        network: Network,
        map_file: State,
        map_group: State,
        inputs: State,
        factors: State = {},
        force_coefficients: StateArray[3] = None,
        moment_coefficients: StateArray[3] = None,
    ):
        self.setup()

        # Each table is a Map of its own, so that it can depend on anything
        totals = dict.fromkeys(OUTPUTS, 0.0)

        for table, axes in self.read_tables().items():
            coefficients = Map.from_hdf5(
                f"{name} {table}",
                network,
                map_file,
                group=f"{map_group}/{table}",
                inputs={axis: inputs[axis] if axis == "mach" else inputs[axis].clip(*ends) for axis, ends in axes.items()},
            )
            for output in coefficients.output_maps:
                totals[output] = totals[output] + factors.get(table, 1.0) * getattr(coefficients, output)

        totals = list(totals.values())
        self.force_coefficients <<= StateArray(totals[:3])
        self.moment_coefficients <<= StateArray(totals[3:])

    @property
    def ignored_export_attributes(self):
        return {"inputs", "factors"}

    def read_tables(self):
        """The axes of every table, and where each of them ends."""

        with h5py.File(self.map_file.value) as file:
            return {
                table: {axis: (float(points[0]), float(points[-1])) for axis, points in group["axes"].items()}
                for table, group in file[self.map_group.value].items()
            }
