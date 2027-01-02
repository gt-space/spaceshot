from fullflow import (
    Component,
    Network,
    State,
)


class TotalImpulse(Component):
    """Adds up thrust over time."""

    def __init__(
        self,
        name: str,
        network: Network,
        thrust: State,
        total_impulse: State = 0.0,
    ):
        self.setup()

    @property
    def dynamics(self):
        return [(self.total_impulse, self.thrust)]
