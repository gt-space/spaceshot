import numpy as np


def cell(points, value):
    """The place of a value among points that go up: the point after it, and how far it is there from the one before."""

    i = min(np.searchsorted(points, value, side="right"), len(points) - 1)

    return i, (value - points[i - 1]) / (points[i] - points[i - 1])


def at(table, points, value, axis):
    """A table at one value of one of its axes."""

    i, u = cell(points, value)

    return (1.0 - u) * np.take(table, i - 1, axis) + u * np.take(table, i, axis)
