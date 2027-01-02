import numpy as np


def cell(points, value):
    """The place of a value among points that go up: the point after it, and how far it is there from the one before.

    A value past either end is taken as the end."""

    value = min(max(value, points[0]), points[-1])
    i = min(np.searchsorted(points, value, side="right"), len(points) - 1)

    return i, (value - points[i - 1]) / (points[i] - points[i - 1])


def interpolate(table, cells):
    """What a table of four values holds, at the cell of each. Its last axis is what it holds."""

    (i, a), (j, b), (k, c), (m, d) = cells
    _, second, third, fourth, outputs = table.shape
    numbers = table.reshape(-1, outputs)
    found = np.zeros(outputs)

    for first_place, x in ((i - 1, 1.0 - a), (i, a)):
        for second_place, y in ((j - 1, 1.0 - b), (j, b)):
            for third_place, z in ((k - 1, 1.0 - c), (k, c)):
                row = ((first_place * second + second_place) * third + third_place) * fourth + m
                found = found + x * y * z * ((1.0 - d) * numbers[row - 1] + d * numbers[row])

    return found
