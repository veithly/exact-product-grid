"""Exact mixed-radix orthant transforms and weighted upper tails."""
from dataclasses import dataclass
from fractions import Fraction
from math import prod

def _number(value):
    if isinstance(value, bool) or not isinstance(value, (int, Fraction)):
        raise TypeError("expected an integer or Fraction")
    return value

def orthant_zeta(shape, values, reverse_axes=()):
    """Return all exact orthant sums in flat, row-major order.

    At output index t, include input i precisely when i[a] <= t[a]
    for every forward axis, and i[a] >= t[a] for every reversed axis.
    An empty shape is a zero-dimensional grid with one entry.
    """
    shape = tuple(shape)
    if any(type(n) is not int or n < 1 for n in shape):
        raise ValueError("axis lengths must be strictly positive integers")
    reverse_axes = tuple(reverse_axes)
    if any(type(a) is not int or not 0 <= a < len(shape) for a in reverse_axes):
        raise ValueError("reverse axis index out of range")
    reverse = set(reverse_axes)
    result = [_number(v) for v in values]
    size = prod(shape)
    if len(result) != size:
        raise ValueError("value count must be the product of axis lengths")
    stride = 1
    for axis in range(len(shape)-1, -1, -1):
        n = shape[axis]
        block = n*stride
        backwards = axis in reverse
        indices = range(n-2, -1, -1) if backwards else range(1, n)
        delta = stride if backwards else -stride
        for base in range(0, size, block):
            for coord in indices:
                first = base + coord * stride
                for j in range(first, first+stride):
                    result[j] += result[j+delta]
        stride = block
    return result

@dataclass(frozen=True)
class Tail:
    """Tail result; cutoff_group_take is its selected fraction, in [0, 1]."""
    mass: Fraction
    score_integral: Fraction
    cutoff: object
    cutoff_group_mass: Fraction
    cutoff_group_take: Fraction

def upper_tail(entries, requested_mass):
    """Select the highest scores up to exactly requested_mass.

    Each input is (score, available_mass), with nonnegative available mass.
    Ties at the threshold use the same fraction of every tied entry.
    Return the exact integral sum(score * selected_mass), not the average.
    A zero load has no cutoff; the request may not exceed all available mass.
    """
    requested = Fraction(_number(requested_mass))
    if requested < 0:
        raise ValueError("requested mass must be nonnegative")
    groups = {}
    for score, mass in entries:
        score, mass = _number(score), _number(mass)
        if mass < 0:
            raise ValueError("available mass must be nonnegative")
        if mass:
            groups[score] = groups.get(score,0) + mass
    if requested > sum(groups.values()):
        raise ValueError("requested mass exceeds available mass")
    total = Fraction(0)
    remaining = requested
    if not requested:
        return Tail(requested,total,None,Fraction(0),Fraction(0))
    for score in sorted(groups, reverse=True):
        mass = Fraction(groups[score])
        if remaining <= mass:
            return Tail(requested,total+remaining*score,score,mass,remaining/mass)
        remaining -= mass
        total += mass*score
    raise AssertionError("positive validated load must have a cutoff")
