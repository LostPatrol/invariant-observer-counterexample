"""Verify the fixed-gain irregular-sampling counterexample using exact arithmetic."""

from fractions import Fraction


def main():
    """Check the printed gain rule and certify a cycle multiplier below minus one."""
    velocity_gain = Fraction(1, 20)
    gravity_gain = Fraction(1, 4)
    magnetic_gain = Fraction(1, 2)
    short_gap, long_gap = Fraction(1, 200), Fraction(1, 10)
    # Apply the short-gap block first in the periodic schedule.
    schedule = (short_gap,) * 31 + (long_gap,) * 11
    minimum, maximum = gravity_gain * short_gap, gravity_gain * long_gap

    # Rearrange the printed square-root gain condition before squaring.
    assert 0 < velocity_gain < 1 and 0 < magnetic_gain < 1
    assert 0 < 1 - maximum and (1 - maximum) ** 2 > 1 - velocity_gain
    # The Jury conditions hold over the full fixed-gap interval.
    assert 0 < minimum <= maximum < 2 * (2 - velocity_gain)

    a, b, c, d = Fraction(1), Fraction(0), Fraction(0), Fraction(1)
    for gap in schedule:
        x = gravity_gain * gap
        diagonal = 1 - velocity_gain - x
        a, b, c, d = diagonal * a + x * c, diagonal * b + x * d, c - a, d - b

    trace, determinant = a + d, a * d - b * c
    assert determinant == (1 - velocity_gain) ** len(schedule)
    assert trace < Fraction(-8, 5) and 0 < determinant < Fraction(3, 25)
    # The monic characteristic polynomial tends to positive infinity at minus infinity.
    assert 1 + trace + determinant < Fraction(-12, 25)
    print("PASS: all frozen gaps are Schur and the periodic schedule has a multiplier below -1")


if __name__ == "__main__":
    main()
