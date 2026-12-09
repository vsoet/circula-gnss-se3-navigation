"""Planar relative odometry for offline civilian ground-vehicle replay.

Heading is measured counterclockwise from the first horizontal axis.
Yaw rate must already be mapped to that frame; wheel speed is in m/s.
This is not a full inertial navigation system and does not infer altitude.
"""
from bisect import bisect_right
from math import cos, isfinite, sin


def advance(x, y, yaw, speed, rate, dt):
    if not all(map(isfinite, (x, y, yaw, speed, rate, dt))) or dt < 0 or speed < 0:
        raise ValueError("position, yaw and sample must be finite; speed and dt >= 0")
    half = 0.5 * rate * dt
    factor = 1.0 if abs(half) < 1e-8 else sin(half) / half
    arc = speed * dt * factor
    return x + arc * cos(yaw + half), y + arc * sin(yaw + half), yaw + 2.0 * half


class WheelYawTape:
    """Increment from left-endpoint samples with an explicit staleness limit.

    The supplied times are modelled sample-availability times on one integer
    clock. Missing/unknown duration is never silently interpolated or bridged.
    A gap ending after a query does not invalidate an earlier query whose
    last sample is still fresh.
    """

    def __init__(self, samples):
        self.samples = tuple(samples)
        self.times = tuple(row[0] for row in self.samples)
        if not self.times or any(not isinstance(t, int) for t in self.times):
            raise ValueError("expected integer nanosecond samples")
        if any(a >= b for a, b in zip(self.times, self.times[1:])):
            raise ValueError("timestamps must increase strictly")
        if any(not (isfinite(w) and isfinite(v) and v >= 0) for _, w, v in self.samples):
            raise ValueError("expected finite gyro and nonnegative wheel speed")

    def propagate(self, begin, end, state, *, sign, bias, max_age_ns):
        if (not isinstance(begin, int) or not isinstance(end, int) or end < begin
                or not isinstance(max_age_ns, int) or max_age_ns <= 0
                or sign not in (-1, 1) or not isfinite(bias)):
            raise ValueError("invalid replay timing or gyro calibration")
        state = tuple(state)
        if len(state) != 3 or not all(map(isfinite, state)):
            raise ValueError("expected finite planar position and heading")
        i = bisect_right(self.times, begin) - 1
        if i < 0:
            return None
        if begin == end:
            return state
        current = begin
        while current < end:
            stamp, raw_yaw, speed = self.samples[i]
            stop = end if i + 1 == len(self.times) else min(end, self.times[i + 1])
            if stop - stamp > max_age_ns:
                return None
            state = advance(*state, speed, sign * (raw_yaw - bias), (stop-current)*1e-9)
            current = stop
            i += 1
        return state
