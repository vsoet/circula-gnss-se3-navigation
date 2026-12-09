"""Reference primitives for a civilian, offline navigation benchmark."""
import math
from bisect import bisect_right

TAU = math.tau


def wrap(angle):
    """Map to [-pi, pi), with consistent branch behavior."""
    if not math.isfinite(angle):
        raise ValueError("nonfinite phase")
    return (angle + math.pi) % TAU - math.pi


def log_circula(u, v, concentration, location=0.0):
    """Log wrapped-Cauchy density relative to product uniform measure."""
    if not 0.0 <= concentration < 1.0:
        raise ValueError("concentration must be in [0, 1)")
    r = concentration
    d = wrap(wrap(u) - wrap(v) - wrap(location))
    return (math.log1p(-r) + math.log1p(r)
            - math.log((1.0-r)**2 + 4.0*r*math.sin(d/2.0)**2))


def circular_mutual_information(concentration):
    """Population MI (nats) of the wrapped-Cauchy family with uniform margins."""
    if not 0.0 <= concentration < 1.0:
        raise ValueError("concentration must be in [0, 1)")
    return -math.log1p(-concentration**2)


def double_difference_covariance(single_difference_variances, reference):
    """D diag(v) D^T, assuming independent errors before sharing a reference."""
    vs = tuple(single_difference_variances)
    if len(vs) < 2 or not 0 <= reference < len(vs):
        raise ValueError("need two or more satellites and a valid reference")
    if not all(math.isfinite(v) and v > 0.0 for v in vs):
        raise ValueError("variances must be finite and positive")
    other = [i for i in range(len(vs)) if i != reference]
    return tuple(tuple(vs[reference] + (vs[i] if i == j else 0.0)
                       for j in other) for i in other)


def causal_index(availability_ns, decision_ns, max_age_ns):
    """Most recent already-available record on one verified integer time scale."""
    if max_age_ns < 0 or any(a >= b for a, b in
                            zip(availability_ns, availability_ns[1:])):
        raise ValueError("require increasing availability and nonnegative max age")
    index = bisect_right(availability_ns, decision_ns) - 1
    if index < 0 or decision_ns - availability_ns[index] > max_age_ns:
        return None
    return index
