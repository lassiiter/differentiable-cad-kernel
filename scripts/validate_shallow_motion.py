"""The nine outliers of the round 71 shallow penetration study."""

from probe_floor_sampling import sizes, varied
from validate_blind_motion import main

MISSES = (0, 26, 32, 34, 48, 60, 68, 83, 90)


def cohort(reserved=False):
    if reserved:
        raise ValueError("development inputs only")
    for i, x in enumerate((*sizes(), *varied())):
        if i in MISSES:
            yield x, 1


if __name__ == "__main__":
    main(cohort, None)
