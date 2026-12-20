"""The nine outliers of the round 71 shallow penetration study."""

import random

from probe_blind_limits import depth_limit
from probe_floor_sampling import sizes, varied
from validate_blind_motion import main

SEED = 721946
MISSES = (0, 26, 32, 34, 48, 60, 68, 83, 90)


def cohort(reserved=False):
    if reserved:
        draw = random.Random(SEED).uniform
        for i in range(16):
            big, r = draw(4., 7.), draw(1., 1.8)
            y = (-1)**(i//2)*draw(0., .45) if i % 2 else 0.
            z, spin, pose, tx = draw(6., 10.), draw(3., 81.), draw(-60., 60.), draw(-4., 4.)
            tilt = (-1)**(i//8)*draw(3., 10.) if i % 4 >= 2 else 0.
            floor = -depth_limit(y, tilt, big, r)+draw(.001, .025)
            yield [big, r, y, z, spin, pose, tx, tilt, floor, draw(9., 12.)], (-1)**(i//4)
        return
    for i, x in enumerate((*sizes(), *varied())):
        if i in MISSES:
            yield x, 1


if __name__ == "__main__":
    main(cohort, SEED)
