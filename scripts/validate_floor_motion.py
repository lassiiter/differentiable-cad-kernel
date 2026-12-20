"""Motion close to the limiting depth of a single opening."""

import random

from probe_blind_limits import depth_limit
from probe_floor_slopes import inputs
from validate_blind_motion import main


SEED = 719023


def cohort(reserved=False):
    if not reserved:
        yield from inputs()
        return
    draw = random.Random(SEED).uniform
    for i in range(16):
        big, r = draw(4.6, 5.4), draw(1.2, 1.6)
        y = (-1)**(i//2)*draw(.05, .40)*(big-r)
        z, spin, pose, tx = draw(6.5, 9.5), draw(7., 68.), draw(-51., 51.), draw(-4., 4.)
        tilt = (-1)**(i//4)*draw(14., 30.)
        floor = (-1)**(i//8)*(depth_limit(y, tilt, big, r)-draw(.003, .09))
        yield [big, r, y, z, spin, pose, tx, tilt, floor, draw(9., 12.)], (-1)**i


if __name__ == "__main__":
    main(cohort, SEED)
