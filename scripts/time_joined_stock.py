"""Pair tool replays across binaries and time the new stock map separately."""

import argparse
from pathlib import Path

from time_joined_gradients import run
from validate_joined_stock_motion import request


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("baseline", type=Path)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run([args.baseline, args.binary], args.output, request)
