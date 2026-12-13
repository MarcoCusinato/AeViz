import argparse

from AeViz.utils.files.path_utils import (
    get_postprocessing_checkpoints,
    set_checkpoints,
)


def main(args=None):
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--1D",
        type=int,
        dest="d1",
        default=None,
        help="Sets the number of files to postporcess before a checkpoint"
        " for 1D simulations.",
    )
    parser.add_argument(
        "--2D",
        type=int,
        dest="d2",
        default=None,
        help="Sets the number of files to postporcess before a checkpoint"
        " for 2D simulations.",
    )
    parser.add_argument(
        "--3D",
        dest="d3",
        type=int,
        default=None,
        help="Sets the number of files to postporcess before a checkpoint"
        " for 3D simulations.",
    )
    args = parser.parse_args()
    checkpoints = get_postprocessing_checkpoints()
    d1 = args.d1
    d2 = args.d2
    d3 = args.d3
    set_checkpoints(
        OneD=d1 if d1 is not None else checkpoints[1],
        TwoD=d2 if d2 is not None else checkpoints[2],
        ThreeD=d3 if d3 is not None else checkpoints[3],
    )


if __name__ == "__main__":
    main()
