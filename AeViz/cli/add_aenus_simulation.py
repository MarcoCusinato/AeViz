import argparse

from AeViz.utils.files.path_utils import add_paths, list_of_paths


def main(args=None):
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--add-paths",
        nargs="+",
        type=str,
        help="Expected one or multiple paths in string format.",
    )
    parser.add_argument(
        "--add-paths-file",
        nargs="+",
        type=str,
        help="Expected one or multiple paths to file in string format.",
    )

    args = parser.parse_args()
    path_list = list_of_paths(args.add_paths_file, args.add_paths)
    add_paths(path_list)


if __name__ == "__main__":
    main()
