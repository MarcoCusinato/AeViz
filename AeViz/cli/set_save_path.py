import argparse

from AeViz.utils.files.path_utils import set_storage_path


def main(args=None):
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--storage-path",
        default="local",
        nargs="+",
        help="Changes the default storage path. Allowed path are "
        "'simulation' and 'local'. 'simulation' stores the postprocessing"
        " in the simulation folder, 'local' stores it in the home directory. "
        "Can be supplied both.",
    )
    args = parser.parse_args()
    set_storage_path(args.storage_path)


if __name__ == "__main__":
    main()
