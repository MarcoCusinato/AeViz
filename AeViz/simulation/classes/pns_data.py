import os

from AeViz.utils.files.file_utils import load_dataset


class PNSData:
    def __init__(self, path):
        self.__fname = "PNS_postprocessing.h5"
        if isinstance(path, list):
            for pp in path:
                if os.path.exists(os.path.join(pp, self.__fname)):
                    self.__full_path = os.path.join(pp, self.__fname)
                    self.__path = pp
                    break
        else:
            if os.path.join(path, "PNS_postprocessing.h5"):
                self.__full_path = os.path.join(path, "PNS_postprocessing.h5")
                self.__path = path
        if not hasattr(self, "__full_path"):
            raise ValueError(
                "PNS postprocessing does not exist, please run the 'Supernova postprocessing'."
            )

    def inertia_moment(self):
        return load_dataset(self.__path, self.__fname, "/global/I", True)
