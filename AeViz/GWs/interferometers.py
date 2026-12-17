import os

from AeViz.utils.files.path_utils import local_storage_folder


class interferometer:
    def __init__(self, name, doi, url, location):
        self.name = name
        self.doi = doi
        self.url = url
        self.latitude, self.longitude = location
        self.__utils_path = os.path.join(
            local_storage_folder(), ".utils", "psd"
        )

    def __create_psd(self):
        print(self.url)

    def asd(self):
        psd_path = os.path.exists(self.__utils_path, self.name.lower())
        if not os.path.exists(psd_path):
            self.__create_psd()
