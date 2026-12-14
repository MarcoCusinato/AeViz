from __future__ import annotations

import os

import h5py
import numpy as np

from AeViz.units import u
from AeViz.units.aerray import aerray
from AeViz.utils.files.path_utils import check_existence


def time_array(simulation):
    """
    Get the time array of the local simulation output.
    """
    from AeViz.utils.files.file_utils import save_hdf

    if check_existence(simulation, "time.h5"):
        data = h5py.File(os.path.join(simulation.storage_path, "time.h5"), "r")
        time_array = aerray(
            data["time"][...], u.s, "time", r"$t$", None, [None, None]
        )
        if "processed" in data:
            processed_hdf = data["processed"][...]
            processed_hdf = [ff.decode("utf-8") for ff in processed_hdf]
            data.close()
        else:
            processed_hdf = simulation.hdf_file_list[: len(time_array)]
            data.close()
            save_hdf(
                os.path.join(simulation.storage_path, "time.h5"),
                ["time", "processed"],
                [time_array.value, processed_hdf],
            )

        if processed_hdf[-1] == simulation.hdf_file_list[-1]:
            return time_array
        else:
            start_time = len(processed_hdf)
    else:
        start_time = 0
        processed_hdf = []
    total_index = len(simulation.hdf_file_list[start_time:])
    for progress_index, file_name in enumerate(
        simulation.hdf_file_list[start_time:]
    ):
        try:
            time_array = np.concatenate(
                (time_array, simulation.time(file_name))
            )
        except:
            time_array = simulation.time(file_name)
        processed_hdf.append(file_name)
    save_hdf(
        os.path.join(simulation.storage_path, "time.h5"),
        ["time", "processed"],
        [time_array.value, processed_hdf],
    )
    time_array.set("time", r"$t$", None, [None, None])
    return time_array
