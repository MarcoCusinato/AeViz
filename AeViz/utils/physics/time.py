from tqdm import tqdm

from AeViz.utils.files.file_utils import (
    load_dataset,
    save_merge_dictionary_hdf,
)
from AeViz.utils.files.path_utils import check_existence


def time_array(simulation):
    """
    Get the time array of the local simulation output.
    """

    if check_existence(simulation, "time.h5"):
        time_array = load_dataset(
            simulation.storage_path, "time.h5", "time", False
        )
        processed_hdf = load_dataset(
            simulation.storage_path, "time.h5", "processed_hdf", False
        )
        if processed_hdf[-1] == simulation.hdf_file_list[-1]:
            return time_array
        else:
            start_time = len(processed_hdf)
    else:
        start_time = 0
        processed_hdf = []
    file_list = simulation.hdf_file_list[start_time:]
    pbar = tqdm(
        file_list,
        "Storing timeseries",
        total=(len(file_list)),
        colour="#00fff7",
    )
    tm = []
    for file_name in pbar:
        tm.append(simulation.time(file_name))
        processed_hdf.append(file_name)
    save_merge_dictionary_hdf(
        simulation,
        (tm, {}, processed_hdf),
        simulation.storage_path,
        "time.h5",
        None,
    )
    return load_dataset(simulation.storage_path, "time.h5", "time", False)
