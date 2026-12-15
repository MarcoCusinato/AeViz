import os

import h5py
import numpy as np

from AeViz.utils.files.file_utils import load_dataset
from AeViz.utils.files.path_utils import check_existence


def sync_postprocessing(simulation, files_list):
    """Cut all the files to the shortest processed_hdf list."""
    if not isinstance(files_list, list):
        files_list = [files_list]
    if len(files_list) == 1:
        return
    processed = [
        load_dataset(simulation.storage_path, fl, "processed_hdf", False)
        if check_existence(simulation, fl)
        else []
        for fl in files_list
    ]
    shortest = min(len(pp) for pp in processed)
    longest = max(processed, key=len)
    if len(longest) > shortest:
        restart_from(simulation, longest[shortest], files_list)


def restart_from(simulation, step_name, files_list):
    """Remove step_name and everything after it from the given files."""
    if not step_name.endswith(".h5"):
        step_name = step_name + ".h5"
    if step_name not in simulation.hdf_file_list:
        raise ValueError(
            f"{step_name} is never been produced by this simulation."
        )
    t_cut = simulation.time(step_name).value

    def cut_and_replace_dset(group, key, index):
        old_group = group[key]

        ## save the important stuff
        attrs = dict(old_group.attrs)
        dtype = old_group.dtype
        compression = old_group.compression
        compression_opts = old_group.compression_opts
        shuffle = old_group.shuffle
        fletcher32 = old_group.fletcher32
        fillvalue = old_group.fillvalue

        truncated_data = old_group[..., :index]
        del group[key]
        new_group = group.create_dataset(
            key,
            data=truncated_data,
            dtype=dtype,
            compression=compression,
            compression_opts=compression_opts,
            shuffle=shuffle,
            fletcher32=fletcher32,
            fillvalue=fillvalue,
        )
        for nn, vv in attrs.items():
            new_group.attrs[nn] = vv

    def cut_recursively(group, index, n_time):
        for key in list(group.keys()):
            if key in ("gcells", "processed_hdf"):
                continue
            item = group[key]
            if isinstance(item, h5py.Group):
                cut_recursively(item, index, n_time)
            ## Only time dependent datasets (time is the last axis)
            elif item.ndim > 0 and item.shape[-1] == n_time:
                cut_and_replace_dset(group, key, index)

    stor_path = simulation.storage_path
    if not isinstance(stor_path, list):
        stor_path = [stor_path]
    for fl in files_list:
        for ss in stor_path:
            file_path = os.path.join(ss, fl)
            if not os.path.exists(file_path):
                continue
            with h5py.File(file_path, "a") as data:
                processed_hdf = [
                    ff.decode("utf-8") for ff in data["processed_hdf"][...]
                ]
                if step_name not in processed_hdf:
                    continue
                time = data["time"][...]
                ## Cut by time: skipped steps have no entry in the datasets
                cut_recursively(data, np.searchsorted(time, t_cut), len(time))
                cut_and_replace_dset(
                    data, "processed_hdf", processed_hdf.index(step_name)
                )
