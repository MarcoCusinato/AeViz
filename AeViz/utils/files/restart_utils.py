import os

import h5py

from AeViz.utils.files.file_utils import load_dataset
from AeViz.utils.files.path_utils import check_existence


def sync_postprocessing(simulation, files_list):
    """Cut all the files to the shortest processed_hdf list."""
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
    if not step_name.endswith(".h5"):
        step_name = step_name + ".h5"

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

    def cut_recursively(group, index):
        keys = list(group.keys())
        for key in keys:
            if key == "gcells":
                continue
            if isinstance(group[key], h5py.Dataset):
                cut_and_replace_dset(group, key, index)
            elif isinstance(group[key], h5py.Group):
                cut_recursively(group[key], index)

    for fl in files_list:
        stor_path = simulation.storage_path
        if not isinstance(stor_path, list):
            stor_path = [stor_path]
        for ss in stor_path:
            file_path = os.path.join(ss, fl)
            if not os.path.exists(file_path):
                continue
            with h5py.File(file_path, "a") as data:
                processed_hdf = [
                    ff.decode("utf-8") for ff in data["processed_hdf"][...]
                ]
                if step_name not in processed_hdf:
                    data.close()
                    raise ValueError(
                        f"{step_name} has nevere being processed. R u sure?"
                    )
                index_hdf = processed_hdf.index(step_name)
                cut_recursively(data, index_hdf)
