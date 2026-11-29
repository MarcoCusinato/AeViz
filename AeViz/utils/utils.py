from __future__ import annotations

import os
import re

import h5py
import numpy as np

from AeViz.units import u
from AeViz.units.aerray import aerray

## CHECKPOINTS FOR COMPUTING LOCAL QUANTITIES
checkpoints = {1: 50, 2: 50, 3: 5}


def progressBar(count_value, total, suffix=""):
    """
    Display a progress bar in the terminal.
    """
    import sys

    bar_length = 100
    filled_up_Length = round(bar_length * count_value / float(total))
    percentage = round(100.0 * count_value / float(total), 1)
    bar = "#" * filled_up_Length + "-" * (bar_length - filled_up_Length)
    sys.stdout.write("[{}] {}{} ...{}\r".format(bar, percentage, "%", suffix))
    sys.stdout.flush()


def check_existence(simulation, file_name):
    """
    Check if the radius calculation has already been performed or at
    least partially performed.
    """
    stor_path = simulation.storage_path
    if isinstance(stor_path, list):
        for ss in stor_path:
            ex = bool(os.path.exists(os.path.join(ss, file_name)))
            if ex:
                return True
        return False

    return bool(os.path.exists(os.path.join(stor_path, file_name)))


def time_array(simulation):
    """
    Get the time array of the local simulation output.
    """
    from AeViz.utils.files.file_utils import save_hdf

    if check_existence(simulation, "time.h5"):
        data = h5py.File(os.path.join(simulation.storage_path, "time.h5"), "r")
        time_array = aerray(data["time"][...], u.s, "time", r"$t$", None, [None, None])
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
    for progress_index, file_name in enumerate(simulation.hdf_file_list[start_time:]):
        try:
            time_array = np.concatenate((time_array, simulation.time(file_name)))
        except:
            time_array = simulation.time(file_name)
        progressBar(progress_index, total_index, "Storing timeseries")
        processed_hdf.append(file_name)
    save_hdf(
        os.path.join(simulation.storage_path, "time.h5"),
        ["time", "processed"],
        [time_array.value, processed_hdf],
    )
    time_array.set("time", r"$t$", None, [None, None])
    return time_array


def units_from_string(string: str) -> u:
    """
    Convert strings into unit

    Parameters
    ----------
    string : str
        string containing the unit as given by str(Unit)

    Returns
    -------
    u
        unit
    """
    unit = u.dimensionless_unscaled
    if len(string) == 0:
        return unit

    units = string.split(" / ")
    if len(units) == 1:
        num_unit = units[0]
        den_unit = ""
    else:
        num_unit = units[0]
        den_unit = units[1]
    if den_unit.startswith("(") and den_unit.endswith(")"):
        den_unit = den_unit[1:-1]
    num_unit = num_unit.split(" ")
    den_unit = den_unit.split(" ")
    num_unit = [nu for nu in num_unit if len(nu) > 0]
    den_unit = [du for du in den_unit if len(du) > 0]
    pattern = re.compile(r"^([A-Za-z]+)(?:\(([^)]+)\)|(\d+(?:\.\d+)?))?$")
    for uu in num_unit:
        m = pattern.fullmatch(uu)
        if m is None:
            continue
        uuu = m.group(1)
        exp = m.group(2) or m.group(3)
        if exp is None:
            exp = 1
        elif "/" in exp:
            a, b = exp.split("/")
            exp = float(a) / float(b)
        else:
            exp = float(exp)
        unit *= getattr(u, uuu) ** exp
    for uu in den_unit:
        m = pattern.fullmatch(uu)
        if m is None:
            continue
        uuu = m.group(1)
        exp = m.group(2) or m.group(3)
        if exp is None:
            exp = 1
        elif "/" in exp:
            a, b = exp.split("/")
            exp = float(a) / float(b)
        else:
            exp = float(exp)
        unit /= getattr(u, uuu) ** exp
    return unit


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
