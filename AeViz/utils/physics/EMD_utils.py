import os
from collections import defaultdict

import h5py
import numpy as np
from numpy.fft import fftfreq
from PyEMD import EMD
from scipy.signal import butter, filtfilt, hilbert, savgol_filter
from sparse import COO

from AeViz.units import aerray, aeseries, u
from AeViz.utils.decorators.simulation import EMD_smooth


def polish_signal(GWs, frequency_cut):
    """
    Removes the high frequency in the signal by applying a butterworth
    filter
    """
    N = len(GWs.time)
    dt = np.mean(np.diff(GWs.time.value))
    if frequency_cut is None:
        freq = fftfreq(N, dt)
        frequency_cut = np.max(freq)
        return GWs, frequency_cut
    nyq = 0.5 / dt
    b, a = butter(4, frequency_cut / nyq, btype="low", analog=False)
    GWs.data[:] = filtfilt(b, a, GWs.data.value)
    return GWs, frequency_cut


def remove_residuals(GWs, time=None):
    """
    Remove residuals from the signal.
    """
    emd = EMD()
    if isinstance(GWs, aeseries):
        emd.emd(GWs.data.value, GWs.time.value)
        _, residual = emd.get_imfs_and_residue()
        GWs.data -= residual * GWs.data.unit
    elif time is not None:
        if isinstance(GWs, aerray) and isinstance(time, aerray):
            emd.emd(GWs.value, time.value)
            _, residual = emd.get_imfs_and_residue()
            lb, lm, nm = GWs.label, GWs.limits, GWs.name
            GWs -= residual * GWs.unit
            GWs.set(label=lb, limits=lm, name=nm)
        elif isinstance(GWs, np.ndarray) and isinstance(time, np.ndarray):
            emd.emd(GWs, GWs)
            _, residual = emd.get_imfs_and_residue()
            GWs -= residual
        else:
            raise TypeError("Not supported.")
    return GWs


def save_IMFs(res, path, time, IMFs, residue, args):
    """
    Save the IMFs and the residual.
    """
    if not isinstance(path, list):
        path = [path]
    for pp in path:
        file_name = os.path.join(
            pp, "EEMD", "IMFs_" + args.strain + "_" + str(res) + ".h5"
        )
        with h5py.File(file_name, "w") as f:
            f.create_dataset("time", data=time)
            f.create_dataset("f_cut", data=args.cut_freq)
            f.create_dataset("Noise_seed", data=args.nseed)
            f.create_dataset("sigma", data=args.sigma)
            f.create_dataset("Realizations", data=args.nres)
            f.create_dataset("IMFs", data=IMFs)
            f.create_dataset("Residue", data=residue)
            f.create_dataset("res_removed", data=args.remove_residual)


def compact_IMFs(path, strain, files):
    all_imfs = defaultdict(list)
    residue = []
    seeds = []
    resolutions = []
    sigma = []
    fcut = []
    res_removed = []
    if not isinstance(path, list):
        path = [path]
    for pp in path:
        folder_path = os.path.join(pp, "EEMD")
        IMF_name = "IMFs_" + strain + "_"
        for split in range(len(files)):
            with h5py.File(
                os.path.join(folder_path, IMF_name + str(split) + ".h5"), "r"
            ) as f:
                IMFs = f["IMFs"][...]
                time = f["time"][...]
                seeds.append(f["Noise_seed"][...])
                resolutions.append(f["Realizations"][...])
                sigma.append(f["sigma"][...])
                residue.append(f["Residue"][...])
                fcut.append(f["f_cut"][...])
                res_removed.append(f["res_removed"][...])
            for i_imf, imf in enumerate(IMFs):
                all_imfs[i_imf].append(imf)
        all_imfs = dict(all_imfs)
        residue = np.array(residue).mean(axis=0)
        IMFs = np.array(
            [np.array(imfs).mean(axis=0) for imfs in all_imfs.values()]
        )

        out_file = os.path.join(pp, "IMFs_" + strain + ".h5")
        if os.path.exists(out_file):
            choice = input(
                "File already exists, do you want to overwrite it? "
                "(y/out_file_name): "
            )
            if choice == "y":
                pass
            else:
                out_file = os.path.join(pp, choice)
        with h5py.File(out_file, "w") as f:
            f.create_dataset("time", data=time)
            f.create_dataset("IMFs", data=IMFs)
            f.create_dataset("Residue", data=residue)
            f.create_dataset("Noise_seed", data=seeds)
            f.create_dataset("Realizations", data=resolutions)
            f.create_dataset("sigma", data=sigma)
            f.create_dataset("f_cut", data=fcut)
            f.create_dataset("res_removed", data=res_removed)


## METHODS for the HHT spectrum
def HHT_hist_bins(time, scale="linear", mode="time", bins=None):
    """
    Compute the bins for the HHT histogram.
    """
    if mode == "time":
        min_value = time.min()
        max_value = time.max()
    elif mode == "frequency":
        min_value = 0
        max_value = fftfreq(time.size, time[1] - time[0]).max()
    else:
        raise ValueError("Mode must be either time or frequency.")
    if bins is None:
        bins = np.sqrt(time.size) + 1
    if mode == "time" and bins > 1001:
        bins = 1001
    elif mode == "frequency" and bins > 100:
        bins = 100
    bins = int(bins)
    if scale == "linear":
        bin_edge = np.linspace(min_value, max_value, bins)
    elif scale == "log":
        bin_edge = np.logspace(np.log10(min_value), np.log10(max_value), bins)
    else:
        raise ValueError("Scale must be either linear or log.")

    bin_centre = (bin_edge[1:] + bin_edge[:-1]) / 2
    return bin_edge, bin_centre


@EMD_smooth
def instant_ampl(IMFs, **kwargs):
    """
    Compute the istantaneous amplitude of the signal.
    """
    iampl = np.zeros((len(IMFs[0].data), len(IMFs)))
    for i, IMF in enumerate(IMFs):
        iampl[:, i] = np.abs(hilbert(IMF.data.value))
    iampl = np.squeeze(iampl)
    return iampl


@EMD_smooth
def instant_freq(IMFs, **kwargs):
    """
    Compute the istantaneous frequency of the signal.
    """
    dt = IMFs[0].time[1] - IMFs[0].time[0]
    sample_frequency = 1 / dt.value
    phase = np.zeros((len(IMFs[0].data), len(IMFs)))
    for i, IMF in enumerate(IMFs):
        analytic_signal = hilbert(IMF.data.value)
        iphase = np.unwrap(np.angle(analytic_signal), axis=0)
        phase[:, i] = savgol_filter(iphase, 3, 1, deriv=1, axis=0)
    ifreq = phase / (2.0 * np.pi) * sample_frequency
    ifreq = np.squeeze(ifreq)
    return ifreq


def HHT_spectra_single_if(IF, IA, frequency_edges, time_edges):
    n_f = len(frequency_edges) - 1
    n_t = len(time_edges) - 1

    t = np.arange(IF.size)
    t_inds = np.digitize(t, time_edges) - 1
    f_inds = np.digitize(IF, frequency_edges) - 1

    mask = (
        (IF >= frequency_edges[0])
        & (IF < frequency_edges[-1])
        & (t_inds >= 0)
        & (t_inds < n_t)
    )

    coordinates = np.vstack([f_inds[mask], t_inds[mask]])
    spectra = COO(coordinates, IA[mask], shape=(n_f, n_t))
    return spectra.todense()


def HHT_spectra(IMFs, tbins=None, fbins=None, **kwargs):
    IF = instant_freq(IMFs, **kwargs)
    IA = instant_ampl(IMFs, **kwargs)
    time = IMFs[0].time.value

    time_edges_phys, time_centre = HHT_hist_bins(time, mode="time", bins=tbins)
    freq_edges, freq_centre = HHT_hist_bins(time, mode="frequency", bins=fbins)

    # convert physical time edges to sample-index units
    time_edges = np.interp(time_edges_phys, time, np.arange(time.size))
    # make sure the last sample is included in the last bin
    time_edges[-1] = time.size

    if IF.ndim == 1:
        IF = IF[:, None]
        IA = IA[:, None]

    spectra = None
    for i in range(IF.shape[1]):
        sp = HHT_spectra_single_if(IF[:, i], IA[:, i], freq_edges, time_edges)
        spectra = sp if spectra is None else spectra + sp

    return aeseries(
        aerray(
            spectra,
            u.cm,
            "Amplitude_spectrum",
            r"Amplitude",
            "magma",
            [0, spectra.max() * 0.45],
            False,
        ),
        time=aerray(
            time_centre,
            IMFs[0].time.unit,
            IMFs[0].time.name,
            IMFs[0].time.label,
            IMFs[0].time.cmap,
            IMFs[0].time.limits,
        ),
        frequency=aerray(
            freq_centre, u.Hz, "frequency", r"$f$", None, [0, 2000]
        ),
    )


def get_IMFs(storage_path, strain):
    """
    Loads the IMFs and the residue from the storage path.
    """
    save_path = os.path.join(storage_path, "IMFs_" + strain + ".h5")
    if not os.path.exists(save_path):
        raise FileNotFoundError(
            "File not found. Please compute the IMFs first."
        )
    with h5py.File(save_path, "r") as f:
        IMFs = f["IMFs"][...]
        time = f["time"][...]
        res = f["Residue"][...]
    return time, IMFs, res


def change_label(label, mode):
    if mode == "IF":
        if "IMF" in label:
            return label.replace("IMF", "IF")
        elif "Res" in label:
            return r"IF$_{\mathrm{Res}}$"
        else:
            return r"IF$_{" + label + r"}$"
    elif mode == "IA":
        if "IMF" in label:
            return label.replace("IMF", "IA")
        elif "Res" in label:
            return r"IA$_{\mathrm{Res}}$"
        else:
            return r"IA$_{" + label + r"}$"
    else:
        raise TypeError(f"{mode} mode not recognized")


def change_name(name, mode):
    if mode == "IF":
        if "IMF" in name:
            return name.replace("IMF", "IF")
        elif "Res" in name:
            return "IFRes"
        else:
            return "IF" + name
    elif mode == "IA":
        if "IMF" in name:
            return name.replace("IMF", "IA")
        elif "Res" in name:
            return "IARes"
        else:
            return "IA" + name
    else:
        raise TypeError(f"{mode} mode not recognized")
