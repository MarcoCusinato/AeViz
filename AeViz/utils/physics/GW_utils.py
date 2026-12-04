from __future__ import annotations

from typing import Literal

import numpy as np

from AeViz.GWs import GWstrain
from AeViz.simulation import Simulation
from AeViz.spherical_harmonics.spherical_harmonics import SphericalHarmonics
from AeViz.units import u
from AeViz.units.aeseries import aerray, aeseries
from AeViz.units.constants import constants as c
from AeViz.utils.files.file_utils import (
    create_series,
    load_hdf_to_dictionary,
)
from AeViz.utils.files.string_utils import merge_strings
from AeViz.utils.math_utils import IDL_derivative
from AeViz.utils.utils import check_existence

## ---------------------------------------------------------------------
## GW strain
## ---------------------------------------------------------------------


def GW_strain(
    sim_dim: int,
    column_change: int | None,
    data: np.ndarray,
    index: int | None,
    ref: int,
    distance: aerray | None,
    tob: aerray,
) -> GWstrain:
    """
    computes the gws from a log file of an Aenus CCSN simulation

    Parameters
    ----------
    sim_dim : int
        dimension of the simulation
    column_change : int | None
        row where the number of columns increases or reduces
    data : np.ndarray
        array containing time and quadrupolar tensor components
    index : int | None
        index indicating the end of the tail to compute the GW displacement
    ref : int
        sampling of the GW signal
    distance : aerray | None
        distance at which to simulate the waveform
    tob : aerray
        time of bounce

    Returns
    -------
    GWstrain
        _description_
    """
    assert sim_dim in [1, 2, 3], "Simulation MUST be 1, 2 or 3D."
    if distance and not isinstance(distance, aerray):
        distance = distance * u.cm
    if sim_dim == 1:
        return GW_strain_1D(data)
    elif sim_dim == 2:
        return GWstrain(
            correct_zero(2, GW_strain_2D(data[::ref, :]), index),
            u.s,
            u.cm,
            distance,
            False,
            tob,
        )
    else:
        GWs, comps = GW_strain_3D(data)
        if column_change is not None:
            GWs[:column_change, 1] = GW_strain_2D(data)[:column_change, 1]
            GWs[: column_change - 1, 2:] = np.zeros((column_change - 1, 3))
            GWs = match_remap(remove_3D_spikes(GWs, column_change), column_change)
            GWs = correct_zero(3, GWs[::ref, :], index)
            comps = comps[::ref, :]
        return GWstrain(
            GWs,
            u.s,
            u.cm,
            distance,
            False,
            tob,
            txx=comps[:, 0],
            tyy=comps[:, 1],
            tzz=comps[:, 2],
            txy=comps[:, 3],
            txz=comps[:, 4],
            tyz=comps[:, 5],
        )


def GW_strain_1D(data):
    print("No GW for you :'(")


def GW_strain_2D(data: np.ndarray) -> np.ndarray:
    """
    Computes the GW strain for a 2D simulation computed as the time
    derivative of the matter NE220.

    Parameters
    ----------
    data : np.ndarray
        File containing the evolution of the matter qudrupolar moment
        tensor
    Returns
    -------
    np.ndarray
        array containing in the first column the time and second the
        GW strain eveolution
    """
    const = -0.125 * np.sqrt(15 / np.pi)
    GWs = np.stack(
        (data[:, 2], const * IDL_derivative(data[:, 2], data[:, 5])), axis=-1
    )
    return GWs


def GW_strain_3D(data: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    r"""
    Computes the GW strain as the first time detivative of the
    quadrupolar tensor component as
    
    .. marh::
        h^{\mathrm{eqtr}}_{+} = 2 (h^{1}_{zz} - h^{1}_{yy}) \\
        h^{\mathrm{pole}}_{+} = 2 (h^{1}_{xx} - h^{1}_{yy}) \\
        h^{\mathrm{eqtr}}_{\times} = - 2 (h^{1}_{yz} + h^{1}_{zy}) \\
        h^{\mathrm{pole}}_{\times} = 2 (h^{1}_{xy} + h^{1}_{yx})  \\
    
    where
    .. math::
        h_{ij}= \frac{1}{D} \frac{\mathrm{d}}{\mathrm{d}t} t^1_{ij}
    
    It also returns the hij components
        

    Parameters
    ----------
    data : np.ndarray
        File containing the evolution of the matter qudrupolar moment
        tensor

    Returns
    -------
    tuple[np.ndarray, np.ndarray]
        contains the GW strains and the array of the second derivatives
        of the quadrupolar moment
    """
    hxx = IDL_derivative(data[:, 2], data[:, 9])
    hxy = IDL_derivative(data[:, 2], data[:, 10])
    hxz = IDL_derivative(data[:, 2], data[:, 11])
    hyy = IDL_derivative(data[:, 2], data[:, 13])
    hyx = IDL_derivative(data[:, 2], data[:, 12])
    hyz = IDL_derivative(data[:, 2], data[:, 14])
    hzz = IDL_derivative(data[:, 2], data[:, 17])
    hzy = IDL_derivative(data[:, 2], data[:, 16])

    GWs = np.stack(
        (
            data[:, 2],
            2 * (hzz - hyy),
            2 * (hxx - hyy),
            -2 * (hyz + hzy),
            2 * (hxy + hyx),
        ),
        axis=-1,
    )

    comp = np.stack((hxx, hyy, hzz, hxy, hxz, hyz), axis=-1)
    return GWs, comp


def correct_zero(sim_dim: int, GWs: np.ndarray, index: int | None) -> np.ndarray:
    """
    Some GWs display aconstant displacement from 0 due to high negative
    velocities at the outer boundary of the computational domain.
    This function aims at solve this problem by simply shifting the
    strain.

    Parameters
    ----------
    sim_dim : int
        dimensionality of the simulation
    GWs : np.ndarray
        data oredered as time, h+eq, h+pol, hxeq, hxpol
    index : int | None
        the index upon which find the diplacement

    Returns
    -------
    np.ndarray
        corrected GW signal
    """

    if sim_dim == 1:
        pass
    else:
        if index is None:
            return GWs
        if sim_dim == 2:
            GWs[:, 1] -= GWs[:index, 1].mean()
        else:
            for igws in range(1, GWs.shape[1]):
                GWs[:, igws] -= GWs[:index, igws].mean()
        return GWs


def remove_3D_spikes(GWs: np.ndarray, index: int) -> np.ndarray:
    """
    Around the 2D-3D matching there are spikes at least in some cases,
    let's try to remove them.

    Parameters
    ----------
    GWs : np.ndarray
        the GW strain with all polarisations and los
    index : int
        index of remapping

    Returns
    -------
    np.ndarray
        returns the GWs without spikes (hopefully)
    """
    for igws in range(1, GWs.shape[1]):
        for i in range(index - 50, index + 50):
            if GWs[i, igws] >= 1e3 or GWs[i, igws] <= -1e3:
                GWs[i, igws] = GWs[i - 1, igws]
    return GWs


def match_remap(GWs: np.ndarray, index: int) -> np.ndarray:
    """
    In some cases the pre bounce 2d evolution and the post 2d evolution
    of the GW signal are not matched because of high velocities at the
    outer boundary of the computational domain. We  try to match the two.

    Parameters
    ----------
    GWs : np.ndarray
        array containing the polarisations and the time
    index : int
        remap index

    Returns
    -------
    np.ndarray
        matched polarisations and time
    """
    for igws in range(1, GWs.shape[1]):
        diff = np.mean(GWs[index - 8 : index, igws]) - np.mean(
            GWs[index : index + 8, igws]
        )
        GWs[index:, igws] += diff
    return GWs


def universal_modes_relation(
    PNS_mass,
    PNS_radius,
    mode: Literal[
        "2f_torres",
        "2p1_torres",
        "2p2_torres",
        "2p3_torres",
        "2g1_torres",
        "2g2_torres",
        "2g3_torres",
    ],
    rhoC=None,
    pC=None,
):
    """
    Universal relations coming from:
        Torres-Forné+18 https://arxiv.org/pdf/1902.10048
        Sotani+21
    """
    modes = {
        "2f_torres": {
            "a": 0,
            "b": 1.41e5,
            "c": -4.23e6,
            "d": 0,
            "mexp": 0.5,
            "rexp": 3 / 2,
            "nm": "2f",
            "lb": r"$^2f$",
        },
        "2p1_torres": {
            "a": 0,
            "b": 2.205e5,
            "c": 4.63e6,
            "d": 0,
            "mexp": 0.5,
            "rexp": 3 / 2,
            "nm": "2p1",
            "lb": r"$^2p_1$",
        },
        "2p2_torres": {
            "a": 0,
            "b": 4.02e5,
            "c": 7.4e6,
            "d": 0,
            "mexp": 0.5,
            "rexp": 3 / 2,
            "nm": "2p2",
            "lb": r"$^2p_2$",
        },
        "2p3_torres": {
            "a": 0,
            "b": 6.21e5,
            "c": -1.9e6,
            "d": 0,
            "mexp": 0.5,
            "rexp": 3 / 2,
            "nm": "2p3",
            "lb": r"$^2p_3$",
        },
        "2g1_torres": {
            "a": 0,
            "b": 8.67e5,
            "c": -51.9e6,
            "d": 0,
            "mexp": 1,
            "rexp": 2,
            "nm": "2g1",
            "lb": r"$^2g_1$",
        },
        "2g2_torres": {
            "a": 0,
            "b": 5.88e5,
            "c": -86.2e6,
            "d": 4.67e10,
            "mexp": 1,
            "rexp": 2,
            "nm": "2g2",
            "lb": r"$^2g_2$",
        },
        "2g3_torres": {
            "a": 905,
            "b": -79.9,
            "c": -11000,
            "d": 0,
            "mexp": 0.5,
            "rexp": 3 / 2,
            "nm": "2g3",
            "lb": r"$^2g_3$",
        },
    }
    md = modes[mode]
    x = (
        PNS_mass.data.to(u.Msun).value ** md["mexp"]
        / PNS_radius.data.to(u.km).value ** md["rexp"]
    )
    if mode == "2g3_torres":
        x = x * pC.data[0, :].value / rhoC.data[0, :].value ** 2.5
    val = md["a"] + md["b"] * x + md["c"] * x**2 + md["d"] * x**3
    frequency = aerray(
        val, u.Hz, md["nm"], md["lb"], None, [val.min(), val.max()], False
    )
    return aeseries(frequency, time=PNS_mass.time.copy())


## ---------------------------------------------------------------------
## GW spectrogram
## ---------------------------------------------------------------------


def GWs_spectrogram(
    sim_dim: int, GWs: list[GWstrain], window_size: aerray, scale_to: str, **kwargs
) -> aeseries | list[aeseries]:
    """
    Computes the spectrograms of the GW strain

    Parameters
    ----------
    sim_dim : int
        dimension of the simulation
    GWs : list[GWstrain]
        GW strains for the line of sights and polarisations
    window_size : aerray
        windon lenght used to perform the STFT
    scale_to : str
        computation of the STFT scaled to magnitud or psd

    Returns
    -------
    aeseries | list[aeseries]
        list or single aeseries containing the frequency, time and
        modulo of the STFT.
    """
    assert sim_dim in [1, 2, 3], "Simulation MUST be 1, 2 or 3D."
    if sim_dim == 1:
        print("And also no spectrogram for you :'(\nごめんなさい")
        return None
    elif sim_dim == 2:
        return GWs.stft(window_size=window_size, scale_to=scale_to, **kwargs)
    else:
        return [
            h.stft(window_size=window_size, scale_to=scale_to, **kwargs) for h in GWs
        ]


## ---------------------------------------------------------------------
## SNR
## ---------------------------------------------------------------------


def compute_SNR(
    simulation: Simulation,
    detector: str,
    comp: Literal["eq", "pol"],
    distance: aerray = (u.kpc * 10),
    time_range: list[aerray] | None = None,
    mode: Literal["fft", "energy"] = "fft",
    evolution: bool = False,
    **kwargs,
) -> float | aeseries:
    """
    Computes the SNR at the given distance from a detrended, windowed
    and padded gw strain.

    Parameters
    ----------
    simulation : Simulation
        simulation object, allows to get the strains and the detectors
        psd
    detector : str
        name of the detector
    comp : Literal['eq', 'pol']
        line of sight to consider
    distance : aerray, optional
        distance from the source, by default (u.kpc *10)
    time_range : list[aerray] | None, optional
        portion of the waveform to consider, by default None
    mode : Literal['fft', 'energy'], optional
        type of charactyeristic strain to use, by default 'fft'
    evolution : bool, optional
        if the evolution of the SNR has to be returned, by default False
    **kwargs : specifically to be used for the windowing process or
               remove padding or detrending

    Returns
    -------
    tuple[float | aeseries, str]
        last value of the SNR or the cumulative integral plus the
        detector name
    """
    ## get the signal
    if simulation._Simulation__gws is None:
        simulation.GW_Amplitudes()
    GW_strain = simulation._Simulation__gws.copy()
    if time_range is not None:
        istart = np.argmax(GW_strain.time >= time_range[0])
        istop = np.argmax(GW_strain.time >= time_range[1])
        if istop == 0:
            istop = len(GW_strain.time)
        GW_strain = GW_strain[istart:istop]
    GW_strain.set_distance(distance)
    ## set some default parameters for the kwargs
    kwargs.setdefault("regularise", True)
    kwargs.setdefault("dt", None)
    kwargs.setdefault("n", None)
    kwargs.setdefault("pad", True)
    kwargs.setdefault("pad_value", 0)
    kwargs.setdefault("pad_length", (1 * u.s))
    kwargs.setdefault("apply_window", True)
    kwargs.setdefault("window_type", "hann")

    kwargs.setdefault("detrend", True)
    ## Detrend the  GW strain
    if kwargs["detrend"]:
        GW_strain.detrend()
    ## set up the fft configuration
    GW_strain.set_fft_config(**kwargs)
    ## get the detector and load it
    ASD = simulation.ASD(detector)
    GW_strain.load_asd(ASD)

    return (
        GW_strain.get_SNR(
            detector=ASD.data.name, los=comp, mode=mode, evolution=evolution
        ),
        detector,
    )


## ---------------------------------------------------------------------
## GWs strain from the postprocessing
## ---------------------------------------------------------------------


def calculate_h(
    simulation, D=1, THETA=np.pi / 2, PHI=0, save_checkpoints=True, **kwargs
):
    """
    Calculates the h cross and x from postprocessing quantities for
    every timestep of a simulation.
    Returns
        2D
            time: array of time step
            AE220: len(radius), len(time) array
            Full_strain: len(time) array
            PNS_nucleus_strain: len(time) array
            Convection_strain: len(time) array
            Oter_innercore_strain: len(time) array
        3D
            time
            [h_+, h_x]:  len(radius), len(time) array
            [h_+, h_x]_full: len(time)
            [h_+, h_x]_nucl: len(time)
            [h_+, h_x]_conv: len(time)
            [h_+, h_x]_out: len(time)
    """
    r1 = kwargs.setdefault("r1", None)
    r2 = kwargs.setdefault("r2", None)
    r3 = kwargs.setdefault("r3", None)
    radii = [r1, r2, r3]
    radii = [r for r in radii if r is not None]
    if not check_existence(simulation, "GWs_postprocessing.h5"):
        raise FileNotFoundError("Please run the 'GWs_postprocessing'.")
    data = load_hdf_to_dictionary(
        simulation.storage_path, "GWs_postprocessing.h5", None
    )
    if simulation.dim == 1:
        print("No GWs for you :'(")
        return None
    elif simulation.dim == 2:
        return __calculate_strain_2D(
            simulation, data, simulation.grid.radius.copy(), D, radii
        )
    elif simulation.dim == 3:
        return Qdot_timeseries(simulation, save_checkpoints, D, THETA, PHI, radii)


def __get_correction_evolution(simulation, r, radius, amplitude):
    ## get the correspondig radius
    if isinstance(r, str):
        rs = r.split("-")
        if len(rs) == 1:
            rr = rs[0]
            rt = "avg"
            rc = None
        elif len(rs) == 2:
            rr = rs[0]
            rt = rs[1] if rs[1] in ["avg", "max", "min"] else "avg"
            rc = rs[1] if rs[1] not in ["avg", "max", "min", "full"] else None
        elif len(rs) == 3:
            rr = rs[0]
            rt = (
                rs[1]
                if rs[1] in ["avg", "max", "min"]
                else rs[2]
                if rs[2] in ["avg", "max", "min"]
                else "avg"
            )
            rc = (
                rs[1]
                if rs[1] not in ["avg", "max", "min", "full"]
                else rs[2]
                if rs[2] not in ["avg", "max", "min", "full"]
                else None
            )
        r = (
            getattr(simulation, rr)(rad=rt)
            if rc is None
            else getattr(simulation, rr)(rad=rt, comp=rc)
        )
        rindex = np.argmax(radius[None, :] >= r.data[:, None], axis=-1)
        corr = amplitude[rindex, np.arange(amplitude.shape[1])]
        rindex = radius[:, None] * np.ones(r.data.shape)[None, :] <= r.data[None, :]
    elif isinstance(r, float):
        r = r * radius.unit
        rindex = np.argmax(radius >= r)
        corr = amplitude[rindex, :]
    elif isinstance(r, aerray):
        rindex = np.argmax(radius >= r)
        corr = amplitude[rindex, :]
    else:
        raise TypeError("Option not recognized")
    return corr, rindex


## 2D methods for computing the hydro strain


def __calculate_strain_2D(
    simulation,
    data,
    radius,
    D,
    radii,
):
    """
    Derives ancd fixes the constants of the strain.
    """
    const = (
        -0.125 * np.sqrt(15 / np.pi) * (c.G * 8 * np.pi**0.5 / (np.sqrt(15) * c.c**4))
    )
    if D is not None:
        if not isinstance(D, aerray):
            D = D * u.cm
        const /= D
        add_lb = r""
    else:
        add_lb = r"$\mathcal{D}$"
        D = 1 * u.dimensionless_unscaled
    time = data["time"]
    for key in data:
        if key in ["processed_hdf", "time", "corr", "matter_strain"]:
            continue
        cm, lb, lm, nm, lg = (
            data[key].cmap,
            data[key].label,
            data[key].limits,
            data[key].name,
            data[key].log,
        )
        data[key] = const * IDL_derivative(time, data[key])
        data[key].set(
            name=nm,
            label=merge_strings(add_lb, lb),
            limits=[lm[0] / D.value, lm[1] / D.value],
            log=lg,
            cmap=cm,
        )
    out_strains = [create_series(time, data["full_hpleq"])]
    if len(radii) == 1:
        if not radii[0] in [
            "PNS_core_radius-full",
            "PNS_radius-full",
            "innercore_radius-full",
            "shock_radius-full",
        ]:
            corr_r1, mask_r1 = __get_correction_evolution(
                simulation, radii, radius, data["corr"]
            )
            out_strains.extend(
                __compute_2D_partial_strain(
                    data["matter_strain"],
                    time,
                    None,
                    corr_r1,
                    None,
                    mask_r1,
                    const,
                    D,
                    add_lb,
                    r"$h_{+,\mathrm{eq,r1}}$",
                )
            )
        else:
            rr = (
                radii[0]
                .replace("-full", "")
                .replace("radius", "")
                .replace("PNS_core", "core")
                .lower()
                + "_hpleq"
            )
            out_strains.append(create_series(time, data[rr]))
    elif len(radii) == 2:
        if radii == ["PNS_core_radius-full", "PNS_radius-full"]:
            out_strains.extend(
                create_series(time, data["core_hpleq"], data["pns_env_hpleq"])
            )
        elif radii == ["PNS_core_radius-full", "innercore_radius-full"]:
            out_strains.extend(
                create_series(time, data["core_hpleq"], data["sonic_env_hpleq"])
            )
        elif radii == ["PNS_radius-full", "innercore_radius-full"]:
            out_strains.extend(
                create_series(time, data["pns_hpleq"], data["out_pns_hpleq"])
            )
        elif radii == ["PNS_radius-full", "shock_radius-full"]:
            out_strains.extend(
                create_series(time, data["pns_hpleq"], data["shocked_hpleq"])
            )
        else:
            corr_r1, mask_r1 = __get_correction_evolution(
                simulation, radii[0], radius, data["corr"]
            )
            out_strains.extend(
                __compute_2D_partial_strain(
                    data["matter_strain"],
                    time,
                    None,
                    corr_r1,
                    None,
                    mask_r1,
                    const,
                    D,
                    add_lb,
                    r"$h_{+,\mathrm{eq,r1}}$",
                )
            )
            corr_r2, mask_r2 = __get_correction_evolution(
                simulation, radii[1], radius, data["corr"]
            )
            out_strains.extend(
                __compute_2D_partial_strain(
                    data["matter_strain"],
                    time,
                    corr_r1,
                    corr_r2,
                    mask_r1,
                    mask_r2,
                    const,
                    D,
                    add_lb,
                    r"$h_{+,\mathrm{eq,r2}}$",
                )
            )
    elif len(radii) == 3:

        def __get_out_strain(sim, rr, rin, co, tm, cns, dd, add, mt_str):
            c1, m1 = __get_correction_evolution(
                simulation, rin.replace("full", "avg"), rr, co
            )
            c2, m2 = __get_correction_evolution(simulation, rr[-1], rr, co)
            otstr = __compute_2D_partial_strain(
                mt_str,
                tm,
                c1,
                c2,
                m1,
                m2,
                cns,
                dd,
                add,
                r"$h_{+,\mathrm{eq,out}}$",
            )
            return create_series(tm, otstr)

        if radii[:2] == ["PNS_core_radius-full", "PNS_radius-full"]:
            out_strains.extend(
                create_series(time, data["core_hpleq"], data["pns_env_hpleq"])
            )
            out_strains.extend(
                __get_out_strain(
                    simulation,
                    radius,
                    radii[1],
                    data["corr"],
                    time,
                    const,
                    D,
                    add_lb,
                    data["matter_strain"],
                )
            )
        elif radii[:2] == ["PNS_core_radius-full", "innercore_radius-full"]:
            out_strains.extend(
                create_series(time, data["core_hpleq"], data["sonic_env_hpleq"])
            )
            out_strains.extend(
                __get_out_strain(
                    simulation,
                    radius,
                    radii[1],
                    data["corr"],
                    time,
                    const,
                    D,
                    add_lb,
                    data["matter_strain"],
                )
            )
        elif radii[:2] == ["PNS_radius-full", "innercore_radius-full"]:
            out_strains.extend(
                create_series(time, data["pns_hpleq"], data["out_pns_hpleq"])
            )
            out_strains.extend(
                __get_out_strain(
                    simulation,
                    radius,
                    radii[1],
                    data["corr"],
                    time,
                    const,
                    D,
                    add_lb,
                    data["matter_strain"],
                )
            )
        elif radii[:2] == ["PNS_radius-full", "shock_radius-full"]:
            out_strains.extend(
                create_series(time, data["pns_hpleq"], data["shocked_hpleq"])
            )
            out_strains.extend(
                __get_out_strain(
                    simulation,
                    radius,
                    radii[1],
                    data["corr"],
                    time,
                    const,
                    D,
                    add_lb,
                    data["matter_strain"],
                )
            )
        else:
            corr_r1, mask_r1 = __get_correction_evolution(
                simulation, radii[0], radius, data["corr"]
            )
            out_strains.extend(
                __compute_2D_partial_strain(
                    data["matter_strain"],
                    time,
                    None,
                    corr_r1,
                    None,
                    mask_r1,
                    const,
                    D,
                    add_lb,
                    r"$h_{+,\mathrm{eq,r1}}$",
                )
            )
            corr_r2, mask_r2 = __get_correction_evolution(
                simulation, radii[1], radius, data["corr"]
            )
            out_strains.extend(
                __compute_2D_partial_strain(
                    data["matter_strain"],
                    time,
                    corr_r1,
                    corr_r2,
                    mask_r1,
                    mask_r2,
                    const,
                    D,
                    add_lb,
                    r"$h_{+,\mathrm{eq,r2}}$",
                )
            )
            corr_r3, mask_r3 = __get_correction_evolution(
                simulation, radii[2], radius, data["corr"]
            )
            out_strains.extend(
                __compute_2D_partial_strain(
                    data["matter_strain"],
                    time,
                    corr_r2,
                    corr_r3,
                    mask_r2,
                    mask_r3,
                    const,
                    D,
                    add_lb,
                    r"$h_{+,\mathrm{eq,r3}}$",
                )
            )

    T, R = np.meshgrid(time, radius)
    cm, lb, lm, nm, lg = (
        data["matter_strain"].cmap,
        data["matter_strain"].label,
        data["matter_strain"].limits,
        data["matter_strain"].name,
        data["matter_strain"].log,
    )
    hd_strain = const * IDL_derivative(time, data["matter_strain"])
    hd_strain.set(
        name=nm,
        label=merge_strings(add_lb, lb),
        limits=[lm[0] / D.value, lm[1] / D.value],
        log=lg,
        cmap=cm,
    )
    return aeseries(hd_strain, time=T, radius=R), out_strains


def __compute_2D_partial_strain(
    hd_ne220, time, corr1, corr2, mask1, mask2, const, D, Dlab, label
):
    if corr1 is None:
        corr = corr2
    else:
        corr = corr2 - corr1
    AE220 = hd_ne220.copy()
    if mask1 is not None:
        if isinstance(mask1, np.int64):
            AE220[:mask1, :] = 0
        else:
            AE220 = hd_ne220.copy()
            AE220[mask1] = 0
    if isinstance(mask2, np.int64):
        AE220[mask2:, :] = 0
    else:
        AE220[~mask2] = 0
    AE220 = np.sum(AE220, axis=0) - corr
    strain = const * IDL_derivative(time, AE220)
    strain.set(
        name="partial_strain",
        label=merge_strings(Dlab, label),
        cmap="seismic",
        limits=[-100 / D.value, 100 / D.value],
    )
    return create_series(time, strain)


## 3D
def __compute_partial_corrected_3D_strain(
    matter_str, Ylm, time, corr1, corr2, mask1, mask2
):
    matter_og = matter_str.copy()
    if corr1 is None:
        corr = corr2
    else:
        corr = corr2 - corr1
    if mask1 is not None:
        if isinstance(mask1, np.int64):
            matter_og[:mask1, :] = 0
        else:
            matter_og[mask1] = 0
    if isinstance(mask2, np.int64):
        matter_og[mask2:, :] = 0
    else:
        matter_og[~mask2] = 0

    matter_og = np.sum(matter_og, axis=0) - corr
    return IDL_derivative(time, matter_og) * Ylm


def __compute_3D_partial_strain(
    out_strains, simulation, data, time, Ylm, m, radius, radii
):
    if len(radii) == 1:
        if not radii[0] in [
            "PNS_core_radius-full",
            "PNS_radius-full",
            "innercore_radius-full",
            "shock_radius-full",
        ]:
            corr_r1, mask_r1 = __get_correction_evolution(
                simulation, radii, radius, data["corr"][:, m, :]
            )

            dd = __compute_partial_corrected_3D_strain(
                data["matter_strain"][:, m, :], Ylm, time, None, corr_r1, None, mask_r1
            )
            nm, lb, lg, cm, lm = (
                "r1_hpleq",
                "$h_{\\rm +, eq, r1}$",
                False,
                None,
                [-70, 70],
            )
        else:
            rr = (
                radii[0]
                .replace("-full", "")
                .replace("radius", "")
                .replace("PNS_core", "core")
                .lower()
                + "_hpleq"
            )
            dd = data[rr][m, :]
            nm, lb, lg, cm, lm = dd.name, dd.label, dd.log, dd.cmap, dd.limits
            dd = IDL_derivative(time, dd) * Ylm
        if m == 0:
            dd.set(name=nm, label=lb, limits=lm, log=lg, cmap=cm)
            out_strains = [dd]
        else:
            out_strains[0] += dd
            out_strains[0].set(name=nm, label=lb, limits=lm, log=lg, cmap=cm)
    elif len(radii) == 2:
        to_compute = True
        if radii == ["PNS_core_radius-full", "PNS_radius-full"]:
            to_compute = False
            st1, st2 = "core_hpleq", "pns_env_hpleq"
        elif radii == ["PNS_core_radius-full", "innercore_radius-full"]:
            to_compute = False
            st1, st2 = "core_hpleq", "sonic_env_hpleq"
        elif radii == ["PNS_radius-full", "innercore_radius-full"]:
            to_compute = False
            st1, st2 = "pns_hpleqout_pns_hpleq"
        elif radii == ["PNS_radius-full", "shock_radius-full"]:
            to_compute = False
            st1, st2 = "pns_hpleq", "shocked_hpleq"
        if not to_compute:
            dd1 = data[st1][m, :]
            nm1, lb1, lg1, cm1, lm1 = dd1.name, dd1.label, dd1.log, dd1.cmap, dd1.limits
            dd1 = IDL_derivative(time, dd1) * Ylm
            dd2 = data[st2][m, :]
            nm2, lb2, lg2, cm2, lm2 = dd2.name, dd2.label, dd2.log, dd2.cmap, dd2.limits
            dd2 = IDL_derivative(time, dd2) * Ylm
        else:
            corr_r1, mask_r1 = __get_correction_evolution(
                simulation, radii[0], radius, data["corr"][:, m, :]
            )
            dd1 = __compute_partial_corrected_3D_strain(
                data["matter_strain"][:, m, :], Ylm, time, None, corr_r1, None, mask_r1
            )
            nm1, lb1, lg1, cm1, lm1 = (
                "r1_hpleq",
                "$h_{\\rm +, eq, r1}$",
                False,
                None,
                [-70, 70],
            )
            corr_r2, mask_r2 = __get_correction_evolution(
                simulation, radii[1], radius, data["corr"]
            )
            dd2 = __compute_partial_corrected_3D_strain(
                data["matter_strain"][:, m, :],
                Ylm,
                time,
                corr_r1,
                corr_r2,
                mask_r1,
                mask_r2,
            )
            nm2, lb2, lg2, cm2, lm2 = (
                "r2_hpleq",
                "$h_{\\rm +, eq, r2}$",
                False,
                None,
                [-70, 70],
            )
        if m == 0:
            dd1.set(name=nm1, label=lb1, limits=lm1, log=lg1, cmap=cm1)
            dd2.set(name=nm2, label=lb2, limits=lm2, log=lg2, cmap=cm2)
            out_strains = [dd1, dd2]
        else:
            out_strains[0] += dd1
            out_strains[0].set(name=nm1, label=lb1, limits=lm1, log=lg1, cmap=cm1)
            out_strains[1] += dd2
            out_strains[1].set(name=nm2, label=lb2, limits=lm2, log=lg2, cmap=cm2)
    elif len(radii) == 3:

        def __get_out_strain(sim, rr, rin, co, tm, cns, dd, add, mt_str):
            c1, m1 = __get_correction_evolution(sim, rin, rr, co)
            c2, m2 = __get_correction_evolution(sim, rr[-1], rr, co)
            otstr = __compute_partial_corrected_3D_strain()
            return create_series(tm, otstr)

        to_compute = True
        if radii[:2] == ["PNS_core_radius-full", "PNS_radius-full"]:
            to_compute = False
            st1, st2, st3 = "core_hpleq", "pns_env_hpleq", "PNS_radius-avg"
        elif radii[:2] == ["PNS_core_radius-full", "innercore_radius-full"]:
            to_compute = False
            st1, st2, st3 = "core_hpleq", "sonic_env_hpleq", "PNS_radius-avg"
        elif radii[:2] == ["PNS_radius-full", "innercore_radius-full"]:
            to_compute = False
            st1, st2, st3 = "pns_hpleq", "out_pns_hpleq", "innercore_radius-avg"
        elif radii[:2] == ["PNS_radius-full", "shock_radius-full"]:
            to_compute = False
            st1, st2, st3 = "pns_hpleq", "shocked_hpleq", "shock_radius-avg"
        if to_compute:
            corr_r1, mask_r1 = __get_correction_evolution(
                simulation, radii[0], radius, data["corr"]
            )
            dd1 = __compute_partial_corrected_3D_strain(
                data["matter_strain"][:, m, :], Ylm, time, None, corr_r1, None, mask_r1
            )
            nm1, lb1, lg1, cm1, lm1 = (
                "r1_hpleq",
                "$h_{\\rm +, eq, r1}$",
                False,
                None,
                [-70, 70],
            )
            corr_r2, mask_r2 = __get_correction_evolution(
                simulation, radii[1], radius, data["corr"]
            )
            dd2 = __compute_partial_corrected_3D_strain(
                data["matter_strain"][:, m, :],
                Ylm,
                time,
                corr_r1,
                corr_r2,
                mask_r1,
                mask_r2,
            )
            nm2, lb2, lg2, cm2, lm2 = (
                "r2_hpleq",
                "$h_{\\rm +, eq, r2}$",
                False,
                None,
                [-70, 70],
            )
            corr_r3, mask_r3 = __get_correction_evolution(
                simulation, radii[2], radius, data["corr"]
            )
            dd3 = __compute_partial_corrected_3D_strain(
                data["matter_strain"][:, m, :],
                Ylm,
                time,
                corr_r2,
                corr_r3,
                mask_r2,
                mask_r3,
            )
            nm3, lb3, lg3, cm3, lm3 = (
                "r3_hpleq",
                "$h_{\\rm +, eq, r3}$",
                False,
                None,
                [-70, 70],
            )
        else:
            dd1 = data[st1][m, :]
            nm1, lb1, lg1, cm1, lm1 = dd1.name, dd1.label, dd1.log, dd1.cmap, dd1.limits
            dd1 = IDL_derivative(time, dd1) * Ylm
            dd2 = data[st2][m, :]
            nm2, lb2, lg2, cm2, lm2 = dd2.name, dd2.label, dd2.log, dd2.cmap, dd2.limits
            dd2 = IDL_derivative(time, dd2) * Ylm
        if m == 0:
            dd1.set(name=nm1, label=lb1, limits=lm1, log=lg1, cmap=cm1)
            dd2.set(name=nm2, label=lb2, limits=lm2, log=lg2, cmap=cm2)
            dd2.set(name=nm3, label=lb3, limits=lm3, log=lg3, cmap=cm3)
            out_strains = [dd1, dd2, dd3]
        else:
            out_strains[0] += dd1
            out_strains[0].set(name=nm1, label=lb1, limits=lm1, log=lg1, cmap=cm1)
            out_strains[1] += dd2
            out_strains[1].set(name=nm2, label=lb2, limits=lm2, log=lg2, cmap=cm2)
            out_strains[2] += dd3
            out_strains[2].set(name=nm3, label=lb3, limits=lm3, log=lg3, cmap=cm3)


def __calculate_strain_3D(
    simulation,
    data,
    time,
    radius,
    D,
    radii,
    THETA,
    PHI,
    comp,
    pol,
):
    if D is not None:
        if not isinstance(D, aerray):
            D = D * u.cm
        add_lb = r""
    else:
        add_lb = r"$\mathcal{D}$"
        D = 1 * u.dimensionless_unscaled
    const = np.sqrt(2 / 3) * 8 * np.pi * c.G / (D * c.c**4 * 5)
    harmonics = SphericalHarmonics()
    if comp is not None:
        if "pol" in comp or "polar" in comp:
            THETA = np.pi / 2 * u.radian
            PHI = 0 * u.radian
            comp = "pol"
        elif "eq" in comp or "equatorial" in comp:
            THETA = 0 * u.radian
            PHI = 0 * u.radian
            comp = "eq"
        else:
            raise ValueError(f"Component {comp} not recognised.")
    else:
        if not isinstance(PHI, aerray):
            PHI = PHI * u.radian
        if not isinstance(THETA, aerray):
            THETA = THETA * u.radian
    out_strains = []
    for m in range(5):
        Y22m = harmonics.spin_weighted_Ylm(-2, m - 2, 2, THETA, PHI)
        data["matter_strain"][:, m, :] = (
            IDL_derivative(time, data["matter_strain"][:, m, :]) * Y22m
        )

    T, R = np.meshgrid(time, radius)


def calculate_strain_3D(
    simulation,
    D,
    THETA,
    PHI,
    time,
    radius,
    Qdot_radial,
    Qdot_total,
    Qdot_inner,
    Qdot_nucleus,
    Qdot_outer,
    corrections,
    radii,
    apply_correction,
):
    if D is not None:
        if not isinstance(D, aerray):
            D = D * u.cm
        const /= D
        add_lb = r""
    else:
        add_lb = r"$\mathcal{D}$"
        D = 1 * u.dimensionless_unscaled
    harmonics = SphericalHarmonics()
    partialQ = []
    for m in range(5):
        Y22m = harmonics.spin_weighted_Ylm(-2, m - 2, 2, THETA, PHI)
        partialQ = compute_partial_Qdotdot_3D(
            simulation,
            radii,
            radius,
            Qdot_radial[:, m, :],
            Y22m,
            time,
            corrections[:, m, :],
            partialQ,
            apply_correction,
        )
        Qdot_radial[:, m, :] = IDL_derivative(time, Qdot_radial[:, m, :]) * Y22m
        Qdot_total[m, :] = IDL_derivative(time, Qdot_total[m, :]) * Y22m
        Qdot_inner[m, :] = IDL_derivative(time, Qdot_inner[m, :]) * Y22m
        Qdot_nucleus[m, :] = IDL_derivative(time, Qdot_nucleus[m, :]) * Y22m
        Qdot_outer[m, :] = IDL_derivative(time, Qdot_outer[m, :]) * Y22m
    const = (
        np.sqrt(2 / 3) * 8 * np.pi * c.G / (D * c.c**4 * 5) / u.s
    )  ## last u.s accounts for the derivative
    Qdot_radial = const * Qdot_radial.sum(axis=1)
    Qdot_total = const * Qdot_total.sum(axis=0)
    Qdot_inner = const * Qdot_inner.sum(axis=0)
    Qdot_nucleus = const * Qdot_nucleus.sum(axis=0)
    Qdot_outer = const * Qdot_outer.sum(axis=0)
    partialQ = [const * pQ for pQ in partialQ]
    time.set(
        name="time", label=r"$t-t_\mathrm{b}$", cmap=None, limits=[-0.005, time[-1]]
    )
    ## Compute the polarizations
    hplus_radial = Qdot_radial.real
    hcross_radial = -Qdot_radial.imag
    hplus_tot = Qdot_total.real
    hcross_tot = -Qdot_total.imag
    hplus_nuc = Qdot_nucleus.real
    hcross_nuc = -Qdot_nucleus.imag
    hplus_inn = Qdot_inner.real
    hcross_inn = -Qdot_inner.imag
    hcross_out = -Qdot_outer.imag
    hplus_out = Qdot_outer.real
    partialQ_plus = [pQ.real for pQ in partialQ]
    partialQ_cross = [-pQ.imag for pQ in partialQ]

    ## Set the labels
    if np.isclose(THETA, np.pi, 0.05):
        hplus_radial.set(
            name="hpuls_radial_pol",
            label=merge_strings(add_lb, r"$h_\mathrm{+,pol}(r)$"),
            cmap="seismic",
            limits=[-3 / D.value, 3 / D.value],
        )
        hcross_radial.set(
            name="hcross_radial_pol",
            label=merge_strings(add_lb, r"$h_\mathrm{\times,pol}(r)$"),
            cmap="seismic",
            limits=[-3 / D.value, 3 / D.value],
        )
        hplus_tot.set(
            name="tot_hplus_pol",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{+,\mathrm{pol,tot}}$"),
        )
        hcross_tot.set(
            name="tot_hcross_pol",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{\times,\mathrm{pol,tot}}$"),
        )
        hplus_nuc.set(
            name="nuc_hplus_pol",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{+,\mathrm{pol,core}}$"),
        )
        hcross_nuc.set(
            name="nuc_hcross_pol",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{\times,\mathrm{pol,core}}$"),
        )
        hplus_inn.set(
            name="inn_hplus_pol",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{+,\mathrm{pol,conv}}$"),
        )
        hcross_inn.set(
            name="inn_hcross_pol",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{\times,\mathrm{pol,conv}}$"),
        )
        hplus_out.set(
            name="out_hcross_pol",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{+,\mathrm{pol,out}}$"),
        )
        hcross_out.set(
            name="out_hcross_pol",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{\times,\mathrm{pol,out}}$"),
        )
        [
            pQ.set(
                name=f"r{i}_hplus_pol",
                cmap="seismic",
                limits=[-70 / D.value, 70 / D.value],
                label=merge_strings(
                    add_lb, r"$h_{+,\mathrm{pol,r$", f"$_{i}$", r"$}}$"
                ),
            )
            for i, pQ in enumerate(partialQ_plus)
        ]
        [
            pQ.set(
                name=f"r{i}_hcross_pol",
                cmap="seismic",
                limits=[-70 / D.value, 70 / D.value],
                label=merge_strings(
                    add_lb, r"$h_{\times,\mathrm{pol,r$", f"$_{i}$", r"$}}$"
                ),
            )
            for i, pQ in enumerate(partialQ_cross)
        ]
    elif np.isclose(THETA, np.pi / 2, 0.05):
        hplus_radial.set(
            name="hpuls_radial_eq",
            label=merge_strings(add_lb, r"$h_\mathrm{+,eq}(r)$"),
            cmap="seismic",
            limits=[-3 / D.value, 3 / D.value],
        )
        hcross_radial.set(
            name="hcross_radial_eq",
            label=merge_strings(add_lb, r"$h_\mathrm{\times,eq}(r)$"),
            cmap="seismic",
            limits=[-3 / D.value, 3 / D.value],
        )
        hplus_tot.set(
            name="tot_hplus_eq",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{+,\mathrm{eq,tot}}$"),
        )
        hcross_tot.set(
            name="tot_hcross_eq",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{\times,\mathrm{eq,tot}}$"),
        )
        hplus_nuc.set(
            name="nuc_hplus_eq",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{+,\mathrm{eq,core}}$"),
        )
        hcross_nuc.set(
            name="nuc_hcross_eq",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{\times,\mathrm{eq,core}}$"),
        )
        hplus_inn.set(
            name="inn_hplus_eq",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{+,\mathrm{eq,conv}}$"),
        )
        hcross_inn.set(
            name="inn_hcross_eq",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{\times,\mathrm{eq,conv}}$"),
        )
        hplus_out.set(
            name="out_hcross_eq",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{+,\mathrm{eq,out}}$"),
        )
        hcross_out.set(
            name="out_hcross_eq",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{\times,\mathrm{eq,out}}$"),
        )
        [
            pQ.set(
                name=f"r{i}_hplus_eq",
                cmap="seismic",
                limits=[-70 / D.value, 70 / D.value],
                label=merge_strings(add_lb, r"$h_{+,\mathrm{eq,r$", f"$_{i}$", r"$}}$"),
            )
            for i, pQ in enumerate(partialQ_plus)
        ]
        [
            pQ.set(
                name=f"r{i}_hcross_eq",
                cmap="seismic",
                limits=[-70 / D.value, 70 / D.value],
                label=merge_strings(
                    add_lb, r"$h_{\times,\mathrm{eq,r$", f"$_{i}$", r"$}}$"
                ),
            )
            for i, pQ in enumerate(partialQ_cross)
        ]
    else:
        hplus_radial.set(
            name="hpuls_radial",
            label=merge_strings(add_lb, r"$h_\mathrm{+}(r)$"),
            cmap="seismic",
            limits=[-3 / D.value, 3 / D.value],
        )
        hcross_radial.set(
            name="hcross_radial",
            label=merge_strings(add_lb, r"$h_\mathrm{\times}(r)$"),
            cmap="seismic",
            limits=[-3 / D.value, 3 / D.value],
        )
        hplus_tot.set(
            name="tot_hplus",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{+,\mathrm{tot}}$"),
        )
        hcross_tot.set(
            name="tot_hcross",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{\times,\mathrm{tot}}$"),
        )
        hplus_nuc.set(
            name="nuc_hplus",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{+,\mathrm{core}}$"),
        )
        hcross_nuc.set(
            name="nuc_hcross",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{\times,\mathrm{core}}$"),
        )
        hplus_inn.set(
            name="inn_hplus",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{+,\mathrm{conv}}$"),
        )
        hcross_inn.set(
            name="inn_hcross",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{\times,\mathrm{conv}}$"),
        )
        hplus_out.set(
            name="out_hcross",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{+,\mathrm{out}}$"),
        )
        hcross_out.set(
            name="out_hcross",
            cmap="seismic",
            limits=[-70 / D.value, 70 / D.value],
            label=merge_strings(add_lb, r"$h_{\times,\mathrm{out}}$"),
        )
        [
            pQ.set(
                name=f"r{i}_hplus",
                cmap="seismic",
                limits=[-70 / D.value, 70 / D.value],
                label=merge_strings(add_lb, r"$h_{+,\mathrm{r$", f"$_{i}$", r"$}}$"),
            )
            for i, pQ in enumerate(partialQ_plus)
        ]
        [
            pQ.set(
                name=f"r{i}_hcross",
                cmap="seismic",
                limits=[-70 / D.value, 70 / D.value],
                label=merge_strings(
                    add_lb, r"$h_{\times,\mathrm{r$", f"$_{i}$", r"$}}$"
                ),
            )
            for i, pQ in enumerate(partialQ_cross)
        ]

    T, R = np.meshgrid(time, radius)
    return (
        aeseries(data=hplus_radial, time=T.copy(), radius=R.copy()),
        return_3D_strains(
            time, hplus_tot, hplus_nuc, hplus_inn, hplus_out, partialQ_plus, radii
        ),
        aeseries(data=hcross_radial, time=T.copy(), radius=R.copy()),
        return_3D_strains(
            time, hcross_tot, hcross_nuc, hcross_inn, hcross_out, partialQ_cross, radii
        ),
    )
