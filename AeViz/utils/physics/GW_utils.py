from __future__ import annotations

from typing import TYPE_CHECKING, Literal

import numpy as np

from AeViz.GWs import GWstrain
from AeViz.spherical_harmonics.spherical_harmonics import SphericalHarmonics
from AeViz.units import u
from AeViz.units.aeseries import aerray, aeseries
from AeViz.units.constants import constants as c
from AeViz.utils.files.file_utils import (
    create_series,
    load_dataset,
    load_hdf_to_dictionary,
)
from AeViz.utils.files.path_utils import check_existence
from AeViz.utils.files.string_utils import merge_strings
from AeViz.utils.math_utils import IDL_derivative

if TYPE_CHECKING:
    from AeViz.simulation import Simulation

gws_modes_coeff = {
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
        return __GW_strain_1D(data)
    elif sim_dim == 2:
        return GWstrain(
            __correct_zero(2, __GW_strain_2D(data[::ref, :]), index),
            u.s,
            u.cm,
            distance,
            False,
            tob,
        )
    else:
        GWs, comps = __GW_strain_3D(data)
        if column_change is not None:
            GWs[:column_change, 1] = __GW_strain_2D(data)[:column_change, 1]
            GWs[: column_change - 1, 2:] = np.zeros((column_change - 1, 3))
            GWs = __match_remap(
                __remove_3D_spikes(GWs, column_change), column_change
            )
            GWs = __correct_zero(3, GWs[::ref, :], index)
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


def __GW_strain_1D(data):
    print("No GW for you :'(")


def __GW_strain_2D(data: np.ndarray) -> np.ndarray:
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


def __GW_strain_3D(data: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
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


def __correct_zero(
    sim_dim: int, GWs: np.ndarray, index: int | None
) -> np.ndarray:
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


def __remove_3D_spikes(GWs: np.ndarray, index: int) -> np.ndarray:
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


def __match_remap(GWs: np.ndarray, index: int) -> np.ndarray:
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


def GW_neutrinos(
    sim_dim: int,
    path,
    file_name,
    distance: aerray | None,
    tob_corrected: bool,
    comp: str,
) -> GWstrain:
    assert sim_dim in [1, 2, 3], "Simulation MUST be 1, 2 or 3D."
    if distance and not isinstance(distance, aerray):
        distance = distance * u.cm
    if sim_dim == 1:
        return __GW_strain_1D(None)
    else:
        tm = load_dataset(path, file_name, "time", False)
        time = np.linspace(tm.value.min(), tm.value.max(), len(tm))
        dt = np.mean(np.diff(time))
        if sim_dim == 2:
            hdotpl = load_dataset(path, file_name, f"{comp}/hdot_eqpl", False)
            hpl = np.nancumsum(np.interp(time, tm.value, hdotpl.value) * dt)
            return GWstrain(
                data=np.stack((time, hpl), axis=-1),
                time_units=tm.unit,
                strain_units=hdotpl.unit * tm.unit,
                distance=distance,
                tob_corrected=tob_corrected,
                tob=None,
                source="neutrino",
            )
        if sim_dim == 3:
            "time, h+eq, h+pol, hxeq, hxpol"
            hdotepl = load_dataset(path, file_name, f"{comp}/hdot_eqpl", False)
            hdotecr = load_dataset(path, file_name, f"{comp}/hdot_eqcr", False)
            hdotppl = load_dataset(
                path, file_name, f"{comp}/hdot_polpl", False
            )
            hdotpcr = load_dataset(
                path, file_name, f"{comp}/hdot_polcr", False
            )
            l2cr = load_dataset(path, file_name, f"{comp}/lcr", False)
            l2pl = load_dataset(path, file_name, f"{comp}/lpl", False)
            hepl = np.nancumsum(np.interp(time, tm.value, hdotepl.value) * dt)
            hecr = np.nancumsum(np.interp(time, tm.value, hdotecr.value) * dt)
            hppl = np.nancumsum(np.interp(time, tm.value, hdotppl.value) * dt)
            hpcr = np.nancumsum(np.interp(time, tm.value, hdotpcr.value) * dt)
            lcr = np.interp(time, tm.value, l2cr.value)
            lpl = np.interp(time, tm.value, l2pl.value)
            hh = np.stack((time, hepl, hppl, hecr, hpcr), axis=-1)
            return GWstrain(
                data=hh,
                time_units=tm.unit,
                strain_units=hdotpl.unit * tm.unit,
                distance=distance,
                tob_corrected=tob_corrected,
                tob=None,
                source="neutrino",
                lpl=lpl,
                lcr=lcr,
            )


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
    simulation, D=1, THETA=np.pi / 2, PHI=0, comp=None, pol="eq", **kwargs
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
    time, data, _ = load_hdf_to_dictionary(
        simulation.storage_path, "GWs_postprocessing.h5", None
    )
    if simulation.dim == 1:
        print("No GWs for you :'(")
        return None
    elif simulation.dim == 2:
        return __calculate_strain_2D(
            simulation, data, time, simulation.grid.radius.copy(), D, radii
        )
    elif simulation.dim == 3:
        return __calculate_strain_3D(
            simulation,
            data,
            time,
            simulation.grid.radius.copy(),
            D,
            radii,
            THETA,
            PHI,
            comp,
            pol,
        )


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
        if "." in rr:
            subclass = rr.split(".")
            r = getattr(getattr(simulation, subclass[0]), rr[1])
        else:
            r = getattr(simulation, rr)
        r = r(rad=rt) if rc is None else r(rad=rt, comp=rc)
        rindex = np.argmax(radius[None, :] >= r.data[:, None], axis=-1)
        corr = amplitude[rindex, np.arange(amplitude.shape[1])]
        rindex = (
            radius[:, None] * np.ones(r.data.shape)[None, :] <= r.data[None, :]
        )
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
    time,
    radius,
    D,
    radii,
):
    """
    Derives ancd fixes the constants of the strain.
    """
    const = (
        -0.125
        * np.sqrt(15 / np.pi)
        * (c.G * 8 * np.pi**0.5 / (np.sqrt(15) * c.c**4))
    )
    if D is not None:
        if not isinstance(D, aerray):
            D = D * u.cm
        const /= D
        add_lb = r""
    else:
        add_lb = r"$\mathcal{D}$"
        D = 1 * u.dimensionless_unscaled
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
            "PNScore.radius-full",
            "PNS.radius-full",
            "innercore.radius-full",
            "shock.radius-full",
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
                .replace("PNScore", "core")
                .replace(".", "")
                .lower()
                + "_hpleq"
            )
            out_strains.append(create_series(time, data[rr]))
    elif len(radii) == 2:
        if radii == ["PNScore.radius-full", "PNS.radius-full"]:
            out_strains.extend(
                create_series(time, data["core_hpleq"], data["pns_env_hpleq"])
            )
        elif radii == ["PNScore.radius-full", "innercore.radius-full"]:
            out_strains.extend(
                create_series(
                    time, data["core_hpleq"], data["sonic_env_hpleq"]
                )
            )
        elif radii == ["PNS.radius-full", "innercore.radius-full"]:
            out_strains.extend(
                create_series(time, data["pns_hpleq"], data["out_pns_hpleq"])
            )
        elif radii == ["PNS.radius-full", "shock.radius-full"]:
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

        if radii[:2] == ["PNS.core_radius-full", "PNS.radius-full"]:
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
        elif radii[:2] == ["PNScore.radius-full", "innercore.radius-full"]:
            out_strains.extend(
                create_series(
                    time, data["core_hpleq"], data["sonic_env_hpleq"]
                )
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
        elif radii[:2] == ["PNS.radius-full", "innercore.radius-full"]:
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
        elif radii[:2] == ["PNS.radius-full", "shock.radius-full"]:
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
            "PNScore.radius-full",
            "PNS.radius-full",
            "innercore.radius-full",
            "shock.radius-full",
        ]:
            corr_r1, mask_r1 = __get_correction_evolution(
                simulation, radii, radius, data["corr"][:, m, :]
            )

            dd = __compute_partial_corrected_3D_strain(
                data["matter_strain"][:, m, :],
                Ylm,
                time,
                None,
                corr_r1,
                None,
                mask_r1,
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
                .replace("PNScore", "core")
                .replace(".", "")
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
        if radii == ["PNScore.radius-full", "PNS.radius-full"]:
            to_compute = False
            st1, st2 = "core_hpleq", "pns_env_hpleq"
        elif radii == ["PNScore.radius-full", "innercore.radius-full"]:
            to_compute = False
            st1, st2 = "core_hpleq", "sonic_env_hpleq"
        elif radii == ["PNS.radius-full", "innercore.radius-full"]:
            to_compute = False
            st1, st2 = "pns_hpleqout_pns_hpleq"
        elif radii == ["PNS.radius-full", "shock.radius-full"]:
            to_compute = False
            st1, st2 = "pns_hpleq", "shocked_hpleq"
        if not to_compute:
            dd1 = data[st1][m, :]
            nm1, lb1, lg1, cm1, lm1 = (
                dd1.name,
                dd1.label,
                dd1.log,
                dd1.cmap,
                dd1.limits,
            )
            dd1 = IDL_derivative(time, dd1) * Ylm
            dd2 = data[st2][m, :]
            nm2, lb2, lg2, cm2, lm2 = (
                dd2.name,
                dd2.label,
                dd2.log,
                dd2.cmap,
                dd2.limits,
            )
            dd2 = IDL_derivative(time, dd2) * Ylm
        else:
            corr_r1, mask_r1 = __get_correction_evolution(
                simulation, radii[0], radius, data["corr"][:, m, :]
            )
            dd1 = __compute_partial_corrected_3D_strain(
                data["matter_strain"][:, m, :],
                Ylm,
                time,
                None,
                corr_r1,
                None,
                mask_r1,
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
            out_strains[0].set(
                name=nm1, label=lb1, limits=lm1, log=lg1, cmap=cm1
            )
            out_strains[1] += dd2
            out_strains[1].set(
                name=nm2, label=lb2, limits=lm2, log=lg2, cmap=cm2
            )
    elif len(radii) == 3:

        def __get_out_strain(sim, rr, rin, co, tm, yl, mt_str):
            c1, m1 = __get_correction_evolution(sim, rin, rr, co)
            c2, m2 = __get_correction_evolution(sim, rr[-1], rr, co)
            otstr = __compute_partial_corrected_3D_strain(
                mt_str, yl, tm, c1, m1, c2, m2
            )
            return create_series(tm, otstr)

        to_compute = True
        if radii[:2] == ["PNScore.radius-full", "PNS.radius-full"]:
            to_compute = False
            st1, st2, st3 = "core_hpleq", "pns_env_hpleq", "PNS_radius-avg"
        elif radii[:2] == ["PNScore.radius-full", "innercore.radius-full"]:
            to_compute = False
            st1, st2, st3 = "core_hpleq", "sonic_env_hpleq", "PNS_radius-avg"
        elif radii[:2] == ["PNS.radius-full", "innercore.radius-full"]:
            to_compute = False
            st1, st2, st3 = (
                "pns_hpleq",
                "out_pns_hpleq",
                "innercore_radius-avg",
            )
        elif radii[:2] == ["PNS.radius-full", "shock.radius-full"]:
            to_compute = False
            st1, st2, st3 = "pns_hpleq", "shocked_hpleq", "shock_radius-avg"
        if to_compute:
            corr_r1, mask_r1 = __get_correction_evolution(
                simulation, radii[0], radius, data["corr"]
            )
            dd1 = __compute_partial_corrected_3D_strain(
                data["matter_strain"][:, m, :],
                Ylm,
                time,
                None,
                corr_r1,
                None,
                mask_r1,
            )
            nm1, lb1, lg1, cm1, lm1 = (
                "r1_hpleq",
                "$h_{\\rm +, eq, r1}$",
                False,
                None,
                [-70, 70],
            )
            corr_r2, mask_r2 = __get_correction_evolution(
                simulation, radii[1], radius, data["corr"][:, m, :]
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
                simulation, radii[2], radius, data["corr"][:, m, :]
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
            nm1, lb1, lg1, cm1, lm1 = (
                dd1.name,
                dd1.label,
                dd1.log,
                dd1.cmap,
                dd1.limits,
            )
            dd1 = IDL_derivative(time, dd1) * Ylm
            dd2 = data[st2][m, :]
            nm2, lb2, lg2, cm2, lm2 = (
                dd2.name,
                dd2.label,
                dd2.log,
                dd2.cmap,
                dd2.limits,
            )
            dd2 = IDL_derivative(time, dd2) * Ylm
            nm3, lb3, lg3, cm3, lm3 = (
                "out_strain_hpleq",
                r"$h_{\rm +, eq, out}$",
                False,
                None,
                [-100, 100],
            )
            dd3 = __get_out_strain(
                simulation,
                radius,
                st3,
                data["corr"][:, m, :],
                time,
                Ylm,
                data["matter_strain"][:, m, :],
            )
        if m == 0:
            dd1.set(name=nm1, label=lb1, limits=lm1, log=lg1, cmap=cm1)
            dd2.set(name=nm2, label=lb2, limits=lm2, log=lg2, cmap=cm2)
            dd3.set(name=nm3, label=lb3, limits=lm3, log=lg3, cmap=cm3)
            out_strains = [dd1, dd2, dd3]
        else:
            out_strains[0] += dd1
            out_strains[0].set(
                name=nm1, label=lb1, limits=lm1, log=lg1, cmap=cm1
            )
            out_strains[1] += dd2
            out_strains[1].set(
                name=nm2, label=lb2, limits=lm2, log=lg2, cmap=cm2
            )
            out_strains[2] += dd3
            out_strains[2].set(
                name=nm3, label=lb3, limits=lm3, log=lg3, cmap=cm3
            )
    return out_strains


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
    const = np.sqrt(2 / 3) * 8 * np.pi * c.G / (D * c.c**4 * 5) / u.s
    ## the last u.s accounts  for the derivative that is missed on
    ## the in place swapping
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
        comp = (
            f"{THETA.to(u.deg).value:.0f}$^\\circ$"
            + f"{PHI.to(u.deg).value:.0f}$^\\circ$"
        )
    out_strains = []
    for m in range(5):
        Y22m = harmonics.spin_weighted_Ylm(-2, m - 2, 2, THETA, PHI)
        out_strains = __compute_3D_partial_strain(
            out_strains, simulation, data, time, Y22m, m, radius, radii
        )
        data["matter_strain"][:, m, :] = (
            IDL_derivative(time, data["matter_strain"][:, m, :]) * Y22m
        )
    nm, lb, cm, lm, lg = (
        data["matter_strain"].name,
        data["matter_strain"].label,
        data["matter_strain"].cmap,
        data["matter_strain"].limits,
        data["matter_strain"].log,
    )
    data["matter_strain"] = np.sum(data["matter_strain"], axis=1) * const
    nm = nm.replace("eq", comp)
    lb = lb.replace("eq", comp)
    lm = [lm[0] / D.value, lm[1] / D.value]
    if "plus" in pol or "+" in pol:
        data["matter_strain"] = data["matter_strain"].real
        for i in range(len(out_strains)):
            nmp, lbp, cmp, lmp, lgp = (
                out_strains[i].name,
                out_strains[i].label,
                out_strains[i].cmap,
                out_strains[i].limits,
                out_strains[i].log,
            )
            nmp = nmp.replace("eq", comp)
            lbp = lbp.replace("eq", comp)
            lmp = [lmp[0] / D.value, lmp[1] / D.value]
            out_strains[i] = out_strains[i].real * const
            out_strains[i].set(
                name=nmp,
                label=merge_strings(add_lb, lbp),
                log=lgp,
                limits=lmp,
                cmap=cmp,
            )
            out_strains[i] = create_series(time, out_strains[i])

    elif "x" in pol or "cross" in pol:
        data["matter_strain"] = -data["matter_strain"].imag
        nm = nm.replace("hpl", "hcr")
        lb = lb.replace("+,", "\times,")
        for i in range(len(out_strains)):
            nmp, lbp, cmp, lmp, lgp = (
                out_strains[i].name,
                out_strains[i].label,
                out_strains[i].cmap,
                out_strains[i].limits,
                out_strains[i].log,
            )
            nmp = nmp.replace("eq", comp).replace("hpl", "hcr")
            lbp = lbp.replace("eq", comp).replace("+,", "\times,")
            lmp = [lmp[0] / D.value, lmp[1] / D.value]
            out_strains[i] = -out_strains[i].imag * const
            out_strains[i].set(
                name=nmp,
                label=merge_strings(add_lb, lbp),
                log=lgp,
                limits=lmp,
                cmap=cmp,
            )
            out_strains[i] = create_series(time, out_strains[i])
    else:
        raise TypeError(f"poarization {pol} not recognized.")
    data["matter_strain"].set(name=nm, label=lb, log=lg, limits=lm, cmap=cm)
    T, R = np.meshgrid(time, radius)
    return aeseries(data["matter_strain"], time=T, radius=R), out_strains
