from __future__ import annotations

import numpy as np

from AeViz.simulation.simulation import Simulation
from AeViz.units.aerray import aerray
from AeViz.utils.physics.deformability_postprocessing import (
    compute_tidal_love,
    declare_tidal_dictionary,
)
from AeViz.utils.physics.gain_postprocessing import (
    compute_gain_postprocessing,
    declare_gain_dictionary,
)
from AeViz.utils.physics.GW_postprocessing import (
    compute_gws_postprocessing,
    declare_GW_dictionary,
)
from AeViz.utils.physics.innercore_postprocessing import (
    compute_innercore_postprocessing,
    declare_innercore_dictionary,
)
from AeViz.utils.physics.neutrino_postprocessing import (
    compute_neutrino_postprocessing,
    declare_neutrino_dictionary,
)
from AeViz.utils.physics.PNS_core_postprocessing import (
    compute_PNScore_postprocessing,
    declare_PNScore_dictionary,
)
from AeViz.utils.physics.PNS_postprocessing import (
    compute_PNS_postprocessing,
    declare_PNS_dictionary,
)
from AeViz.utils.physics.profiles_postprocessing import (
    compute_profiles_postprocessing,
    declare_profiles_dictionary,
)
from AeViz.utils.physics.shock_postprocessing import (
    compute_shock_postprocessing,
    declare_shock_dictionary,
)
from AeViz.utils.physics.spherical_harmonics_postprocessing import (
    compute_spherical_harmonics_decomposition,
    create_metadata_spherical_harmonics,
    declare_spherical_harmonics_dicionary,
)


def declare_supernova_dictionaries(simulation: Simulation) -> dict:
    """
    Declares the dictionaries used in the suprnova postprocessing

    Parameters
    ----------
    simulation : Simulation
        oject containing all data

    Returns
    -------
    dict
        dictionary of dictionaries
    """
    args = (simulation.dim, simulation.evolved_qts["magdim"])
    return {
        "profiles": declare_profiles_dictionary(*args),
        "PNS_core": declare_PNScore_dictionary(*args),
        "PNS": declare_PNS_dictionary(*args),
        "innercore": declare_innercore_dictionary(*args),
        "shock": declare_shock_dictionary(*args),
        "gain": declare_gain_dictionary(*args),
    }


def supernova_step(context: dict, file_name: str) -> tuple[aerray, dict]:
    """
    Computes all the supernova postprocessing for a single snapshot

    Parameters
    ----------
    context : dict
        dictionary containing the simulation obkìjec, solid angle,
        radius, grid perpendicular radius, and cartesian directions
    file_name : str
        name of the timestep

    Returns
    -------
    tuple[aerray, dict]
        time and dictionary of computed quantities
    """

    simulation = context["simulation"]
    dV = context["dV"]
    radius = context["radius"]
    grid = context["grid"]
    dOmega = context["dOmega"]
    rperp2 = context["rperp2"]
    X, Y, Z = context["XYZ"]

    supernova_dicts = declare_supernova_dictionaries(simulation)
    ## Compute the angular momentum
    dmass = simulation.rho(file_name) * dV
    time = simulation.time(file_name)
    ## Compute angular momentum
    if simulation.dim == 1:
        jx, jy, jz = None, None, None
        jtot = None
        shell_jx, shell_jy, shell_jz = None, None, None
        shell_jtot = None
    else:
        vr = simulation.radial_velocity(file_name)
        vt = simulation.theta_velocity(file_name)
        vp = simulation.phi_velocity(file_name)
        vx, vy, vz = simulation.grid.spherical_to_cartesian(
            dmass * vr, dmass * vt, dmass * vp
        )
        if simulation.dim == 2:
            jx, jy, jz = (
                np.zeros(vz.shape) * vz.unit * X.unit,
                np.zeros(vz.shape) * vz.unit * X.unit,
                (vy * X - vx * Y),
            )
        else:
            jx, jy, jz = (
                (vz * Y - vy * Z),
                (vx * Z - vz * X),
                (vy * X - vx * Y),
            )
        jtot = np.sqrt(jx**2 + jy**2 + jz**2)
        shell_jx = np.nansum(jx, axis=tuple(range(simulation.dim - 1)))
        shell_jy = np.nansum(jy, axis=tuple(range(simulation.dim - 1)))
        shell_jz = np.nansum(jz, axis=tuple(range(simulation.dim - 1)))
        shell_jtot = np.nansum(jtot, axis=tuple(range(simulation.dim - 1)))
    ## Compute inertia moment
    if simulation.dim < 3:
        Inertia = dmass * rperp2
        n, X_perp, eR = None, None, None
    else:
        nx = shell_jx / shell_jtot
        ny = shell_jy / shell_jtot
        nz = shell_jz / shell_jtot
        mm = np.isnan(nx) | np.isnan(ny) | np.isnan(nz)
        nx[mm] = 0.0
        ny[mm] = 0.0
        nz[mm] = 1.0
        n = np.array([nx, ny, nz])
        X_perp_vec = (
            grid
            - np.einsum("ir,iptr->ptr", n, grid)[None, ...]
            * n[:, None, None, :]
        )
        X_perp = np.linalg.norm(X_perp_vec, axis=0) + 1e-12
        eR = X_perp_vec / X_perp[None, ...]
        X_perp2 = np.where((n[2] >= 0.995)[None, None, :], rperp2, X_perp**2)
        Inertia = dmass * X_perp2
    compute_profiles_postprocessing(
        supernova_dicts["profiles"],
        simulation,
        file_name,
        shell_jx,
        shell_jy,
        shell_jz,
        shell_jtot,
        Inertia,
        n,
        X_perp,
        eR,
        radius.unit,
    )
    compute_PNS_postprocessing(
        supernova_dicts["PNS"], simulation, file_name, dV, dOmega, jx, jy, jz
    )
    compute_PNScore_postprocessing(
        supernova_dicts["PNS_core"],
        simulation,
        file_name,
        dV,
        dOmega,
        jx,
        jy,
        jz,
    )
    compute_innercore_postprocessing(
        supernova_dicts["innercore"],
        simulation,
        file_name,
        dV,
        dOmega,
        jx,
        jy,
        jz,
    )
    compute_shock_postprocessing(
        supernova_dicts["shock"],
        simulation,
        file_name,
        dV,
        jx,
        jy,
        jz,
        supernova_dicts["PNS"]["local"]["r"][-1],
        supernova_dicts["innercore"]["local"]["r"][-1],
    )
    compute_gain_postprocessing(
        supernova_dicts["gain"],
        simulation,
        file_name,
        dV,
        supernova_dicts["PNS"]["local"]["r"][-1],
        supernova_dicts["shock"]["local"]["r"][-1],
        jx,
        jy,
        jz,
    )
    return time, supernova_dicts


def neutrino_step(
    context: dict, task: tuple[str, aerray]
) -> tuple[aerray, bool, dict, dict]:
    """
    Compute a single step of the neutrino postprocessing

    Parameters
    ----------
    context : dict
        contains the simulation, the weights for the neutrino signal and
        the indices
    task : tuple[str, aerray]
        file_name and PNS mass

    Returns
    -------
    tuple[aerray, bool, dict, dict]
        time, if the current timestep has the full output, full output,
        reduced_output
    """
    file_name, pns_mass = task
    simulation = context["simulation"]
    neutrino_dict, neutrino_red_dict = declare_neutrino_dictionary(
        simulation.dim, context["index_theta"]
    )
    time = simulation.time(file_name)
    save_loc = compute_neutrino_postprocessing(
        neutrino_dict,
        neutrino_red_dict,
        simulation,
        file_name,
        context["dOmega"],
        context["weights"],
        context["index500"],
        context["index_theta"],
        context["indices_theta_avg"],
        context["index_phi"],
        pns_mass,
    )
    return time, save_loc, neutrino_dict, neutrino_red_dict


def gws_step(
    context: dict, task: tuple[str, aerray, aerray, aerray, aerray]
) -> tuple[aerray, dict]:
    """
    Computes the GW postprocessing for a single timestep

    Parameters
    ----------
    context : dict
        Contains the solid angle, volume elemet, spherical harmonics,
        and gradient
    task : tuple[str, aerray, aerray, aerray, aerray]
        file_name, PNS core, PNS, innercore, and shock radii

    Returns
    -------
    tuple[aerray, dict]
        time and GWs dictionary
    """
    file_name, core_r, pns_r, innercore_r, shock_r = task
    simulation = context["simulation"]
    gws_dict = declare_GW_dictionary(simulation.dim)
    time = simulation.time(file_name)
    compute_gws_postprocessing(
        gws_dict,
        simulation,
        file_name,
        context["dOmega"],
        context["dV"],
        core_r,
        pns_r,
        innercore_r,
        shock_r,
        context["gradient"],
        context["Ylm"],
    )
    return time, gws_dict


def tidal_step(simulation: Simulation, task: tuple[aerray]) -> dict:
    """
    Computes the tidal deformability for a single timestep

    Parameters
    ----------
    simulation : Simulation
        simulation object
    task : tuple[aerray]
        radial profiles of: density, pressure, soundspeed, entropy

    Returns
    -------
    dict
        computed tidal deformability and love number for the PNS and
        its core
    """
    tidal_dict = declare_tidal_dictionary()
    compute_tidal_love(tidal_dict, simulation, *task)
    return tidal_dict


def spherical_harmonics_timestep(
    context: dict, task: tuple[str | None, aerray | None, aerray | None]
) -> tuple[aerray, dict]:
    """
    Computes the spherical harmonics decomposition for a single timestep
    and for the selected quantity

    Parameters
    ----------
    context : dict
        contains the simulation object, name of the quantity to get,
        the maximum harmonic index to compute, solid angle element,
        spherical harmonics object, and id the quantity is coming from
        the postprocessing
    task : tuple[str | None, aerray | None,aerray | None]
        file name, time, step to compute

    Returns
    -------
    tuple[aerray,dict]
        time, dictionary containing the computed timestep
    """
    file_name, time, dd_qt = task
    simulation = context["simulation"]
    spher_meta = None
    if not context["ispostprocessed"]:
        time = simulation.time(file_name)
        quantity = getattr(simulation, context["quantity_name"])
        dd_qt = quantity(file_name, **context["kwargs"])
    spher_meta = create_metadata_spherical_harmonics(dd_qt)
    sph_harm_dict = declare_spherical_harmonics_dicionary(simulation.dim)
    compute_spherical_harmonics_decomposition(
        sph_harm_dict,
        context["spher_harm"],
        dd_qt,
        simulation,
        context["dOmega"],
        context["lmax"],
    )
    return time, sph_harm_dict, spher_meta
