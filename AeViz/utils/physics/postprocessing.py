from __future__ import annotations

import warnings

import numpy as np
from tqdm import tqdm

from AeViz.simulation.simulation import Simulation
from AeViz.spherical_harmonics.spherical_harmonics import SphericalHarmonics
from AeViz.units import u
from AeViz.utils.files.file_utils import (
    load_dataset,
    save_merge_dictionary_hdf,
)
from AeViz.utils.files.path_utils import (
    check_existence,
    get_postprocessing_checkpoints,
)
from AeViz.utils.files.restart_utils import sync_postprocessing
from AeViz.utils.physics.deformability_postprocessing import (
    declare_tidal_dictionary,
    tidal_quantity_metadata,
)
from AeViz.utils.physics.gain_postprocessing import (
    gain_quantity_metadata,
)
from AeViz.utils.physics.GW_postprocessing import (
    GWs_metadata,
    declare_GW_dictionary,
)
from AeViz.utils.physics.innercore_postprocessing import (
    innercore_quantity_metadata,
)
from AeViz.utils.physics.neutrino_postprocessing import (
    build_obs_grid,
    compute_weights,
    declare_neutrino_dictionary,
    neutrino_quantity_metadata,
)
from AeViz.utils.physics.parallel_utils import extend_dict, ordered_map
from AeViz.utils.physics.PNS_core_postprocessing import (
    PNScore_quantity_metadata,
)
from AeViz.utils.physics.PNS_postprocessing import (
    PNS_quantity_metadata,
)
from AeViz.utils.physics.postprocessing_steps import (
    declare_supernova_dictionaries,
    gws_step,
    neutrino_step,
    spherical_harmonics_timestep,
    supernova_step,
    tidal_step,
)
from AeViz.utils.physics.profiles_postprocessing import (
    create_profiles_metadata,
)
from AeViz.utils.physics.shock_postprocessing import (
    shock_quantity_metadata,
)
from AeViz.utils.physics.spherical_harmonics_postprocessing import (
    create_metadata_spherical_harmonics,
    declare_spherical_harmonics_dicionary,
)

checkpoints = get_postprocessing_checkpoints()


def supernova_postprocessing(
    simulation: Simulation, save_checkpoints: bool = True, processes: int = 1
) -> None:
    if (checkpoints[simulation.dim] == False) or (not save_checkpoints):
        checkpoint = len(simulation.hdf_file_list)
    else:
        checkpoint = checkpoints[simulation.dim]
    file_list = simulation.hdf_file_list
    pns_processed = []
    if check_existence(simulation, "PNS_postprocessing.h5"):
        sync_postprocessing(
            simulation,
            [
                "profiles_postprocessing.h5",
                "PNScore_postprocessing.h5",
                "PNS_postprocessing.h5",
                "innercore_postprocessing.h5",
                "shock_postprocessing.h5",
                "gain_postprocessing.h5",
            ],
        )
        pns_processed = load_dataset(
            simulation.storage_path,
            "PNS_postprocessing.h5",
            "processed_hdf",
            False,
        )
        if (
            len(pns_processed) == len(file_list)
            and pns_processed[-1] == file_list[-1]
        ):
            return
        tqdm.write(
            "Checkpoint found for the Supernova Postprocessing, "
            f"starting from {pns_processed[-1]}."
        )
    else:
        tqdm.write("Starting Supernova Postprocessing.")

    dV = simulation.cell.dVolume_integration(simulation.ghost)
    radius = simulation.cell.radius(simulation.ghost)
    grid = simulation.grid.cartesian_grid()
    dOmega = simulation.cell.dOmega(simulation.ghost)

    ## unpack the grid
    if simulation.dim == 1:
        X, Y, Z = grid * radius.unit, None, None
        rperp2 = radius**2
    elif simulation.dim == 2:
        rperp2 = (
            radius[None, :]
            * np.sin(simulation.cell.theta(simulation.ghost))[:, None]
        ) ** 2
        X, Y, Z = grid[0] * radius.unit, grid[1] * radius.unit, 0 * radius.unit
    elif simulation.dim == 3:
        rperp2 = (
            radius[None, None, :]
            * np.sin(simulation.cell.theta(simulation.ghost))[None, :, None]
        ) ** 2
        X, Y, Z = (
            grid[0] * radius.unit,
            grid[1] * radius.unit,
            grid[2] * radius.unit,
        )

    start_index = len(pns_processed)
    file_list = file_list[start_index:]
    supernova_dicts = declare_supernova_dictionaries(simulation)
    profiles_metadata = None
    pnscore_metadata = PNScore_quantity_metadata()
    pns_metadata = PNS_quantity_metadata()
    innercore_metadata = innercore_quantity_metadata()
    shock_metadata = shock_quantity_metadata()
    gain_metadata = gain_quantity_metadata()
    global_time = []
    check_index = 0
    context = {
        "simulation": simulation,
        "dV": dV,
        "dOmega": dOmega,
        "radius": radius,
        "grid": grid,
        "rperp2": rperp2,
        "XYZ": (X, Y, Z),
    }

    pbar = tqdm(
        ordered_map(supernova_step, file_list, context, processes),
        "Supernova postprocessing",
        total=(len(file_list)),
        colour="#008cff",
    )
    for i, (time, step) in enumerate(pbar):
        file_name = file_list[i]
        pbar.set_postfix(file=file_name)
        extend_dict(supernova_dicts, step)
        global_time.append(time)
        pns_processed.append(file_name)
        if (check_index >= checkpoint) and save_checkpoints:
            pbar.set_description("Saving.")
            if not profiles_metadata:
                profiles_metadata = create_profiles_metadata(
                    supernova_dicts["profiles"]
                )
            save_merge_dictionary_hdf(
                simulation,
                (global_time, supernova_dicts["profiles"], pns_processed),
                simulation.storage_path,
                "profiles_postprocessing.h5",
                None,
                **profiles_metadata,
            )
            save_merge_dictionary_hdf(
                simulation,
                (global_time, supernova_dicts["PNS_core"], pns_processed),
                simulation.storage_path,
                "PNScore_postprocessing.h5",
                ["global", "local"],
                **pnscore_metadata,
            )
            save_merge_dictionary_hdf(
                simulation,
                (global_time, supernova_dicts["PNS"], pns_processed),
                simulation.storage_path,
                "PNS_postprocessing.h5",
                ["global", "local"],
                **pns_metadata,
            )
            save_merge_dictionary_hdf(
                simulation,
                (global_time, supernova_dicts["innercore"], pns_processed),
                simulation.storage_path,
                "innercore_postprocessing.h5",
                ["global", "local"],
                **innercore_metadata,
            )
            save_merge_dictionary_hdf(
                simulation,
                (global_time, supernova_dicts["shock"], pns_processed),
                simulation.storage_path,
                "shock_postprocessing.h5",
                ["global", "local"],
                **shock_metadata,
            )
            save_merge_dictionary_hdf(
                simulation,
                (global_time, supernova_dicts["gain"], pns_processed),
                simulation.storage_path,
                "gain_postprocessing.h5",
                ["global", "local"],
                **gain_metadata,
            )
            check_index = 0
            supernova_dicts = declare_supernova_dictionaries(simulation)
            global_time = []
            pbar.set_description("Supernova postprocessing")
        else:
            check_index += 1

    if not profiles_metadata:
        profiles_metadata = create_profiles_metadata(
            supernova_dicts["profiles"]
        )
    save_merge_dictionary_hdf(
        simulation,
        (global_time, supernova_dicts["profiles"], pns_processed),
        simulation.storage_path,
        "profiles_postprocessing.h5",
        None,
        **profiles_metadata,
    )
    save_merge_dictionary_hdf(
        simulation,
        (global_time, supernova_dicts["PNS_core"], pns_processed),
        simulation.storage_path,
        "PNScore_postprocessing.h5",
        ["global", "local"],
        **pnscore_metadata,
    )
    save_merge_dictionary_hdf(
        simulation,
        (global_time, supernova_dicts["PNS"], pns_processed),
        simulation.storage_path,
        "PNS_postprocessing.h5",
        ["global", "local"],
        **pns_metadata,
    )
    save_merge_dictionary_hdf(
        simulation,
        (global_time, supernova_dicts["innercore"], pns_processed),
        simulation.storage_path,
        "innercore_postprocessing.h5",
        ["global", "local"],
        **innercore_metadata,
    )
    save_merge_dictionary_hdf(
        simulation,
        (global_time, supernova_dicts["shock"], pns_processed),
        simulation.storage_path,
        "shock_postprocessing.h5",
        ["global", "local"],
        **shock_metadata,
    )
    save_merge_dictionary_hdf(
        simulation,
        (global_time, supernova_dicts["gain"], pns_processed),
        simulation.storage_path,
        "gain_postprocessing.h5",
        ["global", "local"],
        **gain_metadata,
    )
    tqdm.write("Supernova postprocessing completed!")


def supernova_neutrino_postprocessing(
    simulation: Simulation,
    save_checkpoints: bool = True,
    processes: int = 1,
) -> None:
    if (checkpoints[simulation.dim] == False) or (not save_checkpoints):
        checkpoint = len(simulation.hdf_file_list)
    else:
        checkpoint = checkpoints[simulation.dim]
    file_list = simulation.hdf_file_list
    postprocessed = []
    if check_existence(simulation, "neutrino_postprocessing.h5"):
        sync_postprocessing(
            simulation,
            [
                "neutrino_reduced_postprocessing.h5",
                "neutrino_postprocessing.h5",
            ],
        )
        postprocessed = load_dataset(
            simulation.storage_path,
            "neutrino_postprocessing.h5",
            "processed_hdf",
            False,
        )
        if (
            len(postprocessed) == len(file_list)
            and postprocessed[-1] == file_list[-1]
        ):
            return
        tqdm.write(
            f"Checkpoint found for the Neutrino Postprocessing, "
            f"starting from {postprocessed[-1]}."
        )
    else:
        tqdm.write("Starting Neutrino Postprocessing.")
    if not check_existence(simulation, "PNS_postprocessing.h5"):
        warnings.warn(
            "No PNS mass saved, run the supernova postprocessing first."
        )
        return
    pns_mass = load_dataset(
        simulation.storage_path,
        "PNS_postprocessing.h5",
        "global/mass",
        False,
    )

    start_index = len(postprocessed)
    end_index = min(len(file_list), len(pns_mass))
    file_list = file_list[start_index:end_index]
    index500 = np.argmax(simulation.grid.radius >= (500 * u.km))
    dOmega = simulation.cell.dOmega(simulation.ghost)
    theta = simulation.cell.theta(simulation.ghost)
    phi = simulation.cell.phi(simulation.ghost)
    index_theta = None
    index_phi = None
    weights = [[None, None], [None, None], [None, None]]
    indices_theta_avg = 0
    if simulation.dim > 1:
        index_theta = [
            np.argmax(simulation.grid.theta >= (dd * u.deg))
            for dd in (np.arange(19) * 10)
        ]
        index_theta[-1] = -1 if index_theta[-1] == 0 else index_theta[-1]
        weights[0] = compute_weights(
            theta, phi, 0 * u.radian, np.pi / 2 * u.radian, simulation.dim
        )
        indices_theta_avg = [
            np.argmax(theta >= (6 * u.deg)),
            np.argmax(theta >= (86 * u.deg)),
            np.argmax(theta >= (94 * u.deg)),
        ]
    if simulation.dim > 2:
        index_phi = 0
        weights[1] = compute_weights(
            theta, phi, 0 * u.radian, 0 * u.radian, simulation.dim
        )
        _, alpha, beta = build_obs_grid(64)
        weights[2] = compute_weights(theta, phi, alpha, beta, simulation.dim)
    neutrino_dict, neutrino_red_dict = declare_neutrino_dictionary(
        simulation.dim, index_theta
    )
    neutrino_metadata = neutrino_quantity_metadata(index_theta)
    global_time = []
    reduced_time = []
    check_index = 0
    context = {
        "simulation": simulation,
        "dOmega": dOmega,
        "weights": weights,
        "index500": index500,
        "index_theta": index_theta,
        "indices_theta_avg": indices_theta_avg,
        "index_phi": index_phi,
    }
    tasks = (
        (file_name, pns_mass[i + start_index])
        for i, file_name in enumerate(file_list)
    )
    pbar = tqdm(
        ordered_map(neutrino_step, tasks, context, processes),
        "Neutrino postprocessing",
        total=len(file_list),
        colour="#07ff9c",
    )
    for i, (time, save_loc, neutrino_stp, neutrino_red_stp) in enumerate(pbar):
        file_name = file_list[i]
        pbar.set_postfix(file=file_name)
        time = simulation.time(file_name)
        global_time.append(time)
        extend_dict(neutrino_dict, neutrino_stp)
        extend_dict(neutrino_red_dict, neutrino_red_stp)
        if save_loc:
            reduced_time.append(time)
        postprocessed.append(file_name)
        if (check_index >= checkpoint) and save_checkpoints:
            pbar.set_description("Saving.")
            save_merge_dictionary_hdf(
                simulation,
                (reduced_time, neutrino_dict, postprocessed),
                simulation.storage_path,
                "neutrino_postprocessing.h5",
                ["nue", "nua", "nux"],
                **neutrino_metadata,
            )
            save_merge_dictionary_hdf(
                simulation,
                (global_time, neutrino_red_dict, postprocessed),
                simulation.storage_path,
                "neutrino_reduced_postprocessing.h5",
                ["nue", "nua", "nux"],
                **neutrino_metadata,
            )
            check_index = 0
            neutrino_dict, neutrino_red_dict = declare_neutrino_dictionary(
                simulation.dim,
                index_theta,
            )
            global_time = []
            reduced_time = []
            pbar.set_description("Neutrino postprocessing")
        else:
            check_index += 1
    save_merge_dictionary_hdf(
        simulation,
        (reduced_time, neutrino_dict, postprocessed),
        simulation.storage_path,
        "neutrino_postprocessing.h5",
        ["nue", "nua", "nux"],
        **neutrino_metadata,
    )
    save_merge_dictionary_hdf(
        simulation,
        (global_time, neutrino_red_dict, postprocessed),
        simulation.storage_path,
        "neutrino_reduced_postprocessing.h5",
        ["nue", "nua", "nux"],
        **neutrino_metadata,
    )
    tqdm.write("Neutrino postprocessing completed!")


def supernova_gws_postprocessing(
    simulation: Simulation,
    save_checkpoints: bool = True,
    processes: int = 1,
) -> None:
    if simulation.dim == 1:
        return
    if (checkpoints[simulation.dim] == False) or (not save_checkpoints):
        checkpoint = len(simulation.hdf_file_list)
    else:
        checkpoint = checkpoints[simulation.dim]
    file_list = simulation.hdf_file_list
    postprocessed = []
    if check_existence(simulation, "GWs_postprocessing.h5"):
        postprocessed = load_dataset(
            simulation.storage_path,
            "GWs_postprocessing.h5",
            "processed_hdf",
            False,
        )
        if (
            len(postprocessed) == len(file_list)
            and postprocessed[-1] == file_list[-1]
        ):
            return
        tqdm.write(
            "Checkpoint found for the Gravitational Waves Postprocessing, "
            f" starting from {postprocessed[-1]}."
        )
    else:
        tqdm.write("Starting Gravitational Waves Postprocessing.")
    gws_dict = declare_GW_dictionary(simulation.dim)
    gws_metadata = GWs_metadata()
    global_time = []
    check_index = 0
    dOmega = simulation.cell.dOmega(simulation.ghost)
    dV = simulation.cell.dVolume_integration(simulation.ghost)
    gradient = None
    Ylm = None
    if simulation.dim == 3:
        theta = simulation.grid.theta
        phi = simulation.grid.phi
        radius = simulation.grid.radius
        gradient = []
        Ylm = []
        harm = SphericalHarmonics()
        for m in range(-2, 3):
            Y2m_r = (
                harm.Ylm_conj(m, 2, theta, phi)[..., None]
                * radius[None, None, :] ** 2
            )
            gradient.append(simulation.grid.gradient(Y2m_r, True))
            Ylm.append(
                Y2m_r * radius[None, None, ...] ** 2 * dOmega[..., None]
            )

    core_radius = load_dataset(
        simulation.storage_path,
        "PNScore_postprocessing.h5",
        "local/r",
        False,
    )
    pns_radius = load_dataset(
        simulation.storage_path,
        "PNS_postprocessing.h5",
        "local/r",
        False,
    )
    innercore_radius = load_dataset(
        simulation.storage_path,
        "innercore_postprocessing.h5",
        "local/r",
        False,
    )
    shock_radius = load_dataset(
        simulation.storage_path,
        "shock_postprocessing.h5",
        "local/r",
        False,
    )
    start_index = len(postprocessed)
    end_index = min(
        len(file_list),
        core_radius.shape[-1],
        pns_radius.shape[-1],
        innercore_radius.shape[-1],
        shock_radius.shape[-1],
    )
    file_list = file_list[start_index:end_index]
    context = {
        "simulation": simulation,
        "dOmega": dOmega,
        "dV": dV,
        "gradient": gradient,
        "Ylm": Ylm,
    }
    tasks = (
        (
            file_name,
            core_radius[..., i + start_index],
            pns_radius[..., i + start_index],
            innercore_radius[..., i + start_index],
            shock_radius[..., i + start_index],
        )
        for i, file_name in enumerate(file_list)
    )

    pbar = tqdm(
        ordered_map(gws_step, tasks, context, processes),
        "GWs postprocessing",
        total=len(file_list),
        colour="#ffa407",
    )
    for i, (time, gw_stp) in enumerate(pbar):
        file_name = file_list[i]
        pbar.set_postfix(file=file_name)
        time = simulation.time(file_name)
        global_time.append(time)
        extend_dict(gws_dict, gw_stp)
        postprocessed.append(file_name)
        if (check_index >= checkpoint) and save_checkpoints:
            pbar.set_description("Saving.")
            save_merge_dictionary_hdf(
                simulation,
                (global_time, gws_dict, postprocessed),
                simulation.storage_path,
                "GWs_postprocessing.h5",
                None,
                **gws_metadata,
            )
            check_index = 0
            gws_dict = declare_GW_dictionary(simulation.dim)
            global_time = []
            pbar.set_description("GWs postprocessing")
        else:
            check_index += 1

    save_merge_dictionary_hdf(
        simulation,
        (global_time, gws_dict, postprocessed),
        simulation.storage_path,
        "GWs_postprocessing.h5",
        None,
        **gws_metadata,
    )


def tidal_deformability_postprocesing(
    simulation: Simulation,
    save_checkpoints: bool = True,
    processes: int = 1,
) -> None:
    if (checkpoints[simulation.dim] == False) or (not save_checkpoints):
        checkpoint = len(simulation.hdf_file_list)
    else:
        checkpoint = checkpoints[simulation.dim]
    file_list = simulation.hdf_file_list
    postprocessed = []
    if check_existence(simulation, "tidal_postprocessing.h5"):
        postprocessed = load_dataset(
            simulation.storage_path,
            "tidal_postprocessing.h5",
            "processed_hdf",
            False,
        )
        if (len(postprocessed) == len(file_list)) and (
            postprocessed[-1] == file_list[-1]
        ):
            return
        tqdm.write(
            "Checkpoint found for the Tidal Deformabilty Postprocessing, "
            f" starting from {postprocessed[-1]}."
        )
    else:
        tqdm.write("Starting Tidal Deformabilty Postprocessing.")

    if not check_existence(simulation, "profiles_postprocessing.h5"):
        warnings.warn(
            "No profiles saved, run the supernova postprocessing first."
        )
        return
    rho = load_dataset(
        simulation.storage_path,
        "profiles_postprocessing.h5",
        "rho_profile",
        True,
    )
    tm = rho.time
    rho = rho.data
    cs = load_dataset(
        simulation.storage_path,
        "profiles_postprocessing.h5",
        "soundspeed_profile",
        False,
    )
    s = load_dataset(
        simulation.storage_path,
        "profiles_postprocessing.h5",
        "entropy_profile",
        False,
    )
    p = load_dataset(
        simulation.storage_path,
        "profiles_postprocessing.h5",
        "gas_pressure_profile",
        False,
    )
    start_index = len(postprocessed)
    end_index = min(len(file_list), len(tm))
    file_list = file_list[start_index:end_index]
    tasks = (
        (
            rho[:, i + start_index],
            p[:, i + start_index],
            cs[:, i + start_index],
            s[:, i + start_index],
        )
        for i in range(len(file_list))
    )
    global_time = []
    tidal_dict = declare_tidal_dictionary()
    tidal_meta = tidal_quantity_metadata()
    check_index = 0
    pbar = tqdm(
        ordered_map(tidal_step, tasks, simulation, processes),
        "Tidal deformability postprocessing",
        total=len(file_list),
        colour="#c507ff",
    )
    for i, tidal_stp in enumerate(pbar):
        file_name = file_list[i]
        pbar.set_postfix(file=file_name)
        time = tm[i + start_index]
        global_time.append(time)
        extend_dict(tidal_dict, tidal_stp)
        postprocessed.append(file_name)
        if (check_index >= checkpoint) and save_checkpoints:
            pbar.set_description("Saving.")
            save_merge_dictionary_hdf(
                simulation,
                (global_time, tidal_dict, postprocessed),
                simulation.storage_path,
                "tidal_postprocessing.h5",
                ["PNS", "core"],
                **tidal_meta,
            )
            check_index = 0
            tidal_dict = declare_tidal_dictionary()
            global_time = []
            pbar.set_description("Tidal deformability postprocessing")
        else:
            check_index += 1

    save_merge_dictionary_hdf(
        simulation,
        (global_time, tidal_dict, postprocessed),
        simulation.storage_path,
        "tidal_postprocessing.h5",
        ["PNS", "core"],
        **tidal_meta,
    )


def spherical_harmonics_postprocessing(
    simulation: Simulation,
    quantity_name: str,
    save_checkpoints: bool = True,
    processes: int = 1,
) -> None:
    kwargs = {}
    ispostprocessed = False
    if simulation.dim == 1:
        return
    out_name = f"{quantity_name}_spherical_harmonics_decomposition.h5"
    subclass = None
    if "." in quantity_name:
        ispostprocessed = True
        obnm = quantity_name.split(".")
        if len(obnm) > 2:
            raise ValueError("Too many subclasses.")
        subclass = obnm[0]
        quantity_name = obnm[1]
    if "-" in quantity_name:
        splits = quantity_name.split("-")
        if len(splits) > 1:
            quantity_name = splits[0]
            for spl in splits[1:]:
                if not "=" in spl:
                    raise ValueError(f"Kwarg {spl} not recognised")
                nn, vv = spl.split("=")
                kwargs[nn] = vv

    out_name = (
        f"{subclass}.{quantity_name}"
        if subclass is not None
        else f"{quantity_name}"
    )
    for kk in sorted(kwargs.keys()):
        out_name = f"{out_name}_{kk}={kwargs[kk]}"
    out_name = f"{out_name}_spherical_harmonics_decomposition.h5"
    if (checkpoints[simulation.dim] == False) or (not save_checkpoints):
        checkpoint = len(simulation.hdf_file_list)
    else:
        checkpoint = checkpoints[simulation.dim]
    file_list = simulation.hdf_file_list
    postprocessed = []
    if check_existence(simulation, out_name):
        postprocessed = load_dataset(
            simulation.storage_path,
            out_name,
            "processed_hdf",
            False,
        )
        if (len(postprocessed) == len(file_list)) and (
            postprocessed[-1] == file_list[-1]
        ):
            return
        tqdm.write(
            f"Checkpoint found for the {quantity_name} "
            "spherical harmonis decomposition, "
            f" starting from {postprocessed[-1]}."
        )
    else:
        tqdm.write(
            f"Starting spherical harmonics decomposition of {quantity_name}."
        )
    if ispostprocessed:
        assert hasattr(getattr(simulation, subclass), quantity_name), (
            f"The selected quantity ({subclass}.{quantity_name}) is not "
            "present in the simulation."
        )
    else:
        assert hasattr(simulation, quantity_name), (
            f"The selected quantity ({quantity_name}) is not "
            "present in the simulation."
        )
    deco_quantity = None
    spher_meta = None
    if ispostprocessed:
        deco_quantity = getattr(getattr(simulation, subclass), quantity_name)(
            **kwargs
        )
        tm_deco = deco_quantity.time
        deco_quantity = deco_quantity.data
        spher_meta = create_metadata_spherical_harmonics(deco_quantity)

    start_index = len(postprocessed)
    end_index = (
        min(len(file_list), deco_quantity.shape[-1])
        if deco_quantity is not None
        else len(file_list)
    )
    file_list = file_list[start_index:end_index]
    global_time = []
    sph_harm_dict = declare_spherical_harmonics_dicionary(simulation.dim)
    check_index = 0
    dOmega = (
        simulation.cell.dOmega(simulation.ghost)
        if ispostprocessed
        else simulation.cell.dOmega(simulation.ghost)[..., None]
    )
    spher_harm = SphericalHarmonics()
    lmax = int((len(simulation.grid.theta) / 2 - 1) * 1.11)
    context = {
        "simulation": simulation,
        "ispostprocessed": ispostprocessed,
        "spher_harm": spher_harm,
        "quantity_name": quantity_name,
        "dOmega": dOmega,
        "lmax": lmax,
        "kwargs": kwargs,
    }
    tasks = (
        (
            (f, tm_deco[i + start_index], deco_quantity[..., i + start_index])
            for i, f in enumerate(file_list)
        )
        if ispostprocessed
        else ((f, None, None) for f in file_list)
    )
    cc = lambda: np.random.randint(0, 256)
    color = f"#{cc():02x}{cc():02x}{cc():02x}"
    pbar = tqdm(
        ordered_map(
            spherical_harmonics_timestep,
            tasks,
            context,
            processes,
        ),
        f"Spherical harmonics decomposition of {quantity_name}",
        total=len(file_list),
        colour=color,
    )
    for i, (time, sph_step, spher_meta) in enumerate(pbar):
        file_name = file_list[i]
        pbar.set_postfix(file=file_name)
        global_time.append(time)
        extend_dict(sph_harm_dict, sph_step)
        postprocessed.append(file_name)
        if (check_index >= checkpoint) and save_checkpoints:
            pbar.set_description("Saving.")

            save_merge_dictionary_hdf(
                simulation,
                (global_time, sph_harm_dict, postprocessed),
                simulation.storage_path,
                out_name,
                None,
                **spher_meta,
            )
            check_index = 0
            sph_harm_dict = declare_spherical_harmonics_dicionary(
                simulation.dim
            )
            global_time = []
            pbar.set_description(
                f"Spherical harmonics decomposition of {quantity_name}",
            )
        else:
            check_index += 1
    save_merge_dictionary_hdf(
        simulation,
        (global_time, sph_harm_dict, postprocessed),
        simulation.storage_path,
        out_name,
        None,
        **spher_meta,
    )
