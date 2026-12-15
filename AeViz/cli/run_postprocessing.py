import argparse
import os
import warnings

import numpy as np
from tqdm import tqdm

from AeViz.simulation.simulation import Simulation
from AeViz.utils.files.restart_utils import restart_from
from AeViz.utils.physics.postprocessing import (
    spherical_harmonics_postprocessing,
    supernova_gws_postprocessing,
    supernova_neutrino_postprocessing,
    supernova_postprocessing,
    tidal_deformability_postprocesing,
)


def main(args=None):
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--sim-name",
        type=str,
        required=True,
        help="Name of the simulation of which postprocessing ' \
                            'will be done.",
    )
    parser.add_argument(
        "--sim-path",
        type=str,
        default=None,
        required=False,
        help="Path of the simulation.",
    )
    parser.add_argument(
        "--tob",
        default=None,
        type=float,
        required=False,
        help="Sets the time of bounce manually and stores it into \
                            a file",
    )
    parser.add_argument(
        "--postprocessing",
        default=["all"],
        nargs="+",
        help="Selects which postprocessing to run: available 'all',"
        " 'supernova', 'neutrinos', 'tidal', 'GWs' ",
    )
    parser.add_argument(
        "--spherical-harmonics",
        nargs="+",
        default=[],
        help="Computes the spherical harmonics of the selected quantities",
    )
    parser.add_argument(
        "--show-warnings",
        action="store_true",
        help="Do not suppress numerical warnings",
        default=False,
    )
    parser.add_argument(
        "--restart-from",
        default=None,
        type=str,
        help="The name of the timestep from which to restart the "
        "postprocessing.",
    )
    parser.add_argument(
        "--processes",
        default=1,
        type=int,
        help="Number of processes to use.",
    )
    args = parser.parse_args()
    sim = Simulation(args.sim_name, args.sim_path)
    sim.neglect_new()  ## Probably not needed, here just for legacy reasons.
    if args.tob:
        sim.tob = args.tob
        stor_path = sim.storage_path
        if isinstance(stor_path, list):
            for ss in stor_path:
                np.savetxt(
                    os.path.join(ss, "tob.dat"),
                    np.array([args.tob]),
                )
        else:
            np.savetxt(
                os.path.join(stor_path, "tob.dat"),
                np.array([args.tob]),
            )
    pptypes = [pp.casefold() for pp in args.postprocessing]
    if "all" in pptypes:
        postprocessing = [
            supernova_postprocessing,
            supernova_neutrino_postprocessing,
            supernova_gws_postprocessing,
            tidal_deformability_postprocesing,
        ]
        restart_files = [
            "PNS_postprocessing.h5",
            "gain_postprocessing.h5",
            "innercore_postprocessing.h5",
            "profiles_postprocessing.h5",
            "PNScore_postprocessing.h5",
            "shock_postprocessing.h5",
            "neutrino_postprocessing.h5",
            "neutrino_reduced_postprocessing.h5",
            "GWs_postprocessing.h5",
            "tidal_postprocessing.h5",
        ]
    else:
        postprocessing = []
        restart_files = []
        if "supernova" in pptypes or "minimal" in pptypes:
            postprocessing.append(supernova_postprocessing)
            restart_files.extend(
                [
                    "PNS_postprocessing.h5",
                    "gain_postprocessing.h5",
                    "innercore_postprocessing.h5",
                    "profiles_postprocessing.h5",
                    "PNScore_postprocessing.h5",
                    "shock_postprocessing.h5",
                ]
            )
        if "neutrinos" in pptypes:
            postprocessing.append(supernova_neutrino_postprocessing)
            restart_files.extend(
                [
                    "neutrino_postprocessing.h5",
                    "neutrino_reduced_postprocessing.h5",
                ]
            )
        if "gws" in pptypes:
            postprocessing.append(supernova_gws_postprocessing)
            restart_files.append("GWs_postprocessing.h5")
        if "tidal" in pptypes or "love" in pptypes:
            postprocessing.append(tidal_deformability_postprocesing)
            restart_files.append("tidal_postprocessing.h5")

    if args.restart_from is not None:
        restart_from(
            sim,
            args.restart_from,
            restart_files,
        )

    pbar = tqdm(
        postprocessing,
        f"Postprocessing of {sim.simulation_name}",
        colour="#aaff00",
    )
    sph_harms = args.spherical_harmonics
    if args.show_warnings:
        for pp in pbar:
            pp(sim, True, args.processes)
        pbar_harmonics = tqdm(
            sph_harms,
            f"Spherical harmonics for {sim.simulation_name}",
            colour="#e8f405",
        )
        for sp in pbar_harmonics:
            spherical_harmonics_postprocessing(
                sim,
                sp,
                True,
                args.processes,
            )
    else:
        with (
            np.errstate(divide="ignore", invalid="ignore"),
            warnings.catch_warnings(),
        ):
            warnings.filterwarnings(
                "ignore", message="All-NaN slice encountered"
            )
            warnings.filterwarnings("ignore", message="Mean of empty slice")
            for pp in pbar:
                pp(sim, True, args.processes)
            pbar_harmonics = tqdm(
                sph_harms,
                f"Spherical harmonics for {sim.simulation_name}",
                colour="#e8f405",
            )
            for sp in pbar_harmonics:
                spherical_harmonics_postprocessing(
                    sim, sp, True, args.processes
                )


if __name__ == "__main__":
    main()
