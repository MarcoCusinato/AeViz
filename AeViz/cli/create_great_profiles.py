import argparse
import os

import numpy as np

from AeViz.simulation.simulation import Simulation
from AeViz.units import u
from AeViz.utils.files.file_utils import save_hdf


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

    rho = sim.profiles.density()
    time = rho.time.to(u.s)
    radius = rho.radius.to(u.cm)
    rho = np.transpose(rho.data.to(u.g / u.cm**3))
    csound = np.transpose(sim.profiles.soundspeed().data.to(u.cm / u.s))
    p = np.transpose(sim.profiles.gas_pressure().data.to(u.erg / u.cm**3))
    eps = np.transpose(sim.profiles.internal_energy().data.to(u.erg / u.cm**3))
    t = np.transpose(sim.profiles.temperature().data.to(u.MeV))
    ye = np.transpose(sim.profiles.Ye().data.to(u.dimensionless_unscaled))
    vr = np.transpose(sim.profiles.radial_velocity().data.to(u.cm / u.s))
    phi = np.transpose(
        sim.profiles.gravitational_potential().data.to(u.erg / u.g)
    )
    g1 = np.transpose(sim.profiles.Gamma1().data.to(u.dimensionless_unscaled))
    rr = sim.PNS.radius(rad="avg").data.to(u.cm)

    save_hdf(
        sim.storage_path,
        "GREAT_profiles.h5",
        [
            "time",
            "radius",
            "rho",
            "Y_e",
            "pre",
            "internalenergy",
            "temperature",
            "c_S",
            "Gamma",
            "vrad",
            "potential",
            "nusphere",
        ],
        [time, radius, rho, ye, p, eps, t, csound, g1, vr, phi, rr],
    )


if __name__ == "__main__":
    main()
