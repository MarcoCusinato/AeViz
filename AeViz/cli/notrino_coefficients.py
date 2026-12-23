import argparse
import os
import warnings

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from AeViz.simulation import Simulation

SPECIES = ["nue", "nua", "nux"]
COLOURS = ["red", "blue", "black"]
PERC_RNEU = 1.0
TLIM = 0.05


def main(args=None):
    warnings.filterwarnings("ignore")
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--sim-name", required=True, type=str, help="Name of the simulation"
    )
    parser.add_argument(
        "--sim-path",
        type=str,
        default=None,
        required=False,
        help="Path of the simulation.",
    )
    parser.add_argument(
        "--time",
        required=True,
        type=float,
        help="Time at which you want to start using NOTRINO (in seconds)",
    )
    parser.add_argument(
        "--dt",
        type=float,
        default=0.001,
        help="Time Tipestep for saving the neutrino information (in seconds)",
    )
    parser.add_argument(
        "--show", action="store_true", default=False, help="Pop out the plot?"
    )
    parser.add_argument(
        "--model",
        required=True,
        type=int,
        help="model 1: absorption and transport opacities\n"
        "model 2: absorption and scattering opacities",
    )
    parser.add_argument(
        "--save",
        required=False,
        action="store_true",
        default=False,
        help="Saves the plot.",
    )

    args = parser.parse_args()
    TIMES = np.arange(
        args.time - TLIM, args.time + args.dt, args.dt, dtype=float
    )

    # Open the simulation
    sim = Simulation(args.sim_name, args.sim_path)
    if args.time > sim.time(-1).value:
        raise ValueError(
            "The choice of time has to be lower (Remember, remember, "
            "the postbounce time...)"
        )
    r = sim.cell.radius(sim.ghost)  # Radius of the simulation
    dV = sim.cell.dVolume_integration(sim.ghost)
    neu_sph = {
        comp: sim.neutrinos.radius(rad="min", comp=comp)
        for comp in ["nue", "nua", "nux"]
    }
    E_bin_sum = np.nansum(sim.cell.E_nu() * sim.cell.dE_nu())

    # Define arrays to store the data
    B0 = np.zeros(3)
    B1 = np.zeros(3)

    print(f"You will restart from file {sim.find_file_from_time(args.time)}")
    print(f"Radial average up to {PERC_RNEU:.2f} of neutrinosphere")
    print(
        f"Time average between {args.time - TLIM:.3f} s and {args.time:.3f} s"
    )

    # Save the position of the neutirnospheres of the different flavours
    # for the remapping times
    k_neu = {"nue": 0, "nua": 0, "nux": 0}
    # Set up the figure
    fig, ax = plt.subplots()
    ax.set_yscale("log")
    ax.set_xscale("log")
    ax.set_xlabel("Radius [cm]")
    ax.set_ylabel(r"$B_{\nu}$")
    ax.text(0.1, 0.9, f"{args.time:.3f} s", transform=ax.transAxes)
    for time in TIMES:
        time = float(time)
        T = sim.temperature(time)
        rho = sim.density(time)
        Xn = sim.neutron_fraction(time)
        Xp = sim.proton_fraction(time)
        Ye = sim.Ye(time)
        X = [Xn, Xp, Ye]

        # Absorption/emission opacity
        ka = sim.neutrino_absorption_opacity(time)
        if args.model == 1:
            # Transport opacity
            k_op = sim.neutrino_transport_opacities(time)
        elif args.model == 2:
            # Scattering opacity
            k_op = sim.neutrino_scattering_opacities(time)
        else:
            raise ValueError(
                "Sorry, not a valid choice for NOTRINO model."
                " It must be 1 or 2."
            )

        for i_species, species in enumerate(SPECIES):
            # Getting the position of the neutirnosphere at given time for the
            # given neutrino species
            it = np.argwhere(neu_sph[species].time == sim.time(time))[0][0]
            neu_sph_radius = neu_sph[species].data[it]
            # Getting the index corresponding to the position
            k = np.argmin(np.abs(r - PERC_RNEU * neu_sph_radius))
            k_ns = np.argmin(np.abs(r - neu_sph_radius))
            k_neu[species] = int(k)
            # Absorption calculations
            # Averaging the opacities over the energy bins
            ka_mean = (
                np.nansum(
                    ka[i_species]
                    * sim.cell.E_nu()[None, :]
                    * sim.cell.dE_nu()[None, :],
                    axis=-1,
                )
                / E_bin_sum
            )
            if species == "nux":
                # In this case, B0 is computed differently
                B0_loc = ka_mean / (
                    np.sqrt(rho * 1.0e-10)
                    * (np.maximum(T, T[k_ns]) ** 3)
                    * X[i_species]
                )
            else:
                B0_loc = ka_mean / (
                    (rho * 1e-10)
                    * (np.maximum(T, T[k_ns]) ** 2)
                    * X[i_species]
                )
            B0_loc_avg = np.nansum(
                B0_loc[:k, ...] * dV[:k, ...] * rho[:k, ...]
            ) / np.nansum(dV[:k, ...] * rho[:k, ...])
            B0[i_species] += B0_loc_avg

            if sim.dim == 1:
                k_op_r = k_op[i_species]
            else:
                k_op_r = k_op[i_species][..., 0]

            k_mean = (
                np.nansum(
                    k_op_r
                    * sim.cell.E_nu()[None, :]
                    * sim.cell.dE_nu()[None, :],
                    axis=-1,
                )
                / E_bin_sum
            )

            B1_loc = k_mean / (
                (rho * 1.0e-10) * (np.maximum(T, T[k_ns]) ** 2) * (Xn + Xp)
            )

            B1_loc_avg = np.nansum(
                B1_loc[:k, ...] * dV[:k, ...] * rho[:k, ...]
            ) / np.nansum(dV[:k, ...] * rho[:k, ...])
            B1[i_species] += B1_loc_avg

            if time == TIMES[0]:
                if sim.dim > 1:
                    B0_loc = np.nansum(
                        B0_loc[:k, ...] * dV[:k, ...] * rho[:k, ...], axis=0
                    ) / np.nansum(dV[:k, ...] * rho[:k, ...], axis=0)
                    B1_loc = np.nansum(
                        B1_loc[:k, ...] * dV[:k, ...] * rho[:k, ...], axis=0
                    ) / np.nansum(dV[:k, ...] * rho[:k, ...], axis=0)
                ax.plot(
                    r.value[: k_ns + 1],
                    B0_loc.value[: k_ns + 1],
                    color=COLOURS[i_species],
                    ls="-",
                )
                ax.plot(
                    r.value[: k_ns + 1],
                    B1_loc.value[: k_ns + 1],
                    color=COLOURS[i_species],
                    ls="--",
                )
                ax.plot(
                    r.value[k],
                    B0_loc.value[k],
                    color=COLOURS[i_species],
                    marker="o",
                )
                ax.plot(
                    r.value[k],
                    B1_loc.value[k],
                    color=COLOURS[i_species],
                    marker="o",
                )

    # Printing neutrino-spheres radii at the final time
    print(f"Neutrinosphere radius for nue: {neu_sph['nue'].data[it]:.2e} cm")
    print(f"Neutrinosphere radius for nua: {neu_sph['nua'].data[it]:.2e} cm")
    print(f"Neutrinosphere radius for nux: {neu_sph['nux'].data[it]:.2e} cm")
    print(f"Neutrinosphere temperature: {T[k_neu['nue']].max():.2e} MeV")

    B0 /= TIMES.shape[0]
    B1 /= TIMES.shape[0]

    rhomin = sim.initial_parameters["rhomin_neutrino"]

    print("\nPrint the whole namelist for NOTRINO ->")
    print(" &NOTRINOPARS")
    print(" NOTRINO_FLAG    = T,")
    print(" LAPSE = T,")
    print(" LORENTZ = T,")
    print(f" OPMOD   =           {args.model},")
    print(f" OPAC_MINDEN     =  {rhomin:.15e},")
    print(f" JANKA2001A_KAENUE_COEFF = {B0[0]:.15e},")
    print(f" JANKA2001A_KAENUA_COEFF = {B0[1]:.15e},")
    print(f" JANKA2001A_KAENUX_COEFF = {B0[2]:.15e},")
    print(f" JANKA2001A_KTRNUE_COEFF = {B1[0]:.15e},")
    print(f" JANKA2001A_KTRNUA_COEFF = {B1[1]:.15e},")
    print(f" JANKA2001A_KTRNUX_COEFF = {B1[2]:.15e},")
    print(f" JANKA2001A_TMIN =   {(T[k_neu['nue']].max() / 4.0):.14f}     ,")
    print(f" JANKA2001B_KAENUE_COEFF = {B0[0]:.15e},")
    print(f" JANKA2001B_KAENUA_COEFF = {B0[1]:.15e},")
    print(f" JANKA2001B_KAENUX_COEFF = {B0[2]:.15e},")
    print(f" JANKA2001B_KSCNUE_COEFF = {B1[0]:.15e},")
    print(f" JANKA2001B_KSCNUA_COEFF = {B1[1]:.15e},")
    print(f" JANKA2001B_KSCNUX_COEFF = {B1[2]:.15e},")
    print(f" JANKA2001B_TMIN =   {(T[k_neu['nue']].max() / 4.0):.14f}     ,")
    print(" WGHMOD  =           2,")
    print(" WGH_TANH_TAU0   =  1.333333333333333     ,")
    print(" WGH_FD_DTAU     =   0.25000000000000     ,")
    print(" HF      =   1.00000000000000")
    print(" /")

    ax.set_xlim(
        [
            r.value[0],
            2.0
            * np.max(
                [
                    neu_sph["nue"].data[it],
                    neu_sph["nua"].data[it],
                    neu_sph["nux"].data[it],
                ]
            ),
        ]
    )

    handles = [
        Line2D(
            [0], [0], color="red", ls="", marker="o", label=r"$\nu_\mathrm{e}$"
        ),
        Line2D(
            [0],
            [0],
            color="blue",
            ls="",
            marker="o",
            label=r"$\bar{\nu}_\mathrm{e}$",
        ),
        Line2D(
            [0],
            [0],
            color="black",
            ls="",
            marker="o",
            label=r"$\nu_\mathrm{x}$",
        ),
        Line2D([0], [0], color="grey", ls="-", label=r"$B_0$"),
        Line2D([0], [0], color="grey", ls="--", label=r"$B_1$"),  # , \
    ]
    ax.legend(handles=handles, loc="lower right")
    if args.save:
        stor_path = sim.storage_path
        if isinstance(stor_path, list):
            for pp in stor_path:
                fig.savefig(
                    os.path.join(pp, "notrino_coeff.pdf"),
                    bbox_inches="tight",
                )
        else:
            fig.savefig(
                os.path.join(stor_path, "notrino_coeff.pdf"),
                bbox_inches="tight",
            )

    if args.show:
        plt.show()


if __name__ == "__main__":
    main()
