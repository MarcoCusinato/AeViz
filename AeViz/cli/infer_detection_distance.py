import argparse

import numpy as np

import AeViz.GWs.interferometers
import AeViz.utils.snewpy
from AeViz.simulation.simulation import Simulation
from AeViz.units import u

"""
This script is used to infer the maximum detection distance for
neutrino and GW signals. The wqay it works it is very simplistic,
therefore I invite people to look at proper pipelines for a proper
detection rate. Said this, the simplistic way I use is to find the
distance at which the SNR (for GWs) or the event detection number
(for neutrinos) falls below a certain threshold. Additionally,
the GWsData class has many more options to compute the SNR, this will
use the default that should be good enough for most cases.
"""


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
        "--channel",
        type=str,
        required=True,
        help="Multimessenger channel to look at: possible values "
        "[GWs, neutrinos]",
    )
    parser.add_argument(
        "--los",
        type=str,
        default="eq",
        help="The line of sight to compute the equivalent"
        "neutrino emission of: possible values ['all',"
        "eq, pol, avg]. For the GWs avg is not available. Can also be an"
        " angle of view in case of neutrinos.",
    )
    parser.add_argument(
        "--threshold",
        type=float,
        default=15,
        help="SNR or detection rate threshold.",
    )
    parser.add_argument(
        "--detector",
        type=str,
        required=True,
        help="The name of the neutrino or GW wave detector to use.",
    )
    parser.add_argument(
        "--mode",
        type=str,
        required=False,
        default="energy",
        help="The computation of the characteristic GW strain "
        "available modes ['fft', 'energy']",
    )
    parser.add_argument(
        "--gws-component",
        type=str,
        required=False,
        default="matter",
        help="Which component of the GW signal to compute the SNR of"
        " possibilities among ['matter', 'tot', 'nue', 'nua', 'nux', 'nu']"
        " default 'matter'.",
    )
    parser.add_argument(
        "--transformation",
        type=str,
        default="NoTransformation",
        help="The flavour transformation to use in the neutrino detection.",
    )
    parser.add_argument(
        "--time-range",
        type=float,
        nargs="+",
        default=None,
        help="The part of the signal to consider.",
    )
    args = parser.parse_args()
    sim = Simulation(args.sim_name, args.sim_path)
    ref_distance = 10 * u.kpc
    if args.channel == "neutrinos":
        try:
            angle = int(args.los)
        except ValueError:
            angle = args.los
        tot_ev = sim.neutrinos.total_event_number(
            angle=angle,
            distance=ref_distance,
            time_range=args.time_range,
            transformation=args.transformation,
            detector=args.detector,
        )
        max_distance = ref_distance * np.sqrt(tot_ev / args.threshold)
        det = getattr(AeViz.utils.snewpy, args.detector.lower())

    elif args.channel == "GWs":
        if args.los not in ["eq", "pol"]:
            raise ValueError("Line of sight not available for GWs.")
        snr = sim.GWs.SNR(
            detector=args.detector,
            los=args.los,
            comp=args.gws_component,
            distance=ref_distance,
            time_range=args.time_range,
            mode=args.mode,
        )
        max_distance = ref_distance * snr / args.threshold
        det = getattr(AeViz.GWs.interferometers, args.detector)
    else:
        raise TypeError("Channel not recognized.")

    print("--------------------------------------------")
    print(f"Model: {sim.simulation_name}")
    print(f"Channel: {args.channel}")
    print(f"Threshold: {args.threshold}")
    print(f"Detector: {det.name}")
    print(f"Line of sight: {args.los}")
    if args.channel == "neutrinos":
        print(f"Transormation: {args.transformation}")
    if args.channel == "GWs":
        print(f"GW component: {args.gws_component}")
    print(
        f"Maximum detection distance: {max_distance.to(u.kpc).value:.3f} [kpc]"
    )
    print("--------------------------------------------")


if __name__ == "__main__":
    main()
