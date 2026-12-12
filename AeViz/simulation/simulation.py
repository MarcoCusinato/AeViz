from AeViz.simulation.mixins.composition import CompositionMethods
from AeViz.simulation.mixins.global_quantities import GlobalMethods
from AeViz.simulation.mixins.hydro import HydroMethods
from AeViz.simulation.mixins.instabilities import InstabilitiesMethods
from AeViz.simulation.mixins.magnetic_fields import MagneticFieldsMethods
from AeViz.simulation.mixins.neutrinos import NeutrinoMethods
from AeViz.simulation.mixins.SimulationBase import SimulationCore
from AeViz.simulation.mixins.supernova import SupernovaMethods
from AeViz.simulation.mixins.thermo import ThermodynamicsMethods


class Simulation(
    CompositionMethods,
    GlobalMethods,
    HydroMethods,
    MagneticFieldsMethods,
    NeutrinoMethods,
    SupernovaMethods,
    ThermodynamicsMethods,
    InstabilitiesMethods,
    SimulationCore,
):
    def __init__(self, simulation_name, simulation_folder_path=None, dim=None):
        super().__init__(simulation_name, simulation_folder_path, dim)
        self.tob = self.time_of_bounce()
