from __future__ import annotations

import os
from functools import cached_property

import numpy as np

from AeViz.simulation.classes.gain_data import GainData
from AeViz.simulation.classes.gws_data import GWsData
from AeViz.simulation.classes.innercore_data import InnerCoreData
from AeViz.simulation.classes.neutrinos import NeutrinoData
from AeViz.simulation.classes.pns_data import PNSData
from AeViz.simulation.classes.pnscore_data import PNSCoreData
from AeViz.simulation.classes.profiles_data import ProfilesData
from AeViz.simulation.classes.shock_data import ShockData
from AeViz.simulation.mixins.SimulationBase import SimulationCore
from AeViz.simulation.mixins.spherical_harmonics import (
    SphericalHarmonicsMethods,
)
from AeViz.units import aerray, u
from AeViz.utils.decorators.grid import get_grid
from AeViz.utils.decorators.simulation import hdf_isopen, smooth
from AeViz.utils.files.file_utils import create_series


class SupernovaMethods(SimulationCore):
    """
    Methods to calculate and handle data from a supernova simulation.
    So far any simulation in spherical coordinates is a supernova
    simulation.
    These functions are not meant to be used standalone, but rather to be
    imported into the Simulation class.
    """

    ## TIME POINTS
    def time_of_bounce(self):
        """
        Empirical criterion: time of bounce defined as the time at which
        the central density (max desity) raises above 2.5e14 g/cm^3
        before a rapid fall. If we do not reach that density we lower
        the threshold to 2
        """
        if self.tob is not None:
            return self.tob
        tob = None
        stor_path = self.storage_path
        if isinstance(stor_path, list):
            for ss in stor_path:
                if os.path.exists(os.path.join(ss, "tob.dat")):
                    tob = np.loadtxt(os.path.join(ss, "tob.dat")) * u.s
                    break
        else:
            if os.path.exists(os.path.join(stor_path, "tob.dat")):
                tob = np.loadtxt(os.path.join(stor_path, "tob.dat"))
                tob = tob * u.s
        if tob is None:
            rho_data = self.global_rho(False)
            rho_index = np.argmax(rho_data.data > 1.4e14 * u.g / u.cm**3)
            if rho_index == 0 or rho_data.time[rho_index] >= 0.6 * u.s:
                rho_index = np.argmax(rho_data.data > 2e14 * u.g / u.cm**3)
            tob = rho_data.time[rho_index]
        tob.set(name="tob", label=r"$t_\mathrm{b}$", limits=None)
        self.tob = tob
        return self.tob

    def time_of_explosion(self):
        """
        Empirical criterion: time of explosion defined as the time at
        which the explosion energy raises above 5e48 erg
        """
        ene = self.shock.unbound_matter_energy()
        shock_max = self.shock.radius(rad="max")
        index = np.where(
            (ene.data > (1e48 * u.erg)) & (shock_max.data > (500 * u.km))
        )[0][0]
        tm = ene.time[index]
        tm.set(name="toe", label=r"$t_\mathrm{exp}$", limits=None)
        return tm

    def time_of_BH(self):
        """
        Attempt to find when and if a BH is formed.
        For now is when the rho max raises above a certain limit
        (6e15 g/cm3)
        """
        rho_data = self.global_rho()
        rho_BH = 6e15 * u.g / u.cm**3

        return rho_data.time[np.argmax(rho_data.data >= rho_BH)]

    ## BOUNCE COMPACTNESS
    def bounce_compactness(self, mass=None):
        """
        Compactness parameter as defined in O'Connor 2011
        `10.1088/0004-637X/730/2/72`
        It returns the compacteness at bounce (maximum compactness of
        the core) for the model.
        If a mass at which the compactness has to be provided is
        specified it will return just a value
        """
        bounce_file = self.find_file_from_time(0, True)
        rho = self.rho(bounce_file)
        radius = self.cell.radius(self.ghost).to(u.km) / 1000
        dV = self.cell.dVolume_integration(self.ghost)
        if self.dim > 1:
            enclosed_mass = np.sum(rho * dV, axis=tuple(range(self.dim - 1)))
        enclosed_mass = np.cumsum(enclosed_mass).to(u.M_sun)
        compactness = enclosed_mass / radius
        if mass is not None:
            if not isinstance(mass, aerray):
                mass = mass * u.M_sun
            return compactness[np.argmax(enclosed_mass >= mass)]
        else:
            return compactness

    @get_grid
    @smooth
    @hdf_isopen
    def mass_flux(self, file_name, **kwargs):
        """
        Returns the radial mass flux at a given file.
        """
        rho = self.rho(file_name)
        radius = self.cell.radius(self.ghost)
        vr = self.radial_velocity(file_name)
        mflux = (rho * radius**2 * vr).to(u.M_sun / u.s)
        mflux.set(
            name="mass_flux",
            label=r"$\dot{M}$",
            limits=[-1, 1],
            log=False,
            cmap="Spectral_r",
        )
        return mflux

    @smooth
    def isodensity_radii(self, comp: float | aerray, **kwargs):
        dd = self.profiles.density()
        if not isinstance(comp, aerray):
            comp = comp * dd.data.unit
        indx = np.argmax(dd.data <= comp)
        rr = dd.radius[indx]
        rr.set(
            name=f"isodensity_line_{comp.to(u.g / u.cm**3).value:2e}",
            label=f"$R_{comp.to(u.g / u.cm**3).value:2e}$",
            limits=[0, 1e8],
        )
        return create_series(dd.time, rr)

    @cached_property
    def PNScore(self) -> PNSCoreData | None:
        """
        Returns the PNScore postprocessing

        Returns
        -------
        PNSCoreData | None
        """
        try:
            return PNSCoreData(self.storage_path, self.tob, None, self.dim)
        except ValueError:
            return None

    @cached_property
    def PNS(self) -> PNSData | None:
        """
        Returns the PNS postprocessing

        Returns
        -------
        PNSData | None
        """
        try:
            return PNSData(self.storage_path, self.tob, None, self.dim)
        except ValueError:
            return None

    @cached_property
    def innercore(self) -> InnerCoreData | None:
        """
        Returns the innercore postprocessing

        Returns
        -------
        InnerCoreData
        """
        try:
            return InnerCoreData(self.storage_path, self.tob, None, self.dim)
        except ValueError:
            return None

    @cached_property
    def gain(self) -> GainData | None:
        """
        Returns the gain region postprocessing

        Returns
        -------
        GainData
        """
        try:
            return GainData(self.storage_path, self.tob, None, self.dim)
        except ValueError:
            return None

    @cached_property
    def shock(self) -> ShockData | None:
        """
        Returns the shock region postprocessing

        Returns
        -------
        GainData
        """
        try:
            return ShockData(self.storage_path, self.tob, None, self.dim)
        except ValueError:
            return None

    @cached_property
    def profiles(self) -> ProfilesData | None:
        """
        Returns the shock region postprocessing

        Returns
        -------
        GainData
        """
        try:
            return ProfilesData(
                self.storage_path,
                self.tob,
                self.grid.radius,
                self.cell.dr_integration(self.ghost),
                self.dim,
            )
        except ValueError:
            return None

    @cached_property
    def neutrinos(self) -> NeutrinoData | None:
        """
        Returns the neutrino postprocessing

        Returns
        -------
        GainData
        """
        try:
            return NeutrinoData(
                self.storage_path,
                self.tob,
                self.grid,
                self.dim,
            )
        except ValueError:
            return None

    @cached_property
    def GWs(self) -> GWsData | None:
        return GWsData(
            self.load_log_file("grw.dat"),
            self.log_path,
            self.storage_path,
            self.tob,
            self.dim,
            self,
        )

    @cached_property
    def spherical_harmonics(self) -> SphericalHarmonicsMethods:
        return SphericalHarmonicsMethods(
            self.tob,
            self.storage_path,
            self.grid,
            self.cell.dr_integration(self.ghost),
            self.dim,
            self,
        )
