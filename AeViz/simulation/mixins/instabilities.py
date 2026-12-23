from typing import Literal

import numpy as np

from AeViz.simulation.mixins.SimulationBase import SimulationCore
from AeViz.units import aerray, u
from AeViz.utils.decorators.grid import get_grid
from AeViz.utils.decorators.simulation import finite_differences, smooth
from AeViz.utils.files.string_utils import merge_strings
from AeViz.utils.math_utils import IDL_derivative


class InstabilitiesMethods(SimulationCore):
    """
    Function to process convection and instabilities data from a simulation
    in spherical coordinates.
    These functions are not meant to be used standalone, but rather to be
    imported into the Simulation class.
    """

    ## -----------------------------------------------------------------
    ## CONVECTION AND INSTABILITIES DATA
    ## -----------------------------------------------------------------

    @get_grid
    @smooth
    @finite_differences
    def BV_frequency(self, file_name, mode=1, **kwargs):
        """
        Returns the Brunt-Vaisala frequency at specific timestep.
        """
        rho = self.rho(file_name)
        radius = self.cell.radius(self.ghost)
        BV = (
            1
            / self.soundspeed(file_name) ** 2
            * IDL_derivative(radius, self.gas_pressure(file_name))
            - IDL_derivative(radius, rho)
        ) / rho
        if mode == 1:
            """
            check e.g. Gossan+20 `10.1093/mnras/stz3243`
            """
            geff = IDL_derivative(
                radius, self.gravitational_potential(file_name)
            )
        elif mode == 2:
            """
            Check Fryer+21 ` 10.1134/S1063772921100103`
            """

            vr = self.radial_velocity(file_name)
            geff = IDL_derivative(
                radius, self.gravitational_potential(file_name)
            ) - vr * IDL_derivative(radius, vr)
        else:
            raise ValueError("Mode not recognized.")
        BV = geff * BV
        BV.unit = BV.unit.decompose()
        BV.set(
            name="BV_frequency2",
            label=r"$\omega^2_\mathrm{BV}$",
            cmap="RdYlBu_r",
            log=True,
            limits=[-1e5, 1e5],
        )
        return BV

    @get_grid
    @smooth
    @finite_differences
    def convective_velocity(self, file_name, **kwargs):
        """
        Returns the convective velocity at specific timestep. Defined as
        in `https://doi.org/10.3847/1538-4357/ac4507`:
        v_conv = <vr-vr_ave>_omega
        """
        rho = self.rho(file_name)
        vr = self.radial_velocity(file_name)
        vrave = self.grid.omega_average(vr * rho) / self.grid.omega_average(
            rho
        )
        vconv = np.sqrt(self.grid.omega_average((vr - vrave) ** 2))
        vconv.set(
            name="vconv",
            label=r"$v_\mathrm{conv}$",
            cmap="Spectral_r",
            log=True,
            limits=[-1e9, 1e9],
        )
        return vconv

    @get_grid
    @smooth
    @finite_differences
    def turbulent_velocity(self, file_name, **kwargs):
        """
        Returns the turbulent velocity at specific timestep. Defined as
        in `https://doi.org/10.3847/1538-4357/ac4507`:
        v_conv = <(v-v_ave)²>^0.5_omega
        """
        rho = self.rho(file_name)
        rho_ave = self.grid.omega_average(rho)
        vr, vtheta, vphi = (
            self.radial_velocity(file_name),
            self.theta_velocity(file_name),
            self.phi_velocity(file_name),
        )
        vrave, vthetaave, vphiave = (
            self.grid.omega_average(vr * rho) / rho_ave,
            aerray(0, unit=u.cm / u.s),
            self.grid.omega_average(vphi * rho) / rho_ave,
        )
        vturb = (
            self.grid.omega_average(
                (vr - vrave) ** 2
                + (vtheta - vthetaave) ** 2
                + (vphi - vphiave) ** 2
            )
            ** 0.5
        )
        vturb.set(
            name="vturb",
            label=r"$v_\mathrm{turb}$",
            cmap="cividis",
            log=True,
            limits=[1e8, 1e10],
        )
        return vturb

    @get_grid
    @smooth
    @finite_differences
    def convective_flux(self, file_name, **kwargs):
        """
        Returns the convective flux at specific timestep. Defined as
        in `https://doi.org/10.3847/1538-4357/ac4507`:
        F_conv = <(0.5 rho v_turb² + e + P)v_conv>_omega
        """
        flux = self.grid.omega_average(
            (
                0.5
                * self.rho(file_name)
                * self.turbulent_velocity(file_name) ** 2
                + self.internal_energy(file_name)
                + self.gas_pressure(file_name)
            )
            * self.convective_velocity(file_name)
        )
        flux.set(
            name="Fconv",
            label=r"$F_\mathrm{conv}$",
            cmap="RdYlGn_r",
            log=True,
            limits=[-1e40, 1e40],
        )
        return flux.to(u.erg / u.s / u.cm**2)

    @get_grid
    @smooth
    @finite_differences
    def Rossby_number(self, file_name, lenghtscale=True, axis=None, **kwargs):
        """
        Returns the Rossby number at specific timestep. Defined as
        in `https://doi.org/10.3847/1538-4357/ac4507`:
        Ro = v_conv / (Omega R)
        If lenghtscale is True, the Rossby number is divided by a sort
        of typical lenghtscale of the convection.
        H = 1/|∂_r ρ/ρ|
        """
        if lenghtscale:
            H = 1 / np.abs(
                IDL_derivative(
                    self.cell.radius(self.ghost), self.rho(file_name)
                )
                / self.rho(file_name)
                * self.cell.radius(self.ghost)
            )
        else:
            H = 1
        ross = (
            self.convective_velocity(file_name)
            / (
                self.cell.radius(self.ghost)
                * self.omega(file_name, axis=axis)
                * H
            )
            * u.radian
        )
        ross.set(
            name="Rossby",
            label=r"$Ro$",
            cmap="RdYlBu_r",
            log=False,
            limits=[0, 1],
        )
        return ross

    @get_grid
    @smooth
    @finite_differences
    def epicyclic_frequency(self, file_name, axis=None, **kwargs):
        """
        Returns the epicyclic frequency at specific timestep. Defined as
        kappa² = ( (2Ω) /  R ) ∂(R²Ω)/∂R
        R is the cylindrical radius
        """
        if self.dim == 1:
            return None
        if axis is None or self.dim < 3:
            # get the spherical coordinates
            r = self.cell.radius(self.ghost)
            theta = self.cell.theta(self.ghost)
            # get the rotational frequency
            omega = self.omega(file_name)
            # We need to derive omega by r and theta
            domgdr = IDL_derivative(r, omega)
            domgdtheta = IDL_derivative(theta, omega, "theta")
            # fix r and theta dimensions according to the simulation dimension
            if self.dim == 2:
                r = r[None, :]
                theta = theta[:, None]
            elif self.dim == 3:
                r = r[None, None, :]
                theta = theta[None, :, None]
            else:
                raise ValueError("Dimension not recognized.")
            # get the cylindrical radius
            R = r * np.sin(theta)
            domgdr /= np.sin(theta)
            domgdtheta /= r * np.cos(theta)
            kappa = (
                (2 * omega)
                / R
                * (R**2 * (domgdr + domgdtheta) + 2 * R * omega)
            )
        else:
            r = self.grid.radius
            omg = self.omega(file_name, axis=axis)
            domega_dr = IDL_derivative(r, omg)
            kappa = 2.0 * omg * (2.0 * omg + r[None, None, :] * domega_dr)
        kappa.set(
            name="kappa",
            label=r"$\kappa^2$",
            cmap="viridis",
            log=True,
            limits=[-10, 3e3],
        )
        return kappa

    @get_grid
    @smooth
    @finite_differences
    def Solberg_Hoiland(self, file_name, axis=None, **kwargs):
        so = self.BV_frequency(file_name) + self.epicyclic_frequency(
            file_name, axis
        )
        so.set(
            name="soldberg hoiland criterion",
            label=r"$\omega^2_{\rm SH}$",
            limits=[-1e5, 1e5],
            cmap="seismic",
            log=True,
        )
        return so

    @get_grid
    @smooth
    @finite_differences
    def vorticity(
        self,
        file_name,
        comp: Literal["x", "y", "z", "magnitude"] = "magnitude",
        **kwargs,
    ):
        vr = self.radial_velocity(file_name)
        vt = self.theta_velocity(file_name)
        vp = self.phi_velocity(file_name)
        curl_v = self.grid.curl([vr, vt, vp])
        if comp == "magnitude":
            vort = np.sqrt(curl_v[0] ** 2 + curl_v[1] ** 2 + curl_v[2] ** 2)
            vort.set(
                name="vorticity_magnitude",
                label=r"$|\omega|$",
                cmap="magma",
                limits=[1e0, 1e4],
                log=True,
            )
            return vort
        elif comp in ["x", "y", "z"]:
            vort = self.grid.project(curl_v, comp)
            vort.set(
                name=f"vorticity_{comp}",
                label=merge_strings(r"$\omega_$", f"${comp}$"),
                cmap="bwr",
                limits=[-1e3, 1e3],
                log=True,
            )
            return vort
        raise ValueError(f"{comp} not available.")

    @get_grid
    @smooth
    @finite_differences
    def vortensity(
        self,
        file_name,
        comp: Literal["x", "y", "z", "magnitude"] = "magnitude",
        **kwargs,
    ):
        rho = self.density(file_name)
        vort = self.vorticity(file_name, comp=comp)
        nm, lb = (
            vort.name.replace("vorticity", "vortensity"),
            vort.label.replace(r"\omega", r"\xi"),
        )
        cm = "gray" if comp == "magnitude" else "seismic"
        lm = [1e5, 1e13] if comp == "magnitude" else [-1e14, 1e14]
        lg = True
        vt = vort / rho
        vt.set(
            name=nm,
            label=lb,
            cmap=cm,
            limits=lm,
            log=lg,
        )
        return vt

    @get_grid
    @smooth
    @finite_differences
    def enstropy(
        self,
        file_name,
        **kwargs,
    ):
        vr = self.radial_velocity(file_name)
        vt = self.theta_velocity(file_name)
        vp = self.phi_velocity(file_name)
        curl_v = self.grid.curl([vr, vt, vp])
        enstrophy = 0.5 * (curl_v[0] ** 2 + curl_v[1] ** 2 + curl_v[2] ** 2)
        enstrophy.set(
            name="enstrophy",
            label=r"$\varepsilon$",
            cmap="inferno",
            limits=[1e0, 1e8],
            log=True,
        )
        return enstrophy
