from typing import Literal

import numpy as np

from AeViz.simulation.mixins.SimulationBase import SimulationCore
from AeViz.units import aerray, u
from AeViz.utils.decorators.grid import get_grid
from AeViz.utils.decorators.simulation import (
    derive,
    finite_differences,
    hdf_isopen,
    mask_points,
    smooth,
)
from AeViz.utils.math_utils import dot, return_axis


class HydroMethods(SimulationCore):
    """
    This module contains all the local hydro quantities.
    These functions are not supposed to be used standalone, but as methods
    of the Simulation class
    """

    ## -----------------------------------------------------------------
    ## HYDRODYNAMICAL DATA
    ## -----------------------------------------------------------------

    @get_grid
    @mask_points
    @smooth
    @derive
    @finite_differences
    @hdf_isopen
    def rho(self, file_name, **kwargs):
        data = self.ghost.remove_ghost_cells(
            np.squeeze(
                self.data_h5["hydro/data"][
                    ..., self.hydroTHD_index["hydro"]["I_RH"]
                ]
            ),
            self.dim,
        )
        return aerray(
            data,
            u.g / u.cm**3,
            "density",
            r"$\rho$",
            "viridis",
            [1e4, 1e15],
            log=True,
        )

    @get_grid
    @mask_points
    @smooth
    @derive
    @finite_differences
    def density(self, file_name, **kwargs):
        ## New, more explicit name for the mass density
        return self.rho(file_name)

    @get_grid
    @mask_points
    @smooth
    @derive
    def mass(self, file_name, **kwargs):
        data = self.rho(file_name) * self.cell.dVolume_integration(self.ghost)
        data = data.to(u.Msun)
        data.set(
            name="mass",
            label=r"$M$",
            cmap="cividis",
            limits=[1e-10, 1e-1],
            log=True,
        )
        return data

    def mass_grid(self, file_name, **kwargs):
        """
        Calculates the grid in mass at a specific timestep
        """
        dm = np.sum(self.mass(file_name), axis=tuple(range(self.dim - 1)))
        mgrid = np.cumsum(dm.to(u.M_sun))
        mgrid.set(
            label=r"$M$",
            name="mass_grid",
            log=False,
            cmap=None,
            limits=[0, mgrid.max().value],
        )
        return mgrid

    ## ENERGY
    @get_grid
    @smooth
    @finite_differences
    @hdf_isopen
    def MHD_energy(self, file_name, **kwargs):
        data = self.ghost.remove_ghost_cells(
            np.squeeze(
                self.data_h5["hydro/data"][
                    ..., self.hydroTHD_index["hydro"]["I_EN"]
                ]
            ),
            self.dim,
        )
        return aerray(
            data,
            u.erg / u.cm**3,
            "MHD_energy",
            r"$E$",
            "nipy_spectral",
            [1e24, 1e35],
            log=True,
        )

    @get_grid
    @smooth
    @finite_differences
    @hdf_isopen
    def rotational_energy(self, file_name, **kwargs):
        data = self.rho(file_name) * self.phi_velocity(file_name) ** 2 * 0.5
        data.to(u.erg / u.cm**3)
        data.set(
            name="rot_ene",
            label=r"$E_\mathrm{rot}$",
            cmap="viridis",
            log=True,
            limits=[1e24, 1e35],
        )
        return data

    @get_grid
    @smooth
    @finite_differences
    @hdf_isopen
    def kinetic_energy(
        self,
        file_name,
        comp: Literal["tot", "r", "theta", "phI"] = "tot",
        **kwargs,
    ):
        if comp == "tot":
            v = self.total_velocity(file_name) ** 2
            label = r"$E_\mathrm{kin,tot}$"
        elif comp == "r":
            v = self.radial_velocity(file_name) ** 2
            label = r"$E_{\mathrm{kin},r}$"
        elif comp == "theta":
            v = self.theta_velocity(file_name) ** 2
            label = r"$E_{\mathrm{kin},\theta}$"
        elif comp == "phi":
            v = self.phi_velocity(file_name) ** 2
            label = r"$E_{\mathrm{kin},\phi}$"
        data = self.rho(file_name) * v**2 * 0.5
        data.to(u.erg / u.cm**3)
        data.set(
            name="kin_ene",
            label=label,
            cmap="turbo",
            log=True,
            limits=[1e24, 1e35],
        )
        return data

    ## VELOCITY
    @get_grid
    @mask_points
    @smooth
    @derive
    @finite_differences
    @hdf_isopen
    def radial_velocity(self, file_name, **kwargs):
        if self.relativistic:
            ivx = "I_VELX"
        else:
            ivx = "I_VX"
        data = self.ghost.remove_ghost_cells(
            np.squeeze(
                self.data_h5["thd/data"][..., self.hydroTHD_index["thd"][ivx]]
            ),
            self.dim,
        )
        return aerray(
            data,
            u.cm / u.s,
            "velocity_radial",
            r"$v_r$",
            "Spectral_r",
            [-3e10, 3e10],
            log=True,
        )

    @get_grid
    @mask_points
    @smooth
    @derive
    @finite_differences
    @hdf_isopen
    def theta_velocity(self, file_name, **kwargs):
        if self.relativistic:
            ivy = "I_VELY"
        else:
            ivy = "I_VY"
        data = self.ghost.remove_ghost_cells(
            np.squeeze(
                self.data_h5["thd/data"][..., self.hydroTHD_index["thd"][ivy]]
            ),
            self.dim,
        )
        return aerray(
            data,
            u.cm / u.s,
            "velocity_theta",
            r"$v_\theta$",
            "Spectral_r",
            [-3e10, 3e10],
            log=True,
        )

    @get_grid
    @mask_points
    @smooth
    @derive
    @finite_differences
    @hdf_isopen
    def phi_velocity(self, file_name, **kwargs):
        if self.relativistic:
            ivz = "I_VELZ"
        else:
            ivz = "I_VZ"
        data = self.ghost.remove_ghost_cells(
            np.squeeze(
                self.data_h5["thd/data"][..., self.hydroTHD_index["thd"][ivz]]
            ),
            self.dim,
        )
        return aerray(
            data,
            u.cm / u.s,
            "velocity_phi",
            r"$v_\phi$",
            "cividis",
            [1e7, 3e10],
            log=True,
        )

    @get_grid
    @mask_points
    @smooth
    @derive
    @finite_differences
    @hdf_isopen
    def total_velocity(self, file_name, **kwargs):
        vtot = self.radial_velocity(file_name) ** 2
        if self.dim > 1:
            vtot += (
                self.theta_velocity(file_name) ** 2
                + self.phi_velocity(file_name) ** 2
            )

        vtot = np.sqrt(vtot)
        vtot.set(
            name="total_velocity",
            label=r"$v_{\rm tot}$",
            limits=[1e6, 3e10],
            cmap="cividis",
            log=True,
        )
        return vtot

    @get_grid
    @mask_points
    @smooth
    @derive
    @finite_differences
    def rotational_velocity(self, file_name, axis=None):
        if axis is None or self.dim < 3:
            vrot = self.phi_velocity(file_name)
        else:
            axis = return_axis(self, axis)
            v = [
                self.radial_velocity(file_name),
                self.theta_velocity(file_name),
                self.phi_velocity(file_name),
            ]
            X = self.grid.cartesian_grid()
            X_perp = (
                X
                - np.tensordot(axis, X, axes=(0, 0))[None, ...]
                * axis[:, None, None, None]
            )
            R = np.linalg.norm(X_perp, axis=0) + 1e-12
            e_R = X_perp / (R)
            R = R * self.grid.radius.unit
            e_rot = np.cross(axis[:, None, None, None], e_R, axis=0)
            e_tor = np.array(
                self.grid.cartesian_to_spherical(e_rot[0], e_rot[1], e_rot[2])
            )
            vrot = dot(v, e_tor)
        vrot.set(
            label=r"$v_{\rm rot,PNS}$",
            name="rotational_velocity",
            limits=[1e7, 3e10],
            cmap="twilight_shifted",
            log=True,
        )
        return vrot

    @get_grid
    @mask_points
    @smooth
    @derive
    @finite_differences
    @hdf_isopen
    def soundspeed(self, file_name, **kwargs):
        data = self.ghost.remove_ghost_cells(
            np.squeeze(
                self.data_h5["thd/data"][
                    ..., self.hydroTHD_index["thd"]["I_CSND"]
                ]
            ),
            self.dim,
        )
        return aerray(
            data,
            u.cm / u.s,
            "soundspeed",
            r"$c_\mathrm{s}$",
            "nipy_spectral",
            [1e8, 1e10],
            log=True,
        )

    @get_grid
    @mask_points
    @smooth
    @finite_differences
    @derive
    def omega(self, file_name, axis=None, **kwargs):
        """
        Returns the rotational frequency wrt the axis

        Parameters
        ----------
        file_name : str
            name of the file to open
        axis : str | tuple, optional
            axis wrt compute the rotational velocity, by default None
            (z-axis)

        Returns
        -------
        aerray
        """
        assert self.dim in [2, 3], "No rotational velocity in 1D"
        if self.dim == 2:
            data = self.phi_velocity(file_name) / (
                np.sin(self.cell.theta(self.ghost))[:, None]
                * self.cell.radius(self.ghost)[None, :]
            )
        else:
            if axis is None:
                data = self.phi_velocity(file_name) / (
                    np.sin(self.cell.theta(self.ghost))[None, :, None]
                    * self.cell.radius(self.ghost)[None, None, :]
                )
            else:
                axis = return_axis(self, axis, file_name)
                X = self.grid.cartesian_grid()
                X_perp = (
                    X
                    - np.tensordot(axis, X, axes=(0, 0))[None, ...]
                    * axis[:, None, None, None]
                )
                R = (
                    np.linalg.norm(X_perp, axis=0) + 1e-12
                ) * self.grid.radius.unit
                data = self.rotational_velocity(file_name, axis=axis) / R

        return aerray(
            data.value,
            u.rad / u.s,
            "omega",
            r"$\Omega$",
            "magma",
            [1e0, 1e4],
            log=True,
        )
