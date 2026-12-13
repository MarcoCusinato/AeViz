from typing import Literal

import numpy as np

from AeViz.simulation.mixins.SimulationBase import SimulationCore
from AeViz.units import aerray, u
from AeViz.units.constants import constants as c
from AeViz.utils.decorators.grid import get_grid
from AeViz.utils.decorators.simulation import (
    derive,
    finite_differences,
    hdf_isopen,
    mask_points,
    smooth,
)
from AeViz.utils.files.string_utils import merge_strings
from AeViz.utils.math_utils import strfct2D


class MagneticFieldsMethods(SimulationCore):
    """
    Functions to handle magnetic fields data from a simulation.
    These functions are not meant to be used standalone, but rather to be
    imported into the Simulation class.
    """

    ## -----------------------------------------------------------------
    ## MAGNETIC FIELDS DATA
    ## -----------------------------------------------------------------
    @hdf_isopen
    def cell_faces_magnetic_fields(self, file_name, **kwargs):
        """
        Magnetic field at the cells border, use this ONLY to calculate
        streamlines. If you want to plot the actual magnetic fields use
        the 'magnetic_field' method.
        """
        data = self.ghost.remove_ghost_cells(
            np.squeeze(self.data_h5["mag_CT/data"][...]), self.dim
        )
        return aerray(data, u.G, "cell_magnetic_fields")

    @get_grid
    @smooth
    @finite_differences
    @hdf_isopen
    def magnetic_fields(
        self,
        file_name,
        comp: Literal[
            "all", "r", "theta", "phi", "poloidal", "toroidal", "tot"
        ] = "all",
        **kwargs,
    ):
        """
        Magnetic field at the cells center.
        """
        data = self.ghost.remove_ghost_cells(
            np.squeeze(self.data_h5["mag_vol/data"][...]),
            self.dim,
        )
        if comp == "all":
            return (
                aerray(
                    data[..., 0],
                    u.G,
                    "B_r",
                    r"$B_r$",
                    "coolwarm",
                    [-1e15, 1e15],
                    True,
                ),
                aerray(
                    data[..., 1],
                    u.G,
                    "B_theta",
                    r"$B_\theta$",
                    "coolwarm",
                    [-1e15, 1e15],
                    True,
                ),
                aerray(
                    data[..., 2],
                    u.G,
                    "B_phi",
                    r"$B_\phi$",
                    "coolwarm",
                    [-1e15, 1e15],
                    True,
                ),
            )
        elif comp == "r":
            return aerray(
                data[..., 0],
                u.G,
                "B_r",
                r"$B_r$",
                "coolwarm",
                [-1e15, 1e15],
                True,
            )
        elif comp == "theta":
            return aerray(
                data[..., 1],
                u.G,
                "B_theta",
                r"$B_\theta$",
                "coolwarm",
                [-1e15, 1e15],
                True,
            )
        elif comp == "phi":
            return aerray(
                data[..., 2],
                u.G,
                "B_phi",
                r"$B_\phi$",
                "coolwarm",
                [-1e15, 1e15],
                True,
            )
        elif comp == "poloidal":
            b = np.sqrt(data[..., 0] ** 2 + data[..., 1] ** 2)
            b.set(
                label=r"$B_\mathrm{pol}$",
                name="B_pol",
                limits=[1e10, 1e15],
                log=True,
                cmap="inferno",
            )
            return b
        elif comp == "toroidal":
            return aerray(
                data[..., 2],
                u.G,
                "B_tor",
                r"$B_{\rm tor}$",
                "coolwarm",
                [-1e15, 1e15],
                True,
            )
        elif comp == "tot":
            b = np.sqrt(
                data[..., 0] ** 2 + data[..., 1] ** 2 + data[..., 2] ** 2
            )
            return aerray(
                b,
                u.G,
                label=r"$|\mathbf{B}|$",
                name="B_tot",
                limits=[1e0, 1e15],
                log=True,
                cmap="inferno",
            )
        raise ValueError(f"{comp} is not available.")

    @get_grid
    @mask_points
    @smooth
    @finite_differences
    def magnetic_energy(
        self,
        file_name,
        comp: Literal[
            "tot", "poloidal", "toroidal", "r", "theta", "phi"
        ] = "tot",
        **kwargs,
    ):
        """
        Magnetic energy density.
        """
        b = self.magnetic_fields(file_name, comp=comp)
        nm, lb = b.name.replace("B", "E"), b.label.replace("B", "E")
        if comp == "tot":
            lb = r"$E_{\rm mag,tot}$"
        elif comp == "r":
            lb = r"$E_{\mathrm{mag},r}$"
        elif comp in ["toroidal", "poloidal"]:
            lb = merge_strings(r"$E_{\rm $", f"$mag,{comp[:3]}$", "$}$")
        else:
            lb = merge_strings(r"$E_{\mathrm{mag,}\ ", f"{comp}", "$}$")
        bene = 0.5 * b**2 / c.mu0
        bene.set(
            label=lb,
            name=nm,
            limits=[1e20, 1e28],
            log=True,
            cmap="magma",
        )
        return bene

    @get_grid
    @smooth
    def stream_function(self, file_name, plane):
        return strfct2D(
            self.cell_faces_magnetic_fields(file_name),
            self.cell,
            self.ghost,
            plane,
        )

    @get_grid
    @mask_points
    @smooth
    @finite_differences
    @derive
    def alfven_velocity(self, file_name, **kwargs):
        """
        Alfven velocity
        """
        if self.dim == 1:
            return None
        data = np.sqrt(
            2
            * self.magnetic_energy(file_name, comp="tot")
            / self.density(file_name)
        )

        data.set(
            label=r"$v_\mathrm{A}$",
            name="alfven_velocity",
            limits=[1e4, 1e7],
            log=True,
            cmap="gnuplot",
        )
        return data
