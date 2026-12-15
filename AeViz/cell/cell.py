import os

import numpy as np

from AeViz.units import aerray, u
from AeViz.units.constants import constants as c


class cell:
    """
    Class that allows to get the grid related quantities
    Initialization parameters:
        path_folder: (string) path to the simulation folder
        dim: (int, optional) dimension of the supernova simulation (1, 2, or 3)
    """

    def __init__(
        self,
        path_folder=None,
        dim=None,
        radius=None,
        theta=None,
        phi=None,
        neu=None,
        geom=None,
    ):
        assert dim in (1, 2, 3, None), (
            "Supernova simulation can either ' \
            'be 1D, 2D or 3D"
        )
        assert (path_folder is not None) or (
            radius is not None and theta is not None and phi is not None
        ), (
            "Please provide either path to the simulation folder ' \
                'or the grid coordinates"
        )
        assert geom is not None, (
            "Please provide the geometry of the simulation"
        )
        assert geom in [1, 2], "Geomtry must be either 1 or 2"
        if path_folder is not None:
            self.path_grid = os.path.join(path_folder, "grid")
            if neu is None:
                neu = 0
            if neu >= 1:
                self.__nu_grid_file = np.loadtxt(
                    os.path.join(self.path_grid, "grid.e.dat")
                )[:, 1:]
            self.__radius_file = np.loadtxt(
                os.path.join(self.path_grid, "grid.x.dat")
            )[:, 1:]
            try:
                self.__theta_file = np.loadtxt(
                    os.path.join(self.path_grid, "grid.y.dat")
                )[:, 1:]
            except:
                self.__theta_file = np.loadtxt(
                    os.path.join(self.path_grid, "grid.y.dat")
                )[1:]
            try:
                self.__phi_file = np.loadtxt(
                    os.path.join(self.path_grid, "grid.z.dat")
                )[:, 1:]
            except:
                self.__phi_file = np.loadtxt(
                    os.path.join(self.path_grid, "grid.z.dat")
                )[1:]
        else:
            assert radius.ndim == 2, "Radius must be a 3D array"
            assert theta.ndim == 2, "Theta must be a 3D array"
            assert phi.ndim == 2, "Phi must be a 3D array"
            self.__radius_file = radius
            self.__theta_file = theta
            self.__phi_file = phi

        if dim is None:
            dim = 1
            if (self.__theta_file).size > 4:
                dim += 1
            if (self.__phi_file).size > 4:
                dim += 1
        self.dim = dim
        if geom != 2:
            raise NotImplementedError

    def simulation_dimension(self):
        """
        Method that return the simulation dimension
        result
            simulation dimension (int)
        """
        return self.dim

    # radius methods
    def radius_left(self, ghost=None):
        """
        Method that returns an array with the 'left' coordinates of the
        radius, with the selected number of ghost cells
        Parameters:
            ghost: (object) ghost
        Results:
            left radius coordinates: (numpy array)
        """
        if ghost:
            radius = ghost.remove_ghost_cells(
                self._cell__radius_file[:, 0], self.dim, "radius"
            )
        else:
            radius = self._cell__radius_file[:, 0]
        return aerray(
            radius, u.cm, name="radius_left", label=r"$r_\mathrm{l}$", log=True
        )

    def radius_right(self, ghost=None):
        """
        Method that returns an array with the 'right' coordinates of the
        radius, with the selected number of ghost cells
        Parameters:
            ghost: (object) ghost
        Results:
            right radius coordinates: (numpy array)
        """
        if ghost:
            radius = ghost.remove_ghost_cells(
                self._cell__radius_file[:, 2], self.dim, "radius"
            )
        else:
            radius = self._cell__radius_file[:, 2]
        return aerray(
            radius,
            u.cm,
            name="radius_right",
            label=r"$r_\mathrm{r}$",
            log=True,
        )

    def radius(self, ghost=None):
        """
        Method that returns an array with the 'center' coordinates of the
        radius, with the selected number of ghost cells
        Parameters:
            ghost: (object) ghost
        Results:
            center radius coordinates: (numpy array)
        """
        if ghost:
            radius = ghost.remove_ghost_cells(
                self._cell__radius_file[:, 1], self.dim, "radius"
            )
        else:
            radius = self._cell__radius_file[:, 1]
        return aerray(
            radius,
            u.cm,
            name="radius",
            label=r"$r$",
            log=True,
            limits=[radius.min(), radius.max()],
        )

    def dr(self, ghost=None):
        """
        Method that returns an array with the lenght of each radial cell
        Parameters:
            ghost: (object) ghost
        Results:
            radial lenght of a cell: (numpy array)
        """
        dr = self.radius_right(ghost) - self.radius_left(ghost)
        dr.set(label=r"$\mathrm{d}r$", name="dr")
        return dr

    # theta angle methods
    def theta_left(self, ghost=None):
        """
        Method that returns an array with the 'left' coordinates of the
        theta angle, with the selected number of ghost cells
        Parameters:
            ghost: (object) ghost
        Results:
            left theta coordinates: (numpy array)
        """
        try:
            if ghost:
                theta = ghost.remove_ghost_cells(
                    self._cell__theta_file[:, 0], self.dim, "theta"
                )
            else:
                theta = self._cell__theta_file[:, 0]
        except:
            theta = self._cell__theta_file[0]
        return aerray(
            theta, u.radian, name="theta_l", label=r"$\theta_\mathrm{l}$"
        )

    def theta_right(self, ghost=None):
        """
        Method that returns an array with the 'right' coordinates of the
        theta angle, with the selected number of ghost cells
        Parameters:
            ghost: (object) ghost
        Results:
            right theta coordinates: (numpy array)
        """
        try:
            if ghost:
                theta = ghost.remove_ghost_cells(
                    self._cell__theta_file[:, 2], self.dim, "theta"
                )
            else:
                theta = self._cell__theta_file[:, 2]
        except:
            theta = self._cell__theta_file[2]
        return aerray(
            theta, u.radian, name="theta_r", label=r"$\theta_\mathrm{r}$"
        )

    def theta(self, ghost=None):
        """
        Method that returns an array with the 'central' coordinates of the
        theta angle, with the selected number of ghost cells
        Parameters:
            ghost: (object) ghost
        Results:
            central theta coordinates: (numpy array)
        """
        try:
            if ghost:
                theta = ghost.remove_ghost_cells(
                    self._cell__theta_file[:, 1], self.dim, "theta"
                )
            else:
                theta = self._cell__theta_file[:, 1]
        except:
            theta = self._cell__theta_file[1]

        return aerray(
            theta, u.radian, name="theta", label=r"$\theta$", limits=[0, 3.14]
        )

    def dtheta(self, ghost=None):
        """
        Method that returns an array with the angular (theta) lenght of each
        cell
        Parameters:
            ghost: (object) ghost
        Results:
            angular (theta) lenght of a cell: (numpy array)
        """
        theta = self.theta_right(ghost) - self.theta_left(ghost)
        theta.set(label=r"$\mathrm{d}\theta$", name="dtheta")
        return theta

        # phi angle methods

    def phi_left(self, ghost=None):
        """
        Method that returns an array with the 'left' coordinates of the phi
        angle, with the selected number of ghost cells
        Parameters:
            ghost: (object) ghost
        Results:
            left phi coordinates: (numpy array)
        """
        try:
            if ghost:
                phi = ghost.remove_ghost_cells(
                    self._cell__phi_file[:, 0], self.dim, "phi"
                )
            else:
                phi = self._cell__phi_file[:, 0]
        except:
            phi = self._cell__phi_file[0]
        return aerray(phi, u.radian, name="phi_l", label=r"$\phi_\mathrm{l}$")

    def phi_right(self, ghost=None):
        """
        Method that returns an array with the 'left' coordinates of the phi
        angle, with the selected number of ghost cells
        Parameters:
            ghost: (object) ghost
        Results:
            right phi coordinates: (numpy array)
        """
        try:
            if ghost:
                phi = ghost.remove_ghost_cells(
                    self._cell__phi_file[:, 2], self.dim, "phi"
                )
            else:
                phi = self._cell__phi_file[:, 2]
        except:
            phi = self._cell__phi_file[2]
        return aerray(phi, u.radian, name="phi_r", label=r"$\phi_\mathrm{r}$")

    def phi(self, ghost=None):
        """
        Method that returns an array with the 'left' coordinates of the phi
        angle, with the selected number of ghost cells
        Parameters:
            ghost: (object) ghost
        Results:
            central phi coordinates: (numpy array)
        """
        try:
            if ghost:
                phi = ghost.remove_ghost_cells(
                    self._cell__phi_file[:, 1], self.dim, "phi"
                )
            else:
                phi = self._cell__phi_file[:, 1]
        except:
            phi = self._cell__phi_file[1]
        return aerray(phi, u.radian, name="phi", label=r"$\phi$")

    def dphi(self, ghost=None):
        """
        Method that returns an array with the integration angular (phi) element in
        every dimension.
        Parameters:
            ghost: (object) ghost
        Results:
            dtheta for integration: (numpy array)
        """
        if self.dim != 3:
            return aerray(
                2 * np.pi, u.radian, name="dphi", label=r"$\mathrm{d}\phi$"
            )
        dp = self.phi_right(ghost) - self.phi_left(ghost)
        dp.set(name="dphi", label=r"$\mathrm{d}\phi$")
        return dp

    # lenght methods
    def lx(self, ghost=None):
        """
        Method that gives an array of cell's radial lengths.
        Parameters:
            ghost: (object) ghost
        Results:
            radial cell's lengths: (numpy array)
        """
        dr = self.dr(ghost)
        if self.dim == 1:
            return dr
        theta = np.ones(self.theta(ghost).shape[0])
        if self.dim == 2:
            return theta[:, None] * dr[None, :]
        else:
            phi = np.ones(self.phi(ghost).shape[0])
            return (
                phi[:, None, None] * theta[None, :, None] * dr[None, None, :]
            )

    def ly(self, ghost=None):
        """
        Method that gives an array of cell's theta angle lengths.
        Parameters:
            ghost: (object) ghost
        Results:
            radial cell's angle lengths: (numpy array)
        """
        if self.dim < 2:
            return None
        dtheta = self.dtheta(ghost)
        r = self.radius_left(ghost)
        if self.dim == 2:
            return dtheta[:, None] * r[None, :]
        else:
            phi = np.ones(self.phi(ghost).shape[0])
            return (
                phi[:, None, None] * dtheta[None, :, None] * r[None, None, :]
            )

    def lz(self, ghost=None):
        """
        Method that gives an array of cell's phi angle lengths.
        Parameters:
            ghost: (object) ghost
        Results:
            radial cell's angle lengths: (numpy array)
        """
        if self.dim < 2:
            return None
        r = self.radius_left(ghost)
        theta = np.sin(self.theta_left(ghost))
        dphi = self.dphi(ghost)
        if self.dim == 2:
            return dphi * theta[:, None] * r[None, :]
        else:
            return (
                dphi[:, None, None] * theta[None, :, None] * r[None, None, :]
            )

    # surface methods
    def ax(self, ghost=None):
        """
        Method that gives an array of cell's surface normal to the radius.
        Parameters:
            ghost: (object) ghost
        Results:
            surfaces normal to the radius: (numpy array)
        """
        if self.dim < 2:
            return None
        r = self.radius_left(ghost) ** 2
        theta = np.sin(self.theta_left(ghost))
        dphi = self.dphi(ghost)
        if self.dim == 2:
            return dphi * theta[:, None] * r[None, :]
        else:
            return (
                dphi[:, None, None] * theta[None, :, None] * r[None, None, :]
            )

    def ay(self, ghost=None):
        """
        Method that gives an array of cell's surface normal to the theta angle.
        Parameters:
            ghost: (object) ghost
        Results:
            surfaces normal to the theta angle: (numpy array)
        """
        if self.dim < 2:
            return None
        r = self.radius_left(ghost) * self.dr(ghost)
        theta = np.sin(self.theta_left(ghost))
        dphi = self.dphi(ghost)
        if self.dim == 2:
            return dphi * theta[:, None] * r[None, :]
        else:
            return (
                dphi[:, None, None] * theta[None, :, None] * r[None, None, :]
            )

    def az(self, ghost=None):
        """
        Method that gives an array of cell's surface normal to the phi angle.
        Parameters:
            ghost: (object) ghost
        Results:
            surfaces normal to the phi angle: (numpy array)
        """
        if self.dim < 2:
            return None
        r = self.radius_left(ghost) * self.dr(ghost)
        dtheta = self.dtheta(ghost)
        if self.dim == 2:
            return dtheta[:, None] * r[None, :]
        else:
            phi = np.ones(self.phi(ghost).shape[0])
            return (
                phi[:, None, None] * dtheta[None, :, None] * r[None, None, :]
            )

    # integration methods
    def dVolume_integration(self, ghost=None):
        dr = self.dr_integration(ghost)
        dtheta = self.dtheta_integration(ghost)
        dphi = self.dphi(ghost)
        if self.dim == 1:
            dV = dr * dtheta * dphi
        elif self.dim == 2:
            dV = dphi * dtheta[:, None] * dr[None, :]
        else:
            dV = (
                dphi[:, None, None] * dtheta[None, :, None] * dr[None, None, :]
            )
        dV.set(label=r"$\mathrm{d}V$", name="dV")
        return dV

    def dr_integration(self, ghost=None):
        """
        Method that returns an array with the integration radial element
        Parameters:
            ghost: (object) ghost
        Results:
            dr for integration: (numpy array)
        """
        dr_ = (
            self.radius_right(ghost) ** 3 - self.radius_left(ghost) ** 3
        ) / 3
        dr_.set(name="dr_int", label=r"$r^2\mathrm{d}r$")
        return dr_

    def dtheta_integration(self, ghost=None):
        """
        Method that returns an array with the integration angular (theta)
        element in every dimension.
        Parameters:
            ghost: (object) ghost
        Results:
            dtheta for integration: (numpy array)
        """
        if self.dim < 2:
            return aerray(
                2,
                u.dimensionless_unscaled,
                name="dcostheta",
                label=r"$\mathrm{d}\cos\theta$",
            )
        dc = np.cos(self.theta_left(ghost)) - np.cos(self.theta_right(ghost))
        dc.set(name="dcostheta", label=r"$\mathrm{d}\cos\theta$")
        return dc

    def dOmega(self, ghost=None):
        """
        Method that returns an array with the solid angle integration element.
        Parameters:
            ghost: (object) ghost
        Results:
            dOmega: (numpy array)
        """
        if self.dim == 1:
            dO = aerray(4 * np.pi, unit=u.dimensionless_unscaled)
        elif self.dim == 2:
            dO = self.dtheta_integration(ghost) * self.dphi(ghost)
        else:
            dO = (
                self.dtheta_integration(ghost)[None, :]
                * self.dphi(ghost)[:, None]
            )
        dO.set(name="dOmega", label=r"$\mathrm{d}\Omega$")
        return dO

    def E_nu_left(self):
        """
        Method that returns an array with the left neutrino energy grid.
        Results:
            E_nu_left: (numpy array)
        """
        if self.path_grid is None:
            raise TypeError("You shouldn't be here.")
        return aerray(
            self._cell__nu_grid_file[:, 0],
            u.MeV,
            name="E_left",
            label=r"$E_\mathrm{l}$",
        )

    def E_nu_right(self):
        """
        Method that returns an array with the right neutrino energy grid.
        Results:
            E_nu_right: (numpy array)
        """
        if self.path_grid is None:
            raise TypeError("You shouldn't be here.")
        return aerray(
            self._cell__nu_grid_file[:, 2],
            u.MeV,
            name="E_right",
            label=r"$E_\mathrm{r}$",
        )

    def E_nu(self):
        """
        Method that returns an array with the neutrino energy grid.
        Results:
            E_nu: (numpy array)
        """
        if self.path_grid is None:
            raise TypeError("You shouldn't be here.")
        return aerray(
            self._cell__nu_grid_file[:, 1], u.MeV, name="E", label=r"$E$"
        )

    def dE_nu(self):
        """
        Method that returns an array with the neutrino energy integration
        element.
        Results:
            dE_nu: (numpy array)
        """
        dE = self.E_nu_right() - self.E_nu_left()
        dE.set(name="dE", label=r"$\mathrm{d}E$")
        return dE

    def e(self):
        """
        Computes the small e for the neutrino fluxes
        """
        return (c.h * c.c / self.E_nu()) ** 3 / (4 * np.pi)
