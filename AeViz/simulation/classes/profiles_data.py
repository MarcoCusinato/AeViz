import os
from typing import Literal

import numpy as np

from AeViz.units import u
from AeViz.units.constants import constants as c
from AeViz.utils.decorators.grid import create_profile_series, profile_grid
from AeViz.utils.decorators.simulation import derive, sum_tob
from AeViz.utils.files.file_utils import load_dataset


class ProfilesData:
    def __init__(self, path, tob, radius, dr3, dim):
        self.__fname = "profiles_postprocessing.h5"
        self.__full_path = None
        if isinstance(path, list):
            for pp in path:
                if os.path.exists(os.path.join(pp, self.__fname)):
                    self.__full_path = os.path.join(pp, self.__fname)
                    self.__path = pp
                    break
        else:
            if os.path.exists(os.path.join(path, self.__fname)):
                self.__full_path = os.path.join(path, self.__fname)
                self.__path = path
        if self.__full_path is None:
            raise ValueError(
                "Profiles not stored, please run the "
                "'Supernova postprocessing'."
            )
        self.tob = tob
        self.__dim = dim
        self.__dV = dr3 * 4 * np.pi
        self.r = radius
        self.time = load_dataset(self.__path, self.__fname, "/time", False)

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def density(self, tob_corrected=True, **kwargs):
        return load_dataset(self.__path, self.__fname, "/rho_profile", False)

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def rho(self, tob_corrected=True, **kwargs):
        return self.density()

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def mass(self, tob_corrected=True, **kwargs):
        m = self.density().data * self.__dV
        m.set(
            name="mass_profile",
            label=r"$M$",
            limits=[0, 1],
            cmap="PuBu",
            log=False,
        )
        return m

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def enclosed_mass(self, tob_corrected=True, **kwargs):
        m = np.cumsum(self.mass().data, axis=0)
        m.set(
            name="enclosed_mass_profile",
            label=r"$M_{\rm enc}$",
            limits=[0, 30],
            cmap="PuBu",
            log=False,
        )
        return m

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def BV_frequency(self, tob_corrected=True, **kwargs):
        return load_dataset(self.__path, self.__fname, "/BV_frequency", False)

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def Rossby_number(self, follow_axis=True, tob_corrected=True, **kwargs):
        if not follow_axis or self.__dim < 3:
            return load_dataset(
                self.__path, self.__fname, "/Rossby_number", False
            )
        else:
            return load_dataset(
                self.__path, self.__fname, "/Rossby_axis_profile", False
            )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def Solberg_Hoiland(self, follow_axis=True, tob_corrected=True, **kwargs):
        if not follow_axis or self.__dim < 3:
            return load_dataset(
                self.__path, self.__fname, "/Solberg_Hoiland_profile", False
            )
        else:
            return load_dataset(
                self.__path,
                self.__fname,
                "/Solberg_Hoiland_axis_profile",
                False,
            )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def Ye(self, tob_corrected=True, **kwargs):
        return load_dataset(self.__path, self.__fname, "/Ye_profile", False)

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def angular_momentum(
        self,
        comp: Literal["x", "y", "z", "tot"] = "x",
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(
            self.__path,
            self.__fname,
            f"/angular_momentum_{comp}_profile",
            False,
        )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def convective_flux(self, tob_corrected=True, **kwargs):
        return load_dataset(
            self.__path, self.__fname, "/convective_flux_profile", False
        )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def enstrophy(self, tob_corrected=True, **kwargs):
        return load_dataset(
            self.__path, self.__fname, "/enstrophy_profile", False
        )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def entropy(self, tob_corrected=True, **kwargs):
        return load_dataset(
            self.__path, self.__fname, "/entropy_profile", False
        )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def epicyclic_frequency(
        self, follow_axis=True, tob_corrected=True, **kwargs
    ):
        if not follow_axis or self.__dim < 3:
            return load_dataset(
                self.__path,
                self.__fname,
                "/epicyclic_frequency_profile",
                False,
            )
        else:
            return load_dataset(
                self.__path,
                self.__fname,
                "/epicyclic_frequency_axis_profile",
                False,
            )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def gas_pressure(self, tob_corrected=True, **kwargs):
        return load_dataset(
            self.__path, self.__fname, "/gas_pressure_profile", False
        )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def gravitational_potential(self, tob_corrected=True, **kwargs):
        return load_dataset(
            self.__path,
            self.__fname,
            "/gravitational_potential_profile",
            False,
        )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def inertia_moment(self, tob_corrected=True, **kwargs):
        return load_dataset(
            self.__path, self.__fname, "/inertia_profile", False
        )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def internal_energy(self, tob_corrected=True, **kwargs):
        return load_dataset(
            self.__path, self.__fname, "/internal_energy_profile", False
        )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def magnetic_field(
        self,
        comp: Literal[
            "r", "theta", "phi", "poloidal", "toroidal", "tot"
        ] = "tot",
        tob_corrected=True,
        **kwargs,
    ):
        if comp == "r":
            return load_dataset(
                self.__path,
                self.__fname,
                "/magnetic_field_radial_profile",
                False,
            )
        elif comp == "theta":
            return load_dataset(
                self.__path,
                self.__fname,
                "/magnetic_field_theta_profile",
                False,
            )
        elif comp == "phi":
            return load_dataset(
                self.__path, self.__fname, "/magnetic_field_phi_profile", False
            )
        elif comp == "tot":
            return load_dataset(
                self.__path,
                self.__fname,
                "/magnetic_field_radial_profile",
                False,
            )
        elif comp == "toroidal":
            if self.__dim == 2:
                b = load_dataset(
                    self.__path,
                    self.__fname,
                    "/magnetic_field_phi_profile",
                    False,
                )
                b.set(
                    name="B_tor",
                    label=r"$B_\mathrm{tor}$",
                    cmap="coolwarm",
                )
                return b
            else:
                return load_dataset(
                    self.__path,
                    self.__fname,
                    "/magnetic_field_toroidal_profile",
                    False,
                )
        elif comp == "poloidal":
            if self.__dim == 2:
                b = np.sqrt(
                    load_dataset(
                        self.__path,
                        self.__fname,
                        "/magnetic_field_radial_profile",
                        False,
                    )
                    ** 2
                    + load_dataset(
                        self.__path,
                        self.__fname,
                        "/magnetic_field_theta_profile",
                        False,
                    )
                    ** 2
                )
                b.set(
                    name="B_pol",
                    label=r"$B_\mathrm{pol}$",
                    limits=[1e10, 1e15],
                    cmap="inferno",
                    log=True,
                )
                return b
            else:
                return load_dataset(
                    self.__path,
                    self.__fname,
                    "/magnetic_field_poloidal_profile",
                    False,
                )
        raise ValueError("Component not available")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def magnetic_energy(
        self,
        comp: Literal[
            "r", "theta", "phi", "poloidal", "toroidal", "tot"
        ] = "tot",
        tob_corrected=True,
        **kwargs,
    ):
        b = self.magnetic_field(comp)
        lb, nm = b.label.replace("B", "E"), b.name.replace("B", "E")
        bene = 0.5 * b**2 * self.__dV / c.mu0
        bene.set(
            label=lb,
            name=nm,
            limits=[1e20, 1e28],
            log=True,
            cmap="magma",
        )
        return bene

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def alfven_velocity(
        self,
        tob_corrected=True,
        **kwargs,
    ):
        v = np.sqrt(self.magnetic_field() ** 2 / self.density() / c.mu0)
        v.set(
            label=r"$\langle v_\mathrm{A}\rangle_\Omega$",
            name="alfven_velocity_profile",
            limits=[1e4, 1e7],
            log=True,
            cmap="gnuplot",
        )
        return v

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def omega(self, follow_axis=True, tob_corrected=True, **kwargs):
        if not follow_axis or self.__dim < 3:
            return load_dataset(
                self.__path, self.__fname, "/omega_profile", False
            )
        else:
            return load_dataset(
                self.__path, self.__fname, "/omega_axis_profile", False
            )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def radial_velocity(self, tob_corrected=True, **kwargs):
        if not "rms" in kwargs:
            kwargs.setdefault("rms", False)
        if kwargs["rms"]:
            return load_dataset(
                self.__path,
                self.__fname,
                "/radial_velocity_rms_profile",
                False,
            )
        else:
            return load_dataset(
                self.__path, self.__fname, "/radial_velocity_profile", False
            )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def theta_velocity(self, tob_corrected=True, **kwargs):
        if not "rms" in kwargs:
            kwargs.setdefault("rms", False)
        if kwargs["rms"]:
            return load_dataset(
                self.__path, self.__fname, "/theta_velocity_rms_profile", False
            )
        else:
            return load_dataset(
                self.__path, self.__fname, "/theta_velocity_profile", False
            )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def phi_velocity(self, tob_corrected=True, **kwargs):
        if not "rms" in kwargs:
            kwargs.setdefault("rms", False)
        if kwargs["rms"]:
            return load_dataset(
                self.__path, self.__fname, "/phi_velocity_rms_profile", False
            )
        else:
            return load_dataset(
                self.__path, self.__fname, "/phi_velocity_profile", False
            )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def rotational_velocity(self, tob_corrected=True, **kwargs):
        return load_dataset(
            self.__path, self.__fname, "/rotational_velocity_profile", False
        )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def residual_velocity(self, tob_corrected=True, **kwargs):
        return load_dataset(
            self.__path, self.__fname, "/residual_velocity_profile", False
        )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def soundspeed(self, tob_corrected=True, **kwargs):
        return load_dataset(
            self.__path, self.__fname, "/soundspeed_profile", False
        )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def temperature(self, tob_corrected=True, **kwargs):
        return load_dataset(
            self.__path, self.__fname, "/temperature_profile", False
        )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def vortensity(
        self,
        comp: Literal["x", "y", "z", "magnitude"] = "magnitude",
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(
            self.__path, self.__fname, f"/vortensity_{comp}_profile", False
        )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def vorticity(
        self,
        comp: Literal["x", "y", "z", "magnitude"] = "magnitude",
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(
            self.__path, self.__fname, f"/vorticity_{comp}_profile", False
        )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def Gamma1(
        self,
        tob_corrected=True,
        **kwargs,
    ):
        gm = (
            self.soundspeed().data ** 2
            * self.density().data
            / self.gas_pressure().data
        ).to(u.dimensionless_unscaled)
        gm.set(
            name="Gamma1",
            label=r"$\Gamma^1$",
            cmap="cividis",
            limits=[0.1, 100],
            log=True,
        )
        return gm
