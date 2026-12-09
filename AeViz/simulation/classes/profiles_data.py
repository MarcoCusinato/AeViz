import os
from typing import Literal

import numpy as np

from AeViz.utils.decorators.grid import create_profile_series, profile_grid
from AeViz.utils.decorators.simulation import derive, sum_tob
from AeViz.utils.files.file_utils import load_dataset


class ProfilesData:
    def __init__(self, path, tob, radius, dr3, dim):
        self.__fname = "profiles_postprocessing.h5"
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
        if not hasattr(self, "__full_path"):
            raise ValueError(
                "Profiles not stored, please run the 'Supernova postprocessing'."
            )
        self.tob = tob
        self.__dim = dim
        self.__dV = dr3 * 4 * np.pi
        self.__r = radius
        self.__time = load_dataset(self.__path, self.__fname, "/time")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def density(self, **kwargs):
        return load_dataset(self.__path, self.__fname, "/rho_profile")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def rho(self, **kwargs):
        return self.density()

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def mass(self, **kwargs):
        m = self.density().data * self.__dV
        m.set(name="mass_profile", label=r"$M$", limits=[0, 1], cmap="PuBu", log=False)
        return m

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def enclosed_mass(self, **kwargs):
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
    def BV_frequency(self, **kwargs):
        return load_dataset(self.__path, self.__fname, "/BV_frequency")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def Rossby_number(self, follow_axis=True, **kwargs):
        if not follow_axis or self.__dim < 3:
            return load_dataset(self.__path, self.__fname, "/Rossby_number")
        else:
            return load_dataset(self.__path, self.__fname, "/Rossby_axis_profile")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def Solberg_Hoiland(self, follow_axis=True, **kwargs):
        if not follow_axis or self.__dim < 3:
            return load_dataset(self.__path, self.__fname, "/Solberg_Hoiland_profile")
        else:
            return load_dataset(
                self.__path, self.__fname, "/Solberg_Hoiland_axis_profile"
            )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def Ye(self, **kwargs):
        return load_dataset(self.__path, self.__fname, "/Ye_profile")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def angular_momentum(self, comp: Literal["x", "y", "z", "tot"] = "x", **kwargs):
        return load_dataset(
            self.__path, self.__fname, f"/angular_momentum_{comp}_profile"
        )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def convective_flux(self, **kwargs):
        return load_dataset(self.__path, self.__fname, "/convective_flux_profile")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def enstrophy(self, **kwargs):
        return load_dataset(self.__path, self.__fname, "/enstrophy_profile")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def entropy(self, **kwargs):
        return load_dataset(self.__path, self.__fname, "/entropy_profile")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def epicyclic_frequency(self, follow_axis=True, **kwargs):
        if not follow_axis or self.__dim < 3:
            return load_dataset(
                self.__path, self.__fname, "/epicyclic_frequency_profile"
            )
        else:
            return load_dataset(
                self.__path, self.__fname, "/epicyclic_frequency_axis_profile"
            )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def gas_pressure(self, **kwargs):
        return load_dataset(self.__path, self.__fname, "/gas_pressure_profile")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def gravitational_potential(self, **kwargs):
        return load_dataset(
            self.__path, self.__fname, "/gravitational_potential_profile"
        )

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def inertia_moment(self, **kwargs):
        return load_dataset(self.__path, self.__fname, "/inertia_profile")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def internal_energy(self, **kwargs):
        return load_dataset(self.__path, self.__fname, "/internal_energy_profile")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def magnetic_field(
        self, comp: Literal["r", "theta", "phi", "tot"] = "tot", **kwargs
    ):
        if comp == "r":
            return load_dataset(
                self.__path, self.__fname, "/magnetic_field_radial_profile"
            )
        elif comp == "theta":
            return load_dataset(
                self.__path, self.__fname, "/magnetic_field_theta_profile"
            )
        elif comp == "phi":
            return load_dataset(
                self.__path, self.__fname, "/magnetic_field_phi_profile"
            )
        elif comp == "tot":
            return load_dataset(
                self.__path, self.__fname, "/magnetic_field_radial_profile"
            )
        raise ValueError("Component not available")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def omega(self, follow_axis=True, **kwargs):
        if not follow_axis or self.__dim < 3:
            return load_dataset(self.__path, self.__fname, "/omega_profile")
        else:
            return load_dataset(self.__path, self.__fname, "/omega_axis_profile")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def radial_velocity(self, **kwargs):
        if not "rms" in kwargs:
            kwargs.setdefault("rms", False)
        if kwargs["rms"]:
            return load_dataset(
                self.__path, self.__fname, "/radial_velocity_rms_profile"
            )
        else:
            return load_dataset(self.__path, self.__fname, "/radial_velocity_profile")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def theta_velocity(self, **kwargs):
        if not "rms" in kwargs:
            kwargs.setdefault("rms", False)
        if kwargs["rms"]:
            return load_dataset(
                self.__path, self.__fname, "/theta_velocity_rms_profile"
            )
        else:
            return load_dataset(self.__path, self.__fname, "/theta_velocity_profile")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def phi_velocity(self, **kwargs):
        if not "rms" in kwargs:
            kwargs.setdefault("rms", False)
        if kwargs["rms"]:
            return load_dataset(self.__path, self.__fname, "/phi_velocity_rms_profile")
        else:
            return load_dataset(self.__path, self.__fname, "/phi_velocity_profile")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def rotational_velocity(self, **kwargs):
        return load_dataset(self.__path, self.__fname, "/rotational_velocity_profile")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def residual_velocity(self, **kwargs):
        return load_dataset(self.__path, self.__fname, "/residual_velocity_profile")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def soundspeed(self, **kwargs):
        return load_dataset(self.__path, self.__fname, "/soundspeed_profile")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def temperature(self, **kwargs):
        return load_dataset(self.__path, self.__fname, "/temperature_profile")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def vortensity(
        self, comp: Literal["x", "y", "z", "magnitude"] = "magnitude", **kwargs
    ):
        return load_dataset(self.__path, self.__fname, f"/vortensity_{comp}_profile")

    @profile_grid
    @derive
    @sum_tob
    @create_profile_series
    def vorticity(
        self, comp: Literal["x", "y", "z", "magnitude"] = "magnitude", **kwargs
    ):
        return load_dataset(self.__path, self.__fname, f"/vorticity_{comp}_profile")
