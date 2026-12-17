import os
from functools import cached_property

from AeViz.simulation.classes.spherical_harmonics import SphericalHarmonicsData
from AeViz.utils.files.path_utils import check_existence


class SphericalHarmonicsMethods:
    def __init__(self, tob, path, grid, dr3, dim, sim):
        self.__tob = (tob,)
        self.__path = path
        self.__grid = grid
        self.__dV = dr3
        self.__dim = dim
        self.__sim = sim
        good_p = None
        if isinstance(self.__path, list):
            for pp in self.__path:
                dirs = os.listdir(pp)
                if any(
                    "spherical_harmonics_decomposition.h5" in dd for dd in dirs
                ):
                    good_p = pp
                    break
        else:
            good_p = self.__path
        if good_p is not None:
            files = [
                dd
                for dd in os.listdir(good_p)
                if dd.endswith("spherical_harmonics_decomposition.h5")
                and dd
                not in [
                    "density_spherical_harmonics_decomposition.h5",
                    "rho_spherical_harmonics_decomposition.h5",
                ]
            ]
            for ff in files:
                method_name = ff.replace(
                    "spherical_harmonics_decomposition.h5", ""
                ).replace(".", "_")
                splits = method_name.split("_")
                for i in range(len(splits)):
                    spl = splits[i]
                    if "=" in spl:
                        splits[i] = spl.split("=")[1]
                method_name = "_".join([ss for ss in splits if ss != ""])
                setattr(
                    self,
                    method_name,
                    SphericalHarmonicsData(
                        self.__tob,
                        self.__path,
                        ff,
                        self.__grid,
                        self.__dim,
                        self.__sim,
                        self.__dV,
                    ),
                )

    @cached_property
    def density(self) -> SphericalHarmonicsData:
        if not check_existence(
            self.__sim, "density_spherical_harmonics_decomposition.h5"
        ) and not check_existence(
            self.__sim, "rho_spherical_harmonics_decomposition.h5"
        ):
            return None
        fname = (
            "density_spherical_harmonics_decomposition.h5"
            if check_existence(
                self.__sim, "density_spherical_harmonics_decomposition.h5"
            )
            else "rho_spherical_harmonics_decomposition.h5"
        )
        return SphericalHarmonicsData(
            self.__tob,
            self.__path,
            fname,
            self.__grid,
            self.__dim,
            self.__sim,
            self.__dV,
        )
