import os
from typing import Literal

import numpy as np

from AeViz.units import u
from AeViz.utils.decorators.simulation import derive, smooth, sum_tob
from AeViz.utils.files.file_utils import create_series, load_dataset


class GainData:
    def __init__(self, path, tob, grid, dim):
        self.__fname = "gain_postprocessing.h5"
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
                "Gain region postprocessing does not exist, please run "
                "the 'Supernova postprocessing'."
            )
        self.tob = tob
        self.__dim = dim
        self.grid = grid

    @smooth
    @derive
    @sum_tob
    def magnetic_energy(
        self,
        comp: Literal["r", "theta", "phi"] = "r",
        matter: Literal["all", "unbound"] = "unbound",
        tob_corrected=True,
        **kwargs,
    ):
        if comp == "r":
            return load_dataset(
                self.__path,
                self.__fname,
                f"/global/ebr{('_' + matter)[:-4][:4]}",
                True,
            )
        elif comp == "theta":
            return load_dataset(
                self.__path,
                self.__fname,
                f"/global/ebt{('_' + matter)[:-4][:4]}",
                True,
            )
        elif comp == "phi":
            return load_dataset(
                self.__path,
                self.__fname,
                f"/global/ebp{('_' + matter)[:-4][:4]}",
                True,
            )
        raise ValueError("Component not available")

    @smooth
    @derive
    @sum_tob
    def kinetick_energy(
        self,
        comp: Literal["r", "theta", "phi", "tot"] = "r",
        matter: Literal["all", "unbound"] = "unbound",
        tob_corrected=True,
        **kwargs,
    ):
        if comp == "r":
            return load_dataset(
                self.__path,
                self.__fname,
                f"/global/er{('_' + matter)[:-4][:4]}",
                True,
            )
        elif comp == "theta":
            return load_dataset(
                self.__path,
                self.__fname,
                f"/global/et{('_' + matter)[:-4][:4]}",
                True,
            )
        elif comp == "phi":
            return load_dataset(
                self.__path,
                self.__fname,
                f"/global/ep{('_' + matter)[:-4][:4]}",
                True,
            )
        elif comp == "tot":
            return load_dataset(
                self.__path,
                self.__fname,
                f"/global/ekin{('_' + matter)[:-4][:4]}",
                True,
            )
        raise ValueError("Component not available")

    @smooth
    @derive
    @sum_tob
    def internal_energy(
        self,
        matter: Literal["all", "unbound"] = "unbound",
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(
            self.__path,
            self.__fname,
            f"/global/ei{('_' + matter)[:-4][:4]}",
            True,
        )

    @smooth
    @derive
    @sum_tob
    def gravitational_energy(
        self,
        matter: Literal["all", "unbound"] = "unbound",
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(
            self.__path,
            self.__fname,
            f"/global/eg{('_' + matter)[:-4][:4]}",
            True,
        )

    @smooth
    @derive
    @sum_tob
    def T_W(
        self,
        matter: Literal["all", "unbound"] = "all",
        tob_corrected=True,
        **kwargs,
    ):
        eg = self.gravitational_energy(matter=matter).data
        er = self.kinetick_energy(comp="rotational", matter=matter)
        time = er.time
        er = er.data
        tw = (er / np.abs(eg)).to(u.dimensionless_unscaled)
        tw.set(
            name="rotational_gravitational_ratio_gain",
            label=r"$T/|W|_{\rm gain}$"
            if matter == "all"
            else r"$T/|W|_{\rm gain, unb}$",
            log=False,
            cmpa=None,
            limits=[0, 0.2],
        )
        return create_series(time, tw)

    @smooth
    @derive
    @sum_tob
    def angular_momentum(
        self,
        comp: Literal["x", "y", "z", "tot"] = "tot",
        matter: Literal["all", "unbound"] = "unbound",
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(
            self.__path,
            self.__fname,
            f"/global/j{comp.lower()}{('_' + matter)[:-4][:4]}",
            True,
        )

    @smooth
    @derive
    @sum_tob
    def mass(
        self,
        matter: Literal["all", "unbound"] = "unbound",
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(
            self.__path,
            self.__fname,
            f"/global/mass{('_' + matter)[:-4][:4]}",
            True,
        )

    @smooth
    @derive
    @sum_tob
    def neutrino_heating(
        self,
        matter: Literal["all", "unbound"] = "unbound",
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(
            self.__path,
            self.__fname,
            f"/global/nu_heat{('_' + matter)[:-4][:4]}",
            True,
        )

    @smooth
    @derive
    @sum_tob
    def radius(
        self,
        rad: Literal["avg", "max", "min", "full"] = "avg",
        tob_corrected=True,
        **kwargs,
    ):
        if rad in ["avg", "min", "max"]:
            return load_dataset(
                self.__path, self.__fname, f"/global/r{rad}", True
            )
        elif rad == "full":
            return load_dataset(self.__path, self.__fname, "/local/r", True)
        raise ValueError("Component not available")

    @smooth
    @derive
    @sum_tob
    def advection_time(
        self,
        matter: Literal["all", "unbound"] = "unbound",
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(
            self.__path,
            self.__fname,
            f"/global/tadv{('_' + matter)[:-4][:4]}",
            True,
        )

    @smooth
    @derive
    @sum_tob
    def surface_mass(
        self,
        matter: Literal["all", "unbound"] = "unbound",
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(
            self.__path,
            self.__fname,
            f"/local/m{('_' + matter)[:-4][:4]}",
            True,
        )

    @smooth
    @derive
    @sum_tob
    def surface_neutrino_heating(
        self,
        matter: Literal["all", "unbound"] = "unbound",
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(
            self.__path,
            self.__fname,
            f"/local/nu_heat{('_' + matter)[:-4][:4]}",
            True,
        )

    @smooth
    @derive
    @sum_tob
    def surface_magnetic_energy(
        self,
        comp: Literal["r", "theta", "phi"] = "r",
        matter: Literal["all", "unbound"] = "unbound",
        tob_corrected=True,
        **kwargs,
    ):
        if comp == "r":
            return load_dataset(
                self.__path,
                self.__fname,
                f"/local/ebr{('_' + matter)[:-4][:4]}",
                True,
            )
        elif comp == "theta":
            return load_dataset(
                self.__path,
                self.__fname,
                f"/local/ebt{('_' + matter)[:-4][:4]}",
                True,
            )
        elif comp == "phi":
            return load_dataset(
                self.__path,
                self.__fname,
                f"/local/ebp{('_' + matter)[:-4][:4]}",
                True,
            )
        raise ValueError("Component not available")

    @smooth
    @derive
    @sum_tob
    def surface_kinetick_energy(
        self,
        comp: Literal["r", "theta", "phi"] = "r",
        matter: Literal["all", "unbound"] = "unbound",
        tob_corrected=True,
        **kwargs,
    ):
        if comp == "r":
            return load_dataset(
                self.__path,
                self.__fname,
                f"/local/er{('_' + matter)[:-4][:4]}",
                True,
            )
        elif comp == "theta":
            return load_dataset(
                self.__path,
                self.__fname,
                f"/local/et{('_' + matter)[:-4][:4]}",
                True,
            )
        elif comp == "phi":
            return load_dataset(
                self.__path,
                self.__fname,
                f"/local/ep{('_' + matter)[:-4][:4]}",
                True,
            )
        raise ValueError("Component not available")

    @smooth
    @derive
    @sum_tob
    def surface_internal_energy(
        self,
        matter: Literal["all", "unbound"] = "unbound",
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(
            self.__path,
            self.__fname,
            f"/local/ei{('_' + matter)[:-4][:4]}",
            True,
        )

    @smooth
    @derive
    @sum_tob
    def surface_gravitational_energy(
        self,
        matter: Literal["all", "unbound"] = "unbound",
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(
            self.__path,
            self.__fname,
            f"/local/eg{('_' + matter)[:-4][:4]}",
            True,
        )

    @smooth
    @derive
    @sum_tob
    def surface_advection_time(
        self,
        matter: Literal["all", "unbound"] = "unbound",
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(
            self.__path,
            self.__fname,
            f"/local/tadv{('_' + matter)[:-4][:4]}",
            True,
        )
