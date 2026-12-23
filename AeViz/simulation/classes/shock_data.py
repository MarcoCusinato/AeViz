import os
from typing import Literal

import numpy as np

from AeViz.units import u
from AeViz.utils.decorators.simulation import derive, smooth, sum_tob
from AeViz.utils.files.file_utils import create_series, load_dataset


class ShockData:
    def __init__(self, path, tob, grid, dim):
        self.__fname = "shock_postprocessing.h5"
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
                "Shock region postprocessing does not exist, please run "
                "the 'Supernova postprocessing'."
            )
        self.tob = tob
        self.__dim = dim
        self.grid = grid

    @smooth
    @derive
    @sum_tob
    def inertia_moment(
        self,
        matter: Literal["all", "unbound"] = "unbound",
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(
            self.__path,
            self.__fname,
            f"/global/I{('_' + matter)[:-4][:4]}",
            True,
        )

    @smooth
    @derive
    @sum_tob
    def centre_of_mass(
        self,
        comp: Literal["x", "y", "z"] = "x",
        matter: Literal["all", "unbound"] = "unbound",
        tob_corrected=True,
        **kwargs,
    ):
        if comp == "x":
            return load_dataset(
                self.__path,
                self.__fname,
                f"/global/cmass_x{('_' + matter)[:-4][:4]}",
                True,
            )
        elif comp == "y":
            return load_dataset(
                self.__path,
                self.__fname,
                f"/global/cmass_y{('_' + matter)[:-4][:4]}",
                True,
            )
        elif comp == "z":
            return load_dataset(
                self.__path,
                self.__fname,
                f"/global/cmass_z{('_' + matter)[:-4][:4]}",
                True,
            )
        raise ValueError("Component not available")

    @smooth
    @derive
    @sum_tob
    def magnetic_energy(
        self,
        comp: Literal[
            "r", "theta", "phi", "poloidal", "toroidal"
        ] = "poloidal",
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
        elif comp == "poloidal":
            if self.__dim == 2:
                t = load_dataset(self.__path, self.__fname, "time")
                br = load_dataset(
                    self.__path,
                    self.__fname,
                    f"/global/ebr{('_' + matter)[:-4][:4]}",
                )
                bt = load_dataset(
                    self.__path,
                    self.__fname,
                    f"/global/ebt{('_' + matter)[:-4][:4]}",
                )
                bpol = br + bt
                bpol.set(
                    cmap="PuBuGn",
                    label="$E_{\\rm mag,pol,sh}$"
                    if matter == "all"
                    else "$E_{\\rm mag,pol,sh,unb}$",
                    limits=[1e42, 1e51],
                    log=True,
                    name="shock_poloidal_magnetic_energy"
                    if matter == "all"
                    else "shock_unbounded_poloidal_magnetic_energy",
                )
                return create_series(t, bpol)
            else:
                return load_dataset(
                    self.__path,
                    self.__fname,
                    f"/global/ebpol{('_' + matter)[:-4][:4]}",
                    True,
                )
        elif comp == "toroidal":
            if self.__dim == 2:
                btor = load_dataset(
                    self.__path,
                    self.__fname,
                    f"/global/ebp{('_' + matter)[:-4][:4]}",
                    True,
                )
                btor.data.set(
                    cmap="PuBuGn",
                    label="$E_{\\rm mag,tor,sh}$"
                    if matter == "all"
                    else "$E_{\\rm mag,tor,sh,unb}$",
                    limits=[1e42, 1e51],
                    log=True,
                    name="shock_toroidal_magnetic_energy"
                    if matter == "all"
                    else "shock_unbounded_toroidal_magnetic_energy",
                )
                return btor
            else:
                return load_dataset(
                    self.__path,
                    self.__fname,
                    f"/global/ebtor{('_' + matter)[:-4][:4]}",
                    True,
                )
        raise ValueError("Component not available")

    @smooth
    @derive
    @sum_tob
    def kinetick_energy(
        self,
        comp: Literal["r", "theta", "phi", "rotational", "residual"] = "r",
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
        elif comp == "rotational":
            if self.__dim == 2:
                erot = load_dataset(
                    self.__path,
                    self.__fname,
                    f"/global/ep{('_' + matter)[:-4][:4]}",
                    True,
                )
                erot.data.set(
                    cmap="Oranges",
                    label="$E_{\\rm rot,sh}$"
                    if matter == "all"
                    else "$E_{\\rm rot,sh,unb}$",
                    limits=[1e46, 1e53],
                    log=True,
                    name="shock_rotational_energy"
                    if matter == "all"
                    else "shock_unbounded_rotational_energy",
                )
                return erot
            else:
                return load_dataset(
                    self.__path,
                    self.__fname,
                    f"/global/erot{('_' + matter)[:-4][:4]}",
                    True,
                )
        elif comp == "residual":
            if self.__dim == 2:
                t = load_dataset(self.__path, self.__fname, "time")
                er = load_dataset(
                    self.__path,
                    self.__fname,
                    f"/global/er{('_' + matter)[:-4][:4]}",
                )
                et = load_dataset(
                    self.__path,
                    self.__fname,
                    f"/global/et{('_' + matter)[:-4][:4]}",
                )
                eres = er + et
                eres.set(
                    cmap="YlOrBr",
                    label="$E_{\\rm turb,sh}$"
                    if matter == "all"
                    else "$E_{\\rm turb,sh,unb}$",
                    limits=[1e46, 1e53],
                    log=True,
                    name="shock_turbulent_energy"
                    if matter == "all"
                    else "shock_unbounded_turbulent_energy",
                )
                return create_series(t, eres)
            else:
                return load_dataset(
                    self.__path,
                    self.__fname,
                    f"/global/eres{('_' + matter)[:-4][:4]}",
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
    def unbound_matter_energy(self, tob_corrected=True, **kwargs):
        return load_dataset(self.__path, self.__fname, "/global/eunb", True)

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
            name="rotational_gravitational_ratio_shock",
            label=r"$T/|W|_{\rm shock}$"
            if matter == "all"
            else r"$T/|W|_{\rm shock, unb}$",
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
    def asymmetry(
        self,
        comp: Literal["mass", "momentum"] = "mass",
        tob_corrected=True,
        **kwargs,
    ):
        if comp == "mass":
            return load_dataset(
                self.__path, self.__fname, "/global/alpha_ej", True
            )
        elif comp == "momentum":
            return load_dataset(
                self.__path, self.__fname, "/global/alpha_mom", True
            )
        raise ValueError("Component not available.")

    @smooth
    @derive
    @sum_tob
    def ejecta_ye_tails(
        self,
        comp: Literal["high", "low"] = "low",
        tob_corrected=True,
        **kwargs,
    ):
        if comp == "high":
            return load_dataset(
                self.__path, self.__fname, "/global/ej_ye_055", True
            )
        elif comp == "low":
            return load_dataset(
                self.__path, self.__fname, "/global/ej_ye_045", True
            )
        raise ValueError("Component not available.")

    @smooth
    @derive
    @sum_tob
    def ejecta_ye_tails_centroid(
        self,
        comp: Literal["high", "low"] = "low",
        tob_corrected=True,
        **kwargs,
    ):
        if comp == "high":
            return load_dataset(
                self.__path, self.__fname, "/global/ej_rye_055", True
            )
        elif comp == "low":
            return load_dataset(
                self.__path, self.__fname, "/global/ej_rye_045", True
            )
        raise ValueError("Component not available.")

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
    def surface_unbound_matter_energy(self, tob_corrected=True, **kwargs):
        return load_dataset(self.__path, self.__fname, "/local/eunb", True)
