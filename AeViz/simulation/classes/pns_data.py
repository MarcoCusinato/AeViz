import os
from typing import Literal

import numpy as np

from AeViz.units import aerray, u
from AeViz.utils.decorators.simulation import derive, smooth, sum_tob
from AeViz.utils.files.file_utils import create_series, load_dataset
from AeViz.utils.files.string_utils import merge_strings


class PNSData:
    def __init__(self, path, tob, grid, dim):
        self.__fname = "PNS_postprocessing.h5"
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
                "PNS postprocessing does not exist, please run the "
                "'Supernova postprocessing'."
            )
        self.__tidal_fname = "tidal_postprocessing.h5"
        self.__neutrino_fname = "neutrino_postprocessing.h5"
        self.tob = tob
        self.__dim = dim
        self.grid = grid

    @smooth
    @derive
    @sum_tob
    def inertia_moment(self, tob_corrected=True, **kwargs):
        return load_dataset(self.__path, self.__fname, "/global/I", True)

    @smooth
    @derive
    @sum_tob
    def magnetic_field(
        self, comp: Literal["max", "avg"] = "max", tob_corrected=True, **kwargs
    ):
        if comp == "max":
            return load_dataset(
                self.__path, self.__fname, "/global/bmax", True
            )
        elif comp == "avg":
            return load_dataset(
                self.__path, self.__fname, "/global/bavg", True
            )
        raise ValueError("Component not available")

    @smooth
    @derive
    @sum_tob
    def centre_of_mass(
        self, comp: Literal["x", "y", "z"] = "x", tob_corrected=True, **kwargs
    ):
        if comp == "x":
            return load_dataset(
                self.__path, self.__fname, "/global/cmass_x", True
            )
        elif comp == "y":
            return load_dataset(
                self.__path, self.__fname, "/global/cmass_y", True
            )
        elif comp == "z":
            return load_dataset(
                self.__path, self.__fname, "/global/cmass_z", True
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
        tob_corrected=True,
        **kwargs,
    ):
        if comp == "r":
            return load_dataset(self.__path, self.__fname, "/global/ebr", True)
        elif comp == "theta":
            return load_dataset(self.__path, self.__fname, "/global/ebt", True)
        elif comp == "phi":
            return load_dataset(self.__path, self.__fname, "/global/ebp", True)
        elif comp == "poloidal":
            if self.__dim == 2:
                t = load_dataset(self.__path, self.__fname, "time", False)
                br = load_dataset(
                    self.__path, self.__fname, "/global/ebr", False
                )
                bt = load_dataset(
                    self.__path, self.__fname, "/global/ebt", False
                )
                bpol = br + bt
                bpol.set(
                    cmap="PuBuGn",
                    label="$E_{\\rm mag,pol,PNS}$",
                    limits=[1e42, 1e51],
                    log=True,
                    name="poloidal_magnetic_energy",
                )
                return create_series(t, bpol)
            else:
                return load_dataset(
                    self.__path, self.__fname, "/global/ebpol", True
                )
        elif comp == "toroidal":
            if self.__dim == 2:
                btor = load_dataset(
                    self.__path, self.__fname, "/global/ebp", True
                )
                btor.data.set(
                    cmap="PuBuGn",
                    label="$E_{\\rm mag,tor,PNS}$",
                    limits=[1e42, 1e51],
                    log=True,
                    name="toroidal_magnetic_energy",
                )
                return btor
            else:
                return load_dataset(
                    self.__path, self.__fname, "/global/ebtor", True
                )
        raise ValueError("Component not available")

    @smooth
    @derive
    @sum_tob
    def kinetick_energy(
        self,
        comp: Literal["r", "theta", "phi", "rotational", "residual"] = "r",
        tob_corrected=True,
        **kwargs,
    ):
        if comp == "r":
            return load_dataset(self.__path, self.__fname, "/global/er", True)
        elif comp == "theta":
            return load_dataset(self.__path, self.__fname, "/global/et", True)
        elif comp == "phi":
            return load_dataset(self.__path, self.__fname, "/global/ep", True)
        elif comp == "rotational":
            if self.__dim == 2:
                erot = load_dataset(
                    self.__path, self.__fname, "/global/ep", True
                )
                erot.data.set(
                    cmap="Oranges",
                    label="$E_{\\rm rot,PNS}$",
                    limits=[1e46, 1e53],
                    log=True,
                    name="rotational_energy",
                )
                return erot
            else:
                return load_dataset(
                    self.__path, self.__fname, "/global/erot", True
                )
        elif comp == "residual":
            if self.__dim == 2:
                t = load_dataset(self.__path, self.__fname, "time", False)
                er = load_dataset(
                    self.__path, self.__fname, "/global/er", False
                )
                et = load_dataset(
                    self.__path, self.__fname, "/global/et", False
                )
                eres = er + et
                eres.set(
                    cmap="YlOrBr",
                    label="$E_{\\rm turb,PNS}$",
                    limits=[1e46, 1e53],
                    log=True,
                    name="turbulent_energy",
                )
                return create_series(t, eres)
            else:
                return load_dataset(
                    self.__path, self.__fname, "/global/eres", True
                )
        raise ValueError("Component not available")

    @smooth
    @derive
    @sum_tob
    def internal_energy(self, tob_corrected=True, **kwargs):
        return load_dataset(self.__path, self.__fname, "/global/ei", True)

    @smooth
    @derive
    @sum_tob
    def gravitational_energy(self, tob_corrected=True, **kwargs):
        return load_dataset(self.__path, self.__fname, "/global/eg", True)

    @smooth
    @derive
    @sum_tob
    def T_W(self, tob_corrected=True, **kwargs):
        eg = self.gravitational_energy().data
        er = self.kinetick_energy(comp="rotational")
        time = er.time
        er = er.data
        tw = (er / np.abs(eg)).to(u.dimensionless_unscaled)
        tw.set(
            name="rotational_gravitational_ratio_PNS",
            label=r"$T/|W|_{\rm PNS}$",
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
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(
            self.__path, self.__fname, f"/global/j{comp.lower()}", True
        )

    @smooth
    @derive
    @sum_tob
    def kick_velocity(
        self,
        comp: Literal["x", "y", "z", "tot"] = "tot",
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(
            self.__path, self.__fname, f"/global/vkick_{comp.lower()}", True
        )

    @smooth
    @derive
    @sum_tob
    def neutrinos_kick_velocity(
        self,
        comp: Literal["x", "y", "z", "tot"] = "tot",
        flavour: Literal["nue", "nua", "nux", "tot"] = "tot",
        tob_corrected=True,
        **kwargs,
    ):
        if not os.path.exists(
            os.path.join(self.__path, self.__neutrino_fname)
        ):
            raise ValueError(
                "Neutrino postprocessing does not exist,"
                " please run the 'Neutrino Postprocessing'."
            )
        tm = load_dataset(self.__path, self.__neutrino_fname, "time", False)
        time = aerray(
            np.linspace(tm.value.min(), tm.value.max(), len(tm)),
            tm.unit,
            tm.name,
            tm.label,
            tm.cmap,
            tm.limits,
            tm.log,
        )
        dt = np.mean(np.diff(time))
        nm = f"neutrino_{flavour}_kick_velocity_{comp}"
        fl_lb = (
            r"$\nu$"
            if flavour == "tot"
            else r"$\nu_e$"
            if flavour == "nue"
            else r"$\overline{\nu}_e$"
            if flavour == "nua"
            else r"$\nu_x$"
        )
        lb = merge_strings(r"$v_{\rm kick, $", fl_lb, f"$,{comp}$", "$}$")
        flavour = (
            ["nue", "nua", "nux", "nux", "nux", "nux"]
            if flavour == "tot"
            else [flavour]
        )
        comp = ["x", "y", "z"] if comp == "tot" else [comp]
        v_fin = 0 * u.cm / u.s if len(comp) == 1 else 0 * u.cm**2 / u.s**2
        for fl in flavour:
            for cc in comp:
                acc = load_dataset(
                    self.__path, self.__neutrino_fname, f"{fl}/acc{cc}", False
                )
                v = np.cumsum(np.interp(time, tm, acc) * dt)
                v_fin = v_fin + v if len(comp) == 1 else v_fin + v**2
        v_fin = v_fin if len(comp) == 1 else np.sqrt(v_fin)
        v_fin.set(
            name=nm,
            label=lb,
            limits=[-1e8, 1e8] if len(comp) == 1 else [0, 1e8],
            log=False,
            cmap=None,
        )
        return create_series(time, v_fin)

    @smooth
    @derive
    @sum_tob
    def average_entropy(self, tob_corrected=True, **kwargs):
        return load_dataset(self.__path, self.__fname, "/global/savg", True)

    @smooth
    @derive
    @sum_tob
    def average_Ye(self, tob_corrected=True, **kwargs):
        return load_dataset(self.__path, self.__fname, "/global/yeavg", True)

    @smooth
    @derive
    @sum_tob
    def average_temperature(self, tob_corrected=True, **kwargs):
        return load_dataset(self.__path, self.__fname, "/global/tavg", True)

    @smooth
    @derive
    @sum_tob
    def mass(self, tob_corrected=True, **kwargs):
        return load_dataset(self.__path, self.__fname, "/global/mass", True)

    @smooth
    @derive
    @sum_tob
    def mass_flux(self, tob_corrected=True, **kwargs):
        return load_dataset(self.__path, self.__fname, "/global/mflux", True)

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
    def tidal_deformability(self, tob_corrected=True, **kwargs):
        if not os.path.exists(os.path.join(self.__path, self.__tidal_fname)):
            raise ValueError(
                "Tidal deformability postprocessing does not exist, please run the 'Tidal postprocessing'."
            )
        return load_dataset(
            self.__path, self.__tidal_fname, "/PNS/tidal_deformability", True
        )

    @smooth
    @derive
    @sum_tob
    def Love_number(self, tob_corrected=True, **kwargs):
        if not os.path.exists(os.path.join(self.__path, self.__tidal_fname)):
            raise ValueError(
                "Tidal deformability postprocessing does not exist, please run the 'Tidal postprocessing'."
            )
        return load_dataset(
            self.__path, self.__tidal_fname, "/PNS/kappa2", True
        )

    @smooth
    @derive
    @sum_tob
    def surface_magnetic_field(
        self,
        comp: Literal["r", "theta", "phi", "poloidal", "toroidal"] = "r",
        tob_corrected=True,
        **kwargs,
    ):
        if comp == "r":
            return load_dataset(self.__path, self.__fname, "/local/br", True)
        elif comp == "theta":
            return load_dataset(self.__path, self.__fname, "/local/bt", True)
        elif comp == "phi":
            return load_dataset(self.__path, self.__fname, "/local/bp", True)
        elif comp == "bpol":
            if self.__dim == 2:
                br = load_dataset(
                    self.__path, self.__fname, "/local/br", False
                )
                bt = load_dataset(
                    self.__path, self.__fname, "/local/bt", False
                )
                t = load_dataset(self.__path, self.__fname, "time", False)
                bpol = np.sqrt(br**2 + bt**2)
                bpol.set(
                    cmap="PuRd",
                    label="$B_{\\rm pol,PNS}$",
                    limits=[0, 10000000000000000],
                    log=True,
                    name="surface_Bpol",
                )
                return create_series(t, bpol)
            else:
                return load_dataset(
                    self.__path, self.__fname, "/local/bpol", True
                )
        elif comp == "btor":
            if self.__dim == 2:
                btor = load_dataset(
                    self.__path, self.__fname, "/local/bp", True
                )
                btor.data.set(
                    cmap="PuRd",
                    label="$B_{\\rm tor,PNS}$",
                    limits=[0, 10000000000000000],
                    log=True,
                    name="surface_Btor",
                )
                return btor
            else:
                return load_dataset(
                    self.__path, self.__fname, "/local/btor", True
                )
        raise ValueError("Component not available")

    @smooth
    @derive
    @sum_tob
    def surface_plasma_beta(
        self,
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(self.__path, self.__fname, "/local/beta", True)

    @smooth
    @derive
    @sum_tob
    def surface_velocity(
        self,
        comp: Literal["r", "theta", "phi", "rotational"] = "r",
        tob_corrected=True,
        **kwargs,
    ):
        if comp == "r":
            return load_dataset(self.__path, self.__fname, "/local/vr", True)
        elif comp == "theta":
            return load_dataset(self.__path, self.__fname, "/local/vt", True)
        elif comp == "phi":
            return load_dataset(self.__path, self.__fname, "/local/vp", True)
        elif comp == "rotational":
            if self.__dim == 2:
                vrot = load_dataset(
                    self.__path, self.__fname, "/local/vp", True
                )
                vrot.data.set(
                    cmap="twilight_shifted",
                    label="$v_{\\rm rot,PNS}$",
                    limits=[0, 0.5],
                    log=False,
                    name="surface_rotational_velocity",
                )
                return vrot
            else:
                return load_dataset(
                    self.__path, self.__fname, "/local/vrot", True
                )
        raise ValueError("Component not available")

    @smooth
    @derive
    @sum_tob
    def surface_omega(
        self,
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(self.__path, self.__fname, "/local/omg", True)

    @smooth
    @derive
    @sum_tob
    def surface_mass(
        self,
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(self.__path, self.__fname, "/local/m", True)

    @smooth
    @derive
    @sum_tob
    def surface_mass_flux(
        self,
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(self.__path, self.__fname, "/local/mflux", True)

    @smooth
    @derive
    @sum_tob
    def surface_pressure(
        self,
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(self.__path, self.__fname, "/local/p", True)

    @smooth
    @derive
    @sum_tob
    def surface_entropy(
        self,
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(self.__path, self.__fname, "/local/s", True)

    @smooth
    @derive
    @sum_tob
    def surface_temperature(
        self,
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(self.__path, self.__fname, "/local/t", True)

    @smooth
    @derive
    @sum_tob
    def surface_Ye(
        self,
        tob_corrected=True,
        **kwargs,
    ):
        return load_dataset(self.__path, self.__fname, "/local/ye", True)
