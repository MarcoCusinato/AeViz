import os
from typing import Literal

from AeViz.units import u
from AeViz.utils.decorators.simulation import derive, smooth, sum_tob
from AeViz.utils.files.file_utils import create_series, load_dataset


class NeutrinoData:
    def __init__(self, path, tob, grid, dim):
        self.__fname = "neutrino_postprocessing.h5"
        self.__fname_red = "neutrino_reduced_postprocessing.h5"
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
                "Neutrino postprocessing does not exist, please run the "
                "'Neutrino postprocessing'."
            )
        self.tob = tob
        self.__dim = dim
        self.grid = grid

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
    def equivalent_neutrino_luminosity(
        self,
        comp: Literal["nue", "nua", "nux", "tot"] = "tot",
        angle: Literal["eq", "pol", "avg"] = "avg",
        lab_frame=True,
        tob_corrected=True,
        **kwargs,
    ):
        # create the label
        lb = "Llab" if lab_frame else "Leq"
        if self.__dim == 1:
            lb = f"{lb}_avg" if lab_frame else lb
        else:
            lb = f"{lb}_{angle}"
        fname = self.__fname if lab_frame else self.__fname_red
        if comp != "tot":
            return load_dataset(
                self.__path,
                fname,
                f"{comp}/{lb}",
                True,
            )
        else:
            time = load_dataset(self.__path, fname, "time", False)
            nu = 0 * u.erg / u.s
            ll = None
            for cm in ["nue", "nua", "nux", "nux", "nux", "nux"]:
                nn = load_dataset(
                    self.__path,
                    fname,
                    f"{cm}/{lb}",
                    False,
                )
                nu += nn
                ll = nn.ll if ll is None else ll
            nu.set(
                cmap="inferno",
                label=ll.replace("\\nu_e", r"{\rm tot}"),
                limits=[0, 1e53],
                log=False,
                name="equivalent_luminosity_nua_0",
            )
            return create_series(time, nu)

    @smooth
    @derive
    @sum_tob
    def neutrino_mean_energies(
        self,
        comp: Literal["nue", "nua", "nux"] = "nue",
        angle: Literal["eq", "pol", "avg"] = "avg",
        tob_corrected=True,
        **kwargs,
    ):
        angle = "avg" if self.__dim == 1 else angle
        return load_dataset(self.__path, self.__fname, f"{comp}/Elab_{angle}")

    @smooth
    @derive
    @sum_tob
    def squared_neutrino_mean_energies(
        self,
        comp: Literal["nue", "nua", "nux"] = "nue",
        angle: Literal["eq", "pol", "avg"] = "avg",
        tob_corrected=True,
        **kwargs,
    ):
        angle = "avg" if self.__dim == 1 else angle
        return load_dataset(self.__path, self.__fname, f"{comp}/E2lab_{angle}")
