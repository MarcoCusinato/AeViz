import os
from typing import Literal

from AeViz.units import u
from AeViz.utils.decorators.simulation import derive, smooth, sum_tob
from AeViz.utils.files.file_utils import create_series, load_dataset
from AeViz.utils.snewpy.detection_rates import (
    av_transformations,
    detectors_list,
    generate_event_rate_series,
    total_events_number,
)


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
        comp: Literal["nue", "nua", "nux"],
        rad: Literal["avg", "max", "min", "full"] = "avg",
        tob_corrected=True,
        **kwargs,
    ):
        if rad in ["avg", "min", "max"]:
            return load_dataset(
                self.__path, self.__fname, f"/{comp}/{rad}", True
            )
        elif rad == "full":
            return load_dataset(self.__path, self.__fname, "/{comp}/r", True)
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

    @smooth
    @derive
    @sum_tob
    def alpha(
        self,
        comp: Literal["nue", "nua", "nux"] = "nue",
        angle: Literal["eq", "pol", "avg"] = "avg",
        tob_corrected=True,
        **kwargs,
    ):
        rms_ene = self.neutrino_mean_energies(comp=comp, angle=angle).data
        lb = rms_ene.label.replace(r"\langle E", r"\alpha").replace(
            r"\rangle", ""
        )
        rms2_ene = self.squared_neutrino_mean_energies(comp=comp, angle=angle)

        tm = rms2_ene.time
        rms2_ene = rms2_ene.data
        alp = (2 * rms_ene**2 - rms2_ene) / (rms2_ene - rms_ene**2)
        alp.set(name=f"alpha_{comp}", label=lb, limits=[0, 1])
        return create_series(tm, alp)

    @smooth
    @derive
    @sum_tob
    def event_rate(
        self,
        angle: Literal["eq", "pol", "avg"] = "avg",
        distance=(10 * u.kpc),
        dt=(1 * u.ms),
        transformation: av_transformations = "NoTransformation",
        detector: detectors_list = "superk",
        tob_corrected=True,
        **kwargs,
    ):
        data = {}
        for nu in ["nue", "nua", "nux"]:
            lnu = self.equivalent_neutrino_luminosity(
                comp=nu, angle=angle, lab_frame=True
            )
            enu = self.neutrino_mean_energies(comp=nu, angle=angle)
            alp = self.alpha(comp=nu, angle=angle)
            if "t" not in data:
                data["t"] = lnu.time.to(u.s).value
            data[nu] = {
                "L": lnu.data.to(u.erg / u.s).value / 1e51,
                "E": enu.data.to(u.MeV).value,
                "A": alp.data.to(u.dimensionless_unscaled).value,
            }
        return generate_event_rate_series(
            data, distance, dt, transformation, detector
        )

    def total_event_number(
        self,
        angle: Literal["eq", "pol", "avg"] = "avg",
        distance=(10 * u.kpc),
        time_range=None,
        transformation: av_transformations = "NoTransformation",
        detector: detectors_list = "superk",
    ):
        data = {}
        for nu in ["nue", "nua", "nux"]:
            lnu = self.equivalent_neutrino_luminosity(
                comp=nu, angle=angle, lab_frame=True
            )
            enu = self.neutrino_mean_energies(comp=nu, angle=angle)
            alp = self.alpha(comp=nu, angle=angle)
            if "t" not in data:
                data["t"] = lnu.time.to(u.s).value
            data[nu] = {
                "L": lnu.data.to(u.erg / u.s).value / 1e51,
                "E": enu.data.to(u.MeV).value,
                "A": alp.data.to(u.dimensionless_unscaled).value,
            }
        return total_events_number(
            data, distance, time_range, transformation, detector
        )
