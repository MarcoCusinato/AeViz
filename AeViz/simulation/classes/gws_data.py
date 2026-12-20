from __future__ import annotations

import os
import warnings
from typing import TYPE_CHECKING, Literal

import numpy as np

from AeViz.GWs import interferometers
from AeViz.GWs.interferometers import interferometers_list
from AeViz.units import aerray, aeseries, u
from AeViz.utils.decorators.simulation import derive, smooth, sum_tob
from AeViz.utils.files.file_utils import (
    create_series,
    find_column_changing_line,
)
from AeViz.utils.physics.GW_utils import (
    GW_neutrinos,
    GW_strain,
    calculate_h,
    gws_modes_coeff,
)

try:
    from PyEMD import EMD

    from AeViz.utils.physics.EMD_utils import (
        HHT_spectra,
        change_label,
        change_name,
        get_IMFs,
        instant_ampl,
        instant_freq,
    )

    has_pyemd = True
except ImportError:
    has_pyemd = False

if TYPE_CHECKING:
    from AeViz.simulation import Simulation


class GWsData:
    def __init__(
        self,
        file: np.array,
        path: str,
        postprocessing_path: str,
        tob: aerray,
        dim: int,
        simulation: Simulation,
    ):
        self.__post_fname = "GWs_postprocessing.h5"
        self.__neutrino_fname = "neutrino_postprocessing.h5"
        self.tob = tob
        self.__path = path
        self.__fname = "grw.dat"
        self.__dim = dim
        self.__sim = simulation
        self.__full_pppath = None
        if isinstance(postprocessing_path, list):
            for pp in postprocessing_path:
                if os.path.exists(os.path.join(pp, self.__post_fname)):
                    self.__post_path = pp
                    self.__full_pppath = os.path.join(pp, self.__post_fname)
                    break
        else:
            if os.path.exists(
                os.path.join(postprocessing_path, self.__post_fname)
            ):
                self.__post_path = postprocessing_path
                self.__full_pppath = os.path.join(pp, self.__post_fname)
        self.__has_neu = os.path.exists(
            os.path.join(self.__post_path, self.__neutrino_fname)
        )
        self.__pp = not self.__full_pppath is None
        self.__gws = {}
        self.__gwsdata = file[:-50, :]
        self.__gws_param = {
            "col_change": find_column_changing_line(self.__path, self.__fname),
            "lower_refinement": False,
            "zero_correction": True,
            "col": 0,
        }

    @smooth
    @derive
    @sum_tob
    def strain(
        self,
        distance: aerray | None = None,
        tob_corrected: bool = True,
        zero_correction: bool = True,
        lower_refinement: bool = False,
        **kwargs,
    ) -> aeseries | list[aeseries]:
        """
        Extract the GW strains from a simulation

        Parameters
        ----------
        distance : aerray | None, optional
            distance of the observer from the GW source, by default None
        tob_corrected : bool, optional
            centres the time to the core bounce time, by default True
        zero_correction : bool, optional
            sets the beginning of the evolution to zero, by default True
        lower_refinement : bool, optional
            decimates the sampling to 5e-5 s, by default False
        kwargs:
            components to extract

        Returns
        -------
        aeseries | list[aeseries]
            aeseries containing the selected polarisation or the list of all
            polarisations
        """
        low_ref = self.__gws_param["lower_refinement"]
        ze_corr = self.__gws_param["zero_correction"]
        if "column_index" in kwargs:
            col = kwargs["column_index"]
        else:
            col = self.__gws_param["col"]
        ccol = self.__gws_param["col"]

        if (
            "matter" not in self.__gws
            or low_ref != lower_refinement
            or ze_corr != zero_correction
            or col != ccol
        ):
            ## get the data, to avoid spikes at the end we neglect the
            # last points
            column_change_list = self.__gws_param["col_change"]
            ## update the parameters
            self.__gws_param["col"] = col
            self.__gws_param["lower_refinement"] = lower_refinement
            self.__gws_param["zero_correction"] = zero_correction

            if len(column_change_list) > 1:
                column_change = column_change_list[col]
            elif len(column_change_list) == 1:
                column_change = column_change_list[0]
            else:
                column_change = 0
            if column_change < 3:
                column_change = None

            n = 1
            if lower_refinement:
                dt = self.__gwsdata[1, 2] - self.__gwsdata[0, 2]
                new_dt = dt
                n = 1
                while new_dt < 5e-5:
                    new_dt += dt
                    n += 1

            if zero_correction:
                index = np.argmax((self.__gwsdata[:, 2] - self.tob) >= -0.01)
            else:
                index = None
            self.__gws["matter"] = GW_strain(
                self.__dim,
                column_change,
                self.__gwsdata,
                index,
                n,
                distance,
                self.tob,
            )
        if not "comp" in kwargs:
            kwargs["comp"] = "all"
        if distance:
            if not isinstance(distance, aerray):
                distance *= self.__gws["matter"].hple.unit
            self.__gws.set_distance(distance)
            return self.__gws["matter"].get_polarisation(kwargs["comp"], True)
        else:
            return self.__gws["matter"].get_polarisation(kwargs["comp"], False)

    @smooth
    @derive
    @sum_tob
    def neutrino_strain(
        self,
        flavour: Literal["nue", "nua", "nux", "tot"],
        distance: aerray | None = None,
        tob_corrected: bool = True,
        **kwargs,
    ) -> aeseries | list[aeseries]:
        if not self.__has_neu:
            raise ValueError(
                "No neutrino postprocessing found, please run it."
            )
        if flavour not in self.__gws:
            if flavour != "tot":
                self.__gws[flavour] = GW_neutrinos(
                    self.__dim,
                    self.__post_path,
                    self.__neutrino_fname,
                    distance,
                    True,
                    flavour,
                )
            else:
                flv = ["nue", "nua", "nux"]
                for fl in flv:
                    if not fl in self.__gws:
                        self.__gws[fl] = GW_neutrinos(
                            self.__dim,
                            self.__post_path,
                            self.__neutrino_fname,
                            distance,
                            True,
                            fl,
                        )
                self.__gws[flavour] = (
                    self.__gws["nue"]
                    + self.__gws["nua"]
                    + 4 * self.__gws["nux"]
                )
        if not "comp" in kwargs:
            kwargs["comp"] = "all"
        if distance:
            if not isinstance(distance, aerray):
                distance *= self.__gws[flavour].hple.unit
            self.__gws.set_distance(distance)
            return self.__gws[flavour].get_polarisation(kwargs["comp"], True)
        else:
            return self.__gws[flavour].get_polarisation(kwargs["comp"], False)

    @smooth
    @derive
    @sum_tob
    def total_strain(
        self,
        distance: aerray | None = None,
        tob_corrected: bool = True,
        **kwargs,
    ) -> aeseries | list[aeseries]:
        if not self.__has_neu:
            raise ValueError(
                "No neutrino postprocessing found, please run it."
            )
        if "total" not in self.__gws:
            self.strain()
            self.neutrino_strain(flavour="tot")
            self.__gws["total"] = self.__gws["matter"] + self.__gws["tot"]
        if not "comp" in kwargs:
            kwargs["comp"] = "all"
        if distance:
            if not isinstance(distance, aerray):
                distance *= self.__gws["total"].hple.unit
            self.__gws.set_distance(distance)
            return self.__gws["total"].get_polarisation(kwargs["comp"], True)
        else:
            return self.__gws["total"].get_polarisation(kwargs["comp"], False)

    @smooth
    @derive
    def dE_df(
        self,
        comp: Literal["eq", "h+eq", "hxeq", "pol", "h+pol", "hxpol"] = "eq",
        time_range: list | None = None,
        window_type: str | None = "hanning",
        **kwargs,
    ) -> aeseries:
        """
        Computes and returns the energy spectra over per frequency for
        a chosen line of sight

        Parameters
        ----------
        comp : Literal['eq', 'h+eq', 'hxeq', 'pol' 'h+pol', 'hxpol'], optional
            line of sight. Can also be given the polarisation and it changes
            automatically to the los, by default 'eq'
        time_range : list | None, optional
            if given cuts considers  only that interval, by default None
        window_type : str, optional
            if not None applies a window to the signal before
            performing a FFT, by default 'hanning'
        **kwargs

        Returns
        -------
        aeseries
            energy spectra and frequency for that los

        """
        if "matter" not in self.__gws:
            self.strain()
        kwargs["apply_window"] = window_type is not None
        kwargs["window_type"] = window_type

        self.__gws["matter"].set_fft_config(**kwargs)
        if "eq" in comp:
            los = "eq"
        else:
            los = "pol"
        if time_range:
            istart = np.argmax(self.__gws["matter"].time >= time_range[0])
            istop = np.argmax(self.__gws["matter"].time >= time_range[1])
            return self.__gws["matter"][istart:istop].get_dEdf(los=los)
        return self.__gws["matter"].get_dEdf(los=los)

    @smooth
    @derive
    def neutrino_dE_df(
        self,
        comp: Literal["eq", "h+eq", "hxeq", "pol", "h+pol", "hxpol"] = "eq",
        time_range: list | None = None,
        window_type: str | None = "tail",
        flavour: Literal["nue", "nua", "nux", "tot"] = "tot",
        **kwargs,
    ) -> aeseries:
        if flavour not in self.__gws:
            self.neutrino_strain(flavour="tot")
        kwargs["apply_window"] = window_type is not None
        kwargs["window_type"] = window_type

        self.__gws[flavour].set_fft_config(**kwargs)
        if "eq" in comp:
            los = "eq"
        else:
            los = "pol"
        if time_range:
            istart = np.argmax(self.__gws[flavour].time >= time_range[0])
            istop = np.argmax(self.__gws[flavour].time >= time_range[1])
            return self.__gws[flavour][istart:istop].get_dEdf(los=los)
        return self.__gws[flavour].get_dEdf(los=los)

    @smooth
    @derive
    def total_dE_df(
        self,
        comp: Literal["eq", "h+eq", "hxeq", "pol", "h+pol", "hxpol"] = "eq",
        time_range: list | None = None,
        window_type: str | None = "tail",
        **kwargs,
    ) -> aeseries:
        if "total" not in self.__gws:
            self.neutrino_strain(flavour="tot")
            self.strain()
        kwargs["apply_window"] = window_type is not None
        kwargs["window_type"] = window_type

        self.__gws["total"].set_fft_config(**kwargs)
        if "eq" in comp:
            los = "eq"
        else:
            los = "pol"
        if time_range:
            istart = np.argmax(self.__gws["total"].time >= time_range[0])
            istop = np.argmax(self.__gws["total"].time >= time_range[1])
            return self.__gws["total"][istart:istop].get_dEdf(los=los)
        return self.__gws["total"].get_dEdf(los=los)

    @smooth
    @derive
    def hchar(
        self,
        comp: Literal["eq", "h+eq", "hxeq", "polh+pol", "hxpol"] = "eq",
        time_range: list | None = None,
        window_type: str | None = "hanning",
        distance: aerray = (10 * u.kpc),
        divide_by_frequency: bool = True,
        type: str = "fft",
        **kwargs,
    ) -> aeseries:
        """
        Computes the characteristic strain of the GW signal

        Parameters
        ----------
        comp : Literal['eq', 'h+eq', 'hxeq', 'pol' 'h+pol', 'hxpol'], optional
            line of sight. Can also be given the polarisation and it changes
            automatically to the los, by default 'eq'
        time_range : list | None, optional
            if given cuts considers  only that interval, by default None
        window_type : str, optional
            if not None applies a window to the signal before
            performing a FFT, by default 'hanning'
        distance : aerray, optional
            distance of the observer from the GW source,
            by default (10 * u.kpc)
        divide_by_frequency : bool, optional
            if True returns the characteristic strain divided by the sqrt of
            the frequency, by default True
        type : str, optional
            type of characteristic strain to return 'fft' or 'energy,
            by default 'fft'

        Returns
        -------
        aeseries
            characteristic strain and frequency
        """

        if "matter" not in self.__gws:
            self.strain()
        self.__gws["matter"].set_distance(distance)
        kwargs["apply_window"] = window_type is not None
        kwargs["window_type"] = window_type

        self.__gws["matter"].set_fft_config(**kwargs)
        if "eq" in comp:
            los = "eq"
        else:
            los = "pol"
        if time_range:
            istart = np.argmax(self.__gws["matter"].time >= time_range[0])
            istop = np.argmax(self.__gws["matter"].time >= time_range[1])
            return self.__gws["matter"][
                istart:istop
            ].get_characteristic_strain(
                los=los, mode=type, divide_by_frequency=divide_by_frequency
            )
        return self.__gws["matter"].get_characteristic_strain(
            los=los, mode=type, divided_by_frequency=divide_by_frequency
        )

    @smooth
    @derive
    def neutrino_hchar(
        self,
        comp: Literal["eq", "h+eq", "hxeq", "polh+pol", "hxpol"] = "eq",
        time_range: list | None = None,
        window_type: str | None = "tail",
        distance: aerray = (10 * u.kpc),
        divide_by_frequency: bool = True,
        type: str = "fft",
        flavour: Literal["nue", "nua", "nux", "tot"] = "tot",
        **kwargs,
    ) -> aeseries:

        if flavour not in self.__gws:
            self.neutrino_strain(flavour="tot")
        self.__gws[flavour].set_distance(distance)
        kwargs["apply_window"] = window_type is not None
        kwargs["window_type"] = window_type

        self.__gws[flavour].set_fft_config(**kwargs)
        if "eq" in comp:
            los = "eq"
        else:
            los = "pol"
        if time_range:
            istart = np.argmax(self.__gws[flavour].time >= time_range[0])
            istop = np.argmax(self.__gws[flavour].time >= time_range[1])
            return self.__gws[flavour][istart:istop].get_characteristic_strain(
                los=los, mode=type, divide_by_frequency=divide_by_frequency
            )
        return self.__gws[flavour].get_characteristic_strain(
            los=los, mode=type, divided_by_frequency=divide_by_frequency
        )

    @smooth
    @derive
    def total_hchar(
        self,
        comp: Literal["eq", "h+eq", "hxeq", "polh+pol", "hxpol"] = "eq",
        time_range: list | None = None,
        window_type: str | None = "tail",
        distance: aerray = (10 * u.kpc),
        divide_by_frequency: bool = True,
        type: str = "fft",
        **kwargs,
    ) -> aeseries:

        if "total" not in self.__gws:
            self.neutrino_strain(flavour="tot")
            self.strain()
        self.__gws["total"].set_distance(distance)
        kwargs["apply_window"] = window_type is not None
        kwargs["window_type"] = window_type

        self.__gws["total"].set_fft_config(**kwargs)
        if "eq" in comp:
            los = "eq"
        else:
            los = "pol"
        if time_range:
            istart = np.argmax(self.__gws["total"].time >= time_range[0])
            istop = np.argmax(self.__gws["total"].time >= time_range[1])
            return self.__gws["total"][istart:istop].get_characteristic_strain(
                los=los, mode=type, divide_by_frequency=divide_by_frequency
            )
        return self.__gws["total"].get_characteristic_strain(
            los=los, mode=type, divided_by_frequency=divide_by_frequency
        )

    @smooth
    @derive
    @sum_tob
    def luminosity(self, tob_corrected: bool = True, **kwargs) -> aeseries:
        """
        Computes the GW luminosity in erg/s

        Parameters
        ----------
        tob_corrected : bool, optional
            centres the time to the core bounce time, by default True

        Returns
        -------
        aeseries
            Contains the GW luminosity evolution over time
        """
        if "matter" not in self.__gws:
            self.strain()
        return self.__gws["matter"].get_luminosity()

    @smooth
    @derive
    @sum_tob
    def neutrino_luminosity(
        self,
        tob_corrected: bool = True,
        flavour: Literal["nue", "nua", "nux", "tot"] = "tot",
        **kwargs,
    ) -> aeseries:

        if flavour not in self.__gws:
            self.neutrino_strain(flavour="tot")
        return self.__gws[flavour].get_luminosity()

    @smooth
    @derive
    @sum_tob
    def total_luminosity(
        self, tob_corrected: bool = True, **kwargs
    ) -> aeseries:
        if "total" not in self.__gws:
            self.strain()
            self.neutrino_strain(flavour="tot")
        return self.__gws["total"].get_luminosity()

    @smooth
    @sum_tob
    def energy(self, tob_corrected: bool = True, **kwargs) -> aeseries:
        """
        Computes the energy carried away as GWs

        Parameters
        ----------
        tob_corrected : bool, optional
            centres the time to the core bounce time, by default True

        Returns
        -------
        aeseries
            contains the evolution time and the GW energy.
        """
        if "matter" not in self.__gws:
            self.strain()
        return self.__gws["matter"].get_energy()

    @smooth
    @sum_tob
    def neutrino_energy(
        self,
        tob_corrected: bool = True,
        flavour: Literal["nue", "nua", "nux", "tot"] = "tot",
        **kwargs,
    ) -> aeseries:
        if flavour not in self.__gws:
            self.neutrino_strain(flavour="tot")
        return self.__gws[flavour].get_energy()

    @smooth
    @sum_tob
    def total_energy(
        self,
        tob_corrected: bool = True,
        **kwargs,
    ) -> aeseries:
        if "total" not in self.__gws:
            self.neutrino_strain(flavour="tot")
            self.strain()
        return self.__gws["total"].get_energy()

    def Deltah(
        self,
        peak: Literal["bounce", "max"] = "bounce",
        comp: Literal["h+eq", "h+pol", "hxeq", "hxpol"] = "h+eq",
        time_range: list[aerray | float] | None = None,
        tol: float = 0.05,
        distance: aerray | None = None,
        return_indices: Literal[True, False] = False,
        detrend: bool = True,
    ) -> aerray | tuple[aerray, list[int]]:
        """
        Returns the Delta h of the gravitational wave strain as defined
        in Richers et al. 2017 (https://arxiv.org/pdf/1701.02752.pdf).
        Basically the difference between the first maximum and minimum
        postbounce, the first peak that appears is not considered.
        In case the highest peak is selected the amplitude returned is
        the maxima between left and right.

        Parameters
            ----------
            peak : Literal['bounce', 'max'], optional
                peak to find, if bounce is selected the time interval is
                neglected, otherwise the most prominent in the selected
                interval will be considered by default 'bounce'
            comp : str, optional
                the strain to use, possibilities ['h+eq', 'h+pol',
                'hxeq', 'hxpol', 'all'], by default 'h+eq'
            time_range : list[aerray | float] | None, optional
                time range to considered to find the peak. If None the full
                strain is analysed, by default None
            tol : float, optional
                used by the maximum peak. If a secondary crest of valley if
                lower (in absolute value) of this percentage of the maximum
                then it is treated as no intersection with zero was found,
                by default 0.05
            distance : aerray | None, optional
                returns the value at that given distance,
                by default None
            return_indices : Literal[False], optional
                If the indices have to be returned, by default False
            detrend : bool, optional
                If the strain has to be detrended of any  memory effect before
                proceeding

            Returns
            -------
            aerray | tuple[aerray, list[int]]
                returns the value of the range strain width as an aerray. If
                the flag return_indices is set to True returns also the indices
                of the intersections
        """
        if "matter" not in self.__gws:
            self.strain()

        gws = self.__gws["matter"]
        if detrend:
            gws = gws.copy()
            gws.detrend()
        if distance is not None:
            gws.set_distance(distance)
            dimensionless = True
        else:
            dimensionless = False

        return gws.range_strain_width(
            peak=peak,
            comp=comp,
            time_range=time_range,
            tol=tol,
            dimensionless=dimensionless,
            return_indices=return_indices,
        )

    def neutrino_Deltah(
        self,
        peak: Literal["bounce", "max"] = "bounce",
        comp: Literal["h+eq", "h+pol", "hxeq", "hxpol"] = "h+eq",
        time_range: list[aerray | float] | None = None,
        tol: float = 0.05,
        distance: aerray | None = None,
        return_indices: Literal[True, False] = False,
        detrend: bool = True,
        flavour: Literal["nue", "nua", "nux", "tot"] = "tot",
    ) -> aerray | tuple[aerray, list[int]]:
        if flavour not in self.__gws:
            self.neutrino_strain(flavour="tot")

        gws = self.__gws[flavour]
        if detrend:
            gws = gws.copy()
            gws.detrend()
        if distance is not None:
            gws.set_distance(distance)
            dimensionless = True
        else:
            dimensionless = False

        return gws.range_strain_width(
            peak=peak,
            comp=comp,
            time_range=time_range,
            tol=tol,
            dimensionless=dimensionless,
            return_indices=return_indices,
        )

    def total_Deltah(
        self,
        peak: Literal["bounce", "max"] = "bounce",
        comp: Literal["h+eq", "h+pol", "hxeq", "hxpol"] = "h+eq",
        time_range: list[aerray | float] | None = None,
        tol: float = 0.05,
        distance: aerray | None = None,
        return_indices: Literal[True, False] = False,
        detrend: bool = True,
    ) -> aerray | tuple[aerray, list[int]]:
        if "total" not in self.__gws:
            self.neutrino_strain(flavour="tot")
            self.strain()

        gws = self.__gws["total"]
        if detrend:
            gws = gws.copy()
            gws.detrend()
        if distance is not None:
            gws.set_distance(distance)
            dimensionless = True
        else:
            dimensionless = False

        return gws.range_strain_width(
            peak=peak,
            comp=comp,
            time_range=time_range,
            tol=tol,
            dimensionless=dimensionless,
            return_indices=return_indices,
        )

    def peak_frequencies(
        self,
        peak: Literal["bounce", "max"] = "bounce",
        comp: Literal["h+eq", "h+pol", "hxeq", "hxpol"] = "h+eq",
        time_range: list[aerray | float] | None = None,
        tol: float = 0.05,
        normalised: bool = False,
        return_max: Literal[False] = False,
        detrend: bool = True,
    ) -> aeseries | aerray:
        """
        Computes the frequency of of the oscillation associated with the
        strain range width.

        Parameters
        ----------
        peak : Literal['bounce', 'max'], optional
            peak to find, if bounce is selected the time interval is
            neglected, otherwise the most prominent in the selected
            interval will be considered by default 'bounce'
        comp : str, optional
            the strain to use, possibilities ['h+eq', 'h+pol',
            'hxeq', 'hxpol', 'all'], by default 'h+eq'
        time_range : list[aerray | float] | None, optional
            time range to considered to find the peak. If None the full
            strain is analysed, by default None
        tol : float, optional
            used by the maximum peak. If a secondary crest of valley if
            lower (in absolute value) of this percentage of the maximum
            then it is treated as no intersection with zero was found,
            by default 0.05
        normalised : bool, optional
            the fourier transform is normalised by its maximum,
            by default False
        return_max : Literal[False], optional
            If True returns only the maximum value of the frequency. In
            the other case the full Fourier transform is returned.
            by default False
        detrend : bool, optional
                If the strain has to be detrended of any  memory effect before
                proceeding

        Returns
        -------
        aeseries | aerray
            aseseries of the Fourier transform containing the frequency
            and the absolute value of the spectrum. aerray of the maximum
            frequency of the oscillation
        """
        if "matter" not in self.__gws:
            self.strain()

        gws = self.__gws["matter"]
        if detrend:
            gws = gws.copy()
            gws.detrend()
        return gws.frequency_of_peak(
            peak=peak,
            comp=comp,
            time_range=time_range,
            normalised=normalised,
            return_max=return_max,
        )

    def neutrino_peak_frequencies(
        self,
        peak: Literal["bounce", "max"] = "bounce",
        comp: Literal["h+eq", "h+pol", "hxeq", "hxpol"] = "h+eq",
        time_range: list[aerray | float] | None = None,
        tol: float = 0.05,
        normalised: bool = False,
        return_max: Literal[False] = False,
        detrend: bool = True,
        flavour: Literal["nue", "nua", "nux", "tot"] = "tot",
    ) -> aeseries | aerray:
        if flavour not in self.__gws:
            self.neutrino_strain(flavour="tot")

        gws = self.__gws[flavour]
        if detrend:
            gws = gws.copy()
            gws.detrend()
        return gws.frequency_of_peak(
            peak=peak,
            comp=comp,
            time_range=time_range,
            normalised=normalised,
            return_max=return_max,
        )

    def total_peak_frequencies(
        self,
        peak: Literal["bounce", "max"] = "bounce",
        comp: Literal["h+eq", "h+pol", "hxeq", "hxpol"] = "h+eq",
        time_range: list[aerray | float] | None = None,
        tol: float = 0.05,
        normalised: bool = False,
        return_max: Literal[False] = False,
        detrend: bool = True,
        flavour: Literal["nue", "nua", "nux", "tot"] = "tot",
    ) -> aeseries | aerray:
        if "total" not in self.__gws:
            self.neutrino_strain(flavour="tot")
            self.strain()

        gws = self.__gws["total"]
        if detrend:
            gws = gws.copy()
            gws.detrend()
        return gws.frequency_of_peak(
            peak=peak,
            comp=comp,
            time_range=time_range,
            normalised=normalised,
            return_max=return_max,
        )

    @sum_tob
    def spectrogram(
        self,
        distance: aerray | None = None,
        window_size: aerray = aerray(10, u.ms),
        tob_corrected: bool = True,
        scale_to: Literal["magnitude", "psd"] = "magnitude",
        **kwargs,
    ) -> aeseries | list[aeseries]:
        """
        Computes the spectrograms of the GW strain(s).

        Parameters
        ----------
        distance : aerray | None, optional
            distance of the observer from the GW source, by default None
        window_size : aerray, optional
            size of the window for the STFT, by default aerray(10, u.ms)
        tob_corrected : bool, optional
            centres the time to the core bounce time, by default True
        scale_to : Literal['magnitude', 'psd'], optional
            how to scale the STFT, by default 'magnitude'

        Returns
        -------
        aeseries | list[aeseries]
            list of series containing the spectrograms of the four or single
            polarisations. Each aeseries contains:
                time: timeseries in s
                frequency: aray of the frequencies in Hz
                Zxx: magnitude
            In the 3D simulation the polarisations are ordered as:
                h_pl_e, h_pl_p, h_cr_e, h_cr_p
        """
        if "matter" not in self.__gws:
            self.strain()
        dimless = False
        if distance is not None:
            self.__gws["matter"].set_distance(distance)
            dimless = True
        if self.__dim == 1:
            print("And also no spectrogram for you :'(\nごめんなさい")
            return None
        elif self.__dim == 2:
            return (
                self.__gws["matter"]
                .get_polarisation(comp="all", dimensionless=dimless)
                .stft(window_size=window_size, scale_to=scale_to, **kwargs)
            )
        else:
            pols = self.__gws["matter"].get_polarisation(
                comp="all", dimensionless=dimless
            )
            return [
                h.stft(window_size=window_size, scale_to=scale_to, **kwargs)
                for h in pols
            ]

    @sum_tob
    def neutrino_spectrogram(
        self,
        distance: aerray | None = None,
        window_size: aerray = aerray(10, u.ms),
        tob_corrected: bool = True,
        scale_to: Literal["magnitude", "psd"] = "magnitude",
        flavour: Literal["nue", "nua", "nux", "tot"] = "tot",
        **kwargs,
    ) -> aeseries | list[aeseries]:
        if flavour not in self.__gws:
            self.neutrino_strain(flavour="tot")
        dimless = False
        if distance is not None:
            self.__gws[flavour].set_distance(distance)
            dimless = True
        if self.__dim == 1:
            print("And also no spectrogram for you :'(\nごめんなさい")
            return None
        elif self.__dim == 2:
            return (
                self.__gws[flavour]
                .get_polarisation(comp="all", dimensionless=dimless)
                .stft(window_size=window_size, scale_to=scale_to, **kwargs)
            )
        else:
            pols = self.__gws[flavour].get_polarisation(
                comp="all", dimensionless=dimless
            )
            return [
                h.stft(window_size=window_size, scale_to=scale_to, **kwargs)
                for h in pols
            ]

    @sum_tob
    def total_spectrogram(
        self,
        distance: aerray | None = None,
        window_size: aerray = aerray(10, u.ms),
        tob_corrected: bool = True,
        scale_to: Literal["magnitude", "psd"] = "magnitude",
        **kwargs,
    ) -> aeseries | list[aeseries]:
        if "total" not in self.__gws:
            self.neutrino_strain(flavour="tot")
            self.strain()
        dimless = False
        if distance is not None:
            self.__gws["total"].set_distance(distance)
            dimless = True
        if self.__dim == 1:
            print("And also no spectrogram for you :'(\nごめんなさい")
            return None
        elif self.__dim == 2:
            return (
                self.__gws["total"]
                .get_polarisation(comp="all", dimensionless=dimless)
                .stft(window_size=window_size, scale_to=scale_to, **kwargs)
            )
        else:
            pols = self.__gws["total"].get_polarisation(
                comp="all", dimensionless=dimless
            )
            return [
                h.stft(window_size=window_size, scale_to=scale_to, **kwargs)
                for h in pols
            ]

    def ASD(self, detector_name, **kwargs):
        """
        Return the theoretical ASD for the selected detector
        """
        detector_name = detector_name.lower()
        if not detector_name in interferometers_list:
            raise ValueError(
                f"Interferometer {detector_name} not available. "
                f"Must be one among {interferometers_list}"
            )

        return getattr(interferometers, detector_name).asd()

    def SNR(
        self,
        detector: str = "ligo",
        los: Literal["eq", "pol"] = "eq",
        comp: Literal["matter", "tot", "nue", "nua", "nux", "nu"] = "matter",
        distance: aerray = (10 * u.kpc),
        time_range: list[float | aerray] | None = None,
        mode: Literal["fft", "energy"] = "fft",
        snr_evolution: bool = False,
        **kwargs,
    ):
        if comp == "matter":
            self.strain()
        else:
            self.total_strain()
        if comp == "tot":
            comp = "total"
        if comp == "nu":
            comp = "tot"
        if not isinstance(distance, aerray):
            distance = distance * u.kpc
        gg = self.__gws[comp].copy()
        if time_range is not None:
            istart = np.argmax(gg.time >= time_range[0])
            iend = np.argmax(gg.time >= time_range[1])
            if iend == 0:
                iend = len(gg.time)
            gg = gg[istart:iend]
        gg.set_distance(distance)
        kwargs.setdefault("regularise", True)
        kwargs.setdefault("dt", None)
        kwargs.setdefault("n", None)
        kwargs.setdefault("pad", True)
        kwargs.setdefault("pad_value", 0)
        kwargs.setdefault("pad_length", (1 * u.s))
        kwargs.setdefault("apply_window", True)
        kwargs.setdefault(
            "window_type", "hann" if comp == "matter" else "tail"
        )
        kwargs.setdefault("detrend", comp == "matter")
        if kwargs["detrend"]:
            gg.detrend()
        gg.set_fft_config(**kwargs)
        return gg.get_SNR(
            detector=detector, los=los, mode=mode, evolution=snr_evolution
        )

    @smooth
    @sum_tob
    def modes_universal_relations(
        self,
        mode: Literal[
            "2f_torres",
            "2p1_torres",
            "2p2_torres",
            "2p3_torres",
            "2g1_torres",
            "2g3_torres",
        ],
        tob_corrected=True,
        **kwargs,
    ):
        """
        Universal relations coming from:
            Torres-Forné+18 https://arxiv.org/pdf/1902.10048
            Sotani+21
        """

        md = gws_modes_coeff[mode]
        r = self.__sim.PNS.radius(rad="avg")
        m = self.__sim.PNS.mass()
        x = (
            m.data.to(u.Msun).value ** md["mexp"]
            / r.data.to(u.km).value ** md["rexp"]
        )
        if mode == "2g3_torres":
            rhoC = self.__sim.profiles.density()
            pC = self.__sim.profiles.gas_pressure()
            x = x * pC.data[0, :].value / rhoC.data[0, :].value ** 2.5
        val = md["a"] + md["b"] * x + md["c"] * x**2 + md["d"] * x**3
        frequency = aerray(
            val, u.Hz, md["nm"], md["lb"], None, [val.min(), val.max()], False
        )
        return aeseries(frequency, time=m.time.copy())

    @smooth
    @sum_tob
    def hydro_strain(
        self,
        distance: aerray | None = None,
        tob_corrected: bool = True,
        comp: Literal["h+eq", "hxeq", "h+pol"] = "h+eq",
        **kwargs,
    ):
        return calculate_h(
            simulation=self.__sim,
            D=distance,
            THETA=kwargs.get("theta", None),
            PHI=kwargs.get("phi", None),
            comp=comp,
            pol=kwargs.get("polarisation", comp),
            **kwargs,
        )

    @smooth
    @derive
    @sum_tob
    def IMFs(
        self,
        comp: Literal["h+eq", "hxeq", "h+pol", "hxpol"] = "h+eq",
        mode: Literal["EMD", "EEMD"] = "EMD",
        min_imfs=0,
        max_imfs=10,
        start_time=-0.05,
        end_time=None,
        tob_corrected=True,
        **kwargs,
    ):
        """
        Returns the Intrinsic Mode Functions of the GWs strain.
        If mode is 'EEMD' the IMFs are calculated with the Ensemble
        Empirical Mode Decomposition, otherwise with the Hilbert-Huang
        Transform.
        If tob_corrected is False the IMFs are not corrected for the
        time of bounce.
        Returns: time, IMFs, residue
        """
        if not has_pyemd:
            raise LookupError("PyEMD is not installed")
        kwargs.setdefault("res", True)
        if self.__dim == 1:
            warnings.warn("No GWs in spherical symmetry.")
            return None, None, None
        elif self.__dim == 2:
            comp = "h+eq"
        if mode == "EEMD":
            time, IMFs, residue = get_IMFs(self.__post_path, comp)
        else:
            GWs = self.strain(comp=comp)
            if end_time is not None:
                index_end = np.argmax(GWs.time >= end_time)
            else:
                index_end = -20
            if start_time is not None:
                index_start = np.argmax(GWs.time >= start_time)
            else:
                index_start = 0
            GWs = GWs[index_start:index_end]
            emd = EMD()
            emd.emd(S=GWs.data.value, T=GWs.time.value, max_imf=max_imfs)
            time = GWs.time.value
            IMFs, residue = emd.get_imfs_and_residue()
        max_imfs = min(max_imfs, len(IMFs))
        IMFs = IMFs[min_imfs:max_imfs, :]

        time = aerray(
            time, u.s, "time", r"$t-t_\mathrm{b}$", None, [-0.005, time[-1]]
        )
        out_IMFs = []
        i = 1
        for IMF in IMFs:
            out_IMFs.append(
                aerray(
                    IMF,
                    u.cm,
                    f"IMF_{i}",
                    r"IMF$_{" + str(i) + r"}$",
                    None,
                    [-150, 150],
                    False,
                )
            )
            i += 1
        residue = aerray(
            residue, u.cm, "residue", r"Res", None, [-150, 150], False
        )
        IMFs = create_series(time, out_IMFs)
        if kwargs["res"]:
            IMFs.append(create_series(time, residue))
        return IMFs

    def instantaneous_frequency(
        self,
        IMFs=None,
        strain: Literal["h+eq", "hxeq", "h+pol", "hxpol"] = "h+eq",
        mode: Literal["EMD", "EEMD"] = "EMD",
        min_imfs=0,
        max_imfs=10,
        tob_corrected=True,
        **kwargs,
    ):
        """
        Returns the instantaneous frequency of the GWs strain.
        If mode is 'EEMD' the IMFs are calculated with the Ensemble
        Empirical Mode Decomposition, otherwise with the Hilbert-Huang
        Transform.
        If tob_corrected is False the IMFs are not corrected for the
        time of bounce.
        Returns: time, instantaneous frequency
        """
        if IMFs is None:
            IMFs = self.IMFs(
                strain=strain,
                mode=mode,
                min_imfs=min_imfs,
                max_imfs=max_imfs,
                tob_corrected=tob_corrected,
            )
        if IMFs is None:
            return None
        if not isinstance(IMFs, list):
            IMFs = [IMFs]
        ifreq = instant_freq(IMFs, **kwargs)
        freqs = []
        if len(IMFs) > 1:
            for i in range(len(IMFs)):
                freqs.append(
                    aerray(
                        ifreq[:, i],
                        u.Hz,
                        change_name(IMFs[i].data.name, "IF"),
                        change_label(IMFs[i].data.label, "IF"),
                    )
                )
        else:
            freqs = [
                aerray(
                    ifreq[:, i],
                    u.Hz,
                    change_name(IMFs[0].data.name, "IF"),
                    change_label(IMFs[0].data.label, "IF"),
                )
            ]
        return create_series(IMFs[0].time, freqs)[0]

    def instantaneous_amplitude(
        self,
        IMFs=None,
        strain: Literal["h+eq", "hxeq", "h+pol", "hxpol"] = "h+eq",
        mode: Literal["EMD", "EEMD"] = "EMD",
        min_imfs=0,
        max_imfs=10,
        tob_corrected=True,
        **kwargs,
    ):
        """
        Returns the instantaneous amplitude of the GWs strain.
        If mode is 'EEMD' the IMFs are calculated with the Ensemble
        Empirical Mode Decomposition, otherwise with the Hilbert-Huang
        Transform.
        If tob_corrected is False the IMFs are not corrected for the
        time of bounce.
        Returns: time, instantaneous amplitude
        """
        if IMFs is None:
            IMFs = self.IMFs(
                strain=strain,
                mode=mode,
                min_imfs=min_imfs,
                max_imfs=max_imfs,
                tob_corrected=tob_corrected,
            )
        if IMFs is None:
            return None
        if not isinstance(IMFs, list):
            IMFs = [IMFs]
        iampl = instant_ampl(IMFs, **kwargs)
        ampl = []
        if len(IMFs) > 1:
            for i in range(len(IMFs)):
                ampl.append(
                    aerray(
                        iampl[:, i],
                        u.Hz,
                        change_name(IMFs[i].data.name, "IA"),
                        change_label(IMFs[i].data.label, "IA"),
                    )
                )
        else:
            ampl = [
                aerray(
                    iampl[:, i],
                    u.Hz,
                    change_name(IMFs[0].data.name, "IA"),
                    change_label(IMFs[0].data.label, "IA"),
                )
            ]
        return create_series(IMFs[0].time, ampl)[0]

    def HH_spectrum(
        self,
        IMFs=None,
        strain: Literal["h+eq", "hxeq", "h+pol", "hxpol"] = "h+eq",
        mode: Literal["EMD", "EEMD"] = "EMD",
        min_imfs=0,
        max_imfs=10,
        time_bins=None,
        freq_bins=100,
        tob_corrected=True,
        **kwargs,
    ):
        """
        Returns the Hilbert-Huang spectrum of the GWs strain.
        If mode is 'EEMD' the IMFs are calculated with the Ensemble
        Empirical Mode Decomposition, otherwise with the Hilbert-Huang
        Transform.
        If tob_corrected is False the IMFs are not corrected for the
        time of bounce.
        Returns: spectrogram, frequencies, time
        """
        if IMFs is None:
            IMFs = self.IMFs(
                strain=strain,
                mode=mode,
                max_imfs=max_imfs,
                min_imfs=min_imfs,
                tob_corrected=tob_corrected,
            )[:-1]
        if IMFs is None:
            return None
        return HHT_spectra(IMFs, time_bins, freq_bins, **kwargs)
