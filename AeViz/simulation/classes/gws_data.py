from __future__ import annotations

import os
from typing import Literal

import numpy as np

from AeViz.simulation.classes.pns_data import PNSData
from AeViz.units import aerray, aeseries, u
from AeViz.utils.decorators.simulation import derive, smooth, sum_tob
from AeViz.utils.files.file_utils import (
    find_column_changing_line,
    load_asd,
    load_file,
)
from AeViz.utils.physics.GW_utils import GW_strain, gws_modes_coeff


class GWsData:
    def __init__(
        self,
        path: str,
        postprocessing_path: str,
        tob: aerray,
        dim: int,
        pns: PNSData,
    ):
        self.__fname = "grw.dat"
        self.__post_fname = "GWs_postprocessing.h5"
        self.tob = tob
        self.__path = path
        self.__dim = dim
        self.__pns = pns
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

        self.__pp = not self.__full_pppath is None
        self.__gws = None
        self.__gwsdata = load_file(self.__path, self.__fname)[:-50, :]
        self.__gws_param = {
            "col_change": find_column_changing_line(self.__path, self.__fname),
            "lower_refinement": False,
            "zero_correction": True,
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
            self.__gws is None
            or low_ref != lower_refinement
            or ze_corr != zero_correction
            or col != ccol
        ):
            ## get the data, to avoid spikes at the end we neglect the last points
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
                column_change = None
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
            self.__gws = GW_strain(
                self.dim,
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
                distance *= self.__gws.hple.unit
            self.__gws.set_distance(distance)
            return self.__gws.get_polarisation(kwargs["comp"], True)
        else:
            return self.__gws.get_polarisation(kwargs["comp"], False)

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
        if self.__gws is None:
            self.strain()
        kwargs["apply_window"] = window_type is not None
        kwargs["window_type"] = window_type

        self.__gws.set_fft_config(**kwargs)
        if "eq" in comp:
            los = "eq"
        else:
            los = "pol"
        if time_range:
            istart = np.argmax(self.__gws.time >= time_range[0])
            istop = np.argmax(self.__gws.time >= time_range[1])
            return self.__gws[istart:istop].get_dEdf(los=los)
        return self.__gws.get_dEdf(los=los)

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

        if self.__gws is None:
            self.strain()
        self.__gws.set_distance(distance)
        kwargs["apply_window"] = window_type is not None
        kwargs["window_type"] = window_type

        self.__gws.set_fft_config(**kwargs)
        if "eq" in comp:
            los = "eq"
        else:
            los = "pol"
        if time_range:
            istart = np.argmax(self.__gws.time >= time_range[0])
            istop = np.argmax(self.__gws.time >= time_range[1])
            return self.__gws[istart:istop].get_characteristic_strain(
                los=los, mode=type, divide_by_frequency=divide_by_frequency
            )
        return self.__gws.get_characteristic_strain(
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
        if self.__gws is None:
            self.strain()
        return self.__gws.get_luminosity()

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
        if self.__gws is None:
            self.strain()
        return self.__gws.get_energy()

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
        if self.__gws is None:
            self.strain()

        gws = self._Simulation__gws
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
        if self.__gws is None:
            self.strain()

        gws = self.__gws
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
        if self.__gws is None:
            self.strain()
        dimless = False
        if distance is not None:
            self.__gws.set_distance(distance)
            dimless = True
        if self.__dim == 1:
            print("And also no spectrogram for you :'(\nごめんなさい")
            return None
        elif self.__dim == 2:
            return self.__gws.get_polarisation(
                comp="all", dimensionless=dimless
            ).stft(window_size=window_size, scale_to=scale_to, **kwargs)
        else:
            pols = self.__gws.get_polarisation(
                comp="all", dimensionless=dimless
            )
            return [
                h.stft(window_size=window_size, scale_to=scale_to, **kwargs)
                for h in pols
            ]

    def ASD(self, detector, **kwargs):
        """
        Return the theoretical ASD for the selected detector
        """
        return load_asd(self.utils_path, detector)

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
        r = self.__pns.radius(rad="avg")
        m = self.__pns.mass()
        x = (
            m.data.to(u.Msun).value ** md["mexp"]
            / r.data.to(u.km).value ** md["rexp"]
        )
        if mode == "2g3_torres":
            rhoC = self.__profiles.density()
            pC = self.__profiles.gas_pressure()
            x = x * pC.data[0, :].value / rhoC.data[0, :].value ** 2.5
        val = md["a"] + md["b"] * x + md["c"] * x**2 + md["d"] * x**3
        frequency = aerray(
            val, u.Hz, md["nm"], md["lb"], None, [val.min(), val.max()], False
        )
        return aeseries(frequency, time=m.time.copy())
