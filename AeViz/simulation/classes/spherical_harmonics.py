from __future__ import annotations

import os
from typing import Literal

import numpy as np
import scipy.special as sp

from AeViz.units import aerray, aeseries, u
from AeViz.utils.files.file_utils import create_series, load_dataset
from AeViz.utils.files.string_utils import merge_strings


class SphericalHarmonicsData:
    def __init__(self, tob, path, fname, grid, dim, simulation, dr3):
        assert fname.endswith("spherical_harmonics_decomposition.h5"), (
            "This is not a spherical harmonics decomposition file"
        )
        self.__fname = fname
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

        self.grid = grid
        self.tob = tob
        self.__dim = dim
        self.__sim = simulation
        self.__dV = dr3

    def __get_radius(self, radius: float | aerray | str):
        if isinstance(radius, (float, aerray)):
            return np.argmax(self.grid.radius >= radius)
        subcl = None
        qt = radius
        if "." in radius:
            splits = radius.split(".")
            subcl = splits[0]
            qt = splits[1]

        kwargs = {}
        if "-" in qt:
            splits = qt.split("-")
            kw = splits[1:]
            qt = splits[0]
            for kk in kw:
                kkk = kk.split("=")
                kwargs[kkk[0]] = kkk[1]

        rr = (
            getattr(getattr(self.__sim, subcl), qt)(**kwargs)
            if subcl is not None
            else getattr(self.__sim, qt)(**kwargs)
        ).data

        if rr.ndim > 1:
            raise ValueError(f"{radius} has too many dimensions")
        return np.argmax(self.grid.radius[:, None] >= rr[None, :], axis=0)

    def __integrate(self, qt, r1, r2, mode):
        if r1 is None:
            r1 = r2
            r2 = None
        r1index = self.__get_radius(r1)
        if r2 is None:
            if isinstance(r1index, np.int_):
                return qt[r1index, :]
            else:
                itm = np.arange(qt.shape[1])
                return qt[r1index, itm]
        r2index = self.__get_radius(r2)
        nm, lb, cm, lm, lg = qt.name, qt.label, qt.cmap, qt.limits, qt.log
        if mode == "mass":
            rho = self.__sim.profiles.density()
            dV = self.__dV[:, None] * rho
        else:
            dV = self.__dV[:, None] * np.ones(qt.shape)

        mask = (self.grid.radius[:, None] >= self.grid.radius[r1index]) & (
            self.grid.radius[:, None] <= self.grid.radius[r2index]
        )
        out_t = np.nansum(np.where(mask, qt * dV, 0), axis=0) / np.nansum(
            np.where(mask, dV, 0)
        )
        out_t.set(
            name=nm,
            label=lb,
            limits=lm,
            log=lg,
            cmap=cm,
        )
        return out_t

    def amplitude_spectrum(
        self,
        l: int,
        rmin: str | aerray | float | None = None,
        rmax: str | aerray | float | None = None,
        mode: Literal["radius", "mass"] = "radius",
        normalised: bool = True,
        **kwargs,
    ):
        kwargs.setdefault("leave_lm", False)
        time = load_dataset(self.__path, self.__fname, "/time", False)
        if self.__dim == 2:
            dd = load_dataset(
                self.__path, self.__fname, "/decomposition", False
            )
            nm, lb, cm, lm, lg = dd.name, dd.label, dd.cmap, dd.limits, dd.log
            dd = np.abs(dd)
            dd.set(name=nm, label=lb, limits=lm, log=lg, cmap=cm)
        else:
            dd = load_dataset(self.__path, self.__fname, "/power_harm", False)
        sp = dd[l, :]
        if not kwargs["leave_lm"]:
            sp.set(label=sp.label.replace(r"\ell m", f"{l}"))
        if normalised:
            d0 = dd[0, :]
            nm, lb, cm, lm, lg = sp.name, sp.label, sp.cmap, sp.limits, sp.log
            sp = sp / d0
            sp.set(
                name=f"{nm}_normalised",
                label=merge_strings(
                    lb, r"$/$", d0.label.replace(r"\ell m", "0")
                ),
                limits=lm,
                log=lg,
                cmap=cm,
            )
        if sp.ndim == 1:
            return create_series(time, sp)
        if rmin is None and rmax is None:
            T, R = np.meshgrid(time, self.grid.radius)
            return aeseries(sp, time=T, radius=R)
        sp = self.__integrate(sp, rmin, rmax, mode)
        return create_series(time, sp)

    def power_spectrum(
        self,
        l: int,
        rmin: str | aerray | float | None = None,
        rmax: str | aerray | float | None = None,
        mode: Literal["radius", "mass"] = "radius",
        normalised: bool = True,
        **kwargs,
    ):
        kwargs.setdefault("leave_lm", False)
        time = load_dataset(self.__path, self.__fname, "/time", False)
        if self.__dim == 2:
            dd = load_dataset(
                self.__path, self.__fname, "/decomposition", False
            )
        else:
            dd = load_dataset(self.__path, self.__fname, "/power_harm", False)
        nm, lb, cm, lm, lg = dd.name, dd.label, dd.cmap, dd.limits, dd.log
        dd = dd**2
        dd.set(
            name=nm,
            label=merge_strings(r"$|$", lb, r"$|^2$"),
            limits=lm,
            log=lg,
            cmap=cm,
        )
        sp = dd[l, :]
        if not kwargs["leave_lm"]:
            sp.set(label=sp.label.replace(r"\ell m", f"{l}"))
        if normalised:
            d0 = dd[0, :]
            nm, lb, cm, lm, lg = sp.name, sp.label, sp.cmap, sp.limits, sp.log
            sp = sp / d0
            sp.set(
                name=f"{nm}_normalised",
                label=merge_strings(
                    lb, r"$/$", d0.label.replace(r"\ell m", "0")
                ),
                limits=lm,
                log=lg,
                cmap=cm,
            )
        if sp.ndim == 1:
            return create_series(time, sp)
        if rmin is None and rmax is None:
            T, R = np.meshgrid(time, self.grid.radius)
            return aeseries(sp, time=T, radius=R)
        sp = self.__integrate(sp, rmin, rmax, mode)
        return create_series(time, sp)

    def coefficients(
        self,
        l: int,
        m: int,
        rmin: str | aerray | float | None = None,
        rmax: str | aerray | float | None = None,
        mode: Literal["radius", "mass"] = "radius",
        normalised: bool = True,
        **kwargs,
    ):
        kwargs.setdefault("leave_lm", False)
        dd = load_dataset(self.__path, self.__fname, "/decomposition", False)
        time = load_dataset(self.__path, self.__fname, "/time", False)
        if self.__dim == 2:
            index = l
            m = 0
        else:
            index = 0
            for ll in range(l + 1):
                for mm in range(-ll, ll + 1):
                    if ll == l and mm == m:
                        index += 1
                        break
                    index += 1
            if index >= dd.shape[0]:
                raise ValueError(
                    "l out of range, maximum l decomposition available is 5"
                )
        sp = dd[index, :]
        if not kwargs["leave_lm"]:
            sp.set(label=sp.label.replace(r"\ell m", f"{l}{m}"))
        if normalised:
            d0 = dd[0, :]
            nm, lb, cm, lm, lg = sp.name, sp.label, sp.cmap, sp.limits, sp.log
            sp = sp / d0
            sp.set(
                name=f"{nm}_normalised",
                label=merge_strings(
                    lb, r"$/$", d0.label.replace(r"\ell m", "00")
                ),
                limits=lm,
                log=lg,
                cmap=cm,
            )
        if sp.ndim == 1:
            return create_series(time, sp)
        if rmin is None and rmax is None:
            T, R = np.meshgrid(time, self.grid.radius)
            return aeseries(sp, time=T, radius=R)
        sp = self.__integrate(sp, rmin, rmax, mode)
        return create_series(time, sp)

    def barcode_amplitude_spectrum(
        self,
        lmin: int = 1,
        lmax: int | None = None,
        rmin: str | aerray | float | None = None,
        rmax: str | aerray | float | None = None,
        mode: Literal["radius", "mass"] = "radius",
        normalised: bool = True,
        **kwargs,
    ):
        time = load_dataset(self.__path, self.__fname, "/time", False)
        out = []
        l = lmin
        if lmax is None:
            lmax = int((len(self.grid.theta) / 2 - 1) * 1.11)
        for l in range(lmin, lmax + 1):
            out.append(
                self.amplitude_spectrum(
                    l, rmin, rmax, mode, normalised, leave_lm=True
                ).data
            )
            if out[-1].ndim > 1:
                raise AttributeError(
                    "At least one among rmin and rmax must be not None."
                )
        out = np.stack(out, axis=0)
        ls = aerray(
            np.arange(lmin, lmax + 1),
            u.dimensionless_unscaled,
            "l",
            r"$\ell$",
            None,
            [lmin, lmax + 1],
            False,
        )
        out.set(cmap="bwr", log=True)
        return aeseries(out, l=ls, time=time.copy())

    def barcode_power_spectrum(
        self,
        lmin: int = 1,
        lmax: int | None = None,
        rmin: str | aerray | float | None = None,
        rmax: str | aerray | float | None = None,
        mode: Literal["radius", "mass"] = "radius",
        normalised: bool = True,
        **kwargs,
    ):
        time = load_dataset(self.__path, self.__fname, "/time", False)
        out = []
        l = lmin
        if lmax is None:
            lmax = int((len(self.grid.theta) / 2 - 1) * 1.11)
        for l in range(lmin, lmax + 1):
            out.append(
                self.power_spectrum(
                    l, rmin, rmax, mode, normalised, leave_lm=True
                ).data
            )
            if out[-1].ndim > 1:
                raise AttributeError(
                    "At least one among rmin and rmax must be not None."
                )
        out = np.stack(out, axis=0)
        ls = aerray(
            np.arange(lmin, lmax + 1),
            u.dimensionless_unscaled,
            "l",
            r"$\ell$",
            None,
            [lmin, lmax + 1],
            False,
        )
        out.set(cmap="bwr", log=True)
        return aeseries(out, l=ls, time=time.copy())

    def barcode_coefficients(
        self,
        lmin: int = 1,
        lmax: int | None = None,
        m: int | Literal["positive", "negative", "all"] = "positive",
        rmin: str | aerray | float | None = None,
        rmax: str | aerray | float | None = None,
        mode: Literal["radius", "mass"] = "radius",
        normalised: bool = True,
        **kwargs,
    ):
        time = load_dataset(self.__path, self.__fname, "/time", False)
        out = []
        if self.__dim == 2:
            m = 0
            if lmax is None:
                lmax = int((len(self.grid.theta) / 2 - 1) * 1.11)
        elif lmax is None:
            lmax = 5
        out = []
        for l in range(lmin, lmax + 1):
            if isinstance(m, str):
                if m == "positive":
                    for mm in range(l + 1):
                        out.append(
                            self.coefficients(
                                l,
                                mm,
                                rmin,
                                rmax,
                                mode,
                                normalised,
                                leave_lm=True,
                            ).data
                        )
                elif m == "negative":
                    for mm in range(-l, 1):
                        out.append(
                            self.coefficients(
                                l,
                                mm,
                                rmin,
                                rmax,
                                mode,
                                normalised,
                                leave_lm=True,
                            ).data
                        )
                elif m == "all":
                    for mm in range(-l, l + 1):
                        out.append(
                            self.coefficients(
                                l,
                                mm,
                                rmin,
                                rmax,
                                mode,
                                normalised,
                                leave_lm=True,
                            ).data
                        )
            else:
                out.append(
                    self.coefficients(
                        l, m, rmin, rmax, mode, normalised, leave_lm=True
                    ).data
                )
            if out[-1].ndim > 1:
                raise AttributeError(
                    "At least one among rmin and rmax must be not None."
                )

        out = np.stack(out, axis=0)
        if not isinstance(m, str):
            ls = aerray(
                np.arange(lmin, lmax),
                u.dimensionless_unscaled,
                "l",
                r"$\ell$",
                None,
                [lmin, lmax],
                False,
            )
        else:
            if m == "all":
                ls = aerray(
                    np.arange(lmin, int(sp.factorial(lmax)) + 1),
                    u.dimensionless_unscaled,
                    "l",
                    r"$\ell,m$",
                    None,
                    [lmin, sp.factorial(lmax) + 1],
                    False,
                )
            else:
                ls = aerray(
                    np.arange(lmin, int(sp.factorial(lmax) / 2) + 1),
                    u.dimensionless_unscaled,
                    "l",
                    r"$\ell, m\geq 0$"
                    if m == "positive"
                    else r"$\ell, m\leq 0$",
                    None,
                    [lmin, sp.factorial(lmax) + 1],
                    False,
                )
        out.set(cmap="bwr", log=True)
        return aeseries(out, l=ls, time=time.copy())
