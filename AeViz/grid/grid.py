from copy import copy

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from AeViz.units import aerray, aeseries, u
from AeViz.utils.files.string_utils import apply_symbol, merge_strings
from AeViz.utils.math_utils import IDL_derivative


class grid:
    """
    Class to compute a cartesian grid from spherical coordinates.
    BEWARE: is also possible to obtain a finer (o larger) grid and then
    interpolate the desired quantity to it, HOWEVER, it works only for
    1D and 2D cases.
    parameters:
        dim: (int) simulation dimension, MUST be in (1, 2, 3)
        radius: (float, numpy array) radius of the spherical simulation
        theta: (float, numpy array) polar angle
        phi: (float, numpy array) azimutal angle
    """

    def __init__(self, dim, radius, theta=None, phi=None):
        assert dim in (1, 2, 3), "Supernova simulation MUST be 1, 2 or 3D."
        if dim in (2, 3) and theta is None:
            raise TypeError(
                "Theta angle MUST not be None in 2D or 3D simulations."
            )
        if dim == 3 and phi is None:
            raise TypeError("Phi angle MUST not be None in 3D simulations.")
        self.dim = dim
        self.radius = radius
        self.theta = theta
        self.phi = phi
        self.plot_radius = (
            np.linspace(
                0, self.radius.value[-1], len(self.radius), endpoint=True
            )
            * self.radius.unit
        )
        self.plot_theta = (
            np.linspace(0, np.pi, len(self.theta), endpoint=True) * u.radian
            if self.dim > 1
            else np.linspace(0, np.pi, 64, endpoint=True) * u.radian
        )
        self.plot_phi = (
            np.linspace(0, 2 * np.pi, len(self.phi), endpoint=True) * u.radian
            if self.dim > 2
            else np.linspace(0, 2 * np.pi, 64, endpoint=True) * u.radian
        )
        self.__cart_grid = None
        self.__cell = None
        self.__ghost = None

    @property
    def shape(self):
        s = (len(self.radius),)
        if self.dim > 1:
            s = (len(self.theta),) + s
        if self.dim > 2:
            s = (len(self.phi),) + s
        return s

    @classmethod
    def from_cell(cls, cl, gh):
        gr = cls(
            cl.dim,
            cl.radius(gh),
            cl.theta(gh) if cl.dim > 1 else None,
            cl.phi(gh) if cl.dim > 2 else None,
        )
        gr.__cell = cl
        gr.__ghost = copy(gh)
        return gr

    def _metric(self):
        if self.__cell is None:
            raise TypeError(
                "Grid built from raw coordinates. No cell support."
            )
        return self.__cell

    def cartesian_grid(self):
        """
        Returns grid-like arrays (similar to the ones returned by
        mehgrid).
        Returns  1, 2 or 3 arrays depending on the simulation dimension.
        """
        if self.__cart_grid is not None:
            return self.__cart_grid
        if self.dim == 1:
            self.__cart_grid = self.__1D_cartesian_grid().value
        elif self.dim == 2:
            X, Y = self.__2D_cartesian_grid()
            self.__cart_grid = np.array([X.value, Y.value])
        else:
            X, Y, Z = self.__3D_cartesian_grid()
            self.__cart_grid = np.array([X.value, Y.value, Z.value])
        return self.__cart_grid

    def spherical_to_cartesian(
        self, r=None, th=None, ph=None, add_front=0, add_back=0
    ):
        """
        Returns the cartesian components of the input array.
        input:
            r: (numpy array) radial component
            th: (numpy array) polar component
            ph: (numpy array) azimutal component
            add_front: (int) number of axis to add in front of the array
            add_back: (int) number of axis to add in back of the array
        """
        if self.dim == 1:
            return r
        if self.dim == 2:
            return self.__2D_spherical_to_cartesian(
                r, th, ph, add_front, add_back
            )
        return self.__3D_spherical_to_cartesian(r, th, ph, add_front, add_back)

    def cartesian_to_spherical(self, x=None, y=None, z=None):
        if self.dim == 1:
            return x
        if self.dim == 2:
            return self.__2D_cartesian_to_spherical(x, y, z)
        return self.__3D_cartesian_to_spherical(x, y, z)

    def plot_cartesian_grid(self, plane):
        """
        Returns a 2D cartesian grid for plotting.
        """
        if self.dim == 1:
            return self.__2D_cartesian_plot_grid_1D(plane)
        elif self.dim == 2:
            return self.__2D_cartesian_plot_grid_2D(plane)
        else:
            return self.__2D_cartesian_plot_grid_3D(plane)

    def map_1D_to_2D(self, quantity):
        """
        Maps a 1D quantity to a 2D grid.
        """
        if self.dim == 1:
            return np.tile(quantity, (len(self.plot_theta), 1))
        elif self.dim == 2:
            quantity = quantity[quantity.shape[0] // 2, :]
            return np.tile(quantity, (len(self.plot_phi), 1))
        else:
            raise TypeError(
                "Your simulation is 3D, you are not supposed to \
                            be here."
            )

    def gradient(self, quantity, stack=False):
        assert quantity.ndim == self.dim, "Dimension misatch."
        gradient = []
        gradient.append(IDL_derivative(self.radius, quantity, "radius"))
        if self.dim > 1:
            gradient.append(
                1 / self.radius * IDL_derivative(self.theta, quantity, "theta")
            )
        if self.dim > 2:
            gradient.append(
                1
                / (self.radius * np.sin(self.theta)[None, :, None])
                * IDL_derivative(self.phi, quantity, "phi")
            )
        if isinstance(quantity, aerray):
            symb = [r"$r$", r"$\theta$", r"$\phi$"]
            for i in range(len(gradient)):
                gradient[i].set(
                    name=f"gradient_{quantity.name}_{symb[i]}",
                    label=merge_strings(
                        r"$\nabla$",
                        quantity.label,
                        r"$\cdot$",
                        apply_symbol(symb[i], r"\hat"),
                    ),
                    log=quantity.log,
                    limits=quantity.limits,
                    cmap=quantity.cmap,
                )
        elif isinstance(gradient[0], aerray):
            gradient = [gg.value for gg in gradient]
        if len(gradient) == 1:
            return gradient[0]
        if stack:
            return np.stack(gradient, axis=-1)
        else:
            return gradient

    def divergence(self, quantity):
        components = self.__vector_components(quantity)
        if isinstance(quantity, aerray) or isinstance(quantity[0], aerray):
            isaerray = True
            if isinstance(quantity, aerray):
                qt = quantity
            else:
                qt = quantity[0]
            name = f"divergence_{qt.name}"
            label = merge_strings(r"$\nabla\cdot$", qt.label.replace("_r", ""))
            limits = qt.limits
            cmap = qt.cmap
            log = qt.log
        else:
            isaerray = False

        div = (
            1
            / self.radius**2
            * IDL_derivative(
                self.radius, components[0] * self.radius**2, "radius"
            )
        )
        if self.dim > 1:
            st = np.sin(self.theta)
            if self.dim == 2:
                st = st[:, None]
            else:
                st = st[None, :, None]
            div += (
                1
                / (self.radius * st)
                * IDL_derivative(self.theta, components[1] * st, "theta")
            )
        if self.dim > 2:
            div += (
                1
                / (self.radius * st)
                * IDL_derivative(self.phi, components[2], "phi")
            )
        if isaerray:
            div.set(name=name, label=label, limits=limits, cmap=cmap, log=log)
        elif isinstance(div, aerray):
            div = div.value
        return div

    def curl(self, quantity, stack=False):
        if self.dim == 1:
            if isinstance(quantity, aerray):
                return (
                    np.zeros(len(quantity)) * quantity.unit / self.radius.unit
                )
            else:
                return np.zeros(len(quantity))
        components = self.__vector_components(quantity)
        if isinstance(quantity, aerray) or isinstance(quantity[0], aerray):
            isaerray = True
            if isinstance(quantity, aerray):
                qt = quantity
            else:
                qt = quantity[0]
            name = f"curl_{qt.name}"
            label = merge_strings(
                r"$(\nabla\times$",
                qt.label.replace("_r", "") if qt.label is not None else "",
                r"$)$",
            )
            limits = qt.limits
            cmap = qt.cmap
            log = qt.log
        else:
            isaerray = False

        st = np.sin(self.theta)
        if self.dim == 2:
            st = st[:, None]
        else:
            st = st[None, :, None]
        crl = [
            1
            / (self.radius * st)
            * (IDL_derivative(self.theta, components[2] * st, "theta")),
            -1
            / self.radius
            * IDL_derivative(
                self.radius, components[2] * self.radius, "radius"
            ),
            1
            / self.radius
            * (
                IDL_derivative(
                    self.radius, components[1] * self.radius, "radius"
                )
                - IDL_derivative(self.theta, components[0], "theta")
            ),
        ]
        if self.dim > 2:
            crl[0] -= (
                1
                / (self.radius * st)
                * IDL_derivative(self.phi, components[1], "phi")
            )
            crl[1] += (
                1
                / (self.radius * st)
                * IDL_derivative(self.phi, components[0], "phi")
            )
        if isaerray:
            symb = [r"$r$", r"$\theta$", r"$\phi$"]
            for i in range(len(crl)):
                crl[i].set(
                    name=f"{name}_{symb[i]}",
                    limits=limits,
                    cmap=cmap,
                    log=log,
                    label=merge_strings(label, apply_symbol(symb[i], r"\hat")),
                )
        elif isinstance(crl[0], aerray):
            crl = [cr.value for cr in crl]
        if stack:
            return np.stack(crl, axis=-1)
        return crl

    def volume_average(self, quantity, mask=None):
        dV = self._metric().dVolume_integration(self.__ghost)
        if mask:
            mask = mask & np.isfinite(quantity)
        else:
            mask = np.isfinite(quantity)
        av = np.sum(quantity[mask] * dV[mask]) / np.sum(dV[mask])
        if isinstance(quantity, aerray):
            av.set(
                name=merge_strings(quantity.name, "_vol_avg"),
                label=merge_strings(
                    r"$\langle $", quantity.label, r"$\rangle_V$"
                ),
                cmap=quantity.cmap,
                log=quantity.log,
                limits=quantity.limits,
            )
        elif isinstance(av, aerray):
            av = av.value
        return av

    def omega_average(self, quantity):
        if self.dim < 2:
            return quantity
        dOmega = self._metric().dOmega(self.__ghost)
        dOmega = dOmega[..., None]
        mask = np.isfinite(quantity)
        if np.all(mask):
            av = np.nansum(
                quantity * dOmega, axis=tuple(range(self.dim - 1))
            ) / np.sum(dOmega)
        else:
            av = np.nansum(
                quantity * dOmega * mask, axis=tuple(range(self.dim - 1))
            ) / np.sum(dOmega * mask, axis=tuple(range(self.dim - 1)))
        if isinstance(quantity, aerray):
            av.set(
                name=merge_strings(quantity.name, "_ang_avg"),
                label=merge_strings(
                    r"$\langle $", quantity.label, r"$\rangle_\Omega$"
                ),
                log=quantity.log,
                cmap=quantity.cmap,
                limits=quantity.limits,
            )
        elif isinstance(av, aerray):
            av = av.value
        return av

    def phi_average(self, quantity):
        if self.dim < 3:
            raise ValueError("Only available in 3D.")
        mask = np.isfinite(quantity)
        dV = self._metric().dVolume_integration(self.__ghost)
        av = np.nansum(quantity * mask * dV, axis=0) / np.nansum(
            dV * mask, axis=0
        )
        if isinstance(quantity, aerray):
            av.set(
                name=merge_strings(quantity.name, "_avg_phi"),
                label=merge_strings(
                    r"$\langle $", quantity.label, r"$\rangle_\phi$"
                ),
                log=quantity.log,
                limits=quantity.limits,
                cmap=quantity.cmap,
            )
        elif isinstance(av, aerray):
            av = av.value
        return av

    def phi_profile(self, quantity):
        if self.dim < 2:
            raise ValueError("Only available for multi D.")
        if self.dim == 2:
            axes = (-1,)
        else:
            axes = (1, 2)
        mask = np.isfinite(quantity)
        dV = self._metric().dVolume_integration(self.__ghost)
        av = np.nansum(quantity * mask * dV, axis=axes) / np.nansum(
            dV * mask, axis=axes
        )
        if isinstance(quantity, aerray):
            av.set(
                name=merge_strings(quantity.name, "_avg_r_phi"),
                label=merge_strings(
                    r"$\langle $", quantity.label, r"$\rangle_{r,\phi}$"
                ),
                log=quantity.log,
                limits=quantity.limits,
                cmap=quantity.cmap,
            )
        elif isinstance(av, aerray):
            av = av.value
        return av

    def theta_profile(self, quantity):
        if self.dim < 2:
            raise ValueError("Only available for multi D.")
        if self.dim == 2:
            axes = (-1,)
        else:
            axes = (0, 2)
        mask = np.isfinite(quantity)
        dV = self._metric().dVolume_integration(self.__ghost)
        av = np.nansum(quantity * mask * dV, axis=axes) / np.nansum(
            dV * mask, axis=axes
        )
        if isinstance(quantity, aerray):
            av.set(
                name=merge_strings(quantity.name, "_avg_r_theta"),
                label=merge_strings(
                    r"$\langle $", quantity.label, r"$\rangle_{r,\theta}$"
                ),
                log=quantity.log,
                limits=quantity.limits,
                cmap=quantity.cmap,
            )
        elif isinstance(av, aerray):
            av = av.value
        return av

    def radii_angular_average(self, quantity):
        if self.dim == 1:
            return quantity
        dOmega = self._metric().dOmega(self.__ghost)
        mask = np.isnan(quantity)
        av = np.nansum(quantity * dOmega) / (dOmega[~mask]).sum()
        if isinstance(quantity, aerray):
            av.set(
                name=merge_strings(quantity.name, "_ang_avg"),
                label=merge_strings(
                    r"$\langle $", quantity.label, r"$\rangle_\Omega$"
                ),
                log=quantity.log,
                limits=quantity.limits,
                cmap=quantity.cmap,
            )
        elif isinstance(av, aerray):
            av = av.value
        return av

    def project(self, quantity, axis):
        def axis_vector(axis):
            cart_axis = {
                "x": (1.0, 0.0, 0.0),
                "y": (0.0, 1.0, 0.0),
                "z": (0.0, 0.0, 1.0),
            }
            if isinstance(axis, str):
                if axis.lower() not in cart_axis:
                    raise ValueError(
                        f"Axis '{axis}' not valid, use 'x', 'y', 'z' "
                        "or a tuple (nx, ny, nz)."
                    )
                return np.array(cart_axis[axis.lower()])
            n = np.asarray(axis, dtype=float)
            if n.shape != (3,):
                raise ValueError(
                    "A tuple axis must have 3 cartesian components."
                )
            norm = np.linalg.norm(n)
            if norm == 0:
                raise ValueError("The axis vector cannot be null.")
            return n / norm

        if self.dim == 1:
            return quantity
        n = axis_vector(axis)
        components = self.__vector_components(quantity)
        ccart = self.spherical_to_cartesian(
            components[0], components[1], components[2]
        )
        proj = n[0] * ccart[0] + n[1] * ccart[1] + n[2] * ccart[2]
        if isinstance(components[0], aerray):
            tag = axis.lower() if isinstance(axis, str) else "n"
            proj.set(
                name=f"{components[0].name}_proj_{tag}",
                label=merge_strings(
                    components[0].label.replace("_r", "")
                    if components[0].label is not None
                    else "",
                    r"$\cdot$",
                    apply_symbol(f"${tag}$", r"\hat"),
                ),
                limits=components[0].limits,
                cmap=components[0].cmap,
                log=True,
            )
        elif isinstance(proj, aerray):
            proj = proj.value
        return proj

    def project_on_plane(self, quantity, axis):
        if self.dim != 3:
            raise ValueError(
                "Impossible to project on to a plane in less than 3D"
            )
        normal = np.asarray(axis, dtype=float)
        if normal.shape != (3,) or not np.linalg.norm(normal) > 0:
            raise ValueError("The axis needs to be a non-zero 3D vector.")
        normal = normal / np.linalg.norm(normal)
        n0 = np.array([1.0, 0, 0] if abs(normal[0]) < 0.9 else [0, 1.0, 0])
        e1 = n0 - (n0 @ normal) * normal
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(normal, e1)

        # Data coordinates
        r = self.plot_radius.value
        theta = self.plot_theta.value
        phi = self.plot_phi.value

        direction = np.cos(phi)[:, None] * e1 + np.sin(phi)[:, None] * e2

        # Angles depend only on alpha, and the radius is exactly plot_radius
        theta_q = np.arccos(np.clip(direction[:, 2], -1, 1))
        phi_q = np.arctan2(direction[:, 1], direction[:, 0])
        phi_q = phi[0] + np.mod(phi_q - phi[0], 2 * np.pi)

        points = np.stack(
            np.broadcast_arrays(
                phi_q[:, None], theta_q[:, None], np.log10(r)[None, :]
            ),
            axis=-1,
        )

        # One ghost cell on each side of phi and theta, allocated only once
        nph, nth, nr = quantity.shape
        data = np.empty((nph + 2, nth + 2, nr))
        data[1:-1, 1:-1] = quantity.value
        # across the poles: same theta ring, phi + pi
        for ghost, edge in ((0, 0), (-1, -1)):
            data[1:-1, ghost] = np.roll(
                quantity.value[:, edge], nph // 2, axis=0
            )
        data[0], data[-1] = data[-2], data[1]  # periodic in phi
        theta = np.concatenate([[-theta[0]], theta, [2 * np.pi - theta[-1]]])
        phi = np.concatenate(
            [[phi[-1] - 2 * np.pi], phi, [phi[0] + 2 * np.pi]]
        )

        interp = RegularGridInterpolator(
            (phi, theta, np.log10(r)),
            data,
            bounds_error=False,
            fill_value=np.nan,
        )
        out_data = aerray(
            interp(points),
            quantity.unit,
            quantity.name,
            quantity.label,
            quantity.cmap,
            quantity.limits,
            quantity.log,
        )
        X, Y = self.__2D_cartesian_plot_grid_3D("xy")
        X.set(name="e1", label="$e_1$")
        Y.set(name="e2", label="$e_2$")
        return aeseries(out_data, e1=X, e2=Y)

    def __1D_cartesian_grid(self):
        return self.radius

    def __2D_cartesian_plot_grid_1D(self, plane="xz"):
        X = (
            self.plot_radius[None, :] * np.sin(self.plot_phi)[:, None]
            if plane in ["xy", "yx"]
            else self.plot_radius[None, :] * np.sin(self.plot_theta)[:, None]
        )
        Y = (
            self.plot_radius[None, :] * np.cos(self.plot_phi)[:, None]
            if plane in ["xy", "yx"]
            else self.plot_radius[None, :] * np.cos(self.plot_theta)[:, None]
        )
        X.set(name="X", label=r"$X$", log=False, limits=[-1.5e7, 1.5e7])
        Y.set(name="Y", label=r"$Y$", log=False, limits=[-1.5e7, 1.5e7])
        return X, Y

    def __2D_cartesian_plot_grid_2D(self, plane):
        X = (
            self.plot_radius[None, :] * np.sin(self.plot_phi)[:, None]
            if plane in ["xy", "yx"]
            else self.plot_radius[None, :] * np.sin(self.plot_theta)[:, None]
        )
        Y = (
            self.plot_radius[None, :] * np.cos(self.plot_phi)[:, None]
            if plane in ["xy", "yx"]
            else self.plot_radius[None, :] * np.cos(self.plot_theta)[:, None]
        )
        X.set(
            name="X",
            label=r"$X$",
            log=False,
            limits=[-1.5e7, 1.5e7] if plane in ["xy", "yx"] else [0, 1.5e7],
        )
        Y.set(
            name="Y" if plane in ["xy", "yx"] else "Z",
            label=r"$Y$" if plane in ["xy", "yx"] else r"$Z$",
            log=False,
            limits=[-1.5e7, 1.5e7],
        )
        return X, Y

    def __2D_cartesian_plot_grid_3D(self, plane):
        if plane in ["xy", "yx"]:
            X = (
                self.plot_radius[None, :]
                * np.sin(self.__theta_plot[len(self.__theta_plot) // 2])
                * np.cos(self.plot_phi)[:, None]
            )
            Y = (
                self.plot_radius[None, :]
                * np.sin(self.__theta_plot[len(self.__theta_plot) // 2])
                * np.sin(self.plot_phi)[:, None]
            )
            X.set(name="X", label=r"$X$", log=False, limits=[-1.5e7, 1.5e7])
            Y.set(name="Y", label=r"$Y$", log=False, limits=[-1.5e7, 1.5e7])
        elif plane in ["xz", "zx"]:
            theta = np.concatenate(
                [self.__theta_plot, self.__theta_plot + (np.pi * u.radian)]
            )
            X = self.plot_radius[None, :] * np.sin(theta)[:, None]
            Y = self.plot_radius[None, :] * np.cos(theta)[:, None]
            X.set(name="X", label=r"$X$", log=False, limits=[-1.5e7, 1.5e7])
            Y.set(name="Z", label=r"$Z$", log=False, limits=[-1.5e7, 1.5e7])
        elif plane in ["yz", "zy"]:
            theta = np.concatenate(
                [self.__theta_plot, self.__theta_plot + (np.pi * u.radian)]
            )
            X = self.plot_radius[None, :] * np.sin(theta)[:, None]
            Y = self.plot_radius[None, :] * np.cos(theta)[:, None]
            X.set(name="Y", label=r"$Y$", log=False, limits=[-1.5e7, 1.5e7])
            Y.set(name="Z", label=r"$Z$", log=False, limits=[-1.5e7, 1.5e7])
        elif plane in ["xz_phi_avg", "zx_phi_avg", "yz_phi_avg", "zy_phi_avg"]:
            X = self.plot_radius[None, :] * np.sin(self.__theta_plot)[:, None]
            Y = self.plot_radius[None, :] * np.cos(self.__theta_plot)[:, None]
            X.set(name="X", label=r"$X$", log=False, limits=[0, 1.5e7])
            Y.set(name="Z", label=r"$Z$", log=False, limits=[-1.5e7, 1.5e7])
        else:
            raise TypeError(f"Plane {plane} not available.")
        return X, Y

    def __2D_cartesian_grid(self):
        X = self.radius[None, :] * np.sin(self.theta)[:, None]
        Y = self.radius[None, :] * np.cos(self.theta)[:, None]

        X.set(name="X", label=r"$X$", log=False, limits=[0, 1.5e7])
        Y.set(name="Z", label=r"$Z$", log=False, limits=[-1.5e7, 1.5e7])
        return X, Y

    def __3D_cartesian_grid(self):
        X = (
            self.radius[None, None, :]
            * np.sin(self.theta)[None, :, None]
            * np.cos(self.phi)[:, None, None]
        )
        Y = (
            self.radius[None, None, :]
            * np.sin(self.theta)[None, :, None]
            * np.sin(self.phi)[:, None, None]
        )
        Z = (
            self.radius[None, None, :]
            * np.cos(self.theta)[None, :, None]
            * np.ones(self.phi.shape)[:, None, None]
        )
        X.set(name="X", label=r"$X$", log=False, limits=[-1.5e7, 1.5e7])
        Y.set(name="Y", label=r"$Y$", log=False, limits=[-1.5e7, 1.5e7])
        Z.set(name="Z", label=r"$Z$", log=False, limits=[-1.5e7, 1.5e7])
        return X, Y, Z

    def __2D_spherical_to_cartesian(self, r, th, ph, add_front, add_back):
        sint = np.sin(self.theta)[:, None]
        cost = np.cos(self.theta)[:, None]
        for i in range(add_front):
            cost = cost[None, ...]
            sint = sint[None, ...]
        for i in range(add_back):
            cost = cost[..., None]
            sint = sint[..., None]
        X = r * sint + th * cost
        Z = r * cost - th * sint
        if ph is None:
            return X, Z
        Y = ph * sint
        return X, Y, Z

    def __3D_spherical_to_cartesian(self, r, th, ph, add_front, add_back):
        sint = np.sin(self.theta)[None, :, None]
        cost = np.cos(self.theta)[None, :, None]
        sinp = np.sin(self.phi)[:, None, None]
        cosp = np.cos(self.phi)[:, None, None]

        for i in range(add_front):
            cost = cost[None, ...]
            sint = sint[None, ...]
            cosp = cosp[None, ...]
            sinp = sinp[None, ...]
        for i in range(add_back):
            cost = cost[..., None]
            sint = sint[..., None]
            cosp = cosp[..., None]
            sinp = sinp[..., None]

        X = r * sint * cosp + th * cost * cosp - ph * sinp
        Y = r * sint * sinp + th * cost * sinp + ph * cosp
        Z = r * cost - th * sint
        return X, Y, Z

    def __2D_cartesian_to_spherical(self, x, y, z):
        st = np.sin(self.theta)[:, None]
        ct = np.cos(self.theta)[:, None]
        R = x * st + z * ct
        TH = x * ct - z * st
        if y is not None:
            PH = y / st
            return R, TH, PH
        return R, TH

    def __3D_cartesian_to_spherical(self, x, y, z):
        st = np.sin(self.theta)[None, :, None]
        ct = np.cos(self.theta)[None, :, None]
        sp = np.sin(self.phi)[:, None, None]
        cp = np.cos(self.phi)[:, None, None]
        R = x * st * cp + y * st * sp + z * ct
        TH = x * ct * cp + y * ct * sp - z * st
        PH = -x * sp + y * cp
        return R, TH, PH

    def __vector_components(self, quantity):
        """List of components from a list/tuple or an array with components
        on the last axis. Checks count and shape against the grid."""
        if isinstance(quantity, (list, tuple)):
            comps = list(quantity)
        else:
            if quantity.ndim != self.dim + 1 and self.dim > 1:
                raise ValueError("Dimension mismatch")
            if self.dim == 1:
                if not isinstance(quantity, list):
                    comps = [quantity]
                else:
                    comps = quantity
            else:
                if quantity.shape[-1] != 3:
                    raise ValueError(
                        f"Expected at 3 components, got {quantity.shape[-1]}."
                    )
                comps = [quantity[..., i] for i in range(3)]
        for c in comps:
            if c.shape != self.shape:
                raise ValueError(
                    f"Component shape {c.shape} does not match the "
                    f"grid {self.shape}. Was it trimmed with the "
                    "same ghost cells?"
                )
        return comps
