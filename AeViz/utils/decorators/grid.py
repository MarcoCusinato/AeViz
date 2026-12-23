import warnings
from functools import wraps
from itertools import product

import numpy as np

from AeViz.units import aerray, aeseries, u
from AeViz.utils.files.string_utils import split_number_and_unit
from AeViz.utils.math_utils import function_average

__PROFILES = {
    "radius",
    "r",
    "theta",
    "th",
    "phi",
    "ph",
}
__CUTS = {"xy", "yx", "xz", "zx", "yz", "zy"}
__PHI_AVGS = {
    "xz_phi_avg",
    "zx_phi_avg",
    "yz_phi_avg",
    "zy_phi_avg",
}
__MASS = {"mass", "m"}

__ANG_MOM = {"pns", "shock", "pnscore", "gain", "innercore"}
## PROFILE GRID


def create_profile_series(func):
    @wraps(func)
    def wrapper(*args, **kwargs):
        data = func(*args, **kwargs)

        return aeseries(
            data,
            time=args[0].time.copy(),
            radius=args[0].r.copy(),
        )

    return wrapper


def profile_grid(func):
    @wraps(func)
    def wrapper(*args, **kwargs):
        data = func(*args, **kwargs)
        if "mesh" not in kwargs:
            kwargs["mesh"] = False
        if not kwargs["mesh"]:
            return data
        T, R = np.meshgrid(data.time, data.radius)
        return aeseries(data.data, time=T, radius=R)

    return wrapper


## 2D PLOTS


def get_grid(func):
    """
    Decorator that slices or averages the output of `func` according to the
    `plane` keyword argument.

    The first positional argument of `func` must be the simulation object.
    `func` may return one array or a list/tuple of arrays.

    plane can be
    - None (or not given): the data are returned unchanged;
    - "r", "theta", "phi": profile along that direction;
    - "xy", "xz", "yz": cut through a Cartesian plane;
    - "xz_phi_avg", "yz_phi_avg": phi average shown on that plane;
    - "mass": angular average as a function of enclosed mass;
    - a float, quantity or string such as "100 km" (3D only): map on the
      sphere at that radius;
    - a tuple (i_r, i_theta, i_phi): selection by indices, see _get_indices.
    """

    @wraps(func)
    def wrapper(*args, **kwargs):
        data = func(*args, **kwargs)
        plane = kwargs.get("plane")
        if plane is None:
            return data
        items = data if isinstance(data, (list, tuple)) else [data]
        out = [_reproject(args[0], d, plane, args) for d in items]
        return out[0] if len(out) == 1 else out

    return wrapper


def _reproject(sim, data, plane, args):
    """Return a single field `data` sliced or averaged on `plane`."""
    key = plane.casefold() if isinstance(plane, str) else None

    if key in __PROFILES:
        return _get_plane_avgs(sim, data, key)

    if key in __CUTS:
        X, Y = sim.plot_cartesian_grid(key)
        i_theta, i_phi = _get_plane_indices(sim, key)
        return aeseries(
            _plane_cut(sim.dim, data, sim.grid, i_theta, i_phi),
            **{X.name: X, Y.name: Y},
        )

    if key in __PHI_AVGS:
        X, Y = sim.plot_cartesian_grid(key)
        dphi = sim.cell.dphi(sim.ghost)[:, None, None]
        return aeseries(
            function_average(data, sim.dim, "only_phi", dphi),
            **{X.name: X, Y.name: Y},
        )

    if key in __MASS:
        # args[1] is the second positional argument of the decorated method
        mass = sim.mass_grid(args[1])
        return aeseries(sim.grid.omega_average(data), mass=mass)

    if sim.dim == 3 and key in __ANG_MOM:
        key = key.replace("pns", "PNS")
        aa = getattr(sim, key).angular_momentum
        at = aa(comp="tot")
        plane = tuple(float((aa(comp=c) / at).value) for c in ("x", "y", "z"))

    if (
        sim.dim == 3
        and isinstance(plane, tuple)
        and len(plane) == 3
        and all(isinstance(p, float) for p in plane)
    ):
        return sim.grid.project_on_plane(data, plane)

    # In 3D a lone number, quantity or string is a radius
    if sim.dim == 3 and isinstance(plane, (str, float, aerray)):
        plane = (plane, None, None)
    if isinstance(plane, tuple):
        return _get_indices(sim, data, plane)

    raise TypeError(f"plane {plane!r} not recognized")


def _get_plane_indices(sim, plane):
    """
    Get the indices associated to the plane. In particular, for 3D
    simulations, in the xz and yz planes, we need to extend the grid
    by taking the opposite slice.
    """
    ## Get the indices associated to the plane
    if type(sim).__name__ == "AeViz":
        sim = sim.loaded_data
    if sim.dim == 1:
        return None, None
    if plane in ("xy", "yx"):
        ## take the index at the equator
        return len(sim.grid.theta) // 2, None
    if sim.dim == 2:
        return None, None
    if plane in ("xz", "zx"):
        return None, len(sim.grid.phi) // 2
    if plane.casefold() in ["yz", "zy"]:
        return None, (len(sim.grid.phi)) // 4
    raise ValueError(f"Plane {plane} not recognised.")


def _plane_cut(dim, data, gr, indextheta=None, indexphi=None):
    if dim == 1:
        return gr.map_1D_to_2D(data)
    elif dim == 2:
        if indexphi == None and indextheta == None:
            return data
        elif indextheta is not None:
            return gr.map_1D_to_2D(data, 64)
    elif dim == 3:
        if indexphi is not None:
            return np.concatenate(
                [
                    np.flip(data[indexphi, :, :], axis=0),
                    data[
                        (indexphi + data.shape[0] // 2) % data.shape[0], :, :
                    ],
                ],
                axis=0,
            )
        elif indextheta is not None:
            return data[:, indextheta, :]
    else:
        raise ValueError("The simulation dimension is not supported.")


def _get_plane_avgs(sim, data, plane):
    if plane in ["radius", "r"]:
        if sim.dim == 1 or data.shape == sim.grid.radius.shape:
            return aeseries(data, radius=sim.grid.radius.copy())
        else:
            return aeseries(
                sim.grid_omega_average(data),
                radius=sim.grid.radius.copy(),
            )
    elif plane in ["theta", "th"]:
        if sim.dim == 1:
            raise TypeError("1D simulations do not have a theta plane.")
        else:
            return aeseries(
                sim.grid.theta_profile(data),
                theta=sim.grid.theta.copy(),
            )
    elif plane in ["phi", "ph"]:
        if sim.dim < 3:
            raise TypeError("1 and 2D simulations do not have phi dimension.")
        else:
            return aeseries(
                sim.grid.phi_profile(data),
                phi=sim.grid.phi.copy(),
            )


def _get_indices(sim, data, plane):
    """
    Select data by position. Data axes are ordered as (phi, theta, r), while
    `plane` is ordered as (r, theta, phi).

    Each entry of `plane` is an int, a list, a range or None (free direction).
    The returned profiles run along the first free direction (r, then theta,
    then phi); every other free direction and every list is looped over,
    giving a list of profiles.

    Examples (3D)
    - (None, 3, 5): radial profile at i_theta=3, i_phi=5
    - (1, 0, 0): 2D slice on the plane yz
    - (10, None, 5): theta profile at i_r=10, i_phi=5
    - (10, None, None): one theta profile for each phi
    - (100.0, None, None): (theta, phi) map at radius 100 (grid units)
    - (10,): (theta, phi) map at radial index 10
    """
    plane = [list(pl) if isinstance(pl, range) else pl for pl in plane]
    assert all(
        pl is None or isinstance(pl, (list, int, float)) for pl in plane
    ), "Indices must either be int, None, list, float or range."

    if sim.dim == 3 and plane:
        first = plane[0]
        if (
            isinstance(first, (aerray, str))
            or (isinstance(first, float) and not isinstance(first, int))
        ) or (len(plane) == 1 and isinstance(first, int)):
            if isinstance(first, str):
                first = split_number_and_unit(first)
            if isinstance(first, int):
                idx = first
            else:
                if first > sim.grid.radius[-1]:
                    raise ValueError(f"radius {first} is outside the grid")
                idx = np.argmax(sim.grid.radius >= first)
            return aeseries(
                data[..., idx].T,
                phi=sim.grid.plot_phi.copy(),
                # shift from colatitude to latitude, for map projections
                theta=sim.grid.plot_theta.copy() - (np.pi / 2 * u.radian),
            )

    if len(plane) > sim.dim:
        warnings.warn(
            f"Too many indices, considering only the first {sim.dim}."
        )
    plane = (plane + [None] * sim.dim)[: sim.dim]
    if sim.dim == 1:
        i = plane[0]
        if i is None:
            return aeseries(data, radius=sim.grid.radius.copy())
        if isinstance(i, list):
            return [aeseries(data[i], radius=sim.grid.radius[j]) for j in i]
        return aeseries(data[i], radius=sim.grid.radius[i])
    free = [ax for ax, p in enumerate(plane) if p is None]
    if not free:
        raise TypeError("At least one direction must be None.")
    if len(free) == 3:
        raise TypeError("Three None are not supported.")
    names = ("radius", "theta", "phi")[: sim.dim]
    coords = [sim.grid.radius, sim.grid.plot_theta, sim.grid.plot_phi]
    coords = coords[: sim.dim]
    line = free[0]
    choices = []
    for ax, p in enumerate(plane):
        if ax == line:
            choices.append([slice(None)])
        elif p is None:
            choices.append(range(len(coords[ax])))
        elif isinstance(p, list):
            choices.append(p)
        else:
            choices.append([p])

    out = [
        aeseries(data[idx[::-1]], **{names[line]: coords[line].copy()})
        for idx in product(*choices)
    ]
    return out[0] if len(out) == 1 else out


## RADIUS IN 2D PLOTS


def get_radius(func):
    """
    Returns an aeseries with the 2D slice of the selected radius.
    """

    @wraps(func)
    def wrapper(*args, **kwargs):
        data = func(*args, **kwargs)
        if "plot" not in kwargs:
            return data
        if kwargs["rad"] != "full":
            return data
        if isinstance(kwargs["time"], str):
            time = args[0].time(kwargs["time"])
        else:
            time = kwargs["time"]
        radius_index = np.argmax(data[0].time >= time)
        rad = args[0].ghost.remove_ghost_cells_radii(
            data[0].data[..., radius_index], args[0].dim, **data[1]
        )
        if args[0].dim == 2:
            if kwargs["plane"].casefold() == "xy":
                theta = np.linspace(0, 2 * np.pi, 64, True) * u.radian
                rad = rad[len(rad) // 2]
            else:
                theta = args[0].cell.theta(args[0].ghost)
            rad_x = np.sin(theta) * rad
            rad_y = np.cos(theta) * rad
        elif args[0].dim == 3:
            if kwargs["plane"].casefold() == "xy":
                rad = rad[:, rad.shape[1] // 2]
                phi = args[0].cell.phi(args[0].ghost)
                rad_x = np.cos(phi) * rad
                rad_y = np.sin(phi) * rad
            elif kwargs["plane"].casefold() == "xz":
                index_phi_1 = rad.shape[0] // 2
                index_phi_2 = (index_phi_1 + rad.shape[0] // 2) % rad.shape[0]
                theta = args[0].cell.theta(args[0].ghost)
                theta = np.concatenate((theta, theta + np.pi * u.radian))
                rad = np.concatenate(
                    (np.flip(rad[index_phi_1, :]), rad[index_phi_2, :])
                )
                rad_x = np.sin(theta) * rad
                rad_y = np.cos(theta) * rad
            elif kwargs["plane"].casefold() == "yz":
                index_phi_1 = rad.shape[0] // 4
                index_phi_2 = (index_phi_1 + rad.shape[0] // 2) % rad.shape[0]
                theta = args[0].cell.theta(args[0].ghost)
                theta = np.concatenate((theta, theta + np.pi * u.radian))
                rad = np.concatenate(
                    (np.flip(rad[index_phi_1, :]), rad[index_phi_2, :])
                )
                rad_x = np.sin(theta) * rad
                rad_y = np.cos(theta) * rad
            elif kwargs["plane"].casefold() == "xz_phi_avg":
                theta = args[0].cell.theta(args[0].ghost)
                rad = np.mean(rad, axis=0)
                rad_x = np.sin(theta) * rad
                rad_y = np.cos(theta) * rad
        return aeseries(rad_y, X=rad_x)

    return wrapper
