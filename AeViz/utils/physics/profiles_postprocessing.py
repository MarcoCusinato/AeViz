from __future__ import annotations

import numpy as np

from AeViz.simulation import Simulation
from AeViz.units import aerray, u
from AeViz.units.constants import constants as c
from AeViz.utils.files.string_utils import merge_strings
from AeViz.utils.math_utils import IDL_derivative, dot, project_along


def declare_profiles_dictionary(dim: int, magdim: int) -> dict:
    """
    _summary_

    Parameters
    ----------
    dim : int
        _description_
    magdim : int
        _description_

    Returns
    -------
    dict
        _description_
    """
    profiles_dictionary = {
        "inertia_profile": [],
        "radial_velocity_profile": [],
        "rho_profile": [],
        "temperature_profile": [],
        "gas_pressure_profile": [],
        "entropy_profile": [],
        "Ye_profile": [],
        "soundspeed_profile": [],
        "internal_energy_profile": [],
        "gravitational_potential_profile": [],
    }
    if dim > 1:
        profiles_dictionary["theta_velocity_profile"] = []
        profiles_dictionary["phi_velocity_profile"] = []
        profiles_dictionary["radial_velocity_rms_profile"] = []
        profiles_dictionary["theta_velocity_rms_profile"] = []
        profiles_dictionary["phi_velocity_rms_profile"] = []
        profiles_dictionary["convective_flux_profile"] = []
        profiles_dictionary["angular_momentum_x_profile"] = []
        profiles_dictionary["angular_momentum_y_profile"] = []
        profiles_dictionary["angular_momentum_z_profile"] = []
        profiles_dictionary["angular_momentum_tot_profile"] = []
        profiles_dictionary["Solberg_Hoiland_profile"] = []
        profiles_dictionary["omega_profile"] = []
        profiles_dictionary["Rossby_number"] = []
        profiles_dictionary["BV_frequency_profile"] = []
        profiles_dictionary["epicyclic_frequency_profile"] = []
        profiles_dictionary["vorticity_magnitude_profile"] = []
        profiles_dictionary["vorticity_x_profile"] = []
        profiles_dictionary["vorticity_y_profile"] = []
        profiles_dictionary["vorticity_z_profile"] = []
        profiles_dictionary["vortensity_magnitude_profile"] = []
        profiles_dictionary["vortensity_x_profile"] = []
        profiles_dictionary["vortensity_y_profile"] = []
        profiles_dictionary["vortensity_z_profile"] = []
        profiles_dictionary["enstrophy_profile"] = []
        if magdim > 1:
            profiles_dictionary["magnetic_field_radial_profile"] = []
            profiles_dictionary["magnetic_field_theta_profile"] = []
            profiles_dictionary["magnetic_field_phi_profile"] = []
            profiles_dictionary["magnetic_field_total_profile"] = []
            profiles_dictionary["magnetic_energy_radial_profile"] = []
            profiles_dictionary["magnetic_energy_theta_profile"] = []
            profiles_dictionary["magnetic_energy_phi_profile"] = []
            profiles_dictionary["magnetic_energy_compression_profile"] = []
            profiles_dictionary["magnetic_energy_stretching_profile"] = []
            profiles_dictionary[
                "magnetic_energy_stretching_poloidal_profile"
            ] = []
            profiles_dictionary[
                "magnetic_energy_stretching_toroidal_profile"
            ] = []
            profiles_dictionary["magnetic_energy_advection_profile"] = []
            profiles_dictionary["magnetic_energy_winding_profile"] = []

    if dim > 2:
        profiles_dictionary["rotational_velocity_profile"] = []
        profiles_dictionary["residual_velocity_profile"] = []
        profiles_dictionary["omega_axis_profile"] = []
        profiles_dictionary["Solberg_Hoiland_axis_profile"] = []
        profiles_dictionary["Rossby_axis_profile"] = []
        profiles_dictionary["epicyclic_frequency_axis_profile"] = []
        if magdim > 1:
            profiles_dictionary["magnetic_field_poloidal_profile"] = []
            profiles_dictionary["magnetic_field_toroidal_profile"] = []
            profiles_dictionary["magnetic_energy_poloidal_profile"] = []
            profiles_dictionary["magnetic_energy_toroidal_profile"] = []

    return profiles_dictionary


def create_profiles_metadata(profile_dictionary: dict) -> dict:
    meta = {
        key: {
            "name": value[0].name,
            "label": value[0].label,
            "limits": value[0].limits,
            "cmap": value[0].cmap,
            "log": value[0].log,
        }
        for key, value in profile_dictionary.items()
    }
    return meta


def compute_profiles_postprocessing(
    profiles_dictionary: dict,
    simulation: Simulation,
    file_name: str,
    jx: aerray | None,
    jy: aerray | None,
    jz: aerray | None,
    jtot: aerray | None,
    I: aerray,
    n: np.array,
    X_perp: np.array,
    eR: np.array,
    grid_unit: u,
) -> None:
    __compute_1D_profiles(profiles_dictionary, simulation, file_name, I)
    if simulation.dim > 1:
        __compute_2D_profiles(
            profiles_dictionary, simulation, file_name, jx, jy, jz, jtot
        )
    if simulation.dim > 2:
        __compute_3D_profiles(
            profiles_dictionary,
            simulation,
            file_name,
            n,
            X_perp,
            eR,
            grid_unit,
        )


def __compute_1D_profiles(
    profiles_dictionary: dict,
    simulation: Simulation,
    file_name: str,
    I: aerray,
) -> None:

    I_prof = np.nansum(I, axis=tuple(range(simulation.dim - 1))).to(
        u.g * u.cm**2
    )
    I_prof.set(
        name="inertia_moment_profile",
        label=r"$I(r)$",
        cmap="cividis",
        limits=[1e13, 1e30],
        log=True,
    )
    vr = simulation.grid.omega_average(simulation.radial_velocity(file_name))
    rho = simulation.grid.omega_average(simulation.rho(file_name))
    t = simulation.grid.omega_average(simulation.temperature(file_name))
    p = simulation.grid.omega_average(simulation.gas_pressure(file_name))
    s = simulation.grid.omega_average(simulation.entropy(file_name))
    ye = simulation.grid.omega_average(simulation.Ye(file_name))
    cs = simulation.grid.omega_average(simulation.soundspeed(file_name))
    eint = simulation.grid.omega_average(simulation.internal_energy(file_name))
    gpot = simulation.grid.omega_average(
        simulation.gravitational_potential(file_name)
    )

    profiles_dictionary["inertia_profile"].append(I_prof[..., None])
    profiles_dictionary["radial_velocity_profile"].append(vr[..., None])
    profiles_dictionary["rho_profile"].append(rho[..., None])
    profiles_dictionary["temperature_profile"].append(t[..., None])
    profiles_dictionary["gas_pressure_profile"].append(p[..., None])
    profiles_dictionary["entropy_profile"].append(s[..., None])
    profiles_dictionary["Ye_profile"].append(ye[..., None])
    profiles_dictionary["soundspeed_profile"].append(cs[..., None])
    profiles_dictionary["internal_energy_profile"].append(eint[..., None])
    profiles_dictionary["gravitational_potential_profile"].append(
        gpot[..., None]
    )


def __compute_2D_profiles(
    profiles_dictionary: dict,
    simulation: Simulation,
    file_name: str,
    jx: aerray,
    jy: aerray,
    jz: aerray,
    jtot: aerray,
) -> None:

    def rms_quantity(qt, simulation, file_name):
        quant = getattr(simulation, qt)(file_name, diff=True, norm=False)
        nm, lb, cb, lm, lg = (
            quant.name,
            quant.label,
            quant.cmap,
            quant.limits,
            quant.log,
        )
        nm = "profile_" + nm
        lb = merge_strings(r"$\sqrt{$", lb, r"$^2}$")
        qt_rms = np.sqrt(simulation.grid.omega_average(quant**2))
        qt_rms.set(name=nm, label=lb, cmap=cb, limits=lm, log=lg)
        return qt_rms

    vr = simulation.radial_velocity(file_name)
    vt = simulation.theta_velocity(file_name)
    vp = simulation.phi_velocity(file_name)
    fconv = simulation.convective_flux(file_name)
    rho = simulation.rho(file_name)
    vr_rms = rms_quantity("radial_velocity", simulation, file_name)
    vt_rms = rms_quantity("theta_velocity", simulation, file_name)
    vp_rms = rms_quantity("phi_velocity", simulation, file_name)
    jx.set(
        name="angular_momentum_x_profile",
        label=r"$J_x(r)$",
        cmap="spring",
        limits=[-1e45, 1e45],
        log=True,
    )
    jy.set(
        name="angular_momentum_y_profile",
        label=r"$J_y(r)$",
        cmap="summer",
        limits=[-1e45, 1e45],
        log=True,
    )
    jz.set(
        name="angular_momentum_z_profile",
        label=r"$J_z(r)$",
        cmap="autumn",
        limits=[1e45, 1e49],
        log=True,
    )
    jtot.set(
        name="angular_momentum_tot_profile",
        label=r"$J_{\rm tot}(r)$",
        cmap="spring",
        limits=[-1e45, 1e49],
        log=True,
    )
    # compute the vorticity, entrophy and vortensity
    curl_v = simulation.grid.curl([vr, vt, vp])
    enstrophy = 0.5 * (curl_v[0] ** 2 + curl_v[1] ** 2 + curl_v[2] ** 2)
    enstrophy.set(
        name="enstrophy",
        label=r"$\varepsilon$",
        cmap="inferno",
        limits=[1e0, 1e8],
        log=True,
    )
    vort_mag = np.sqrt(curl_v[0] ** 2 + curl_v[1] ** 2 + curl_v[2] ** 2)
    vort_mag.set(
        name="vorticity_magnitude",
        label=r"$|\omega|$",
        cmap="magma",
        limits=[1e0, 1e4],
        log=True,
    )
    vort_x = simulation.grid.project(curl_v, "x")
    vort_y = simulation.grid.project(curl_v, "y")
    vort_z = simulation.grid.project(curl_v, "z")
    vort_x.set(
        name="vorticity_x",
        label=r"$\omega_x$",
        cmap="bwr",
        limits=[-1e3, 1e3],
        log=True,
    )
    vort_y.set(
        name="vorticity_y",
        label=r"$\omega_y$",
        cmap="bwr",
        limits=[-1e3, 1e3],
        log=True,
    )
    vort_z.set(
        name="vorticity_z",
        label=r"$\omega_z$",
        cmap="bwr",
        limits=[-1e3, 1e3],
        log=True,
    )
    vortens_mag = vort_mag / rho
    vortens_mag.set(
        name="vortensity_magnitude",
        label=r"$|\xi|$",
        cmap="gray",
        limits=[1e5, 1e13],
        log=True,
    )
    vortensity_x = vort_x / rho
    vortensity_y = vort_y / rho
    vortensity_z = vort_z / rho
    vortensity_x.set(
        name="vortensity_x",
        label=r"$\xi_x$",
        cmap="seismic",
        limits=[-1e14, 1e14],
        log=True,
    )
    vortensity_y.set(
        name="vortensity_y",
        label=r"$\xi_y$",
        cmap="seismic",
        limits=[-1e14, 1e14],
        log=True,
    )
    vortensity_z.set(
        name="vortensity_z",
        label=r"$\xi_z$",
        cmap="seismic",
        limits=[-1e14, 1e14],
        log=True,
    )

    profiles_dictionary["theta_velocity_profile"].append(
        simulation.grid.omega_average(vt)[..., None]
    )
    profiles_dictionary["phi_velocity_profile"].append(
        simulation.grid.omega_average(vp)[..., None]
    )
    profiles_dictionary["radial_velocity_rms_profile"].append(
        vr_rms[..., None]
    )
    profiles_dictionary["theta_velocity_rms_profile"].append(vt_rms[..., None])
    profiles_dictionary["phi_velocity_rms_profile"].append(vp_rms[..., None])
    profiles_dictionary["convective_flux_profile"].append(fconv[..., None])
    profiles_dictionary["angular_momentum_x_profile"].append(jx[..., None])
    profiles_dictionary["angular_momentum_y_profile"].append(jy[..., None])
    profiles_dictionary["angular_momentum_z_profile"].append(jz[..., None])
    profiles_dictionary["angular_momentum_tot_profile"].append(jtot[..., None])
    profiles_dictionary["vorticity_magnitude_profile"].append(
        simulation.grid.omega_average(vort_mag)[..., None]
    )
    profiles_dictionary["vorticity_x_profile"].append(
        simulation.grid.omega_average(vort_x)[..., None]
    )
    profiles_dictionary["vorticity_y_profile"].append(
        simulation.grid.omega_average(vort_y)[..., None]
    )
    profiles_dictionary["vorticity_z_profile"].append(
        simulation.grid.omega_average(vort_z)[..., None]
    )
    profiles_dictionary["vortensity_magnitude_profile"].append(
        simulation.grid.omega_average(vortens_mag)[..., None]
    )
    profiles_dictionary["vortensity_x_profile"].append(
        simulation.grid.omega_average(vortensity_x)[..., None]
    )
    profiles_dictionary["vortensity_y_profile"].append(
        simulation.grid.omega_average(vortensity_y)[..., None]
    )
    profiles_dictionary["vortensity_z_profile"].append(
        simulation.grid.omega_average(vortensity_z)[..., None]
    )
    profiles_dictionary["enstrophy_profile"].append(
        simulation.grid.omega_average(enstrophy)[..., None]
    )

    if simulation.dim == 2:
        kappa = simulation.epicyclic_frequency(file_name)
        bv_freq = simulation.BV_frequency(file_name)
        so_crit = kappa + bv_freq
        so_crit.set(
            name="soldberg hoiland criterion",
            label=r"$\omega^2_{\rm SH}$",
            limits=bv_freq.limits,
            cmap="seismic",
            log=True,
        )
        kappa = simulation.grid.omega_average(kappa)
        bv_freq = simulation.grid.omega_average(bv_freq)
        omega = simulation.grid.omega_average(simulation.omega(file_name))
        rossby = simulation.grid.omega_average(
            simulation.Rossby_number(file_name)
        )
        profiles_dictionary["omega_profile"].append(omega[..., None])
        profiles_dictionary["Solberg_Hoiland_profile"].append(
            simulation.grid.omega_average(so_crit)[..., None]
        )
        profiles_dictionary["Rossby_number"].append(rossby[..., None])
        profiles_dictionary["BV_frequency_profile"].append(bv_freq[..., None])
        profiles_dictionary["epicyclic_frequency_profile"].append(
            kappa[..., None]
        )

    if simulation.evolved_qts["magdim"] > 0:
        br, bt, bp = simulation.magnetic_fields(file_name, comp="all")
        dV = simulation.cell.dVolume_integration(simulation.ghost)
        ebr = np.nansum(
            br**2 * dV / (2 * c.mu0), axis=tuple(range(simulation.dim - 1))
        )
        ebt = np.nansum(
            bt**2 * dV / (2 * c.mu0), axis=tuple(range(simulation.dim - 1))
        )
        ebp = np.nansum(
            bp**2 * dV / (2 * c.mu0), axis=tuple(range(simulation.dim - 1))
        )
        btot = simulation.magnetic_fields(file_name, comp="tot")

        if simulation.dim == 2:
            r = simulation.grid.radius
            th = simulation.grid.theta
            GG = []
            RR = r[None, :]
            v = [vr, vt, vp]
            b = [br, bt, bp]
            st = np.sin(th)[:, None]
            ct = np.cos(th)[:, None]
            cot = ct / st
            for vv in v:
                d_r, d_th = (
                    IDL_derivative(r, vv),
                    IDL_derivative(th, vv, "theta"),
                )
                d_ph = np.zeros(d_r.shape) * d_r.unit
                GG.append([d_r, d_th / RR, d_ph])
            GG[0][1] -= vt / RR
            GG[0][2] -= vp / RR
            GG[1][1] += vr / RR
            GG[1][2] -= cot * vp / RR
            GG[2][2] += (vr + cot * vt) / RR
            zero = np.zeros(vr.shape)
            one = np.ones(vr.shape)
            e_tor = np.array([zero, zero, one])
            e_cyl = np.array([st * one, np.cos(th)[:, None] * one, zero])

            btor = bp
            bcyl = dot(b, e_cyl)
            bpol_vec = (np.array(b) - btor.value * e_tor) * br.unit
            omg = vp / (RR * st)

            EE = -0.5 * (br**2 + bt**2 + bp**2)
            compression = EE * (GG[0][0] + GG[1][1] + GG[2][2]) / c.mu0
            advection = (
                IDL_derivative(r, RR**2 * EE * vr) / RR**2
                + IDL_derivative(th, st * EE * vt, "theta") / (RR * st)
            ) / c.mu0
            winding = (
                btor
                * (dot(e_tor, project_along(bpol_vec, GG)) - omg * bcyl)
                / c.mu0
            )
            stretching = dot(b, project_along(b, GG)) / c.mu0
            stretching_phi = (
                btor**2 * dot(e_tor, project_along(e_tor, GG)) / c.mu0
            )
            stretching_pol = stretching - winding - stretching_phi
            stretching_phi = winding + stretching_phi

            compression = np.nansum(compression * dV, axis=0)[..., None]
            advection = np.nansum(advection * dV, axis=0)[..., None]
            winding = np.nansum(winding * dV, axis=0)[..., None]
            stretching = np.nansum(stretching * dV, axis=0)[..., None]
            stretching_phi = np.nansum(stretching_phi * dV, axis=0)[..., None]
            stretching_pol = np.nansum(stretching_pol * dV, axis=0)[..., None]

            compression.set(
                label=r"$E_{\rm comp}$",
                name="compression_magnetic_energy",
                limits=[1e20, 1e28],
                log=True,
                cmap="magma",
            )
            advection.set(
                label=r"$E_{\rm adv}$",
                name="advection_magnetic_energy",
                limits=[1e20, 1e28],
                log=True,
                cmap="magma",
            )
            stretching.set(
                label=r"$E_{\rm stretch}$",
                name="stretching_magnetic_energy",
                limits=[1e20, 1e28],
                log=True,
                cmap="magma",
            )
            stretching_phi.set(
                label=r"$E_{\rm stretch, tor}$",
                name="toroidal_stretching_magnetic_energy",
                limits=[1e20, 1e28],
                log=True,
                cmap="magma",
            )
            stretching_pol.set(
                label=r"$E_{\rm stretch, pol}$",
                name="poloidal_stretching_magnetic_energy",
                limits=[1e20, 1e28],
                log=True,
                cmap="magma",
            )
            winding.set(
                label=r"$E_{\rm wind}$",
                name="winding_magnetic_energy",
                limits=[1e20, 1e28],
                log=True,
                cmap="magma",
            )
            profiles_dictionary["magnetic_energy_compression_profile"].append(
                compression
            )
            profiles_dictionary["magnetic_energy_stretching_profile"].append(
                stretching
            )
            profiles_dictionary["magnetic_energy_advection_profile"].append(
                advection
            )
            profiles_dictionary["magnetic_energy_winding_profile"].append(
                winding
            )
            profiles_dictionary[
                "magnetic_energy_stretching_poloidal_profile"
            ].append(stretching_pol)
            profiles_dictionary[
                "magnetic_energy_stretching_toroidal_profile"
            ].append(stretching_phi)

        btot = simulation.grid.omega_average(btot)
        br = simulation.grid.omega_average(br)
        bt = simulation.grid.omega_average(bt)
        bp = simulation.grid.omega_average(bp)
        profiles_dictionary["magnetic_field_radial_profile"].append(
            br[..., None]
        )
        profiles_dictionary["magnetic_field_theta_profile"].append(
            bt[..., None]
        )
        profiles_dictionary["magnetic_field_phi_profile"].append(bp[..., None])
        profiles_dictionary["magnetic_field_total_profile"].append(
            btot[..., None]
        )
        ebr.set(
            label=r"$E_{\mathrm{mag},r}$",
            name="radial_magnetic_energy",
            limits=[1e20, 1e28],
            log=True,
            cmap="magma",
        )
        ebt.set(
            label=r"$E_{\mathrm{mag},\theta}$",
            name="theta_magnetic_energy",
            limits=[1e20, 1e28],
            log=True,
            cmap="magma",
        )
        ebp.set(
            label=r"$E_{\mathrm{mag},\phi}$",
            name="phi_magnetic_energy",
            limits=[1e20, 1e28],
            log=True,
            cmap="magma",
        )
        profiles_dictionary["magnetic_energy_radial_profile"].append(
            ebr[..., None]
        )
        profiles_dictionary["magnetic_energy_theta_profile"].append(
            ebt[..., None]
        )
        profiles_dictionary["magnetic_energy_phi_profile"].append(
            ebp[..., None]
        )


def __compute_3D_profiles(
    profiles_dictionary: dict,
    simulation: Simulation,
    file_name: str,
    n: np.array,
    X_perp: np.array,
    eR: np.array,
    grid_unit: u,
) -> None:
    ephi = np.cross(n[:, None, None, :], eR, axis=0)
    e_tor = np.array(
        simulation.grid.cartesian_to_spherical(ephi[0], ephi[1], ephi[2])
    )
    e_cyl = np.array(
        simulation.grid.cartesian_to_spherical(eR[0], eR[1], eR[2])
    )
    dV = simulation.cell.dVolume_integration(simulation.ghost)
    r = simulation.grid.radius
    th = simulation.grid.theta
    ph = simulation.grid.phi
    st = np.sin(th)[None, :, None]
    ct = np.cos(th)[None, :, None]
    cot = ct / st
    vr = simulation.radial_velocity(file_name)
    vt = simulation.theta_velocity(file_name)
    vp = simulation.phi_velocity(file_name)
    br, bt, bp = simulation.magnetic_fields(file_name)
    v = [vr, vt, vp]
    b = [br, bt, bp]
    vconv = simulation.convective_velocity(file_name)
    rho = simulation.rho(file_name)
    kappa_og = simulation.epicyclic_frequency(file_name)
    bv_freq = simulation.BV_frequency(file_name)
    so_crit_og = kappa_og + bv_freq
    so_crit_og.set(
        name="soldberg hoiland criterion",
        label=r"$\omega^2_{\rm SH}$",
        limits=bv_freq.limits,
        cmap="seismic",
        log=True,
    )
    kappa_og = simulation.grid.omega_average(kappa_og)
    omega_og = simulation.omega(file_name)
    rossby_og = simulation.grid.omega_average(
        simulation.Rossby_number(file_name)
    )
    profiles_dictionary["omega_profile"].append(
        simulation.grid.omega_average(omega_og)[..., None]
    )
    profiles_dictionary["Solberg_Hoiland_profile"].append(
        simulation.grid.omega_average(so_crit_og)[..., None]
    )
    profiles_dictionary["Rossby_number"].append(rossby_og[..., None])
    profiles_dictionary["BV_frequency_profile"].append(
        simulation.grid.omega_average(bv_freq)[..., None]
    )
    profiles_dictionary["epicyclic_frequency_profile"].append(
        kappa_og[..., None]
    )

    ## Follow the shell axis
    GG = []
    RR = r[None, None, :]
    for vv in v:
        d_r, d_th, d_ph = (
            IDL_derivative(r, vv),
            IDL_derivative(th, vv, "theta"),
            IDL_derivative(ph, vv, "phi"),
        )
        GG.append([d_r, d_th / RR, d_ph / (RR * st)])
    GG[0][1] -= vt / RR
    GG[0][2] -= vp / RR
    GG[1][1] += vr / RR
    GG[1][2] -= cot * vp / RR
    GG[2][2] += (vr + cot * vt) / RR

    H = 1 / np.abs(IDL_derivative(r, rho) / rho * r)

    vrot = dot(v, e_tor)

    vrot.set(
        name=vp.name,
        label=r"$v_{\rm rot}$",
        limits=vp.limits,
        cmap=vp.cmap,
        log=vp.log,
    )
    vres = (
        np.sqrt(np.sum((np.array(v) - vrot.value * e_tor) ** 2, axis=0))
        * vr.unit
    )
    vres.set(
        name=vconv.name,
        label=r"$v_{\rm conv}$",
        limits=vconv.limits,
        cmap=vconv.cmap,
        log=vconv.log,
    )
    omg = vrot / (X_perp * grid_unit)
    omg.set(
        name=omega_og.name,
        label=omega_og.label,
        limits=omega_og.limits,
        cmap=omega_og.cmap,
        log=omega_og.log,
    )

    btor = dot(b, e_tor)
    bcyl = dot(b, e_cyl)
    btor.set(
        name="B_tor",
        label=r"$B_\mathrm{tor}$",
        limits=bp.limits,
        cmap="coolwarm",
        log=bp.log,
    )
    bpol_vec = (np.array(b) - btor.value * e_tor) * br.unit
    bpol = np.sqrt(np.sum(bpol_vec**2, axis=0))
    bpol.set(
        name="B_pol",
        label=r"$B_\mathrm{pol}$",
        limits=[1e10, 1e15],
        cmap="inferno",
        log=True,
    )
    ross = vconv / (r * omg * H) * u.radian
    ross.set(
        name="Rossby", label=r"$Ro$", cmap="RdYlBu_r", log=False, limits=[0, 1]
    )

    kappa2 = 2 * omg * (omg + dot(e_tor, project_along(e_cyl, GG)))
    kappa2.set(
        name=kappa_og.name,
        label=kappa_og.label,
        limits=kappa_og.limits,
        cmap=kappa_og.cmap,
        log=kappa_og.log,
    )
    so_crit = kappa2 + bv_freq
    so_crit.set(
        name="soldberg hoiland criterion",
        label=r"$\omega^2_{\rm SH}$",
        limits=bv_freq.limits,
        cmap="seismic",
        log=True,
    )

    ## magnetic energies
    EE = -0.5 * (br**2 + bt**2 + bp**2)
    compression = EE * (GG[0][0] + GG[1][1] + GG[2][2]) / c.mu0
    advection = (
        IDL_derivative(r, RR**2 * EE * vr) / RR**2
        + IDL_derivative(th, st * EE * vt, "theta") / (RR * st)
        + IDL_derivative(ph, EE * vp, "phi") / (RR * st)
    ) / c.mu0
    winding = (
        btor * (dot(e_tor, project_along(bpol_vec, GG)) - omg * bcyl) / c.mu0
    )
    stretching = dot(b, project_along(b, GG)) / c.mu0
    stretching_phi = btor**2 * dot(e_tor, project_along(e_tor, GG)) / c.mu0
    stretching_pol = stretching - winding - stretching_phi
    stretching_phi = winding + stretching_phi

    compression = np.nansum(compression * dV, axis=(0, 1))[..., None]
    advection = np.nansum(advection * dV, axis=(0, 1))[..., None]
    winding = np.nansum(winding * dV, axis=(0, 1))[..., None]
    stretching = np.nansum(stretching * dV, axis=(0, 1))[..., None]
    stretching_phi = np.nansum(stretching_phi * dV, axis=(0, 1))[..., None]
    stretching_pol = np.nansum(stretching_pol * dV, axis=(0, 1))[..., None]
    etor = np.nansum(btor**2 * 0.5 * dV / c.mu0, axis=(0, 1))[..., None]
    epol = np.nansum(bpol**2 * 0.5 * dV / c.mu0, axis=(0, 1))[..., None]

    compression.set(
        label=r"$E_{\rm comp}$",
        name="compression_magnetic_energy",
        limits=[1e20, 1e28],
        log=True,
        cmap="magma",
    )
    advection.set(
        label=r"$E_{\rm adv}$",
        name="advection_magnetic_energy",
        limits=[1e20, 1e28],
        log=True,
        cmap="magma",
    )
    stretching.set(
        label=r"$E_{\rm stretch}$",
        name="stretching_magnetic_energy",
        limits=[1e20, 1e28],
        log=True,
        cmap="magma",
    )
    stretching_phi.set(
        label=r"$E_{\rm stretch, tor}$",
        name="toroidal_stretching_magnetic_energy",
        limits=[1e20, 1e28],
        log=True,
        cmap="magma",
    )
    stretching_pol.set(
        label=r"$E_{\rm stretch, pol}$",
        name="poloidal_stretching_magnetic_energy",
        limits=[1e20, 1e28],
        log=True,
        cmap="magma",
    )
    winding.set(
        label=r"$E_{\rm wind}$",
        name="winding_magnetic_energy",
        limits=[1e20, 1e28],
        log=True,
        cmap="magma",
    )
    epol.set(
        label=r"$E_{\rm pol}$",
        name="poloidal_magnetic_energy",
        limits=[1e20, 1e28],
        log=True,
        cmap="magma",
    )
    etor.set(
        label=r"$E_{\rm tor}$",
        name="toroidal_magnetic_energy",
        limits=[1e20, 1e28],
        log=True,
        cmap="magma",
    )
    profiles_dictionary["omega_axis_profile"].append(
        simulation.grid.omega_average(omg)[..., None]
    )
    profiles_dictionary["Solberg_Hoiland_axis_profile"].append(
        simulation.grid.omega_average(so_crit)[..., None]
    )
    profiles_dictionary["Rossby_axis_profile"].append(
        simulation.grid.omega_average(ross)[..., None]
    )
    profiles_dictionary["epicyclic_frequency_axis_profile"].append(
        simulation.grid.omega_average(kappa2)[..., None]
    )
    profiles_dictionary["rotational_velocity_profile"].append(
        simulation.grid.omega_average(vrot)[..., None]
    )
    profiles_dictionary["residual_velocity_profile"].append(
        simulation.grid.omega_average(vres)[..., None]
    )
    profiles_dictionary["magnetic_field_poloidal_profile"].append(
        simulation.grid.omega_average(bpol)[..., None]
    )
    profiles_dictionary["magnetic_field_toroidal_profile"].append(
        simulation.grid.omega_average(btor)[..., None]
    )
    profiles_dictionary["magnetic_energy_poloidal_profile"].append(epol)
    profiles_dictionary["magnetic_energy_toroidal_profile"].append(etor)
    profiles_dictionary["magnetic_energy_compression_profile"].append(
        compression
    )
    profiles_dictionary["magnetic_energy_stretching_profile"].append(
        stretching
    )
    profiles_dictionary["magnetic_energy_advection_profile"].append(advection)
    profiles_dictionary["magnetic_energy_winding_profile"].append(winding)
    profiles_dictionary["magnetic_energy_stretching_poloidal_profile"].append(
        stretching_pol
    )
    profiles_dictionary["magnetic_energy_stretching_toroidal_profile"].append(
        stretching_phi
    )
