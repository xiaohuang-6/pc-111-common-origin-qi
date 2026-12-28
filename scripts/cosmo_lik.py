#!/usr/bin/env python3
"""Standalone official-covariance likelihood evaluator for DESI DR2 BAO,
compressed Planck/CamSpec CMB (arXiv:2503.14738 App. A Eqs. 35-36 / eq:CMB_compression),
and Union3 unbinned-compressed 22-bin SN Ia (arXiv:2311.12098).

Supports both analytic CPL (w0, wa) and arbitrary tabulated E(z) = H(z)/H0
(from exact scalar-field Klein-Gordon + Friedmann ODE integrations).
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"

C_KM_S = 299792.458
T_CMB = 2.7255
N_EFF = 3.044
OMEGA_GAMMA = 2.47297533e-5 * (T_CMB / 2.7255) ** 4
OMEGA_NU_MASS = 0.06 / 93.14
OMEGA_R_TOT = OMEGA_GAMMA * (1.0 + 0.22710731766 * N_EFF)
OMEGA_R_2MASSLESS = OMEGA_GAMMA * (1.0 + 0.22710731766 * (N_EFF * 2.0 / 3.0))
OMEGA_NU_UNIT = OMEGA_GAMMA * 0.22710731766
OMEGA_NU_1REL = OMEGA_NU_UNIT * (N_EFF / 3.0)
A_NR_0P06EV = 3.1513 * 1.67638e-4 / 0.06
Z_STAR_RECFAST_SHIFT = -1.93

_GL_X, _GL_W = np.polynomial.legendre.leggauss(64)
GL_U = 0.5 * (_GL_X + 1.0)
GL_W = 0.5 * _GL_W

_GLH_X, _GLH_W = np.polynomial.legendre.leggauss(96)
GLH_U = 0.5 * (_GLH_X + 1.0)
GLH_W = 0.5 * _GLH_W


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_bao(mean_path: Path, cov_path: Path):
    z_list, v_list, q_list = [], [], []
    for ln in mean_path.read_text().splitlines():
        ln = ln.strip()
        if not ln or ln.startswith("#"):
            continue
        p = ln.split()
        z_list.append(float(p[0]))
        v_list.append(float(p[1]))
        q_list.append(p[2])
    return np.array(z_list), np.array(v_list), q_list, np.loadtxt(cov_path)


def load_cmb_comp(path: Path | None = None):
    d = json.loads((path or (RAW / "cmb_compressed_desi_dr2.json")).read_text())
    mu = np.array(d["mean"], dtype=float)
    cov = float(d["cov_scale"]) * np.array(d["cov_unscaled"], dtype=float)
    return mu, np.linalg.inv(cov), d


def load_union3(lc_path: Path | None = None, cov_path: Path | None = None):
    lc_path = lc_path or (RAW / "union3_lc.txt")
    cov_path = cov_path or (RAW / "union3_cov.txt")
    zs, mbs = [], []
    for ln in lc_path.read_text().splitlines():
        ln = ln.strip()
        if not ln or ln.startswith("#"):
            continue
        p = ln.split()
        zs.append(float(p[1]))
        mbs.append(float(p[4]))
    raw = cov_path.read_text().strip().split()
    n = len(zs)
    if len(raw) == n * n + 1:
        vals = np.array([float(x) for x in raw[1:]], dtype=float)
    else:
        vals = np.array([float(x) for x in raw], dtype=float)
    mat = vals.reshape(n, n)
    return np.array(zs), np.array(mbs), np.linalg.inv(mat), mat


def _e_nu_mass(z, h2):
    a = 1.0 / (1.0 + z)
    return (OMEGA_NU_1REL / h2) * np.sqrt(1.0 + (a / A_NR_0P06EV) ** 2) * (1.0 + z) ** 4


def _rd_brieden(wb: float, wbc: float, neff: float = N_EFF) -> float:
    return 147.05 * (wb / 0.02236) ** (-0.13) * (wbc / 0.1432) ** (-0.23) * (neff / 3.04) ** (-0.1)


def _z_star_hs96(wb: float, wm: float) -> float:
    g1 = 0.0783 * wb ** (-0.238) / (1.0 + 39.5 * wb ** 0.763)
    g2 = 0.560 / (1.0 + 21.1 * wb ** 1.81)
    return 1048.0 * (1.0 + 0.00124 * wb ** (-0.738)) * (1.0 + g1 * wm ** g2) + Z_STAR_RECFAST_SHIFT


def _rs_star(wb: float, wm: float, z_star: float, dneff_extra: float = 0.0) -> float:
    a_s = 1.0 / (1.0 + z_star)
    a = a_s * GLH_U
    # c_s(a)/c = 1/sqrt(3*(1 + R_b*a)), R_b = 3*wb/(4*omega_gamma)
    rb = 3.0 * wb / (4.0 * OMEGA_GAMMA)
    cs = 1.0 / np.sqrt(3.0 * (1.0 + rb * a))
    # H(a)*a^2 / H0*h = sqrt(omega_r + omega_m*a) (ignoring negligible DE at z > 1090)
    # Using 2 massless + 1 massive neutrino + optional extra massless radiation (e.g., GW dneff_extra)
    wr_2m = OMEGA_R_2MASSLESS + dneff_extra * OMEGA_NU_UNIT
    e_a2 = np.sqrt(wr_2m + OMEGA_NU_1REL * np.sqrt(1.0 + (a / A_NR_0P06EV) ** 2) + (wm - OMEGA_NU_MASS) * a)
    integrand = cs / e_a2
    return (C_KM_S / 100.0) * a_s * float(np.sum(GLH_W * integrand))


def _f_de_cpl(z, w0: float, wa: float):
    a = 1.0 / (1.0 + z)
    return (1.0 + z) ** (3.0 * (1.0 + w0 + wa)) * np.exp(-3.0 * wa * (1.0 - a))


def e_cpl(z, om: float, w0: float, wa: float, wr: float, h: float, dneff_extra: float = 0.0):
    h2 = h * h
    om_de = 1.0 - om - wr
    om_cb = om - OMEGA_NU_MASS / h2
    wr_2m = OMEGA_R_2MASSLESS + dneff_extra * OMEGA_NU_UNIT
    return np.sqrt(
        wr_2m / h2 * (1.0 + z) ** 4
        + _e_nu_mass(z, h2)
        + om_cb * (1.0 + z) ** 3
        + om_de * _f_de_cpl(z, w0, wa)
    )


def _dm_over_h0inv(z_arr: np.ndarray, om: float, w0: float, wa: float, wr: float, h: float, high_z: bool = False, dneff_extra: float = 0.0) -> np.ndarray:
    u = GLH_U if high_z else GL_U
    w = GLH_W if high_z else GL_W
    z_grid = z_arr[:, None] * u[None, :]
    ez = e_cpl(z_grid, om, w0, wa, wr, h, dneff_extra=dneff_extra)
    return z_arr * np.sum(w[None, :] / ez, axis=1)


def cmb_comp_chi2_and_rd(wb: float, wbc: float, h: float, w0: float, wa: float, cmb_mu: np.ndarray, cmb_cinv: np.ndarray, f_de_zstar: float = 1.0, dneff_extra: float = 0.0):
    wm = wbc + OMEGA_NU_MASS
    h2 = h * h
    om = wm / h2
    wr_2m = OMEGA_R_2MASSLESS + dneff_extra * OMEGA_NU_UNIT
    wr = (wr_2m + OMEGA_NU_1REL * math.sqrt(1.0 + (1.0 / A_NR_0P06EV) ** 2)) / h2
    rd = _rd_brieden(wb, wbc, neff=N_EFF + dneff_extra)
    z_star = _z_star_hs96(wb, wm)
    rs = _rs_star(wb, wm, z_star, dneff_extra=dneff_extra)
    # High-z integral split [0, 3] and [3, z_star] for tight precision
    z1 = np.array([3.0])
    d1 = float(_dm_over_h0inv(z1, om, w0, wa, wr, h, high_z=False, dneff_extra=dneff_extra)[0])
    u = GLH_U
    w = GLH_W
    # log-spaced transform on [3, z_star]
    ln0, ln1 = math.log(4.0), math.log(1.0 + z_star)
    z_hi = np.exp(ln0 + (ln1 - ln0) * u) - 1.0
    ez_hi = e_cpl(z_hi, om, w0, wa, wr, h, dneff_extra=dneff_extra)
    d2 = (ln1 - ln0) * float(np.sum(w * (1.0 + z_hi) / ez_hi))
    dm_star = (C_KM_S / (100.0 * h)) * (d1 + d2)
    theta_star = rs / dm_star
    vec = np.array([theta_star, wb, wbc])
    diff = vec - cmb_mu
    return float(diff @ cmb_cinv @ diff), om, wr, rd


def bao_chi2(bz, bv, bq, bcinv, om: float, w0: float, wa: float, h: float, rd: float, wr: float, dneff_extra: float = 0.0) -> float:
    dm_norm = _dm_over_h0inv(bz, om, w0, wa, wr, h, high_z=False, dneff_extra=dneff_extra)
    ez = e_cpl(bz, om, w0, wa, wr, h, dneff_extra=dneff_extra)
    c_over_h0rd = C_KM_S / (100.0 * h * rd)
    pred = np.empty_like(bz)
    for i, (z, q) in enumerate(zip(bz, bq)):
        dm_r = c_over_h0rd * dm_norm[i]
        dh_r = c_over_h0rd / ez[i]
        if q == "DM_over_rs":
            pred[i] = dm_r
        elif q == "DH_over_rs":
            pred[i] = dh_r
        elif q == "DV_over_rs":
            pred[i] = (z * dm_r * dm_r * dh_r) ** (1.0 / 3.0)
        else:
            raise ValueError(f"Unknown BAO quantity: {q}")
    d = pred - bv
    return float(d @ bcinv @ d)


def sn_chi2_marg_M(zs, mb, cinv, om: float, w0: float, wa: float, wr: float, h: float, c1, oco: float, dneff_extra: float = 0.0) -> float:
    dm_norm = _dm_over_h0inv(zs, om, w0, wa, wr, h, high_z=False, dneff_extra=dneff_extra)
    dl = (1.0 + zs) * (C_KM_S / (100.0 * h)) * dm_norm
    mu_th = 5.0 * np.log10(dl) + 25.0
    d = mb - mu_th
    a = float(d @ cinv @ d)
    b = float(d @ c1)
    return a - (b * b) / oco


def load_bundle():
    bz, bv, bq, bcov = load_bao(RAW / "desi_dr2_bao_mean.txt", RAW / "desi_dr2_bao_cov.txt")
    cmb_mu, cmb_cinv, cmb_meta = load_cmb_comp()
    u3_z, u3_mb, u3_cinv, _ = load_union3()
    u3_c1 = u3_cinv.sum(axis=1)
    u3_oco = float(u3_c1.sum())
    return {
        "bz": bz, "bv": bv, "bq": bq, "bcinv": np.linalg.inv(bcov),
        "cmb_mu": cmb_mu, "cmb_cinv": cmb_cinv, "cmb_meta": cmb_meta,
        "u3_z": u3_z, "u3_mb": u3_mb, "u3_cinv": u3_cinv, "u3_c1": u3_c1, "u3_oco": u3_oco,
    }


def chi2_cpl(params, data: dict, use_union3: bool = True, dneff_extra: float = 0.0) -> float:
    wb, wbc, h, w0, wa = params
    if not (0.018 < wb < 0.028 and 0.08 < wbc < 0.20 and 0.45 < h < 0.90 and -3.0 < w0 < 1.0 and -5.0 < wa < 3.0):
        return 1e12
    c_cmb, om, wr, rd = cmb_comp_chi2_and_rd(wb, wbc, h, w0, wa, data["cmb_mu"], data["cmb_cinv"], dneff_extra=dneff_extra)
    c_bao = bao_chi2(data["bz"], data["bv"], data["bq"], data["bcinv"], om, w0, wa, h, rd, wr, dneff_extra=dneff_extra)
    tot = c_cmb + c_bao
    if use_union3:
        tot += sn_chi2_marg_M(data["u3_z"], data["u3_mb"], data["u3_cinv"], om, w0, wa, wr, h, data["u3_c1"], data["u3_oco"], dneff_extra=dneff_extra)
    return tot


def chi2_lcdm(params, data: dict, use_union3: bool = True, dneff_extra: float = 0.0) -> float:
    wb, wbc, h = params
    return chi2_cpl([wb, wbc, h, -1.0, 0.0], data, use_union3=use_union3, dneff_extra=dneff_extra)


def fit_lcdm_with_dneff(data: dict, dneff_extra: float, use_union3: bool = True) -> dict:
    r_l = minimize(lambda p: chi2_lcdm(p, data, use_union3, dneff_extra=dneff_extra), [0.0222, 0.119, 0.68], method="Nelder-Mead",
                   options={"xatol": 1e-8, "fatol": 1e-8, "maxiter": 4000})
    r_l = minimize(lambda p: chi2_lcdm(p, data, use_union3, dneff_extra=dneff_extra), r_l.x, method="BFGS", options={"gtol": 1e-7})
    wb, wbc, h = [float(x) for x in r_l.x]
    wm = wbc + OMEGA_NU_MASS
    return {"wb": wb, "wbc": wbc, "h": h, "H0": 100.0 * h, "Om": wm / (h * h), "dneff_extra": float(dneff_extra), "chi2": float(r_l.fun)}


def fit_cpl_and_lcdm(data: dict, use_union3: bool = True) -> dict:
    r_l = minimize(lambda p: chi2_lcdm(p, data, use_union3), [0.0222, 0.119, 0.68], method="Nelder-Mead",
                   options={"xatol": 1e-8, "fatol": 1e-8, "maxiter": 4000})
    r_l = minimize(lambda p: chi2_lcdm(p, data, use_union3), r_l.x, method="BFGS", options={"gtol": 1e-7})
    wb, wbc, h = [float(x) for x in r_l.x]
    wm = wbc + OMEGA_NU_MASS
    res_l = {"wb": wb, "wbc": wbc, "h": h, "H0": 100.0 * h, "Om": wm / (h * h), "chi2": float(r_l.fun)}

    r_c = minimize(lambda p: chi2_cpl(p, data, use_union3), [0.0222, 0.119, 0.66, -0.7, -1.0], method="Nelder-Mead",
                   options={"xatol": 1e-8, "fatol": 1e-8, "maxiter": 6000})
    r_c = minimize(lambda p: chi2_cpl(p, data, use_union3), r_c.x, method="BFGS", options={"gtol": 1e-7})
    wb, wbc, h, w0, wa = [float(x) for x in r_c.x]
    wm = wbc + OMEGA_NU_MASS
    res_c = {
        "wb": wb, "wbc": wbc, "h": h, "H0": 100.0 * h, "Om": wm / (h * h),
        "w0": w0, "wa": wa, "chi2": float(r_c.fun), "dchi2": float(r_c.fun - res_l["chi2"]),
    }
    return {"LCDM": res_l, "w0waCDM": res_c}


def chi2_tabulated_fde(f_de_fn, wb: float, wbc: float, h: float, data: dict, use_union3: bool = True, dneff_extra: float = 0.0) -> dict:
    """Evaluate exact chi^2 for a scalar-field model supplying f_de_fn(z) = rho_phi(z)/rho_phi(0).
    Assumes f_de_fn(0) == 1 and negligible DE density at z > 10 (enforced automatically by smooth ODE).
    Optional dneff_extra adds extra massless radiation (e.g., primordial GW Delta N_eff) consistently
    to E(z), r_d, r_s(z_*), and Omega_r (note: bundled compressed CMB prior itself is fixed at N_eff=3.044).
    """
    wm = wbc + OMEGA_NU_MASS
    h2 = h * h
    om = wm / h2
    wr_2m = OMEGA_R_2MASSLESS + dneff_extra * OMEGA_NU_UNIT
    wr = (wr_2m + OMEGA_NU_1REL * math.sqrt(1.0 + (1.0 / A_NR_0P06EV) ** 2)) / h2
    om_de = 1.0 - om - wr
    om_cb = om - OMEGA_NU_MASS / h2
    rd = _rd_brieden(wb, wbc, neff=N_EFF + dneff_extra)
    z_star = _z_star_hs96(wb, wm)
    rs = _rs_star(wb, wm, z_star, dneff_extra=dneff_extra)

    def ez_arr(z):
        fde = np.asarray(f_de_fn(z), dtype=float)
        return np.sqrt(
            wr_2m / h2 * (1.0 + z) ** 4
            + _e_nu_mass(z, h2)
            + om_cb * (1.0 + z) ** 3
            + om_de * fde
        )

    def dm_norm(z_arr):
        zg = z_arr[:, None] * GL_U[None, :]
        return z_arr * np.sum(GL_W[None, :] / ez_arr(zg), axis=1)

    # CMB shift distance
    d1 = float(dm_norm(np.array([3.0]))[0])
    ln0, ln1 = math.log(4.0), math.log(1.0 + z_star)
    z_hi = np.exp(ln0 + (ln1 - ln0) * GLH_U) - 1.0
    # Above z = 10, quintessence rho_phi << rho_m; clamp f_de via caller (caller should supply safe f_de(z))
    d2 = (ln1 - ln0) * float(np.sum(GLH_W * (1.0 + z_hi) / ez_arr(z_hi)))
    theta_star = rs / ((C_KM_S / (100.0 * h)) * (d1 + d2))
    dv = np.array([theta_star, wb, wbc]) - data["cmb_mu"]
    c_cmb = float(dv @ data["cmb_cinv"] @ dv)

    # BAO
    bz, bv, bq, bcinv = data["bz"], data["bv"], data["bq"], data["bcinv"]
    dmn = dm_norm(bz)
    ezb = ez_arr(bz)
    chrd = C_KM_S / (100.0 * h * rd)
    pred = np.empty_like(bz)
    for i, (z, q) in enumerate(zip(bz, bq)):
        dm_r = chrd * dmn[i]
        dh_r = chrd / ezb[i]
        if q == "DM_over_rs":
            pred[i] = dm_r
        elif q == "DH_over_rs":
            pred[i] = dh_r
        else:
            pred[i] = (z * dm_r * dm_r * dh_r) ** (1.0 / 3.0)
    db = pred - bv
    c_bao = float(db @ bcinv @ db)

    c_sn = 0.0
    if use_union3:
        zs = data["u3_z"]
        dl = (1.0 + zs) * (C_KM_S / (100.0 * h)) * dm_norm(zs)
        d = data["u3_mb"] - (5.0 * np.log10(dl) + 25.0)
        a = float(d @ data["u3_cinv"] @ d)
        b = float(d @ data["u3_c1"])
        c_sn = a - (b * b) / data["u3_oco"]

    return {"chi2_tot": c_cmb + c_bao + c_sn, "chi2_cmb": c_cmb, "chi2_bao": c_bao, "chi2_sn": c_sn, "Om": om}


def profile_chi2_tabulated_fde(f_de_fn, init_params: list[float], data: dict, use_union3: bool = True, dneff_extra: float = 0.0) -> dict:
    """Profile (re-minimize) (wb, wbc, h) for a given scalar-field f_de(z) = rho_phi(z)/rho_phi(0)."""
    def obj(p):
        wb, wbc, h = p
        if not (0.018 < wb < 0.028 and 0.08 < wbc < 0.20 and 0.45 < h < 0.90):
            return 1e12
        return chi2_tabulated_fde(f_de_fn, wb, wbc, h, data, use_union3=use_union3, dneff_extra=dneff_extra)["chi2_tot"]
    r = minimize(obj, init_params, method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-7, "maxiter": 1500})
    wb, wbc, h = [float(x) for x in r.x]
    out = chi2_tabulated_fde(f_de_fn, wb, wbc, h, data, use_union3=use_union3, dneff_extra=dneff_extra)
    out.update({"wb": wb, "wbc": wbc, "h": h, "H0": 100.0 * h, "dneff_extra": float(dneff_extra)})
    return out

