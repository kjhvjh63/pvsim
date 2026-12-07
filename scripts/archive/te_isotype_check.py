# -*- coding: utf-8 -*-
"""TE 规范算例：同型异质结（n-n / p-p）单极漂移扩散单元测试。

状态：TE/SRV 线已结案，本文档仅作历史留档；不接入 run_all / ctest，
也不作为默认求解器能力。设计结论见 docs/异质结界面边界条件设计.md。

目的（设计稿 §10 的修正方向）：先验证界面热电子发射（TE）通量公式本身，
而不是直接上 HQ deck。少子按平衡密度闭合（n·p=ni²，等价内核 eq_minority），
只解多数载流子 + Poisson，避开 φmin 近零空间。

验证三件事：
1. 平衡零电流：V=0 时 TE 通量为 0（细致平衡），J<1e-10 A/cm²；
2. ΔEc/ΔEv 阻挡趋势：小正偏下 |J| 随带阶单调下降，且 TE(v) ≤ SG；
3. v→∞ 极限：v=1e10 时 TE 结果回到 SG（相对差 <0.1%）。

离散与 solver.c 一致：广义带边 Bernoulli 自变量、边属性取右节点。
注意符号：内核 jn/jp 是常规电流/q（+x 为正），电子 TE 粒子通量取负。

用法（仅手动归档复现）：
    python scripts/archive/te_isotype_check.py            # 全部
    python scripts/archive/te_isotype_check.py --case nn  # n-n
"""
from __future__ import annotations

import argparse
import math

import numpy as np

Q = 1.602176634e-19
EPS0 = 8.8541878128e-14
KB_EV = 8.617333262e-5
T_K = 300.0
VT = KB_EV * T_K


def make_device(N=201, L_nm=600.0, iface_frac=0.5,
                chi=(4.0, 4.0), eg=(1.6, 1.6), Nd=(1e16, 1e16),
                Na=(0.0, 0.0), Nc=1e19, Nv=1e19, mun=2.0, mup=1.0,
                taun=1e-7, taup=1e-7, eps_r=6.5):
    x = np.linspace(0.0, L_nm * 1e-7, N)
    h = np.diff(x)
    x_if = iface_frac * L_nm * 1e-7
    lay = np.where(x <= x_if + 1e-9, 0, 1)
    d = {
        "x": x, "h": h, "lay": lay, "N": N,
        "chi": np.array(chi, float)[lay],
        "Eg": np.array(eg, float)[lay],
        "Nc": np.full(N, Nc), "Nv": np.full(N, Nv),
        "Nd": np.array(Nd, float)[lay], "Na": np.array(Na, float)[lay],
        "mun": np.full(N, mun), "mup": np.full(N, mup),
        "taun": np.full(N, taun), "taup": np.full(N, taup),
        "eps": np.full(N, eps_r * EPS0),
    }
    d["ni"] = np.sqrt(d["Nc"] * d["Nv"]) * np.exp(-d["Eg"] / (2 * VT))
    d["U_ref"] = VT * neutral_u(d["Nc"][0], d["Nv"][0], d["chi"][0],
                                d["Eg"][0], d["Nd"][0], d["Na"][0])
    return d


def neutral_u(Nc, Nv, chi, eg, Nd, Na, Vt=VT):
    ln_ni = 0.5 * (math.log(Nc) + math.log(Nv)) - eg / (2 * Vt)
    u_i = 0.5 * math.log(Nv / Nc) - chi / Vt - eg / (2 * Vt)
    D = Nd - Na
    if D == 0.0:
        return u_i
    lrho = math.log(abs(D)) - 0.6931471805599453 - ln_ni
    if lrho > 30.0:
        delta = lrho + 0.6931471805599453
    elif lrho < -30.0:
        delta = math.exp(lrho)
    else:
        delta = math.asinh(math.exp(lrho))
    return u_i + (delta if D > 0 else -delta)


def contact_bc(d, V_app):
    N = d["N"]
    uC = neutral_u(d["Nc"][0], d["Nv"][0], d["chi"][0], d["Eg"][0],
                   d["Nd"][0], d["Na"][0])
    uA = neutral_u(d["Nc"][-1], d["Nv"][-1], d["chi"][-1], d["Eg"][-1],
                   d["Nd"][-1], d["Na"][-1])
    ub = np.zeros(2 * N)
    ub[2 * (N - 1)] = uA - uC + V_app / VT
    ub[2 * (N - 1) + 1] = -V_app / VT
    return ub


def bern(x):
    x = np.asarray(x, float)
    out = np.empty_like(x)
    pos, neg, mid = x > 1e-8, x < -1e-8, ~(x > 1e-8) & ~(x < -1e-8)
    if pos.any():
        xp = x[pos]
        out[pos] = np.where(xp > 700.0, 0.0, xp / np.expm1(np.minimum(xp, 700.0)))
    if neg.any():
        yn = -x[neg]
        out[neg] = np.where(yn > 700.0, yn, yn / (-np.expm1(-np.minimum(yn, 700.0))))
    out[mid] = 1.0 - 0.5 * x[mid] + x[mid] ** 2 / 12.0
    return out


def densities(d, u, carrier):
    """多数载流子密度；少子按 n·p=ni² 闭合。"""
    psi, eta = u[0::2], u[1::2]
    chis = d["chi"] / VT + d["U_ref"] / VT
    if carrier == "n":
        n = d["Nc"] * np.exp(np.clip(psi + chis + eta, -280.0, 280.0))
        n = np.maximum(n, 1e-30)
        p = d["ni"] ** 2 / n
    else:
        p = d["Nv"] * np.exp(np.clip(-(psi + chis + d["Eg"] / VT + eta), -280.0, 280.0))
        p = np.maximum(p, 1e-30)
        n = d["ni"] ** 2 / p
    return n, p


def flux(d, u, n, p, carrier):
    """多数载流子 SG 通量（常规电流/q，+x 为正），边属性取右节点。"""
    dp = u[2::2] - u[0:-2:2]
    h = d["h"]
    if carrier == "n":
        dn = dp + (d["chi"][1:] - d["chi"][:-1]) / VT + np.log(d["Nc"][1:] / d["Nc"][:-1])
        j = d["mun"][1:] * VT / h * (n[1:] * bern(dn) - n[:-1] * bern(-dn))
    else:
        dlt = (dp + (d["chi"][1:] - d["chi"][:-1]) / VT
               + (d["Eg"][1:] - d["Eg"][:-1]) / VT
               + np.log(d["Nv"][:-1] / d["Nv"][1:]))
        j = d["mup"][1:] * VT / h * (p[:-1] * bern(dlt) - p[1:] * bern(-dlt))
    return j


def te_flux(d, u, n, p, k, v_te, carrier):
    """界面边 k→k+1 的 TE 通量（常规电流/q，+x 为正）。

    必须乘左侧到界面势垒顶的 Boltzmann 因子 e^(−b_L)：单边密度 n_L/p_L
    是带边密度，不含势垒；漏掉它会在 ΔEc=1.5 eV 的界面上高估 e^58 倍。
        F_n = −v·n_L·e^(−b_n,L)·[1−e^(Δη_n)]
        b_n,L = max(0, χ_L−χ_R)/Vt
        F_p = +v·p_L·e^(−b_p,L)·[1−e^(−Δη_p)]
        b_p,L = max(0, E_V,L−E_V,R)/Vt,  E_V = −χ−Eg
    """
    if carrier == "n":
        b = max(0.0, (d["chi"][k] - d["chi"][k + 1]) / VT)
        dlt = min(700.0, max(-700.0, u[2 * (k + 1) + 1] - u[2 * k + 1]))
        # −v n e^−b (1−e^δ) = +v n e^−b expm1(δ)，δ→0 无相消
        return v_te * n[k] * math.exp(-b) * math.expm1(dlt)
    evl = -(d["chi"][k] + d["Eg"][k])
    evr = -(d["chi"][k + 1] + d["Eg"][k + 1])
    b = max(0.0, (evl - evr) / VT)
    dlt = min(700.0, max(-700.0, u[2 * k + 1] - u[2 * (k + 1) + 1]))
    # +v p e^−b (1−e^δ) = −v p e^−b expm1(δ)
    return -v_te * p[k] * math.exp(-b) * math.expm1(dlt)


def residual(d, u_full, V_app, carrier="n", scheme="sg", v_te=1e7, iface=None):
    N = d["N"]
    ub = contact_bc(d, V_app)
    u = u_full.copy()
    u[0:2] = ub[0:2]
    u[2 * (N - 1):2 * N] = ub[2 * (N - 1):2 * N]

    n, p = densities(d, u, carrier)
    j_sg = flux(d, u, n, p, carrier)
    j = j_sg.copy()
    if scheme in ("te", "series") and iface is not None:
        jte = te_flux(d, u, n, p, iface, v_te, carrier)
        if scheme == "te":
            j[iface] = jte
        else:
            a, b = j_sg[iface], jte
            j[iface] = a * b / (abs(a) + abs(b) + 1e-300)

    h, eps = d["h"], d["eps"]
    hc = np.empty(N)
    hc[1:-1] = 0.5 * (h[:-1] + h[1:])
    hc[0] = h[0] / 2
    hc[-1] = h[-1] / 2

    psi = u[0::2]
    fR = eps[2:] * (psi[2:] - psi[1:-1]) * VT / h[1:]
    fL = eps[1:-1] * (psi[1:-1] - psi[:-2]) * VT / h[:-1]
    fterm = (fR - fL) / (Q * hc[1:-1])
    cterm = p[1:-1] - n[1:-1] + d["Nd"][1:-1] - d["Na"][1:-1]
    # 固定归一常数（不用随状态变化的 max/floor）：否则数值 Jacobian
    # 在不同差分步长下不一致，Newton 方向不是下降方向
    row_pois = (fterm + cterm) / 1e16

    hci = hc[1:-1]
    jR, jL = j[1:], j[:-1]
    row_c = (jR - jL) / hci / 1e26

    res = np.empty((N - 2, 2))
    res[:, 0], res[:, 1] = row_pois, row_c
    return res.ravel()


def solve_bias(d, V_app, init, carrier="n", scheme="sg", v_te=1e7,
               iface=None, maxit=80, tol=1e-9, verbose=False):
    N = d["N"]
    nfree = 2 * (N - 2)

    def unpack(z):
        u = np.zeros(2 * N)
        u[2:-2] = z
        ub = contact_bc(d, V_app)
        u[:2] = ub[:2]
        u[-2:] = ub[-2:]
        return u

    def f(z):
        r = residual(d, unpack(z), V_app, carrier, scheme, v_te, iface)
        return np.nan_to_num(r, nan=1e6, posinf=1e6, neginf=-1e6)

    z = init.copy()
    r = f(z)
    nrm = float(np.linalg.norm(r))
    iters = 0
    for it in range(maxit):
        iters = it
        if nrm < tol:
            break
        J = np.empty((nfree, nfree))
        for j in range(nfree):
            step = 1e-7 * max(1.0, abs(z[j]))
            zp = z.copy()
            zp[j] += step
            J[:, j] = (f(zp) - r) / step
        try:
            dz = np.linalg.solve(J, -r)
        except np.linalg.LinAlgError:
            break
        t, accepted = 1.0, False
        for _ in range(16):
            zt = z + t * dz
            rt = f(zt)
            nt = float(np.linalg.norm(rt))
            if np.isfinite(nt) and nt < nrm * (1.0 - 1e-4 * t):
                z, r, nrm, accepted = zt, rt, nt, True
                break
            t *= 0.5
        if not accepted:
            if verbose:
                print("  line search stalled it=%d nrm=%.3e" % (it, nrm))
            break
    return z, unpack(z), nrm, nrm < 1e-6, iters


def scaled_device(d, t):
    dt = dict(d)
    chi0, eg0 = d["chi"][0], d["Eg"][0]
    dt["chi"] = chi0 + t * (d["chi"] - chi0)
    dt["Eg"] = eg0 + t * (d["Eg"] - eg0)
    dt["ni"] = np.sqrt(dt["Nc"] * dt["Nv"]) * np.exp(-dt["Eg"] / (2 * VT))
    return dt


def neutral_init(d, V=0.0):
    N = d["N"]
    uC = neutral_u(d["Nc"][0], d["Nv"][0], d["chi"][0], d["Eg"][0],
                   d["Nd"][0], d["Na"][0])
    u = np.zeros(2 * N)
    u[0::2] = [neutral_u(d["Nc"][i], d["Nv"][i], d["chi"][i], d["Eg"][i],
                         d["Nd"][i], d["Na"][i]) - uC for i in range(N)]
    ub = contact_bc(d, V)
    u[:2] = ub[:2]
    u[-2:] = ub[-2:]
    return u


def run_case(dev, iface, V_list, schemes, carrier="n"):
    frac = dev["x"][1:-1] / dev["x"][-1]
    out = {}
    for name, kw in schemes.items():
        z = None
        prev_V = None
        rows = {}
        for t in (0.25, 0.5, 0.75, 1.0):
            dt = scaled_device(dev, t) if t < 1.0 else dev
            if z is None:
                z = neutral_init(dt, 0.0)[2:-2].copy()
            z, _, _, _, _ = solve_bias(dt, 0.0, z, carrier=carrier,
                                       iface=iface, **kw)
        for V in V_list:
            if prev_V is not None:
                dV = V - prev_V
                z[0::2] += dV / VT * frac
                z[1::2] -= dV / VT * frac
            z, u, nrm, ok, iters = solve_bias(dev, V, z, carrier=carrier,
                                              iface=iface, **kw)
            rows[V] = (u, ok, nrm)
            prev_V = V
        out[name] = rows
    return out


def current_mA(dev, u, carrier="n", skip=5, iface=None):
    n, p = densities(dev, u, carrier)
    j = Q * flux(dev, u, n, p, carrier) * 1e3
    core = j[skip:-skip]
    if iface is not None:
        m = np.ones(len(core), bool)
        lo = max(0, iface - 1 - skip)
        hi = min(len(core), iface + 2 - skip)
        m[lo:hi] = False
        core = core[m]
    return float(np.mean(core)), float(np.max(np.abs(core - np.mean(core))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="all", choices=["all", "nn", "pp"])
    ap.add_argument("--V", type=float, default=0.1)
    args = ap.parse_args()

    print("Vt=%.6f eV  T=%.0f K" % (VT, T_K))
    hdr = "%-12s %-10s %10s %10s %10s" % ("case", "scheme", "J_eq", "J(%.2fV)" % args.V, "Jmax-dev")
    print(hdr)
    print("-" * len(hdr))

    def table(dev, carrier, tag, dvals, vlist):
        iface = int(np.where(dev["lay"][1:] != dev["lay"][:-1])[0][0])
        schemes = {
            "sg": dict(scheme="sg"),
            "te4": dict(scheme="te", v_te=1e4),
            "te5": dict(scheme="te", v_te=1e5),
            "te7": dict(scheme="te", v_te=1e7),
            "te10": dict(scheme="te", v_te=1e10),
            "ser5": dict(scheme="series", v_te=1e5),
            "ser7": dict(scheme="series", v_te=1e7),
            "ser12": dict(scheme="series", v_te=1e12),
        }
        res = run_case(dev, iface, vlist, schemes, carrier)
        sgJ = None
        for name, rows in res.items():
            j0, _ = current_mA(dev, rows[0.0][0], carrier, iface=iface)
            jv, dv = current_mA(dev, rows[args.V][0], carrier, iface=iface)
            ok = all(r[1] for r in rows.values())
            if name == "sg":
                sgJ = jv
            print("%-12s %-10s %10.2e %10.4f %10.1e%s" % (
                tag, name, j0, jv, dv, "" if ok else "  (未完全收敛)"))
        print()

    if args.case in ("all", "nn"):
        for dec in (0.0, 0.1, 0.2, 0.3):
            dev = make_device(chi=(4.0, 4.0 - dec))
            table(dev, "n", "nn d=%.1f" % dec, dec, [0.0, 0.05, args.V])

    if args.case in ("all", "pp"):
        for dev_ in (0.0, 0.2):
            dev = make_device(eg=(1.6, 1.6 + dev_), Nd=(0.0, 0.0),
                              Na=(1e16, 1e16))
            table(dev, "p", "pp dEv=%.1f" % dev_, dev_, [0.0, 0.05, args.V])


if __name__ == "__main__":
    main()
