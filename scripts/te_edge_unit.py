# -*- coding: utf-8 -*-
"""界面局部隐式消元的单边单元测试（设计稿 §14）。

TE 通量用**两侧密度形式**（常规电流/q，+x 为正）：
    电子：−v·[n_L·e^(−b_L) − n_R·e^(−b_R)]
    空穴：+v·[p_L·e^(−b_p,L) − p_R·e^(−b_p,R)]
局部消元在边内解 F_SG(Δ−δ)=F_TE(δ)（密度按 e^(±δ/2) 摊分）。

验证：透明/限流极限、中段根残差、无根回退、方向反对称。
用法：python scripts/te_edge_unit.py
"""
import math

VT = 8.617333262e-5 * 300.0


def bern(x):
    if x > 1e-8:
        return 0.0 if x > 700.0 else x / math.expm1(min(x, 700.0))
    if x < -1e-8:
        y = -x
        return y if y > 700.0 else y / (-math.expm1(-min(y, 700.0)))
    return 1.0 - 0.5 * x + x * x / 12.0


def sg_flux(carrier, mu, h, cL, cR, Bdn, Bmdn, Bdp, Bmdp):
    if carrier == "n":
        return mu * VT / h * (cR * Bdn - cL * Bmdn)
    return mu * VT / h * (cL * Bdp - cR * Bmdp)


def te_flux2(carrier, v, bL, bR, cL, cR):
    sgn = -1.0 if carrier == "n" else 1.0
    return sgn * v * (cL * math.exp(-bL) - cR * math.exp(-bR))


def edge_eff(carrier, v, mu, h, cL, cR, dlt, Bdn, Bmdn, Bdp, Bmdp, bL, bR):
    j_sg = sg_flux(carrier, mu, h, cL, cR, Bdn, Bmdn, Bdp, Bmdp)
    f_te = te_flux2(carrier, v, bL, bR, cL, cR)
    vr = v * max(math.exp(-bL), math.exp(-bR)) * h / (mu * VT)
    out = dict(j_sg=j_sg, f_te=f_te, vr=vr, delta=0.0, root=0.0,
               eff=j_sg, fallback=False)
    if dlt == 0.0:
        out["eff"] = 0.0
        return out
    if vr > 1e4:
        return out
    if vr < 1e-4:
        out["eff"] = f_te
        out["delta"] = dlt
        return out

    def trial(delta):
        eL, eR = math.exp(0.5 * delta), math.exp(-0.5 * delta)
        j_t = sg_flux(carrier, mu, h, cL * eL, cR * eR,
                      Bdn, Bmdn, Bdp, Bmdp)
        f_t = te_flux2(carrier, v, bL, bR, cL * eL, cR * eR)
        return j_t, f_t

    jD, fD = trial(dlt)
    if (jD - fD > 0.0) == (j_sg > 0.0):
        den = abs(j_sg) + abs(f_te)
        out["eff"] = j_sg * (f_te / den) if den > 0.0 else 0.0
        out["delta"] = 0.5 * dlt
        out["fallback"] = True
        return out
    lo, hi = (0.0, dlt) if dlt > 0 else (dlt, 0.0)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        j_t, f_t = trial(mid)
        g = j_t - f_t
        if g == 0.0:
            lo = hi = mid
            break
        if (g > 0.0) == (j_sg > 0.0):
            lo = mid
        else:
            hi = mid
    mid = 0.5 * (lo + hi)
    j_root, f_root = trial(mid)
    out.update(eff=f_root, delta=mid, root=j_root - f_root)
    return out


def make_state():
    return {
        "chiL": 3.95, "chiR": 2.45, "egL": 1.73, "egR": 3.0,
        "NcL": 1e19, "NcR": 1e19, "NvL": 1e19, "NvR": 1e19,
        "psiL": 0.0, "psiR": 0.001,
        "nL": 1e9, "nR": 1.0, "pL": 1e20, "pR": 1e21,
        "eta_nL": 0.0, "eta_nR": 0.05 / VT,
        "eta_pL": 0.0, "eta_pR": -0.05 / VT,
        "mu_n": 2.0, "mu_p": 1.0, "h": 5e-8,
    }


def barriers(st, carrier):
    """返回归一化势垒 b/Vt（与内核 chis/egs 同口径）。"""
    if carrier == "n":
        return (max(0.0, st["chiL"] - st["chiR"]) / VT,
                max(0.0, st["chiR"] - st["chiL"]) / VT)
    evl = st["chiL"] + st["egL"]
    evr = st["chiR"] + st["egR"]
    return (max(0.0, evr - evl) / VT, max(0.0, evl - evr) / VT)


def eval_pair(st, v_n, v_p):
    dpsi = st["psiR"] - st["psiL"]
    dn = dpsi + (st["chiR"] - st["chiL"]) / VT + math.log(st["NcR"] / st["NcL"])
    dp = (dpsi + (st["chiR"] - st["chiL"]) / VT
          + (st["egR"] - st["egL"]) / VT + math.log(st["NvL"] / st["NvR"]))
    Bdn, Bmdn, Bdp, Bmdp = bern(dn), bern(-dn), bern(dp), bern(-dp)
    dln = st["eta_nR"] - st["eta_nL"]
    dlp = st["eta_pL"] - st["eta_pR"]
    bnL, bnR = barriers(st, "n")
    bpL, bpR = barriers(st, "p")
    en = edge_eff("n", v_n, st["mu_n"], st["h"], st["nL"], st["nR"], dln,
                  Bdn, Bmdn, Bdp, Bmdp, bnL, bnR)
    ep = edge_eff("p", v_p, st["mu_p"], st["h"], st["pL"], st["pR"], dlp,
                  Bdn, Bmdn, Bdp, Bmdp, bpL, bpR)
    return en, ep


def reversed_state(st):
    r = dict(st)
    for k in ("chi", "eg", "Nc", "Nv", "psi", "n", "p"):
        r[k + "L"], r[k + "R"] = st[k + "R"], st[k + "L"]
    r["eta_nL"], r["eta_nR"] = st["eta_nR"], st["eta_nL"]
    r["eta_pL"], r["eta_pR"] = st["eta_pR"], st["eta_pL"]
    return r


def show(tag, en, ep):
    print("%-24s vr_n=%.1e vr_p=%.1e" % (tag, en["vr"], ep["vr"]))
    for nm, e in (("电子", en), ("空穴", ep)):
        print("  %s: J_sg=% .3e F_te=% .3e F_eff=% .3e delta=%.3e "
              "root=%.2e%s" % (nm, e["j_sg"], e["f_te"], e["eff"],
                               e["delta"], e["root"],
                               "  [fallback]" if e["fallback"] else ""))
    print("  总电流 q(jn+jp): sg=% .3e te=% .3e eff=% .3e\n"
          % (en["j_sg"] + ep["j_sg"], en["f_te"] + ep["f_te"],
             en["eff"] + ep["eff"]))


def main():
    st = make_state()
    print("边状态：chi %.2f->%.2f Eg %.2f->%.2f h=%.1f nm" % (
        st["chiL"], st["chiR"], st["egL"], st["egR"], st["h"] * 1e7))
    print("n: %.1e -> %.1e   p: %.1e -> %.1e\n" % (
        st["nL"], st["nR"], st["pL"], st["pR"]))

    vn_mid = st["mu_n"] * VT / st["h"] * math.exp(
        max(0.0, st["chiL"] - st["chiR"]))
    vp_mid = st["mu_p"] * VT / st["h"]
    show("中段 vr~1", *eval_pair(st, vn_mid, vp_mid))
    show("透明 v=1e40", *eval_pair(st, 1e40, 1e40))
    show("限流 v=1e-6", *eval_pair(st, 1e-6, 1e-6))

    v = 1e6
    en_f, ep_f = eval_pair(st, v, v)
    en_r, ep_r = eval_pair(reversed_state(st), v, v)
    print("方向反对称（v=1e6）：")
    print("  电子 F_eff 正向 % .6e  反向 % .6e  相对差 %.2e"
          % (en_f["eff"], -en_r["eff"],
             abs(en_f["eff"] + en_r["eff"]) / max(abs(en_f["eff"]), 1e-300)))
    print("  空穴 F_eff 正向 % .6e  反向 % .6e  相对差 %.2e"
          % (ep_f["eff"], -ep_r["eff"],
             abs(ep_f["eff"] + ep_r["eff"]) / max(abs(ep_f["eff"]), 1e-300)))

    en_t, ep_t = eval_pair(st, 1e40, 1e40)
    en_s, ep_s = eval_pair(st, 1.0, 1.0)
    print("\n透明极限（v=1e40）逐位等于 SG：电子 %s，空穴 %s"
          % (en_t["eff"] == en_s["j_sg"], ep_t["eff"] == ep_s["j_sg"]))


if __name__ == "__main__":
    main()
