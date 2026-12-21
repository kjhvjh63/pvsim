"""B25：缺陷 DOS 稳态俘获电荷表（ABI 8，logQP/logQN）测试。

可 `python python/tests/test_defect_charge.py` 或 pytest 运行；
需要 libpvk（PVK_LIB 或 csrc/build）。
"""
from __future__ import annotations

import sys
from dataclasses import replace
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import numpy as np

from pvsim.param import default_problem_spec
from pvsim.kernel import abi, structs as st
from pvsim.kernel.abi import PvkLib
from pvsim.solver import Simulator

Q_E = 1.602176634e-19


def _spec_v0():
    spec = default_problem_spec()
    spec = replace(spec, sweep=replace(spec.sweep, v_start=0.0,
                                       v_stop=0.0, n_points=1))
    return spec


def _with_table(spec, tbl, layer=2):
    layers = list(spec.device.layers)
    layers[layer] = replace(layers[layer], defect_table=tbl)
    return replace(spec, device=replace(spec.device, layers=tuple(layers)))


def _abs_inner(spec_res, layer=2, margin=4):
    nl = np.asarray(spec_res.model["node_layer"])
    idx = np.where(nl == layer)[0]
    return idx[(idx > idx[0] + margin) & (idx < idx[-1] - margin)]


def _poisson_balance(res, inner, q_table):
    """用导出场量复算离散 Poisson 行 fterm + (p - n + Nd - Na + Q)（cm^-3）。"""
    x = np.asarray(res.model["x_cm"], dtype=float)
    eps = np.asarray(res.model["eps"], dtype=float)
    hc = np.asarray(res.model["hc"], dtype=float)
    psi = np.asarray(res.fields["PSI"][0], dtype=float)
    n = np.asarray(res.fields["N"][0], dtype=float)
    p = np.asarray(res.fields["P"][0], dtype=float)
    nd = np.asarray(res.model["Nd"], dtype=float)
    na = np.asarray(res.model["Na"], dtype=float)
    hL = x[1:-1] - x[:-2]
    hR = x[2:] - x[1:-1]
    fluxR = eps[2:] * (psi[2:] - psi[1:-1]) / hR
    fluxL = eps[1:-1] * (psi[1:-1] - psi[:-2]) / hL
    fterm = (fluxR - fluxL) / (Q_E * hc[1:-1])
    cterm = p[1:-1] - n[1:-1] + nd[1:-1] - na[1:-1] + q_table[1:-1]
    mask = np.zeros(x.size, dtype=bool)
    mask[inner] = True
    m = mask[1:-1]
    return fterm[m], cterm[m]


def _interp_bilinear(log_n, log_p, mat, n_arr, p_arr):
    """与 solver.c dos_charge 相同的钳制 + 双线性插值（行=log_n，列=log_p）。"""
    ng = log_n.size
    ln = np.log10(np.maximum(n_arr, 1e-300))
    lp = np.log10(np.maximum(p_arr, 1e-300))
    ln = np.clip(ln, log_n[0], log_n[-1])
    lp = np.clip(lp, log_p[0], log_p[-1])
    i1 = np.clip(np.searchsorted(log_n, ln, side="right"), 1, ng - 1)
    i0 = i1 - 1
    j1 = np.clip(np.searchsorted(log_p, lp, side="right"), 1, ng - 1)
    j0 = j1 - 1
    tx = (ln - log_n[i0]) / (log_n[i1] - log_n[i0])
    ty = (lp - log_p[j0]) / (log_p[j1] - log_p[j0])
    return ((1 - tx) * (1 - ty) * mat[i0, j0]
            + tx * (1 - ty) * mat[i1, j0]
            + (1 - tx) * ty * mat[i0, j1]
            + tx * ty * mat[i1, j1])


def test_abi_version_and_struct_tail():
    lib = PvkLib()
    assert abi.PVK_ABI_VERSION == 8
    assert lib._lib.pvk_abi_version() == abi.PVK_ABI_VERSION
    names = [f[0] for f in st.Layer._fields_]
    assert names[-2:] == ["defect_log_qp", "defect_log_qn"], names[-3:]
    off = {n: getattr(st.Layer, n).offset for n, _ in st.Layer._fields_}
    assert off["defect_log_qp"] > off["trap_degen"]
    assert off["defect_log_qn"] > off["defect_log_qp"]

    # layer_from_spec：无键 / 合法键 / 坏尺寸
    ng = 4
    ln = np.linspace(0.0, 20.0, ng)
    lp = np.linspace(0.0, 20.0, ng)
    lt = np.full((ng, ng), -9.0)
    base = default_problem_spec().device.layers[2]
    lay_noq = st.layer_from_spec(replace(base, defect_table={
        "log_n": ln, "log_p": lp, "logT": lt}))
    assert not bool(lay_noq.defect_log_qp)
    assert not bool(lay_noq.defect_log_qn)
    assert len(lay_noq._defect_arrays) == 3
    qp = np.full((ng, ng), 12.0)
    qn = np.full((ng, ng), -300.0)
    lay_q = st.layer_from_spec(replace(base, defect_table={
        "log_n": ln, "log_p": lp, "logT": lt, "logQP": qp, "logQN": qn}))
    assert bool(lay_q.defect_log_qp) and bool(lay_q.defect_log_qn)
    assert len(lay_q._defect_arrays) == 5
    lay_bad = st.layer_from_spec(replace(base, defect_table={
        "log_n": ln, "log_p": lp, "logT": lt,
        "logQP": np.zeros((ng, ng + 1)), "logQN": qn}))
    assert not bool(lay_bad.defect_log_qp)
    assert not bool(lay_bad.defect_log_qn)
    assert len(lay_bad._defect_arrays) == 3


def test_uniform_charge_poisson_balance():
    sim = Simulator()
    ng = 5
    ln = np.linspace(0.0, 20.0, ng)
    lp = np.linspace(0.0, 20.0, ng)
    lt = np.full((ng, ng), -9.0)
    tbl0 = {"log_n": ln, "log_p": lp, "logT": lt}
    Q0 = 1e15
    tblq = dict(tbl0,
                logQP=np.full((ng, ng), np.log10(Q0)),
                logQN=np.full((ng, ng), -300.0))
    spec0 = _spec_v0()
    r0 = sim.run(_with_table(spec0, tbl0), return_model=True)
    rq = sim.run(_with_table(spec0, tblq), return_model=True)
    assert r0.converged and rq.converged

    inner = _abs_inner(rq)
    assert inner.size >= 20
    # 均匀 DOS 电荷在默认 NIP 本征吸收层里由 Poisson 位移项平衡
    # （ferm/Q0≈1.02），不是载流子屏蔽；完整离散平衡才是正确判据。
    fterm, cterm = _poisson_balance(rq, inner, np.full(
        rq.fields.n_node, Q0))
    rel = np.max(np.abs(fterm + cterm)) / Q0
    assert rel < 1e-3, rel

    # 结果确实与无电荷表不同（PSI 差 ~0.09 V，J 亦变）
    assert not np.array_equal(rq.fields["PSI"], r0.fields["PSI"])
    assert not np.array_equal(rq.fields["JTOTAL"], r0.fields["JTOTAL"])
    dpsi = np.max(np.abs(rq.fields["PSI"][0] - r0.fields["PSI"][0]))
    assert dpsi > 1e-2, dpsi
    assert rq.J[0] != r0.J[0]


def test_nonuniform_qp_qn_orientation_and_bilinear():
    sim = Simulator()
    ng = 4
    ln = np.linspace(5.0, 20.0, ng)
    lp = np.linspace(5.0, 20.0, ng)
    lt = np.full((ng, ng), -9.0)
    # 两电荷分量都随 log_n（行）变化，log_p（列）方向无变化：
    # 转置表会显著破坏 Poisson 平衡 → 同时验证行主序方向与 P_t - N_t。
    qp = np.array([[8.0 + 2.0 * i for _ in range(ng)] for i in range(ng)])
    qn = np.array([[7.0 + 2.0 * i for _ in range(ng)] for i in range(ng)])
    spec = _with_table(_spec_v0(), {
        "log_n": ln, "log_p": lp, "logT": lt, "logQP": qp, "logQN": qn})
    res = sim.run(spec, return_model=True)
    assert res.converged
    inner = _abs_inner(res)
    n = np.asarray(res.fields["N"][0], dtype=float)
    p = np.asarray(res.fields["P"][0], dtype=float)
    q_tab = (10.0 ** _interp_bilinear(ln, lp, qp, n, p)
             - 10.0 ** _interp_bilinear(ln, lp, qn, n, p))
    fterm, cterm = _poisson_balance(res, inner, q_tab)
    scale = np.maximum(np.abs(fterm), np.abs(q_tab[inner]))
    scale = np.maximum(scale, 1.0)
    rel = np.max(np.abs(fterm + cterm) / scale)
    assert rel < 1e-6, rel

    # 转置表（错误方向）平衡显著变差 → 方向检查有区分力
    q_trans = (10.0 ** _interp_bilinear(ln, lp, qp.T, n, p)
               - 10.0 ** _interp_bilinear(ln, lp, qn.T, n, p))
    ft2, ct2 = _poisson_balance(res, inner, q_trans)
    scale2 = np.maximum(np.abs(ft2), np.abs(q_trans[inner]))
    rel_t = np.max(np.abs(ft2 + ct2) / np.maximum(scale2, 1.0))
    assert rel_t > 1e-3, rel_t


def test_no_qp_qn_bitwise_unchanged():
    sim = Simulator()
    ng = 5
    ln = np.linspace(0.0, 20.0, ng)
    lp = np.linspace(0.0, 20.0, ng)
    lt = np.full((ng, ng), -9.0)
    tbl0 = {"log_n": ln, "log_p": lp, "logT": lt}
    tbl_zero = dict(tbl0,
                    logQP=np.full((ng, ng), -300.0),
                    logQN=np.full((ng, ng), -300.0))
    tbl_bad = dict(tbl0,
                   logQP=np.zeros((ng, ng + 1)),
                   logQN=np.full((ng, ng), -300.0))
    spec = _spec_v0()
    r0 = sim.run(_with_table(spec, tbl0), return_model=True)
    r0b = sim.run(_with_table(spec, tbl0), return_model=True)
    rz = sim.run(_with_table(spec, tbl_zero), return_model=True)
    rb = sim.run(_with_table(spec, tbl_bad), return_model=True)

    for r in (r0b, rz, rb):
        assert np.array_equal(r0.J, r.J)
        for name in r0.fields.names:
            assert np.array_equal(r0.fields[name], r.fields[name]), name
    for k in r0.model:
        assert np.array_equal(np.asarray(r0.model[k]),
                              np.asarray(rz.model[k])), k


if __name__ == "__main__":
    passed = failed = 0
    for fn in (test_abi_version_and_struct_tail,
               test_uniform_charge_poisson_balance,
               test_nonuniform_qp_qn_orientation_and_bilinear,
               test_no_qp_qn_bitwise_unchanged):
        try:
            fn()
            print(f"  PASS {fn.__name__}")
            passed += 1
        except Exception as exc:  # noqa: BLE001
            print(f"  FAIL {fn.__name__}: {exc!r}")
            failed += 1
    print(f"\n{passed} passed, {failed} failed")
    sys.exit(0 if failed == 0 else 1)
