"""B24：逐节点掺杂剖面 pvk_set_doping_profile 测试。

可 `python python/tests/test_doping_profile.py` 或 pytest 运行；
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
from pvsim.kernel.abi import PvkLib
from pvsim.kernel import structs as st
from pvsim.solver import Simulator


def _spec_small():
    spec = default_problem_spec()
    return replace(spec, sweep=replace(spec.sweep, v_start=0.0,
                                       v_stop=0.4, n_points=3))


def test_set_clear_error_branches():
    lib = PvkLib()
    spec = default_problem_spec()
    dev, _keep = st.device_from_spec(spec.device)
    ctx = lib.create()
    try:
        # 网格未建 → PVK_EAPI
        try:
            lib.set_doping_profile(ctx, [0.0] * 3, [0.0] * 3)
            raise AssertionError("build_mesh 前 set 应失败")
        except RuntimeError as e:
            assert "PVK_EAPI" in str(e), str(e)

        lib.build_mesh(ctx, dev)
        n = lib.node_count(ctx)
        assert n >= 3
        nd = np.full(n, 1e16)
        na = np.zeros(n)

        # 长度不等（Python 侧 ValueError；C 侧 PVK_EINVAL）
        try:
            lib.set_doping_profile(ctx, nd[:-1], na)
            raise AssertionError("nd/na 长度不等应失败")
        except ValueError:
            pass

        # n != node_count → PVK_EINVAL
        try:
            lib.set_doping_profile(ctx, nd[:-1], na[:-1])
            raise AssertionError("长度 != node_count 应失败")
        except RuntimeError as e:
            assert "PVK_EINVAL" in str(e), str(e)

        # 负值 / NaN → PVK_EINVAL
        for bad, tag in (
            (np.where(np.arange(n) == 5, -1.0, 0.0), "neg"),
            (np.where(np.arange(n) == 5, np.nan, 0.0), "nan"),
            (np.where(np.arange(n) == 5, np.inf, 0.0), "inf"),
        ):
            try:
                lib.set_doping_profile(ctx, bad, na)
                raise AssertionError(f"{tag} 应失败")
            except RuntimeError as e:
                assert "PVK_EINVAL" in str(e), (tag, e)

        # 合法 set（深拷贝：随后改输入数组不影响）
        nd_ok = np.full(n, 2e16)
        lib.set_doping_profile(ctx, nd_ok, na)
        nd_ok[:] = 9e20
        # 再次调用替换旧数组
        lib.set_doping_profile(ctx, np.full(n, 3e16), na)
        # n==0 且两指针 NULL 清除/关闭（C 侧直调）
        rc = lib._lib.pvk_set_doping_profile(ctx, 0, None, None)
        assert rc == 0, rc
    finally:
        lib.destroy(ctx)


def test_default_profile_export_and_rebuild_clear():
    lib = PvkLib()
    spec = default_problem_spec()
    dev, _keep = st.device_from_spec(spec.device)
    opt = st.optics_from_spec(spec.optics)
    bias0 = st.bias_from_spec(spec.sweep, v=0.0)
    sopts = st.solver_opts_from_spec(spec.sweep.solver_opts)
    ctx = lib.create()
    try:
        lib.set_solver_opts(ctx, sopts)
        lib.build_mesh(ctx, dev)
        n = lib.node_count(ctx)
        info = lib.solve_dc(ctx, dev, opt, bias0)
        assert info.converged == 1
        m0 = lib.export_model(ctx, n)
        nl = m0["node_layer"]
        exp_nd = np.array([spec.device.layers[l].Nd_cm3 for l in nl], float)
        exp_na = np.array([spec.device.layers[l].Na_cm3 for l in nl], float)
        assert np.array_equal(np.array(m0["Nd"]), exp_nd)
        assert np.array_equal(np.array(m0["Na"]), exp_na)

        # 非均匀剖面（线性 ramp，叠加在层标量上）：导出须逐位一致
        ramp = np.linspace(0.0, 1.0, n)
        nd_p = exp_nd + 3e16 * ramp
        na_p = exp_na + 3e16 * (1.0 - ramp)
        lib.set_doping_profile(ctx, nd_p, na_p)
        info2 = lib.solve_dc(ctx, dev, opt, bias0)
        assert info2.converged == 1
        m1 = lib.export_model(ctx, n)
        assert np.array_equal(np.array(m1["Nd"]), nd_p)
        assert np.array_equal(np.array(m1["Na"]), na_p)

        # 清除 → 回到层标量
        rc = lib._lib.pvk_set_doping_profile(ctx, 0, None, None)
        assert rc == 0
        info3 = lib.solve_dc(ctx, dev, opt, bias0)
        assert info3.converged == 1
        m2 = lib.export_model(ctx, n)
        assert np.array_equal(np.array(m2["Nd"]), exp_nd)
        assert np.array_equal(np.array(m2["Na"]), exp_na)

        # 网格重建（改节点数）→ profile 释放并关闭（需重新 set）
        spec2 = replace(spec, device=replace(spec.device, nodes=121))
        dev2, _keep2 = st.device_from_spec(spec2.device)
        lib.set_doping_profile(ctx, nd_p, na_p)
        lib.build_mesh(ctx, dev2)
        n2 = lib.node_count(ctx)
        assert n2 != n
        try:
            lib.set_doping_profile(ctx, np.zeros(n), np.zeros(n))
            raise AssertionError("旧长度 set 应失败")
        except RuntimeError as e:
            assert "PVK_EINVAL" in str(e), str(e)
        info4 = lib.solve_dc(ctx, dev2, opt, bias0)
        assert info4.converged == 1
        m3 = lib.export_model(ctx, n2)
        nl2 = m3["node_layer"]
        exp_nd2 = np.array([spec2.device.layers[l].Nd_cm3 for l in nl2], float)
        exp_na2 = np.array([spec2.device.layers[l].Na_cm3 for l in nl2], float)
        assert np.array_equal(np.array(m3["Nd"]), exp_nd2)
        assert np.array_equal(np.array(m3["Na"]), exp_na2)
    finally:
        lib.destroy(ctx)


def test_simulator_run_doping_profile():
    spec = _spec_small()
    sim = Simulator()
    res0 = sim.run(spec, return_model=True)
    assert all(p.converged for p in res0.points)
    n = res0.fields.n_node
    x = res0.fields.x_nm
    nl = res0.model["node_layer"]
    base_nd = np.array([spec.device.layers[l].Nd_cm3 for l in nl], float)
    base_na = np.array([spec.device.layers[l].Na_cm3 for l in nl], float)
    ramp = np.linspace(0.0, 1.0, n)
    nd = base_nd + 3e16 * ramp
    na = base_na + 3e16 * (1.0 - ramp)

    seen = {}

    def fn(x_nm):
        seen["x"] = np.array(x_nm)
        return nd, na

    res1 = sim.run(spec, return_model=True, doping_profile=fn)
    assert np.allclose(seen["x"], x)
    assert all(p.converged for p in res1.points)
    assert np.array_equal(np.array(res1.model["Nd"]), nd)
    assert np.array_equal(np.array(res1.model["Na"]), na)

    # 直接数组对形式
    res2 = sim.run(spec, return_model=True, doping_profile=(nd, na))
    assert np.array_equal(np.array(res2.model["Nd"]), nd)
    assert np.array_equal(np.array(res2.model["Na"]), na)

    # 默认 None 与未传一致（模型 Na/Nd 回到层标量）
    assert np.array_equal(np.array(res0.model["Nd"]), base_nd)
    assert np.array_equal(np.array(res0.model["Na"]), base_na)

    # 长度不符 → ValueError
    try:
        sim.run(spec, doping_profile=(nd[:-1], na[:-1]))
        raise AssertionError("长度不符应抛 ValueError")
    except ValueError:
        pass


if __name__ == "__main__":
    passed = failed = 0
    for fn in (test_set_clear_error_branches,
               test_default_profile_export_and_rebuild_clear,
               test_simulator_run_doping_profile):
        try:
            fn()
            print(f"  PASS {fn.__name__}")
            passed += 1
        except Exception as exc:  # noqa: BLE001
            print(f"  FAIL {fn.__name__}: {exc!r}")
            failed += 1
    print(f"\n{passed} passed, {failed} failed")
    sys.exit(0 if failed == 0 else 1)
