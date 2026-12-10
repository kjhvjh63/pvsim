# -*- coding: utf-8 -*-
"""LJ052/LJ053 J≈0 拐点救援验收脚本。

用平台（D:\\交互界面，只读）的 Atlas deck 解析器构造 1D stack，
用 vendor/pvsim 的 ctypes 绑定驱动 **内核仓库构建的 libpvk.dll**，
逐点扫描 0→1.5 V（76 点）。

救援开关默认关闭；``--rescue 1`` 打开 pvk_set_rescue（C 内核 opt-in）。
扫描结果按 76 点收敛数、发电区（V≤Voc+0.05）ok_rate、Voc 判定。

复跑（在 D:\\pvsim-kernel）：
    set PATH=C:\\msys64\\ucrt64\\bin;C:\\msys64\\usr\\bin;%PATH%
    cmake -S csrc -B csrc/build-rescue -G "Unix Makefiles" ^
          -DCMAKE_BUILD_TYPE=Release ^
          -DCMAKE_C_COMPILER=C:/msys64/ucrt64/bin/gcc.exe ^
          -DCMAKE_CXX_COMPILER=C:/msys64/ucrt64/bin/g++.exe
    cmake --build csrc/build-rescue -j4
    python scripts/verify_kink_rescue.py --rescue 0
    python scripts/verify_kink_rescue.py --rescue 1

注意：本脚本只读平台目录；nk 缓存写在 csrc/build-rescue/nk_cache
（内核仓库内，已被 .gitignore 的 build* 规则忽略），不写平台目录。
PVSIM_VENDOR 可指向打过 vendor 补丁的 pvsim 目录（默认平台 vendor）。
"""
from __future__ import annotations

import argparse
import ctypes as ct
import os
import sys

sys.dont_write_bytecode = True  # 只读平台依赖，不写平台 __pycache__
from pathlib import Path

import numpy as np

PLAT = Path(os.environ.get("PVSIM_PLATFORM", r"D:\交互界面"))
DECK_ROOT = Path(os.environ.get(
    "PVSIM_LJ_DECKS",
    r"D:\交互界面_data\atlas_corpus\teacher\lijiaxi_extra2"))
ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DLL = ROOT / "csrc" / "build-rescue" / "libpvk.dll"
CACHE_ROOT = ROOT / "csrc" / "build-rescue" / "nk_cache"

DECKS = {
    "LJ052": "LJ052_ZnO_VBi1e19",
    "LJ053": "LJ053_layer_VBi1e17",
}
DEFAULTS = {"eg": 1.5, "chi": 4.0, "eps": 10.0, "nc": 1e19, "nv": 1e19,
            "mun": 10.0, "mup": 10.0, "taun": 1e-6, "taup": 1e-6}


def _normalize_units(path: Path, eg_eV=None) -> None:
    try:
        rows = [x.split() for x in path.read_text(
            encoding="utf-8", errors="ignore").splitlines()[1:] if x.strip()]
        vals = [(float(a[0]), float(a[1]), float(a[2]))
                for a in rows if len(a) > 2]
    except (ValueError, IndexError, OSError):
        return
    if not vals:
        return
    lo = min(v[0] for v in vals)
    hi = max(v[0] for v in vals)
    if hi > 10:
        out = [(w / 1000.0, n, k) for w, n, k in vals]
    elif (eg_eV and float(eg_eV) > 1.0 and lo > 1.5 and hi < 20.0):
        nm = [(1239.841984 / w, n, k) for w, n, k in vals]
        nm.sort(key=lambda t: t[0])
        if 200.0 <= nm[0][0] and nm[-1][0] <= 1400.0:
            gap = 1239.841984 / float(eg_eV)
            if gap > nm[-1][0]:
                nm.append((gap, nm[-1][1], 0.0))
            out = [(w / 1000.0, n, k) for w, n, k in nm]
        else:
            out = vals
    else:
        return
    path.write_text("%d\n" % len(out) + "".join(
        "%.6g\t%.6g\t%.6g\n" % (w, n, k) for w, n, k in out))


def build_nk_dir(deck_id: str, rep) -> str:
    """与平台 build_nk_dir 同口径，但缓存写到 %TEMP%，不碰平台目录。"""
    from perovskite.data import optics as data_optics

    d = CACHE_ROOT / deck_id
    d.mkdir(parents=True, exist_ok=True)
    src_root = Path(r"D:\交互界面_data\datasets\nk")
    for f in src_root.glob("*.txt"):
        if not (d / f.name).is_file():
            (d / f.name).write_bytes(f.read_bytes())
    eg_map = {L["material"]: (L.get("params") or {}).get("eg")
              for L in rep.get("stack") or []}
    for mat, src in (rep.get("nk_files") or {}).items():
        src = Path(src)
        dst = d / ("%s.txt" % mat)
        if dst.is_file():
            dst.unlink()
        status, _note = data_optics.sopra_to_pvsim(src, dst)
        if status == "none":
            dst.write_bytes(src.read_bytes())
        elif status == "reject":
            continue
        _normalize_units(dst, eg_map.get(mat))
    return str(d)


def make_spec(deck_id: str):
    sys.path.insert(0, str(PLAT))
    sys.path.insert(0, os.environ.get("PVSIM_VENDOR", str(PLAT / "vendor")))
    from perovskite.data.silvaco_deck import parse_deck_text
    from perovskite.solvers import atlas_compat
    from pvsim.script import DeckCompiler

    d = DECK_ROOT / deck_id
    rep = parse_deck_text((d / "deck.in").read_text(
        encoding="utf-8", errors="ignore"), str(d))
    stack = rep["stack"]
    for L in stack:
        if L.get("params"):
            for k, v in DEFAULTS.items():
                L["params"].setdefault(k, v)
    cfg_text = _deck_text(stack, rep, build_nk_dir(deck_id, rep))
    spec = DeckCompiler(
        material_db=atlas_compat.material_db()).compile_text(cfg_text)
    return spec


def _deck_text(stack, rep, nk_dir: str) -> str:
    """生成与平台 device_jv 等价的 .tst 文本（0→1.5 V, step 0.02）。"""
    lines = ["title kink rescue",
             "mesh nodes=201 interface.refine=1.0 space.mult=1.0 temperature=300"]
    for i, L in enumerate(stack, 1):
        lines.append("region num=%d material=%s thickness=%g"
                     % (i, L["material"], float(L["thick_nm"])))
    for i, L in enumerate(stack, 1):
        dop = L.get("doping")
        if dop:
            kind = "n" if str(dop.get("type", "n")).lower().startswith("n") else "p"
            lines.append("doping region=%d %s.type conc=%g"
                         % (i, kind, float(dop["conc"])))
    for L in stack:
        m = L.get("params") or {}
        if not m:
            continue
        parts = ["material", "name=%s" % L["material"]]
        for key in ("eg", "chi", "eps", "nc", "nv", "mun", "mup",
                    "taun", "taup", "copt"):
            if m.get(key) is not None:
                parts.append("%s=%g" % (key, float(m[key])))
        lines.append(" ".join(parts))
    lines.append("models srh optr")
    lines.append('optics spectrum=am15g intensity=100 bounces=1 '
                 'bandgap.mask=0 coherent nk.dir="%s"' % nk_dir.replace("\\", "/"))
    lines.append("method newton maxiter=200 tol=1e-8 damping=1.0")
    lines.append("solve vstart=0 vfinal=1.5 vstep=0.02")
    lines.append("output fields=X,PSI,N,P,EFIELD,JTOTAL,CB,VB,G_OPT")
    return "\n".join(lines) + "\n"


def run_scan(spec, dll: Path, rescue: int, npts: int = 76):
    from pvsim.kernel import structs as st
    from pvsim.kernel.abi import PvkLib
    from pvsim.solver.simulator import JVData

    lib = PvkLib(path=str(dll))
    dev, _keep = st.device_from_spec(spec.device)
    opt = st.optics_from_spec(spec.optics)
    sopts = st.solver_opts_from_spec(spec.sweep.solver_opts)
    ctx = lib.create()
    V, J, C = [], [], []
    try:
        lib.set_solver_opts(ctx, sopts)
        if rescue:
            fn = getattr(lib._lib, "pvk_set_rescue", None)
            if fn is None:
                raise RuntimeError("DLL 不含 pvk_set_rescue，需重新构建内核")
            fn.argtypes = [ct.c_void_p, ct.c_int]
            fn.restype = ct.c_int
            if fn(ctx, 1) != 0:
                raise RuntimeError("pvk_set_rescue 失败")
        lib.build_mesh(ctx, dev)
        for k in range(npts):
            v = 0.02 * k
            info = lib.solve_dc(ctx, dev, opt,
                                st.bias_from_spec(spec.sweep, v))
            V.append(v)
            J.append(float(info.J_total_mA_cm2))
            C.append(bool(info.converged))
    finally:
        lib.destroy(ctx)
    jv = JVData.from_points(V, J, pin_mW_cm2=100.0, converged=C)
    return np.asarray(V), np.asarray(J), np.asarray(C), jv


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--rescue", type=int, choices=(0, 1), default=1)
    ap.add_argument("--deck", choices=sorted(DECKS), default=None)
    ap.add_argument("--dll", default=str(DEFAULT_DLL))
    args = ap.parse_args()
    dll = Path(args.dll)
    if not dll.is_file():
        print("DLL 不存在：%s" % dll)
        return 2
    ok_all = True
    ids = [args.deck] if args.deck else sorted(DECKS)
    for key in ids:
        spec = make_spec(DECKS[key])
        V, J, C, jv = run_scan(spec, dll, args.rescue)
        voc05 = (jv.Voc + 0.05) if np.isfinite(jv.Voc) else float("nan")
        power = V <= voc05 if np.isfinite(voc05) else np.zeros_like(C, bool)
        rate = float(C[power].mean()) if power.any() else 0.0
        idx = lambda x: int(round(x / 0.02))
        print("%s rescue=%d  conv=%d/%d  Voc=%.6f  Jsc=%.4f  "
              "power_ok=%.3f  J(1.12/1.14/1.16/1.18)=%.5g/%.5g/%.5g/%.5g"
              % (key, args.rescue, int(C.sum()), C.size, jv.Voc, jv.Jsc,
                 rate, J[idx(1.12)], J[idx(1.14)], J[idx(1.16)], J[idx(1.18)]))
        if args.rescue:
            ok = (int(C.sum()) >= 75 and 1.13 <= jv.Voc <= 1.17
                  and rate >= 0.95)
            ok_all = ok_all and ok
            print("  -> %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
