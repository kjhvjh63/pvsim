"""abi.py — libpvk 加载 + ABI 版本校验。

ctypes 封装层只做三件事：
  1. locate_and_load() — 根据常见路径找 DLL/SO/DYLIB
  2. bind_signatures() — 声明所有函数签名（argtypes/restype）
  3. PvkLib — 持有已加载库的轻量对象，提供 get_field 等便捷方法
"""

from __future__ import annotations

import ctypes as ct
import os
import sys
from pathlib import Path
from typing import Optional, Union

from . import structs as st


PVK_ABI_VERSION = 10  # 必须等于 csrc/include/pvk/pvk.h 里的 PVK_ABI_VERSION
ERROR_CODES = {
    0: "PVK_OK",
    1: "PVK_EINVAL",
    2: "PVK_ECONV",
    3: "PVK_EMEM",
    4: "PVK_EIO",
    5: "PVK_EMAT",
    6: "PVK_EAPI",
    7: "PVK_EMATH",
}


class PvkDLError(Exception):
    pass


class ABIError(PvkDLError):
    pass


def _candidate_paths() -> list[Path]:
    """返回按优先级排序的可能库路径。

    约定的库位置（从优先到兜底）：
      1. PVK_LIB 环境变量显式指定
      2. 源码树 csrc/build 下（用户构建后的默认位置）
      3. csrc 下（某些直接把 .so/.dll 放源码根的构建方式）
      4. 当前 Python 可执行文件同目录（pip install 后 wheel 方式）
    """
    out: list[Path] = []

    if os.environ.get("PVK_LIB"):
        out.append(Path(os.environ["PVK_LIB"]))

    here = Path(__file__).resolve().parents[3]   # python/pvsim/kernel → 项目根
    sysroot = Path(sys.executable).parent

    is_win  = sys.platform.startswith("win")
    is_mac  = sys.platform == "darwin"

    ext = ".dll" if is_win else (".dylib" if is_mac else ".so")

    for base in (here / "csrc" / "build", here / "csrc", sysroot):
        for name in (f"pvk{ext}", f"libpvk{ext}", f"pvk.0{ext}", f"pvk-0{ext}"):
            out.append(base / name)
            out.append(base / "Release" / name)
            out.append(base / "Debug"   / name)

    return out


def locate_and_load() -> ct.CDLL:
    """搜索并加载 libpvk。 找不到或加载失败抛 PvkDLError。"""
    tried = []
    for p in _candidate_paths():
        tried.append(str(p))
        if not p.exists():
            continue
        try:
            lib = ct.CDLL(str(p))
            return lib
        except OSError as e:
            raise PvkDLError(
                f"Found candidate {p} but failed to load: {e}"
            ) from e
    raise PvkDLError(
        f"libpvk not found.  Tried:\n  " + "\n  ".join(tried)
        + "\nSet PVK_LIB to explicit path or build the library first."
    )


def bind_signatures(lib: ct.CDLL) -> None:
    """给 lib 的所有导出函数声明 argtypes/restype。 必须和 pvk.h 签名一致。"""

    # ── pvk.h ──────────────────────────────────────────────────────────
    lib.pvk_abi_version.restype = ct.c_int

    lib.pvk_create.argtypes  = [ct.c_void_p,   # pvk_log_fn (can be NULL)
                                ct.c_void_p]   # user_data (can be NULL)
    lib.pvk_create.restype    = ct.c_void_p   # pvk_ctx*

    lib.pvk_destroy.argtypes  = [ct.c_void_p]
    lib.pvk_destroy.restype   = None

    lib.pvk_last_error.argtypes  = [ct.c_void_p, ct.c_char_p, ct.c_int]
    lib.pvk_last_error.restype   = ct.c_int
    # pvk_export_model：ABI 兼容新增，旧 DLL 可以没有
    try:
        _export = lib.pvk_export_model
    except AttributeError:
        _export = None
    if _export is not None:
        _export.argtypes = [
            ct.c_void_p, ct.c_int,
            ct.POINTER(ct.c_double), ct.POINTER(ct.c_double),
            ct.POINTER(ct.c_double), ct.POINTER(ct.c_double),
            ct.POINTER(ct.c_double), ct.POINTER(ct.c_double),
            ct.POINTER(ct.c_double), ct.POINTER(ct.c_double),
            ct.POINTER(ct.c_double), ct.POINTER(ct.c_double),
            ct.POINTER(ct.c_int), ct.POINTER(ct.c_double)]
        _export.restype = ct.c_int

    # B24：逐节点掺杂剖面（ABI 7 加法符号，旧 DLL 可以没有）
    try:
        _dopset = lib.pvk_set_doping_profile
    except AttributeError:
        _dopset = None
    if _dopset is not None:
        _dopset.argtypes = [ct.c_void_p, ct.c_int,
                            ct.POINTER(ct.c_double), ct.POINTER(ct.c_double)]
        _dopset.restype = ct.c_int

    # ABI 7-lite：固定界面 sheet，旧 DLL 可以没有
    try:
        _sheet = lib.pvk_set_iface_sheet
    except AttributeError:
        _sheet = None
    if _sheet is not None:
        _sheet.argtypes = [ct.c_void_p, ct.c_int, ct.c_double]
        _sheet.restype = ct.c_int

    # ABI 7：界面态占据自洽
    try:
        _itrap = lib.pvk_set_iface_trap
    except AttributeError:
        _itrap = None
    if _itrap is not None:
        _itrap.argtypes = [ct.c_void_p, ct.c_int, ct.c_double, ct.c_double,
                           ct.c_int, ct.c_double, ct.c_double, ct.c_double]
        _itrap.restype = ct.c_int

    # ABI 7 补充：界面陷阱侧别，旧 DLL 可以没有
    try:
        _itrap_side = lib.pvk_set_iface_trap_side
    except AttributeError:
        _itrap_side = None
    if _itrap_side is not None:
        _itrap_side.argtypes = [ct.c_void_p, ct.c_int, ct.c_double,
                                ct.c_double, ct.c_int, ct.c_double,
                                ct.c_double, ct.c_double, ct.c_int]
        _itrap_side.restype = ct.c_int

    try:
        _itrap_mode = lib.pvk_set_iface_trap_mode
    except AttributeError:
        _itrap_mode = None
    if _itrap_mode is not None:
        _itrap_mode.argtypes = [ct.c_void_p, ct.c_int]
        _itrap_mode.restype = ct.c_int

    # ABI 7：体陷阱薄层
    try:
        _bslab = lib.pvk_set_bulk_trap_slab
    except AttributeError:
        _bslab = None
    try:
        _bslab_mode = lib.pvk_set_bulk_trap_slab_mode
    except AttributeError:
        _bslab_mode = None
    if _bslab_mode is not None:
        _bslab_mode.argtypes = [ct.c_void_p, ct.c_int]
        _bslab_mode.restype = ct.c_int
    if _bslab is not None:
        _bslab.argtypes = [ct.c_void_p, ct.c_int, ct.c_double, ct.c_double,
                           ct.c_double, ct.c_int, ct.c_double, ct.c_double,
                           ct.c_double]
        _bslab.restype = ct.c_int

    # 接触模型（ABI 兼容新增）
    try:
        _cmode = lib.pvk_set_contact_mode
    except AttributeError:
        _cmode = None
    if _cmode is not None:
        _cmode.argtypes = [ct.c_void_p, ct.c_int]
        _cmode.restype = ct.c_int

    # ABI 7：可动离子迁移（旧 DLL 可以没有）
    try:
        _ionset = lib.pvk_set_ion_migration
    except AttributeError:
        _ionset = None
    if _ionset is not None:
        _ionset.argtypes = [ct.c_void_p, ct.c_int, ct.c_double,
                            ct.c_double, ct.c_double]
        _ionset.restype = ct.c_int
    try:
        _ionprof = lib.pvk_set_ion_profile
    except AttributeError:
        _ionprof = None
    if _ionprof is not None:
        _ionprof.argtypes = [ct.c_void_p, ct.c_int,
                             ct.POINTER(ct.c_double)]
        _ionprof.restype = ct.c_int
    try:
        _ionget = lib.pvk_get_ion_profile
    except AttributeError:
        _ionget = None
    if _ionget is not None:
        _ionget.argtypes = [ct.c_void_p, ct.c_int,
                            ct.POINTER(ct.c_double)]
        _ionget.restype = ct.c_int
    try:
        _ionstep = lib.pvk_ion_step
    except AttributeError:
        _ionstep = None
    if _ionstep is not None:
        _ionstep.argtypes = [ct.c_void_p, ct.c_double]
        _ionstep.restype = ct.c_int

    # ABI 9（B35）：有机太阳电池模型（opt-in，旧 DLL 可以没有）
    try:
        _org = lib.pvk_set_organic
    except AttributeError:
        _org = None
    if _org is not None:
        _org.argtypes = [ct.c_void_p, ct.c_int, ct.c_int,
                         ct.c_double, ct.c_double, ct.c_double,
                         ct.c_double, ct.c_double, ct.c_double]
        _org.restype = ct.c_int
    try:
        _orggen = lib.pvk_set_organic_gen
    except AttributeError:
        _orggen = None
    if _orggen is not None:
        _orggen.argtypes = [ct.c_void_p, ct.c_int, ct.c_double]
        _orggen.restype = ct.c_int

    # ABI 10（B36）：内部浮动复合接触（opt-in，旧 DLL 可以没有）
    try:
        _fr = lib.pvk_set_float_recomb
    except AttributeError:
        _fr = None
    if _fr is not None:
        _fr.argtypes = [ct.c_void_p, ct.c_int, ct.c_double]
        _fr.restype = ct.c_int

    # ABI 10（B36）：逐节点光生率注入（opt-in，旧 DLL 可以没有）
    try:
        _gp = lib.pvk_set_gen_profile
    except AttributeError:
        _gp = None
    if _gp is not None:
        _gp.argtypes = [ct.c_void_p, ct.c_int, ct.POINTER(ct.c_double)]
        _gp.restype = ct.c_int

    # ── mesh.h ─────────────────────────────────────────────────────────
    lib.pvk_build_mesh.argtypes  = [ct.c_void_p, ct.POINTER(st.Device)]
    lib.pvk_build_mesh.restype   = ct.c_int

    lib.pvk_node_count.argtypes  = [ct.c_void_p]
    lib.pvk_node_count.restype   = ct.c_int

    lib.pvk_get_x.argtypes       = [ct.c_void_p, ct.POINTER(ct.c_double), ct.c_int]
    lib.pvk_get_x.restype        = ct.c_int

    # ── physics.h ──────────────────────────────────────────────────────
    lib.pvk_get_field.argtypes   = [ct.c_void_p, ct.c_int, ct.POINTER(ct.c_double), ct.c_int]
    lib.pvk_get_field.restype    = ct.c_int

    # ── optics.h ───────────────────────────────────────────────────────
    lib.pvk_optics_compute.argtypes = [
        ct.c_void_p,
        ct.POINTER(st.Device),
        ct.POINTER(st.OpticsIn),
        ct.POINTER(ct.c_double),   # out_absorb_spectrum (可 NULL)
        ct.POINTER(ct.c_double),   # out_gen_profile     (可 NULL)
    ]
    lib.pvk_optics_compute.restype  = ct.c_int

    # ── solver.h ────────────────────────────────────────────────────────
    lib.pvk_set_solver_opts.argtypes = [ct.c_void_p, ct.POINTER(st.SolverOpts)]
    lib.pvk_set_solver_opts.restype  = ct.c_int

    lib.pvk_solve_dc.argtypes = [
        ct.c_void_p,
        ct.POINTER(st.Device),
        ct.POINTER(st.OpticsIn),
        ct.POINTER(st.Bias),
        ct.POINTER(st.SolveInfo),
    ]
    lib.pvk_solve_dc.restype  = ct.c_int

    # sweep callback 类型
    CB_TYPE = ct.CFUNCTYPE(ct.c_int, ct.c_void_p, ct.POINTER(st.SolveInfo))

    lib.pvk_sweep_dc.argtypes = [
        ct.c_void_p,
        ct.POINTER(st.Device),
        ct.POINTER(st.OpticsIn),
        ct.POINTER(st.Bias),
        ct.c_double, ct.c_double, ct.c_int,
        ct.c_void_p,     # pvk_point_cb —— 可 NULL
        ct.c_void_p,
        ct.POINTER(st.SolveInfo),
    ]
    lib.pvk_sweep_dc.restype  = ct.c_int

    # 失败点救援（opt-in 加法符号，旧 DLL 可以没有）
    try:
        _rescue = lib.pvk_set_rescue
    except AttributeError:
        _rescue = None
    if _rescue is not None:
        _rescue.argtypes = [ct.c_void_p, ct.c_int]
        _rescue.restype  = ct.c_int


# ───────────────────────────────────────────────────────────────────────
# PvkLib — 顶层封装，隐藏 argtypes/restype 的底层细节
# ───────────────────────────────────────────────────────────────────────

class PvkLib:
    """持有已加载 libpvk 的句柄，提供高级 Python 友好 API。

    用法::

        lib = PvkLib()
        ctx = lib.create()
        lib.solve_dc(ctx, dev, opt, bias, out)
        lib.destroy(ctx)
    """

    def __init__(self, path: Optional[str] = None):
        if path:
            self._lib = ct.CDLL(path)
        else:
            self._lib = locate_and_load()
        bind_signatures(self._lib)
        self._verify_abi()

    # ── internal ──────────────────────────────────────────────────
    def _verify_abi(self) -> None:
        actual = self._lib.pvk_abi_version()
        if actual != PVK_ABI_VERSION:
            raise ABIError(
                f"C library reports ABI v{actual}, Python expects v{PVK_ABI_VERSION}. "
                f"Rebuild C library or update python/pvsim/kernel/structs.py."
            )

    def _last_err_str(self, ctx: int) -> str:
        buf = ct.create_string_buffer(512)
        rc = self._lib.pvk_last_error(ctx, buf, 512)
        return buf.value.decode("utf-8") if rc > 0 else "PVK_OK"

    def _check(self, ctx: int, rc: int, op: str) -> None:
        if rc != 0:
            msg = self._last_err_str(ctx)
            code_name = ERROR_CODES.get(rc, f"PVK_UNKNOWN({rc})")
            raise RuntimeError(f"pvk_{op} → {code_name}: {msg}")

    # ── lifecycle ────────────────────────────────────────────────
    def create(self) -> int:
        """返回 ctx handle（int 形式，ctypes 自动）。"""
        ctx = self._lib.pvk_create(None, None)   # log_cb=NULL, user=NULL
        if ctx is None or ctx == 0:
            raise RuntimeError("pvk_create returned NULL ctx")
        return int(ctx)

    def destroy(self, ctx: int) -> None:
        self._lib.pvk_destroy(ctx)

    # ── mesh ─────────────────────────────────────────────────────
    def build_mesh(self, ctx: int, dev: st.Device) -> None:
        rc = self._lib.pvk_build_mesh(ctx, ct.byref(dev))
        self._check(ctx, rc, "build_mesh")

    def node_count(self, ctx: int) -> int:
        return int(self._lib.pvk_node_count(ctx))

    def get_x(self, ctx: int, n: int) -> list[float]:
        out = (ct.c_double * n)()
        rc = self._lib.pvk_get_x(ctx, out, n)
        self._check(ctx, rc, "get_x")
        return list(out)

    # ── model export ─────────────────────────────────────────────
    def export_model(self, ctx: int, n: int) -> dict:
        """导出 C 端 model 数组（与求解器内部离散完全一致）。

        返回 dict：x_nm/x_cm, eps, chis, egs, Nc, Nv, ni, Nd, Na,
        hc, node_layer, u_ref。
        """
        fn = getattr(self._lib, "pvk_export_model", None)
        if fn is None:
            raise RuntimeError("libpvk 不含 pvk_export_model，需重新构建内核")
        dbl = lambda: (ct.c_double * n)()
        x_cm, eps, chis, egs = dbl(), dbl(), dbl(), dbl()
        Nc, Nv, ni, Nd, Na, hc = dbl(), dbl(), dbl(), dbl(), dbl(), dbl()
        node_layer = (ct.c_int * n)()
        u_ref = ct.c_double(0.0)
        rc = fn(ctx, n, x_cm, eps, chis, egs, Nc, Nv, ni, Nd, Na, hc,
                node_layer, ct.byref(u_ref))
        self._check(ctx, rc, "export_model")
        return {
            "x_cm": list(x_cm),
            "x_nm": [v * 1e7 for v in x_cm],
            "eps": list(eps),
            "chis": list(chis),
            "egs": list(egs),
            "Nc": list(Nc),
            "Nv": list(Nv),
            "ni": list(ni),
            "Nd": list(Nd),
            "Na": list(Na),
            "hc": list(hc),
            "node_layer": list(node_layer),
            "u_ref": float(u_ref.value),
        }

    # ── interface sheet (ABI 7-lite) ─────────────────────────────
    def set_iface_sheet(self, ctx: int, layer: int, N_it_cm2: float) -> None:
        """固定界面面电荷：layer 为界面左侧层号，N_it_cm2 为净面密度
        (#/cm²)，负值 = 受主型负电荷；layer<0 或 N=0 关闭。"""
        fn = getattr(self._lib, "pvk_set_iface_sheet", None)
        if fn is None:
            raise RuntimeError("libpvk 不含 pvk_set_iface_sheet，需重新构建内核")
        rc = fn(ctx, int(layer), float(N_it_cm2))
        self._check(ctx, rc, "set_iface_sheet")

    def set_iface_trap(self, ctx: int, layer: int, N_it_cm2: float,
                       Et_eV: float, kind: int = 0,
                       sig_n_cm2: float = 1e-15,
                       sig_p_cm2: float = 1e-15,
                       degen: float = 1.0, side: int = 0) -> None:
        """界面态占据自洽：Et 相对 Ev，kind 0=acceptor/1=donor。
        side 0=右侧节点（默认），1=左侧节点。"""
        fn = getattr(self._lib, "pvk_set_iface_trap_side", None)
        if fn is not None:
            rc = fn(ctx, int(layer), float(N_it_cm2), float(Et_eV),
                    int(kind), float(sig_n_cm2), float(sig_p_cm2),
                    float(degen), int(side))
            self._check(ctx, rc, "set_iface_trap_side")
            return
        if int(side) != 0:
            raise RuntimeError("libpvk 不含 pvk_set_iface_trap_side，"
                               "无法指定侧别，需重新构建内核")
        fn = getattr(self._lib, "pvk_set_iface_trap", None)
        if fn is None:
            raise RuntimeError("libpvk 不含 pvk_set_iface_trap，需重新构建内核")
        rc = fn(ctx, int(layer), float(N_it_cm2), float(Et_eV),
                int(kind), float(sig_n_cm2), float(sig_p_cm2),
                float(degen))
        self._check(ctx, rc, "set_iface_trap")

    def set_iface_trap_mode(self, ctx: int, mode: int = 0) -> None:
        """0=Q+R（默认），1=仅 R_it，2=仅 Q_it。"""
        fn = getattr(self._lib, "pvk_set_iface_trap_mode", None)
        if fn is None:
            if int(mode) != 0:
                raise RuntimeError("libpvk 不含 pvk_set_iface_trap_mode，"
                                   "需重新构建内核")
            return
        rc = fn(ctx, int(mode))
        self._check(ctx, rc, "set_iface_trap_mode")

    def set_bulk_trap_slab(self, ctx: int, layer: int, depth_nm: float,
                           Nt_cm3: float, Et_eV: float, kind: int = 0,
                           sig_n_cm2: float = 1e-15,
                           sig_p_cm2: float = 1e-15,
                           degen: float = 1.0) -> None:
        """界面附近体陷阱薄层（depth 从该层起点算起）。"""
        fn = getattr(self._lib, "pvk_set_bulk_trap_slab", None)
        if fn is None:
            raise RuntimeError("libpvk 不含 pvk_set_bulk_trap_slab，需重新构建内核")
        rc = fn(ctx, int(layer), float(depth_nm), float(Nt_cm3),
                float(Et_eV), int(kind), float(sig_n_cm2),
                float(sig_p_cm2), float(degen))
        self._check(ctx, rc, "set_bulk_trap_slab")

    def set_bulk_trap_slab_mode(self, ctx: int, mode: int = 0) -> None:
        """0=Q+R（默认），1=仅 R，2=仅 Q。"""
        fn = getattr(self._lib, "pvk_set_bulk_trap_slab_mode", None)
        if fn is None:
            if int(mode) != 0:
                raise RuntimeError("libpvk 不含 pvk_set_bulk_trap_slab_mode，"
                                   "需重新构建内核")
            return
        rc = fn(ctx, int(mode))
        self._check(ctx, rc, "set_bulk_trap_slab_mode")

    def set_contact_mode(self, ctx: int, mode: int) -> None:
        """0=选择性 cpl（默认），1=cpl 层两端 QFL 都钉（欧姆）。"""
        fn = getattr(self._lib, "pvk_set_contact_mode", None)
        if fn is None:
            raise RuntimeError("libpvk 不含 pvk_set_contact_mode，需重新构建内核")
        rc = fn(ctx, int(mode))
        self._check(ctx, rc, "set_contact_mode")

    def set_rescue(self, ctx: int, mode: int = 1) -> None:
        """失败点救援开关（0=关，1=开；需内核含 pvk_set_rescue）。"""
        fn = getattr(self._lib, "pvk_set_rescue", None)
        if fn is None:
            raise RuntimeError("libpvk 不含 pvk_set_rescue，需重新构建内核")
        rc = fn(ctx, int(mode))
        self._check(ctx, rc, "set_rescue")

    # ── 有机太阳电池（ABI 9 / B35，opt-in） ──────────────────────
    def set_organic(self, ctx: int, layer: int, flags: int,
                    a_singlet_nm: float, s_binding_eV: float,
                    knrs_s: float, taus_s: float,
                    qe_exciton: float, rst_exciton: float) -> None:
        """配置有机层参数：layer 0-based 或 -1=全部非接触层，
        flags=PVK_ORG_LANGEVIN|PVK_ORG_SINGLET|PVK_ORG_S_DISSOC。"""
        fn = getattr(self._lib, "pvk_set_organic", None)
        if fn is None:
            raise RuntimeError("libpvk 不含 pvk_set_organic，需重新构建内核")
        rc = fn(ctx, int(layer), int(flags), float(a_singlet_nm),
                float(s_binding_eV), float(knrs_s), float(taus_s),
                float(qe_exciton), float(rst_exciton))
        self._check(ctx, rc, "set_organic")

    def set_organic_gen(self, ctx: int, layer: int, G_cm3s: float) -> None:
        """常数光生率 G_ph（cm⁻³ s⁻¹）覆写该层 optics 产生率。"""
        fn = getattr(self._lib, "pvk_set_organic_gen", None)
        if fn is None:
            raise RuntimeError("libpvk 不含 pvk_set_organic_gen，需重新构建内核")
        rc = fn(ctx, int(layer), float(G_cm3s))
        self._check(ctx, rc, "set_organic_gen")

    # ── 内部浮动复合接触（ABI 10 / B36，opt-in） ─────────────────
    def set_float_recomb(self, ctx: int, layer: int, R_j: float = 0.0) -> None:
        """层间界面（layer 与 layer+1 之间）浮动复合节点：φn=φp=V_j，
        净电流=0；R_j 仅支持 0（理想浮动节点，Atlas resist=1e16 极限）。"""
        fn = getattr(self._lib, "pvk_set_float_recomb", None)
        if fn is None:
            raise RuntimeError("libpvk 不含 pvk_set_float_recomb，需重新构建内核")
        rc = fn(ctx, int(layer), float(R_j))
        self._check(ctx, rc, "set_float_recomb")

    # ── ABI 10（B36）：逐节点光生率注入（opt-in） ─────────────────
    def set_gen_profile(self, ctx: int, G_cm3s) -> None:
        """直接注入逐节点光生率 G[i]（cm⁻³ s⁻¹），跳过 optics；None 关闭。"""
        fn = getattr(self._lib, "pvk_set_gen_profile", None)
        if fn is None:
            raise RuntimeError("libpvk 不含 pvk_set_gen_profile，需重新构建内核")
        if G_cm3s is None:
            rc = fn(ctx, 0, None)
        else:
            vals = [float(x) for x in G_cm3s]
            arr = (ct.c_double * len(vals))(*vals)
            rc = fn(ctx, len(vals), arr)
        self._check(ctx, rc, "set_gen_profile")

    # ── 可动离子迁移（ABI 7） ─────────────────────────────────────
    def set_ion_migration(self, ctx: int, layer: int, z: float,
                          D_cm2s: float, c0_cm3: float) -> None:
        """配置单一可动离子：layer 为可动层号，z=+1/-1（z=0 为纯扩散诊断），
        D 单位 cm²/s，c0 单位 cm⁻³（层内均匀初值，层外 0）。layer<0 或
        D/c0<=0 关闭。"""
        fn = getattr(self._lib, "pvk_set_ion_migration", None)
        if fn is None:
            raise RuntimeError("libpvk 不含 pvk_set_ion_migration，需重新构建内核")
        rc = fn(ctx, int(layer), float(z), float(D_cm2s), float(c0_cm3))
        self._check(ctx, rc, "set_ion_migration")

    def set_ion_profile(self, ctx: int, c_cm3) -> None:
        """覆盖离子剖面（长度必须等于 node_count；层外自动清零）。"""
        fn = getattr(self._lib, "pvk_set_ion_profile", None)
        if fn is None:
            raise RuntimeError("libpvk 不含 pvk_set_ion_profile，需重新构建内核")
        vals = [float(v) for v in c_cm3]
        arr = (ct.c_double * len(vals))(*vals)
        rc = fn(ctx, len(vals), arr)
        self._check(ctx, rc, "set_ion_profile")

    # ── 逐节点掺杂剖面（B24，ABI 7 加法符号） ─────────────────────
    def set_doping_profile(self, ctx: int, nd_cm3, na_cm3) -> None:
        """设置逐节点 Nd/Na 剖面（cm⁻³；长度相等且 >0，需在 build_mesh
        之后调用且长度 == node_count）。深拷贝保存在 ctx；再次调用替换。"""
        fn = getattr(self._lib, "pvk_set_doping_profile", None)
        if fn is None:
            raise RuntimeError("libpvk 不含 pvk_set_doping_profile，需重新构建内核")
        nd = [float(v) for v in nd_cm3]
        na = [float(v) for v in na_cm3]
        if len(nd) != len(na) or len(nd) == 0:
            raise ValueError("nd_cm3/na_cm3 长度需相等且 >0")
        arr_nd = (ct.c_double * len(nd))(*nd)
        arr_na = (ct.c_double * len(na))(*na)
        rc = fn(ctx, len(nd), arr_nd, arr_na)
        self._check(ctx, rc, "set_doping_profile")

    def get_ion_profile(self, ctx: int, n: int) -> list[float]:
        """导出节点离子浓度（cm⁻³）。"""
        fn = getattr(self._lib, "pvk_get_ion_profile", None)
        if fn is None:
            raise RuntimeError("libpvk 不含 pvk_get_ion_profile，需重新构建内核")
        out = (ct.c_double * n)()
        rc = fn(ctx, int(n), out)
        self._check(ctx, rc, "get_ion_profile")
        return [float(v) for v in out]

    def ion_step(self, ctx: int, dt_s: float) -> None:
        """用上一次 solve_dc 收敛的 ψ 隐式推进一步离子连续性。"""
        fn = getattr(self._lib, "pvk_ion_step", None)
        if fn is None:
            raise RuntimeError("libpvk 不含 pvk_ion_step，需重新构建内核")
        rc = fn(ctx, float(dt_s))
        self._check(ctx, rc, "ion_step")

    # ── field getter ──────────────────────────────────────────────
    def get_field(self, ctx: int, field_id: int, n: int) -> list[float]:
        out = (ct.c_double * n)()
        rc = self._lib.pvk_get_field(ctx, field_id, out, n)
        self._check(ctx, rc, "get_field")
        return list(out)

    # ── solver opts ───────────────────────────────────────────────
    def set_solver_opts(self, ctx: int, opts: st.SolverOpts) -> None:
        rc = self._lib.pvk_set_solver_opts(ctx, ct.byref(opts))
        self._check(ctx, rc, "set_solver_opts")

    # ── optics ────────────────────────────────────────────────────
    def optics_compute(self, ctx: int, dev: st.Device, opt: st.OpticsIn) -> None:
        rc = self._lib.pvk_optics_compute(
            ctx, ct.byref(dev), ct.byref(opt),
            None, None
        )
        self._check(ctx, rc, "optics_compute")

    # ── solve ─────────────────────────────────────────────────────
    def solve_dc(self, ctx: int, dev: st.Device, opt: st.OpticsIn,
                 bias: st.Bias) -> st.SolveInfo:
        info = st.SolveInfo()
        rc = self._lib.pvk_solve_dc(ctx, ct.byref(dev), ct.byref(opt),
                                    ct.byref(bias), ct.byref(info))
        self._check(ctx, rc, "solve_dc")
        return info

    def sweep_dc(self, ctx: int, dev: st.Device, opt: st.OpticsIn,
                 bias: st.Bias, v_start: float, v_stop: float,
                 n_points: int) -> list[st.SolveInfo]:
        arr = (st.SolveInfo * n_points)()
        rc = self._lib.pvk_sweep_dc(
            ctx, ct.byref(dev), ct.byref(opt), ct.byref(bias),
            v_start, v_stop, n_points,
            None, None,      # cb / cb_user —— 首期 Python 端不做进度回调
            arr,
        )
        self._check(ctx, rc, "sweep_dc")
        # 手动拷贝避免 ctypes array → list 自动转换可能的内存问题
        return [st.SolveInfo.from_buffer_copy(arr[i]) for i in range(n_points)]
