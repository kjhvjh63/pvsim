"""Simulator — 把 ProblemSpec / SweepPlan 串成一次完整求解。

三层职责划分：

* ``ProblemSpec``：一次求解的全部输入（本次研究的一个"点"）；
* ``SweepPlan``：一次研究的展开规则，产出若干 ``PlanStep``；
* ``Simulator``：只负责"给定一个 spec，调内核，装出 SimResult"，
  外加 ``run_plan`` 把 plan 的每个 step 依次跑一遍。

当前实现按偏压网格逐点调 ``pvk_solve_dc``（而不是一次性
``pvk_sweep_dc``），原因是：

1. 内核的 ctx 只保留最后一次求解的场量，逐点调才能在 Python 侧
   累积"点 × 网格"的二维场表；
2. 每个点都能立即回调进度钩子（GUI 进度条数据源）；
3. 等内核内部 continuation 落地后，这里可以无缝切换到
   ``pvk_sweep_dc`` 而不影响上层 API。
"""

from __future__ import annotations

import math
from dataclasses import dataclass, fields
from datetime import datetime
from typing import Any, Dict, Mapping, Optional, Protocol, Sequence, Tuple

import numpy as np

from ..kernel import structs as st
from ..param.schema import ProblemSpec, SpecError, SweepPlan

# 与 pvk.h 的 pvk_log_level 对齐
LOG_DEBUG = 0
LOG_INFO = 1
LOG_WARN = 2
LOG_ERROR = 3


# ---------------------------------------------------------------------------
# 进度钩子
# ---------------------------------------------------------------------------

class ProgressHook(Protocol):
    """GUI / CLI 观察求解进度的接口。两个方法都按需实现即可。"""

    def on_point(self, index: int, total: int, point: "SolvePoint") -> None:
        """每完成一个偏压点回调一次（index 从 0 起）。"""

    def on_log(self, level: int, message: str) -> None:
        """日志/警告回调。"""


def _emit(hook: Optional[ProgressHook], method: str, *args: Any) -> None:
    """安全地调用钩子方法——钩子可以只实现其中一部分。"""
    if hook is None:
        return
    fn = getattr(hook, method, None)
    if fn is not None:
        fn(*args)


def _emit_log(hook: Optional[ProgressHook], level: int, message: str) -> None:
    _emit(hook, "on_log", level, message)


# ---------------------------------------------------------------------------
# 结果类型
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class SolvePoint:
    """单个偏压点的求解摘要（不持有 ctypes 对象）。"""

    index:      int
    V:          float
    J_mA_cm2:   float
    converged:  bool
    residual:   float
    iterations: int

    def __str__(self) -> str:
        return (f"V={self.V:.4f} V, J={self.J_mA_cm2:.4g} mA/cm², "
                f"conv={self.converged}, it={self.iterations}")


@dataclass(frozen=True)
class FieldTable:
    """场量表：``data[name]`` 形状 ``(n_points, n_node)``。

    ``x_nm`` 是网格坐标（nm）。数组由 Simulator 填好后不再修改；
    dataclass 本身 frozen，但内部是 ndarray —— 调用方按只读约定使用。
    """

    x_nm: np.ndarray
    data: Mapping[str, np.ndarray]

    @property
    def n_points(self) -> int:
        if not self.data:
            return 0
        return int(next(iter(self.data.values())).shape[0])

    @property
    def n_node(self) -> int:
        return int(self.x_nm.size)

    @property
    def names(self) -> Tuple[str, ...]:
        return tuple(self.data.keys())

    def __getitem__(self, name: str) -> np.ndarray:
        return self.data[name]

    def get(self, name: str, default: Optional[np.ndarray] = None) -> Optional[np.ndarray]:
        return self.data.get(name, default)

    def at(self, point_index: int) -> Dict[str, np.ndarray]:
        """取某个偏压点上的全部剖面。"""
        return {name: arr[point_index, :] for name, arr in self.data.items()}


@dataclass(frozen=True)
class JVData:
    """J-V 曲线 + 四个常用指标。

    符号约定（与漂移扩散代码一致）：``J`` 是 anode→cathode 方向的电流
    密度，光照下短路时 ``J < 0``，所以对外报的 ``Jsc = -J(V=0) > 0``，
    功率 ``P = -J·V``。

    过零缺失（例如全零场、或者扫描没覆盖到 Voc）时 ``Voc = nan``；
    过零点两侧的收敛点相距超过 2 个网格步长时也报 ``nan``（断档保护：
    中间隔着未收敛点时，跨档插值会给出貌似合理的伪 Voc）；
    ``Voc`` 或 ``Jsc`` 非正时 ``FF = nan``；``Pmax <= 0`` 时
    ``PCE = nan``。绝不拿扫描终点冒充 Voc。
    """

    V:            np.ndarray
    J:            np.ndarray
    Jsc:          float
    Voc:          float
    FF:           float
    PCE:          float
    Pmax_mW_cm2:  float
    pin_mW_cm2:   float

    @classmethod
    def from_points(cls, V: Sequence[float], J: Sequence[float],
                    pin_mW_cm2: float,
                    converged: Optional[Sequence[bool]] = None) -> "JVData":
        Varr = np.asarray(V, dtype=float).ravel()
        Jarr = np.asarray(J, dtype=float).ravel()
        nan = float("nan")
        pin = float(pin_mW_cm2)

        if Varr.size == 0 or Varr.size != Jarr.size:
            return cls(Varr, Jarr, nan, nan, nan, nan, nan, pin)

        order = np.argsort(Varr)
        Vs, Js = Varr[order], Jarr[order]
        if converged is None:
            ok = np.ones(Vs.size, dtype=bool)
        else:
            ok = np.asarray(converged, dtype=bool).ravel()[order]
            if ok.size != Vs.size:
                ok = np.ones(Vs.size, dtype=bool)

        # 只认收敛点：未收敛点带的是上一个收敛点的冻结 J，放到它自己的
        # 偏压上会把曲线抹平（扫描在 Voc 附近断档时尤其致命）。
        Vc, Jc = Vs[ok], Js[ok]

        # Jsc：V=0 处线性插值，取 −J
        if Vc.size >= 2 and Vc[0] <= 0.0 <= Vc[-1]:
            j0 = float(np.interp(0.0, Vc, Jc))
        elif Vc.size > 0:
            j0 = float(Jc[int(np.argmin(np.abs(Vc)))])
        else:
            j0 = nan
        Jsc = (0.0 if j0 == 0.0 else -j0) if math.isfinite(j0) else nan

        # Voc：J 由负穿越到正的第一个交点（线性插值）。
        # 断档保护：跨点间距超过 2 个网格步长时不插值。扫描在 Voc 附近
        # 有未收敛点、隔了几个点才又收敛时，跨档直线会给一个貌似合理的
        # 伪 Voc（例如 -5 mA@1.32 V 直接连 +174 mA@1.44 V，插出 1.42 V）。
        dV = np.diff(Vs)
        step = float(np.median(dV)) if dV.size else 0.0
        Voc = nan
        for i in range(Vc.size - 1):
            if not (Jc[i] < 0.0 <= Jc[i + 1]):
                continue
            gap = Vc[i + 1] - Vc[i]
            if step > 0.0 and gap > 2.0 * step * (1.0 + 1e-9):
                break
            d = Jc[i + 1] - Jc[i]
            t = (-Jc[i] / d) if d != 0.0 else 0.5
            Voc = float(Vc[i] + t * gap)
            break

        # Pmax：只在 V>0 且收敛的点上取 -J·V 的最大值
        Pmax = nan
        mask = (Vc > 0.0)
        if np.any(mask):
            Pmax = float(np.max(-Jc[mask] * Vc[mask]))

        FF = nan
        if (math.isfinite(Voc) and Voc > 0.0
                and Jsc > 0.0
                and math.isfinite(Pmax) and Pmax > 0.0):
            FF = Pmax / (Jsc * Voc)

        PCE = nan
        if pin > 0.0 and math.isfinite(Pmax) and Pmax > 0.0:
            PCE = Pmax / pin * 100.0

        return cls(Vs, Js, float(Jsc), float(Voc), float(FF),
                   float(PCE), float(Pmax), pin)

    def summary(self) -> str:
        def _f(x: float, unit: str = "") -> str:
            return "—" if not math.isfinite(x) else f"{x:.4g}{unit}"
        return (f"Jsc={_f(self.Jsc, ' mA/cm²')}, Voc={_f(self.Voc, ' V')}, "
                f"FF={_f(self.FF)}, PCE={_f(self.PCE, '%')}")


@dataclass(frozen=True)
class SimResult:
    """一次求解的完整产物（viz / dataio / gui 只认这个类型）。"""

    run_id:  str
    spec:    ProblemSpec
    points:  Tuple[SolvePoint, ...]
    fields:  FieldTable
    jv:      JVData
    model:   Optional[dict] = None
    continuation: Optional[dict] = None

    @property
    def converged(self) -> bool:
        return all(p.converged for p in self.points)

    @property
    def V(self) -> np.ndarray:
        return np.asarray([p.V for p in self.points], dtype=float)

    @property
    def J(self) -> np.ndarray:
        return np.asarray([p.J_mA_cm2 for p in self.points], dtype=float)

    def summary(self) -> str:
        n_conv = sum(1 for p in self.points if p.converged)
        return (f"{self.run_id}: {len(self.points)} 点（收敛 {n_conv}） "
                f"{self.jv.summary()}")


@dataclass(frozen=True)
class PlanRun:
    """扫描计划里的一步 + 它的求解结果。"""

    label:  str
    result: SimResult


# ---------------------------------------------------------------------------
# 高偏压 continuation（opt-in）
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class ContinuationConfig:
    """逐点扫描的失败重试配置（默认关闭，不影响常规路径）。

    当前策略是 copt（辐射复合系数 B，cm³/s）homotopy：某点不收敛时，
    把模型层（is_gen 且 Eg>0、τ>0、目标 B=0）的 b_rad 抬到
    ``copt_seed``，再按阶梯逐级压回目标值。每一级都用上一级的解暖启动，
    最后一级必须在该点的目标 copt 上收敛才接受，因此最终解仍是目标模型
    方程的解。某个点重试成功后进入 sticky 模式：后续点先抬 copt 求解、
    再压回目标，避免每个点都先失败一次并触发内核冷启动重试。

    失败点按多个阶梯依次尝试（先粗后细、再放宽迭代预算）：
    ``(copt_ratio, copt_steps, max_iter)``、``(fine_ratio, fine_steps,
    max_iter)``、以及 max_iter 的 2×/4× 版本。每次尝试前把状态退回
    上一个收敛点，避免把失败阶梯的中间解带进来。

    ``max_iter`` 是 continuation 期间（sticky 与各阶梯）的迭代下限；
    只放宽迭代预算，不改残差容差与任何物理参数。
    """

    copt_seed: float = 1e-9
    copt_ratio: float = 0.1
    copt_steps: int = 5
    fine_ratio: float = 0.5
    fine_steps: int = 12
    max_iter: int = 800

    def __post_init__(self) -> None:
        if not (self.copt_seed > 0.0 and math.isfinite(self.copt_seed)):
            raise ValueError("continuation.copt_seed 必须 > 0")
        for name, r in (("copt_ratio", self.copt_ratio),
                        ("fine_ratio", self.fine_ratio)):
            if not (0.0 < r < 1.0):
                raise ValueError(f"continuation.{name} 必须在 (0, 1)")
        if self.copt_steps < 1 or self.fine_steps < 1:
            raise ValueError("continuation.copt_steps/fine_steps 必须 >= 1")
        if self.max_iter < 1:
            raise ValueError("continuation.max_iter 必须 >= 1")

    def schedules(self) -> Tuple[Tuple[float, int, int], ...]:
        """失败点阶梯 (ratio, steps, max_iter)，按尝试顺序。"""
        base = (self.copt_ratio, self.copt_steps)
        fine = (self.fine_ratio, self.fine_steps)
        return (
            (base[0], base[1], self.max_iter),
            (fine[0], fine[1], self.max_iter),
            (base[0], base[1], 2 * self.max_iter),
            (fine[0], fine[1], 2 * self.max_iter),
            (base[0], base[1], 4 * self.max_iter),
        )

    @classmethod
    def from_value(cls, value: Any) -> Optional["ContinuationConfig"]:
        if value is None or value is False:
            return None
        if value is True:
            return cls()
        if isinstance(value, Mapping):
            known = {f.name for f in fields(cls)}
            bad = sorted(set(value) - known)
            if bad:
                raise ValueError(
                    f"continuation 未知字段: {', '.join(bad)}")
            return cls(**dict(value))
        raise TypeError("continuation 需为 None/False/True/dict")


class _CoptContinuation:
    """copt homotopy 的运行时状态；只改 ctypes Layer.b_rad，不动 ABI。"""

    def __init__(self, cfg: ContinuationConfig, dev: Any):
        self.cfg = cfg
        self.target = [float(dev.layers[i].b_rad_cm3_s)
                       for i in range(dev.n_layers)]
        # 只抬目标 B=0 的模型层；输运层/接触层与有目标 B 的层保持原值。
        self.active = [i for i in range(dev.n_layers)
                       if self.target[i] == 0.0
                       and dev.layers[i].Eg_eV > 0.0
                       and dev.layers[i].is_gen
                       and dev.layers[i].taun_s > 0.0
                       and dev.layers[i].taup_s > 0.0]
        self.armed = False
        self.n_homotopy = 0
        self.n_sticky = 0
        self.armed_at: Optional[float] = None

    @property
    def usable(self) -> bool:
        return bool(self.active)

    def _set(self, dev: Any, value: float) -> None:
        for i in self.active:
            dev.layers[i].b_rad_cm3_s = value

    def lift(self, dev: Any, value: Optional[float] = None) -> None:
        self._set(dev, float(self.cfg.copt_seed if value is None else value))

    def restore(self, dev: Any) -> None:
        for i in self.active:
            dev.layers[i].b_rad_cm3_s = self.target[i]

    def homotopy(self, lib: Any, ctx: Any, dev: Any, opt: Any,
                 bias: Any, ratio: float, steps: int) -> Any:
        """按 (ratio, steps) 阶梯压回目标 copt；返回最后一次 info。"""
        info = None
        for k in range(int(steps)):
            self.lift(dev, float(self.cfg.copt_seed) * ratio ** k)
            info = lib.solve_dc(ctx, dev, opt, bias)
            if not info.converged:
                self.restore(dev)
                return info
        self.restore(dev)
        info = lib.solve_dc(ctx, dev, opt, bias)
        return info

    def summary(self) -> dict:
        return {"mode": "copt_homotopy",
                "copt_seed": self.cfg.copt_seed,
                "copt_ratio": self.cfg.copt_ratio,
                "copt_steps": self.cfg.copt_steps,
                "fine_ratio": self.cfg.fine_ratio,
                "fine_steps": self.cfg.fine_steps,
                "layers": list(self.active),
                "homotopy_points": self.n_homotopy,
                "sticky_points": self.n_sticky,
                "armed_at_V": self.armed_at}


# ---------------------------------------------------------------------------
# Simulator
# ---------------------------------------------------------------------------

class Simulator:
    """把 ``ProblemSpec`` 交给 C 内核跑完，装成 ``SimResult``。

    参数
    ----
    lib : PvkLib | None
        已加载的内核绑定对象。``None`` 时首次求解自动加载
        （走 ``PVK_LIB`` 环境变量或源码树 ``csrc/build``）。

    线程模型
    --------
    每次 ``run`` 都新建并销毁一个 ctx，实例本身无可变状态，因此可以
    在 GUI 工作线程里安全使用（同一 ctx 不跨线程）。
    """

    def __init__(self, lib: Optional[Any] = None):
        self._lib = lib

    @property
    def lib(self):
        """惰性加载 libpvk：只有真正要算的时候才碰 DLL。"""
        if self._lib is None:
            from ..kernel.abi import PvkLib
            self._lib = PvkLib()
        return self._lib

    # ----- 单次求解 ------------------------------------------------------
    def run(self, spec: ProblemSpec,
            hook: Optional[ProgressHook] = None,
            run_id: Optional[str] = None,
            return_model: bool = False,
            iface_sheet: Optional[Tuple[int, float]] = None,
            iface_trap: Optional[Tuple[int, ...]] = None,
            bulk_trap_slab: Optional[Tuple[int, ...]] = None,
            contact_mode: int = 0,
            continuation: Optional[Any] = None,
            rescue: bool = False,
            doping_profile: Optional[Any] = None,
            organic: Optional[Mapping[str, Any]] = None,
            float_recomb: Optional[Tuple[int, float]] = None,
            gen_profile: Optional[Any] = None) -> SimResult:
        """按 ``spec.sweep`` 的偏压网格逐点求解，返回 ``SimResult``。

        致命配置错误在碰内核之前就以 ``SpecError`` 抛出；warning 级
        问题通过 ``hook.on_log(LOG_WARN, ...)`` 上报后继续。

        ``return_model=True`` 时额外导出 C 端离散模型数组（eps/chis/
        egs/Nc/Nv/ni/Nd/Na/hc/node_layer/u_ref），挂到
        ``SimResult.model``，供界面/原型脚本与内核逐节点对齐。

        ``iface_sheet=(layer, N_it_cm2)`` 时启用固定界面面电荷：
        layer 为界面左侧层号，N_it_cm2 为净面密度（#/cm²，
        负值=受主型负电荷）。

        ``iface_trap=(layer, N_it_cm2, Et_eV, kind, sig_n, sig_p,
        degen[, side])`` 时启用界面态占据/复合自洽（ABI 7）；Et 相对
        Ev，kind 0=acceptor/1=donor，与 iface_sheet 互斥。side
        0=右侧节点（默认），1=左侧节点（如 Cs2/Cu2O 界面的 VBi）；
        界面面复合 R_it 计入界面节点连续性。

        ``bulk_trap_slab=(layer, depth_nm, Nt_cm3, Et_eV, kind,
        sig_n, sig_p, degen)`` 时启用界面附近体陷阱薄层（ABI 7），
        占据/复合走 ABI6 体 trap 公式。

        ``contact_mode=1`` 把 cpl 接触层两端 QFL 都钉在电极
        （欧姆/无限复合）；默认 0 保持选择性接触。

        ``continuation`` 为 opt-in 的失败点重试：None/False 关闭（默认，
        与旧行为逐位一致）；True 或 dict 走
        :class:`ContinuationConfig` 的 copt homotopy。每个成功重试的
        偏压点最终仍在目标模型参数（copt 不残留抬升值）上收敛。

        ``rescue=True`` 打开内核失败点救援（opt-in，默认关闭；需 DLL
        含 pvk_set_rescue）。失败点用欧姆接触高偏压锚点 + 目标接触
        重试，接到与两侧衔接的连续支；最终解仍在目标 contact_mode 下收敛。

        ``doping_profile``（B24，opt-in，默认 None 逐位不变）设置逐节点
        Nd/Na 剖面：可为可调用对象 ``fn(x_nm: np.ndarray) -> (nd, na)``
        （在 build_mesh 及现有 setter 之后、得到 x_nm 后调用），或直接
        ``(nd, na)`` 数组对；两数组长度必须都等于节点数（校验后经
        pvk_set_doping_profile 生效于整个扫描）。启用后节点掺杂优先于层标量。

        ``organic``（ABI 9 / B35，opt-in，默认 None 逐位不变）为有机太阳
        电池模型配置：``{"layers": [{layer, flags, a_singlet_nm,
        s_binding_eV, knrs_s, taus_s, qe_exciton, rst_exciton}],
        "gen": [{layer, G_cm3s}]}``；在 build_mesh 之后调用
        pvk_set_organic / pvk_set_organic_gen。

        ``float_recomb=(layer, R_j)``（ABI 10 / B36，opt-in，默认 None 逐位
        不变）在层间界面（layer 与 layer+1 之间）插入内部浮动复合节点：
        φn=φp=V_j、净电流=0；R_j 仅支持 0（理想浮动节点）。在 build_mesh
        之后调用 pvk_set_float_recomb。

        ``gen_profile``（ABI 10 / B36，opt-in，默认 None 逐位不变）为逐
        节点光生率数组 G[i]（cm⁻³ s⁻¹，长度=网格节点数）；调用后内核跳过
        光学计算直接使用该剖面（build_mesh 之后调用 pvk_set_gen_profile）。
        """
        fatal, warnings = spec.validate_notes()
        if fatal:
            raise SpecError("ProblemSpec 未通过校验", details=fatal + warnings)
        for w in warnings:
            _emit_log(hook, LOG_WARN, w)

        # ctypes 结构里的字符串挂在 Layer 对象上，必须活到本次 run 结束
        dev, _layers_keepalive = st.device_from_spec(spec.device)
        opt = st.optics_from_spec(spec.optics)
        sopts = st.solver_opts_from_spec(spec.sweep.solver_opts)

        cont_cfg = ContinuationConfig.from_value(continuation)
        cont = None
        if cont_cfg is not None:
            cont = _CoptContinuation(cont_cfg, dev)
            if not cont.usable:
                _emit_log(hook, LOG_INFO,
                          "continuation: 无可抬升的模型层，按常规扫描")
                cont = None

        n_pts = max(1, int(spec.sweep.n_points))
        v_grid = np.linspace(float(spec.sweep.v_start),
                             float(spec.sweep.v_stop), n_pts)
        names = tuple(spec.output.fields)

        ctx = self.lib.create()
        try:
            self.lib.set_solver_opts(ctx, sopts)
            if rescue:
                self.lib.set_rescue(ctx, 1)
            self.lib.build_mesh(ctx, dev)
            if float_recomb is not None:
                # ABI 10（B36，opt-in）：内部浮动复合接触；默认 None 不调用
                fr = (tuple(float_recomb) if isinstance(float_recomb, (tuple, list))
                      else (int(float_recomb.get("layer", -1)),
                            float(float_recomb.get("R_j", 0.0))))
                self.lib.set_float_recomb(
                    ctx, int(fr[0]),
                    float(fr[1]) if len(fr) > 1 else 0.0)
            if gen_profile is not None:
                self.lib.set_gen_profile(ctx, gen_profile)
            if iface_sheet is not None:
                self.lib.set_iface_sheet(ctx, int(iface_sheet[0]),
                                         float(iface_sheet[1]))
            if iface_trap is not None:
                side = int(iface_trap[7]) if len(iface_trap) > 7 else 0
                mode = int(iface_trap[8]) if len(iface_trap) > 8 else 0
                self.lib.set_iface_trap(
                    ctx, int(iface_trap[0]), float(iface_trap[1]),
                    float(iface_trap[2]), int(iface_trap[3]),
                    float(iface_trap[4]), float(iface_trap[5]),
                    float(iface_trap[6]), side)
                self.lib.set_iface_trap_mode(ctx, mode)
            if bulk_trap_slab is not None:
                bmode = int(bulk_trap_slab[8]) if len(bulk_trap_slab) > 8 else 0
                self.lib.set_bulk_trap_slab(
                    ctx, int(bulk_trap_slab[0]), float(bulk_trap_slab[1]),
                    float(bulk_trap_slab[2]), float(bulk_trap_slab[3]),
                    int(bulk_trap_slab[4]), float(bulk_trap_slab[5]),
                    float(bulk_trap_slab[6]), float(bulk_trap_slab[7]))
                self.lib.set_bulk_trap_slab_mode(ctx, bmode)
            if contact_mode:
                self.lib.set_contact_mode(ctx, int(contact_mode))
            if organic:
                # ABI 9（B35，opt-in）：有机模型；默认 None 不调用任何新 setter
                for ent in (organic.get("layers") or []):
                    self.lib.set_organic(
                        ctx, int(ent.get("layer", -1)),
                        int(ent.get("flags", 0)),
                        float(ent.get("a_singlet_nm", 1.0)),
                        float(ent.get("s_binding_eV", 0.0)),
                        float(ent.get("knrs_s", 0.0)),
                        float(ent.get("taus_s", 1e20)),
                        float(ent.get("qe_exciton", 1.0)),
                        float(ent.get("rst_exciton", 1.0)))
                for ent in (organic.get("gen") or []):
                    self.lib.set_organic_gen(
                        ctx, int(ent.get("layer", -1)),
                        float(ent.get("G_cm3s", 0.0)))
            n_node = self.lib.node_count(ctx)
            if n_node < 3:
                raise RuntimeError(f"内核建出的网格只有 {n_node} 个节点")

            x_nm = np.asarray(self.lib.get_x(ctx, n_node), dtype=float) * 1e7
            if doping_profile is not None:
                prof = (doping_profile(x_nm) if callable(doping_profile)
                        else doping_profile)
                try:
                    nd_p, na_p = prof
                except (TypeError, ValueError) as exc:
                    raise ValueError(
                        "doping_profile 需为 (nd, na) 数组对或返回二者的可调用对象"
                    ) from exc
                nd_p = np.asarray(nd_p, dtype=float)
                na_p = np.asarray(na_p, dtype=float)
                if nd_p.shape != (n_node,) or na_p.shape != (n_node,):
                    raise ValueError(
                        f"doping_profile 长度需等于节点数 {n_node}"
                        f"（nd={nd_p.shape}, na={na_p.shape}）")
                self.lib.set_doping_profile(ctx, nd_p, na_p)
            arrays = {name: np.empty((n_pts, n_node), dtype=float)
                      for name in names}

            cont_max_iter: Optional[int] = None

            def _set_cont_opts(max_iter: Optional[int]) -> None:
                """None→基础 opts；int→以该值为 max_iter 下限的 opts。"""
                nonlocal cont_max_iter
                if cont is None or max_iter == cont_max_iter:
                    return
                if max_iter is None:
                    self.lib.set_solver_opts(ctx, sopts)
                else:
                    o = st.solver_opts_from_spec(spec.sweep.solver_opts)
                    o.max_iter = max(int(o.max_iter), int(max_iter))
                    self.lib.set_solver_opts(ctx, o)
                cont_max_iter = max_iter

            points: list = [None] * n_pts

            def _bias(v: float) -> Any:
                return st.bias_from_spec(spec.sweep, float(v))

            def _capture(k: int, info: Any) -> None:
                for name in names:
                    arrays[name][k, :] = self.lib.get_field(
                        ctx, st.FIELD_ID[name], n_node)
                points[k] = SolvePoint(
                    index=k,
                    V=float(v_grid[k]),
                    J_mA_cm2=float(info.J_total_mA_cm2),
                    converged=bool(info.converged),
                    residual=float(info.residual),
                    iterations=int(info.iterations),
                )

            def _emit_point(k: int) -> None:
                _emit(hook, "on_point", k, n_pts, points[k])

            def _recover(v: float) -> bool:
                """把状态退回 v（目标 copt）并确认收敛。"""
                if cont is None:
                    return False
                cont.restore(dev)
                _set_cont_opts(None)
                try:
                    info = self.lib.solve_dc(ctx, dev, opt, _bias(v))
                except Exception:              # noqa: BLE001
                    return False
                return bool(info.converged)

            last_good_v: Optional[float] = None
            k = 0
            while k < n_pts:
                v = float(v_grid[k])
                bias = _bias(v)
                if cont is not None and cont.armed:
                    # sticky：先抬 copt 求一步，再在目标 copt 上收敛。
                    _set_cont_opts(cont.cfg.max_iter)
                    cont.lift(dev)
                    info = self.lib.solve_dc(ctx, dev, opt, bias)
                    cont.restore(dev)
                    if info.converged:
                        info = self.lib.solve_dc(ctx, dev, opt, bias)
                        cont.n_sticky += 1
                else:
                    _set_cont_opts(None)
                    info = self.lib.solve_dc(ctx, dev, opt, bias)

                if cont is not None and not info.converged:
                    # 失败点：按阶梯组合依次重试；每次先退回上一收敛点。
                    for ratio, steps, mi in cont.cfg.schedules():
                        if last_good_v is not None:
                            _recover(last_good_v)
                        _set_cont_opts(mi)
                        info2 = cont.homotopy(self.lib, ctx, dev, opt,
                                              bias, ratio, steps)
                        if info2.converged:
                            info = info2
                            cont.n_homotopy += 1
                            if not cont.armed:
                                cont.armed = True
                                cont.armed_at = v
                            break
                    if not info.converged:
                        cont.restore(dev)
                        _set_cont_opts(None)
                        if last_good_v is not None:
                            _recover(last_good_v)

                if info.converged:
                    last_good_v = v

                _capture(k, info)
                _emit_point(k)
                k += 1

            model = self.lib.export_model(ctx, n_node) if return_model else None
        finally:
            self.lib.destroy(ctx)

        jv = JVData.from_points(v_grid, [p.J_mA_cm2 for p in points],
                                pin_mW_cm2=spec.optics.intensity_mW_cm2,
                                converged=[p.converged for p in points])
        rid = run_id or f"{spec.output.run_name}_{datetime.now():%Y%m%d_%H%M%S}"
        cont_info = None
        if cont is not None:
            cont_info = cont.summary()
            conv_res = [p.residual for p in points if p.converged]
            cont_info["max_residual"] = (max(conv_res) if conv_res else None)
        result = SimResult(
            run_id=rid,
            spec=spec,
            points=tuple(points),
            fields=FieldTable(x_nm=x_nm, data=arrays),
            jv=jv,
            model=model,
            continuation=cont_info,
        )
        _emit_log(hook, LOG_INFO, result.summary())
        if cont is not None and (cont.n_homotopy or cont.n_sticky):
            _emit_log(hook, LOG_INFO,
                      f"{rid}: continuation copt homotopy 重试 "
                      f"{cont.n_homotopy} 点、sticky {cont.n_sticky} 点"
                      f"（seed={cont.cfg.copt_seed:g}, "
                      f"max_iter={cont.cfg.max_iter}）")
        if not result.converged:
            _emit_log(hook, LOG_WARN, f"{rid}: 有偏压点未收敛")
        return result

    # ----- 扫描计划 ------------------------------------------------------
    def run_plan(self, plan: SweepPlan, base_spec: ProblemSpec,
                 hook: Optional[ProgressHook] = None) -> Tuple[PlanRun, ...]:
        """展开 ``plan`` 并逐 step 求解，返回与 step 一一对应的结果。"""
        steps = plan.expand(base_spec)
        out = []
        for i, step in enumerate(steps):
            _emit_log(hook, LOG_INFO, f"[{i + 1}/{len(steps)}] {step.label}")
            out.append(PlanRun(label=step.label, result=self.run(step.spec, hook=hook)))
        return tuple(out)
