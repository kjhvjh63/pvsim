# dir1 solarex02 内核侧 Phase 0：B24 节点掺杂剖面（opt-in 加法 API）

- 仓库：`D:\pvsim-kernel`；分支 `dir1/solarex02-kernel-b24`（自 kernel main `4b8ea1f`，B23 合入后）。
- 目标（solarex02 阶段 ②）：平台 parser 已把 Atlas deck 的高斯 doping 解析成峰值/char/conc
  （Atlas 1D 高斯 `N(y)=conc·exp(-((y-peak)/char)^2)`，峰值 y 自器件顶面起算；手册
  `atlas_users1.pdf` p47 Eq 22-3，sigma=char/sqrt(2)），但内核每层只有均匀 `Nd_cm3/Na_cm3`
  标量，无法表达节点剖面。B24 新增逐节点 `Nd/Na` 数组接进 1D 求解器（opt-in，默认逐位不变）。
- ABI：仍 `PVK_ABI_VERSION = 7`；既有结构体字段顺序/布局与函数签名全部不变，仅加一个导出符号
  `pvk_set_doping_profile`（旧 DLL 可缺省，Python 侧 try/getattr 绑定）。

## 1. C API 语义（`pvk.h` / `core.c`）

```c
PVK_API int pvk_set_doping_profile(pvk_ctx* ctx, int n,
                                   const double* Nd_cm3, const double* Na_cm3);
```

- 调用时机：必须在 `pvk_build_mesh` 之后（`mesh.n_node >= 3 && mesh.x && mesh.node_layer`）。
  网格未建 → **`PVK_EAPI`**（`last_error` 写 "mesh not built"）。
- `n` 必须严格等于 `pvk_node_count(ctx)`；否则或 `Nd_cm3/Na_cm3` 为 NULL → **`PVK_EINVAL`**。
- 数组值必须有限且 >=0（任一节点非有限/负 → `PVK_EINVAL`，`last_error` 指出节点号）。
- `n == 0` 且两指针均为 NULL → 清除/关闭，回到层标量，返回 `PVK_OK`。
- setter 深拷贝到 ctx 自有数组（`doping_prof_nd/na`），调用方可立即释放；再次调用替换旧数组
  （先校验后替换，失败不破坏旧剖面）；分配失败 → `PVK_EMEM`。
- 启用后清 warm-start：`have_solution=0`、`last_J=0`（参照 `set_iface_sheet` 等 setter）。
- 生命周期：`pvk_destroy` 释放；`pvk_build_mesh` 重建网格（成功替换 mesh 后）调用
  `pvk__doping_profile_reset(ctx)` 释放并关闭（节点数可能变，调用方需重新 set）。

## 2. 求解器接入（`solver.c::model_init`，唯一生效点）

- `prof_on = ctx->doping_prof_enable && ctx->doping_prof_nd && ctx->doping_prof_na &&
  ctx->doping_prof_n == n`。
- 逐节点：`Nd_i = homo * (prof_on ? doping_prof_nd[i] : L->Nd_cm3)`，
  `Na_i = homo * (prof_on ? doping_prof_na[i] : L->Na_cm3)` → `m->Nd[i]=Nd_i; m->Na[i]=Na_i;`
  （homo 缩放照旧，homotopy 一致）。
- BGN（B23 的 `Nnet`）：`prof_on ? fabs(Nd_i - Na_i) : homo * fabs(L->Nd_cm3 - L->Na_cm3)`。
- 边界 `U_ref` / `psi_a`（`neutral_u` 用的阴极/阳极掺杂）：profile 启用时取 `prof[0]` /
  `prof[n-1]`，否则保持层标量 `layers[0]` / `layers[n-1]`（平台把非剖面层节点按层值填满数组时
  二者等价；直接用边界节点值在自定义剖面下更自洽）。
- `pvk_export_model` 走同一 `model_init` 路径 → 导出 `Nd/Na`（及受 BGN 影响的 chis/egs/ni）
  自然反映 profile；导出测试见 §4。
- 其它：`mesh_matches`（solve_dc 复用网格判断）只看 device 签名，不含 profile；profile 由
  setter 立即清 warm-start，`pvk_build_mesh` 会清 profile（因此 solve_dc 只在 mesh 签名变化时
  重建网格并清 profile，与"需重新 set"一致）。

## 3. 默认逐位不变

- 未调用 setter 时 `doping_prof_enable=0` → `prof_on=0`：三元式取回原层标量表达式，BGN/边界
  路径保持 B23 原式，无新增浮点运算；`pvk_internal.h` 仅追加 ctx 字段（不影响公共 ABI）。
- 实测（build-b23 DLL vs build-b24 DLL，`default_problem_spec` V=0，nodes=138）：
  `J=-22.467369829412863` 逐位相同、iters 5/5；`export_model` 的
  `Nd/Na/chis/egs/ni/Nc/Nv` 全部 `np.array_equal` 为 True。
- 平台 default 门禁：`deck_baseline_gate` 38/38 全 **+0.000**（日志 `csrc/build-b24/`）。

## 4. Python 侧（内核仓库 `python/pvsim`，单一事实来源）

- `kernel/abi.py`：`bind_signatures` try/getattr 绑定 `pvk_set_doping_profile`
  （`argtypes=[c_void_p, c_int, POINTER(c_double), POINTER(c_double)]`，旧 DLL 可缺省仍可加载）；
  `PvkLib.set_doping_profile(ctx, nd_cm3, na_cm3)`：长度相等且 >0（否则 `ValueError`），转
  `c_double` 数组后 `_check`。
- `solver/simulator.py`：`Simulator.run(..., doping_profile=None)`（默认 None 逐位不变）。
  非 None 可为：
  1. 可调用对象 `fn(x_nm: np.ndarray) -> (nd, na)`（在 build_mesh + 现有 setter 之后、已得到
     `x_nm` 之后调用）；
  2. 直接 `(nd, na)` 数组对。
  返回/传入的 `nd/na` 必须都是 1D 且 shape == `(n_node,)`（否则 `ValueError`），随后经
  `set_doping_profile` 在扫描循环前生效。
- 平台 `vendor/pvsim` 同步是后续平台步骤（本轮 d:\交互界面 只读，未改）。

## 5. 测试（`python/tests/test_doping_profile.py`，script 与 pytest 均兼容）

- `test_set_clear_error_branches`：mesh 未建 → PVK_EAPI；nd/na 长度不等 → ValueError；
  n != node_count、负值、NaN、Inf → PVK_EINVAL；合法 set（深拷贝/输入后续改动无影响）、再次
  set 替换、`n==0+NULL` 清除 → `PVK_OK`。
- `test_default_profile_export_and_rebuild_clear`：默认 `export_model` 的 `Nd/Na` 与层标量逐位
  一致；设非均匀线性剖面（层标量 + 3e16·ramp）后 V=0 收敛且 export 与输入逐位一致；清除后
  回到层标量；改节点数重建 mesh（138→157）后旧长度 set 报 PVK_EINVAL、export 回到新层标量
  （profile 已释放关闭）。
- `test_simulator_run_doping_profile`：`Simulator.run` 的 callable / `(nd, na)` 两种形式均生效、
  3 点小扫描全收敛、`return_model` 的 `Nd/Na` 与输入逐位一致；默认 None 不变；长度不符抛
  ValueError。
- 结果：新测试 **3 passed, 0 failed**（build-b24 DLL）。
- 旧测试（build-b24 DLL）：`test_kernel_bridge` 26、`test_simulator` 72、`test_dataio` 103、
  `test_gui` 70、`test_material_db` 50、`test_schema` 107、`test_script` 137、
  `test_silvaco_log` 61、`test_viz` 157 —— 全部 0 failed。

## 6. 构建与门禁

- 构建：`csrc/build-b24/libpvk.dll`（Release，无告警），大小 **259724** 字节，
  md5 **`4f533e8c2a07e242039890295e2dfa7f`**；日志 `csrc/build-b24/build.log`。
- `deck_baseline_gate`（PVK_LIB=build-b24，只读运行）：**38/38 PASS，全部 +0.000**
  （`csrc/build-b24/deck_baseline_gate.log`）。
- `run_all_benchmarks`（只读运行）：**37/38 PASS**（`csrc/build-b24/run_all_benchmarks.log`）；
  唯一 FAIL = **`vendor_sync`**（预期：内核改了 `python/pvsim/kernel/abi.py` 与
  `python/pvsim/solver/simulator.py`，平台 `vendor/pvsim` 尚未同步，`vendor_sync` 报
  "不同 2：kernel\abi.py, solver\simulator.py"；`D:\交互界面` 只读，本轮不同步）。其余 37 项
  全 PASS，含 `kernel_abi`（ABI v7/符号/结构体一致）与 `solarex04_1d`（默认/库守卫）。

## 7. 改动文件清单

- `csrc/include/pvk/pvk.h`（新增导出声明 + 注释）
- `csrc/src/pvk_internal.h`（ctx 字段 `doping_prof_enable/n/nd/na` + `pvk__doping_profile_reset` 声明）
- `csrc/src/core.c`（`pvk_destroy` 释放；`pvk__doping_profile_reset`；`pvk_set_doping_profile`）
- `csrc/src/mesh.c`（`pvk_build_mesh` 末尾 `pvk__doping_profile_reset(ctx)`）
- `csrc/src/solver.c`（`model_init`：`prof_on`、逐节点 Nd/Na、BGN Nnet、边界 U_ref/psi_a）
- `python/pvsim/kernel/abi.py`（bind + `PvkLib.set_doping_profile`）
- `python/pvsim/solver/simulator.py`（`run(..., doping_profile=None)` + docstring）
- `python/tests/test_doping_profile.py`（新增）
- `docs/dir1-solarex02-kernel-phase0.md`（本文件）

## 8. 下一步

- 平台侧（另开会话/另行授权）：`scripts/sync_vendor_pvsim.py --write` 同步 vendor（2 文件）→
  `run_all_benchmarks` 回 38/38；parser/适配层把 solarex02 deck 的三条 doping（uniform n 1e14
  + 两条高斯 p/n，峰值 y 自顶面起算、`N(y)=conc·exp(-((y-peak)/char)^2)`）转成节点剖面
  （非剖面层按层标量填满）经 `Simulator.run(doping_profile=...)` 送入，再跑 solarex02 对标；
  若需要可加 `pvk_get_doping_profile` 或把剖面纳入 `export_model` 之外的报告（当前未做）。
