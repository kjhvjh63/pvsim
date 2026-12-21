# dir1 solarex02 内核 B25：缺陷 DOS 稳态俘获电荷表（ABI 8，opt-in）

- 日期：2026-12-21
- 分支：`dir1/solarex02-kernel-b25`（基于 main `aafb40e`，B24）
- 状态：实现 + 测试 + 文档；未 push / 未 merge

## 1. 目标与证据

Silvaco `defects ... continuous` 连续 DOS 有两个效应：(1) 积分 SRH 复合（ABI 5 已由
`logT` 表进入 `dos_total_rate`/`recomb_rate`）；(2) 稳态俘获电荷进入 Poisson。平台核对
solarex02 缺陷段 Atlas V=0 `.str` 的 Poisson 平衡，i 层存在 +2.3e14…+1.4e15 cm⁻³ 的额外
束缚电荷（接触附近 ±1e17），且平台 `defect_dos`（f(E) 占据积分，P_t=∫g_D(1−f)dE、
N_t=∫g_A f dE，Q/q=P_t−N_t）与 Atlas Poisson 反推电荷比值 0.85–1.06。内核此前无 DOS 电荷：
缺陷表 V=0 ψ 与无缺陷完全相同，Atlas 缺陷 .str ψ 差最高 ~0.09 V（Jsc 5.473 vs 5.885，
−7%）。B25 把 Q/q 加入 1D Poisson 电荷项，opt-in、默认逐位不变。

## 2. ABI 8 结构体差异

`csrc/include/pvk/types.h` 的 `pvk_layer` 末尾（`trap_degen` 之后）追加：

```c
const double* defect_log_qp;   /* 正俘获电荷分量 log10(P_t)，cm^-3 */
const double* defect_log_qn;   /* 负俘获电荷分量 log10(N_t)，cm^-3 */
```

- 布局（x64 ctypes）：`Layer` sizeof 232 → **248**；`trap_degen` offset 224，
  `defect_log_qp` 232，`defect_log_qn` 240。
- `PVK_ABI_VERSION` 7 → **8**（`csrc/include/pvk/pvk.h`）；`PVK2D_ABI_VERSION` 仍 7，
  `pvk2d.c` 未改；无新增导出函数。
- 表契约：与 `defect_ngrid/defect_log_n/defect_log_p` 同网格，`ngrid*ngrid` 个 double，
  **row-major（行=log_n，列=log_p）**，存 `log10(P_t)`、`log10(N_t)`（cm⁻³）。
  启用条件：缺陷表有效（`ngrid>=2` 且 `log_n/log_p/log_t` 非空）**且** `defect_log_qp`、
  `defect_log_qn` 均非空 → `Q/q = 10^logQP − 10^logQN`（正值=正电荷）加入 Poisson
  电荷项；任一缺失/NULL = 关闭（默认，逐位不变）。

## 3. 求解器触点（`csrc/src/solver.c`）

- `pvk_dos_table` 增 `double* log_qp; double* log_qn;`。
- `model_free` 释放两者（NULL-safe）。
- `model_init` 缺陷表深拷贝分支：表有效且 `defect_log_qp/qn` 均非空时各分配
  `ng*ng` double 并 memcpy（失败 `PVK_EMEM` 走 `model_free`）；否则保持 NULL。
- 新 helper `dos_charge(m, i, n, p)`：与 `dos_total_rate` 同的 log10 钳制 + 二分 +
  双线性权重；分别插值 `zp/log_qp`、`zn/log_qn`，各自钳到 [−300, 300]，返回
  `pow(10,zp) − pow(10,zn)`；表/指针缺失返回 0.0。
- 全部 4 处 Poisson 组装加入 `+ dos_charge(...)`（与 `+ Qtrap` 同位置）：
  `residual()`（~L804，nbuf/pbuf）、`residual_local()`（~L1089，nbuf/pbuf）、
  `eq_residual()`（~L2478，nb/pb）、`eq_row()`（~L2526，nb/pb）。
  全文件 `m->Nd[i] - m->Na[i]` 其余仅剩 `eq_neutral_guess`（初值，保持不动）。
  Qdef=0.0 时加法为恒等，默认路径逐位不变。
- 复合路径不变：DOS 复合仍只由 `logT` 进入；`logQP/logQN` 只进 Poisson。

## 4. Python 侧（`python/pvsim`，单一真源）

- `kernel/abi.py`：`PVK_ABI_VERSION = 8`。
- `kernel/structs.py`：`Layer._fields_` 末尾追加
  `("defect_log_qp", PPDouble), ("defect_log_qn", PPDouble)`；`layer_from_spec` 默认
  `ct.cast(None, PPDouble)`；`tbl` 有效（与 logT 同一 `ng>=2`、size 检查）且
  `logQP`/`logQN` 同时存在并各为 `ng*ng`（`ascontiguousarray(...).reshape(-1)`）时设置
  指针并把数组并入 `obj._defect_arrays`（共 5 个 array 保活）；尺寸不符忽略（相当于
  关闭）。

## 5. 数值验证（`python/tests/test_defect_charge.py`，4 passed）

测试表：`ng=5`，`log_n=log_p=linspace(0,20,5)`，`logT=−9` 常数，挂 MAPbI3（layer 2），
`default_problem_spec()` V=0 单点。

- `test_abi_version_and_struct_tail`：`pvk_abi_version()==8==PVK_ABI_VERSION`；ctypes 末两
  字段与 offset 顺序；`layer_from_spec` 无键（NULL，3 array）/ 合法键（5 array）/ 坏尺寸
  （忽略，3 array）。
- `test_uniform_charge_poisson_balance`：`logQP=log10(1e15)`、`logQN=−300`（Q0=1e15）。
  收敛后 PSI 最大差 **0.0915 V**（与 Atlas 差异 ~0.09 V 同量级），J 变化
  −24.51534083 → −24.51463191 mA/cm²（−24.5153 两表同基准）。用导出场量
  （PSI/eps/hc/N/P/Nd/Na）复算离散 Poisson 行 `fterm + (p−n+Nd−Na+Q0)`：i 层内部节点
  `|r|/Q0 = 1.8e−12`（阈值 1e−3），确认 +Q0 以正确符号/量级进入 Poisson。
  注：均匀电荷在默认本征吸收层里由位移项平衡（`max|fterm|/Q0=1.017`），**载流子并不
  屏蔽**（单独 `p−n+Nd−Na+Q0` 残留 ≈ 1.017·Q0），故判据用完整离散 Poisson 平衡
  （fterm 可忽略时即退化为电中性）。
- `test_nonuniform_qp_qn_orientation_and_bilinear`：`logQP=8+2i`、`logQN=7+2i`（仅随行
  =log_n 变）。按同式 Python 双线性插值复算 Q，平衡相对误差 **2.4e−10**（阈值 1e−6）；
  转置表误差 ~1e−2（阈值 >1e−3）→ 验证行主序方向与 `P_t − N_t` 减法。
- `test_no_qp_qn_bitwise_unchanged`：无键表重跑、零电荷键（logQP=logQN=−300）、坏尺寸
  logQP 表三者 J、全部 7 个输出场、模型数组与无键表 **np.array_equal 逐位一致**。

## 6. 默认逐位证明（b24 DLL vs b25 DLL）

- b24 侧：`python/pvsim`@`aafb40e`（ABI 7）+ `csrc/build-b24/libpvk.dll`
  （md5 `4f533e8c2a07e242039890295e2dfa7f`，259724 B）。
- b25 侧：当前 `python/pvsim`（ABI 8）+ `csrc/build-b25/libpvk.dll`。
- 同一 `default_problem_spec()`（sweep 0→0.4 V，3 点）：23 个数组（V、J、x_nm、7 个场
  X/PSI/N/P/EFIELD/JTOTAL/G_OPT、13 个 model 数组）全部 `np.array_equal` 逐位相等；
  J = [−22.46736983, −21.97680428, −21.22588394]。

## 7. 构建

- `csrc/build-b25/libpvk.dll`（Unix Makefiles / Release / gcc，无误告警）：
  大小 **260795** 字节，md5 **`09929774bc959e4e8b0bf918ba65ddfd`**
  （构建日志 `csrc/build-b25/build.log`）。
- ctest（`build-b25`，需 PATH 含 build 目录与 ucrt64/bin）：smoke **1/1 passed**。

## 8. 测试与门禁

- 内核测试（脚本模式，`PVK_LIB=csrc/build-b25/libpvk.dll`）：
  `test_defect_charge` **4 passed**（新增）、`test_doping_profile` 3 passed、
  `test_simulator` 72 passed、`test_kernel_bridge` 26 passed；全 0 failed。
- 平台只读门禁（`PVK_LIB=csrc/build-b25/libpvk.dll`，未改 `D:\交互界面`）：
  - `deck_baseline_gate.py`：**无法通过 ABI 握手** —— 首例 HQ021 即
    `ABIError: C library reports ABI v8, Python expects v7`（平台 `vendor/pvsim` 仍是
    ABI 7，`_verify_abi()` 严格相等；需父会话 sync vendor 后才能复跑 38/38）。
  - `run_all_benchmarks.py`：**18 PASS / 21 FAIL**（39 项），
    日志 `csrc/build-b25/run_all_benchmarks.log`。
    PASS：data, optics, dd_solver, eqe_real, 2d_optics, model_flags, temp2d, intensity2d,
    material_gate, ui_hint, atlas_deck, parsers, materials, deck_import, transport_cards,
    import_layers, problem_ir, canonical_shadow。
    FAIL：vendor_sync（`kernel/abi.py, kernel/structs.py` 不同 2）、kernel_abi，以及其余
    19 项依赖 1D 内核的脚本/检查（jv_device, temperature, intensity, matrix, cards,
    transport, c3, device_optins, kink_rescue, deck_baseline, thesis_jv, thesis_series,
    deck_env, tandem, ion_migration, solarex04_1d, solarex02_1d, doe_sweep, eqe_sweep）
    ——全部因 vendor Python 期望 ABI 7、DLL 报 ABI 8 的 ABIError 而失败（非物理变化）。
  - 注：默认路径逐位不变已由 §6 内核级证明覆盖；vendor sync 后预期恢复 37/38
    （仅 vendor_sync 或 kernel_abi 基线项按父会话更新口径）。

## 9. 改动文件

- `csrc/include/pvk/types.h`（`pvk_layer` 末尾两指针 + 注释）
- `csrc/include/pvk/pvk.h`（`PVK_ABI_VERSION` 8 + 注释）
- `csrc/src/solver.c`（表结构、free/init 深拷贝、`dos_charge`、4 处 Poisson 电荷项）
- `python/pvsim/kernel/abi.py`（8）
- `python/pvsim/kernel/structs.py`（Layer 字段 + 初始化 + logQP/logQN 绑定）
- `python/tests/test_defect_charge.py`（新增）
- `docs/dir1-solarex02-kernel-b25.md`（本文件）

## 10. 限制 / 后续

- `pvk2d` 不变（`PVK2D_ABI_VERSION=7`），2D 无 DOS 电荷表。
- 平台 `vendor/pvsim` 仍是 ABI 7；父会话执行 `scripts/sync_vendor_pvsim.py --write`
  并更新 `benchmarks/kernel_abi_layout.json` 后，平台 1D 门禁即可用 build-b25 复跑。
- 平台 `defect_dos.build_table` 已输出 `logQP/logQN`（工作区未提交改动）；vendor sync 后
  平台 solarex02 缺陷段将自动启用 DOS 电荷，需父会话复核 Atlas 对标指标。
- DOS 电荷只进 Poisson 电荷项，未引入新的复合/寿命口径（复合仍由 `logT` 表给出）。
