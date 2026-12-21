# 内核 B26：2D 异质界面 SRV（`pvk2d_set_iface_srv`，opt-in，ABI 加法）

- 日期：2026-12-21；基线：`main` @ `d32509d`（B25 合并后）；分支：`dir1/solarex04-2d-b26`
- 关联：平台 Phase 0 设计 `docs/dir1-phase0-2d-and-diffuse.md`（A1）、1D 的 `PVK_IFACE_SRV`（B2，solver.c）。
- 目的：平台 2D 求解 solarex04（顶电极 20%）需要 `interface s.s y=1.0 s.n=s.p=1e6` 的 2D 版本。
  1D 内核有 `PVK_IFACE_SRV`（mode1：取窄带隙侧节点），2D 内核 `pvk2d.c` 原先没有界面 SRV。

## 1. 改动（默认关、逐位不变）

- `csrc/include/pvk2d.h`：
  - `#define PVK2D_CAP_IFACE_SRV (1u << 3)`（capabilities 增加一位，旧位不变）。
  - `PVK_API int pvk2d_set_iface_srv(pvk2d_ctx* ctx, int n, const int* rows, const double* sn, const double* sp);`
- `csrc/src/pvk2d.c`：
  - `pvk2d_ctx` 加 `iface_srv_n`（默认 0）、`iface_srv_row[8]`、`iface_srv_sn[8]`、`iface_srv_sp[8]`；
    `pvk2d_free_arrays` 里 `iface_srv_n = 0`；`pvk2d_capabilities` 加 `PVK2D_CAP_IFACE_SRV`。
  - `pvk2d_set_iface_srv`：须先 `set_mesh`；`n∈[0,8]`；`row∈[0,ny)`；`sn/sp>0` 有限；n=0 清除；
    调用后 `have_state=0`（下次 equilibrium/solve 重建）。
  - `pvk2d_assemble`（约束行之前、`!poisson_only`）：
    ```
    U_i = (n_i·p_i − ni_i²) / [(p_i+ni_i)/sp + (n_i+ni_i)/sn]   [cm⁻²s⁻¹]  （节点 i 自身 n,p,ni）
    R[N+i]     −= q · U_i · dxw[i]
    R[2N+i]    += q · U_i · dxw[i]
    Jacobian（解析）：dU/dn = (p·den − dnp/sn)/den²，dU/dp = (n·den − dnp/sp)/den²
      ∂R_N/∂Yn = −q·A·dUdn·ni,  ∂R_N/∂Zp = −q·A·dUp·ni
      ∂R_P/∂Yn = +q·A·dUdn·ni,  ∂R_P/∂Zp = +q·A·dUp·ni
    ```
    跳过 inactive / 约束行（pin/slave）；不进 Poisson（无净电荷）；平衡时 np=ni² ⇒ U=0（细致平衡自动成立）。
  - 语义精确对齐 1D `iface_srv_edge_u`（mode1）：`den=(p+ni)/sp+(n+ni)/sn`、`U=(np−ni²)/den`、
    落在取密度的那一侧节点（窄带隙侧），1D 里 `src += U/hc` ⇔ 2D face 面积 dxw 除以控制体面积 dxw·dyw。

## 2. 构建与产物

- `csrc/build-b26`（cmake `Unix Makefiles`，gcc 16.2.0 ucrt64，Release；需在 msys2 bash 里 make）：
  `libpvk.dll` 263923 B，md5 `644c69255ea5020e4a2c727e2c138009`（B25 vendor 为 260795 B / `09929774…`）。
- `ctest`（PATH 含 build-b26）：1/1 PASS（smoke：ABI 8）。

## 3. 验证

### 3.1 默认路径逐位不变（capabilities 位之外）

- 粗网格（86 行 × 11 列，600 nm 20% 无 SRV）：vendor(B25) 与 build-b26 的 `J=-217.867977267952`
  （12 位相同）、`it=4`、`res=7.653e-15` 逐位一致。
- 门禁（用 build-b26，env `PVK_LIB`/`PVK2D_LIB`）：`kernel_abi_gate` PASS（ABI 8/7，caps=0xf，结构体不变）；
  `deck_baseline_gate` 38 例 +0.000 PASS；`run_all_benchmarks` 见 §4。

### 3.2 1D↔2D 一致性（A1 验收主项）

口径：2D 用 1D 内核 `nodes=800` 的**同一 y 网格**（824 节点；接口 y=1.0、首 Ge 节点 1.00194 µm）、
`nx=2` 列（无横向通量，等价全宽）、G 用 1D 内核自己的 `G_OPT`、iface SRV 落在首 Ge 行 `s=5e5`；
1D 参考：`deck_eqe` 口径（`nodes=800, floor 1e-14, conserve_tol 1e-2, iface_srv scale 0.5`）。

| λ | 2D（1D 网格 + kernel G_OPT） | 1D | Δ |
|---|---:|---:|---:|
| 600 nm | 0.1612 | 0.1608 | +0.0004 |
| 650 nm | 0.4411 | 0.4396 | +0.0015 |

→ **PASS（|Δ|≤0.005）**。核函数语义与 1D mode1 一致、无符号/归一化偏差。

### 3.3 附带发现（记入平台 A2/A3）

- Python `photogen_coherent` 单 λ → 节点 G 的**线性插值采样总量偏高**：600 nm q∫G=327.63 vs qφA=323.09（+1.4%）、
  650 nm 296.16 vs 290.76（+1.86%）→ 用 pythonG 的 2D 结果 0.1641/0.4490（Δ +0.0033/+0.0094）。
  A2/A3 应改成「控制体积分」的节点 G 映射（保持 ∫G 守恒）。
- 粗网格（86 行）600 nm：全宽 0.2256→0.1774（SRV 5e5）、20% 0.4502→0.3526。
- Atlas 295 行网格 + pythonG + SRV 5e5（A3 预览）：600 nm 全宽 0.1735 / 20% 0.3539；
  650 nm 全宽 0.4638 / 20% 0.4730（官方 20% dat 0.31103/0.44066）→ 剩差归因（首 Ge 节点 8 nm vs 1.94 nm
  的 SRV 取样点、G 采样、2D 物理差等）留 A3。

## 4. 门禁结果

- `kernel_abi_gate.py`：PASS（1D ABI 8 / 2D ABI 7 / caps 0xf / 结构体 1D 6、2D 4 / 符号 10/10）。
- `deck_baseline_gate.py`：PASS 38 例（+0.000）。
- `run_all_benchmarks.py`：39/39 PASS（日志见平台 `Outputs/dir1_solarex04_2d_2026-12-21/a1_run_all_b26.log`）。
- `fg2d_stress.py --check`：17/17 PASS（2D 回归）。
