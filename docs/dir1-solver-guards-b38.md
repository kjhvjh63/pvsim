# B38：求解器 NaN/Inf 守卫 + 1D fr 路径 `PVK_FR_STRICT` 严格收敛（opt-in）

状态：**原型就绪**（不改 ABI：pvk ABI 10 / pvk2d ABI 11 / caps 0x1ff 不变；新增 opt-in
仅环境变量与内部判据）。分支 `dir1/b38-solver-guards`（自 `main` @ `4d9d04a` = B37；未合并/未 push）。
DLL `csrc/build-b38/libpvk.dll` md5 `dadb8910bafef471fd33c196ee7a0abf`（CMake + MSYS2 ucrt64 gcc，
`ctest` smoke PASS，需把 build-b38 目录加入 PATH 以找到 DLL）。构建注意：make 时需
`export TMP=/tmp TEMP=/tmp TMPDIR=/tmp`（否则 gcc 报 `Cannot create temporary file in C:\WINDOWS\`）。

## 1. `pvk2d_newton` NaN/Inf 守卫（`csrc/src/pvk2d.c`，默认行为逐位不变）

- 位置：`pvk2d_newton` 收敛判定前后（~L2300–2320）。
  - 每步线搜索结束后：`if (!isfinite(rt) || !isfinite(upd_full)) return 0;`（不把 NaN 当收敛，
    不进 `*res_out = rt; *it_out = it + 1` 之后的接受分支）；
  - `*res_out = rt; *it_out = it + 1;` 之后：遍历 `psi/Yn/Zp`，任意非有限 → `return 0`。
- `return 0` 的调用方语义：`pvk2d_solve` 中 `ok = pvk2d_newton(...)` 后 `!ok` 走 sch/ust 兜底、
  光强 ramp、失败回滚（恢复求解前状态）→ 返回 `rc != 0`、`converged=0`，**state 保持有限**。
- 非 NaN 旧路径：守卫只在出现非有限值时触发；正常收敛/失败路径逐位不变
  （`pvk2d_tandem_gate` WY014 11.9916/1.9675/0.6697/15.8002、FG019 14.7620/1.7302/0.8194/20.9282 与 B37 逐位一致）。
- 验收（E4.30 的 WY009 Cu2O 9e20 变体，V=0 Vj=0）：
  - B37（vendor DLL）：`rc=0 converged=1 it=23 res=1.11e-16` 但 state 含 **8889** 个非有限值（假收敛）；
  - B38：`rc=2 converged=0 it=20 res=9960.8 state 全有限`（假收敛消失，回滚生效）。
  （平台 `Outputs/e4_32_b38/repro_cu2o_9e20.json`）

## 2. 1D fr 路径 `PVK_FR_STRICT`（`csrc/src/solver.c`，环境变量 opt-in，默认未设=旧路径逐位不变）

- 位置：`solve_newton`（`~L2434–2452` 读环境变量；`~L2648/L2670` 两处放行判据加 `!fr_strict`）。
- 语义：仅当 `m->fr_node >= 0`（浮动复合接触 fr 路径）且环境变量 `PVK_FR_STRICT` 设了正值时，
  **对 `|m->V_app| > 阈值` 的点**禁用两条宽松放行——relaxed-accept
  （`rel<1e-3 && rn<1e3 && hid<1e-2 && cok`，1D C2 高偏压伪支的来源）与「步长停滞」
  （`alpha*dumax<1e-7 && rel<1e-2 && hid<1e-2 && cok`）→ 高偏压点只保留 `rn<tol` 等严格判据。
  阈值：`PVK_FR_STRICT=1` → 1.62 V（1D C2 首个伪支点）；env 值 >1 时取该值作阈值。
  `≤ 阈值` 的点路径不变（逐位一致）；非 fr 路径永不读该开关。
- 设计原因：fr 内层离不开 relaxed-accept（实测 rn 可到 ~9e2，V=0 起即用；全禁 → 0/37），
  因此只对高偏压段关。
- 验收（solarex12 part1 栈 + `run_tandem_com` 0–1.8 V/0.05，401 节点）：
  - 默认：35/37 收敛（V≤1.70 收敛，1.75/1.80 失败），Jsc 7.8612 / Voc 1.3775 / FF 0.7396 / PCE 8.009；
  - `PVK_FR_STRICT=1`：**33/37 收敛**——1.65 V、1.70 V 伪支点变为 **不收敛**（默认下 J=−208.66、−392.79）；
    **≤1.60 V 的 J 与默认逐位一致**（bitwise），Jsc/Voc 相同；
  - 非 fr 路径：`solarex12_tandem_gate` 在默认与 `PVK_FR_STRICT=1` 下输出完全相同。

## 3. 回归 / 不变项

- ABI：`pvk` 10 / `pvk2d` 11 / caps 0x1ff、符号 1D 14 / 2D 16、结构体 1D 6 / 2D 4 不变；
  无新增导出符号（只有 `pvk2d_newton` 内部守卫 + `solve_newton` 内环境变量 opt-in）。
- 门禁（B38 DLL，平台 `PVK2D_LIB`/`PVK_LIB` 指向 `csrc/build-b38/libpvk.dll`，不改 vendor）：
  `pvk2d_tandem_gate` PASS（WY014/FG019 与 B37 同值）、`solarex12_com_gate` PASS
  （7.8612/1.3775/0.7396/8.009）、`solarex12_tandem_gate` PASS、`kernel_abi_gate` PASS、
  `model_flags --check --no-save` PASS。
