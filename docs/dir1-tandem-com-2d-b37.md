# B37（ABI 11）：2D 浮动复合接触 `pvk2d_set_float_recomb` / `set_float_vj` / `get_float_vj`

状态：**原型就绪**（opt-in，默认未调用时旧路径逐位不变）。
分支 `dir1/tandem-com-2d-p1`（承接 `main` @ `6bf1305` = B36 ABI 10；未合并/未 push）；
平台侧分支 `dir1-tandem-com-2d-p1`。DLL md5 `e80e1e5c7baaf777d0f8956747d43416`
（`csrc/build-b37/libpvk.dll`，CMake + MSYS2 ucrt64 gcc 构建；`ctest` smoke PASS）。

## 接口（`csrc/include/pvk2d.h`，加法符号）

- `PVK2D_ABI_VERSION 10 → 11`；`PVK2D_CAP_FLOAT_RECOM (1u << 8)`（caps 0xff → 0x1ff）。
- `int pvk2d_set_float_recomb(pvk2d_ctx*, int n, const int* idx, const int* nb, double R_j)`
  - `idx[k]` 浮空节点号（0..N-1，不重复）；`nb[k]` 该节点少子拉平的同列内侧邻点
    （须竖向 4-邻域：`nb == idx+nx` 或 `idx == nb+nx`，且本身不是浮空节点；`-1` =
    不拉平，少子按中性平衡值钉扎）。
  - `R_j` 仅支持 0（>0 / <0 / 非有限 → `PVK_EINVAL`）。`n=0` 或 `idx=NULL` 清除。
  - 须在 `set_mesh` 之后调用（否则 `PVK_EAPI`）；调用后 `have_state=0, need_seed=0`。
- `int pvk2d_set_float_vj(pvk2d_ctx*, double vj)`：外层标量 V_j 传入（非有限 →
  `PVK_EINVAL`）；**不**清 `have_state`（保持暖启动）。
- `int pvk2d_get_float_vj(pvk2d_ctx*, double* vj)`：回读当前 V_j（默认 0.0）。
- `set_mesh` / `pvk2d_free_arrays` 经 `pvk2d_fr_clear` 清空 fr 状态。

## 语义（固定 V_j 时 fr 节点 = 选择性浮动欧姆电极，仿 1D ABI 10 C2 双节点 fr）

对每个浮空节点 i（`ps = psi_neu + u_off`，`Vt = kT/q`）：
- ψ_i = `psi_neu[i] + fr_vj`；
- 多子（`Nd>=Na` → 电子，否则空穴）φ_maj = +fr_vj：`Yn = exp(clamp(ps/Vt))` 或
  `Zp = exp(clamp(-ps/Vt))`；
- 少子 φ_min(i) = φ_min(nb)（零少子电流）：
  - 电子多子（空穴为少子）：`Zp[i] = Zp[nb]·exp(clamp((ps[nb]−ps[i])/Vt))`（约束行
    用 `ln Zp[i] − ln Zp[nb] + (ps[i]−ps[nb])/Vt = 0` 的等价式）；
  - 空穴多子（电子为少子）：`Yn[i] = Yn[nb]·exp(clamp((ps[i]−ps[nb])/Vt))`；
  - `nb=-1`：少子也取中性平衡值。
- 组装（`pvk2d.c`）：
  - `row_is_cons`：fr 节点三行均约束；
  - `pvk2d_assemble`：fr 节点跳过 SRV / Schottky / UST 附加项，约束行按上式 + 解析
    雅可比；`poisson_only` 分支用冻结 `Yn_frz/Zp_frz`；
  - `pvk2d_apply_pins`：通用钉扎循环跳过 fr 节点，之后单独施加 fr 钉扎（ψ、多子、
    少子拉平，带 `clampd` 指数保护）。
- 默认（`fr_n=0`）：所有分支不触发，旧路径逐位不变。

## 实测（平台门禁 `scripts/pvk2d_tandem_gate.py`）

- ABI 11 / caps 0x1ff / 3 符号齐全；坏参数（NaN Vj、R_j>0、idx 越界、重复 idx、
  坏邻点 nb）全部 EINVAL；set/get Vj 往返一致。
- WY014（Cs2AgBiBr6_Si）2D com 原型 41/41 收敛（平台侧外层 Vj 迭代）；
  FG019 41/41 收敛。详见平台 `docs/tandem-com-2d-p1.md`。

## 已知限制

- 仅支持「固定 V_j 的内层求解」；外层 Vj 寻根在平台侧（`pvk2d_tandem.py::_outer_vj`）。
- `R_j>0` 未实现（与 1D ABI 10 一致，返回 `PVK_EINVAL`）。
- 1D ABI 10 C2 内核在合成叠层高偏压（>1.62 V）会 relaxed-accept 进伪支（与本 ABI 11
  2D 改动无关，见平台 `docs/tandem-com-2d-p1.md` 自检一节）。
