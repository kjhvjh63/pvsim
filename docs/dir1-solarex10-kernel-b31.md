# B31：2D DOS 稳态俘获电荷表（`log_qp`/`log_qn`，pvk2d ABI 8）

背景：solarex10 2D 线阶段 4 已接 2D DOS 复合表（logT），但 `pvk2d_dos_table` 只有
`log_t`，defect DOS 的稳态俘获电荷（1D ABI 8 `defect_log_qp/defect_log_qn` 已有）未进
2D Poisson。本改动补齐 2D DOS 电荷，与 1D 同式同插值。

## 改动（`csrc/include/pvk2d.h`、`csrc/src/pvk2d.c`）

- `pvk2d_dos_table` 末尾追加 `const double* log_qp; const double* log_qn;`
  （ngrid² row-major，行=log_n、列=log_p，log10 分量 cm^-3；
  Q/q = 10^log_qp − 10^log_qn，正=正电荷）。两指针任一 NULL → 关闭（旧表/旧调用
  逐位不变；只在 `Qdos != 0` 时做数值雅可比与残差加项）。
- `pvk2d.c`：`pvk2d_dos_owned` 增 `log_qp/log_qn`（set_mesh 深拷贝、free 释放）；
  新 `pvk2d_dos_q()` 与 `pvk2d_dos_T()` 同网格双线性插值（clamp log n/p、z∈[-300,300]）；
  assemble Poisson `cterm … + Qtrap + Qdos`，雅可比把 Qdos 对 n/p 的数值导数并入
  Poisson 行（同 trap 模式，步长 max(|x|·1e-3,1e-30)）；equilibrium 第 0 列 Poisson
  种子同样加 Qdos 及其 dQ/dψ。
- **ABI**：`PVK2D_ABI_VERSION 7 → 8`（DosTable 结构体尺寸变化，不向后兼容旧 Python
  结构体；平台 `perovskite/kernel/pvk2d.py` DosTable 同步加两指针 + 版本 8）。

## 构建与验证

- `csrc/build-b31`（msys2 UCRT64 gcc 16.x，Release，Unix Makefiles）：
  `libpvk.dll` 269257 B，md5 `8d2d5990fbb5995c9d13a5fb89706341`；
  `test_smoke.exe`（带 UCRT64 PATH）`ALL TESTS PASSED`。
- solarex10 默认口径（defect_dos=True，vstep=0.02）对比 B30（无电荷）→ B31（有电荷）：
  - no-GB 段2：Jsc 35.2916→**35.2789**、Voc 0.65439→**0.653592**、
    FF 0.80573→**0.805955**、PCE 18.6078→**18.5837%**；
  - with-GB+trap 段1：Jsc 33.8335→**33.8204**、Voc 0.62875→**0.628414**、
    FF 0.76647→**0.766597**、PCE 16.3049→**16.2926%**。
  效应很小（ΔVoc −0.8/−0.35 mV、ΔJsc −0.013、ΔPCE −0.02 pt）：DOS 电荷估算
  CdS −1.77e17 cm^-3（≈16% Nd，但 50 nm 高掺杂层内被屏蔽）、CIGS +1.77e13（0.09% Na）、
  ZnO ≈0。
- 默认路径：表不含 log_qp/log_qn（NULL）时 Qdos=0、导数不加项 → 旧 2D 用例逐位不变。
