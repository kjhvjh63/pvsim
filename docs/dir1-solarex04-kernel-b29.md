# B29：pvk2d banded-first（`pvk2d_set_banded_mode`，opt-in；ABI 加法）

背景：A3 的 solarex04 2D EQE 100 λ 全谱 234 s（417 次 Newton 迭代，~0.5 s/迭代），
单迭代主要耗在 ILU0-BiCGSTAB 主解（800 上限）+ 迭代精化里的 bicgstab(400)。
B28 的带状 LU 直接解在 solarex04（n3=9735，bw=35）上单次仅 ~10–20 ms。

## 改动（`csrc/src/pvk2d.c`、`csrc/include/pvk2d.h`）

- 新 API `pvk2d_set_banded_mode(ctx, mode)`：`0`=关；`1`=Krylov 失败后兜底
  （等价 `pvk2d_set_banded(1)`，B28 语义）；`2`=**带状优先**——每步 Newton 先
  `pvk2d_banded_solve`，成功则跳过主 BiCGSTAB（迭代精化照常）；失败回落原 Krylov 链。
  `pvk2d_set_banded(ctx, on)` 语义不变（0/1）。
- 能力位 `PVK2D_CAP_BANDED_FIRST (1u << 5)`；`pvk2d_capabilities()` → 0x1f→**0x3f**。
- 默认 `banded=0`：banded==0/1 路径逐位不变（仅多一次恒假分支）。
- **实测注意**：冷启动（equilibrium 后首个光照解）上精确 Newton 方向易过冲
  （λ=0.60 全 banded-first 发散：du 爆炸、20 迭代失败）；热态后切换才稳定且极快。
  平台驱动策略：首个 λ 用默认路径，收敛后切 mode=2；失败回退时切回 mode=1，
  成功后切回 mode=2（`perovskite/solvers/deck_eqe2d.py`）。

## 构建

- `csrc/build-b29`（msys2 UCRT64 gcc，Release；`cmake -S csrc -B csrc/build-b29 -G "Unix Makefiles"
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=C:/msys64/ucrt64/bin/gcc.exe`；msys bash 里
  `cmake --build build-b29 -j4`）
- `libpvk.dll` 267161 B，md5 `815459501d99927bf2eac5dd7c71f008`；`ctest` 1/1 PASS（ABI 8 smoke）。

## 验证（solarex04 官方 deck，自动分级 y 网格，bias 0，vendor=B29）

- 10 λ（0.60–0.69）：51.8 s → **31.6 s**（冷启动 0.60 的 27 s 不变 + 余 9 λ 3–4 s；
  QE 与旧路径 max|Δ| 5e-5 = 4 位舍入）。
- 100 λ：234 s → **56.1 s**（≈4.2×），100/100 收敛，notes 空；vs Silvaco dat **rms 0.01037**、
  0.60–0.64 max|Δ| 0.0074、0.66–1.20 |mean| 0.0010、峰 0.8044@1.16（同 A3 验收）；
  与 A3 `.str` 网格逐点 max|Δ| 8.6e-5。
- 默认路径不变：`kernel_abi_gate` PASS（caps 0x3f）、`fg2d_stress --check` 17/17、
  `deck_baseline_gate` 38/38 +0.000、`run_all_benchmarks` 40/40、203 语料 parse sha 0 差异。
- 已否决的替代路线：4 线程（GIL/争用更慢）、4 进程（本机并行效率仅 ~1.6×）、
  `set_state(state@0.60)` 跨 λ 热启动（收敛但 60+ 迭代，不划算）。
