# B30：opt-in U_ref/psi_a 参考层掺杂改取相邻半导体层（`PVK_UREF_CB`；env opt-in）

背景：solarex08（玻璃 oxide 100 nm / ZnO 500 nm / p-i-n a-Si / Al）阶段 2b。
阶段 2a 后单 λ 0.4 µm @ V=−1：ZnO 未掺杂收敛但 QE=0.0078（参考 0.62）；
给 ZnO 掺杂后 Newton it=0 即炸（rn=4.15e+35）。

## 根因（`csrc/src/solver.c::model_init`）

- `U_ref` 的带参数取相邻半导体层 `Cb = layers[lic]`（lic = 跳过首部接触层后的第一层），
  但掺杂 `Nd_C/Na_C` 取 `C = layers[0]`；`psi_a` 带参数取 `Ab`、掺杂取 `A = layers[n-1]`。
  solarex08 中 `lic=1`（ZnO），`layers[0]` 为玻璃（掺杂 0）→ `U_ref` 仍按未掺杂 ZnO
  的电中性解算；而钉扎边界节点（ZnO 侧 / p-Si 侧）的多数载流子密度由
  `n = Nc·exp((ψ + χ + U_ref + φn)/Vt)` 给出，与层内真实掺杂差 20+ 个数量级 →
  it=0 空穴连续残差 ~1e36。
- 把 ZnO（deck 标 `conductor` 的中间层）按 Atlas 电极处理（平台 `contact_regions`
  opt-in）后 `lic=2`（p-Si），同样需要掺杂取 `Cb` 才自洽（p-Si Na=2e18）。

## 改动

- `model_init` 新增环境变量 `PVK_UREF_CB`（`=1` 开启；默认关 **逐位不变**）：
  - `Nd_C/Na_C` 取 `Cb`（`lic`）而非 `C`；`Nd_A/Na_A` 取 `Ab`（`lia`）而非 `A`；
  - 逐节点掺杂剖面（`doping_prof_*`，B24）开启时，阴极侧取 `lic` 层首节点、
    阳极侧取 `lia` 层末节点（默认路径仍取节点 0 / n−1）。
- 无 ABI 变更（纯 env opt-in），`libpvk.dll` 的 ABI 版本/caps 不变。

## 构建

- 新构建树 `csrc/build-b30`（msys2 UCRT64 gcc，Release，Unix Makefiles）：
  `cmake -S csrc -B csrc/build-b30 -G "Unix Makefiles" -DCMAKE_BUILD_TYPE=Release
  -DCMAKE_C_COMPILER=C:/msys64/ucrt64/bin/gcc.exe` → `cmake --build build-b30 -j4`
- `libpvk.dll` 267161 B，md5 `d96fd4277b860b37c05ca89b72bd551c`。

## 验证

- 默认路径（未设 `PVK_UREF_CB`）：solarex08 单 λ 仍 QE=0.0078（与 B29 一致）；
  `scripts/kernel_abi_gate.py` PASS；平台 `run_all_benchmarks` / `solarex02_1d_gate` /
  `deck_dispatch_gate` 回归见平台 docs §18。
- 开启 `PVK_UREF_CB=1` + 平台 `conductor_contact`（ZnO 按电极）：
  - 单 λ 0.4 µm @ V=−1：收敛 0.12 s，J=253.4 mA/cm²，QE=0.7854（平面对称 TMM，无漫反射）；
  - 41 λ 全谱：41/41 收敛（2.1 s），QE 峰 0.8758@0.46 µm。
  - 参考（Silvaco diffuse TMM）峰值 0.7981@0.51 µm；漫反射界面（4× `diff lambert`）
    与 Ag 背电极光学层仍未实现 → 见平台 docs §18「未做」。
