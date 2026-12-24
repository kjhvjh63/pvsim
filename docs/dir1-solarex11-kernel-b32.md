# B32：2D Schottky 接触电流边界（`pvk2d_set_schottky`，pvk2d ABI 9）

背景：solarex11 背接触是 `contact name=anode workf=4.2 surf.rec` + `models … ust`
的 Al/p++ Si Schottky 接触（Atlas 手册 §3.5.3 Eq 3-179/181/182/196–198）。平台此前把
阳极当欧姆 pin → FF 恒定 0.8243、Voc 高 72 mV、6 值无趋势。阶段 1 先补 Schottky
表面势 + 热电子/热空穴电流边界（不含 UST 局域隧穿），opt-in、默认关。

## 改动（`csrc/include/pvk2d.h`、`csrc/src/pvk2d.c`）

- **ABI 9**（`PVK2D_ABI_VERSION 8 → 9`，加法接口，结构体不变）：
  `PVK2D_CAP_SCHOTTKY (1u << 6)`；新 API
  `pvk2d_set_schottky(ctx, mask, psi_s0, neq, peq, vsurn, vsurp)`
  （`mask=NULL` 清除；须在 `set_mesh` 后调用，调用后 `have_state=0`）。
- **逐节点语义**（`sch_mask[i]=1`）：
  - ψ 行：Dirichlet `ψ = psi_s0[i] + (pin_anod[i] ? V : 0)`（替换 `pin_psi` 目标；
    `row_is_cons(0)` 计入 sch）；
  - Yn/Zp 行：不再钉扎（忽略 `pin_yn/pin_zp/slave`），加 Robin 电流边界
    （Eq 3-181/182，无势垒降低）：
    `R[N+i] -= q·vsurn[i]·(ni·Yn − neq[i])·dxw`
    `R[2N+i] += q·vsurp[i]·(ni·Zp − peq[i])·dxw`
    各自单边 Jacobian `∓q·vs·ni·dxw`（列缩放后即 ∓q·vs·n/p·dxw）；与顶面 SRV 同形。
  - `apply_pins`：ψ 目标取 `sch_psi0 + (anod?V)`；跳过 Yn/Zp pin 与 slave；
  - neutral 初值（`pvk2d_compute_equilibrium_neutral`）：sch 节点直接取
    `ψ=psi_s0`、`Yn=neq/ni`、`Zp=peq/ni`（V=0 细致平衡；neq/peq 由装配层按
    `Nc exp(−φBn/Vt)`、`Nv exp(−φBp/Vt)` 给）。
- **Schottky 运行的残差接受**（均以 `c->sch_mask` 门控，默认路径逐位不变）：
  `pvk2d_newton` 在 `rt < 1e-8` 提前返回；`pvk2d_solve` 在 newton 返回 0 且
  `res < 1e-8` 时也接受。原因：p++ 接触耗尽层 Robin 与 SG 边系数比 ~1e3、且深部
  准中性大格点（h≫L_D）条件数大，带状 LU 残差 ~1e-11 放大后步长判据失效，残差
  会停在 ~1e-9–1e-8 平台；行均衡残差 <1e-8 远低于物理精度。

## 官方 str 校准（`solarex11_1e+020.str` 接触行 x=0,y=200；0.1 sun V=0）

- ψ_Atlas=0.5228 → 平台 `ψ_s = 0.5228 − u_off(4.722802) = −4.2000`（= −workf）；
- n=8.774e18 = `Nc exp(−(workf−χ)/Vt)`，χ=4.17、Eg=1.08 → φBn=**0.03 eV**；
- p=25.65 ≈ `Nv exp(−(χ+Eg−workf)/Vt)` = **23.87**（φBp=**1.05 eV**；差值 1.78 cm⁻³
  的热电子流 ~1e-12 A/cm²，官方光电流由 UST 隧穿承担）；
- Atlas 默认 Silicon χ=4.17/Eg=1.08 与平台材料库一致；VSURFN=110·T²/(qNc)=2.207e6、
  VSURFP=30·T²/(qNv)=1.620e6 cm/s。

## 构建与验证

- `csrc/build-b32`（msys2 UCRT64 gcc，Release，Unix Makefiles）：
  `libpvk.dll` 281088 B，md5 `623b5fc031af8369e3c0a101e927b65b`（同步
  `platform vendor/libpvk.dll` 同 md5）；`test_smoke.exe` `ALL TESTS PASSED`。
- 平台门禁 `scripts/solarex11_schottky_gate.py`（2.4 s）：ABI 9/CAP_SCHOTTKY；
  界面 11 节点/电极区 451 节点 inactive；φBn/φBp/neq/peq/vsurfn/vsurfp 校核；
  暗态 V=0：ψ=−4.2、n=neq（相对 0）、p=peq（4.8e-10），1 it 收敛；
  1e-10 sun 短路：p/peq=1.000129、n/neq=1、|J_robin|=6.0e-14 ≪ Jgen=4.13e-9 mA/cm²
  （阻挡背接触：光电流在前接触复合，无隧穿时无外电流）。
- **已知数值边界**（阶段 1 记录）：Schottky-only 光照 ramp 在 G≈1e-5…1 时，空穴需
  从 peq=24 升至 J/(q·vsurp)~1.6e11 cm⁻³ 才能导通，p++ 耗尽层 Jacobian 近奇异
  （带状 LU 残差 ~1e-10 放大为 lnZ 步长 ~0.1–1），Newton 残差停 ~1e-5 达 80 it；
  官方 0.1 sun str 的 p=25.65≈peq 说明真实器件由 UST 隧道电流承担光电流，故
  阶段 2 需先接 UST `G_T`（Eq 3-196–198）再做完整 6 值 J-V。
- 默认路径：`sch_mask=NULL` → 所有新分支不进入，既有 2D 用例逐位不变
  （solarex11 默认 6e19 门禁与 run_all 回归验证）。
