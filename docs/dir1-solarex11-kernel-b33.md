# B33：2D UST 局域隧穿率 G_T（`pvk2d_set_ust`，pvk2d ABI 10）

背景：solarex11 背接触 `contact name=anode workf=4.2 surf.rec` + `models … ust`；
B32/ABI 9 已补 Schottky 表面势 + 热电子/热空穴 Robin 电流边界，但 Schottky-only
光照时 p++ 耗尽层需空穴升至 ~1.6e11 才导通（Jacobian 病态、Newton 残差停 ~1e-5）。
Atlas 官方 1 sun str（BEAM NORMALIZE：b1=0.1 W/cm²=1 sun；口径更正见平台设计稿 §10）
接触行 n=neq、p/peq=1.075，光电流由 UST（Universal Schottky
Tunneling，Atlas 手册 §3.5.3 Eq 3-185/187）局域隧穿率 G_T 承担。本版加入 G_T
（opt-in，默认关）。

## 改动（`csrc/include/pvk2d.h`、`csrc/src/pvk2d.c`）

- **ABI 10**（`PVK2D_ABI_VERSION 9 → 10`，加法接口，结构体不变）：
  `PVK2D_CAP_UST (1u << 7)`；新 API：
  - `pvk2d_set_ust(ctx, mask, barrier_n, barrier_p, arich_n, arich_p,
    mtun_n, mtun_p)`：`mask=NULL` 清除；须在 `set_mesh` 后调用（否则
    `PVK_EAPI`）；mask 非空时校验逐节点 `barrier>=0`、`arich>0`、`mtun>0`、
    全数组有限、mask 非空；调用后 `have_state=0`、`need_seed=0`（与
    `pvk2d_set_schottky` 同语义）。
  - `pvk2d_set_ust_scale(ctx, scale)`：`scale` 有限时钳位到 `[0,1]`（非有限
    返回 `PVK_EINVAL`）；默认 1；只缩放 G_T，不失效状态（continuation 用，
    同 `pvk2d_set_trap_scale`）。
- **公式（Atlas Eq 3-185/187，单位 eV / cm / s）**：
  - 电子分支：`G_Te = (ARICHN·T·E/k_B) · χ_t · ln[(1+n/Nc)/(1+exp(−(Ec−EFM)/kT))]`
    `Ec = −(ψ+χ)`、`EFM = −V`、`ΔE_e = Ec − (EFM + φBn)`（= Ec − Ec(interface)）；
  - 空穴分支：`G_Tp = (ARICHP·T·E/k_B) · χ_t · ln[(1+p/Nv)/(1+exp(−(EFM−Ev)/kT))]`
    `Ev = Ec−Eg`、`ΔE_p = Ev − (EFM − φBp)`（= Ev − Ev(interface)）；
  - `χ_t = exp[−6.83e7·√(m_tun/m0)·ΔE_eV^1.5 / E_Vcm]`；`ΔE≤0` 钳位 `χ_t=1`；
    `χ_t<1e-300` 或指数 >700 截断为 0（G_T=0）；`k_B=1.380649e-23 J/K`
    （A·T·E/k_B 单位 cm⁻³s⁻¹）；γ=1。
  - 局部电场 `E = −∇ψ`（V/cm；ψ 单位 V、x/y 单位 cm；内部节点中心差分、
    边界单边）；分支按外法向 `+y`（阳极位于网格底部，`E_n = E_y = −∂ψ/∂y`）：
    `E_n<0` → 空穴分支，否则电子分支（Atlas：每节点只对一种载流子生效）。
  - **官方 str 校准（2026-12-24，solarex11_1e+020.str，1 sun、V=0；口径更正 §10）**：
    - 能量参照：平台 ψ_plat=ψ_Atlas−u_off，Ec=−(ψ_plat+χ) eV；str 接触行
      Ec=0.03 / Ev=−1.05 / ψ_Atlas=0.5228 与平台 ψ_s=−4.2 完全一致；
    - 势垒形式取舍：str 剖面显示 p++ 耗尽区（y=199.998–199.999）E_y<0、
      Ev 从 −1.05 升到 0.059；用界面参照 `Ev − Ev(interface)`（电子对称
      `Ec − Ec(interface)`，即 Eq 3-187 的 `EFM+qφb−Ec(x)`）。若用
      `EFM−Ev` 钳位会在 p++ 中性区 χ=1 给出 >1e30 cm⁻³s⁻¹ 伪率（与官方解
      矛盾），若用固定 φBp 则电流小 ~40×；
    - 有效质量标定：官方 str 剖面按本公式积分，m_tun_p=0.549（Si DOS 空穴
      质量）仅 0.08 mA/cm²、电子 0.191 在空穴分支不生效；反推使积分 =
      41.05 mA/cm² 的 m_tun_p ≈ **0.21**（平台默认，见 docs §43）。**口径更正
      （阶段 3a，平台设计稿 §10）**：该反推是 1D 单列积分（未计 37.5/500 µm
      接触宽占比）；2D 接触宽积分下 m=0.21 仅 12.3 mA/cm²，需 m≈0.16（E=−∇ψ）
      或 ≈0.13（E=str v[7]）；0.21 暂保留，Phase 1 重标定。
- **进方程**（`G_T` 为净复合率，log>0=漏汇；与内核 `q(g−Rr)` / `q(Rr−g)` 行同号）：
  只在 `ust_mask && ust_scale>0` 且非 `poisson_only` 时进入
  `pvk2d_assemble` 独立循环（默认路径/scale=0 整段不进入 → 旧路径逐位不变）：
  - 电子行 `R[N+i] −= q·G_Te·vol`；空穴行 `R[2N+i] += q·G_Tp·vol`
    （暗 V=0 细致平衡 `n=Nc exp(−Ec/kT)` / `p=Nv exp(Ev/kT)` ⇒ ln 项=0 ⇒ G_T=0）；
  - Jacobian：分支载流子浓度**解析导数** `∂lg/∂c = 1/(Ndos+c)`：
    `jadd(N+i,N+i, −q·vol·dG/dn·ni)`、`jadd(2N+i,2N+i, +q·vol·dG/dp·ni)`
    （列缩放 ×Yn/Zp 后即 ×n/×p；比 FD 在 1+c/N 抵消区更稳）；ψ 5 点模板
    FD（`hψ=1e-6 V`，列 = i、x/y 邻居，行内均有非零元）：
    `−q·vol·ΔG_Te/hψ` / `+q·vol·ΔG_Tp/hψ`（缺 ψ 项时 Newton 在 G≈0.65 后残差
    平台 4e-3@15it，补后每步 2–5 it）。
- **收敛接受**（均以 `ust_mask && ust_scale>0` 门控，默认/scale=0 路径不变）：
  `pvk2d_newton` 在 `rt<1e-7` 提前返回；`pvk2d_solve` 在 newton 失败但
  `res<1e-7` 时接受（残差平台 ~1e-8–1e-7，远低于物理精度；Schottky 1e-8
  阈值保持不变）。

## 构建与验证

- `csrc/build-b33`（msys2 UCRT64 gcc，Release，Unix Makefiles）：`libpvk.dll`
  290516 B，md5 `7a330e1e5f515d97860407900186bc9d`（同步平台 `vendor/libpvk.dll`
  同 md5）；`test_smoke.exe` `ALL TESTS PASSED`。
- 平台门禁 `scripts/solarex11_ust_gate.py`（ABI 10/CAP_UST；UST 掩码 99 节点
  9 行×11 列 y∈[199.9906,200]；暗 V=0 1 it、接触行 ψ=−4.2/n=neq/p=peq、
  G_T≈0；0.1 sun 短路（平台口径）n/neq=1、p/peq=1.233；1 sun 短路 Jsc=38.485、
  p/peq=3.445（官方 1-sun str 1.075）；1e19/1e20 J-V FF 趋势 0.522→0.810）；平台 6 值结果见
  `docs/dir1-solarex11-ust-phase0-design.md` §8 与平台 docs §43。
- 默认路径：`ust_mask=NULL` 或 `ust_scale=0` → 新循环不进入；新 DLL 与 B32
  ABI 9 DLL 在 solarex11 6e19 默认路径（equilibrium → V=0 → G×1e-3 →
  G×0.1）state psi/Yn/Zp 逐字节相等（平台 docs §43）。

## B33b（阶段 2b，ABI 仍 10）：UST 场差分邻点 inactive 退化单边

- 问题（2b 诊断）：UST 掩码含界面行 101（y=200），其 y 向中心差分用 row 100 与
  row 102；row 102 为 electrode/insulator inactive 节点（ψ 固定 ψ_neu）→ 界面行
  E_y 反号 → 误入电子分支（1e20 V=0.5/0.563/0.6 伪电子流 0.04/0.25/0.88 mA/cm²；
  1e19 更大 ~1.7 mA/cm²）。
- 修改（`csrc/src/pvk2d.c`，ABI 不变 = 10）：
  - `pvk2d_ust_eval_loc(..., int has_xm, int has_xp, int has_ym, int has_yp, ...)`：
    场差分按可用邻点选择——两侧 active 用中心差分；仅一侧 active 用该侧单边差分；
    都不可用为 0。
  - `pvk2d_ust_eval` 用 `c->active` 判定 has_*（NULL 时全可用，旧行为）。
  - assemble UST ψ-FD：列只含 i 与 active 邻居（inactive 邻居不 jadd）。
  - 平台 `perovskite/solvers/schottky_contact.py::ust_terminal_current` 同步同款
    单边/active 规则（无 active 数组时回退全连通）。
- 构建：`csrc/build-b33/libpvk.dll` **294612 B md5
  `596f0ca41d3419e827a6093e321b0e42`**（同步 `vendor/libpvk.dll`）；
  `test_smoke.exe ALL TESTS PASSED`。
- 效果：界面行 101 伪电子流消除；1e20 / 1e19 UST J-V 复跑与锁定值一致
  （38.485/0.6382/0.8102/19.90%；38.481/0.3907/0.5219/7.85%）；阶段 2b 诊断与
  what-if 结论见平台 `docs/dir1-solarex11-ust-phase0-design.md` §9。

## 阶段 3b（2026-12-25）：无内核改动（ABI 10 不变）

阶段 3b（M1 热电子 + UST 注入原型）三个 opt-in 变体（平台 `thermionic` 参数、
peq 参考体侧反推、UST 掩码内切）均未达阈值，且全部在平台/装配层实现，**内核源码与
DLL 未改**（`csrc/build-b33/libpvk.dll` md5 `596f0ca41d3419e827a6093e321b0e42`、
vendor 同 md5，ABI 10）。m_tun_p 候选 0.16（2D 官方 1e20 str 积分重标，属平台参数）仅作
记录，平台默认保持 0.21（待 M2 阶段统一标定并重锁 ust_gate）。结论与数字见平台
`docs/dir1-solarex11-ust-phase0-design.md` §11 与
`docs/dir1-solarex11-ust-contact-phase0.md` §5。

## 阶段 3c（2026-12-25）：无内核改动（ABI 10 不变）

阶段 3c M2（镜像 Atlas 近接触 y 网格 + 接触界面行光生置零）全部在平台装配层实现
（`back_rows` / `contact_gen_zero` opt-in，默认关），**内核源码与 DLL 未改**
（md5 `596f0ca41d3419e827a6093e321b0e42`、ABI 10）。接触行诊断：UST `lg=log(1+p/Nv)`
在 p/Nv≈1e-18 处双精度下溢为 0，接触节点光生滞留 → 平台接触行 EFp_s 偏低 24–32 mV
（镜像网格 + 接触行零光生后 p/peq=1.066、EFp_s=−1.66 mV 对齐官方 1.075/−1.86 mV）；
Voc/暗 J0 未变。详见平台 `docs/dir1-solarex11-ust-phase0-design.md` §12 与
`docs/dir1-solarex11-ust-contact-phase0.md` §6。

## 阶段 3d（2026-12-25）：无内核改动（ABI 10 不变）；iface_srv 配对观察

阶段 3d（3c 设置下 V>0 暗电流缺口诊断）未改内核（md5 `596f0ca41d3419e827a6093e321b0e42`）。
观察：B26 `pvk2d_assemble` 的 iface_srv 用 `den=(p+ni)/sp+(n+ni)/sn`，与 Atlas 手册 Eq 3-386
的物理配对（p 型基区 U≈n·S.N）相反；官方 1e20 str 背面（x=242, n_s=1.483e12）按 S.N=1000 积分
x>38.8 得 0.186 mA/cm² ≈ 官方 Jsc 损失 0.206 mA，与 S.N 配对的读法一致。平台层交换 (sn,sp)
传入 what-if：暗 J0(n=1)@0.50 ×4.8（3.45e-12，仍差 4×、n=1.27）、1-sun Jsc 38.49→37.35（深区 n
8.5× 官方）→ 单改配对不闭合，未入内核。详见平台 `docs/dir1-solarex11-ust-phase0-design.md` §13。

## 阶段 3e（2026-12-25）：无内核改动（ABI 10 不变）；平台 opt-in 原型

阶段 3e 未改内核（md5 `596f0ca41d3419e827a6093e321b0e42`）。平台新增 opt-in：
`build_solarex11_case(optics="atlas_beam_aligned")`（官方 beam 口径：0.3–1.2 µm + 接触列 Al 镜
R=0.87/其余列 TMM Si/SiN(0.2µm)/air 背反射）与 `run_solarex11_jv_ust(srv_atlas_pairing=False)`
（把 (sn,sp) 交换传入 `pvk2d_set_iface_srv` 以模拟 Atlas Eq 3-386 配对 (p+ni)/S.N+(n+ni)/S.P，
kernel 现为 (p+ni)/sp+(n+ni)/sn，未改）。实测：aligned 光学 jgen 40.07、Jsc 37.31（变差）、深基 EFn/n
基本不变；+srv 配对 Jsc 36.37、暗 J0 3.45e-12（n=1.27）、Voc≈0.64 → 均不闭合。详见平台
`docs/dir1-solarex11-ust-phase0-design.md` §14。

## 阶段 3f（2026-12-25）：无内核改动（ABI 10 不变）

阶段 3f 仅平台 docs（`docs/dir1-solarex11-ust-optin-recommended.md` 定稿 + 设计稿 §15/§9）与探针
（发射极掺杂核对一致；consrh NSRHN=5e16 无影响；analytic 发射极 EFp 改善但暗 J0 低 3×）→ 负结果，
未改内核（md5 `596f0ca41d3419e827a6093e321b0e42`）。

## 阶段 3g（2026-12-25）：无内核改动（ABI 10 不变）

阶段 3g 仅平台 docs/探针（前表面 + 阴极边界对照：顶行 ohmic Dirichlet 与官方一致、`s.x` SRV 在电极处不生效、
EFp 差主因 = 常数 μ vs ANALYTIC；内核既有 top_srv/surf Robin what-if 收敛但不闭合 J0）→ 负结果，未改内核
（md5 `596f0ca41d3419e827a6093e321b0e42`）。

## 阶段 3h（2026-12-25）：无内核改动（ABI 10 不变）

阶段 3h 平台新增 opt-in `run_solarex11_jv_ust(..., top_gen_zero=False)`（默认 False，默认逐位不变）+ 组合 what-if
（srv 配对+analytic、+Robin top、top_gen_zero+analytic）均未过 Jsc/J0 阈值；top_gen_zero 证明顶行 G 只是记账
（状态逐位一致，jgen 41.2566→39.5401）。内核未改（md5 `596f0ca41d3419e827a6093e321b0e42`）；门禁 ust/2d PASS。

## 阶段 3i（2026-12-25）：封版轮，无内核改动（ABI 10 不变）

阶段 3i 仅平台 docs/探针（1e19 str 对照：结劈裂与 1e20 一致 ±1 mV，389 mV 接触降落在背接触；平台 1e20 暗
J0 分解：总 1.099e-12 = cath_p 7.14e-13（65%，×19.6→1.4e-11）+ rec_tot 3.50e-13 + rob 6.0e-14；19× 无
deck 自洽机制）→ 封版。内核未改（md5 `596f0ca41d3419e827a6093e321b0e42`）。

## 阶段 3j（2026-12-25）：UST-best 入口 + 门禁，无内核改动（ABI 10 不变）

阶段 3j 平台新增 opt-in 入口 `UST_BEST_BACK_ROWS` / `UST_BEST_KWARGS` / `run_solarex11_jv_ust_best`
（默认参数不变）与独立小门禁 `scripts/solarex11_ust_best_gate.py`；内核未改（md5 `596f0ca41d3419e827a6093e321b0e42`）。
