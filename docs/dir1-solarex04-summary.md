# dir1 solarex04 内核对标总结（Phase 0 + B1–B19）

- 仓库：`D:\pvsim-kernel`；本文件分支 `dir1/solarex04-kernel-b20`（自 b19 tip `f04b858`，docs-only）。
- 分支链：`main(97eced6) → phase0 → b1 → … → b19` **线性**（每支自上一支）；最后一次代码改动在
  b15 `eafd903`，b16–b19 为 docs-only；b19 tip `f04b858` 即全量（含全部 opt-in 开关 + docs §0–§21）。
- 默认路径始终逐位不变；无 ABI 改动；所有开关为 env-gated opt-in。

## 1. 结论清单（关键数字）

- **Phase 0**：内核 `mark_contact_layer` 用「平衡少子 <1 cm⁻³」把整个 InGaP 窗层（ni=417）误判为接触层
  cpl → 光生空穴不输运，600 nm 平台 0.042 vs Atlas 0.311；deck 的 `interface s.s` 未解析；nodes=201
  时 200 nm Ge 层仅 1 区间导致 G_OPT 分配错（0.988/0.012 vs 0.939/0.061）。
- **B1**：`PVK_CPL_MINOR_FLOOR=1e-14` 释放 InGaP 为有源层：600 nm EQE 0.0415（平台初值；B1 默认
  0.0306）→ **0.2170**（非守恒平均口径），650 0.5067→0.5422；默认门禁 38/38 +0.000、37/37 PASS。
- **B2**：`PVK_IFACE_SRV`（SRH 型面复合，mode1 取窄带隙 Ge 侧）：s=1e6 时 650 0.5422→**0.4051**
  （贴近 Atlas 0.4407），600 0.2170→0.1568；mode0（几何平均）几乎无效（ΔEv 使 p_if 仅 ~1e8）。
- **B3**：发现终端电流不守恒：J_cath vs J_anode 差 7–65%（600 SRV on 达 65%）；Atlas 口径是
  |i.anode|/source，按 anode 口径 600 off 0.2411；FD/BGN 解析估算仅影响几个%～15%。
- **B4**：`PVK_CONSERVE_TOL=1e-2`（E1）压到守恒：600 off **0.1929**、600 on(1e6) **0.1181**、
  650 off **0.5263**、650 on **0.3873**（imb ≤0.5%）；E2 无 E1 加密到 1600 反失真（EQE_anode 0.517）。
- **B5**：E1@nodes 800/1200/1600：600 off 0.1929/0.1949/0.1949、650 off 0.5263/0.5258/0.5304
  （**网格无关**，imb <1%）；600 on 1e6 在 1600 需 tol=2e-2（0.1179）；Gfr 随网格仅漂 0.1–0.2 pt。
- **B6**：`PVK_IFACE_BO_SCALE`（仅缩放 SG 带阶）破坏平衡零电流 → nan，E_A 无效；E1 下 SRV 重标定
  mode1 **s≈5e5** 使 650=**0.4394**（Atlas 0.4407），该 s 下 600=0.1461。
- **B7**：Atlas `.str`：InGaP 末节点 0.992 µm P=2.32e8、E_Fp−Ev=0.644、异质边 dPHIP=1.181；
  内核 P(997.33)=4.52e9 → P(1000)=1.225e6、E_Fp−Ev(1000)=0.779、dPHIP=1.022、JP_edge=-2.437。
- **B8**：`PVK_IFACE_NODE_SIDE=1` 把边界层左移一格：P(997.33)=1.70e6；600 off 0.1929→0.1937
  （EQE 几乎不动）→ 节点归属不是原因。
- **B9**：`PVK_IFACE_H_L_NM`（2.67/4/8/16 nm，H_R 固定 1.94，另 H_R=4/8）：600 off
  0.1929/0.1946/0.1926/0.1923；P(1000) 恒 1.225–1.226e6、dPHIP_R 1.022→1.012（H_L）→ 网格几何不是原因。
- **B10**：E1 下 mup 50/200/500/1000：600 off 0.1929/0.2196/0.2255/**0.2275**（饱和），600 5e5
  0.1461→0.1705，650 0.5263→0.5297；`PVK_FD=1`（FD 原型，含 FD 一致 SG 自变量）：600 off 0.1928、
  600 5e5 0.1504、650 off 0.5256（变化 −0.05%～+2.9%，不能解释缺口）。
- **B11**：`PVK_IFACE_DIPOLE_EV` 正向 0.05–0.3（降 ΔEv）：600 off 0.1916/0.1914/0.1925/0.1911
  （不升反略降）；P(1000) 仅到 1.51e6，dPHIP_R 1.022→0.807（离 Atlas 1.18 更远）→ 无"降 ΔEv"能补 600。
- **B12**：Atlas `.str` eMob/hMob 实测：InGaP **2450/125**（层内恒定，CONMOB 未降）、Ge 3900/1900；
  Atlas s.s 1e6 vs 0：600 0.31103→0.44080（−29.5%）、650 0.44066→0.54458（−19.1%）；内核 δ<0
  （增 ΔEv）：-0.2/-0.3 时 600 off 0.3422/0.3681 但 P_R→1e12–1.6e13、600 5e5 崩到 0.026/0.007。
- **B13**：InGaP 2450/125：600 off 0.2121、5e5 0.1617、1e6 0.1296；650 off 0.5282、5e5 0.4408
  （Atlas 0.44066）、1e6 0.3884；mup=125 单独即复现，mun=2450 单独与基线逐位相同（mun 无影响）。
- **B14**：2450/125 剖面：P(1000)=1.38e6（+13%）、E_Fp−Ev=0.776（Atlas 0.644）、dPHIP=1.023、
  0.9973→1.000 降 1478×（Atlas 10×）；边界层仍在，异质边 dPHIP 不动。
- **B15**：`PVK_IFACE_MU_MODE`（调和/算术）EQE 0.2129/0.2135；`PVK_TE_VEL_CM_S` 1e6/1e7/1e8：600 off
  0.1901/0.2103/0.2126，vT=1e8 时 P(1000)=**1.703e8**、dPHIP=**1.147**（界面指标贴近 Atlas）但 EQE 不动
  → 异质边通量/界面边界层不是限流瓶颈。
- **B16**：G 分布与 Atlas 一致（吸收份额 0.6258 vs 0.6261；分段占比差 <1 pt）；InGaP τ 4e-9/4e-8/4e-7：
  600 EQE 0.2121/0.2281/0.2296（饱和），R/G 仅 5.4%/0.58%/0.06%；400–650 谱显示缺口在短波，650 吻合。
- **B17**：**600 nm 缺口主因 = Atlas 2D 顶电极仅覆盖 20% 宽**：改全宽电极（1D 等价）后 600 腰斩
  （0.31103→**0.15779**，no_ss 0.44080→**0.22194**），650 仅 −2%（0.44066→0.43287 / 0.54458→0.53346）；
  内核顶 srv S=1e5 时 600=0.3085、S=1e3 时 0.4995，650=0.5454。
- **B18**：全宽 1D 口径：no_ss 下 500–650 吻合 **87.5–101.5%**（600 95.6%、650 99.0%）；带 s.s 口径内核
  s=5e5 在 550–650 吻合 **101–107%**；20% 电极 1D 等效顶 S_eff≈**1.4e4**（no_ss，同时匹配 600/650）/
  9.6e4（ss 600-only）；500 nm/5e5 为 E1 正确拒绝的非守恒病态点（tol 2e-2 同失败；E1 off 收敛但失衡 34%）。
- **B19**：400–450 剩余：G 与 α 一致（吸收 0.574/0.634、分段占比近同）；顶 S=∞ 时 400/450 0.0198/0.0570，
  S=1e5→0.130/0.178、S=1e3→0.354/0.424；nodes 1600/S=∞ 直接 nok=0/1；Atlas 首自由节点 100 nm vs
  内核 7.7 nm → 残差 = 顶接触无限复合边界层 + 顶网格解析差（非光学、非 s.s）。

## 2. 分支与开关清单

| 分支 | commit | env / 改动 | 作用 | 默认 | 结论 |
|---|---|---|---|---|---|
| phase0 | fb03bd6 | docs | 阶段 0 调研 | — | 保留（历史） |
| b1 | 8be9563 | `PVK_CPL_MINOR_FLOOR` | cpl 判定少子下限 | unset=1.0 旧行为 | **核心保留** |
| b2 | 4c3ad40 | `PVK_IFACE_SRV="sn,sp,layer,mode"` | 异质界面 SRH 面复合 | unset=关 | **核心保留** |
| b3 | 901ed6c | docs | B3 归因（终端不守恒） | — | 保留 |
| b4 | 2b283ae | `PVK_CONSERVE_TOL` | E1 终端守恒判据 | unset=关 | **核心保留** |
| b5 | 4c8d144 | docs | E1 网格对比 | — | 保留 |
| b6 | 7730b5f | `PVK_IFACE_BO_SCALE` | 仅缩放 SG 带阶 | unset=1.0 | 诊断型，**丢弃**（破坏平衡） |
| b7 | ee2902b | docs | Atlas 剖面对照 | — | 保留 |
| b8 | 1aa5092 | `PVK_IFACE_NODE_SIDE` | 界面节点归右层 | 0 | 诊断型，**丢弃** |
| b9 | e8f1e49 | `PVK_IFACE_H_L_NM/H_R_NM` | 异质首格宽覆盖 + sig_h | 0 | 诊断型，**丢弃**（含 mesh 签名字段） |
| b10 | 189addf | `PVK_FD` | FD 原型 + FD 一致 SG 自变量 | 0 | 暂留 opt-in/FD 原型（ni 仍 Boltzmann；不默认开） |
| b11 | 3c79152 | `PVK_IFACE_DIPOLE_EV` | 一致界面偶极子 χ 平移 | 0 | 诊断型，**丢弃** |
| b12 | 6d005cf | docs | eMob/hMob、s.s 0 vs 1e6、δ<0 | — | 保留 |
| b13 | 3549097 | docs | 2450/125 对照 | — | 保留 |
| b14 | ee44a67 | docs | 2450/125 剖面 | — | 保留 |
| b15 | eafd903 | `PVK_IFACE_MU_MODE`、`PVK_TE_VEL_CM_S` | 异质边 μ 平均 / TE 限流 | 0 | 诊断型，**丢弃** |
| b16 | ec7adb4 | docs | G/寿命/收集谱 | — | 保留 |
| b17 | b33a750 | docs | 顶接触 S / Atlas 全宽电极 | — | 保留 |
| b18 | 2b4a80f | docs | 全宽谱 / S_eff / 500/5e5 诊断 | — | 保留 |
| b19 | f04b858 | docs | 400–450 短波诊断 | — | 保留（tip=全量） |

- 清理记录（B21，分支 `dir1/solarex04-kernel-cleanup`，基于合入后的 main）：上表标 **丢弃** 的
  b6/b8/b9/b11/b15 诊断型开关已删除（开关代码、helper、`pvk_internal.h` 的 `sig_h_l/sig_h_r` 等一并清净）；
  b1 `PVK_CPL_MINOR_FLOOR`、b2 `PVK_IFACE_SRV`、b4 `PVK_CONSERVE_TOL`、b10 `PVK_FD` 保留；默认路径逐位不变。

## 3. 合并 / 取舍计划（本轮只计划，不合并、不 push）

- **建议 A（推荐）：整链一次 merge b19 tip `f04b858` → main**（或 squash merge）。所有新增开关默认关，
  默认逐位不变、无 ABI 改动，风险主要在代码体量；合后开 cleanup 分支删除诊断型开关/helper（见表）。
- **建议 B（最小核心）：只取三开关 b1 `PVK_CPL_MINOR_FLOOR` + b2 `PVK_IFACE_SRV` + b4
  `PVK_CONSERVE_TOL`**（可加 b10 FD 原型暂存）；因链中每步都动 docs，cherry-pick 需解冲突，建议从
  main 拉新支手工重放三个开关或 cherry-pick 后统一 docs。
- 去留：**留** CPL_MINOR_FLOOR、IFACE_SRV、CONSERVE_TOL；FD 原型可留 opt-in 供 ni.fermi/bgn 后续；
  **去** BO_SCALE、NODE_SIDE、H_L/H_R（连 pvk_internal.h sig_h_l/sig_h_r）、DIPOLE、MU_MODE、TE_VEL。
- 合并前验证：干净 cmake 构建（Release）+ `deck_baseline_gate` 38/38 全 +0.000 +
  `run_all_benchmarks` 37/37 PASS + 默认 solarex04 600 off 0.1929 对照；确认无 ABI 变更。
- vendor DLL 同步是单独步骤（合 main 后另做）：重建 vendor/libpvk.dll、更新 md5/文档，不在内核 merge 内。

## 4. 未决 / backlog

- 400–450 nm：顶接触无限空穴复合边界层 + 接触网格解析差（需有限顶 S 或对齐 Atlas 顶网格/接触模型）。
- 500 nm/5e5：known-unsupported 病态例（E1 正确拒绝；E1 off 非守恒 34%），不纳入冻结指标。
- FD 原型：ni 仍 Boltzmann；Atlas `ni.fermi`/`bgn` 未实现（opt-in 未默认开）。
- 平台侧落地：Atlas InGaP 迁移率 2450/125（真实 deck 有效值，非 Si/GaAs 表）、1D 等效顶 S_eff
  （no_ss≈1.4e4；ss 600-only≈9.6e4）与界面 SRV 定标（mode1 s≈5e5 ≈ Atlas s.s=1e6）如何进入预设/材料库。
- Atlas 2D 20% 顶电极 deck 无法用纯 1D 直接等价，需约定 1D 等效 S_eff 或在平台标注为 2D-only。

## 5. 平台侧现状与待接线（只列，不写代码）

- 已合 main：**stage 9（`9f12518`）**——`interface s.s` 解析 + `iface_srv` opt-in 已接。
- 待接线：
  1. `PVK_CPL_MINOR_FLOOR`（宽禁带窗层释放；默认/自动 1e-14 或按 deck 配置）；
  2. E1 `PVK_CONSERVE_TOL`（1e-2）注入与报告（EQE_anode + imb%、nok；invalid 不入冻结指标）；
  3. 顶接触 `srv_cm_s`（`stack[i]["params"]["srv"]` → material card `srv=`）需 deck/配置可设；
  4. InGaP 2450/125 迁移率预设/材料库修正（Atlas 实测；与 conmob 口径对齐）；
  5. `iface_srv` mode1 定标（s≈5e5）与 2D 部分电极 deck 的 1D S_eff（≈1.4e4 no_ss）策略/告警；
  6. 合并后 `vendor/libpvk.dll` 同步与 ABI 7 结构体核对（本轮无 ABI 改动，同步仍为独立步骤）。
