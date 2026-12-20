# dir1 solarex04 内核侧 Phase 0：短波差距根因与 opt-in 设计

- 日期：2026-12-20
- 状态：Phase 0（只读诊断 + 设计；**无代码改动**）
- 基线：内核 `97eced6`（main）；平台 main `b3c3753`（含阶段 8 Python TMM 修复）
- 对象：Silvaco 官方示例 solarex04（InGaP 1 µm n 8e17 / Ge 0.2 µm n 6e18 / Ge 50 µm p 8.5e17）

## 0. 结论摘要

600 nm EQE 差距（平台 spectral 0.042 vs Silvaco 0.311）的主因是**内核把整个 InGaP 窗层判成了
接触层**：`mark_contact_layer`（`csrc/src/solver.c:2368`）对紧邻电极的层用
「平衡少子密度 < 1 cm⁻³」判定"少子已消失→整层 cpl"，而 InGaP 的 ni=417、p0=ni²/n=2.2e-13
触发该条件，整层 20 个节点（8.9–1000 nm）被置 cpl=1：多数 φn 钉电极、少数 φp 沿 cpl 链平
（Jp=0）→ InGaP 的光生空穴（占 600 nm 吸收 93.7%）既不积累也不输运，平台只收 Ge 的 0.041。

Atlas 完整解空穴连续性：`.str` 里 InGaP 空穴密度 p=1e10–1e11（G·τp，τp=4 ns），Efp 跨
InGaP/Ge 界面（ΔEv≈1.27 eV）跳变 1.36 eV，anode 空穴电流 15.05 A/m²（≈44% InGaP 吸收被收集）。

650 nm 差距（内核 0.5035 = Ge 吸收 100% vs Atlas 0.4407 = 87%）：deck 的
`interface s.s y.min=0.9 y.max=1.1 s.n=1e6 s.p=1e6` 在平台 1D 路径未解析/未施加（`silvaco_deck.py`
无 interface 关键字）→ 缺界面 SRV，Ge 近界面光生空穴全部被收。

另有独立的网格/光学问题（第三项）：默认 nodes=201 时 200 nm Ge 层 m=1 区间、`layer_grade`
（`mesh.c:42`）在 m<2 时不界面加密、界面节点归左层 → G_OPT 逐层分配 0.988/0.012 vs 精确
0.939/0.061。nodes≥~700 修复该项但 V=0 牛顿解不稳（未决，见 §1.3）。

## 1. 证据

### 1.1 网格与 G_OPT（平台 `layer2_pilot.internal_run`，spectrum=([600],[1])，coherent=True）

| nodes | n_nodes | 逐层节点数(ingap/Ge0.2/Ge50) | x≈1000 nm | x≈1200 nm | G 逐层占比 |
|---|---|---|---|---|---|
| 201 | 216 | 12 / 1 / 203 | 990.3, 1000.0, 1200.0 | 1000.0, 1200.0, 1210.3 | 0.9874 / 0.0118 / 0.0008 |
| 640 | 654 | 19 / 1 / 634 | 996.4, 1000.0, 1200.0 | 1000.0, 1200.0, 1203.2 | 0.9883 / 0.0109 / 0.0007 |
| 700 | 724 | 21 / 12 / 691 | 996.9, 1000.0, 1001.94 | 1198.1, 1200.0, 1202.9 | 0.9375 / 0.0623 / 0.0002 |
| 精确 TMM | — | — | — | — | 0.9386 / 0.0612 / 0.0002 |

- `mesh.c:161` `per_layer` 按厚度比例 + `round`，200 nm 层在 nodes≤640 时 per_layer=2 → m=1；
  `mesh.c:42` `if (!(refine > 0.0) || m < 2)` 直接均匀，无界面加密。
- `mesh.c:189` `start_idx = (li==0)?0:1`：界面节点由左层末节点写入（1000 nm 归 InGaP），Ge 层在
  自己前表面没有节点；`optics.c:420-429` 逐节点 q=n·k|E|² 梯形积分 → Ge 吸收欠算 ~9×。
- 600 nm Ge α=4πk/λ≈2.7e4 cm⁻¹（吸收长度 34 nm）；唯一的 Ge 节点在 200 nm 深处（q 已 e^{-5.8}）。
- nodes=700（per_layer[1]=3→m=2→`layer_grade` 界面加密，首格 1.94 nm）后 600 nm G 与精确 TMM 一致；
  650 nm 同样 [0.094/0.834/0.072] vs 精确 [0.0919/0.8360/0.0721]（前次探针）。

### 1.2 cpl 掩码（B 主因）

- `solver.c:2383-2386`：`thr = 1e3*max(ni,1)`；`if (!(fmax(nn,pp) > thr)) break;`
  `if (fmin(nn, pp) > 1.0) break; /* 少子可解：留给漂移扩散 */`；否则 `m->cpl[i]=1`。
- InGaP：ni=417 → thr=4.17e5；nn=8e17 > thr；pp=ni²/nn=2.2e-13 < 1 → **不 break**，整层 20 节点
  cpl=1（PVK_DEBUG：`contact layer: cathode 20 nodes (8.9..1000.0 nm, lay=0, maj=1), anode 0 nodes`）。
- cpl 行（solver.c:679-700, 872-895）：多数 φn=wn_bc（钉电极）；少数 φp 沿链平（u[2n+i]=u[2n+in]，
  Jp=0）。InGaP 层内空穴连续性方程被删（进入 hidden 行，不参与判据）。
- 数值验证（nodes=800，600 nm AM1.5 φ，V=0，PVK_DEBUG）：
  - 求解用 `mode=0`（完整双载流子），**不是** eq_minority 兜底；
  - `P`（空穴）：InGaP 内最大 2.66e-10；P(x=1000)=6.8e-11 vs P(x=1001.94, Ge)=1.04e11
    → 比值 1.5e21 ≈ exp(ΔEv/kT)（准费米连续，平衡玻尔兹曼比）；无空穴注入 Ge；
  - J0=-29.63 mA/cm² → EQE_direct=0.0415 ≈ Ge 吸收 0.0410。
- Atlas 对照（单 λ=0.6 `.str`/deckbuild out）：p(InGaP)=4.4e10(0.4 µm)/8.3e9(0.95 µm)；Efp 跨界面
  跳变 1.36 eV；cathode In=+19.92/Ip=-4.87，anode Ip=-15.05；Photon absorption rate 积分
  0.940/0.0597/0.0003 = 精确 TMM。变体：InGaP 透明 0.383、0.3 µm 0.471、2 µm 0.149。
- 650 nm：内核 EQE_direct 0.5035 = Ge 吸收 0.5037（100%）；Atlas 0.4407（87%）。deck 的
  `interface s.s s.n/s.p=1e6` 未被 `silvaco_deck.py` 解析（无 interface 关键字）→ 无界面 SRV。

### 1.3 nodes≥700 的 V=0 牛顿不稳（暗态，未决）

- `%TEMP%\dir1_kernel_phase0\out_700_dark.txt`：nodes=700 暗态 V=0 `nok=0, J=[nan]`。
- `dbg_700_dark.log`：rn 序列 it=0..5: 5.2e11→3.7e9→2.2e5→6.9e2→28.8→1.17；it=6 后
  `not converged: status=0 iters=6 rn=6.849e-01`（线搜索 Armijo 失败→ break，PVK_ECONV 未 set）；
  `rel_residual=3.322e-02 hid=0.000e+00`；cold retry `conv=0 it=6 r=5.70e-01`；
  `terminal J: cathode=4.26e-5 anode=-1.80e-6` 且 J=[nan]。
- 早期 rmax 位置：node 22（x=1001.94 nm，层 1 首内节点，kind=1）/ node 33（1200 nm 界面）/ node 721
  （x=51191 nm，底端）；接触层仍是 cathode 20 节点、anode 0 节点。
- **未决**：为何加密后在 rn≈0.7 处线搜索失败（与 cpl 掩码/首格 1.94 nm/底端 node 721 的关系）。
  需要：md=0/md=1 分离实验 + 残差行 dump（`PVK_DEBUG` 已有 dump_worst_rows）+ 关 cpl 对照。

## 2. opt-in 原型设计（默认逐位不变、无 ABI 改动、可回滚）

### B1（推荐先做）cpl 掩码对窗层豁免
- 候选：
  a) 环境变量 `PVK_CPL_MINOR_FLOOR`（默认 1.0）：把 `fmin(nn,pp) > floor` 的绝对阈值做成可调，
     原型设 1e-14（InGaP p0=2.2e-13 > 1e-14 → 不钉）；
  b) 判据改为相对：`fmin(nn,pp) > 1e-10 * fmax(nn,pp)`（InGaP 2.2e-13/8e17=2.7e-31 → 仍钉，不适用）；
  c) 仅当层为 `is_contact` 或整层少子 < 1e-30 才整层 cpl；否则只在电极侧 1-2 节点 cpl。
- 推荐 a) 做原型（改动最小）+ c) 做正式方案评估；默认值不变时现存结果逐位一致。
- 验收：solarex04 nodes=800、600 nm：InGaP P 升到 ≥1e9 量级，EQE_direct 0.042 → ≥0.25（目标 0.311）；
  650 nm 不劣化；deck_baseline 38 例 +0.000、run_all 37/37（默认路径）。

### B2 异质界面 SRV（s.n/s.p）
- 把 deck `interface s.s ... s.n=1e6 s.p=1e6` 解析进 stack（per-interface srv），在 kernel 界面边两侧
  节点加复合通量（参考 `srv_out_flux`，solver.c:236 附近），opt-in 配置键，默认 0。
- 验收：650 nm EQE_direct 0.5035 → ~0.44（Ge 的 ~87%）；600 nm 与 B1 叠加后接近 0.31。

### A 网格/光学
- 候选：① `layer_grade` 在 `refine>0 && m<2` 时仍按 refine 展开（或 per_layer 薄层下限 ≥3 节点）；
  ② optics 层积分对界面节点按左右两侧材料各算一次 q（仅修 optics 不改网格，但 G(x) 在 Ge 内仍只有
  1 个节点，DD 仍缺前 34 nm 的产生）；
  - 推荐 ①（opt-in 开关，例如 mesh 关键字 `thin.refine=1`），②只作诊断；
  - 前置：先解 §1.3 的 V=0 牛顿不稳（否则 nodes≥700 不可用）。
- 验收：默认 201 节点逐位不变；opt-in 后 600/650 nm G 逐层占比 = 精确 TMM（0.9386/0.0612/0.0002、
  0.0919/0.8360/0.0721）；600 nm EQE_direct 的 Ge 部分 = 0.041。

## 3. B1 原型结果（2026-12-20，分支 dir1/solarex04-kernel-b1）

- 改动（仅 `csrc/src/solver.c::mark_contact_layer`）：新增环境变量 `PVK_CPL_MINOR_FLOOR`
  （每次标记读一次，非热点；未设/<=0/非有限取 1.0 = 原行为逐位不变），cathode/anode 两处
  `fmin(nn,pp) > 1.0` 改为 `> minor_floor`（两处共用同一 floor）。无 ABI 改动。
- 构建：`csrc/build-b1/libpvk.dll`（独立目录，未覆盖 vendor），md5 `b042e47b6c05c290108e52791e6a0b88`；
  门禁日志在 `csrc/build-b1/{deck_baseline_gate.log,run_all_benchmarks.log}`。
- A/B 口径：`layer2_pilot.internal_run`，nodes=800（实际 824 节点），coherent=True，v_stop=0.0，
  单波长 `spectrum=([λ],[1e17])`（φ=1e17 cm⁻²s⁻¹，约 0.67 sun）；EQE_direct=|J|·1e-3/(q·φ)。
  另测 φ=1e16 作通量敏感性；G_OPT 由本 DLL 计算，与开关无关。

| 开关 | 600 nm nok | 600 J (mA/cm²) | 600 EQE_direct | 600 Pmax(InGaP) | 650 nm nok | 650 J | 650 EQE_direct | 650 Pmax(InGaP) |
|---|---|---|---|---|---|---|---|---|
| 默认 (unset) | 1/1 | -0.4910 | **0.0306** | 6.2e-12 | 1/1 | -8.1175 | **0.5067** | 5.6e-11 |
| 1e-12 | 1/1 | -0.4910 | 0.0306 | 6.2e-12 | 1/1 | -8.1175 | 0.5067 | 5.6e-11 |
| 1e-14 | 1/1 | -3.4771 | **0.2170** | 4.66e11 | 1/1 | -8.6864 | **0.5422** | 4.13e10 |
| 1e-15 | 1/1 | -3.4771 | 0.2170 | 4.66e11 | 1/1 | -8.6864 | 0.5422 | 4.13e10 |

- G 逐层占比（所有行相同）：600 nm [0.9377, 0.0621, 0.0002]；650 nm [0.0932, 0.8323, 0.0746]；
  qG_abs/qG_all（φ=1e17）：600 10.032/10.697 mA/cm²（A=0.6677），650 8.0573/8.8858（A=0.5546）。
- PVK_DEBUG（nodes=800）：默认 `contact layer: cathode 22 nodes (7.7..1000.0 nm, lay=0, maj=1), anode 0 nodes`；
  floor=1e-14 → `cathode 0 nodes ..., anode 0 nodes`（整层 InGaP 释放为有源层，空穴连续性恢复）。
- 默认逐位：vendor/libpvk.dll 与 build-b1 默认路径在 nodes=800、600/650 nm 上 J、EQE、Pmax、Gfr、qG
  打印位数完全相同。
- 通量敏感性：φ=1e16 时默认 600/650 = 0.0364/0.3951，floor=1e-14 = 0.1854/0.5466（小电流 0.06–0.3 mA/cm²
  接近求解器 relaxed-accept 噪声地板，偏高/偏低 10–30%；φ=1e17 的 600/650 结果与 650 的 0.54 一致）。
- nodes=201（可选）：默认 600/650 = 0.0001/0.3434；floor=1e-14 = 0.1607/0.4406（650 已≈Silvaco 0.4407；
  600 仍受 §1.1 网格/光学 G 欠采样 0.9874/0.0118/0.0008 限制）。
- 门禁（新 DLL、不设开关）：`deck_baseline_gate.py` PASS（38 例全部 +0.000）；`run_all_benchmarks.py`
  37/37 PASS（结论：全部通过）。
- 结论：B1 开关释放 InGaP 后 P 从 ~1e-12 升到 4.7e11（Atlas 1e10–1e11 量级，机制确认）；600 nm
  EQE_direct 0.031→0.217（**未到 0.25 验收线**，Silvaco 0.311）；650 nm 0.507→0.542（离 Atlas 0.441 更远，
  印证缺 B2 界面 SRV）。剩余 600 nm 缺口候选原因：① Ge 部分仅收 74%（0.0306 vs Ge 吸收 0.0416）；
  ② InGaP 空穴收集 0.186/0.626≈30% vs Atlas 44%（mup=50 是文献值、非 Silvaco 默认+conmob，且缺
  fermi/ni.fermi/bgn/界面 s.p=1e6）；③ nodes=800 V=0 求解噪声地板（§1.3）。**未决**：②的贡献需
  关 conmob/改 mup/Fermi-Dirac 的敏感性实验分离；建议下一轮 B2 界面 SRV + InGaP 输运参数敏感性，
  默认开关保持关闭。

## 4. B2 原型与消融结果（2026-12-20，分支 dir1/solarex04-kernel-b2）

- 构建：`csrc/build-b2/libpvk.dll`，md5 `4cbef24b91df34307ebf9ea4dca62471`；日志 `csrc/build-b2/`。
- 改动（仅 `csrc/src/solver.c`，默认关）：`pvk_model` 加 `iface_srv_*`（8 项上限）；
  `model_init` 解析 `PVK_IFACE_SRV="sn,sp[,layer[,mode]];..."`（未设=关；`layer` 缺省 0，
  sn/sp 任一 ≤0 忽略）；`iface_srv_match` 要求边两侧 `node_layer` 不同且 |Δχ| 或 |ΔEg| > 0.01 eV；
  `iface_srv_edge_u/iface_srv_node_src` 在 `residual` 与 `residual_local` 的 src 加 U_s/hc（雅可比一致）。
- 公式（Atlas 表面复合 SRH 型）：`U_s=(n·p−ni²)/[(p+ni)/sp+(n+ni)/sn]` [cm⁻²s⁻¹]，p1=n1=ni。
  mode 0：n,p,ni 取两侧几何平均（=对数平均），面复合落在界面节点 i（左层，x=界面坐标）；
  mode 1：n,p,ni 取窄带隙侧节点（本例 Ge），面复合落在该侧节点（先试"Ge 密度挂在 InGaP 节点"
  → nok=0/1、EQE=nan：用邻居密度却耦合自身 φp，病态；改落在密度所在节点后全部 nok=1/1）。
  平衡时 np=ni²（逐节点）⇒ U_s=0，细致平衡成立。
- 口径：nodes=800，`PVK_CPL_MINOR_FLOOR=1e-14`（B1），coherent=True，v_stop=0，spectrum=([λ],[1e17])，
  EQE_direct=|J|·1e-3/(qφ)；全部 nok=1/1（除注明）。

| PVK_IFACE_SRV | 600 mode0 | 650 mode0 | 600 mode1 | 650 mode1 |
|---|---|---|---|---|
| 不设 / 0,0 | 0.2170 | 0.5422 | 0.2170 | 0.5422 |
| 1e5,1e5 | 0.2169 | 0.5421 | 0.2066 | 0.5204 |
| 1e6,1e6 | 0.2158 | 0.5426 | **0.1568** | **0.4051** |
| 1e7,1e7 | 0.2083 | nan (nok=0/1) | 0.0334 | 0.2471 |

- mode 0（几何平均）在 s=1e6 几乎无效果（−0.001/+0.0004）：ΔEv=1.27 eV 使 InGaP 界面
  p=1.2e6、Ge 侧 p=1.3e10，p_if=√≈1.2e8 → U_s≈p_if·sn≈1.2e14 cm⁻²s⁻¹，仅为生成通量
  （6.7e16 cm⁻²s⁻¹ 量级）的 ~0.2% → 几何平均不能解释 Atlas 650 差距。
- mode 1（窄带隙侧）s=1e6：650 0.5422→0.4051（向 Silvaco 0.4407 靠近，略过冲 −0.036）；
  600 0.2170→0.1568（下降，离 0.311 更远）。→ 界面复合只能降低收集，不能填 600 缺口。

| InGaP 消融（floor=1e-14，无 iface SRV） | 600 nm EQE_direct | 650 nm EQE_direct | nok |
|---|---|---|---|
| mup=5 | 0.1348 | 0.5313 | 1/1 |
| mup=50（基线） | 0.2170 | 0.5422 | 1/1 |
| mup=200 | 0.2404 | 0.5447 | 1/1 |
| mup=500 | 0.2462 | 0.5463 | 1/1 |
| mup=1000 | 0.2482 | 0.5465 | 1/1 |
| conmob_kernel=False / True | 0.2170 / 0.2170 | 0.5422 / 0.5422 | 1/1 |

- conmob_kernel=True 与 False 逐位相同：内核经验 conmob 只把 μ 往 `mu_max`(默认 50) 抬，
  InGaP mun=1000/mup=50 均不受影响（no-op）。
- **未决**：内核无 Fermi-Dirac/ni.fermi/bgn 实现（`silvaco_deck` 解析已记录"未接入内核"），Atlas 开了
  `models srh conmob fermi ni.fermi bgn optr auger` → 不可消融，需实现 FD/BGN 或取 Atlas 同参数对照。
- **600 nm 0.217→0.311（差 0.094）归因判断**：mup 50→1000（20×，非物理上限）只 +0.031（≈33%），
  且 0.248 饱和（再增 μ 无效，疑受异质界面 SG 输运/边界限制，未决）；conmob 贡献 0；Atlas 同款
  界面 SRV(s=1e6, mode1) 反而 −0.060（即 Atlas 在 s=1e6 下仍达 0.311，内核缺的是别的机制）；
  剩余 ≥0.063（若叠加 SRV 则 ~0.154）归因于 FD/ni.fermi/bgn、异质界面输运口径（Atlas affinity
  规则/TE 处理）与 InGaP 材料参数（mup=50 为文献值非 Silvaco 默认）等 → 未决，需要 FD/BGN 实现
  或等效对照实验。
- **650 nm 0.542→0.441（差 0.101）**：mode1 s=1e6 给 −0.137（0.405），量级对得上但略过冲；
  Atlas 界面 `s.s` 在异质界面究竟用哪侧载流子密度/何种平均未核实（手册口径）→ 未决。
- 默认路径（不设两 env）：`deck_baseline_gate.py` PASS（38/38 全部 +0.000）；`run_all_benchmarks.py`
  37/37 PASS（全部通过）。本表所有结果均需 `PVK_CPL_MINOR_FLOOR=1e-14`（B1）配合，两项开关默认均关。
- 建议：正式实现需把 deck `interface s.s` 解析为 per-interface SRV 配置、明确取 Atlas 同口径的
  界面载流子取法；600 nm 追平（0.311）不是单一 SRV/mup 开关能达成，需 FD/ni.fermi/bgn 与
  异质界面输运（亲和规则/TE）方向另立原型。

## 5. B3 Phase 0：剩余 600 nm 缺口归因（2026-12-20，分支 dir1/solarex04-kernel-b3，只读）

口径：`PVK_CPL_MINOR_FLOOR=1e-14`、nodes=800、coherent、v_stop=0、φ=1e17（qφ=16.02 mA/cm²）、
`EQE=|J|·1e-3/(qφ)`；`PVK_IFACE_SRV="1e6,1e6,0,1"`（B2 mode1）。DLL=`csrc/build-b2`（未改代码）。

### 5.1 新发现：nodes=800/V=0 终端电流不守恒（重要混杂项）

`fill_fields` 的 `J_out=0.5*(JL+JR)` 平均了两个不等的终端电流；PVK_DEBUG `terminal J`：

| 工况 | J_cathode | J_anode | 平均 J（此前报的） | EQE_cath | EQE_anode | EQE_avg |
|---|---|---|---|---|---|---|
| 600 SRV off | -3.091 | -3.863 | -3.477 (0.2170) | 0.1930 | 0.2411 | 0.2170 |
| 600 SRV on | -1.898 | -3.128 | -2.513 (0.1568) | 0.1184 | **0.1952** | 0.1568 |
| 650 SRV off | -8.407 | -8.966 | -8.686 (0.5422) | 0.5248 | 0.5596 | 0.5422 |
| 650 SRV on | -6.178 | -6.802 | -6.490 (0.4051) | 0.3856 | **0.4245** | 0.4051 |

- 沿器件 dump（SRV on 600）：InGaP 区 JT 恒定 -1.8976（nodes 2..23），进入 p-Ge 后漂移：
  x=1.9 µm -1.920、5.1 µm -2.044、24 µm -2.714、50 µm -3.127 → 电流差 65%（SRV off 为 25%）。
- 根因：受理判据 `rel<1e-3 && rn<1e3`（solver.c:1900 附近）用 `cont_scale` 归一，而 p-Ge
  p=8.5e17、h~70 nm 时 SG 自通量 ~8e26 cm⁻²s⁻¹ 比净电流（~1e16）大 ~1e10，残差对它不敏感；
  实测该点 `relaxed accept rel=1.66e-6 rn=6.4e-1` 仍通过，但绝对电流不守恒。
- **Atlas EQE 口径是 |i.anode|/source**（其 anode In≈0、Ip=-15.05 A/m²；|J|=1.505 mA/cm²、EQE=0.311
  ⇒ qφ_Atlas=4.84 mA/cm²=48.4 A/m²）。按同口径：600 off 0.2411 / on 0.1952；650 off 0.5596 / on
  **0.4245**（vs Atlas 0.4407，差仅 0.016）。**后续归因必须先按 anode 电流或先把守恒误差压下去**。

### 5.2 SRV on 下的 mup/conmob 消融（600/650，nok 全 1/1）

| InGaP mup（SRV on） | 600 | 650 |
|---|---|---|
| 50 | 0.1568 | 0.4051 |
| 200 | 0.1662 | 0.4066 |
| 500 | 0.1681 | 0.4069 |
| 1000 | 0.1693 | 0.4070 |
| conmob False/True | 0.1568 / 0.1568 | 0.4051 / 0.4051 |

- 带 SRV 时 mup 50→1000 仅 +0.0125（600）/ +0.002（650），比无 SRV（+0.031）更小；conmob 仍 no-op
  （kernel conmob 只往 mu_max=50 抬，InGaP mun=1000/mup=50 不变）。

### 5.3 Fermi-Dirac / BGN 量级估算（解析，内核无实现）

n/Nc = (2/√π)F_{1/2}(η) 数值求逆（归一化 F_{1/2}(0)=0.765147）：

| 位置 | n/Nc（或 p/Nv） | η_Boltz | η_FD | Δη (ΔE) | f(η_B)/(n/Nc) | f'(η)/f |
|---|---|---|---|---|---|---|
| InGaP n=8e17, Nc=6.55e17 | 1.221 | 0.200 | 0.625 | 0.425 (11.0 mV) | 0.732 | 0.764 |
| InGaP n=8.8e17（Atlas .str 0.98 µm） | 1.345 | 0.296 | 0.763 | 0.467 (12.1 mV) | 0.715 | 0.751 |
| InGaP n=1.21e18（Atlas .str 界面） | 1.850 | 0.615 | 1.254 | 0.638 (16.5 mV) | 0.656 | 0.707 |
| Ge n+ 6e18, Nc=1.05e19 | 0.571 | -0.560 | -0.359 | 0.200 (5.2 mV) | 0.844 | 0.856 |
| Ge p 8.5e17, Nv=3.95e18 | 0.215 | -1.536 | -1.460 | 0.076 (2.0 mV) | 0.932 | 0.934 |

- BGN 0.009 eV：ni×1.19、同 φp 下 p×1.42、ΔEv 偏移 9 meV（1.27 eV 的 0.7%）。
- 判断：FD 等效能级移 2–16 mV（≤0.6 kT），InGaP 质量作用修正 ≤27%，BGN 0.7% 带阶 → 预估对 600 nm
  收集影响「几个 %～十五 %」量级，**不能单独解释** anode 口径 0.195→0.311（+59%）或 off 0.241→0.311
  （+29%）；但内核确无 FD/BGN（Atlas 开 fermi ni.fermi bgn），**未决**：需 FD 原型实测。
- FD 原型实现点：`node_dens`（solver.c:218）与 `eq_dens` 把 `Nc*exp(en)` / `Nv*exp(ep)` 换成
  `Nc*fd_half(en)`（en 本身就是 η，无需求逆；`fd_half(η)=(2/√π)F_{1/2}(η)` 用近似式/表，数值
  Jacobian 已存在）；`ni` 与 `eq_minority` 阈值、SRH/SRV 的 ni 口径同步说明；opt-in `PVK_FD=1`
  （model_init 读一次），默认关逐位不变。验收：默认门禁 38/38 +0.000 & 37/37；开 FD 后
  solarex04 floor+SRV 600/650 anode-EQE 变化量（预期 ≤0.02–0.03，若远超则推翻本节估算）。

### 5.4 界面通量 / QFL 跳变诊断（600 nm，floor+SRV on，φ=1e17）

- 内核界面边（x=1000 nm InGaP → 1001.94 nm Ge）：JP_edge=-2.1376 mA/cm²=**-21.38 A/m²**，
  JN_edge=+0.2411，总 -1.8965（=阴极侧电流）；JP/(qφ)=-0.1334。SRV off 时 JP=-2.4371 mA/cm²
  （-24.37 A/m²，JP/qφ=-0.1521）。650 SRV on：JP=+0.138、JN=-6.315（总 -6.178）。
- Atlas 单 λ=0.6：anode Ip=-15.05 A/m²（=-1.505 mA/cm²），qφ_Atlas=48.4 A/m² ⇒ Ip/qφ=-0.311；
  按同 qφ 缩放内核（×0.302）：JP_edge≈-6.46 A/m² vs Atlas -15.05（**43%**）；内核 anode 口径
  EQE 0.1952（含 p-Ge 漂移）/阴极口径 0.1184。
- QFL 跳变：内核 dPHIP(R−L)=1.0223 eV（SRV off）/1.0354 eV（SRV on），dPHIN=0，dPSI=0.0214 V，
  ΔEv=1.296 eV（CB/VB 场）；650：0.9563/0.9695 eV。Atlas 父会话报 Efp 跳 1.36 eV（本次直接读
  .str 相邻列 col18：y=0.992→1.0 为 -1.279→-0.0983，跳 1.18 eV，列义待核）→ 内核比 Atlas 小
  ~0.15–0.34 eV；同时内核 InGaP Pmax=4.66e11（SRV on 时仍 4.66e11，界面 L 处 p=1.225e6，
  R 处 p=7.56e9）比 Atlas（.str：0.98 µm p=5.9e9、界面区 ~1e10–1e11）高但收集更低。
- 界面通量偏小的候选因素：①终端电流口径/不守恒（§5.1，量级同样 ~25–65%，最大混杂）；
  ②InGaP 空穴供给/输运（mup 已证不足，带 SRV 仅 +0.0125）；③界面边 SG 用右节点(Ge)的 μp=1900
  与 h=1.94 nm：Ge mup 1900→7600 时 SRV off JP_edge 不变（-2.4371），SRV on JP -2.1376→-2.3300
  （p_R 降→SRV 减弱）→ SG 边本身不是 SRV off 的主限流；④SG 广义 Bernoulli（含 Δχ/ΔEg/Nv 比）
  在 1.02–1.36 eV 大 QFL 跳下与 Atlas affinity 规则/热电子发射口径差异；⑤界面节点位置（1000 nm
  归左层）与首格 1.94 nm；⑥FD/BGN 与材料参数（§5.3）。
- 低成本判别实验（建议下一步）：E1 先修/诊断终端电流（opt-in 收紧受理判据加 `|JL-JR|/|max|`
  门槛，或改报 anode 口径；不改默认）——可立刻判定 600 nm 缺口有多少是数值假象；
  E2 界面边细网格（nodes=1200/1600 或首格减半，对比 JP_edge/dPHIP/EQE）区分 h 与界面模型；
  E3 仅对 InGaP 侧用 FD（§5.3 原型）看 dPHIP/EQE 变化。
- 建议排序：**先做 E1（终端守恒/口径，成本最低且可能改写归因）→ E2（界面细网格/QFL 跳变）→
  FD 原型**。当前数字下 600 nm anode 口径缺口 0.070（off）/0.116（SRV on），FD/BGN 预估只占
  小头；主因更可能是终端电流不守恒 + 异质界面 QFL/输运口径，均**未决**，需 E1/E2 证据。

## 6. B4：E1 终端守恒判据 + E2 细化网格（2026-12-20，分支 dir1/solarex04-kernel-b4）

- 构建：`csrc/build-b4/libpvk.dll`，md5 `ddc622fb272e7b159ca256cabae1adf1`；门禁日志 `csrc/build-b4/`。
- E1 改动（仅 `csrc/src/solver.c`，opt-in、默认关）：
  - 新增 `terminal_currents()`（按 fill_fields 同公式/同取边规则只算 cathode 边 iL 与 anode 边 iR 的
    JL/JR，含端面 SRV 替换）与 `conserve_ok()`（`|JL-JR|/max(|JL|,|JR|,1e-30) <= tol`）。
  - `solve_newton` 开头读一次 `PVK_CONSERVE_TOL`（未设/≤0/非有限 → 0=旧路径）；>0 时在
    `rn<tol`、relaxed accept（`rel<1e-3 && rn<1e3 && hid<1e-2`）与步长停滞 accept 三处
    追加守恒条件；拒绝时 PVK_DEBUG 打印 `conserve reject ...` 并继续 Newton；停滞仍不满足则
    `converged=0` 如实失败。
- 默认路径（不设 env）：build-b4 与改前逐位一致（600/650 off/on EQE 0.2170/0.5422/0.1568/0.4051；
  PVK_DEBUG `terminal J` 相同：-3.09098/-3.86323、-8.40724/-8.96558、-1.8976/-3.12812、
  -6.17763/-6.80181）；`deck_baseline_gate` 38/38 全部 +0.000；`run_all_benchmarks` 37/37 PASS。

### 6.1 E1：PVK_CONSERVE_TOL=1e-2（nodes=800，floor=1e-14，φ=1e17，v_stop=0）

| 工况 | 默认 JL/JR | 默认 EQE avg/anode | it(V=0) | JL | JR | imb | J | EQE_avg | EQE_anode |
|---|---|---|---|---|---|---|---|---|---|
| 600 off | -3.09098/-3.86323 | 0.2170/0.2411 | 30 | -3.08878 | -3.09049 | 0.055% | -3.0896 | 0.1928 | 0.1929 |
| 600 on | -1.8976/-3.12812 | 0.1568/0.1952 | 8 | -1.89102 | -1.89195 | 0.049% | -1.8915 | **0.1181** | 0.1181 |
| 650 off | -8.40724/-8.96558 | 0.5422/0.5596 | 51 | -8.40619 | -8.43251 | 0.31% | -8.4193 | 0.5255 | 0.5263 |
| 650 on | -6.17763/-6.80181 | 0.4051/0.4245 | 44 | -6.17628 | -6.20571 | 0.48% | -6.1910 | 0.3864 | 0.3873 |

- 四组全部 nok=1/1 收敛（tol=1e-2 已够，未试 5e-2/1e-1）；G_OPT 不变（光学生成只依赖网格/光学）。
- 守恒解落在**阴极/界面侧电流**：600 on 从 avg 0.1568/anode 0.1952 收敛到 0.1181（真值）；
  650 on 0.3864（vs Atlas 0.4407，不再吻合原 0.405 的"接近"）；600 off 0.1928（vs Atlas 0.311，
  缺口从 0.070 变 0.118）；650 off 0.5263（vs 0.4407，过冲 +0.086）。→ Atlas 650 落在 s=0 与
  s=1e6 之间，B2 的"650 吻合"部分是终端不守恒假象；600 缺口更大（0.118 off / 0.193 on）。
- 收敛路径：seed/continuation 期间有多次 `conserve reject`（imb 由 O(1) 降到 <1e-2 后才放行），
  最终 V=0 阶段 8–51 步收敛；无停滞失败。

### 6.2 E2：细化网格（build-b4 不开 E1，600 nm，SRV on，floor=1e-14，φ=1e17）

| nodes | 首 Ge 格 | nok | 界面 JP_edge | JN_edge | JT_edge | dPHIP | Pmax(InGaP) | P_L(x=1000) | P_R(首Ge) | JL(cath) | JR(anode) | EQE_avg | EQE_anode |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 800 | 1.94 nm | 1/1 | -2.1376 | +0.2411 | -1.8965 | 1.0354 | 4.662e11 | 1.225e6 | 7.562e9 | -1.8976 | -3.1281 | 0.1568 | 0.1952 |
| 1200 | 1.94 nm | 1/1 | -2.1499 | +0.2397 | -1.9102 | 1.0360 | 4.695e11 | 1.231e6 | 7.538e9 | -1.9102 | -4.4072 | 0.1972 | 0.2751 |
| 1600 | 1.60 nm | 1/1 | -2.1332 | +0.2737 | -1.8595 | 1.0335 | 4.714e11 | 1.011e6 | 7.831e9 | -1.8594 | -8.2840 | 0.3166 | 0.5170 |

（节点 1200/1600 首 Ge 格：`layer_grade` 压缩仍 1.94 nm / m=5 展开到 1.60 nm；单位 JP/JN/JT 为 mA/cm²，
dPHIP 为 eV；1200/1600 最终 V=0 it=19，seed it=86/87，nok=1/1；此前 nodes=1000 的 nan 未复现，但
不守恒路径对节点数高度敏感。）
- 结论：**界面通量/QFL/界面载流子/Pmax 与网格无关**（JP_edge -2.13～-2.15 mA/cm²，dPHIP 1.033–1.036 eV，
  Pmax 4.66–4.71e11），首格 1.94→1.60 nm 无显著变化 → 界面不是网格瓶颈；而 p-Ge 的终端不守恒
  随加密急剧恶化（JL−JR：1.23→2.50→6.42 mA/cm²，EQE_avg 0.157→0.197→0.317 已失真），
  **nodes≥1200 必须配 E1 才有意义**；守恒解预期与 800 的 0.118 同量级（未决：需 E1@1200/1600 确认）。
- 综合建议：E1（tol=1e-2）作为后续所有 solarex04 诊断/原型的必开开关（或候选默认；需再跑门禁评估
  对其它 deck 影响），先补 E1@1200/1600 确认网格无关性；归因上 600 nm 缺口仍为主（守恒后 0.118–0.193
  vs Atlas 0.311），FD/BGN 预估仅小头（§5.3），优先查异质界面 QFL/输运口径（dPHIP 1.03 vs Atlas 1.36 eV）
  与 SRV 取法（650 off 0.526 / on 0.387 vs Atlas 0.441 → s 有效值或取密度方式待定标）；FD 原型其次。

