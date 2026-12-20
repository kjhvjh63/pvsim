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
