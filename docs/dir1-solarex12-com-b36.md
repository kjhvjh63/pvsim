# B36 Stage 2（C2）：solarex12 全 6 层 floating-recomb —— 外层标量 V_j 迭代（ABI 10，达标）

状态：**C2 达标**。内核分支 `dir1/solarex12-com-b36` @ `571a069`（承接 C1 `65e380b`，未合并/未 push）；
平台 `dir1/solarex12-com-stage2` @ `29d4281`（文档 commit 另见平台分支）。
DLL md5 `7fff1394e0cca647ff38310b1d5957f5`；平台侧状态：`D:/交互界面/Outputs/dir1_solarex12_com_2026-12-26/STATUS_C2.md`。

## 接口与语义（ABI 10，opt-in；未调用 setter 时默认路径逐位不变）

- `pvk_set_float_recomb(ctx, layer, R_j)`（`R_j=0`）：在 `layer|layer+1` 界面两侧节点
  `fr_node`/`fr_node+1` 建立选择性浮动欧姆电极，V_j 为外层迭代量（`ctx->fr_vj` 暖启动）：
  - ψ 钉为各层电中性 `neutral_u()` 随 V_j 平移（`u = un − Vj/Vt`）；
  - 多数载流子 φ = +Vj/Vt（节点层 Nd≥Na→电子，否则空穴）；
  - 少数载流子 φ 与内侧邻点拉平（零少子电流；对应内核 cpl 接触模型 / Stage 1 子电池端点）。
- `pvk_set_gen_profile(ctx, n, G)`：逐节点光生率注入（跳过内核 optics）。
- 平衡态与初值（`eq_residual/eq_row/eq_neutral_guess/equilibrium_guess/initial_guess`）同步使用 fr ψ 行。

## C2 求解流程

- `pvk_solve_dc` 在 `ctx->fr_enable` 时走 `fr_outer_solve`；内层 `solve_dc_core` 对固定 V_j 走标准
  3n 带状 Newton（C1 的增广未知量/Schur/fr 守恒闸门已删除）。
- 外层：`fr_eval_vj` 固定 Vj 求解 → 由收敛场量重建模型/接触层掩码（`initial_guess(warm=1)`）→
  `terminal_currents()` 取 J_cathode/J_anode；f(Vj)=Jc−Ja。
  v0±0.1 双向探步定方向 → 单边扩步找变号 bracket → 割线+5% 边界二分保护；
  内层单步 |ΔVj|≤0.25 V 暖启动；|f|≤max(0.005, 1e-3·J) 或 |ΔVj|<2e-4 V 收口；
  收口后再在 Vj* 评估一次以保证 ctx 场量与 Vj* 一致。
- `mark_contact_layer` 在 fr 路径改用 `layer_neutral_dens`（层中性平衡密度，仅依赖材料/掺杂）
  判接触层少子是否消失，避免暖启动 ψ 平移下 `eq_dens` 误判（高偏压时阳极掩码曾扩张 365 节点）。
- `branch_jump` 分支跳变防护在 fr 路径关闭（外层不同 Vj 试点的 J 不能与上一点比较）。

## 实测（solarex12 part1，401 节点，v_min=0，v_max=1.45，v_step=0.05）

- 30/30 收敛；Jsc 7.8612 mA/cm²（+0.45% vs 7.8257）、Voc 1.3775 V（−5.3 mV vs 1.3828）、
  FF 0.7396（−0.05 pt vs 0.7401）、J-V rms/Jsc 0.0084、PCE 8.009%（Stage 1 参考 8.009%）。
- 粗扫 0..1.4 step 0.2：8/8 收敛；V=0 Vj*=−0.399 V，Jc=7.858/Ja=7.860；
  暗态单点收敛（Vj*=0，Jc≈Ja≈1e-5 mA/cm²）。
- 已试并放弃：nodes=801（薄层多出少子行 /n 归一在 V≥0.6 失稳；401 已达标）。

## C1 历史（No-Go，已由平台 docs 分支收进总账）

C1（`65e380b`）用 3n+1 增广 Newton + Schur/bordering，浮动电极+准中性 p+ 层近规范方向使
Schur `∂F/∂Vj` ~6 量级抵消、Vj 停 0.0016 V，电流在 ucSi p+ 层漂移 ~2.2 mA/cm²（V=0 伪收敛 8.8942）。
