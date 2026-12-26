# B36 Stage 2：solarex12 全 6 层 floating-recomb 原型（ABI 10）—— 未达验收（No-Go）

状态：原型落盘，solarex12 part1 亮态全 6 层 J-V 未达 Stage 2 验收；不合 main、不 push。
平台侧 STATUS 与探针日志：`D:/交互界面/Outputs/dir1_solarex12_com_2026-12-26/STATUS.md`。

## 本版相对 0af4169 的改动（`csrc/src/solver.c`、`core.c`、`pvk_internal.h`、`pvk.h`）

- `pvk_set_float_recomb` 改为**双节点理想欧姆电极**（界面两侧节点 `fr_node`/`fr_node+1`）：
  ψ 钉到各层 `neutral_u()` 随 Vj 平移（`u = un - Vj/Vt`），φn=φp=Vj；两侧节点三行均为 Dirichlet。
- 平衡态一致化：`eq_residual/eq_row/eq_neutral_guess/equilibrium_guess/initial_guess` 同步使用
  fr ψ 行，避免初值停在 n+/p+ 耗尽态后 Newton 跳变 ~1 V。
- 3n+1 增广 Newton：Schur/bordering，`c` 含两节点 ψ/φ 共 6 行，`g` 为 4 节点 12 项前向差分；
  fr 泊松相对残差地板加 `1e-8·(n+p+Nd+Na)`（密度尺度）。
- `pvk_set_gen_profile(ctx, n, G)`：逐节点光生率注入，跳过内核 optics（n 须等于 mesh n_node）。
- 守恒闸门 `fr_conserve_ok`：fr 路径 relaxed/stagnation 放行额外要求终端电流
  |JL−JR|/max(|JL|,|JR|,1e-3 mA/cm²) ≤ 5%，用于拒绝不守恒的停滞解（亮态 V=0 阴极 7.80 vs 阳极 9.99 mA/cm²）。
- 连续性行归一保持原 /n、/p（max(n,p) 统一归一与 cont_scale 缩放实验均已回退并证伪）。

## 实测结论（solarex12 part1，401/801/1601 节点）

- 暗态 fr 单点可收敛：rel=2.53e-4、rn=0.222、阴极≈阳极≈1e-5 mA/cm²。
- 亮态（Stage 1 逐节点 G 重建，qG 闭合 1.006/1.000）：`J(V=0)=8.8942` 与网格无关（801/1601 为 8.8899），
  但为不守恒伪收敛：阴极 7.7967 ≠ 阳极 9.9917（平均 8.8942），总电流在 ucSi p+ 层漂移 ~2.2 mA/cm²；
  守恒闸门开启后亮态单点 conv=0。伪收敛序列（未加闸门时）V=0/0.2/0.4/0.6 为
  J=8.894/8.872/8.819/8.761，V≥0.8 不收敛。
- Stage 1 参考：Jsc=7.8257 mA/cm²、Voc=1.3828 V、FF=0.7401、PCE=8.01%。

## 残差归因

1. 按 n/p 归一的少数载流子行（节点 54：n=1.28e8、p=4.63e19）把 2-范数 rn 撑到 1.56e4，
   线搜索在 rn 地板处失效（rn_new/rn≈1.000），停滞判据放行了 rel=2.6e-3 的非守恒解。
2. 浮动电极 + 准中性 p+ 层存在近规范方向：du≈(u+2.79e-4, φn-2.79e-4, φp-2.79e-4)，
   前向差分 Jacobian 与 Schur `∂F/∂Vj` 出现 ~6 个量级抵消，Newton 步长极小（dumax~2.8e-4），
   Vj 停在 0.0016 V 而非 ~0.4 V 工作点。
3. 已证伪：max(n,p) 行归一、cont_scale 行缩放、收紧停滞阈值 rel<1e-4、coherent 6 层 TMM（闭合 0.80/0.63，
   J=6.2386）、ray_budget 等效谱（闭合 1.0/1.0 但谱形扭曲，J=8.9597）。
