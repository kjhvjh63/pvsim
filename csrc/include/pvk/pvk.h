/*
 * pvk.h — lifecycle, ABI version, error codes
 *
 * This header is the "core" of the public C ABI.  It defines the opaque
 * context handle, all public function signatures, and every error code.
 * The opaque struct is intentionally incomplete here — its full layout
 * lives in pvk_internal.h inside csrc/src.
 *
 * The ABI version number is a single int returned by pvk_abi_version().
 * Python checks it before making any other call and aborts if there is a
 * mismatch, preventing silent crashes when the library gets swapped for
 * an older build.
 */
#ifndef PVK_PVK_H
#define PVK_PVK_H

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------ */
/* ABI contract.  Bump when any public struct or function sig
 * changes.  Internal-only (pvk_internal.h) changes DO NOT bump.
 * ABI 8：pvk_layer 末尾追加 defect_log_qp/defect_log_qn（缺陷 DOS 稳态
 * 俘获电荷表，opt-in，NULL=关闭）。pvk2d 的 PVK2D_ABI_VERSION 不变（仍 7）。
 * ABI 9（B35）：新增 pvk_set_organic / pvk_set_organic_gen（有机太阳电池
 * 模型，opt-in，纯加法；公共结构体布局不变）。
 * ABI 10（B36）：新增 pvk_set_float_recomb（内部浮动复合接触，Atlas com
 * 电极口径，opt-in，纯加法；公共结构体布局不变）。 */
#define PVK_ABI_VERSION 10

/* ------------------------------------------------------------ */
/* PVK_API — DLL export/import decorator (Windows) or no-op (POSIX).
 * 由 CMake 在 build 侧定义 PVK_BUILDING；consumer 侧不定义它。 */
#if defined(_WIN32)
#  if defined(PVK_BUILDING)
#    define PVK_API __declspec(dllexport)
#  else
#    define PVK_API __declspec(dllimport)
#  endif
#else
#  define PVK_API
#endif

/* ------------------------------------------------------------ */
/* Error codes.  Every exported function returns one of these.
 * Last error message is exposed via pvk_last_error() for richer info. */
enum pvk_err {
    PVK_OK     = 0,
    PVK_EINVAL = 1,   /* invalid argument */
    PVK_ECONV  = 2,   /* solver failed to converge */
    PVK_EMEM   = 3,   /* out of memory */
    PVK_EIO    = 4,   /* file not found, bad format */
    PVK_EMAT   = 5,   /* material lookup / .mat parse failed */
    PVK_EAPI   = 6,   /* API usage order violated */
    PVK_EMATH  = 7    /* singularity / non-finite intermediate */
};

/* ------------------------------------------------------------ */
/* Opaque handle — the only state the library owns.
 * No global variables; everything hangs off pvk_ctx*. */
typedef struct pvk_ctx pvk_ctx;

/* ------------------------------------------------------------ */
/* Log callback.  Python sets this on create() so the GUI log panel
 * receives solver timings/iterations in real time.  msg is a
 * nul-terminated string borrowed by the caller — do not free inside
 * the callback and do not cache across the callback return. */
typedef void (*pvk_log_fn)(void* user, int level, const char* msg);

enum pvk_log_level {
    PVK_LOG_DEBUG = 0,
    PVK_LOG_INFO  = 1,
    PVK_LOG_WARN  = 2,
    PVK_LOG_ERROR = 3
};

/* ------------------------------------------------------------ */
/* Lifecycle */

int pvk_abi_version(void);

/* Create: allocates + zeros a fresh ctx.  log_cb may be NULL for
 * silent operation.  On failure returns NULL — call pvk_last_error
 * for detail before destroying anything. */
pvk_ctx* pvk_create(pvk_log_fn log_cb, void* user);

/* Destroy: frees everything owned by ctx.  Safe to call with NULL. */
void pvk_destroy(pvk_ctx* ctx);

/* Human-readable last-error.  buf must be caller-allocated; returns
 * the number of chars written (including NUL).  Always returns 0 on
 * PVK_OK. */
int pvk_last_error(pvk_ctx* ctx, char* buf, int buflen);

/* 导出上一次 solve 的逐节点模型数组（ABI 兼容新增；n_cap 必须
 * ≥ pvk_node_count(ctx)，否则返回 PVK_EINVAL）。chis/egs 与 ψ/Vt
 * 配套：n=Nc·exp(ψ/Vt+chis+φn)，p=Nv·exp(−(ψ/Vt+chis+egs+φp))；
 * u_ref 为参考势（V）。 */
PVK_API int pvk_export_model(pvk_ctx* ctx, int n_cap,
                             double* x_cm, double* eps, double* chis,
                             double* egs, double* Nc, double* Nv,
                             double* ni, double* Nd, double* Na,
                             double* hc, int* node_layer, double* u_ref);

/* B24：逐节点掺杂剖面（opt-in，ABI 7 加法符号，旧 DLL 可缺省）。
 * 在 pvk_build_mesh 之后调用：n 必须严格等于 pvk_node_count(ctx)
 * （网格未建返回 PVK_EAPI；n 不等、指针为 NULL、值非有限或 <0 返回
 * PVK_EINVAL）。n==0 且 Nd_cm3/Na_cm3 均为 NULL 表示清除/关闭并回到
 * 层标量（PVK_OK）。setter 深拷贝保存，再次调用替换旧数组；启用后
 * model_init 逐节点 Nd/Na 优先于层标量（仍乘 homo 保持 homotopy 一致），
 * BGN 的 Nnet 与边界 U_ref/psi_a 同口径。修改清 warm-start；
 * pvk_build_mesh 重建网格时释放并关闭（节点数可能变，需重新 set）。 */
PVK_API int pvk_set_doping_profile(pvk_ctx* ctx, int n,
                                   const double* Nd_cm3,
                                   const double* Na_cm3);

/* ABI 7-lite：固定界面面电荷（层间 sheet）。
 * N_it_cm2 为净面密度 (#/cm²)，负值 = 受主型负电荷；layer 是界面
 * 左侧层号（0 起，界面在 layer 与 layer+1 之间）。layer<0 或 N=0
 * 关闭。网格建好后调用；修改会清空 warm-start。结构体布局不变，
 * 仍可用 PVK_ABI_VERSION=6 的 ABI。 */
PVK_API int pvk_set_iface_sheet(pvk_ctx* ctx, int layer, double N_it_cm2);

/* ABI 7：界面态占据自洽（与固定 sheet 互斥）。
 * N_it_cm2 为面密度 (#/cm²)，Et_eV 相对 Ev，kind 0=acceptor/1=donor，
 * 俘获截面单位 cm²，degen 为简并因子。N=0 或 layer<0 关闭。
 * 电荷按 Q_it(F)/hc 注入界面节点 Poisson 行；面复合 R_it/hc 计入
 * 界面节点连续性；占据/复合随界面侧 n,p 自洽。 */
PVK_API int pvk_set_iface_trap(pvk_ctx* ctx, int layer, double N_it_cm2,
                               double Et_eV, int kind,
                               double sig_n_cm2, double sig_p_cm2,
                               double degen);

/* ABI 7：同 pvk_set_iface_trap，额外指定占据取界面哪一侧的载流子：
 * side=0 右侧（layer+1，默认/旧行为），side=1 左侧（layer）。
 * 例如 Cs2/Cu2O 界面的 VBi 在 Cs2 侧，应传 side=1。 */
PVK_API int pvk_set_iface_trap_side(pvk_ctx* ctx, int layer, double N_it_cm2,
                                    double Et_eV, int kind,
                                    double sig_n_cm2, double sig_p_cm2,
                                    double degen, int side);

/* ABI 7：界面态作用模式（在 set_iface_trap 后调用）：
 * 0=Q_it+R_it（默认），1=仅 R_it（忽略面电荷），2=仅 Q_it。 */
PVK_API int pvk_set_iface_trap_mode(pvk_ctx* ctx, int mode);

/* ABI 7：界面附近体陷阱薄层（Atlas trap y.min/y.max 的真实物理）。
 * layer 为薄层所在层号，depth_nm 从该层起点算起，Nt_cm3 为体密度，
 * Et_eV 相对 Ev，kind 0=acceptor/1=donor。depth/Nt<=0 或 layer<0
 * 关闭。占据/复合走 ABI6 体 trap 公式，默认关闭。 */
PVK_API int pvk_set_bulk_trap_slab(pvk_ctx* ctx, int layer, double depth_nm,
                                   double Nt_cm3, double Et_eV, int kind,
                                   double sig_n_cm2, double sig_p_cm2,
                                   double degen);

/* ABI 7：体薄层作用模式：0=Q+R（默认），1=仅 R，2=仅 Q。
 * 只作用于 bulk_trap_slab 覆盖的节点，不影响普通体 trap。 */
PVK_API int pvk_set_bulk_trap_slab_mode(pvk_ctx* ctx, int mode);

/* 接触模型（ABI 兼容新增）：
 *   0 = 选择性 cpl（默认；多数 QFL 钉在电极、少数零电流）
 *   1 = cpl 层两端 QFL 都钉在电极（欧姆/无限复合）
 * 修改会清空 warm-start。 */
PVK_API int pvk_set_contact_mode(pvk_ctx* ctx, int mode);

/* 失败点救援（opt-in，默认 0=关闭；ABI 7 内加法符号）。
 * 用于 J≈0 拐点处 Newton 步长停滞（强曲率/多支，非物理无解）：
 *   1) 在 V+0.04/0.02/0.06/0.08 依次试欧姆接触（contact_mode=1）锚点；
 *   2) 锚点收敛后切回目标接触模式，在同一点重试两次（第一次冷启动，
 *      第二次沿用内核留下的 seed 暖启动状态）。
 * 最终接受的解始终在目标 contact_mode 下收敛。关闭时逐位走旧路径。 */
PVK_API int pvk_set_rescue(pvk_ctx* ctx, int mode);

/* ---------------- ABI 9（B35）：有机太阳电池模型（opt-in） ----------------
 * 单层/多层 BHJ 有机模型（Atlas solarex07 口径）：
 *   R_L    = γ (n p − ni²),  γ = q(μn + μp) / ε
 *   k_diss(F) = 3γ/(4π a³) · exp(−E_b/kT) · I1(2√(2b))/√(2b),
 *               b = |F|·r_c/(2Vt),  r_c = q/(4π ε kT)
 *   P(F)   = k_diss / (k_diss + knrs + 1/taus)
 *   G_eff  = [(1−qe) + qe·P] · G_ph,  R_eff = (1 − rst·P) · R_L
 * 场强 F 由节点 ψ 邻居求（residual/local 每次重算，含 ∂P/∂ψ）。
 * 不调用时 ctx 全零，默认路径逐位不变。 */
#define PVK_ORG_LANGEVIN 1
#define PVK_ORG_SINGLET  2
#define PVK_ORG_S_DISSOC 4

/* 配置某层（0-based）或 layer=-1 全部非接触层的有机参数；同层重复调用
 * 覆盖。a_singlet_nm 为单重态半径（nm），s_binding_eV 为束缚能（eV），
 * knrs_s / taus_s 为单位 s⁻¹ / s，qe_exciton / rst_exciton 为 [0,1]。
 * 修改会清空 warm-start。 */
PVK_API int pvk_set_organic(pvk_ctx* ctx, int layer, int flags,
                            double a_singlet_nm, double s_binding_eV,
                            double knrs_s, double taus_s,
                            double qe_exciton, double rst_exciton);

/* 常数光生率 G_ph（cm⁻³ s⁻¹）覆写该层（0-based 或 -1=全部非接触层）的
 * 光学产生率（跳过 pvk_optics_compute，同时写入 G_OPT 场）。
 * 修改会清空 warm-start。 */
PVK_API int pvk_set_organic_gen(pvk_ctx* ctx, int layer, double G_cm3s);

/* ---------------- ABI 10（B36）：内部浮动复合接触（opt-in） ----------------
 * 在层间界面（layer 与 layer+1 之间）插入浮动欧姆电极（Atlas solarex12
 * 内部 `com` 电极语义），界面两侧节点（左层末节点、右层首节点）：
 *   - φn = φp = V_j（V_j 为额外全局未知量）；
 *   - ψ 按各自层的理想欧姆接触钉死：ψ = ψ_neutral(layer) - V_j
 *     （两侧各用自己层的电中性电位，因此 n+/p+ 界面被电极隔开，原有
 *      的耗尽势垒不再存在；等价于零厚度内部金属电极）；
 *   - V_j 由电流平衡方程决定：电极外侧两条边（左层内、右层内）总电流
 *     连续 (Jn+Jp)_left = (Jn+Jp)_right（无外部电流 = 净电流 0）；
 *   - 增广 Newton：A·du + c·dV_j = -r，g·du = -F（Schur/bordering 解；
 *     c 在两侧节点的 ψ/φn/φp 六行：ψ 行 +1/Vt，φ 行 -1/Vt）。
 * layer 为左侧层号（0 起），须为内部层间界面。
 * R_j 为串联欧姆面积电阻（Ω·cm²）；当前仅实现 R_j=0（理想浮动电极，
 * 对应 Atlas `resist=1e16` 极限：外电流≈0），R_j>0 返回 PVK_EINVAL。
 * 不调用时 ctx 全零，既有路径逐位不变。修改会清空 warm-start。 */
PVK_API int pvk_set_float_recomb(pvk_ctx* ctx, int layer, double R_j);

/* ABI 10（B36）：逐节点光生率注入（opt-in）。调用后 pvk_solve_dc 跳过
 * 光学计算，直接用 G_cm3s[0..n-1]（cm⁻³ s⁻¹）作为 G_OPT 场
 * （n 必须等于节点数，在 build_mesh 后校验；n<=0 或 G_cm3s=NULL 关闭）。
 * 用于把子电池分解的 G(y) 原样拼到全栈网格（Stage 2：同一 G(y) /
 * 同一 optics 预算）。值必须有限且 >=0；不调用时既有路径逐位不变。 */
PVK_API int pvk_set_gen_profile(pvk_ctx* ctx, int n, const double* G_cm3s);

/* ---------------- ABI 7：可动离子迁移（卤素空位等） ----------------
 * 连续介质模型：单一可动离子种类，只在 layer 内可动（层外强制 0），
 * 层两端零通量（阻挡电极）。Poisson 电荷按 z*c 进入（与 trap 同口径）。
 * 迁移率取 Nernst–Einstein μ = D·q/(kBT)，不做第一性原理。 */

/* 启用/配置离子：layer 为可动层号（0 起，通常吸收层），z=+1/-1
 * （z=0 合法，仅纯扩散诊断，无离子电荷），D_cm2s 单位 cm²/s，
 * c0_cm3 为均匀初始浓度 cm⁻³。
 * layer<0 或 D<=0 或 c0<=0 关闭。网格已建立时立即重置离子剖面为 c0
 * （层外 0）；网格尚未建立时延迟到 pvk_build_mesh。
 * 修改会清空 warm-start（固定电荷变了，旧 ψ 不再对应新方程）。 */
PVK_API int pvk_set_ion_migration(pvk_ctx* ctx, int layer, double z,
                                  double D_cm2s, double c0_cm3);

/* 覆盖离子剖面（初始化/斜坡/回灌）：n 必须等于当前节点数
 * pvk_node_count(ctx)（网格未建立时返回 PVK_EINVAL）；值必须有限且 >=0；
 * 写入后 layer 外强制置 0。需先 pvk_set_ion_migration 启用。 */
PVK_API int pvk_set_ion_profile(pvk_ctx* ctx, int n, const double* c_cm3);

/* 导出当前离子剖面：n_cap 必须 >= 节点数；写出 n_node 个值 cm⁻³。 */
PVK_API int pvk_get_ion_profile(pvk_ctx* ctx, int n_cap, double* c_cm3);

/* 离子连续性隐式 Euler 推进一步（SG 有限体积，与 Python M1 原型
 * scripts/probe_ion_migration.py 同离散）：
 *   F_{k+1/2} = D/h·(B(δ)c_k − B(−δ)c_{k+1}), δ = z(ψ_{k+1}−ψ_k)/Vt
 *   hc_k(c_k^{n+1}−c_k^n)/dt + F_k − F_{k−1} = 0
 * 使用上一次 pvk_solve_dc 收敛的 ψ（未收敛过返回 PVK_EAPI）；
 * 层两端零通量。dt 必须 >0。返回 PVK_OK / PVK_EINVAL / PVK_EAPI /
 * PVK_EMATH（非有限或三对角奇异）。 */
PVK_API int pvk_ion_step(pvk_ctx* ctx, double dt_s);

#ifdef __cplusplus
}
#endif

#endif /* PVK_PVK_H */
