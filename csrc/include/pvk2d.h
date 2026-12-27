/*
 * pvk2d.h — 2D 稳态漂移-扩散求解器（原型，独立 ABI，不改 1D 接口）。
 *
 * 与 Python 原型 perovskite/solvers/fv2d.py 的离散完全一致：
 *   · 张量积网格（x 横向、y 深度），有限体积 + Scharfetter–Gummel 边通量；
 *   · 未知量 (ψ, Yn, Zp)，n = ni·Yn、p = ni·Zp；
 *   · 全耦合阻尼 Newton + 稀疏 Jacobian（行均衡 + ILU(0)/BiCGSTAB）。
 *
 * 节点参数、掩码与初值由调用方（Python 侧网格/参数装配）按节点数组传入，
 * 这样 M4-4 只移植数值核心；网格生成、材料映射与光学仍在 Python，
 * 待数值对齐后再下沉（M4-5）。
 *
 * 节点编号：idx = j*nx + i（y 从上电极到下电极，x 从左到右），与 fv2d 相同。
 */
#ifndef PVK_PVK2D_H
#define PVK_PVK2D_H

#include "pvk/pvk.h"

#ifdef __cplusplus
extern "C" {
#endif

#define PVK2D_ABI_VERSION 11 /* ABI 11：追加 pvk2d_set_float_recomb / pvk2d_set_float_vj / pvk2d_get_float_vj（B37，opt-in） */

typedef struct pvk2d_ctx pvk2d_ctx;

/* 求解结果 */
typedef struct {
    int    n_node;
    double J_mA_cm2;      /* 阳极→阴极（底部→顶部）方向；光照短路为负 */
    int    converged;
    double residual;
    int    iterations;
    double v_applied;
} pvk2d_info;

/* 场编号（pvk2d_get_field） */
enum pvk2d_field {
    PVK2D_PSI = 0,
    PVK2D_N   = 1,
    PVK2D_P   = 2,
    PVK2D_PHIN = 3,
    PVK2D_PHIP = 4
};

/* 逐层缺陷 DOS 表（log10 网格 + log10 T；B31/ABI 8 追加稳态俘获电荷表）。 */
typedef struct {
    int    ngrid;
    const double* log_n;
    const double* log_p;
    const double* log_t;
    /* B31/ABI 8：DOS 稳态俘获电荷 log10 分量（ngrid² row-major，行=log_n，
     * 列=log_p）：Q/q = 10^log_qp − 10^log_qn（正电荷为正，cm^-3）进
     * Poisson（与 1D ABI 8 defect_log_qp/log_qn 同口径）。两指针任一 NULL
     * = 关闭（默认，旧行为逐位不变）。 */
    const double* log_qp;
    const double* log_qn;
} pvk2d_dos_table;

/* 单能级陷阱（ABI 6）：占据用 Atlas 式捕获/发射，电荷进 Poisson，
 * 复合用 capture−emission。Et 统一相对 Ev。 */
typedef struct {
    int    kind;       /* 0=acceptor, 1=donor */
    double Nt;         /* cm^-3 */
    double Et;         /* eV，相对 Ev */
    double sig_n;      /* cm^2 */
    double sig_p;      /* cm^2 */
    double degen;      /* 退化因子，<=0 时按 1 */
} pvk2d_trap;

/* 二维网格 + 逐节点参数（全部长度 nx*ny，除 x/y/dxw 外） */
typedef struct {
    int    nx, ny;
    double T_K;
    const double* x_cm;          /* [nx] */
    const double* y_cm;          /* [ny] */
    const double* dxw;           /* [nx] 横向控制体宽度（cm） */

    const double* eps;           /* F/cm */
    const double* chi;           /* eV */
    const double* Eg;            /* eV */
    const double* Nc;            /* cm^-3 */
    const double* Nv;
    const double* ni;
    const double* u_off;
    const double* mun;
    const double* mup;
    const double* taun;
    const double* taup;
    const double* brad;
    const double* Nd;
    const double* Na;
    const double* vol;           /* 控制体面积 cm^2 */

    /* 钉扎/约束掩码（0/1） */
    const unsigned char* pin_psi;
    const unsigned char* pin_yn;
    const unsigned char* pin_zp;
    const unsigned char* pin_anod;   /* pin_psi 的子集：ψ 目标 = psi_neu + V */
    const unsigned char* slave_n;    /* 电子行换成 Yn·Zp=1 约束 */
    const unsigned char* slave_p;
    const unsigned char* surf;       /* 顶面空穴 SRV 节点 */
    const unsigned char* surf_e;     /* 顶面电子 SRV 节点 */
    const unsigned char* gen;        /* 吸收层节点（光生载流子初值用），可 NULL */

    const double* psi_neu;       /* [N] 电中性电位 */
    const double* yn_pin;        /* [N] 钉扎 Yn 值 */
    const double* zp_pin;        /* [N] 钉扎 Zp 值 */
    const double* p0s;           /* [N] 空穴 SRV 平衡浓度，可 NULL */
    const double* n0s;           /* [N] 电子 SRV 平衡浓度，可 NULL */
    double top_srv;              /* cm/s */

    int    iL, iR;               /* 电流统计用的内部层索引区间 [iL, iR) */
    double width_cm;             /* 器件横向总宽度 */

    /* 顶接触少子复合模型：0=线性 Robin（默认），1=势垒限制。
     * barrier: g=r/(1+r), r=(np/ni²/xref)^m；xref/m<=0 时退回 Robin。 */
    int    contact_model;
    double top_srv_xref;
    double top_srv_exp;

    /* P1-3 2D DOS：逐节点表索引（N，-1=无表）+ 表数组。
     * 表 T=(defect+SRH+rad)/(np−ni²)，非空时替换该节点 SRH/rad。 */
    int    n_dos;
    const pvk2d_dos_table* dos_tables;
    const int* dos_idx;

    /* 2D Auger（ABI 5）：R=(augn·n+augp·p)(np−ni²)，系数 cm⁶/s。
     * auger=0 或 augn/augp=NULL 时关闭（默认，逐位不变）。 */
    int    auger;
    const double* augn;
    const double* augp;

    /* 2D 单能级陷阱（ABI 6）：逐节点表号；trap_charge=0 默认关闭。
     * 开启时陷阱电荷进 Poisson，复合进连续性方程。 */
    int    n_trap;
    const pvk2d_trap* traps;
    const int* trap_idx;
    int    trap_charge;
} pvk2d_mesh;

PVK_API int pvk2d_abi_version(void);
PVK_API pvk2d_ctx* pvk2d_create(void);
PVK_API void pvk2d_destroy(pvk2d_ctx* ctx);
PVK_API int pvk2d_last_error(pvk2d_ctx* ctx, char* buf, int buflen);

/* 设置网格与逐节点参数（内部深拷贝）。 */
PVK_API int pvk2d_set_mesh(pvk2d_ctx* ctx, const pvk2d_mesh* mesh);

/* 产生率 G（cm^-3 s^-1，长度 nx*ny）。 */
PVK_API int pvk2d_set_generation(pvk2d_ctx* ctx, const double* G);

/* conmob：可选浓度依赖迁移率（默认关闭）。
 * mask 长度 nx*ny，1=该节点参与；mask=NULL 关闭。
 * 参数 <=0 时使用 3e17/1/50 默认值。 */
PVK_API int pvk2d_set_conmob(pvk2d_ctx* ctx, const unsigned char* mask,
                             double nref_n_cm3, double nref_p_cm3,
                             double alpha_n, double alpha_p,
                             double mu_max_n_cm2Vs, double mu_max_p_cm2Vs);

/* ABI 6 补充：trap 电荷/复合的全局缩放（0..1，默认 1）。
 * 用于强 trap continuation：先解 trap-free 态，再逐步加到 1。 */
PVK_API int pvk2d_set_trap_scale(pvk2d_ctx* ctx, double scale);

/* ABI 7：可动离子迁移（单一种类，连续介质）。
 *
 * 区域固定为 mesh->gen 掩码（吸收层，1=参与）；掩码必须在 set_mesh 时
 * 给出且至少覆盖一个节点。须在 set_mesh 之后调用。
 * 参数非法（D<=0 或 c0<=0）时关闭迁移并把剖面清零（z=0 合法：纯扩散诊断）。
 * 开启/改参后内部状态失效，下一次 solve 会按当前离子电荷重算平衡态。 */
PVK_API int pvk2d_set_ion_migration(pvk2d_ctx* ctx, double z,
                                    double D_cm2s, double c0_cm3);

/* 离子剖面（cm^-3，长度 nx*ny）；掩码外强制为 0。
 * set 校验全部值为有限非负数；get 原样拷出整个数组。 */
PVK_API int pvk2d_set_ion_profile(pvk2d_ctx* ctx, const double* c);
PVK_API int pvk2d_get_ion_profile(pvk2d_ctx* ctx, double* c);

/* 固定当前已收敛 ψ，做一步隐式 Euler + Scharfetter–Gummel 五点推进。
 * 控制体 dxw*dyw；掩码边界零通量（只装配两端都在掩码内的边）；
 * 线性解为离子子系统的 Jacobi 预条件 BiCGSTAB。 */
PVK_API int pvk2d_ion_step(pvk2d_ctx* ctx, double dt_s);

/* 平衡初值（暗态 V=0）。solve 首次调用会自动执行。 */
PVK_API int pvk2d_equilibrium(pvk2d_ctx* ctx);

/* 单点求解；warm start 由 ctx 内部状态自动保留。 */
PVK_API int pvk2d_solve(pvk2d_ctx* ctx, double V, pvk2d_info* info);

/* 读取状态/场（out 长度 >= nx*ny）。 */
PVK_API int pvk2d_get_state(pvk2d_ctx* ctx, double* psi, double* Yn, double* Zp);
PVK_API int pvk2d_get_field(pvk2d_ctx* ctx, int field, double* out, int n);

/* ------------------------------------------------------------------ */
/* Phase 2a 加法接口（ABI 7 内追加符号；默认路径语义不变）               */
/* ------------------------------------------------------------------ */

/* 能力位掩码： */
#define PVK2D_CAP_INIT_MODE  (1u << 0)   /* pvk2d_set_init_mode 可用 */
#define PVK2D_CAP_SET_STATE  (1u << 1)   /* pvk2d_set_state 可用 */
#define PVK2D_CAP_ACTIVE     (1u << 2)   /* pvk2d_set_active 可用 */
#define PVK2D_CAP_IFACE_SRV  (1u << 3)   /* pvk2d_set_iface_srv 可用（B26） */
#define PVK2D_CAP_BANDED     (1u << 4)   /* pvk2d_set_banded 可用（B28） */
#define PVK2D_CAP_BANDED_FIRST (1u << 5) /* pvk2d_set_banded_mode 可用（B29） */
#define PVK2D_CAP_SCHOTTKY   (1u << 6)   /* pvk2d_set_schottky 可用（B32/ABI 9） */
#define PVK2D_CAP_UST        (1u << 7)   /* pvk2d_set_ust / reset_ust_scale 可用（B33/ABI 10） */
#define PVK2D_CAP_FLOAT_RECOM (1u << 8)  /* pvk2d_set_float_recomb/set_float_vj/get_float_vj 可用（B37/ABI 11） */

/* 初值模式（设置后内部状态失效，下次 equilibrium/solve 重新生成）：
 *   0 = 第 0 列 1D 平衡后横向复制（默认，逐位不变）
 *   1 = 逐节点局部电中性 ψ + 平衡 QFL（横向结一步成形）
 *   2 = 模式 1 + 冻结载流子 2D Poisson 预解（介质区电位松弛） */
enum pvk2d_init_mode {
    PVK2D_INIT_COLUMN1D        = 0,
    PVK2D_INIT_NEUTRAL         = 1,
    PVK2D_INIT_NEUTRAL_POISSON = 2
};

PVK_API unsigned pvk2d_capabilities(void);
PVK_API int pvk2d_set_init_mode(pvk2d_ctx* ctx, int mode);

/* 节点 active 掩码（长度 nx*ny，1=参与方程；NULL=全部 active，默认）。
 * inactive 节点三行固定为 ψ=psi_neu、Yn=Zp=1；任一端 inactive 的
 * 边/表面项/电流积分全部跳过（零通量）。inactive 节点上的 pin 被忽略。
 * 须在 set_mesh 之后调用；调用后状态失效，下次 equilibrium/solve 重建。 */
PVK_API int pvk2d_set_active(pvk2d_ctx* ctx, const unsigned char* active);

/* 直接注入状态（psi/Yn/Zp 长度 nx*ny，索引 j*nx+i）。
 * 数组可传 NULL 表示保持该场不变；非 NULL 时要求有限（Yn/Zp 还须 >0）。
 * 注入后按 V=0 重新施加 pin/slave 约束，并置 have_state=1。 */
PVK_API int pvk2d_set_state(pvk2d_ctx* ctx,
                            const double* psi, const double* Yn,
                            const double* Zp);

/* B26（ABI 加法）：2D 异质界面 SRV（opt-in，默认关）。
 * n 条界面；每条 row = 界面窄带隙侧节点行号（0..ny-1，节点 idx=row*nx+i），
 * sn/sp = 电子/空穴面复合速度 cm/s（>0）。
 *   U = (n·p − ni²)/[(p+ni)/sp + (n+ni)/sn]   [cm⁻²s⁻¹]
 * 取该行节点自身的 n,p,ni（仿 1D PVK_IFACE_SRV mode1），按 face 面积
 * dxw[i] 计入该节点电子/空穴连续性残差（∓q·U·dxw）。
 * n=0 清除（默认）。须在 set_mesh 之后调用；调用后内部状态失效
 * （下次 equilibrium/solve 重建；平衡时 n·p=ni² ⇒ U=0 细致平衡成立）。 */
PVK_API int pvk2d_set_iface_srv(pvk2d_ctx* ctx, int n, const int* rows,
                                const double* sn, const double* sp);

/* B28（ABI 加法）：Krylov（ILU0-BiCGSTAB/GMRES）全部停滞后，用节点交错序
 * （3*i+blk）的带状 LU 直接解（部分主元）作 Newton 方向兜底；张量网格半带宽
 * bw≈3*nx+2，O(n·bw²)。on=0 关闭（默认，默认路径逐位不变）；on=1 开启。
 * 求解失败时仍回落原有 ILU 近似方向。可在 solve 前调用。 */
PVK_API int pvk2d_set_banded(pvk2d_ctx* ctx, int on);

/* B29（ABI 加法）：带状 LU 模式。mode: 0=关（默认），1=Krylov 失败后兜底（同
 * pvk2d_set_banded(1)），2=带状优先（优先用带状 LU 直接解作 Newton 方向，成功
 * 则跳过 Krylov 与迭代精化；失败回落原有 Krylov 链）。可在 solve 前调用。 */
PVK_API int pvk2d_set_banded_mode(pvk2d_ctx* ctx, int mode);

/* B32（ABI 9）：Schottky 接触电流边界（opt-in，默认关）。
 * mask[N] 1=该节点为 Schottky 接触节点（须在 set_mesh 之后调用；NULL 清除）：
 *   ψ 行改为 Dirichlet：ψ = psi_s0[i] + (pin_anod[i] ? V : 0)（阳极扫压）；
 *   Yn/Zp 不再钉扎（忽略 pin_yn/pin_zp/slave），改为热电子/热空穴电流 BC
 *   （Atlas Eq 3-181/182，无势垒降低）：
 *     Jsn = q·vsurn[i]·(ni·Yn − neq[i])  （电子行减，面面积 dxw[i%nx]）
 *     Jsp = q·vsurp[i]·(ni·Zp − peq[i])  （空穴行加，面面积 dxw[i%nx]）
 *   psi_s0/neq/peq/vsurn/vsurp 长度 N（vs=0 关闭该载流子项；neq/peq>=0）。
 *   调用后内部状态失效（下次 equilibrium/solve 重建；neutral 初值在 Schottky
 *   节点直接取 ψ=psi_s0、Yn=neq/ni、Zp=peq/ni）。 */
PVK_API int pvk2d_set_schottky(pvk2d_ctx* ctx, const unsigned char* mask,
                               const double* psi_s0, const double* neq,
                               const double* peq, const double* vsurn,
                               const double* vsurp);

/* B33（ABI 10）：Universal Schottky Tunneling 局域隧穿率 G_T（opt-in，默认关）。
 * mask[N] 1=该节点参与 UST（须在 set_mesh 之后调用；NULL 清除；调用后
 * have_state=0）。逐节点数组（长度 N）：
 *   barrier_n = φBn = workf−χ [eV]，barrier_p = φBp = χ+Eg−workf [eV]；
 *   arich_n/arich_p = ARICHN/ARICHP [A/cm²/K²]；mtun_n/mtun_p = m_tun/m0。
 * 物理（Atlas UST，Eq 3-185/187）：
 *   G_T = (A* T E / k) · χ_t · ln[(1 + n/(γNc)) / (1 + exp(−(Ec−EFM)/(kT))]
 *   χ_t = exp[−6.83e7·√(m_tun/m0)·ΔE_eV^1.5 / E_Vcm]
 * 电子：Ec=−(ψ+χ)，EFM=−V·(pin_anod)，ΔE=Ec−(EFM+φBn)，log 用 n/Nc；
 * 空穴：Ev=Ec−Eg，ΔE=Ev−(EFM−φBp)，log 用 p/Nv 与 exp(−(EFM−Ev)/kT)；
 * 局部电场 E=−∇ψ（中心差分/边界单边）；按 E 法向分量选分支（E_n<0 空穴，
 * E_n>0 电子；本 deck 阳极背面接触取 +y 法向）。ΔE≤0 钳位 χ=1，
 * χ<1e-300 截断。G_T 为净复合率（log>0=漏汇）：电子行 R[N+i] −= q·G_Te·vol、
 * 空穴行 R[2N+i] += q·G_Tp·vol（与 pvk2d 的 q(g−Rr)/q(Rr−g) 行同号）。
 * 尺度由 pvk2d_set_ust_scale(ctx, scale) 在 [0,1] 内缩放（默认 1）。 */
PVK_API int pvk2d_set_ust(pvk2d_ctx* ctx, const unsigned char* mask,
                          const double* barrier_n, const double* barrier_p,
                          const double* arich_n, const double* arich_p,
                          const double* mtun_n, const double* mtun_p);
PVK_API int pvk2d_set_ust_scale(pvk2d_ctx* ctx, double scale);

/* B37（ABI 11）：2D 浮动复合接触（opt-in，默认关；须在 set_mesh 之后调用）。
 * 在 n 个浮空节点上施加选择性浮动电极边界（仿 1D ABI 10 pvk_set_float_recomb
 * 的双节点 fr 语义），V_j 为外层标量迭代量（pvk2d_set_float_vj 传入）：
 *   idx[k] 浮空节点号（0..N-1）；nb[k] 该节点少子拉平的同列内侧邻点
 *   （须与 idx[k] 竖向 4-邻域：|nb-idx|==nx，且 nb 不是浮空节点）；
 *   nb[k]=-1 表示只钉多子、少子按欧姆钉平衡（不拉平）。
 * 固定 V_j 时每个浮空节点 i：
 *   ψ_i = psi_neu[i] + V_j；
 *   多子 φ_maj = +V_j（Nd>=Na→电子、否则空穴；随 ψ 平移即 Yn/Zp 回中性平衡值）；
 *   少子 φ_min(i) = φ_min(nb)（nb>=0，零少子电流）/ 中性平衡值（nb=-1）。
 * R_j 仅支持 0（理想浮动节点；>0 返回 PVK_EINVAL）。n=0 或 idx=NULL 清除。
 * 调用后内部状态失效（下次 equilibrium/solve 重建；默认未调用时旧路径逐位不变）。 */
PVK_API int pvk2d_set_float_recomb(pvk2d_ctx* ctx, int n, const int* idx,
                                   const int* nb, double R_j);
/* 设置/读取外层迭代 V_j（V）。set 不清理 have_state（保持暖启动）。 */
PVK_API int pvk2d_set_float_vj(pvk2d_ctx* ctx, double vj);
PVK_API int pvk2d_get_float_vj(pvk2d_ctx* ctx, double* vj);

#ifdef __cplusplus
}
#endif

#endif /* PVK_PVK2D_H */
