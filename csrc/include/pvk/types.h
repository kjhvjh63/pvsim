/*
 * types.h — Plain Old Data (POD) structures that cross the C/Python
 * boundary.  Every field must be public, the struct must be
 * flat-allocatable (no function pointers, no variable arrays), and
 * the member order MUST match the Python structs.py ctypes layout.
 *
 * These structs are authored from schema.py's LayerSpec/DeviceSpec/
 * OpticsSpec/SweepSpec/SolverOpts — the mapping is 1:1.  If a field
 * is added to schema.py it MUST be added here; if removed, removed
 * here too.  No divergence is allowed.
 *
 * ABI stability rule: existing field order and types are frozen.
 * New fields go at the end of their struct.  ABI version is bumped
 * only when the Python side can no longer safely cast an older build.
 */
#ifndef PVK_TYPES_H
#define PVK_TYPES_H

#include "pvk.h"

#ifdef __cplusplus
extern "C" {
#endif

#include <stdint.h>

/* ------------------------------------------------------------ */
/* Field IDs — ordered to match VALID_FIELDS in schema.py.
 * Python and the kernel both index fields with this enum. */
enum pvk_field_id {
    PVK_FIELD_X       =  0,
    PVK_FIELD_PSI     =  1,
    PVK_FIELD_N       =  2,
    PVK_FIELD_P       =  3,
    PVK_FIELD_EFIELD  =  4,
    PVK_FIELD_JN      =  5,
    PVK_FIELD_JP      =  6,
    PVK_FIELD_JTOTAL  =  7,
    PVK_FIELD_R_NET   =  8,
    PVK_FIELD_G_OPT   =  9,
    PVK_FIELD_CB      = 10,
    PVK_FIELD_VB      = 11,
    PVK_FIELD_PHIN    = 12,
    PVK_FIELD_PHIP    = 13,
    PVK_FIELD_COUNT   = 14
};

/* ------------------------------------------------------------ */
/* pvk_layer — Python LayerSpec */
typedef struct {
    const char* name;              /* 友好标签，如 "MAPbI3" */
    const char* material;          /* .mat 库键名；NULL 则用显式参数 */
    double thick_nm;
    double eps_r;
    double Eg_eV;
    double chi_eV;
    double Nc_cm3;
    double Nv_cm3;
    double mun_cm2Vs;
    double mup_cm2Vs;
    double taun_s;
    double taup_s;
    double Nd_cm3;
    double Na_cm3;
    int    is_contact;             /* bool-ish, 0/1 */
    int    is_gen;                 /* bool-ish, 0/1 */
    double b_rad_cm3_s;            /* 辐射复合系数 B：R_rad = B*(n*p - ni^2)，0=关闭 */
    /* 端面（ohmic 接触）表面复合速度 cm/s：0 = 无限（旧行为，少子钉在平衡值）；
     * >0 时边界少子改为 J_in = S·(p_s - p0) 的 Robin 条件（Atlas surf.recomb
     * 口径），用于对齐「无 BSF 的裸同质结」这类对表面复合极敏感的器件。 */
    double srv_cm_s;
    /* Auger 复合系数 cm^6/s：R_aug = (augn·n + augp·p)·(np - ni²)。
     * 0=关闭；只对材料卡显式给出的层生效。 */
    double augn_cm6_s;
    double augp_cm6_s;
    /* 缺陷 DOS 表：log10(T) 双线性插值（T=R/(np-ni^2)）。
     * ngrid>=2 且三个指针非空时启用；NULL=关闭（默认）。 */
    int    defect_ngrid;
    const double* defect_log_n;
    const double* defect_log_p;
    const double* defect_log_t;
    /* 单能级陷阱（ABI 6）：占据/电荷/复合与 2D 同式。Et 相对 Ev；
     * trap_Nt_cm3<=0 或 trap_charge=0 时关闭。 */
    int    trap_kind;          /* 0=acceptor, 1=donor */
    double trap_Nt_cm3;
    double trap_Et_eV;
    double trap_sig_n_cm2;
    double trap_sig_p_cm2;
    double trap_degen;
    /* ABI 8：缺陷 DOS 稳态俘获电荷表（opt-in）。
     * 与 defect_ngrid/defect_log_n/defect_log_p 同网格；ngrid*ngrid doubles，
     * row-major（行=log_n，列=log_p），分别存正/负俘获电荷分量的 log10
     * （单位 cm^-3）：Q/q = 10^logQP - 10^logQN（正值=正电荷）计入 Poisson。
     * 仅当缺陷表有效（ngrid>=2 且 log_n/log_p/log_t 非空）且两指针均非空时
     * 启用；NULL = 关闭（默认，旧行为逐位不变）。 */
    const double* defect_log_qp;
    const double* defect_log_qn;
} pvk_layer;

/* ------------------------------------------------------------ */
/* pvk_device — Python DeviceSpec */
typedef struct {
    const pvk_layer* layers;
    int    n_layers;
    double T_K;
    int    nodes;
    double interface_refine;
    /* conmob：全局浓度依赖迁移率（默认关；只作用于最小 Eg 吸收层）。
     * 0 关闭；1 开启。参数为工程近似，后续可按 Atlas 材料库细化。 */
    int    conmob;
    double nref_n_cm3;
    double nref_p_cm3;
    double alpha_n;
    double alpha_p;
    double mu_max_n_cm2Vs;
    double mu_max_p_cm2Vs;
    /* Auger：全局开关（默认关；逐层系数见 pvk_layer）。 */
    int    auger;
    /* 单能级陷阱电荷/复合全局开关（默认关；逐层参数见 pvk_layer）。 */
    int    trap_charge;
} pvk_device;

/* ------------------------------------------------------------ */
/* pvk_optics_in — Python OpticsSpec */
typedef struct {
    const double* wl_nm;
    int    n_wl;
    const double* flux;            /* 长度 = n_wl，spectral photon flux */
    double intensity_mW_cm2;
    int    bounces;                /* 1 / 100 / 1000 */
    int    bandgap_mask;           /* 0/1 */
    const char* nk_dir;            /* NULL = 内核用默认 n,k */
    int    coherent;               /* 1 = 相干薄膜光学（TMM）；0 = 非相干多次往返 */
    int    atlas_ray;              /* 1 = 仅复现 Atlas：单程 Beer-Lambert，无界面反射 */
} pvk_optics_in;

/* ------------------------------------------------------------ */
/* pvk_bias — Python SweepSpec 里的固定偏压边界条件 */
typedef struct {
    double anode_V;                /* 固定电极电位 V */
    double cathode_V;
    int    bc_type;                /* 0=OHMIC, 1=SCHOTTKY */
    double work_fn_anode_eV;       /* 仅 SCHOTTKY 生效 */
    double work_fn_cathode_eV;
} pvk_bias;

/* ------------------------------------------------------------ */
/* pvk_solver_opts — Python SolverOpts */
typedef struct {
    double res_tol;
    int    max_iter;
    int    method;                 /* 0=NEWTON, 1=GUMMEL, 2=NEWTON_WITH_WARMSTART */
    double damping;
    double v_init_step;
    double v_min_step;
    double v_max_step;
    int    clamp_residual;         /* 0/1 */
} pvk_solver_opts;

/* ------------------------------------------------------------ */
/* pvk_solve_info — 单次求解的元信息（内核只读，Python 写回 SimResult） */
typedef struct {
    int    n;                      /* 网格点数，由内核填入 */
    double J_total_mA_cm2;
    int    converged;              /* 0/1 */
    double residual;
    int    iterations;
    double v_applied;              /* 本次偏压（V） */
} pvk_solve_info;

#ifdef __cplusplus
}
#endif

#endif /* PVK_TYPES_H */
