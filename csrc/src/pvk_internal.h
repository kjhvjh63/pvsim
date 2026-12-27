/*
 * pvk_internal.h — opaque ctx layout.  NOT part of the public ABI.
 *
 * Python 永远看不见这个文件；ctypes 只操作 pvk_ctx* opaque handle。
 * 改这里的字段不升 PVK_ABI_VERSION。
 */
#ifndef PVK_INTERNAL_H
#define PVK_INTERNAL_H

#include "pvk/pvk.h"
#include "pvk/types.h"

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Forward decls */
typedef struct {
    int          n_node;     /* 实际网格点数 */
    double*      x;          /* [n_node] cm */
    int*         node_layer; /* [n_node] layer index */
    double*      dx;         /* [n_node-1] 相邻节点间距 */

    /* ── 网格签名 ──
     * solve_dc 每次都调 build_mesh 会把网格和 field 缓存全部重建，从而
     * 丢掉上一次的解（warm start）。用这几个值判断 device 是否变化，
     * 没变就跳过重建。 */
    int          sig_valid;
    int          sig_n_layers;
    int          sig_nodes;
    double       sig_refine;
    double       sig_total_nm;
} pvk_mesh;

typedef struct {
    double*      fields[PVK_FIELD_COUNT];  /* 每个 field_id 一个 [n_node] 数组 */
    pvk_solve_info info;
} pvk_state;

/* ABI 9（B35）：有机太阳电池模型配置（按层，opt-in）。 */
#define PVK_ORG_MAX 16
typedef struct {
    int           layer;          /* 0-based，或 -1 = 全部非接触层 */
    int           flags;          /* PVK_ORG_* 位或 */
    double        a_singlet_nm;
    double        s_binding_eV;
    double        knrs_s;
    double        taus_s;
    double        qe_exciton;
    double        rst_exciton;
} pvk_organic_cfg;

typedef struct {
    int           layer;
    double        G_cm3s;
} pvk_organic_gen_cfg;

/* Opaque ctx — 把外部传入的 device/optics/bias 全部存一份（不持有其原始内存）。 */
struct pvk_ctx {
    /* ── lifecycle ─────────────────────────────────────────── */
    pvk_log_fn   log_cb;
    void*        log_user;
    char         last_error[512];
    int          last_err_code;

    /* ── solver opts ────────────────────────────────────────── */
    pvk_solver_opts solver_opts;

    /* ── mesh + state ──────────────────────────────────────── */
    pvk_mesh   mesh;
    pvk_state  state;

    /* ── cached copies of last solve's inputs ───────────────── */
    pvk_device    last_device;
    pvk_optics_in last_optics;
    pvk_bias      last_bias;
    int           inputs_valid;   /* 1 = 已被 solve 使用过 */
    /* ABI 7-lite：固定界面面电荷（可选）。layer 为界面左侧层号，
     * cm2 为净面密度 (#/cm²)，负值=受主型负电荷；enable=0 关闭。 */
    int           iface_sheet_enable;
    int           iface_sheet_layer;
    double        iface_sheet_cm2;
    /* ABI 7：界面态占据自洽（与固定 sheet 互斥）。
     * N_it 为面密度 (#/cm²)，Et 相对 Ev，kind 0=acceptor/1=donor。 */
    int           iface_trap_enable;
    double        iface_trap_Nit_cm2;
    double        iface_trap_Et_eV;
    double        iface_trap_sn_cm2;
    double        iface_trap_sp_cm2;
    double        iface_trap_degen;
    int           iface_trap_kind;
    /* 占据取界面哪一侧：0=右侧（layer+1，默认/旧行为），1=左侧（layer）。 */
    int           iface_trap_side;
    /* 0=Q+R（默认），1=仅 R_it（忽略面电荷），2=仅 Q_it（忽略复合）。 */
    int           iface_trap_mode;
    /* ABI 7：界面附近体陷阱薄层（Atlas trap y.min/y.max 的真实物理）。
     * layer 为薄层所在层号，depth 从该层起点算起。 */
    int           bulk_slab_enable;
    int           bulk_slab_layer;
    double        bulk_slab_depth_nm;
    double        bulk_slab_Nt_cm3;
    double        bulk_slab_Et_eV;
    double        bulk_slab_sn_cm2;
    double        bulk_slab_sp_cm2;
    double        bulk_slab_degen;
    int           bulk_slab_kind;
    /* 0=Q+R（默认），1=仅 R，2=仅 Q（只作用于薄层节点）。 */
    int           bulk_slab_mode;
    /* 接触模型：0=选择性 cpl（默认；多数 QFL 钉、少数零电流），
     * 1=cpl 层两端 QFL 都钉（欧姆/无限复合）。 */
    int           contact_mode;
    /* 失败点救援开关/递归深度（默认 0=关闭；见 pvk_set_rescue）。 */
    int           rescue_enable;
    int           rescue_depth;
    /* 1 = state.fields[G_OPT] 与 last_device/last_optics 对应的产生率剖面
     * 一致，solve_dc 可跳过 pvk_optics_compute。build_mesh 会把所有 field
     * 重新 calloc，必须在这里置 0。 */
    int           optics_valid;

    /* ── ABI 7：可动离子（单一离子种类） ──
     * ion_c 为 [mesh.n_node] 浓度 cm⁻³（层外 0），由 ctx 拥有；
     * Poisson 按 z*ion_c 注入，离子步进用 pvk_ion_step。 */
    int           ion_enable;
    int           ion_layer;
    double        ion_z;
    double        ion_D_cm2s;
    double        ion_c0_cm3;
    double*       ion_c;

    /* ── B24：逐节点掺杂剖面（opt-in，ABI 7 加法） ──
     * doping_prof_nd/na 为 [doping_prof_n] cm⁻³，由 ctx 拥有；
     * enable=0 时走层标量 Nd/Na，逐位同旧路径。pvk_build_mesh 重建时
     * 释放并关闭；pvk_destroy 释放。 */
    int           doping_prof_enable;
    int           doping_prof_n;
    double*       doping_prof_nd;
    double*       doping_prof_na;

    /* ── 上次收敛解的 warm-start 标记 ──
     * fields[PSI/PHIN/PHIP] 在两次 solve_dc 之间保留，作为下一次
     * Newton 的初值；last_V_applied 用于按 ΔV 做线性外推。 */
    int           have_solution;
    double        last_V_applied;
    double        last_J;         /* 上次收敛点的 J (mA/cm²) */

    /* ── 上一次的接触层掩码 ──
     * 掩码随偏压会收缩。被"释放"的节点在上一步的 QFL 被钉在电极值上，
     * 直接当暖启动初值会让残差爆到 1e63（见 mark_contact_layer）。
     * 存上一份掩码用来识别这些节点并改从相邻自由节点取值。 */
    unsigned char* cpl_prev;
    int            cpl_prev_n;

    /* ── ABI 9（B35）：有机太阳电池（opt-in） ──
     * organic[] 按层存参数（layer=-1 表示全部非接触层）；
     * organic_gen[] 按层存常数光生率。未调用 setter 时 *_enable=0，
     * model_init / solve_dc 全不进有机分支（默认路径逐位不变）。 */
    int                 organic_enable;
    int                 organic_n;
    pvk_organic_cfg     organic[PVK_ORG_MAX];
    int                 organic_gen_enable;
    int                 organic_gen_n;
    pvk_organic_gen_cfg organic_gen[PVK_ORG_MAX];

    /* ── ABI 10（B36）：内部浮动复合接触（opt-in） ──
     * 未调用 pvk_set_float_recomb 时 fr_enable=0，model_init / solve_newton
     * 全不进新分支（既有路径逐位不变）。fr_vj 为最后一次收敛的 V_j（V），
     * 作为下一个偏压点/下一次 solve 的外层未知量初值（暖启动）。 */
    int                 gen_prof_enable;
    int                 gen_prof_n;
    double*             gen_prof;
    int                 fr_enable;
    int                 fr_layer;
    double              fr_R;        /* 仅支持 0（Ω·cm²） */
    double              fr_vj;       /* warm-start V_j (V) */
};

/* ----------------------------------------------------------------- */
/* 内部 util —— 避免 stdlib.h 直接污染 public API 头 */
/* ----------------------------------------------------------------- */
void* pvk__malloc(size_t n);
void  pvk__free(void* p);
char* pvk__strdup(const char* s);

/* 向 last_error 写入一条格式化消息（简单 snprintf 封装） */
void  pvk__set_error(pvk_ctx* ctx, int code, const char* fmt, ...);

/* 日志 */
void  pvk__log(pvk_ctx* ctx, int level, const char* msg);

/* 给某个 field_id 分配 [n_node] 的零初始化数组，已存在则先 free */
int   pvk__ensure_field_buf(pvk_ctx* ctx, int field_id);

/* 释放缓存的上一次 device 副本（含每层 strdup 的 name/material）。
 * 注意：last_optics 里的 wl_nm/flux 是"借用"调用方的指针，不在此释放。 */
void  pvk__release_cached_device(pvk_ctx* ctx);

/* ABI 7：按当前网格重建离子浓度数组并重置为 c0（层外 0）。
 * 未启用或网格未建立时释放后置 NULL。由 pvk_build_mesh 与
 * pvk_set_ion_migration 调用；实现见 ion.c。 */
void  pvk__ion_reset(pvk_ctx* ctx);

/* B24：释放并关闭逐节点掺杂剖面（pvk_build_mesh 重建网格时调用）。 */
void  pvk__doping_profile_reset(pvk_ctx* ctx);

#ifdef __cplusplus
}
#endif

#endif /* PVK_INTERNAL_H */
