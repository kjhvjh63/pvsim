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
 * changes.  Internal-only (pvk_internal.h) changes DO NOT bump. */
#define PVK_ABI_VERSION 6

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

#ifdef __cplusplus
}
#endif

#endif /* PVK_PVK_H */
