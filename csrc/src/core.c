/*
 * core.c — lifecycle, malloc/free, logging.
 *
 * 所有分配都走这里的 wrapper，将来替换为 arena/内存池时只改这
 * 一个文件。  public API 函数按 pvk.h 签名顺序排列。
 */

#include "pvk_internal.h"

#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ─────────────────────────────────────────────────────────────────────
 * util
 * ───────────────────────────────────────────────────────────────────── */
void* pvk__malloc(size_t n) {
    if (n == 0) return NULL;
    return calloc(1, n);   /* 零初始化，比 malloc 安全 */
}
void pvk__free(void* p) { free(p); }

char* pvk__strdup(const char* s) {
    if (!s) return NULL;
    size_t len = strlen(s) + 1;
    char*  out = (char*)malloc(len);
    return out ? memcpy(out, s, len) : NULL;
}

void pvk__set_error(pvk_ctx* ctx, int code, const char* fmt, ...) {
    if (!ctx) return;
    ctx->last_err_code = code;
    va_list ap, ap2;
    va_start(ap, fmt);
    va_copy(ap2, ap);
    int need = vsnprintf(NULL, 0, fmt, ap);
    va_end(ap);
    if (need > 0 && (size_t)need < sizeof(ctx->last_error)) {
        vsnprintf(ctx->last_error, sizeof(ctx->last_error), fmt, ap2);
    } else {
        /* 截断兜底 */
        vsnprintf(ctx->last_error, sizeof(ctx->last_error), "%s", "error message truncated");
    }
    va_end(ap2);
}

void pvk__log(pvk_ctx* ctx, int level, const char* msg) {
    if (!ctx || !ctx->log_cb) return;
    ctx->log_cb(ctx->log_user, level, msg ? msg : "");
}

int pvk__ensure_field_buf(pvk_ctx* ctx, int field_id) {
    if (!ctx) return PVK_EAPI;
    if (field_id < 0 || field_id >= PVK_FIELD_COUNT) return PVK_EINVAL;
    int n = ctx->mesh.n_node;
    if (n <= 0) return PVK_EAPI;   /* 网格还没建 */
    if (ctx->state.fields[field_id]) {
        pvk__free(ctx->state.fields[field_id]);
    }
    ctx->state.fields[field_id] = (double*)pvk__malloc(sizeof(double) * n);
    if (!ctx->state.fields[field_id]) return PVK_EMEM;
    return PVK_OK;
}

void pvk__release_cached_device(pvk_ctx* ctx) {
    if (!ctx || !ctx->last_device.layers) return;
    for (int i = 0; i < ctx->last_device.n_layers; i++) {
        pvk__free((void*)ctx->last_device.layers[i].name);
        pvk__free((void*)ctx->last_device.layers[i].material);
    }
    pvk__free((void*)ctx->last_device.layers);
    ctx->last_device.layers   = NULL;
    ctx->last_device.n_layers = 0;
}

/* ─────────────────────────────────────────────────────────────────────
 * pvk.h exports
 * ───────────────────────────────────────────────────────────────────── */

PVK_API int pvk_abi_version(void) {
    return PVK_ABI_VERSION;
}

PVK_API pvk_ctx* pvk_create(pvk_log_fn log_cb, void* user) {
    pvk_ctx* ctx = (pvk_ctx*)pvk__malloc(sizeof(pvk_ctx));
    if (!ctx) return NULL;

    ctx->log_cb  = log_cb;
    ctx->log_user = user;
    ctx->last_err_code = PVK_OK;
    ctx->last_error[0] = '\0';
    ctx->inputs_valid   = 0;
    ctx->iface_sheet_enable = 0;
    ctx->iface_sheet_layer  = -1;
    ctx->iface_sheet_cm2    = 0.0;
    ctx->iface_trap_enable  = 0;
    ctx->iface_trap_Nit_cm2 = 0.0;
    ctx->iface_trap_Et_eV   = 0.0;
    ctx->iface_trap_sn_cm2  = 1e-15;
    ctx->iface_trap_sp_cm2  = 1e-15;
    ctx->iface_trap_degen   = 1.0;
    ctx->iface_trap_kind    = 0;
    ctx->iface_trap_side    = 0;
    ctx->iface_trap_mode    = 0;
    ctx->bulk_slab_enable   = 0;
    ctx->bulk_slab_layer    = -1;
    ctx->bulk_slab_depth_nm = 0.0;
    ctx->bulk_slab_Nt_cm3   = 0.0;
    ctx->bulk_slab_Et_eV    = 0.0;
    ctx->bulk_slab_sn_cm2   = 1e-15;
    ctx->bulk_slab_sp_cm2   = 1e-15;
    ctx->bulk_slab_degen    = 1.0;
    ctx->bulk_slab_kind     = 0;
    ctx->bulk_slab_mode     = 0;
    ctx->contact_mode       = 0;
    ctx->rescue_enable      = 0;

    /* 求解器默认选项 —— 与 Python SolverOpts 默认值一致 */
    ctx->solver_opts.res_tol      = 1e-8;
    ctx->solver_opts.max_iter     = 60;
    ctx->solver_opts.method       = 2;   /* NEWTON_WITH_WARMSTART */
    ctx->solver_opts.damping      = 1.0;
    ctx->solver_opts.v_init_step  = 0.05;
    ctx->solver_opts.v_min_step   = 0.002;
    ctx->solver_opts.v_max_step   = 0.10;
    ctx->solver_opts.clamp_residual = 1;

    /* mesh/state 先零初始化 */
    ctx->mesh.n_node   = 0;
    ctx->mesh.x        = NULL;
    ctx->mesh.node_layer = NULL;
    ctx->mesh.dx       = NULL;
    for (int i = 0; i < PVK_FIELD_COUNT; i++) ctx->state.fields[i] = NULL;

    pvk__log(ctx, PVK_LOG_INFO, "pvk_create: ctx initialised");
    return ctx;
}

PVK_API void pvk_destroy(pvk_ctx* ctx) {
    if (!ctx) return;
    pvk__log(ctx, PVK_LOG_DEBUG, "pvk_destroy");

    /* mesh */
    pvk__free(ctx->mesh.x);
    pvk__free(ctx->mesh.node_layer);
    pvk__free(ctx->mesh.dx);
    /* ABI 7：离子浓度数组（ctx 拥有） */
    pvk__free(ctx->ion_c);
    ctx->ion_c = NULL;
    /* B24：逐节点掺杂剖面（ctx 拥有） */
    pvk__free(ctx->doping_prof_nd);
    pvk__free(ctx->doping_prof_na);
    ctx->doping_prof_nd = NULL;
    ctx->doping_prof_na = NULL;
    /* ABI 10（B36）：注入的逐节点光生率 */
    pvk__free(ctx->gen_prof);
    ctx->gen_prof = NULL;
    ctx->gen_prof_n = 0;
    ctx->gen_prof_enable = 0;

    /* state fields */
    for (int i = 0; i < PVK_FIELD_COUNT; i++) {
        pvk__free(ctx->state.fields[i]);
    }

    /* 上一轮接触层掩码 */
    pvk__free(ctx->cpl_prev);
    ctx->cpl_prev = NULL;
    ctx->cpl_prev_n = 0;

    /* 缓存的 device 副本（含每层 strdup 的字符串） */
    pvk__release_cached_device(ctx);

    /* 只释放自己 strdup 的 nk_dir；wl_nm/flux 是调用方（numpy）的指针，
     * 属于"借用"，释放它们会造成堆破坏。 */
    pvk__free((void*)ctx->last_optics.nk_dir);
    ctx->last_optics.nk_dir = NULL;

    pvk__free(ctx);
}

PVK_API int pvk_last_error(pvk_ctx* ctx, char* buf, int buflen) {
    if (!buf || buflen <= 0) return 0;
    if (!ctx || ctx->last_err_code == PVK_OK) {
        int n = snprintf(buf, (size_t)buflen, "%s", "PVK_OK");
        return (n > 0 && n < buflen) ? n : 0;
    }
    int n = snprintf(buf, (size_t)buflen, "%s", ctx->last_error);
    return (n > 0 && n < buflen) ? n : (buflen - 1);
}

PVK_API int pvk_set_iface_sheet(pvk_ctx* ctx, int layer, double N_it_cm2) {
    if (!ctx) return PVK_EINVAL;
    if (!isfinite(N_it_cm2)) return PVK_EINVAL;
    if (layer < 0 || N_it_cm2 == 0.0) {
        ctx->iface_sheet_enable = 0;
        ctx->iface_sheet_layer  = layer;
        ctx->iface_sheet_cm2    = 0.0;
        ctx->have_solution      = 0;
        return PVK_OK;
    }
    /* 网格已建时先确认界面存在（层 layer 与 layer+1 相邻） */
    if (ctx->mesh.n_node >= 2 && ctx->mesh.node_layer) {
        int found = 0;
        for (int i = 0; i + 1 < ctx->mesh.n_node; i++) {
            if (ctx->mesh.node_layer[i] == layer &&
                ctx->mesh.node_layer[i + 1] == layer + 1) {
                found = 1;
                break;
            }
        }
        if (!found) return PVK_EINVAL;
    }
    ctx->iface_trap_enable  = 0;
    ctx->iface_sheet_enable = 1;
    ctx->iface_sheet_layer  = layer;
    ctx->iface_sheet_cm2    = N_it_cm2;
    /* 方程已变，旧解不能当暖启动 */
    ctx->have_solution = 0;
    ctx->last_J = 0.0;
    return PVK_OK;
}

static int set_iface_trap_impl(pvk_ctx* ctx, int layer, double N_it_cm2,
                               double Et_eV, int kind,
                               double sig_n_cm2, double sig_p_cm2,
                               double degen, int side) {
    if (!ctx) return PVK_EINVAL;
    if (!isfinite(N_it_cm2) || !isfinite(Et_eV)) return PVK_EINVAL;
    if (kind != 0 && kind != 1) return PVK_EINVAL;
    if (side != 0 && side != 1) return PVK_EINVAL;
    if (layer < 0 || N_it_cm2 == 0.0) {
        ctx->iface_trap_enable = 0;
        ctx->iface_trap_side   = 0;
        ctx->iface_trap_mode   = 0;
        ctx->have_solution = 0;
        return PVK_OK;
    }
    if (ctx->mesh.n_node >= 2 && ctx->mesh.node_layer) {
        int found = 0;
        for (int i = 0; i + 1 < ctx->mesh.n_node; i++) {
            if (ctx->mesh.node_layer[i] == layer &&
                ctx->mesh.node_layer[i + 1] == layer + 1) {
                if (side == 1 && i == 0) return PVK_EINVAL;
                found = 1;
                break;
            }
        }
        if (!found) return PVK_EINVAL;
    }
    ctx->iface_sheet_enable = 0;     /* 与固定 sheet 互斥 */
    ctx->iface_sheet_cm2    = 0.0;
    ctx->iface_sheet_layer  = layer;
    ctx->iface_trap_enable  = 1;
    ctx->iface_trap_Nit_cm2 = N_it_cm2;
    ctx->iface_trap_Et_eV   = Et_eV;
    ctx->iface_trap_kind    = kind;
    ctx->iface_trap_sn_cm2  = sig_n_cm2 > 0.0 ? sig_n_cm2 : 1e-15;
    ctx->iface_trap_sp_cm2  = sig_p_cm2 > 0.0 ? sig_p_cm2 : 1e-15;
    ctx->iface_trap_degen   = degen > 0.0 ? degen : 1.0;
    ctx->iface_trap_side    = side;
    ctx->iface_trap_mode    = 0;
    ctx->have_solution = 0;
    ctx->last_J = 0.0;
    return PVK_OK;
}

PVK_API int pvk_set_iface_trap(pvk_ctx* ctx, int layer, double N_it_cm2,
                               double Et_eV, int kind,
                               double sig_n_cm2, double sig_p_cm2,
                               double degen) {
    return set_iface_trap_impl(ctx, layer, N_it_cm2, Et_eV, kind,
                               sig_n_cm2, sig_p_cm2, degen, 0);
}

PVK_API int pvk_set_iface_trap_side(pvk_ctx* ctx, int layer, double N_it_cm2,
                                    double Et_eV, int kind,
                                    double sig_n_cm2, double sig_p_cm2,
                                    double degen, int side) {
    return set_iface_trap_impl(ctx, layer, N_it_cm2, Et_eV, kind,
                               sig_n_cm2, sig_p_cm2, degen, side);
}

PVK_API int pvk_set_iface_trap_mode(pvk_ctx* ctx, int mode) {
    if (!ctx) return PVK_EINVAL;
    if (mode < 0 || mode > 2) return PVK_EINVAL;
    if (ctx->iface_trap_mode != mode) {
        ctx->iface_trap_mode = mode;
        ctx->have_solution = 0;
        ctx->last_J = 0.0;
    }
    return PVK_OK;
}

PVK_API int pvk_set_bulk_trap_slab(pvk_ctx* ctx, int layer, double depth_nm,
                                   double Nt_cm3, double Et_eV, int kind,
                                   double sig_n_cm2, double sig_p_cm2,
                                   double degen) {
    if (!ctx) return PVK_EINVAL;
    if (!isfinite(depth_nm) || !isfinite(Nt_cm3) || !isfinite(Et_eV))
        return PVK_EINVAL;
    if (kind != 0 && kind != 1) return PVK_EINVAL;
    if (layer < 0 || depth_nm <= 0.0 || Nt_cm3 <= 0.0) {
        ctx->bulk_slab_enable = 0;
        ctx->bulk_slab_mode   = 0;
        ctx->have_solution = 0;
        return PVK_OK;
    }
    if (ctx->mesh.n_node >= 2 && ctx->mesh.node_layer) {
        int found = 0;
        for (int i = 0; i < ctx->mesh.n_node; i++) {
            if (ctx->mesh.node_layer[i] == layer) { found = 1; break; }
        }
        if (!found) return PVK_EINVAL;
    }
    ctx->bulk_slab_enable   = 1;
    ctx->bulk_slab_layer    = layer;
    ctx->bulk_slab_depth_nm = depth_nm;
    ctx->bulk_slab_Nt_cm3   = Nt_cm3;
    ctx->bulk_slab_Et_eV    = Et_eV;
    ctx->bulk_slab_kind     = kind;
    ctx->bulk_slab_sn_cm2   = sig_n_cm2 > 0.0 ? sig_n_cm2 : 1e-15;
    ctx->bulk_slab_sp_cm2   = sig_p_cm2 > 0.0 ? sig_p_cm2 : 1e-15;
    ctx->bulk_slab_degen    = degen > 0.0 ? degen : 1.0;
    ctx->bulk_slab_mode     = 0;
    ctx->have_solution = 0;
    ctx->last_J = 0.0;
    return PVK_OK;
}

PVK_API int pvk_set_bulk_trap_slab_mode(pvk_ctx* ctx, int mode) {
    if (!ctx) return PVK_EINVAL;
    if (mode < 0 || mode > 2) return PVK_EINVAL;
    if (ctx->bulk_slab_mode != mode) {
        ctx->bulk_slab_mode = mode;
        ctx->have_solution = 0;
        ctx->last_J = 0.0;
    }
    return PVK_OK;
}

PVK_API int pvk_set_contact_mode(pvk_ctx* ctx, int mode) {
    if (!ctx) return PVK_EINVAL;
    if (mode != 0 && mode != 1) return PVK_EINVAL;
    if (ctx->contact_mode != mode) ctx->have_solution = 0;
    ctx->contact_mode = mode;
    return PVK_OK;
}

PVK_API int pvk_set_rescue(pvk_ctx* ctx, int mode) {
    if (!ctx) return PVK_EINVAL;
    if (mode != 0 && mode != 1) return PVK_EINVAL;
    ctx->rescue_enable = mode;
    return PVK_OK;
}

/* ABI 9（B35）：有机太阳电池模型（opt-in；见 pvk.h 注释）。 */
static int organic_clear_warm(pvk_ctx* ctx) {
    ctx->have_solution = 0;
    ctx->last_J = 0.0;
    return PVK_OK;
}

PVK_API int pvk_set_organic(pvk_ctx* ctx, int layer, int flags,
                            double a_singlet_nm, double s_binding_eV,
                            double knrs_s, double taus_s,
                            double qe_exciton, double rst_exciton) {
    if (!ctx) return PVK_EINVAL;
    if (layer < -1) return PVK_EINVAL;
    int known = PVK_ORG_LANGEVIN | PVK_ORG_SINGLET | PVK_ORG_S_DISSOC;
    if (flags & ~known) return PVK_EINVAL;
    if (!isfinite(a_singlet_nm) || a_singlet_nm <= 0.0 ||
        !isfinite(s_binding_eV) || s_binding_eV < 0.0 ||
        !isfinite(knrs_s) || knrs_s < 0.0 ||
        !isfinite(taus_s) || taus_s <= 0.0 ||
        !isfinite(qe_exciton) || qe_exciton < 0.0 || qe_exciton > 1.0 ||
        !isfinite(rst_exciton) || rst_exciton < 0.0 || rst_exciton > 1.0) {
        pvk__set_error(ctx, PVK_EINVAL, "set_organic: invalid parameter");
        return PVK_EINVAL;
    }
    int k = -1;
    for (int i = 0; i < ctx->organic_n; i++)
        if (ctx->organic[i].layer == layer) { k = i; break; }
    if (k < 0) {
        if (ctx->organic_n >= PVK_ORG_MAX) {
            pvk__set_error(ctx, PVK_EINVAL, "set_organic: too many layer entries");
            return PVK_EINVAL;
        }
        k = ctx->organic_n++;
    }
    pvk_organic_cfg* c = &ctx->organic[k];
    c->layer = layer;
    c->flags = flags;
    c->a_singlet_nm = a_singlet_nm;
    c->s_binding_eV = s_binding_eV;
    c->knrs_s = knrs_s;
    c->taus_s = taus_s;
    c->qe_exciton = qe_exciton;
    c->rst_exciton = rst_exciton;
    ctx->organic_enable = (ctx->organic_n > 0) ? 1 : 0;
    return organic_clear_warm(ctx);
}

PVK_API int pvk_set_organic_gen(pvk_ctx* ctx, int layer, double G_cm3s) {
    if (!ctx) return PVK_EINVAL;
    if (layer < -1) return PVK_EINVAL;
    if (!isfinite(G_cm3s) || G_cm3s < 0.0) {
        pvk__set_error(ctx, PVK_EINVAL, "set_organic_gen: invalid G");
        return PVK_EINVAL;
    }
    int k = -1;
    for (int i = 0; i < ctx->organic_gen_n; i++)
        if (ctx->organic_gen[i].layer == layer) { k = i; break; }
    if (k < 0) {
        if (ctx->organic_gen_n >= PVK_ORG_MAX) {
            pvk__set_error(ctx, PVK_EINVAL,
                           "set_organic_gen: too many layer entries");
            return PVK_EINVAL;
        }
        k = ctx->organic_gen_n++;
    }
    ctx->organic_gen[k].layer = layer;
    ctx->organic_gen[k].G_cm3s = G_cm3s;
    ctx->organic_gen_enable = (ctx->organic_gen_n > 0) ? 1 : 0;
    return organic_clear_warm(ctx);
}

/* ABI 10（B36）：逐节点光生率注入（opt-in；见 pvk.h 注释）。
 * n<=0 或 G_cm3s==NULL 关闭。值必须有限且 >=0。 */
PVK_API int pvk_set_gen_profile(pvk_ctx* ctx, int n, const double* G_cm3s) {
    if (!ctx) return PVK_EINVAL;
    if (n <= 0 || !G_cm3s) {
        pvk__free(ctx->gen_prof);
        ctx->gen_prof = NULL;
        ctx->gen_prof_n = 0;
        ctx->gen_prof_enable = 0;
        return PVK_OK;
    }
    for (int i = 0; i < n; i++) {
        if (!isfinite(G_cm3s[i]) || G_cm3s[i] < 0.0) {
            pvk__set_error(ctx, PVK_EINVAL,
                           "set_gen_profile: invalid G at node %d", i);
            return PVK_EINVAL;
        }
    }
    double* buf = (double*)pvk__malloc(sizeof(double) * (size_t)n);
    if (!buf) return PVK_EMEM;
    memcpy(buf, G_cm3s, sizeof(double) * (size_t)n);
    pvk__free(ctx->gen_prof);
    ctx->gen_prof = buf;
    ctx->gen_prof_n = n;
    ctx->gen_prof_enable = 1;
    return PVK_OK;
}

/* ABI 10（B36）：内部浮动复合接触（opt-in；见 pvk.h 注释）。
 * layer<0 关闭；R_j 仅支持 0（理想浮动节点，Atlas resist=1e16 极限）。 */
PVK_API int pvk_set_float_recomb(pvk_ctx* ctx, int layer, double R_j) {
    if (!ctx) return PVK_EINVAL;
    if (layer < 0) {
        ctx->fr_enable = 0;
        ctx->fr_layer = -1;
        ctx->fr_R = 0.0;
        ctx->fr_vj = 0.0;
        ctx->have_solution = 0;
        ctx->last_J = 0.0;
        return PVK_OK;
    }
    if (!isfinite(R_j) || R_j < 0.0) {
        pvk__set_error(ctx, PVK_EINVAL, "set_float_recomb: invalid R_j");
        return PVK_EINVAL;
    }
    if (R_j != 0.0) {
        pvk__set_error(ctx, PVK_EINVAL,
                       "set_float_recomb: R_j>0 not implemented (only R_j=0)");
        return PVK_EINVAL;
    }
    if (ctx->mesh.n_node >= 3 && ctx->mesh.node_layer) {
        int nn = ctx->mesh.n_node;
        int found = -1;
        for (int i = 0; i + 1 < nn; i++) {
            if (ctx->mesh.node_layer[i] == layer &&
                ctx->mesh.node_layer[i + 1] == layer + 1) {
                found = i;
                break;
            }
        }
        if (found < 1 || found + 1 >= nn) {
            pvk__set_error(ctx, PVK_EINVAL,
                           "set_float_recomb: no interior interface after layer %d",
                           layer);
            return PVK_EINVAL;
        }
    }
    if (!ctx->fr_enable || ctx->fr_layer != layer) ctx->fr_vj = 0.0;
    ctx->fr_enable = 1;
    ctx->fr_layer = layer;
    ctx->fr_R = R_j;
    ctx->have_solution = 0;
    ctx->last_J = 0.0;
    return PVK_OK;
}

/* B24：逐节点掺杂剖面（opt-in，ABI 7 加法符号；见 pvk.h 注释）。 */
void pvk__doping_profile_reset(pvk_ctx* ctx) {
    if (!ctx) return;
    pvk__free(ctx->doping_prof_nd);
    pvk__free(ctx->doping_prof_na);
    ctx->doping_prof_nd = NULL;
    ctx->doping_prof_na = NULL;
    ctx->doping_prof_n = 0;
    ctx->doping_prof_enable = 0;
}

PVK_API int pvk_set_doping_profile(pvk_ctx* ctx, int n,
                                   const double* Nd_cm3,
                                   const double* Na_cm3) {
    if (!ctx) return PVK_EINVAL;
    if (n == 0 && Nd_cm3 == NULL && Na_cm3 == NULL) {
        pvk__doping_profile_reset(ctx);
        ctx->have_solution = 0;
        ctx->last_J = 0.0;
        return PVK_OK;
    }
    if (ctx->mesh.n_node < 3 || !ctx->mesh.x || !ctx->mesh.node_layer) {
        pvk__set_error(ctx, PVK_EAPI,
                       "doping profile: mesh not built (call pvk_build_mesh first)");
        return PVK_EAPI;      /* 网格尚未建立：先 pvk_build_mesh */
    }
    int nn = ctx->mesh.n_node;
    if (n != nn || !Nd_cm3 || !Na_cm3) {
        pvk__set_error(ctx, PVK_EINVAL,
                       "doping profile: n=%d != node_count=%d or NULL array", n, nn);
        return PVK_EINVAL;
    }
    for (int i = 0; i < nn; i++) {
        if (!isfinite(Nd_cm3[i]) || !isfinite(Na_cm3[i]) ||
            Nd_cm3[i] < 0.0 || Na_cm3[i] < 0.0) {
            pvk__set_error(ctx, PVK_EINVAL,
                           "doping profile: node %d value not finite or < 0", i);
            return PVK_EINVAL;
        }
    }
    double* nd = (double*)pvk__malloc(sizeof(double) * (size_t)nn);
    double* na = (double*)pvk__malloc(sizeof(double) * (size_t)nn);
    if (!nd || !na) {
        pvk__free(nd); pvk__free(na);
        pvk__set_error(ctx, PVK_EMEM, "doping profile: out of memory");
        return PVK_EMEM;
    }
    memcpy(nd, Nd_cm3, sizeof(double) * (size_t)nn);
    memcpy(na, Na_cm3, sizeof(double) * (size_t)nn);
    pvk__free(ctx->doping_prof_nd);
    pvk__free(ctx->doping_prof_na);
    ctx->doping_prof_nd = nd;
    ctx->doping_prof_na = na;
    ctx->doping_prof_n = nn;
    ctx->doping_prof_enable = 1;
    ctx->have_solution = 0;   /* 固定电荷变了，旧解不能当暖启动 */
    ctx->last_J = 0.0;
    return PVK_OK;
}
