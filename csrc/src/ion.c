/*
 * ion.c — ABI 7 可动离子迁移（单一离子种类，连续介质）。
 *
 * 离散与 Python M1 原型 scripts/probe_ion_migration.py 逐项同口径：
 *   边通量   F_{k+1/2} = D/h·(B(δ)c_k − B(−δ)c_{k+1})
 *            δ = z·(ψ_{k+1}−ψ_k)/Vt,  B(x)=x/(e^x−1)
 *   连续性   hc_k·(c_k^{n+1}−c_k^n)/dt + F_k − F_{k−1} = 0
 * hc 取控制体宽度（层端点半格，内部相邻半格平均）；层两端零通量。
 * Poisson 侧的 z*c 注入在 solver.c residual() 完成，ctx 拥有 ion_c。
 */
#include "pvk_internal.h"

#include <math.h>
#include <string.h>

#define ION_KB_EV   8.617333262e-5     /* eV/K */

static double ion_bern(double x)
{
    if (!isfinite(x)) return 0.0;
    if (fabs(x) < 1e-12) return 1.0 - 0.5 * x;
    if (x > 700.0) return 0.0;          /* e^x 溢出，B→0 */
    if (x < -700.0) return -x;          /* e^x→0，B(x)→−x */
    return x / expm1(x);
}

/* 层内节点必须连续；返回 [lo,hi]。 */
static int ion_bounds(const pvk_ctx* ctx, int layer, int* lo, int* hi)
{
    int n = ctx->mesh.n_node;
    if (n < 2 || !ctx->mesh.node_layer) return PVK_EAPI;
    int l = -1, h = -1, cnt = 0;
    for (int i = 0; i < n; i++) {
        if (ctx->mesh.node_layer[i] == layer) {
            if (l < 0) l = i;
            h = i;
            cnt++;
        }
    }
    if (l < 0) return PVK_EINVAL;
    if (cnt != h - l + 1) return PVK_EINVAL;   /* 非连续层不合理 */
    *lo = l;
    *hi = h;
    return PVK_OK;
}

void pvk__ion_reset(pvk_ctx* ctx)
{
    if (!ctx) return;
    pvk__free(ctx->ion_c);
    ctx->ion_c = NULL;

    int n = ctx->mesh.n_node;
    if (!ctx->ion_enable || n < 2 || !ctx->mesh.node_layer) return;

    double* c = (double*)pvk__malloc(sizeof(double) * (size_t)n);
    if (!c) return;
    for (int i = 0; i < n; i++) c[i] = 0.0;
    int lo = 0, hi = -1;
    if (ion_bounds(ctx, ctx->ion_layer, &lo, &hi) == PVK_OK) {
        for (int i = lo; i <= hi; i++) c[i] = ctx->ion_c0_cm3;
    }
    ctx->ion_c = c;
}

PVK_API int pvk_set_ion_migration(pvk_ctx* ctx, int layer, double z,
                                  double D_cm2s, double c0_cm3)
{
    if (!ctx) return PVK_EINVAL;
    if (!isfinite(z) || !isfinite(D_cm2s) || !isfinite(c0_cm3))
        return PVK_EINVAL;

    /* layer<0 / D<=0 / c0<=0 → 关闭（z=0 合法：纯扩散诊断） */
    if (layer < 0 || D_cm2s <= 0.0 || c0_cm3 <= 0.0) {
        ctx->ion_enable = 0;
        ctx->ion_layer  = -1;
        ctx->ion_z      = 0.0;
        ctx->ion_D_cm2s = 0.0;
        ctx->ion_c0_cm3 = 0.0;
        if (ctx->ion_c && ctx->mesh.n_node > 0)
            memset(ctx->ion_c, 0, sizeof(double) * (size_t)ctx->mesh.n_node);
        ctx->have_solution = 0;
        return PVK_OK;
    }
    if (ctx->last_device.n_layers > 0 && layer >= ctx->last_device.n_layers)
        return PVK_EINVAL;
    if (ctx->mesh.n_node > 0) {
        int lo, hi;
        if (ion_bounds(ctx, layer, &lo, &hi) != PVK_OK) return PVK_EINVAL;
    }

    ctx->ion_enable = 1;
    ctx->ion_layer  = layer;
    ctx->ion_z      = z;
    ctx->ion_D_cm2s = D_cm2s;
    ctx->ion_c0_cm3 = c0_cm3;
    ctx->have_solution = 0;      /* 固定电荷变了，旧 ψ 不再对应当前方程 */

    if (ctx->mesh.n_node > 0) {
        pvk__ion_reset(ctx);
        if (!ctx->ion_c) return PVK_EMEM;
    }
    return PVK_OK;
}

PVK_API int pvk_set_ion_profile(pvk_ctx* ctx, int n, const double* c_cm3)
{
    if (!ctx || !c_cm3 || n <= 0) return PVK_EINVAL;
    if (!ctx->ion_enable || !ctx->ion_c) return PVK_EAPI;
    int nn = ctx->mesh.n_node;
    if (n != nn) return PVK_EINVAL;
    for (int i = 0; i < nn; i++) {
        if (!isfinite(c_cm3[i]) || c_cm3[i] < 0.0) return PVK_EINVAL;
    }
    int lo, hi;
    if (ion_bounds(ctx, ctx->ion_layer, &lo, &hi) != PVK_OK)
        return PVK_EAPI;
    for (int i = 0; i < nn; i++)
        ctx->ion_c[i] = (i >= lo && i <= hi) ? c_cm3[i] : 0.0;
    return PVK_OK;
}

PVK_API int pvk_get_ion_profile(pvk_ctx* ctx, int n_cap, double* c_cm3)
{
    if (!ctx || !c_cm3) return PVK_EINVAL;
    if (!ctx->ion_enable || !ctx->ion_c) return PVK_EAPI;
    int nn = ctx->mesh.n_node;
    if (n_cap < nn) return PVK_EINVAL;
    memcpy(c_cm3, ctx->ion_c, sizeof(double) * (size_t)nn);
    return PVK_OK;
}

/* 三对角矩阵约定：
 *   row k 对角 dia[k]，上对角 up[k]（c_{k+1} 系数 = b_edge），
 *   下对角 sub[k-1]（c_{k-1} 系数 = −a_edge）。
 * M1 行：hc/dt·c_k + F_k − F_{k−1}，F_k = a_edge[k]·c_k + b_edge[k]·c_{k+1}
 *   ⇒ diag = hc/dt + a_edge[k] − b_edge[k−1]
 *   ⇒ 上对角 b_edge[k]，下对角 −a_edge[k−1]。 */

PVK_API int pvk_ion_step(pvk_ctx* ctx, double dt_s)
{
    if (!ctx) return PVK_EINVAL;
    if (!ctx->ion_enable || !ctx->ion_c) return PVK_EINVAL;
    if (!(dt_s > 0.0) || !isfinite(dt_s)) return PVK_EINVAL;
    if (!ctx->have_solution) return PVK_EAPI;

    const double* psi = ctx->state.fields[PVK_FIELD_PSI];
    if (!psi) return PVK_EAPI;

    int lo, hi;
    if (ion_bounds(ctx, ctx->ion_layer, &lo, &hi) != PVK_OK) return PVK_EAPI;
    int m = hi - lo + 1;
    if (m < 2 || !ctx->mesh.dx) return PVK_EINVAL;

    double T = ctx->last_device.T_K > 0.0 ? ctx->last_device.T_K : 300.0;
    double Vt = ION_KB_EV * T;
    double D = ctx->ion_D_cm2s;
    double z = ctx->ion_z;

    double* hc  = (double*)pvk__malloc(sizeof(double) * (size_t)m);
    double* sub = (double*)pvk__malloc(sizeof(double) * (size_t)(m > 1 ? m - 1 : 1));
    double* dia = (double*)pvk__malloc(sizeof(double) * (size_t)m);
    double* up  = (double*)pvk__malloc(sizeof(double) * (size_t)(m > 1 ? m - 1 : 1));
    double* rhs = (double*)pvk__malloc(sizeof(double) * (size_t)m);
    double* x   = (double*)pvk__malloc(sizeof(double) * (size_t)m);
    int rc = PVK_OK;

    if (!hc || !sub || !dia || !up || !rhs || !x) { rc = PVK_EMEM; goto done; }

    for (int k = 0; k < m; k++) {
        int gi = lo + k;
        if (k == 0)       hc[k] = 0.5 * ctx->mesh.dx[gi];
        else if (k == m - 1) hc[k] = 0.5 * ctx->mesh.dx[gi - 1];
        else              hc[k] = 0.5 * (ctx->mesh.dx[gi - 1] + ctx->mesh.dx[gi]);
        if (!(hc[k] > 0.0)) { rc = PVK_EMATH; goto done; }
    }

    for (int k = 0; k < m - 1; k++) {
        int gi = lo + k;
        double h = ctx->mesh.dx[gi];
        if (!(h > 0.0)) { rc = PVK_EMATH; goto done; }
        double delta = z * (psi[gi + 1] - psi[gi]) / Vt;
        double a = D / h * ion_bern(-delta);   /* c_k 系数 */
        double b = -D / h * ion_bern(delta);   /* c_{k+1} 系数 */
        up[k] = b;
        sub[k] = -a;
    }
    for (int k = 0; k < m; k++) {
        double ar = (k < m - 1) ? -sub[k] : 0.0;       /* a_edge[k] */
        double bl = (k > 0) ? -up[k - 1] : 0.0;        /* −b_edge[k−1] */
        dia[k] = hc[k] / dt_s + ar + bl;
        rhs[k] = hc[k] / dt_s * ctx->ion_c[lo + k];
    }

    /* Thomas 消元（就地修改 dia/rhs） */
    for (int k = 1; k < m; k++) {
        double d0 = dia[k - 1];
        if (!(fabs(d0) > 1e-300) || !isfinite(d0)) { rc = PVK_EMATH; goto done; }
        double w = sub[k - 1] / d0;
        if (!isfinite(w)) { rc = PVK_EMATH; goto done; }
        dia[k] -= w * up[k - 1];
        rhs[k] -= w * rhs[k - 1];
    }
    x[m - 1] = rhs[m - 1] / dia[m - 1];
    for (int k = m - 2; k >= 0; k--)
        x[k] = (rhs[k] - up[k] * x[k + 1]) / dia[k];

    for (int k = 0; k < m; k++) {
        if (!isfinite(x[k])) { rc = PVK_EMATH; goto done; }
        ctx->ion_c[lo + k] = x[k] > 0.0 ? x[k] : 0.0;
    }

done:
    pvk__free(hc); pvk__free(sub); pvk__free(dia);
    pvk__free(up); pvk__free(rhs); pvk__free(x);
    return rc;
}
