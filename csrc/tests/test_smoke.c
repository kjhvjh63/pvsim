/*
 * test_smoke.c — 最小冒烟测试。
 * 跑过 pvk_create/destroy + build_mesh + solve_dc + get_field，
 * 退出码非零 = 失败。
 */
#include "pvk/pvk.h"
#include "pvk/types.h"
#include "pvk/mesh.h"
#include "pvk/physics.h"
#include "pvk/solver.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define CHECK(cond, msg) do { if (!(cond)) { \
    fprintf(stderr, "FAIL: %s\n", msg); return 1; } } while(0)

static void log_cb(void* u, int lvl, const char* msg) {
    (void)lvl; (void)u;
    /* 首期忽略日志，printf 出来也行 */
    printf("[pvk log] %s\n", msg);
}

int main(void) {
    /* ABI 校验 */
    int abi = pvk_abi_version();
    CHECK(abi == PVK_ABI_VERSION, "ABI version mismatch");
    printf("ABI: %d (expected %d)\n", abi, PVK_ABI_VERSION);

    /* create */
    pvk_ctx* ctx = pvk_create(log_cb, NULL);
    CHECK(ctx != NULL, "pvk_create returned NULL");

    /* 一个 3 层最小 device：contact / bulk / contact
     * （电极层与吸收层的 chi 必须接近，否则亲和势差达到几个 eV，
     *   界面上载流子浓度差会超出 double 表示范围。） */
    pvk_layer layers[3] = {
        {"Cathode", NULL, 100.0, 9.0,  1.6, 4.0,  1e20, 1e20, 10.0, 10.0, 1e-9, 1e-9, 1e20, 0.0, 1, 0},
        {"Bulk",    NULL, 300.0, 10.0, 1.6, 3.93, 1e19, 1e19, 1.0,  1.0,  1e-9, 1e-9, 0.0,  0.0, 0, 1},
        {"Anode",   NULL, 100.0, 9.0,  1.6, 4.0,  1e20, 1e20, 10.0, 10.0, 1e-9, 1e-9, 0.0,  1e20, 1, 0},
    };

    pvk_device dev;
    dev.layers = layers; dev.n_layers = 3; dev.T_K = 300.0;
    dev.nodes = 31; dev.interface_refine = 0.0;

    /* mesh */
    int rc = pvk_build_mesh(ctx, &dev);
    char buf[256];
    if (rc != PVK_OK) {
        pvk_last_error(ctx, buf, sizeof(buf));
        fprintf(stderr, "build_mesh failed: %s\n", buf);
        return 1;
    }
    int n = pvk_node_count(ctx);
    CHECK(n >= 3 && n <= 100, "unexpected mesh node count");
    printf("mesh nodes: %d\n", n);

    /* optics：最小光谱 1 点 */
    double wl[1] = {550.0};
    double fl[1] = {1e15};
    pvk_optics_in opt = {wl, 1, fl, 100.0, 100, 1, NULL};

    /* bias */
    pvk_bias bias = {0.0, 0.0, 0, 4.7, 4.7};

    /* 单点 solve */
    pvk_solve_info info;
    rc = pvk_solve_dc(ctx, &dev, &opt, &bias, &info);
    if (rc != PVK_OK) {
        pvk_last_error(ctx, buf, sizeof(buf));
        fprintf(stderr, "solve_dc failed: %s\n", buf);
        return 1;
    }
    CHECK(info.converged == 1, "solve did not converge");
    printf("solve ok: n=%d, J_total=%g mA/cm2\n", info.n, info.J_total_mA_cm2);

    /* 读几个 field */
    double* xs = (double*)calloc(n, sizeof(double));
    CHECK(xs != NULL, "calloc");
    rc = pvk_get_x(ctx, xs, n);
    CHECK(rc == PVK_OK, "get_x");
    printf("x[0]=0, x[-1]=%g cm\n", xs[n-1]);
    free(xs);

    /* PSI */
    double* psi = (double*)calloc(n, sizeof(double));
    rc = pvk_get_field(ctx, PVK_FIELD_PSI, psi, n);
    CHECK(rc == PVK_OK, "get PSI");
    printf("PSI[0]=%g, PSI[mid]=%g\n", psi[0], psi[n/2]);
    free(psi);

    /* 模型数组导出（ABI 兼容新增） */
    double *x_cm = (double*)calloc(n, sizeof(double));
    double *m_eps = (double*)calloc(n, sizeof(double));
    double *chis = (double*)calloc(n, sizeof(double));
    double *egs = (double*)calloc(n, sizeof(double));
    double *Nc = (double*)calloc(n, sizeof(double));
    double *Nv = (double*)calloc(n, sizeof(double));
    double *ni = (double*)calloc(n, sizeof(double));
    double *Nd = (double*)calloc(n, sizeof(double));
    double *Na = (double*)calloc(n, sizeof(double));
    double *hc = (double*)calloc(n, sizeof(double));
    int* node_layer = (int*)calloc(n, sizeof(int));
    double u_ref = 0.0;
    CHECK(x_cm && m_eps && chis && egs && Nc && Nv && ni && Nd && Na
          && hc && node_layer, "calloc export");
    rc = pvk_export_model(ctx, n - 1, x_cm, m_eps, chis, egs, Nc, Nv, ni,
                          Nd, Na, hc, node_layer, &u_ref);
    CHECK(rc != PVK_OK, "export_model must reject too-small n_cap");
    rc = pvk_export_model(ctx, n, x_cm, m_eps, chis, egs, Nc, Nv, ni, Nd, Na,
                          hc, node_layer, &u_ref);
    CHECK(rc == PVK_OK, "export_model");
    CHECK(x_cm[0] == 0.0 && x_cm[n-1] > 0.0, "export x");
    CHECK(m_eps[0] > 0.0 && Nc[0] > 0.0 && Nv[0] > 0.0 && hc[0] > 0.0,
          "export positive material params");
    CHECK(isfinite(u_ref) && fabs(u_ref) < 1e3, "export u_ref");
    for (int i = 0; i < n; i++) {
        CHECK(node_layer[i] >= 0 && node_layer[i] < dev.n_layers,
              "export node_layer range");
    }
    printf("export ok: u_ref=%g V, eps[0]=%g F/cm\n", u_ref, m_eps[0]);
    free(x_cm); free(m_eps); free(chis); free(egs); free(Nc); free(Nv);
    free(ni); free(Nd); free(Na); free(hc); free(node_layer);

    /* ABI 7-lite：固定界面 sheet（layer 1/2 之间） */
    rc = pvk_set_iface_sheet(ctx, 1, -1e11);
    CHECK(rc == PVK_OK, "set_iface_sheet");
    rc = pvk_set_iface_sheet(ctx, 99, -1e11);
    CHECK(rc != PVK_OK, "set_iface_sheet must reject bad layer");
    memset(&info, 0, sizeof(info));
    rc = pvk_solve_dc(ctx, &dev, &opt, &bias, &info);
    CHECK(rc == PVK_OK && info.converged, "solve with iface sheet");
    rc = pvk_set_iface_sheet(ctx, 1, 0.0);
    CHECK(rc == PVK_OK, "set_iface_sheet disable");
    printf("iface sheet ok: J=%g mA/cm2\n", info.J_total_mA_cm2);

    /* ABI 7：界面态占据自洽 */
    rc = pvk_set_iface_trap(ctx, 1, 1e10, 0.1, 0, 1e-15, 1e-15, 1.0);
    CHECK(rc == PVK_OK, "set_iface_trap");
    rc = pvk_set_iface_trap(ctx, 99, 1e10, 0.1, 0, 1e-15, 1e-15, 1.0);
    CHECK(rc != PVK_OK, "set_iface_trap must reject bad layer");
    memset(&info, 0, sizeof(info));
    rc = pvk_solve_dc(ctx, &dev, &opt, &bias, &info);
    CHECK(rc == PVK_OK && info.converged, "solve with iface trap");
    rc = pvk_set_iface_trap(ctx, 1, 0.0, 0.0, 0, 1e-15, 1e-15, 1.0);
    CHECK(rc == PVK_OK, "set_iface_trap disable");
    printf("iface trap ok: J=%g mA/cm2\n", info.J_total_mA_cm2);

    /* ABI 7：界面陷阱侧别（1=左侧节点；0=右侧，旧行为） */
    rc = pvk_set_iface_trap_side(ctx, 1, 1e10, 0.1, 0,
                                 1e-15, 1e-15, 1.0, 1);
    CHECK(rc == PVK_OK, "set_iface_trap_side left");
    memset(&info, 0, sizeof(info));
    rc = pvk_solve_dc(ctx, &dev, &opt, &bias, &info);
    CHECK(rc == PVK_OK && info.converged, "solve with iface trap left");
    rc = pvk_set_iface_trap_side(ctx, 1, 1e10, 0.1, 0,
                                 1e-15, 1e-15, 1.0, 2);
    CHECK(rc != PVK_OK, "set_iface_trap_side must reject side");
    rc = pvk_set_iface_trap_side(ctx, 1, 0.0, 0.0, 0,
                                 1e-15, 1e-15, 1.0, 0);
    CHECK(rc == PVK_OK, "set_iface_trap_side disable");
    printf("iface trap side ok: J=%g mA/cm2\n", info.J_total_mA_cm2);

    /* ABI 7：界面态作用模式（0=Q+R, 1=R only, 2=Q only） */
    rc = pvk_set_iface_trap_side(ctx, 1, 1e10, 0.1, 0,
                                 1e-15, 1e-15, 1.0, 1);
    CHECK(rc == PVK_OK, "set_iface_trap_side for mode");
    rc = pvk_set_iface_trap_mode(ctx, 1);
    CHECK(rc == PVK_OK, "set_iface_trap_mode R-only");
    memset(&info, 0, sizeof(info));
    rc = pvk_solve_dc(ctx, &dev, &opt, &bias, &info);
    CHECK(rc == PVK_OK && info.converged, "solve with iface trap R-only");
    rc = pvk_set_iface_trap_mode(ctx, 3);
    CHECK(rc != PVK_OK, "set_iface_trap_mode must reject mode");
    rc = pvk_set_iface_trap_mode(ctx, 0);
    CHECK(rc == PVK_OK, "set_iface_trap_mode reset");
    rc = pvk_set_iface_trap_side(ctx, 1, 0.0, 0.0, 0,
                                 1e-15, 1e-15, 1.0, 0);
    CHECK(rc == PVK_OK, "disable after mode test");
    printf("iface trap mode ok: J=%g mA/cm2\n", info.J_total_mA_cm2);

    /* ABI 7：体陷阱薄层 */
    rc = pvk_set_bulk_trap_slab(ctx, 1, 50.0, 1e17, 0.1, 0,
                                1e-15, 1e-15, 1.0);
    CHECK(rc == PVK_OK, "set_bulk_trap_slab");
    memset(&info, 0, sizeof(info));
    rc = pvk_solve_dc(ctx, &dev, &opt, &bias, &info);
    CHECK(rc == PVK_OK && info.converged, "solve with bulk trap slab");
    rc = pvk_set_bulk_trap_slab(ctx, 1, 0.0, 0.0, 0.0, 0,
                                1e-15, 1e-15, 1.0);
    CHECK(rc == PVK_OK, "set_bulk_trap_slab disable");
    printf("bulk slab ok: J=%g mA/cm2\n", info.J_total_mA_cm2);

    /* ABI 7：体薄层作用模式 */
    rc = pvk_set_bulk_trap_slab(ctx, 1, 50.0, 1e15, 0.1, 0,
                                1e-15, 1e-15, 1.0);
    CHECK(rc == PVK_OK, "bulk slab for mode");
    rc = pvk_set_bulk_trap_slab_mode(ctx, 1);
    CHECK(rc == PVK_OK, "bulk slab mode R-only");
    rc = pvk_set_bulk_trap_slab_mode(ctx, 3);
    CHECK(rc != PVK_OK, "bulk slab mode must reject");
    rc = pvk_set_bulk_trap_slab_mode(ctx, 0);
    CHECK(rc == PVK_OK, "bulk slab mode reset");
    rc = pvk_set_bulk_trap_slab(ctx, 1, 0.0, 0.0, 0.0, 0,
                                1e-15, 1e-15, 1.0);
    CHECK(rc == PVK_OK, "bulk slab disable after mode");
    printf("bulk slab mode ok: J=%g mA/cm2\n", info.J_total_mA_cm2);

    /* 接触模型 setter */
    rc = pvk_set_contact_mode(ctx, 1);
    CHECK(rc == PVK_OK, "set_contact_mode 1");
    rc = pvk_set_contact_mode(ctx, 2);
    CHECK(rc != PVK_OK, "set_contact_mode must reject bad mode");
    rc = pvk_set_contact_mode(ctx, 0);
    CHECK(rc == PVK_OK, "set_contact_mode 0");

    /* destroy */
    pvk_destroy(ctx);
    printf("ALL TESTS PASSED\n");
    return 0;
}
