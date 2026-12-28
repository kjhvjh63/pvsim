/*
 * pvk2d.c — 2D 稳态漂移-扩散原型（M4-4）。
 *
 * 与 perovskite/solvers/fv2d.py 同一离散：
 *   · 有限体积 + Scharfetter–Gummel（Slotboom 变量 Yn=n/ni、Zp=p/ni）；
 *   · 全耦合阻尼 Newton，解析 Jacobian，行均衡 + ILU(0)/BiCGSTAB；
 *   · 顶面局部电极（ψ 钉 + 多子钉 + 少子 Robin SRV）由掩码描述；
 *   · 输运层少子施加局部平衡（Yn·Zp=1）约束。
 *
 * 网格/逐节点参数/掩码由调用方传入，见 pvk2d.h。
 */
#include "pvk2d.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PVK2D_Q   1.602176634e-19
#define PVK2D_KB  1.380649e-23
#define PVK2D_BW  16            /* 每行预分配的最大非零元数 */

typedef struct {
    int    k0, k1;
    double h, area;
    double aE, Cn, Cp;
    double cn, an, bp, ap;
    double Bpd, Bmd, Bpq, Bmq;
} pvk2d_edge;

typedef struct {
    int ngrid;
    double *log_n, *log_p, *log_t;
    double *log_qp, *log_qn;   /* B31/ABI 8：DOS 稳态俘获电荷分量 */
} pvk2d_dos_owned;

struct pvk2d_ctx {
    char err[512];

    int nx, ny, N, n3;
    double Vt, width;
    int iL, iR;

    double *x, *y, *dxw, *dyw, *vol;

    double *eps, *chi, *Eg, *Nc, *Nv, *ni, *u_off;
    double *mun, *mup, *taun, *taup, *brad, *Nd, *Na;
    double *mun0, *mup0;
    unsigned char *conmob_mask;
    int conmob;
    double nref_n, nref_p, alpha_n, alpha_p, mu_max_n, mu_max_p;
    double *psi_neu, *yn_pin, *zp_pin;
    double *p0s, *n0s;
    double top_srv;
    int contact_model;
    double top_srv_xref, top_srv_exp;
    int n_dos;
    pvk2d_dos_owned* dos;
    int* dos_idx;
    double *augn, *augp;       /* ABI 5：逐节点 Auger 系数 cm^6/s */
    int auger;                 /* 0=关闭（默认） */
    int n_trap;                /* ABI 6：单能级陷阱 */
    pvk2d_trap* traps;
    int* trap_idx;
    int trap_charge;
    double trap_scale;         /* 0..1，默认 1；continuation 用 */

    /* ABI 7：可动离子（单一种类；区域 = gen 掩码） */
    int ion_enable;            /* 0=关闭（默认） */
    double ion_z;              /* 电荷数 */
    double ion_D_cm2s;         /* 扩散系数 cm²/s */
    double ion_c0_cm3;         /* 初始浓度 cm^-3 */
    double *ion_c;             /* [N]，掩码外恒 0 */

    /* Phase 2a：初值模式/状态注入（默认 0，opt-in） */
    int init_mode;             /* 0=第 0 列 1D（默认） */
    int poisson_only;          /* 1=载流子冻结的 Poisson 预解（内部用） */
    double *Yn_frz, *Zp_frz;   /* [N] 预解期间冻结的载流子 */

    /* Phase 2b：节点 active 掩码（NULL=全部 active，默认） */
    unsigned char *active;

    /* B26：2D 异质界面 SRV（opt-in，默认 iface_srv_n=0 关闭） */
    int iface_srv_n;
    int iface_srv_row[8];
    double iface_srv_sn[8];
    double iface_srv_sp[8];

    /* B32（ABI 9）：Schottky 接触电流边界（opt-in，默认 sch_mask=NULL 关闭） */
    unsigned char *sch_mask;
    double *sch_psi0, *sch_neq, *sch_peq, *sch_vsn, *sch_vsp;

    /* B33（ABI 10）：UST 局域隧穿率 G_T（opt-in，默认 ust_mask=NULL 关） */
    unsigned char *ust_mask;
    double *ust_bn, *ust_bp;   /* [N] φBn/φBp eV */
    double *ust_arn, *ust_arp; /* [N] ARICHN/ARICHP A/cm²/K² */
    double *ust_mtn, *ust_mtp; /* [N] 有效质量比 m_tun/m0 */
    double ust_scale;          /* 0..1，默认 1（continuation 用） */

    /* B28/B29：带状 LU 直接解（opt-in，默认 0 关）
     * 0=关，1=Krylov 失败后兜底（B28），2=带状优先（B29，banded-first） */
    int banded;

    /* B37（ABI 11）：2D 浮动复合接触（opt-in；fr_n=0 默认关）。
     * fr_idx[fr_n] 浮空节点；fr_nb[fr_n] 少子拉平内侧邻点（-1=不拉平）；
     * fr_mask[N] 1=浮空节点；fr_pos[N] 节点→fr 序号（-1 非浮空）；fr_vj 外层 Vj。 */
    int fr_n;
    int fr_enable;
    int *fr_idx;
    int *fr_nb;
    unsigned char *fr_mask;
    int *fr_pos;
    double fr_vj;
    double fr_R;

    unsigned char *pin_psi, *pin_yn, *pin_zp, *pin_anod;
    unsigned char *slave_n, *slave_p, *surf, *surf_e, *gen;

    double *G;                 /* [N]，可 NULL（暗态） */
    double *psi, *Yn, *Zp;     /* 当前状态 */
    double *psi_bak, *Yn_bak, *Zp_bak;
    int have_state;
    int need_seed;             /* 状态刚由平衡态生成，光照初值尚未预填 */

    pvk2d_edge *ye, *xe;
    int nye, nxe;

    /* 稀疏 Jacobian（固定 CSR 结构） */
    int *rowptr, *col;
    double *val;
    int nnz;

    /* 线性求解工作区 */
    double *srow, *lu, *rhs, *du, *du2;
    int *diagpos;
    double *w1, *w2, *w3, *w4, *w5, *w6;
    double *rtmp, *rbuf;
};

/* ------------------------------------------------------------------ */
/* 工具                                                                */
/* ------------------------------------------------------------------ */

static void pvk2d_seterr(pvk2d_ctx* c, const char* msg) {
    if (!c) return;
    snprintf(c->err, sizeof(c->err), "%s", msg);
}

static void* pvk2d_alloc(size_t n) { return calloc(n ? n : 1, 1); }

static double clampd(double v, double lo, double hi) {
    return v < lo ? lo : (v > hi ? hi : v);
}

/* B(z) = z/(e^z-1)，与 1D 内核同款 expm1 分支 */
static double bern(double z) {
    if (z > 1e-8) {
        if (z > 700.0) return 0.0;
        return z / expm1(z);
    }
    if (z < -1e-8) {
        double w = -z;
        if (w > 700.0) return w;
        return w / (-expm1(-w));
    }
    return 1.0 - 0.5 * z + z * z / 12.0;
}

/* B'(z) = (e^z-1-z e^z)/(e^z-1)^2，与 fv2d._Bp 同分支 */
static double bernp(double z) {
    if (fabs(z) < 1e-4) return -0.5 + z / 6.0;
    if (z > 50.0) return (1.0 - z) * exp(-z);
    if (z < -50.0) return -1.0;
    {
        double ez = exp(z), em1 = expm1(z);
        return (em1 - z * ez) / (em1 * em1);
    }
}

/* ------------------------------------------------------------------ */
/* 网格与参数                                                          */
/* ------------------------------------------------------------------ */

/* B37（ABI 11）：清空浮动复合接触状态（set_mesh/清除/set_float_recomb 前置）。 */
static void pvk2d_fr_clear(pvk2d_ctx* c) {
    if (!c) return;
    free(c->fr_idx); c->fr_idx = NULL;
    free(c->fr_nb); c->fr_nb = NULL;
    free(c->fr_mask); c->fr_mask = NULL;
    free(c->fr_pos); c->fr_pos = NULL;
    c->fr_n = 0;
    c->fr_enable = 0;
    c->fr_vj = 0.0;
    c->fr_R = 0.0;
}

static void pvk2d_free_arrays(pvk2d_ctx* c) {
    if (!c) return;
#define F(p) do { free(p); (p) = NULL; } while (0)
    F(c->x); F(c->y); F(c->dxw); F(c->dyw); F(c->vol);
    F(c->eps); F(c->chi); F(c->Eg); F(c->Nc); F(c->Nv); F(c->ni); F(c->u_off);
    F(c->mun); F(c->mup); F(c->taun); F(c->taup); F(c->brad); F(c->Nd); F(c->Na);
    F(c->mun0); F(c->mup0); F(c->conmob_mask);
    F(c->augn); F(c->augp);
    F(c->traps); F(c->trap_idx);
    F(c->ion_c);
    F(c->Yn_frz); F(c->Zp_frz);
    F(c->active);
    c->iface_srv_n = 0;
    F(c->sch_mask); F(c->sch_psi0); F(c->sch_neq); F(c->sch_peq);
    F(c->sch_vsn); F(c->sch_vsp);
    F(c->ust_mask); F(c->ust_bn); F(c->ust_bp);
    F(c->ust_arn); F(c->ust_arp); F(c->ust_mtn); F(c->ust_mtp);
    c->ust_scale = 1.0;
    pvk2d_fr_clear(c);
    F(c->psi_neu); F(c->yn_pin); F(c->zp_pin); F(c->p0s); F(c->n0s);
    F(c->pin_psi); F(c->pin_yn); F(c->pin_zp); F(c->pin_anod);
    F(c->slave_n); F(c->slave_p); F(c->surf); F(c->surf_e); F(c->gen);
    F(c->G); F(c->psi); F(c->Yn); F(c->Zp);
    F(c->psi_bak); F(c->Yn_bak); F(c->Zp_bak);
    F(c->ye); F(c->xe);
    if (c->dos) {
        for (int k = 0; k < c->n_dos; k++) {
            F(c->dos[k].log_n); F(c->dos[k].log_p); F(c->dos[k].log_t);
            F(c->dos[k].log_qp); F(c->dos[k].log_qn);
        }
        F(c->dos);
    }
    c->n_dos = 0;
    F(c->dos_idx);
    F(c->rowptr); F(c->col); F(c->val);
    F(c->srow); F(c->lu); F(c->diagpos); F(c->rhs); F(c->du); F(c->du2);
    F(c->w1); F(c->w2); F(c->w3); F(c->w4); F(c->w5); F(c->w6);
    F(c->rtmp); F(c->rbuf);
#undef F
}

static int pvk2d_copy_d(pvk2d_ctx* c, double** dst, const double* src, int n) {
    if (!src) { *dst = NULL; return 0; }
    *dst = (double*)pvk2d_alloc(sizeof(double) * (size_t)n);
    if (!*dst) { pvk2d_seterr(c, "out of memory"); return -1; }
    memcpy(*dst, src, sizeof(double) * (size_t)n);
    return 0;
}

static int pvk2d_copy_b(pvk2d_ctx* c, unsigned char** dst,
                        const unsigned char* src, int n) {
    if (!src) { *dst = NULL; return 0; }
    *dst = (unsigned char*)pvk2d_alloc((size_t)n);
    if (!*dst) { pvk2d_seterr(c, "out of memory"); return -1; }
    memcpy(*dst, src, (size_t)n);
    return 0;
}

/* 离子剖面重置：掩码内 c0，掩码外 0（未开启时全 0）。 */
static void pvk2d_ion_reset_profile(pvk2d_ctx* c) {
    int i;
    if (!c || !c->ion_c) return;
    memset(c->ion_c, 0, sizeof(double) * (size_t)c->N);
    if (!c->ion_enable || !c->gen) return;
    for (i = 0; i < c->N; ++i)
        if (c->gen[i]) c->ion_c[i] = c->ion_c0_cm3;
}

static int pvk2d_build_pattern(pvk2d_ctx* c) {
    int N = c->N, n3 = c->n3;
    int *cnt = (int*)pvk2d_alloc(sizeof(int) * (size_t)n3);
    int *tmp = (int*)pvk2d_alloc(sizeof(int) * (size_t)n3 * PVK2D_BW);
    int i, j, e, total = 0;
    if (!cnt || !tmp) { free(cnt); free(tmp); return -1; }

#define PAD(row, col) do {                                                   \
        int r_ = (row), c_ = (col);                                          \
        int* tc_ = tmp + (size_t)PVK2D_BW * r_;                              \
        int k_;                                                              \
        for (k_ = 0; k_ < cnt[r_]; ++k_) if (tc_[k_] == c_) break;           \
        if (k_ == cnt[r_] && cnt[r_] < PVK2D_BW) tc_[cnt[r_]++] = c_;        \
    } while (0)

    for (i = 0; i < N; ++i) {
        PAD(i, i);                 PAD(i, N + i);          PAD(i, 2 * N + i);
        PAD(N + i, N + i);         PAD(N + i, 2 * N + i);
        PAD(2 * N + i, 2 * N + i); PAD(2 * N + i, N + i);
    }
    for (e = 0; e < c->nye; ++e) {
        int k0 = c->ye[e].k0, k1 = c->ye[e].k1;
        PAD(k0, k0); PAD(k0, k1); PAD(k1, k0); PAD(k1, k1);
        PAD(N + k0, N + k0); PAD(N + k0, N + k1);
        PAD(N + k1, N + k0); PAD(N + k1, N + k1);
        PAD(N + k0, k0); PAD(N + k0, k1); PAD(N + k1, k0); PAD(N + k1, k1);
        PAD(2 * N + k0, 2 * N + k0); PAD(2 * N + k0, 2 * N + k1);
        PAD(2 * N + k1, 2 * N + k0); PAD(2 * N + k1, 2 * N + k1);
        PAD(2 * N + k0, k0); PAD(2 * N + k0, k1); PAD(2 * N + k1, k0); PAD(2 * N + k1, k1);
    }
    for (e = 0; e < c->nxe; ++e) {
        int k0 = c->xe[e].k0, k1 = c->xe[e].k1;
        PAD(k0, k0); PAD(k0, k1); PAD(k1, k0); PAD(k1, k1);
        PAD(N + k0, N + k0); PAD(N + k0, N + k1);
        PAD(N + k1, N + k0); PAD(N + k1, N + k1);
        PAD(N + k0, k0); PAD(N + k0, k1); PAD(N + k1, k0); PAD(N + k1, k1);
        PAD(2 * N + k0, 2 * N + k0); PAD(2 * N + k0, 2 * N + k1);
        PAD(2 * N + k1, 2 * N + k0); PAD(2 * N + k1, 2 * N + k1);
        PAD(2 * N + k0, k0); PAD(2 * N + k0, k1); PAD(2 * N + k1, k0); PAD(2 * N + k1, k1);
    }
#undef PAD

    c->rowptr = (int*)pvk2d_alloc(sizeof(int) * (size_t)(n3 + 1));
    if (!c->rowptr) { free(cnt); free(tmp); return -1; }
    for (i = 0; i < n3; ++i) { c->rowptr[i] = total; total += cnt[i]; }
    c->rowptr[n3] = total;
    c->nnz = total;
    c->col = (int*)pvk2d_alloc(sizeof(int) * (size_t)total);
    c->val = (double*)pvk2d_alloc(sizeof(double) * (size_t)total);
    if (!c->col || !c->val) { free(cnt); free(tmp); return -1; }
    for (i = 0; i < n3; ++i) {
        int* tc = tmp + (size_t)PVK2D_BW * i;
        int base = c->rowptr[i], m = cnt[i];
        for (j = 1; j < m; ++j) {              /* 插入排序，保证列升序 */
            int key = tc[j], q = j - 1;
            while (q >= 0 && tc[q] > key) { tc[q + 1] = tc[q]; --q; }
            tc[q + 1] = key;
        }
        for (j = 0; j < m; ++j) c->col[base + j] = tc[j];
    }
    free(cnt);
    free(tmp);
    return 0;
}

int pvk2d_set_mesh(pvk2d_ctx* c, const pvk2d_mesh* m) {
    int nx, ny, N, i, j, e;
    if (!c || !m) return PVK_EINVAL;
    if (m->nx < 2 || m->ny < 2) { pvk2d_seterr(c, "nx/ny must be >= 2"); return PVK_EINVAL; }
    pvk2d_free_arrays(c);

    nx = m->nx; ny = m->ny; N = nx * ny;
    c->nx = nx; c->ny = ny; c->N = N; c->n3 = 3 * N;
    c->Vt = PVK2D_KB * (m->T_K > 0 ? m->T_K : 300.0) / PVK2D_Q;
    c->width = m->width_cm > 0 ? m->width_cm : 1.0;
    c->iL = m->iL; c->iR = m->iR;
    c->top_srv = m->top_srv;
    c->contact_model = m->contact_model;
    c->top_srv_xref = m->top_srv_xref;
    c->top_srv_exp = m->top_srv_exp;

    if (pvk2d_copy_d(c, &c->x, m->x_cm, nx) ||
        pvk2d_copy_d(c, &c->y, m->y_cm, ny) ||
        pvk2d_copy_d(c, &c->dxw, m->dxw, nx) ||
        pvk2d_copy_d(c, &c->eps, m->eps, N) ||
        pvk2d_copy_d(c, &c->chi, m->chi, N) ||
        pvk2d_copy_d(c, &c->Eg, m->Eg, N) ||
        pvk2d_copy_d(c, &c->Nc, m->Nc, N) ||
        pvk2d_copy_d(c, &c->Nv, m->Nv, N) ||
        pvk2d_copy_d(c, &c->ni, m->ni, N) ||
        pvk2d_copy_d(c, &c->u_off, m->u_off, N) ||
        pvk2d_copy_d(c, &c->mun, m->mun, N) ||
        pvk2d_copy_d(c, &c->mup, m->mup, N) ||
        pvk2d_copy_d(c, &c->taun, m->taun, N) ||
        pvk2d_copy_d(c, &c->taup, m->taup, N) ||
        pvk2d_copy_d(c, &c->brad, m->brad, N) ||
        pvk2d_copy_d(c, &c->Nd, m->Nd, N) ||
        pvk2d_copy_d(c, &c->Na, m->Na, N) ||
        pvk2d_copy_d(c, &c->vol, m->vol, N) ||
        pvk2d_copy_d(c, &c->psi_neu, m->psi_neu, N) ||
        pvk2d_copy_d(c, &c->yn_pin, m->yn_pin, N) ||
        pvk2d_copy_d(c, &c->zp_pin, m->zp_pin, N) ||
        pvk2d_copy_d(c, &c->p0s, m->p0s, N) ||
        pvk2d_copy_d(c, &c->n0s, m->n0s, N) ||
        pvk2d_copy_b(c, &c->pin_psi, m->pin_psi, N) ||
        pvk2d_copy_b(c, &c->pin_yn, m->pin_yn, N) ||
        pvk2d_copy_b(c, &c->pin_zp, m->pin_zp, N) ||
        pvk2d_copy_b(c, &c->pin_anod, m->pin_anod, N) ||
        pvk2d_copy_b(c, &c->slave_n, m->slave_n, N) ||
        pvk2d_copy_b(c, &c->slave_p, m->slave_p, N) ||
        pvk2d_copy_b(c, &c->surf, m->surf, N) ||
        pvk2d_copy_b(c, &c->surf_e, m->surf_e, N) ||
        pvk2d_copy_b(c, &c->gen, m->gen, N) ||
        pvk2d_copy_d(c, &c->augn, m->augn, N) ||
        pvk2d_copy_d(c, &c->augp, m->augp, N))
        return PVK_EMEM;
    c->auger = (m->auger && c->augn && c->augp) ? 1 : 0;

    c->n_trap = (m->n_trap > 0 && m->traps) ? m->n_trap : 0;
    if (c->n_trap > 0) {
        c->traps = (pvk2d_trap*)pvk2d_alloc(
            sizeof(pvk2d_trap) * (size_t)c->n_trap);
        if (!c->traps) return PVK_EMEM;
        memcpy(c->traps, m->traps,
               sizeof(pvk2d_trap) * (size_t)c->n_trap);
        if (m->trap_idx) {
            c->trap_idx = (int*)pvk2d_alloc(sizeof(int) * (size_t)N);
            if (!c->trap_idx) return PVK_EMEM;
            memcpy(c->trap_idx, m->trap_idx, sizeof(int) * (size_t)N);
        }
    }
    c->trap_charge = (m->trap_charge && c->traps && c->trap_idx) ? 1 : 0;

    c->n_dos = m->n_dos > 0 ? m->n_dos : 0;
    if (c->n_dos > 0 && m->dos_idx) {
        c->dos_idx = (int*)pvk2d_alloc(sizeof(int) * (size_t)N);
        if (!c->dos_idx) return PVK_EMEM;
        memcpy(c->dos_idx, m->dos_idx, sizeof(int) * (size_t)N);
    }
    if (c->n_dos > 0 && m->dos_tables) {
        c->dos = (pvk2d_dos_owned*)pvk2d_alloc(
            sizeof(pvk2d_dos_owned) * (size_t)c->n_dos);
        if (!c->dos) return PVK_EMEM;
        memset(c->dos, 0, sizeof(pvk2d_dos_owned) * (size_t)c->n_dos);
        for (int k = 0; k < c->n_dos; k++) {
            const pvk2d_dos_table* t = &m->dos_tables[k];
            int ng = t->ngrid;
            if (ng < 2 || !t->log_n || !t->log_p || !t->log_t) continue;
            c->dos[k].ngrid = ng;
            c->dos[k].log_n = (double*)pvk2d_alloc(sizeof(double) * (size_t)ng);
            c->dos[k].log_p = (double*)pvk2d_alloc(sizeof(double) * (size_t)ng);
            c->dos[k].log_t = (double*)pvk2d_alloc(
                sizeof(double) * (size_t)ng * (size_t)ng);
            if (!c->dos[k].log_n || !c->dos[k].log_p || !c->dos[k].log_t)
                return PVK_EMEM;
            memcpy(c->dos[k].log_n, t->log_n, sizeof(double) * (size_t)ng);
            memcpy(c->dos[k].log_p, t->log_p, sizeof(double) * (size_t)ng);
            memcpy(c->dos[k].log_t, t->log_t,
                   sizeof(double) * (size_t)ng * (size_t)ng);
            if (t->log_qp && t->log_qn) {
                c->dos[k].log_qp = (double*)pvk2d_alloc(
                    sizeof(double) * (size_t)ng * (size_t)ng);
                c->dos[k].log_qn = (double*)pvk2d_alloc(
                    sizeof(double) * (size_t)ng * (size_t)ng);
                if (!c->dos[k].log_qp || !c->dos[k].log_qn)
                    return PVK_EMEM;
                memcpy(c->dos[k].log_qp, t->log_qp,
                       sizeof(double) * (size_t)ng * (size_t)ng);
                memcpy(c->dos[k].log_qn, t->log_qn,
                       sizeof(double) * (size_t)ng * (size_t)ng);
            }
        }
    }
    c->mun0 = (double*)pvk2d_alloc(sizeof(double) * (size_t)N);
    c->mup0 = (double*)pvk2d_alloc(sizeof(double) * (size_t)N);
    c->conmob_mask = (unsigned char*)pvk2d_alloc((size_t)N);
    if (!c->mun0 || !c->mup0 || !c->conmob_mask) return PVK_EMEM;
    memcpy(c->mun0, c->mun, sizeof(double) * (size_t)N);
    memcpy(c->mup0, c->mup, sizeof(double) * (size_t)N);
    memset(c->conmob_mask, 0, (size_t)N);
    c->conmob = 0;

    /* 深度控制体高度 */
    c->dyw = (double*)pvk2d_alloc(sizeof(double) * (size_t)ny);
    if (!c->dyw) return PVK_EMEM;
    c->dyw[0] = 0.5 * (c->y[1] - c->y[0]);
    c->dyw[ny - 1] = 0.5 * (c->y[ny - 1] - c->y[ny - 2]);
    for (j = 1; j < ny - 1; ++j)
        c->dyw[j] = 0.5 * (c->y[j + 1] - c->y[j - 1]);

    /* 边表 */
    c->nye = (ny - 1) * nx;
    c->nxe = ny * (nx - 1);
    c->ye = (pvk2d_edge*)pvk2d_alloc(sizeof(pvk2d_edge) * (size_t)(c->nye ? c->nye : 1));
    c->xe = (pvk2d_edge*)pvk2d_alloc(sizeof(pvk2d_edge) * (size_t)(c->nxe ? c->nxe : 1));
    if (!c->ye || !c->xe) return PVK_EMEM;
    e = 0;
    for (j = 0; j < ny - 1; ++j) {
        double h = c->y[j + 1] - c->y[j];
        for (i = 0; i < nx; ++i) {
            c->ye[e].k0 = j * nx + i;
            c->ye[e].k1 = (j + 1) * nx + i;
            c->ye[e].h = h;
            c->ye[e].area = c->dxw[i];
            ++e;
        }
    }
    e = 0;
    for (j = 0; j < ny; ++j) {
        for (i = 0; i < nx - 1; ++i) {
            c->xe[e].k0 = j * nx + i;
            c->xe[e].k1 = j * nx + i + 1;
            c->xe[e].h = c->x[i + 1] - c->x[i];
            c->xe[e].area = c->dyw[j];
            ++e;
        }
    }

    /* 状态与工作区 */
    c->psi = (double*)pvk2d_alloc(sizeof(double) * (size_t)N);
    c->Yn = (double*)pvk2d_alloc(sizeof(double) * (size_t)N);
    c->Zp = (double*)pvk2d_alloc(sizeof(double) * (size_t)N);
    c->psi_bak = (double*)pvk2d_alloc(sizeof(double) * (size_t)N);
    c->Yn_bak = (double*)pvk2d_alloc(sizeof(double) * (size_t)N);
    c->Zp_bak = (double*)pvk2d_alloc(sizeof(double) * (size_t)N);
    c->G = (double*)pvk2d_alloc(sizeof(double) * (size_t)N);
    c->ion_c = (double*)pvk2d_alloc(sizeof(double) * (size_t)N);
    c->Yn_frz = (double*)pvk2d_alloc(sizeof(double) * (size_t)N);
    c->Zp_frz = (double*)pvk2d_alloc(sizeof(double) * (size_t)N);
    c->poisson_only = 0;
    c->srow = (double*)pvk2d_alloc(sizeof(double) * (size_t)(3 * N));
    c->rhs = (double*)pvk2d_alloc(sizeof(double) * (size_t)(3 * N));
    c->du = (double*)pvk2d_alloc(sizeof(double) * (size_t)(3 * N));
    c->du2 = (double*)pvk2d_alloc(sizeof(double) * (size_t)(3 * N));
    c->rtmp = (double*)pvk2d_alloc(sizeof(double) * (size_t)(3 * N));
    c->rbuf = (double*)pvk2d_alloc(sizeof(double) * (size_t)(3 * N));
    c->w1 = (double*)pvk2d_alloc(sizeof(double) * (size_t)(3 * N));
    c->w2 = (double*)pvk2d_alloc(sizeof(double) * (size_t)(3 * N));
    c->w3 = (double*)pvk2d_alloc(sizeof(double) * (size_t)(3 * N));
    c->w4 = (double*)pvk2d_alloc(sizeof(double) * (size_t)(3 * N));
    c->w5 = (double*)pvk2d_alloc(sizeof(double) * (size_t)(3 * N));
    c->w6 = (double*)pvk2d_alloc(sizeof(double) * (size_t)(3 * N));
    if (!c->psi || !c->Yn || !c->Zp || !c->psi_bak || !c->Yn_bak || !c->Zp_bak ||
        !c->G || !c->ion_c || !c->Yn_frz || !c->Zp_frz ||
        !c->srow || !c->rhs || !c->du || !c->du2 || !c->rtmp || !c->rbuf ||
        !c->w1 || !c->w2 || !c->w3 || !c->w4 || !c->w5 || !c->w6)
        return PVK_EMEM;

    pvk2d_ion_reset_profile(c);

    if (pvk2d_build_pattern(c) != 0) return PVK_EMEM;

    c->lu = (double*)pvk2d_alloc(sizeof(double) * (size_t)c->nnz);
    c->diagpos = (int*)pvk2d_alloc(sizeof(int) * (size_t)(3 * N));
    if (!c->lu || !c->diagpos) return PVK_EMEM;
    {
        int r, p;
        for (r = 0; r < 3 * N; ++r) {
            int found = -1;
            for (p = c->rowptr[r]; p < c->rowptr[r + 1]; ++p)
                if (c->col[p] == r) { found = p; break; }
            if (found < 0) { pvk2d_seterr(c, "pattern missing diagonal"); return PVK_EAPI; }
            c->diagpos[r] = found;
        }
    }

    c->have_state = 0;
    c->need_seed = 0;
    return PVK_OK;
}

int pvk2d_set_generation(pvk2d_ctx* c, const double* G) {
    if (!c || !c->G) return PVK_EINVAL;
    if (!G) { memset(c->G, 0, sizeof(double) * (size_t)c->N); return PVK_OK; }
    memcpy(c->G, G, sizeof(double) * (size_t)c->N);
    return PVK_OK;
}

int pvk2d_set_conmob(pvk2d_ctx* c, const unsigned char* mask,
                     double nref_n_cm3, double nref_p_cm3,
                     double alpha_n, double alpha_p,
                     double mu_max_n_cm2Vs, double mu_max_p_cm2Vs) {
    if (!c || !c->conmob_mask) return PVK_EINVAL;
    if (!mask) {
        c->conmob = 0;
        memset(c->conmob_mask, 0, (size_t)c->N);
        return PVK_OK;
    }
    memcpy(c->conmob_mask, mask, (size_t)c->N);
    c->conmob = 1;
    c->nref_n = nref_n_cm3 > 0 ? nref_n_cm3 : 3e17;
    c->nref_p = nref_p_cm3 > 0 ? nref_p_cm3 : 3e17;
    c->alpha_n = alpha_n > 0 ? alpha_n : 1.0;
    c->alpha_p = alpha_p > 0 ? alpha_p : 1.0;
    c->mu_max_n = mu_max_n_cm2Vs > 0 ? mu_max_n_cm2Vs : 50.0;
    c->mu_max_p = mu_max_p_cm2Vs > 0 ? mu_max_p_cm2Vs : 50.0;
    return PVK_OK;
}

/* ------------------------------------------------------------------ */
/* 边系数                                                              */
/* ------------------------------------------------------------------ */

static void pvk2d_edge_coeff(pvk2d_ctx* c, pvk2d_edge* e, const double* psi) {
    int k0 = e->k0, k1 = e->k1;
    double Vt = c->Vt;
    double Wn0 = psi[k0] + c->chi[k0] + Vt * log(c->Nc[k0]);
    double Wn1 = psi[k1] + c->chi[k1] + Vt * log(c->Nc[k1]);
    double Wp0 = psi[k0] + c->chi[k0] + c->Eg[k0] - Vt * log(c->Nv[k0]);
    double Wp1 = psi[k1] + c->chi[k1] + c->Eg[k1] - Vt * log(c->Nv[k1]);
    double dn = (Wn1 - Wn0) / Vt;
    double dp = (Wp1 - Wp0) / Vt;
    double eps_e = 0.5 * (c->eps[k0] + c->eps[k1]);
    double mun_e = 0.5 * (c->mun[k0] + c->mun[k1]);
    double mup_e = 0.5 * (c->mup[k0] + c->mup[k1]);
    e->aE = eps_e * e->area / e->h;
    e->Cn = PVK2D_Q * mun_e * Vt / e->h * e->area;
    e->Cp = PVK2D_Q * mup_e * Vt / e->h * e->area;
    e->cn = e->Cn * bern(dn) * c->ni[k1];
    e->an = e->Cn * bern(-dn) * c->ni[k0];
    e->bp = e->Cp * bern(dp) * c->ni[k0];
    e->ap = e->Cp * bern(-dp) * c->ni[k1];
    e->Bpd = bernp(dn);
    e->Bmd = bernp(-dn);
    e->Bpq = bernp(dp);
    e->Bmq = bernp(-dp);
}

static void pvk2d_compute_edges(pvk2d_ctx* c, const double* psi) {
    int e;
    for (e = 0; e < c->nye; ++e) pvk2d_edge_coeff(c, &c->ye[e], psi);
    for (e = 0; e < c->nxe; ++e) pvk2d_edge_coeff(c, &c->xe[e], psi);
}

/* ------------------------------------------------------------------ */
/* Jacobian 累加                                                       */
/* ------------------------------------------------------------------ */

static void jadd(pvk2d_ctx* c, int row, int col, double v) {
    int p;
    for (p = c->rowptr[row]; p < c->rowptr[row + 1]; ++p) {
        if (c->col[p] == col) { c->val[p] += v; return; }
    }
    if (getenv("PVK2D_DEBUG"))
        fprintf(stderr, "[pvk2d] jadd miss row=%d col=%d\n", row, col);
}

/* 行是否是约束行（钉扎/局部平衡/inactive），正常物理项不再进入 */
static int row_is_cons(const pvk2d_ctx* c, int blk, int i) {
    int sch = (c->sch_mask && c->sch_mask[i]) ? 1 : 0;
    (void)blk;
    if (c->active && !c->active[i]) return 1;   /* Phase 2b */
    if (c->fr_mask && c->fr_mask[i]) return 1;   /* B37：浮空复合接触节点三行均约束 */
    if (blk == 0) return (c->pin_psi && c->pin_psi[i]) || sch;
    if (c->poisson_only) return 1;   /* Phase 2a：载流子行全部冻结 */
    if (sch) return 0;               /* B32：Schottky 节点 Yn/Zp 走电流 BC */
    if (blk == 1) return (c->pin_yn && c->pin_yn[i]) || (c->slave_n && c->slave_n[i]);
    return (c->pin_zp && c->pin_zp[i]) || (c->slave_p && c->slave_p[i]);
}

static double pvk2d_dos_T(const pvk2d_ctx* c, int i, double n, double p) {
    int di = c->dos_idx ? c->dos_idx[i] : -1;
    if (!c->dos || di < 0 || di >= c->n_dos) return 0.0;
    const pvk2d_dos_owned* t = &c->dos[di];
    if (t->ngrid < 2 || !t->log_n || !t->log_p || !t->log_t) return 0.0;
    double ln = log10(fmax(n, 1e-300));
    double lp = log10(fmax(p, 1e-300));
    if (ln < t->log_n[0]) ln = t->log_n[0];
    if (ln > t->log_n[t->ngrid - 1]) ln = t->log_n[t->ngrid - 1];
    if (lp < t->log_p[0]) lp = t->log_p[0];
    if (lp > t->log_p[t->ngrid - 1]) lp = t->log_p[t->ngrid - 1];
    int i0 = 0, i1 = t->ngrid - 1;
    while (i1 - i0 > 1) {
        int im = (i0 + i1) / 2;
        if (t->log_n[im] <= ln) i0 = im; else i1 = im;
    }
    int j0 = 0, j1 = t->ngrid - 1;
    while (j1 - j0 > 1) {
        int jm = (j0 + j1) / 2;
        if (t->log_p[jm] <= lp) j0 = jm; else j1 = jm;
    }
    double tx = (ln - t->log_n[i0]) / (t->log_n[i1] - t->log_n[i0]);
    double ty = (lp - t->log_p[j0]) / (t->log_p[j1] - t->log_p[j0]);
    double z = ((1-tx)*(1-ty)*t->log_t[i0*t->ngrid+j0]
                + tx*(1-ty)*t->log_t[i1*t->ngrid+j0]
                + (1-tx)*ty*t->log_t[i0*t->ngrid+j1]
                + tx*ty*t->log_t[i1*t->ngrid+j1]);
    if (!isfinite(z) || z < -300.0) return 0.0;
    if (z > 300.0) z = 300.0;
    return pow(10.0, z);
}

/* B31/ABI 8：缺陷 DOS 稳态俘获电荷 Q/q = 10^log_qp − 10^log_qn（cm^-3，
 * 正值=正电荷），与 pvk2d_dos_T 同网格双线性插值；指针缺失返回 0.0。 */
static double pvk2d_dos_q(const pvk2d_ctx* c, int i, double n, double p) {
    int di = c->dos_idx ? c->dos_idx[i] : -1;
    if (!c->dos || di < 0 || di >= c->n_dos) return 0.0;
    const pvk2d_dos_owned* t = &c->dos[di];
    if (t->ngrid < 2 || !t->log_n || !t->log_p ||
        !t->log_qp || !t->log_qn) return 0.0;
    double ln = log10(fmax(n, 1e-300));
    double lp = log10(fmax(p, 1e-300));
    if (ln < t->log_n[0]) ln = t->log_n[0];
    if (ln > t->log_n[t->ngrid - 1]) ln = t->log_n[t->ngrid - 1];
    if (lp < t->log_p[0]) lp = t->log_p[0];
    if (lp > t->log_p[t->ngrid - 1]) lp = t->log_p[t->ngrid - 1];
    int i0 = 0, i1 = t->ngrid - 1;
    while (i1 - i0 > 1) {
        int im = (i0 + i1) / 2;
        if (t->log_n[im] <= ln) i0 = im; else i1 = im;
    }
    int j0 = 0, j1 = t->ngrid - 1;
    while (j1 - j0 > 1) {
        int jm = (j0 + j1) / 2;
        if (t->log_p[jm] <= lp) j0 = jm; else j1 = jm;
    }
    double tx = (ln - t->log_n[i0]) / (t->log_n[i1] - t->log_n[i0]);
    double ty = (lp - t->log_p[j0]) / (t->log_p[j1] - t->log_p[j0]);
    int ng = t->ngrid;
    double zp = ((1-tx)*(1-ty)*t->log_qp[i0*ng+j0]
                 + tx*(1-ty)*t->log_qp[i1*ng+j0]
                 + (1-tx)*ty*t->log_qp[i0*ng+j1]
                 + tx*ty*t->log_qp[i1*ng+j1]);
    double zn = ((1-tx)*(1-ty)*t->log_qn[i0*ng+j0]
                 + tx*(1-ty)*t->log_qn[i1*ng+j0]
                 + (1-tx)*ty*t->log_qn[i0*ng+j1]
                 + tx*ty*t->log_qn[i1*ng+j1]);
    if (!isfinite(zp)) zp = -300.0;
    if (!isfinite(zn)) zn = -300.0;
    if (zp < -300.0) zp = -300.0;
    if (zp > 300.0) zp = 300.0;
    if (zn < -300.0) zn = -300.0;
    if (zn > 300.0) zn = 300.0;
    double q = pow(10.0, zp) - pow(10.0, zn);
    return isfinite(q) ? q : 0.0;
}

/* 单能级陷阱：返回复合率 R（cm^-3 s^-1）与电荷密度 Q（cm^-3，已除 q）。
 * Q 对 acceptor 为负（电子占据），对 donor 为正（空穴占据/空态）。
 * 占据与发射率按 Atlas 式（atlas_users1.pdf §3，Eq. 3-65…3-70）。 */
static void pvk2d_trap_eval(const pvk2d_ctx* c, int i, double n, double p,
                            double* Rout, double* Qout) {
    int ti = (c->trap_charge && c->trap_idx) ? c->trap_idx[i] : -1;
    *Rout = 0.0;
    *Qout = 0.0;
    if (!c->traps || ti < 0 || ti >= c->n_trap) return;
    const pvk2d_trap* t = &c->traps[ti];
    double Nt = t->Nt;
    double Eg = c->Eg[i], Nc = c->Nc[i], Nv = c->Nv[i], ni = c->ni[i];
    double Vt = c->Vt;
    if (!(Nt > 0.0) || !isfinite(Nt) || !(Eg > 0.0) ||
        !(Nc > 0.0) || !(Nv > 0.0) || !(ni > 0.0) || !(Vt > 0.0))
        return;
    double Ei = 0.5 * Eg + 0.5 * Vt * log(Nv / Nc);
    double Et = clampd(t->Et, 1e-6, Eg - 1e-6);
    double dg = (t->degen > 0.0 && isfinite(t->degen)) ? t->degen : 1.0;
    double sn = (t->sig_n > 0.0 && isfinite(t->sig_n)) ? t->sig_n : 1e-15;
    double sp = (t->sig_p > 0.0 && isfinite(t->sig_p)) ? t->sig_p : 1e-15;
    const double vth = 1.0e7;              /* cm/s，与 1D 内核同口径 */
    double e1 = exp(clampd((Et - Ei) / Vt, -700.0, 700.0));
    double e2 = exp(clampd((Ei - Et) / Vt, -700.0, 700.0));
    double enA = dg * vth * sn * ni * e1;
    double epA = vth * sp * ni * e2 / dg;
    double enD = vth * sn * ni * e1 / dg;
    double epD = dg * vth * sp * ni * e2;
    double cn = vth * sn * n;
    double cp = vth * sp * p;
    double denA = cn + cp + enA + epA;
    double denD = cn + cp + enD + epD;
    double FA = (denA > 1e-300) ? (cn + epA) / denA : 0.0;
    double FD = (denD > 1e-300) ? (cp + enD) / denD : 0.0;
    if (t->kind == 0) {                    /* acceptor */
        double R = Nt * (cn * (1.0 - FA) - enA * FA);
        double Q = -Nt * FA;
        *Rout = (isfinite(R) && R > 0.0) ? R : 0.0;
        *Qout = isfinite(Q) ? Q : 0.0;
    } else {                               /* donor */
        double R = Nt * (cn * FD - enD * (1.0 - FD));
        double Q = Nt * FD;
        *Rout = (isfinite(R) && R > 0.0) ? R : 0.0;
        *Qout = isfinite(Q) ? Q : 0.0;
    }
    if (c->trap_scale != 1.0) {
        *Rout *= c->trap_scale;
        *Qout *= c->trap_scale;
    }
}

/* B33（ABI 10）：UST 单节点 G_T 求值（Atlas Eq 3-185/187，opt-in）。
 * 平台 ψ 约定：Ec=−(ψ+χ) eV、Ev=Ec−Eg、EFM=−V；局部电场 E=−∇ψ（V/cm，
 * 中心差分/边界单边）。仅对 mask 节点调用。
 * 分支（Atlas：每节点只对一种载流子生效）：阳极位于网格底部，外法向 +y，
 * E_n = E_y = −∂ψ/∂y；E_n<0 → 空穴分支，否则电子分支。
 * 电子：ΔE = Ec − (EFM + φBn)，log 用 n/Nc 与 exp(−(Ec−EFM)/kT)；
 * 空穴：ΔE = Ev − (EFM − φBp)，log 用 p/Nv 与 exp(−(EFM−Ev)/kT)。
 * ΔE≤0 钳位 χ=1；χ<1e-300 或指数>700 截断为 0；log 参数 >0（1+非负）。 */
static void pvk2d_ust_eval_loc(const pvk2d_ctx* c, double V, int i,
                               double psi0, double psi_xm, double psi_xp,
                               double psi_ym, double psi_yp,
                               int has_xm, int has_xp, int has_ym, int has_yp,
                               double n, double p,
                               double* GTe, double* GTp,
                               double* dGedn, double* dGpdp) {
    int r = i / c->nx;
    double Vt = c->Vt, T = Vt * PVK2D_Q / PVK2D_KB;
    double dpx, dpy, Ex, Ey, E;
    int hole;
    double efm, dE, d_ef, ndos, cconc, mstar, arich, barrier;
    double chi_t, pref, arg, den, num, lg, G;

    *GTe = 0.0; *GTp = 0.0;
    if (dGedn) *dGedn = 0.0;
    if (dGpdp) *dGpdp = 0.0;

    /* 场差分：邻点 inactive（电极/绝缘体）时退化为对侧单边差分（B33b：
     * 界面行原中心差分跨到 inactive 行 ψ_neu 导致 E_y 反号→电子分支伪率） */
    if (has_xm && has_xp)
        dpx = (psi_xp - psi_xm) / (c->x[(i % c->nx) + 1] - c->x[(i % c->nx) - 1]);
    else if (has_xp)
        dpx = (psi_xp - psi0) / (c->x[(i % c->nx) + 1] - c->x[i % c->nx]);
    else if (has_xm)
        dpx = (psi0 - psi_xm) / (c->x[i % c->nx] - c->x[(i % c->nx) - 1]);
    else dpx = 0.0;
    if (has_ym && has_yp)
        dpy = (psi_yp - psi_ym) / (c->y[r + 1] - c->y[r - 1]);
    else if (has_yp)
        dpy = (psi_yp - psi0) / (c->y[r + 1] - c->y[r]);
    else if (has_ym)
        dpy = (psi0 - psi_ym) / (c->y[r] - c->y[r - 1]);
    else dpy = 0.0;
    Ex = -dpx; Ey = -dpy;
    E = sqrt(Ex * Ex + Ey * Ey);
    if (!(E > 0.0) || !isfinite(E)) return;

    hole = (Ey < 0.0);
    efm = -V;
    if (hole) {
        double Ev = -(psi0 + c->chi[i]) - c->Eg[i];
        d_ef = efm - Ev;
        barrier = c->ust_bp[i];
        ndos = c->Nv[i];
        cconc = p;
        mstar = c->ust_mtp[i];
        arich = c->ust_arp[i];
    } else {
        double Ec = -(psi0 + c->chi[i]);
        d_ef = Ec - efm;
        barrier = c->ust_bn[i];
        ndos = c->Nc[i];
        cconc = n;
        mstar = c->ust_mtn[i];
        arich = c->ust_arn[i];
    }
    /* ΔE：空穴 Ev−(EFM−φBp) = φBp − (EFM−Ev)；电子 Ec−(EFM+φBn) = (Ec−EFM) − φBn */
    dE = hole ? (barrier - d_ef) : (d_ef - barrier);
    if (dE < 0.0) dE = 0.0;
    if (dE > 0.0) {
        double ex = 6.83e7 * sqrt(mstar) * dE * sqrt(dE) / E;
        if (ex > 700.0) return;
        chi_t = exp(-ex);
    } else chi_t = 1.0;
    if (chi_t < 1e-300) return;
    pref = arich * T * E / PVK2D_KB;
    arg = -d_ef / Vt;
    if (arg > 700.0) den = 1.0 + exp(700.0);
    else if (arg < -700.0) den = 1.0;
    else den = 1.0 + exp(arg);
    num = 1.0 + cconc / ndos;
    if (!(num > 0.0) || !(den > 0.0)) return;
    lg = log(num / den);
    G = pref * chi_t * lg;
    if (!isfinite(G)) return;
    if (hole) *GTp = G; else *GTe = G;
    /* 浓度导数解析式：∂lg/∂c = 1/(Ndos+c)（与 FD 等价，避免 1+c/N 抵消） */
    if (hole) {
        if (dGpdp) *dGpdp = pref * chi_t / (ndos + cconc);
    } else {
        if (dGedn) *dGedn = pref * chi_t / (ndos + cconc);
    }
}

static void pvk2d_ust_eval(const pvk2d_ctx* c, double V, int i,
                           const double* psi, double n, double p,
                           double* GTe, double* GTp,
                           double* dGedn, double* dGpdp) {
    int nx = c->nx, ny = c->ny, r = i / nx, col = i % nx;
    double psi0 = psi[i];
    int has_xm = (col > 0) && (!c->active || c->active[i - 1]);
    int has_xp = (col < nx - 1) && (!c->active || c->active[i + 1]);
    int has_ym = (r > 0) && (!c->active || c->active[i - nx]);
    int has_yp = (r < ny - 1) && (!c->active || c->active[i + nx]);
    double psi_xm = has_xm ? psi[i - 1] : psi0;
    double psi_xp = has_xp ? psi[i + 1] : psi0;
    double psi_ym = has_ym ? psi[i - nx] : psi0;
    double psi_yp = has_yp ? psi[i + nx] : psi0;
    pvk2d_ust_eval_loc(c, V, i, psi0, psi_xm, psi_xp, psi_ym, psi_yp,
                       has_xm, has_xp, has_ym, has_yp,
                       n, p, GTe, GTp, dGedn, dGpdp);
}

/* 组装残差（R）与 Jacobian（with_jac 时）。列已按 S=Yn/Zp 缩放。 */
static void pvk2d_assemble(pvk2d_ctx* c, double V, const double* G,
                           const double* psi, const double* Yn,
                           const double* Zp, double* R, int with_jac) {
    int N = c->N, nx = c->nx, i, e;
    double Vt = c->Vt, q = PVK2D_Q;

    if (with_jac) memset(c->val, 0, sizeof(double) * (size_t)c->nnz);
    memset(R, 0, sizeof(double) * (size_t)(3 * N));
    pvk2d_compute_edges(c, psi);

    for (i = 0; i < N; ++i) {
        if (c->active && !c->active[i]) {
            /* Phase 2b：inactive 节点三行都是固定约束 */
            R[i] = psi[i] - c->psi_neu[i];
            R[N + i] = Yn[i] - 1.0;
            R[2 * N + i] = Zp[i] - 1.0;
            if (with_jac) {
                jadd(c, i, i, 1.0);
                jadd(c, N + i, N + i, 1.0);
                jadd(c, 2 * N + i, 2 * N + i, 1.0);
            }
            continue;
        }
        double ni = c->ni[i];
        double Y = Yn[i], Z = Zp[i];
        double n = ni * Y, p = ni * Z;
        double D = c->taup[i] * (n + ni) + c->taun[i] * (p + ni);
        double dnp = n * p - ni * ni;
        double Rr, sn, sp;
        double g = G ? G[i] : 0.0;
        if (D < 1e-300) D = 1e-300;
        int di = c->dos_idx ? c->dos_idx[i] : -1;
        double Qdos = 0.0, dQdosdn = 0.0, dQdosdp = 0.0;
        if (c->dos && di >= 0 && di < c->n_dos) {
            double T = pvk2d_dos_T(c, i, n, p);
            double hn = fmax(fabs(n) * 1e-3, 1e-30);
            double hp = fmax(fabs(p) * 1e-3, 1e-30);
            double Tn = (pvk2d_dos_T(c, i, n + hn, p) - T) / hn;
            double Tp = (pvk2d_dos_T(c, i, n, p + hp) - T) / hp;
            Rr = dnp * T;
            sn = p * T + dnp * Tn;
            sp = n * T + dnp * Tp;
            Qdos = pvk2d_dos_q(c, i, n, p);
            if (with_jac && Qdos != 0.0) {
                double Qn = pvk2d_dos_q(c, i, n + hn, p);
                double Qp = pvk2d_dos_q(c, i, n, p + hp);
                dQdosdn = (Qn - Qdos) / hn;
                dQdosdp = (Qp - Qdos) / hp;
            }
        } else {
            Rr = dnp / D + c->brad[i] * dnp;
            sn = (p * D - dnp * c->taup[i]) / (D * D) + c->brad[i] * p;
            sp = (n * D - dnp * c->taun[i]) / (D * D) + c->brad[i] * n;
        }
        if (c->auger) {
            /* R_aug=(Cn n + Cp p)(np−ni²)；
             * ∂R/∂n=Cn dnp+(Cn n+Cp p)p，∂R/∂p=Cp dnp+(Cn n+Cp p)n */
            double Aa = c->augn[i] * n + c->augp[i] * p;
            Rr += Aa * dnp;
            sn += c->augn[i] * dnp + Aa * p;
            sp += c->augp[i] * dnp + Aa * n;
        }
        double Qtrap = 0.0, dQdn = 0.0, dQdp = 0.0;
        if (c->trap_charge && c->trap_idx && c->trap_idx[i] >= 0) {
            double Rt, Qt;
            pvk2d_trap_eval(c, i, n, p, &Rt, &Qt);
            Rr += Rt;
            Qtrap = Qt;
            if (with_jac) {
                double hn = fmax(fabs(n) * 1e-3, 1e-30);
                double hp = fmax(fabs(p) * 1e-3, 1e-30);
                double Rt_n, Qt_n, Rt_p, Qt_p;
                pvk2d_trap_eval(c, i, n + hn, p, &Rt_n, &Qt_n);
                pvk2d_trap_eval(c, i, n, p + hp, &Rt_p, &Qt_p);
                sn += (Rt_n - Rt) / hn;
                sp += (Rt_p - Rt) / hp;
                dQdn = (Qt_n - Qt) / hn;
                dQdp = (Qt_p - Qt) / hp;
            }
        }

        if (!row_is_cons(c, 0, i)) {
            /* 离子电荷为常数项（剖面在 solve 内冻结），只进残差，不进雅可比。 */
            double cterm = ni * Z - ni * Y + (c->Nd[i] - c->Na[i])
                           + Qtrap + Qdos;
            if (c->ion_enable && c->ion_c) cterm += c->ion_z * c->ion_c[i];
            R[i] = -q * cterm * c->vol[i];
            if (with_jac && !c->poisson_only) {
                /* Poisson 预解时载流子列被 identity 约束（du=0），
                 * 这些耦合只会污染行缩放，直接略去。 */
                jadd(c, i, N + i,
                     (q * ni - q * (dQdn + dQdosdn) * ni) * c->vol[i]);
                jadd(c, i, 2 * N + i,
                     (-q * ni - q * (dQdp + dQdosdp) * ni) * c->vol[i]);
            }
        }
        if (!row_is_cons(c, 1, i)) {
            R[N + i] = -q * (Rr - g) * c->vol[i];
            if (with_jac) {
                jadd(c, N + i, 2 * N + i, -q * c->vol[i] * sp * ni);
                jadd(c, N + i, N + i, -q * c->vol[i] * sn * ni);
            }
        }
        if (!row_is_cons(c, 2, i)) {
            R[2 * N + i] = -q * (g - Rr) * c->vol[i];
            if (with_jac) {
                jadd(c, 2 * N + i, N + i, q * c->vol[i] * sn * ni);
                jadd(c, 2 * N + i, 2 * N + i, q * c->vol[i] * sp * ni);
            }
        }
    }

    for (e = 0; e < c->nye + c->nxe; ++e) {
        pvk2d_edge* ed = (e < c->nye) ? &c->ye[e] : &c->xe[e - c->nye];
        int k0 = ed->k0, k1 = ed->k1;
        double dpsi;
        /* Phase 2b：任一端 inactive 的边完全不装配（零通量） */
        if (c->active && (!c->active[k0] || !c->active[k1])) continue;
        dpsi = psi[k0] - psi[k1];
        double Jn = ed->cn * Yn[k1] - ed->an * Yn[k0];
        double Jp = ed->bp * Zp[k0] - ed->ap * Zp[k1];
        int c0 = row_is_cons(c, 0, k0), c1 = row_is_cons(c, 0, k1);
        int n0 = row_is_cons(c, 1, k0), n1 = row_is_cons(c, 1, k1);
        int p0 = row_is_cons(c, 2, k0), p1 = row_is_cons(c, 2, k1);

        if (!c0) R[k0] += ed->aE * dpsi;
        if (!c1) R[k1] -= ed->aE * dpsi;
        if (!n0) R[N + k0] += Jn;
        if (!n1) R[N + k1] -= Jn;
        if (!p0) R[2 * N + k0] += Jp;
        if (!p1) R[2 * N + k1] -= Jp;

        if (with_jac) {
            if (!c0) { jadd(c, k0, k1, -ed->aE); jadd(c, k0, k0, ed->aE); }
            if (!c1) { jadd(c, k1, k0, -ed->aE); jadd(c, k1, k1, ed->aE); }
            if (!n0) { jadd(c, N + k0, N + k1, ed->cn); jadd(c, N + k0, N + k0, -ed->an); }
            if (!n1) { jadd(c, N + k1, N + k0, ed->an); jadd(c, N + k1, N + k1, -ed->cn); }
            if (!p0) { jadd(c, 2 * N + k0, 2 * N + k1, -ed->ap); jadd(c, 2 * N + k0, 2 * N + k0, ed->bp); }
            if (!p1) { jadd(c, 2 * N + k1, 2 * N + k0, -ed->bp); jadd(c, 2 * N + k1, 2 * N + k1, ed->ap); }

            {
                double ny1 = c->ni[k1] * Yn[k1], ny0 = c->ni[k0] * Yn[k0];
                double pz0 = c->ni[k0] * Zp[k0], pz1 = c->ni[k1] * Zp[k1];
                double Tn = ed->Cn / Vt * (ny1 * ed->Bpd + ny0 * ed->Bmd);
                double Tp = ed->Cp / Vt * (pz0 * ed->Bpq + pz1 * ed->Bmq);
                if (!n0) { jadd(c, N + k0, k0, -Tn); jadd(c, N + k0, k1, Tn); }
                if (!n1) { jadd(c, N + k1, k0, Tn); jadd(c, N + k1, k1, -Tn); }
                if (!p0) { jadd(c, 2 * N + k0, k0, -Tp); jadd(c, 2 * N + k0, k1, Tp); }
                if (!p1) { jadd(c, 2 * N + k1, k0, Tp); jadd(c, 2 * N + k1, k1, -Tp); }
            }
        }
    }

    /* 顶面有限表面复合（Robin / 势垒限制）；
     * Poisson 预解期间载流子行是冻结约束，跳过表面项。 */
    if (!c->poisson_only && c->surf && c->p0s && c->top_srv > 0) {
        for (i = 0; i < N; ++i) {
            double g = 1.0, dgzp = 0.0;
            if (c->active && !c->active[i]) continue;
            if (c->fr_mask && c->fr_mask[i]) continue;
            if (!c->surf[i]) continue;
            if (c->contact_model == 1 && c->top_srv_xref > 0 &&
                c->top_srv_exp > 0) {
                double x = Yn[i] * Zp[i];
                if (x < 1e-300) x = 1e-300;
                double r = pow(x / c->top_srv_xref, c->top_srv_exp);
                g = r / (1.0 + r);
                dgzp = c->top_srv_exp * g * (1.0 - g) / x * Yn[i];
            }
            R[2 * N + i] += q * c->top_srv * g
                            * (c->ni[i] * Zp[i] - c->p0s[i])
                            * c->dxw[i % nx];
            if (with_jac)
                jadd(c, 2 * N + i, 2 * N + i,
                     q * c->top_srv * c->dxw[i % nx]
                     * (g * c->ni[i] + (c->ni[i] * Zp[i] - c->p0s[i]) * dgzp));
        }
    }
    if (!c->poisson_only && c->surf_e && c->n0s && c->top_srv > 0) {
        for (i = 0; i < N; ++i) {
            double g = 1.0, dgyn = 0.0;
            if (c->active && !c->active[i]) continue;
            if (c->fr_mask && c->fr_mask[i]) continue;
            if (!c->surf_e[i]) continue;
            if (c->contact_model == 1 && c->top_srv_xref > 0 &&
                c->top_srv_exp > 0) {
                double x = Yn[i] * Zp[i];
                if (x < 1e-300) x = 1e-300;
                double r = pow(x / c->top_srv_xref, c->top_srv_exp);
                g = r / (1.0 + r);
                dgyn = c->top_srv_exp * g * (1.0 - g) / x * Zp[i];
            }
            R[N + i] -= q * c->top_srv * g
                        * (c->ni[i] * Yn[i] - c->n0s[i])
                        * c->dxw[i % nx];
            if (with_jac)
                jadd(c, N + i, N + i,
                     -q * c->top_srv * c->dxw[i % nx]
                     * (g * c->ni[i] + (c->ni[i] * Yn[i] - c->n0s[i]) * dgyn));
        }
    }

    /* B32（ABI 9）：Schottky 接触电流边界（opt-in，默认 sch_mask=NULL 不走）。
     * Yn/Zp 不为 Dirichlet：Jsn=q·vsn·(ni·Yn−neq)、Jsp=q·vsp·(ni·Zp−peq)
     * 以面面积 dxw 计入各自连续性残差（与顶面 SRV 项同形，单边 Jacobian）。 */
    if (!c->poisson_only && c->sch_mask) {
        for (i = 0; i < N; ++i) {
            double A, vsn, vsp;
            if (c->active && !c->active[i]) continue;
            if (c->fr_mask && c->fr_mask[i]) continue;
            if (!c->sch_mask[i]) continue;
            A = c->dxw[i % nx];
            vsn = c->sch_vsn[i];
            vsp = c->sch_vsp[i];
            if (vsn > 0.0) {
                R[N + i] -= q * vsn
                            * (c->ni[i] * Yn[i] - c->sch_neq[i]) * A;
                if (with_jac)
                    jadd(c, N + i, N + i, -q * vsn * c->ni[i] * A);
            }
            if (vsp > 0.0) {
                R[2 * N + i] += q * vsp
                                * (c->ni[i] * Zp[i] - c->sch_peq[i]) * A;
                if (with_jac)
                    jadd(c, 2 * N + i, 2 * N + i, q * vsp * c->ni[i] * A);
            }
        }
    }

    /* B33（ABI 10）：UST 局域隧穿 G_T（opt-in，默认 ust_mask=NULL 或
     * ust_scale=0 时整段不进入，旧路径逐位不变）。
     * G_T 为净复合率（log>0=载流子过量→漏汇）：电子行 R[N+i] −= q·G_Te·vol；
     * 空穴行 R[2N+i] += q·G_Tp·vol（与内核 q(g−Rr) / q(Rr−g) 行同号）。
     * Jacobian：分支载流子浓度解析导数（dR/dYn = q·vol·dG/dn·ni，列缩放后 ×n）
     * + ψ 5 点模板 FD（行 N+i/2N+i 对 ψ_i 及 x/y 邻居）。 */
    if (!c->poisson_only && c->ust_mask && c->ust_scale > 0.0) {
        for (i = 0; i < N; ++i) {
            double GTe = 0.0, GTp = 0.0, dGedn = 0.0, dGpdp = 0.0;
            double ni, n, p;
            if (c->active && !c->active[i]) continue;
            if (c->fr_mask && c->fr_mask[i]) continue;
            if (!c->ust_mask[i]) continue;
            ni = c->ni[i];
            n = ni * Yn[i];
            p = ni * Zp[i];
            pvk2d_ust_eval(c, V, i, psi, n, p, &GTe, &GTp,
                           with_jac ? &dGedn : NULL,
                           with_jac ? &dGpdp : NULL);
            GTe *= c->ust_scale;
            dGedn *= c->ust_scale;
            GTp *= c->ust_scale;
            dGpdp *= c->ust_scale;
            if (GTe != 0.0) {
                R[N + i] -= q * GTe * c->vol[i];
                if (with_jac && dGedn != 0.0)
                    jadd(c, N + i, N + i, -q * c->vol[i] * dGedn * ni);
            }
            if (GTp != 0.0) {
                R[2 * N + i] += q * GTp * c->vol[i];
                if (with_jac && dGpdp != 0.0)
                    jadd(c, 2 * N + i, 2 * N + i,
                         q * c->vol[i] * dGpdp * ni);
            }
            if (with_jac && (GTe != 0.0 || GTp != 0.0)) {
                /* ψ 5 点模板 FD 导数（G_T 对 E/带边强敏感，不入 Jacobian 会
                 * 致 Newton 残差平台）：列 = i、x/y 邻居（行内均有非零元）。 */
                int nx_ = c->nx, ny_ = c->ny, rr = i / nx_, cc = i % nx_;
                int kk, nk = 0, cols[5];
                int has_xm = (cc > 0) && (!c->active || c->active[i - 1]);
                int has_xp = (cc < nx_ - 1) && (!c->active || c->active[i + 1]);
                int has_ym = (rr > 0) && (!c->active || c->active[i - nx_]);
                int has_yp = (rr < ny_ - 1) && (!c->active || c->active[i + nx_]);
                double psi0 = psi[i];
                double pxm = has_xm ? psi[i - 1] : psi0;
                double pxp = has_xp ? psi[i + 1] : psi0;
                double pym = has_ym ? psi[i - nx_] : psi0;
                double pyp = has_yp ? psi[i + nx_] : psi0;
                const double hpsi = 1e-6;
                cols[nk++] = i;
                if (has_xm) cols[nk++] = i - 1;
                if (has_xp) cols[nk++] = i + 1;
                if (has_ym) cols[nk++] = i - nx_;
                if (has_yp) cols[nk++] = i + nx_;
                for (kk = 0; kk < nk; ++kk) {
                    double a0 = psi0, axm = pxm, axp = pxp;
                    double aym = pym, ayp = pyp;
                    int k = cols[kk];
                    double ge2, gp2;
                    if (k == i) a0 = psi0 + hpsi;
                    else if (k == i - 1) axm = pxm + hpsi;
                    else if (k == i + 1) axp = pxp + hpsi;
                    else if (k == i - nx_) aym = pym + hpsi;
                    else ayp = pyp + hpsi;
                    pvk2d_ust_eval_loc(c, V, i, a0, axm, axp, aym, ayp,
                                       has_xm, has_xp, has_ym, has_yp,
                                       n, p, &ge2, &gp2, NULL, NULL);
                    ge2 *= c->ust_scale;
                    gp2 *= c->ust_scale;
                    if (GTe != 0.0)
                        jadd(c, N + i, k,
                             -q * c->vol[i] * (ge2 - GTe) / hpsi);
                    if (GTp != 0.0)
                        jadd(c, 2 * N + i, k,
                             q * c->vol[i] * (gp2 - GTp) / hpsi);
                }
            }
        }
    }

    /* B26：2D 异质界面 SRV（opt-in，默认 iface_srv_n=0 不走）。仿 1D
     * PVK_IFACE_SRV mode1：U 取该行节点（窄带隙侧）自身 n,p,ni，面复合按
     * face 面积 dxw 进电子/空穴连续性残差（±q·U·dxw），不进 Poisson。 */
    if (!c->poisson_only && c->iface_srv_n > 0) {
        int kk;
        for (kk = 0; kk < c->iface_srv_n; ++kk) {
            int row = c->iface_srv_row[kk];
            double sn = c->iface_srv_sn[kk], sp = c->iface_srv_sp[kk];
            int i0, i1, ii;
            if (!(sn > 0.0) || !(sp > 0.0)) continue;
            if (row < 0 || row >= c->ny) continue;
            i0 = row * nx; i1 = i0 + nx;
            for (ii = i0; ii < i1; ++ii) {
                double ni, n, p, dnp, den, U, dUdn, dUp, A;
                if (c->active && !c->active[ii]) continue;
                if (row_is_cons(c, 1, ii) || row_is_cons(c, 2, ii)) continue;
                ni = c->ni[ii]; n = ni * Yn[ii]; p = ni * Zp[ii];
                dnp = n * p - ni * ni;
                den = (p + ni) / sp + (n + ni) / sn;
                if (!(den > 0.0)) continue;
                U = dnp / den;
                if (!isfinite(U)) continue;
                A = c->dxw[ii % nx];
                R[N + ii]     -= q * U * A;
                R[2 * N + ii] += q * U * A;
                if (with_jac) {
                    dUdn = (p * den - dnp / sn) / (den * den);
                    dUp  = (n * den - dnp / sp) / (den * den);
                    jadd(c, N + ii, N + ii, -q * A * dUdn * ni);
                    jadd(c, N + ii, 2 * N + ii, -q * A * dUp * ni);
                    jadd(c, 2 * N + ii, N + ii, q * A * dUdn * ni);
                    jadd(c, 2 * N + ii, 2 * N + ii, q * A * dUp * ni);
                }
            }
        }
    }

    /* 约束行 */
    for (i = 0; i < N; ++i) {
        if (c->active && !c->active[i]) continue;   /* 已在节点循环固定 */
        if (c->fr_mask && c->fr_mask[i]) {
            /* B37（ABI 11）：浮动复合接触节点（选择性浮动电极，V_j=fr_vj）。
             * ψ_i=psi_neu[i]+Vj；多子 φ=+Vj（Yn/Zp=中性平衡值）；
             * 少子 φ_min(i)=φ_min(nb)（nb>=0，零少子电流）或中性平衡值（nb<0）。 */
            int k = c->fr_pos ? c->fr_pos[i] : -1;
            int nb = (k >= 0) ? c->fr_nb[k] : -1;
            int maj_n = (c->Nd[i] >= c->Na[i]);
            double arg = clampd((c->psi_neu[i] + c->u_off[i]) / Vt,
                                -700.0, 700.0);
            R[i] = psi[i] - (c->psi_neu[i] + c->fr_vj);
            if (with_jac) jadd(c, i, i, 1.0);
            if (c->poisson_only) {
                R[N + i] = Yn[i] - c->Yn_frz[i];
                R[2 * N + i] = Zp[i] - c->Zp_frz[i];
                if (with_jac) {
                    jadd(c, N + i, N + i, 1.0);
                    jadd(c, 2 * N + i, 2 * N + i, 1.0);
                }
                continue;
            }
            if (maj_n) {
                R[N + i] = Yn[i] - exp(arg);
                if (with_jac) jadd(c, N + i, N + i, 1.0);
                if (nb >= 0) {
                    double li = log(fmax(Zp[i], 1e-300));
                    double ln = log(fmax(Zp[nb], 1e-300));
                    R[2 * N + i] = (li - ln)
                                   + (psi[i] + c->u_off[i]
                                      - psi[nb] - c->u_off[nb]) / Vt;
                    if (with_jac) {
                        jadd(c, 2 * N + i, 2 * N + i,
                             1.0 / fmax(Zp[i], 1e-300));
                        jadd(c, 2 * N + i, 2 * N + nb,
                             -1.0 / fmax(Zp[nb], 1e-300));
                        jadd(c, 2 * N + i, i, 1.0 / Vt);
                        jadd(c, 2 * N + i, nb, -1.0 / Vt);
                    }
                } else {
                    R[2 * N + i] = Zp[i] - exp(-arg);
                    if (with_jac) jadd(c, 2 * N + i, 2 * N + i, 1.0);
                }
            } else {
                R[2 * N + i] = Zp[i] - exp(-arg);
                if (with_jac) jadd(c, 2 * N + i, 2 * N + i, 1.0);
                if (nb >= 0) {
                    double li = log(fmax(Yn[i], 1e-300));
                    double ln = log(fmax(Yn[nb], 1e-300));
                    R[N + i] = (li - ln)
                               - (psi[i] + c->u_off[i]
                                  - psi[nb] - c->u_off[nb]) / Vt;
                    if (with_jac) {
                        jadd(c, N + i, N + i, 1.0 / fmax(Yn[i], 1e-300));
                        jadd(c, N + i, N + nb, -1.0 / fmax(Yn[nb], 1e-300));
                        jadd(c, N + i, i, -1.0 / Vt);
                        jadd(c, N + i, nb, 1.0 / Vt);
                    }
                } else {
                    R[N + i] = Yn[i] - exp(arg);
                    if (with_jac) jadd(c, N + i, N + i, 1.0);
                }
            }
            continue;
        }
        if (c->sch_mask && c->sch_mask[i]) {
            double pin = c->sch_psi0[i]
                         + ((c->pin_anod && c->pin_anod[i]) ? V : 0.0);
            R[i] = psi[i] - pin;
            if (with_jac) jadd(c, i, i, 1.0);
        } else if (c->pin_psi && c->pin_psi[i]) {
            double pin = c->psi_neu[i] + ((c->pin_anod && c->pin_anod[i]) ? V : 0.0);
            R[i] = psi[i] - pin;
            if (with_jac) jadd(c, i, i, 1.0);
        }
        if (c->poisson_only) {
            /* Phase 2a：Poisson 预解期间 Yn/Zp 固定为冻结值 */
            R[N + i] = Yn[i] - c->Yn_frz[i];
            R[2 * N + i] = Zp[i] - c->Zp_frz[i];
            if (with_jac) {
                jadd(c, N + i, N + i, 1.0);
                jadd(c, 2 * N + i, 2 * N + i, 1.0);
            }
            continue;
        }
        if (c->sch_mask && c->sch_mask[i])
            continue;   /* B32：Schottky 节点 Yn/Zp 走电流 BC，不做约束 */
        if (c->pin_yn && c->pin_yn[i]) {
            R[N + i] = Yn[i] - c->yn_pin[i];
            if (with_jac) jadd(c, N + i, N + i, 1.0);   /* 列缩放后再乘 S=Yn */
        }
        if (c->pin_zp && c->pin_zp[i]) {
            R[2 * N + i] = Zp[i] - c->zp_pin[i];
            if (with_jac) jadd(c, 2 * N + i, 2 * N + i, 1.0);
        }
        if (c->slave_n && c->slave_n[i]) {
            R[N + i] = Yn[i] * Zp[i] - 1.0;
            if (with_jac) {
                jadd(c, N + i, N + i, fmax(Zp[i], 1e-300));
                jadd(c, N + i, 2 * N + i, fmax(Yn[i], 1e-300));
            }
        }
        if (c->slave_p && c->slave_p[i]) {
            R[2 * N + i] = Yn[i] * Zp[i] - 1.0;
            if (with_jac) {
                jadd(c, 2 * N + i, 2 * N + i, fmax(Yn[i], 1e-300));
                jadd(c, 2 * N + i, N + i, fmax(Zp[i], 1e-300));
            }
        }
    }
}

/* 列缩放：d 乘以 S[col]（ψ:1，Yn:Yn，Zp:Zp） */
static void pvk2d_scale_cols(pvk2d_ctx* c, const double* Yn, const double* Zp) {
    int N = c->N, r, p;
    for (r = 0; r < 3 * N; ++r) {
        for (p = c->rowptr[r]; p < c->rowptr[r + 1]; ++p) {
            int col = c->col[p];
            double s = 1.0;
            if (col >= N && col < 2 * N) s = fmax(Yn[col - N], 1e-300);
            else if (col >= 2 * N) s = fmax(Zp[col - 2 * N], 1e-300);
            c->val[p] *= s;
        }
    }
}

/* ------------------------------------------------------------------ */
/* ILU(0) + BiCGSTAB                                                   */
/* ------------------------------------------------------------------ */

static int pvk2d_ilu0(pvk2d_ctx* c) {
    int n = c->n3, i, p, q;
    int* diag = (int*)c->diagpos;
    memcpy(c->lu, c->val, sizeof(double) * (size_t)c->nnz);
    for (i = 0; i < n; ++i) {
        for (p = c->rowptr[i]; p < c->rowptr[i + 1]; ++p) {
            int k = c->col[p];
            if (k >= i) break;
            {
                int dk = diag[k];
                double piv = c->lu[dk];
                double m;
                if (fabs(piv) < 1e-300) {
                    piv = (piv >= 0.0 ? 1e-300 : -1e-300);
                    c->lu[dk] = piv;
                }
                m = c->lu[p] / piv;
                c->lu[p] = m;
                for (q = c->rowptr[k]; q < c->rowptr[k + 1]; ++q) {
                    int j = c->col[q];
                    if (j <= k) continue;
                    {
                        int t;
                        for (t = c->rowptr[i]; t < c->rowptr[i + 1]; ++t) {
                            if (c->col[t] == j) { c->lu[t] -= m * c->lu[q]; break; }
                        }
                    }
                }
            }
        }
        if (fabs(c->lu[diag[i]]) < 1e-300)
            c->lu[diag[i]] = (c->lu[diag[i]] >= 0.0 ? 1e-300 : -1e-300);
    }
    return 0;
}

static void pvk2d_ilu_solve(pvk2d_ctx* c, const double* b, double* x) {
    int n = c->n3, i, p;
    int* diag = (int*)c->diagpos;
    memcpy(x, b, sizeof(double) * (size_t)n);
    for (i = 0; i < n; ++i) {
        double s = x[i];
        for (p = c->rowptr[i]; p < c->rowptr[i + 1]; ++p) {
            int j = c->col[p];
            if (j >= i) break;
            s -= c->lu[p] * x[j];
        }
        x[i] = s;
    }
    for (i = n - 1; i >= 0; --i) {
        double s = x[i];
        for (p = diag[i] + 1; p < c->rowptr[i + 1]; ++p)
            s -= c->lu[p] * x[c->col[p]];
        x[i] = s / c->lu[diag[i]];
    }
}

static double dot(const double* a, const double* b, int n) {
    double s = 0.0; int i;
    for (i = 0; i < n; ++i) s += a[i] * b[i];
    return s;
}

static double norm2(const double* a, int n) { return sqrt(dot(a, a, n)); }

static void matvec(pvk2d_ctx* c, const double* x, double* y) {
    int r, p;
    for (r = 0; r < c->n3; ++r) {
        double s = 0.0;
        for (p = c->rowptr[r]; p < c->rowptr[r + 1]; ++p)
            s += c->val[p] * x[c->col[p]];
        y[r] = s;
    }
}

static int pvk2d_bicgstab(pvk2d_ctx* c, const double* b, double* x, int maxit,
                          double tol, int resume) {
    int n = c->n3, it, i;
    double bn = norm2(b, n);
    double *r = c->w1, *r0 = c->w2, *p = c->w3, *v = c->w4,
           *s = c->w5, *t = c->w6, *ph = c->rtmp, *sh = c->rbuf;
    double rho = 1.0, alpha = 1.0, omega = 1.0;
    if (bn == 0.0) { memset(x, 0, sizeof(double) * (size_t)n); return 0; }
    if (resume) {
        /* 重启：保留当前 x，用它的真实残差作新的影子残差（停滞常见解法） */
        matvec(c, x, r);
        for (i = 0; i < n; ++i) r[i] = b[i] - r[i];
    } else {
        memset(x, 0, sizeof(double) * (size_t)n);
        memcpy(r, b, sizeof(double) * (size_t)n);
    }
    memcpy(r0, r, sizeof(double) * (size_t)n);
    memset(p, 0, sizeof(double) * (size_t)n);
    memset(v, 0, sizeof(double) * (size_t)n);
    for (it = 0; it < maxit; ++it) {
        double rho1 = dot(r0, r, n);
        double beta, rn, den;
        if (!isfinite(rho1) || fabs(rho) < 1e-300) break;
        if (!isfinite(alpha) || fabs(omega) < 1e-300) break;
        beta = (rho1 / rho) * (alpha / omega);
        rho = rho1;
        for (i = 0; i < n; ++i) p[i] = r[i] + beta * (p[i] - omega * v[i]);
        pvk2d_ilu_solve(c, p, ph);
        matvec(c, ph, v);
        den = dot(r0, v, n);
        if (!isfinite(den) || fabs(den) < 1e-300) break;
        alpha = rho / den;
        for (i = 0; i < n; ++i) s[i] = r[i] - alpha * v[i];
        rn = norm2(s, n);
        if (rn / bn < tol) {
            for (i = 0; i < n; ++i) x[i] += alpha * ph[i];
            return it + 1;
        }
        pvk2d_ilu_solve(c, s, sh);
        matvec(c, sh, t);
        omega = dot(t, s, n) / fmax(dot(t, t, n), 1e-300);
        if (!isfinite(omega) || fabs(omega) < 1e-300) break;
        for (i = 0; i < n; ++i) x[i] += alpha * ph[i] + omega * sh[i];
        for (i = 0; i < n; ++i) r[i] = s[i] - omega * t[i];
        if (norm2(r, n) / bn < tol) return it + 1;
    }
    if (getenv("PVK2D_DEBUG"))
        fprintf(stderr, "[pvk2d] bicgstab exhausted: rel=%.2e\n", norm2(r, n) / bn);
    return -1;
}

/* 对角预条件：就地除以 ILU 的 U 对角 */
static void pvk2d_jacobi_solve(pvk2d_ctx* c, double* x) {
    int i, n = c->n3;
    int* diag = (int*)c->diagpos;
    for (i = 0; i < n; ++i) {
        double d = c->lu[diag[i]];
        if (fabs(d) > 1e-300) x[i] /= d;
    }
}

/* GMRES(m) + 右预条件：用于高偏压下病态 Jacobian 上 ILU0-BiCGSTAB 停滞
 * （实测 FG010 在 1.13 V 起 800 步只到 8.6e-4）。use_ilu=1 用 ILU(0)，
 * 否则用对角预条件；两者都失败则由上层退回预条件方向作近似步。 */
static int pvk2d_gmres(pvk2d_ctx* c, const double* b, double* x,
                       int restart, int maxit, double tol, int use_ilu) {
    int n = c->n3, i, j, k, it = 0, m, ret = -1;
    size_t vn = (size_t)(restart + 1) * (size_t)n;
    double bn = norm2(b, n);
    double *V = NULL, *Z = NULL, *H = NULL, *cs = NULL, *sn = NULL;
    double *g = NULL, *y = NULL, *w = NULL, *r = NULL, *z = NULL;
    if (bn == 0.0) {
        memset(x, 0, sizeof(double) * (size_t)n);
        return 0;
    }
    V = (double*)pvk2d_alloc(sizeof(double) * vn);
    Z = (double*)pvk2d_alloc(sizeof(double) * (size_t)restart * (size_t)n);
    H = (double*)pvk2d_alloc(sizeof(double) * (size_t)(restart + 1)
                             * (size_t)restart);
    cs = (double*)pvk2d_alloc(sizeof(double) * (size_t)restart);
    sn = (double*)pvk2d_alloc(sizeof(double) * (size_t)restart);
    g = (double*)pvk2d_alloc(sizeof(double) * (size_t)(restart + 1));
    y = (double*)pvk2d_alloc(sizeof(double) * (size_t)restart);
    w = (double*)pvk2d_alloc(sizeof(double) * (size_t)n);
    r = (double*)pvk2d_alloc(sizeof(double) * (size_t)n);
    z = (double*)pvk2d_alloc(sizeof(double) * (size_t)n);
    if (!V || !Z || !H || !cs || !sn || !g || !y || !w || !r || !z) goto done;
    memset(x, 0, sizeof(double) * (size_t)n);
    memcpy(r, b, sizeof(double) * (size_t)n);
    while (it < maxit) {
        double rn = norm2(r, n);
        if (!isfinite(rn)) break;
        if (rn / bn <= tol) { ret = 0; break; }
        for (i = 0; i < n; ++i) V[i] = r[i] / rn;
        memset(g, 0, sizeof(double) * (size_t)(restart + 1));
        memset(H, 0, sizeof(double) * (size_t)(restart + 1) * (size_t)restart);
        g[0] = rn;
        m = 0;
        for (j = 0; j < restart && it < maxit; ++j, ++it) {
            double hnext;
            if (use_ilu) {
                pvk2d_ilu_solve(c, V + (size_t)j * n, z);
            } else {
                memcpy(z, V + (size_t)j * n, sizeof(double) * (size_t)n);
                pvk2d_jacobi_solve(c, z);
            }
            matvec(c, z, w);
            memcpy(Z + (size_t)j * n, z, sizeof(double) * (size_t)n);
            for (i = 0; i <= j; ++i) {
                double h = dot(w, V + (size_t)i * n, n);
                H[(size_t)i * restart + j] = h;
                for (k = 0; k < n; ++k) w[k] -= h * V[(size_t)i * n + k];
            }
            hnext = norm2(w, n);
            H[(size_t)(j + 1) * restart + j] = hnext;
            /* 之前各步的 Givens 旋转消元 */
            for (i = 0; i < j; ++i) {
                double a = H[(size_t)i * restart + j];
                double bb = H[(size_t)(i + 1) * restart + j];
                H[(size_t)i * restart + j] = cs[i] * a + sn[i] * bb;
                H[(size_t)(i + 1) * restart + j] = -sn[i] * a + cs[i] * bb;
            }
            {
                double a = H[(size_t)j * restart + j];
                double rr = hypot(a, hnext);
                cs[j] = (rr > 1e-300) ? a / rr : 1.0;
                sn[j] = (rr > 1e-300) ? hnext / rr : 0.0;
                H[(size_t)j * restart + j] = rr;
                H[(size_t)(j + 1) * restart + j] = 0.0;
                g[j + 1] = -sn[j] * g[j];
                g[j] = cs[j] * g[j];
            }
            m = j + 1;
            if (fabs(g[j + 1]) / bn <= tol) break;
            if (!(hnext > 1e-300)) break;
            for (k = 0; k < n; ++k)
                V[(size_t)(j + 1) * n + k] = w[k] / hnext;
        }
        /* 上三角回代 H(0:m,0:m) y = g */
        for (i = m - 1; i >= 0; --i) {
            double s = g[i];
            for (k = i + 1; k < m; ++k)
                s -= H[(size_t)i * restart + k] * y[k];
            y[i] = (fabs(H[(size_t)i * restart + i]) > 1e-300)
                       ? s / H[(size_t)i * restart + i] : 0.0;
        }
        for (i = 0; i < m; ++i) {
            double yi = y[i];
            for (k = 0; k < n; ++k) x[k] += yi * Z[(size_t)i * n + k];
        }
        if (m == 0) break;
        /* 重启前重算真实残差 */
        matvec(c, x, r);
        for (i = 0; i < n; ++i) r[i] = b[i] - r[i];
    }
    if (ret < 0) {
        double rn = norm2(r, n);
        if (isfinite(rn) && rn / bn <= tol) ret = 0;
    }
done:
    free(V); free(Z); free(H); free(cs); free(sn);
    free(g); free(y); free(w); free(r); free(z);
    return ret;
}

/* 线性方程组 A x = rhs 的真实相对残差（行缩放后） */
static double pvk2d_lin_rel(pvk2d_ctx* c, const double* x) {
    int i;
    double num = 0.0, den = 0.0;
    matvec(c, x, c->rbuf);
    for (i = 0; i < c->n3; ++i) {
        double d = c->rhs[i] - c->rbuf[i];
        num += d * d;
        den += c->rhs[i] * c->rhs[i];
    }
    return sqrt(num / fmax(den, 1e-300));
}

/* B28（opt-in pvk2d_set_banded，默认关）：节点交错序（3*i+blk）下的带状 LU
 * 直接解（部分主元）。张量网格上每节点只连 i±1 / i±nx → 半带宽
 * bw ≈ 3*nx+2（solarex04 nx=11 → bw=35，n3=9735），O(n·bw²) ≈ 2e7 次运算。
 * Krylov（ILU0-BiCGSTAB/GMRES）停止后作精确 Newton 方向兜底。
 * 成功返回 0，c->du 为旧序解。 */
static int pvk2d_banded_solve(pvk2d_ctx* c) {
    int n3 = c->n3, N = c->N, r, p, i, j, k, bw = 0, ld, ret = -1;
    int *perm = NULL, *ipiv = NULL;
    double *AB = NULL, *b = NULL, *x = NULL;
    perm = (int*)pvk2d_alloc(sizeof(int) * (size_t)n3);
    ipiv = (int*)pvk2d_alloc(sizeof(int) * (size_t)n3);
    if (!perm || !ipiv) { free(perm); free(ipiv); return -1; }
    for (r = 0; r < n3; ++r) perm[r] = 3 * (r % N) + (r / N);
    for (r = 0; r < n3; ++r)
        for (p = c->rowptr[r]; p < c->rowptr[r + 1]; ++p) {
            int d = perm[c->col[p]] - perm[r];
            if (d < 0) d = -d;
            if (d > bw) bw = d;
        }
    ld = 3 * bw + 1;          /* LAPACK 式：offset = i - j + 2*bw ∈ [0,3bw] */
    AB = (double*)pvk2d_alloc(sizeof(double) * (size_t)ld * (size_t)n3);
    b = (double*)pvk2d_alloc(sizeof(double) * (size_t)n3);
    x = (double*)pvk2d_alloc(sizeof(double) * (size_t)n3);
    if (!AB || !b || !x) goto done;
    for (r = 0; r < n3; ++r) b[perm[r]] = c->rhs[r];
    for (r = 0; r < n3; ++r)
        for (p = c->rowptr[r]; p < c->rowptr[r + 1]; ++p) {
            int ci = perm[r], cj = perm[c->col[p]];
            AB[(size_t)cj * ld + (ci - cj + 2 * bw)] = c->val[p];
        }
    for (k = 0; k < n3; ++k) {
        int imax = k + bw, jmax = k + 2 * bw, prow = k;
        double pmax, piv;
        if (imax > n3 - 1) imax = n3 - 1;
        if (jmax > n3 - 1) jmax = n3 - 1;
        pmax = fabs(AB[(size_t)k * ld + 2 * bw]);
        for (i = k + 1; i <= imax; ++i) {
            double v = fabs(AB[(size_t)k * ld + (i - k + 2 * bw)]);
            if (v > pmax) { pmax = v; prow = i; }
        }
        if (!(pmax > 1e-300)) goto done;
        ipiv[k] = prow;
        if (prow != k) {
            for (j = k; j <= jmax; ++j) {
                double t = AB[(size_t)j * ld + (k - j + 2 * bw)];
                AB[(size_t)j * ld + (k - j + 2 * bw)] =
                    AB[(size_t)j * ld + (prow - j + 2 * bw)];
                AB[(size_t)j * ld + (prow - j + 2 * bw)] = t;
            }
        }
        piv = AB[(size_t)k * ld + 2 * bw];
        for (i = k + 1; i <= imax; ++i) {
            double f = AB[(size_t)k * ld + (i - k + 2 * bw)] / piv;
            AB[(size_t)k * ld + (i - k + 2 * bw)] = f;
            if (f == 0.0) continue;
            for (j = k + 1; j <= jmax; ++j)
                AB[(size_t)j * ld + (i - j + 2 * bw)] -=
                    f * AB[(size_t)j * ld + (k - j + 2 * bw)];
        }
    }
    for (k = 0; k < n3; ++k) {
        int imax = k + bw;
        if (imax > n3 - 1) imax = n3 - 1;
        if (ipiv[k] != k) {
            double t = b[k]; b[k] = b[ipiv[k]]; b[ipiv[k]] = t;
        }
        for (i = k + 1; i <= imax; ++i)
            b[i] -= AB[(size_t)k * ld + (i - k + 2 * bw)] * b[k];
    }
    for (k = n3 - 1; k >= 0; --k) {
        int jmax = k + 2 * bw;
        double sv = b[k];
        if (jmax > n3 - 1) jmax = n3 - 1;
        for (j = k + 1; j <= jmax; ++j)
            sv -= AB[(size_t)j * ld + (k - j + 2 * bw)] * x[j];
        x[k] = sv / AB[(size_t)k * ld + 2 * bw];
    }
    for (r = 0; r < n3; ++r) c->du[r] = x[perm[r]];
    ret = 0;
done:
    free(perm); free(ipiv); free(AB); free(b); free(x);
    return ret;
}

/* 稠密 LU（部分主元）：小规模 2D 系统的最后兜底。
 * 近 Voc 时 Jacobian 极端病态，ILU 迭代法可能完全停滞后仍能靠直接解通过；
 * 仅在 n3 ≤ PVK2D_DENSE_MAX 时启用，避免大网格 O(n³) 爆炸。 */
#define PVK2D_DENSE_MAX 1800
static int pvk2d_dense_lu(pvk2d_ctx* c, const double* b, double* x) {
    int n = c->n3, i, j, k, piv;
    double* A = NULL;
    if (n > PVK2D_DENSE_MAX) return -1;
    A = (double*)pvk2d_alloc(sizeof(double) * (size_t)n * (size_t)n);
    if (!A) return -1;
    for (i = 0; i < n; ++i) {
        int p;
        for (p = c->rowptr[i]; p < c->rowptr[i + 1]; ++p)
            A[(size_t)i * n + c->col[p]] = c->val[p];
    }
    memcpy(x, b, sizeof(double) * (size_t)n);
    for (k = 0; k < n; ++k) {
        double mx = fabs(A[(size_t)k * n + k]);
        double d;
        piv = k;
        for (i = k + 1; i < n; ++i) {
            double v = fabs(A[(size_t)i * n + k]);
            if (v > mx) { mx = v; piv = i; }
        }
        if (!(mx > 1e-300)) { free(A); return -1; }
        if (piv != k) {
            for (j = 0; j < n; ++j) {
                double t = A[(size_t)k * n + j];
                A[(size_t)k * n + j] = A[(size_t)piv * n + j];
                A[(size_t)piv * n + j] = t;
            }
            { double t = x[k]; x[k] = x[piv]; x[piv] = t; }
        }
        d = A[(size_t)k * n + k];
        for (i = k + 1; i < n; ++i) {
            double m = A[(size_t)i * n + k] / d;
            if (m == 0.0) continue;
            A[(size_t)i * n + k] = 0.0;
            for (j = k + 1; j < n; ++j)
                A[(size_t)i * n + j] -= m * A[(size_t)k * n + j];
            x[i] -= m * x[k];
        }
    }
    for (i = n - 1; i >= 0; --i) {
        double s = x[i];
        for (j = i + 1; j < n; ++j) s -= A[(size_t)i * n + j] * x[j];
        x[i] = s / A[(size_t)i * n + i];
    }
    free(A);
    return 0;
}

/* ------------------------------------------------------------------ */
/* 钉扎/约束的目标值                                                   */
/* ------------------------------------------------------------------ */

static void pvk2d_apply_pins(pvk2d_ctx* c, double V, double* psi,
                             double* Yn, double* Zp) {
    int i, N = c->N;
    double Vt = c->Vt;
    for (i = 0; i < N; ++i) {
        int sch;
        if (c->active && !c->active[i]) continue;   /* inactive 忽略 pin */
        if (c->fr_mask && c->fr_mask[i]) continue;  /* B37：fr 节点单独施加 */
        sch = (c->sch_mask && c->sch_mask[i]) ? 1 : 0;
        if (sch)
            psi[i] = c->sch_psi0[i]
                     + ((c->pin_anod && c->pin_anod[i]) ? V : 0.0);
        else if (c->pin_psi && c->pin_psi[i])
            psi[i] = c->psi_neu[i] + ((c->pin_anod && c->pin_anod[i]) ? V : 0.0);
        if (!sch) {
            if (c->pin_yn && c->pin_yn[i]) Yn[i] = c->yn_pin[i];
            if (c->pin_zp && c->pin_zp[i]) Zp[i] = c->zp_pin[i];
        }
    }
    for (i = 0; i < N; ++i) {
        if (c->active && !c->active[i]) continue;
        if (c->fr_mask && c->fr_mask[i]) continue;
        if (c->sch_mask && c->sch_mask[i]) continue;   /* B32：不做局部平衡 */
        if (c->slave_p && c->slave_p[i]) {
            Yn[i] = fmax(Yn[i], 1e-300);
            Zp[i] = 1.0 / Yn[i];
        }
        if (c->slave_n && c->slave_n[i]) {
            Zp[i] = fmax(Zp[i], 1e-300);
            Yn[i] = 1.0 / Zp[i];
        }
    }
    /* B37：浮动复合接触节点（选择性浮动电极，V_j=ctx->fr_vj）：
     * ψ=psi_neu+Vj；多子 φ=+Vj（Yn/Zp 取中性平衡值）；
     * 少子 φ_min(i)=φ_min(nb)（nb>=0，零少子电流）或中性平衡值（nb<0 欧姆）。 */
    if (c->fr_n > 0 && c->fr_enable) {
        for (i = 0; i < c->fr_n; ++i) {
            int k = c->fr_idx[i];
            if (c->active && !c->active[k]) continue;
            psi[k] = c->psi_neu[k] + c->fr_vj;
            double arg = clampd((c->psi_neu[k] + c->u_off[k]) / Vt, -700.0, 700.0);
            if (c->Nd[k] >= c->Na[k]) Yn[k] = exp(arg);
            else Zp[k] = exp(-arg);
        }
        for (i = 0; i < c->fr_n; ++i) {
            int k = c->fr_idx[i], nb = c->fr_nb[i];
            if (c->active && !c->active[k]) continue;
            int maj_n = (c->Nd[k] >= c->Na[k]);
            if (nb < 0) {
                double arg = clampd((c->psi_neu[k] + c->u_off[k]) / Vt,
                                    -700.0, 700.0);
                if (maj_n) Zp[k] = exp(-arg);
                else Yn[k] = exp(arg);
            } else if (maj_n) {
                double d = clampd((psi[nb] + c->u_off[nb]
                                   - psi[k] - c->u_off[k]) / Vt,
                                  -700.0, 700.0);
                Zp[k] = fmax(Zp[nb] * exp(d), 1e-300);
            } else {
                double d = clampd((psi[k] + c->u_off[k]
                                   - psi[nb] - c->u_off[nb]) / Vt,
                                  -700.0, 700.0);
                Yn[k] = fmax(Yn[nb] * exp(d), 1e-300);
            }
        }
    }
}

/* Phase 2b：inactive 节点固定在 ψ=psi_neu、Yn=Zp=1（与 identity 行一致）。 */
static void pvk2d_init_inactive(pvk2d_ctx* c) {
    int i;
    if (!c->active) return;
    for (i = 0; i < c->N; ++i) {
        if (c->active[i]) continue;
        c->psi[i] = c->psi_neu[i];
        c->Yn[i] = 1.0;
        c->Zp[i] = 1.0;
    }
}

/* ------------------------------------------------------------------ */
/* 平衡初值（沿深度 1D Boltzmann-Poisson / Phase 2a 逐节点中性）       */
/* ------------------------------------------------------------------ */

static int pvk2d_newton(pvk2d_ctx* c, double V, const double* G,
                        double* psi, double* Yn, double* Zp,
                        int maxit, double tol, double* res_out, int* it_out);

/* Phase 2a 模式 1/2：逐节点局部电中性 + 平衡 QFL。
 * ψ_i = psi_neu[i]（由调用方按逐节点 Nd/Na/ni 预先算好），
 * 载流子取 n=ni·exp(a)、p=ni·exp(−a)，a=(ψ+u_off)/Vt，
 * 即 n−p+Nd−Na=0。模式 2 追加一次载流子冻结的 2D Poisson 预解，
 * 让 air/介质区的 ψ 在横向结上先松弛到 Poisson 一致。 */
static int pvk2d_compute_equilibrium_neutral(pvk2d_ctx* c) {
    int i, N = c->N;
    double Vt = c->Vt;
    if (!c->psi || !c->Yn || !c->Zp) return PVK_EAPI;
    for (i = 0; i < N; ++i) {
        double arg;
        if (c->sch_mask && c->sch_mask[i]) {
            /* B32：Schottky 节点初值即 V=0 细致平衡（ψ_s0, neq, peq） */
            c->psi[i] = c->sch_psi0[i];
            c->Yn[i] = c->sch_neq[i] / c->ni[i];
            c->Zp[i] = c->sch_peq[i] / c->ni[i];
            continue;
        }
        arg = clampd((c->psi_neu[i] + c->u_off[i]) / Vt, -700.0, 700.0);
        c->psi[i] = c->psi_neu[i];
        c->Yn[i] = exp(arg);
        c->Zp[i] = exp(-arg);
    }
    pvk2d_apply_pins(c, 0.0, c->psi, c->Yn, c->Zp);
    pvk2d_init_inactive(c);
    if (c->init_mode >= PVK2D_INIT_NEUTRAL_POISSON &&
        c->Yn_frz && c->Zp_frz) {
        /* 冻结载流子的 2D Poisson 预解：只让 ψ 在横向结/介质区松弛，
         * 载流子保持中性初值（Gummel 刷新会放大高掺杂节点的电荷，
         * 实测不稳定，见 docs/2d-abi-phase2.md §5）。 */
        int it = 0;
        double res = INFINITY;
        memcpy(c->Yn_frz, c->Yn, sizeof(double) * (size_t)N);
        memcpy(c->Zp_frz, c->Zp, sizeof(double) * (size_t)N);
        c->poisson_only = 1;
        pvk2d_newton(c, 0.0, c->G, c->psi, c->Yn, c->Zp, 30, 1e-10,
                     &res, &it);
        c->poisson_only = 0;
        if (getenv("PVK2D_DEBUG"))
            fprintf(stderr, "[pvk2d] neutral+poisson pre-solve it=%d res=%.2e\n",
                    it, res);
        pvk2d_apply_pins(c, 0.0, c->psi, c->Yn, c->Zp);
        pvk2d_init_inactive(c);
    }
    c->have_state = 1;
    c->need_seed = 1;
    return PVK_OK;
}

static int pvk2d_compute_equilibrium(pvk2d_ctx* c) {
    int ny = c->ny, nx = c->nx, n = c->N, i, j, it, lo;
    double Vt = c->Vt, q = PVK2D_Q;
    double *psi1, *am, *ap, *res, *du, *lo_a, *diag, *up_a;
    int iL = c->iL, iR = c->iR;

    if (c->init_mode != PVK2D_INIT_COLUMN1D)
        return pvk2d_compute_equilibrium_neutral(c);
    if (!c->psi) return PVK_EAPI;
    psi1 = (double*)pvk2d_alloc(sizeof(double) * (size_t)ny);
    res = (double*)pvk2d_alloc(sizeof(double) * (size_t)ny);
    du = (double*)pvk2d_alloc(sizeof(double) * (size_t)ny);
    am = (double*)pvk2d_alloc(sizeof(double) * (size_t)ny);
    ap = (double*)pvk2d_alloc(sizeof(double) * (size_t)ny);
    lo_a = (double*)pvk2d_alloc(sizeof(double) * (size_t)ny);
    diag = (double*)pvk2d_alloc(sizeof(double) * (size_t)ny);
    up_a = (double*)pvk2d_alloc(sizeof(double) * (size_t)ny);
    if (!psi1 || !res || !du || !am || !ap || !lo_a || !diag || !up_a) {
        free(psi1); free(res); free(du); free(am); free(ap);
        free(lo_a); free(diag); free(up_a);
        return PVK_EMEM;
    }

    {
        int kR = (iR + 1 < ny ? iR + 1 : ny - 1) * nx;
        double pt = c->psi_neu[0], pb = c->psi_neu[kR];
        for (j = 0; j < ny; ++j)
            psi1[j] = pt + (pb - pt) * (ny > 1 ? (double)j / (ny - 1) : 0.0);
        for (j = 0; j <= iL; ++j) psi1[j] = c->psi_neu[j * nx];
        for (j = iR + 1; j < ny; ++j) psi1[j] = pb;
    }

    for (j = 0; j < ny - 1; ++j) {
        double h = c->y[j + 1] - c->y[j];
        if (h < 1e-30) h = 1e-30;
        ap[j] = 0.5 * (c->eps[(j + 1) * nx] + c->eps[j * nx]) / h;
        am[j] = ap[j];
    }
    for (j = 1; j < ny; ++j) am[j] = ap[j - 1];

    lo = (iL > 0) ? iL : 1;
    for (it = 0; it < 200; ++it) {
        int m = iR - lo + 1, k;
        double dmax = 0.0;
        for (j = lo; j <= iR; ++j) {
            double arg = (psi1[j] + c->u_off[j * nx]) / Vt;
            double nn, pp;
            int kk = j * nx;
            arg = clampd(arg, -700.0, 700.0);
            nn = c->ni[kk] * exp(arg);
            pp = c->ni[kk] * exp(-arg);
            double Qt = 0.0, dQdpsi = 0.0;
            if (c->trap_charge && c->trap_idx && c->trap_idx[kk] >= 0) {
                double Rt, Qt0, Rt1, Qt1, Rt2, Qt2;
                double hn = fmax(fabs(nn) * 1e-3, 1e-30);
                double hp = fmax(fabs(pp) * 1e-3, 1e-30);
                pvk2d_trap_eval(c, kk, nn, pp, &Rt, &Qt0);
                pvk2d_trap_eval(c, kk, nn + hn, pp, &Rt1, &Qt1);
                pvk2d_trap_eval(c, kk, nn, pp + hp, &Rt2, &Qt2);
                (void)Rt; (void)Rt1; (void)Rt2;
                Qt = Qt0;
                double dQdn = (Qt1 - Qt0) / hn;
                double dQdp = (Qt2 - Qt0) / hp;
                dQdpsi = dQdn * (nn / Vt) - dQdp * (pp / Vt);
            }
            if (c->dos && c->dos_idx && c->dos_idx[kk] >= 0
                    && c->dos_idx[kk] < c->n_dos) {
                double Qd = pvk2d_dos_q(c, kk, nn, pp);
                if (Qd != 0.0) {
                    double hn = fmax(fabs(nn) * 1e-3, 1e-30);
                    double hp = fmax(fabs(pp) * 1e-3, 1e-30);
                    double Qdn = (pvk2d_dos_q(c, kk, nn + hn, pp) - Qd) / hn;
                    double Qdp = (pvk2d_dos_q(c, kk, nn, pp + hp) - Qd) / hp;
                    Qt += Qd;
                    dQdpsi += Qdn * (nn / Vt) - Qdp * (pp / Vt);
                }
            }
            double ct = pp - nn + (c->Nd[kk] - c->Na[kk]) + Qt;
            /* 平衡态沿第 0 列求解（与 Nd/Na 同口径）；离子电荷为常数项。 */
            if (c->ion_enable && c->ion_c) ct += c->ion_z * c->ion_c[kk];
            res[j] = (am[j] + ap[j]) * psi1[j] - am[j] * psi1[j - 1]
                     - ap[j] * psi1[j + 1]
                     - q * ct * c->dyw[j];
            diag[j] = am[j] + ap[j] + q * c->dyw[j] * (nn + pp) / Vt
                      - q * dQdpsi * c->dyw[j];
            lo_a[j] = -am[j];
            up_a[j] = -ap[j];
        }
        /* Thomas */
        for (k = 0; k < m; ++k) {
            int jj = lo + k;
            double w = (k > 0) ? (lo_a[jj] / diag[jj - 1]) : 0.0;
            double dd = diag[jj] - ((k > 0) ? up_a[jj - 1] * w : 0.0);
            if (fabs(dd) < 1e-300) dd = 1e-300;
            diag[jj] = dd;
            res[jj] = -res[jj] - ((k > 0) ? res[jj - 1] * w : 0.0);
        }
        for (k = m - 1; k >= 0; --k) {
            int jj = lo + k;
            double s = res[jj];
            if (k < m - 1) s -= up_a[jj] * du[jj + 1];
            du[jj] = s / diag[jj];
        }
        for (j = lo; j <= iR; ++j) {
            double d = clampd(du[j], -0.3, 0.3);
            psi1[j] += d;
            if (fabs(d) > dmax) dmax = fabs(d);
        }
        if (dmax < 1e-11) break;
    }

    for (j = 0; j < ny; ++j) {
        double arg = clampd((psi1[j] + c->u_off[j * nx]) / Vt, -700.0, 700.0);
        for (i = 0; i < nx; ++i) {
            int idx = j * nx + i;
            c->psi[idx] = psi1[j];
            c->Yn[idx] = exp(arg);
            c->Zp[idx] = exp(-arg);
        }
    }
    pvk2d_apply_pins(c, 0.0, c->psi, c->Yn, c->Zp);
    pvk2d_init_inactive(c);
    c->have_state = 1;
    c->need_seed = 1;

    free(psi1); free(res); free(du); free(am); free(ap);
    free(lo_a); free(diag); free(up_a);
    (void)n;
    return PVK_OK;
}

/* ------------------------------------------------------------------ */
/* Newton                                                              */
/* ------------------------------------------------------------------ */

static double residual_max_scaled(pvk2d_ctx* c, const double* R) {
    int r;
    double m = 0.0;
    for (r = 0; r < c->n3; ++r) {
        double v = fabs(R[r] / c->srow[r]);
        if (v > m) m = v;
    }
    return m;
}

/* conmob：经验载流子密度增强（不是 Atlas CONMOB 复刻）。
 * Atlas CONMOB 是 Si/GaAs 的掺杂-迁移率查表（随掺杂降低）；
 * 默认 mu_max=50/nref=3e17/alpha=1 是 HQ041 标定值，不是材料表。 */
static double pvk2d_conmob_mu(double mu0, double N, double nref,
                              double alpha, double mu_max) {
    if (!(mu0 > 0.0)) return mu0;
    if (!isfinite(N) || N < 0.0) N = 0.0;
    if (N > 1e25) N = 1e25;
    if (!(nref > 0.0)) nref = 3e17;
    if (!(alpha > 0.0)) alpha = 1.0;
    if (!(mu_max > mu0)) mu_max = mu0;
    double f = N / (N + nref);
    double mu = mu0 + (mu_max - mu0) * pow(f, alpha);
    return (isfinite(mu) && mu > 0.0) ? mu : mu0;
}

static void pvk2d_update_mobilities(pvk2d_ctx* c,
                                    const double* Yn, const double* Zp) {
    if (!c->conmob) return;
    for (int i = 0; i < c->N; ++i) {
        if (!c->conmob_mask[i]) continue;
        double n = c->ni[i] * Yn[i];
        double p = c->ni[i] * Zp[i];
        double N = fmax(fabs(n), fabs(p));
        c->mun[i] = pvk2d_conmob_mu(c->mun0[i], N,
                                    c->nref_n, c->alpha_n, c->mu_max_n);
        c->mup[i] = pvk2d_conmob_mu(c->mup0[i], N,
                                    c->nref_p, c->alpha_p, c->mu_max_p);
    }
}

static int pvk2d_newton(pvk2d_ctx* c, double V, const double* G,
                        double* psi, double* Yn, double* Zp,
                        int maxit, double tol, double* res_out, int* it_out) {
    int N = c->N, it, i, r;
    int stagnant = 0;
    int lin_ok = -1, approx = 0;
    int banded = c->banded;
    pvk2d_apply_pins(c, V, psi, Yn, Zp);
    for (it = 0; it < maxit; ++it) {
        double base, lam, upd, upd_full, rt = INFINITY;
        int got = 0, ls;
        if (c->conmob) pvk2d_update_mobilities(c, Yn, Zp);
        pvk2d_assemble(c, V, G, psi, Yn, Zp, c->rhs, 1);
        pvk2d_scale_cols(c, Yn, Zp);
        if (getenv("PVK2D_DEBUG") && it == 0 && V == 0.0 && c->ny > 25) {
            int row = c->N + 25 * c->nx + 3, p;
            fprintf(stderr, "[pvk2d] rowdump Yn(25,3):");
            for (p = c->rowptr[row]; p < c->rowptr[row + 1]; ++p)
                fprintf(stderr, " (%d,%.3e)", c->col[p], c->val[p]);
            fprintf(stderr, "\n");
        }
        for (r = 0; r < c->n3; ++r) {
            double m = 0.0;
            int p;
            for (p = c->rowptr[r]; p < c->rowptr[r + 1]; ++p)
                if (fabs(c->val[p]) > m) m = fabs(c->val[p]);
            c->srow[r] = (m > 1e-300) ? m : 1e-300;
            c->rhs[r] = -c->rhs[r] / c->srow[r];      /* 解 J·du = −R */
            for (p = c->rowptr[r]; p < c->rowptr[r + 1]; ++p)
                c->val[p] /= c->srow[r];
        }
        base = 0.0;
        int rw0 = 0;
        for (r = 0; r < c->n3; ++r) {
            double v = fabs(c->rhs[r]);
            if (v > base) { base = v; rw0 = r; }
        }
        pvk2d_ilu0(c);
        approx = 0;
        int direct_ok = 0;
        if (banded == 2) {
            /* B29：带状 LU 优先（结构网格 O(n·bw²) 直接解，精确 Newton 方向） */
            lin_ok = pvk2d_banded_solve(c);
            if (lin_ok == 0) {
                direct_ok = 1;
                if (getenv("PVK2D_DEBUG"))
                    fprintf(stderr, "[pvk2d] banded-first -> 0 (tr=%.2e)\n",
                            pvk2d_lin_rel(c, c->du));
            } else {
                lin_ok = -1;
            }
        }
        if (!direct_ok)
            lin_ok = pvk2d_bicgstab(c, c->rhs, c->du, 800, 1e-12, 0);
        if (lin_ok < 0) {
            /* 停滞时先用当前残差作新影子残差重启一次 */
            lin_ok = pvk2d_bicgstab(c, c->rhs, c->du, 800, 1e-12, 1);
            if (getenv("PVK2D_DEBUG"))
                fprintf(stderr, "[pvk2d] bicgstab restart -> %d (tr=%.2e)\n",
                        lin_ok, pvk2d_lin_rel(c, c->du));
        }
        if (lin_ok < 0 && banded && banded != 2) {
            lin_ok = pvk2d_banded_solve(c);
            if (getenv("PVK2D_DEBUG"))
                fprintf(stderr, "[pvk2d] banded -> %d (tr=%.2e)\n",
                        lin_ok, pvk2d_lin_rel(c, c->du));
        }
        if (lin_ok < 0) {
            /* 高偏压病态 Jacobian：ILU0-BiCGSTAB 会停滞（FG010 在 1.13 V
             * 起 800 步只到 8.6e-4）。先看它的部分解是否已够用（非精确
             * Newton，相对残差 ≤1e-2 就接受）；不够再退 GMRES(40)+ILU0、
             * GMRES(40)+对角预条件；都不行就用 ILU 预条件方向。 */
            double tr = pvk2d_lin_rel(c, c->du);
            if (getenv("PVK2D_DEBUG"))
                fprintf(stderr, "[pvk2d] bicgstab fail tr=%.2e, try GMRES\n", tr);
            if (tr > 1e-2) {
                lin_ok = pvk2d_gmres(c, c->rhs, c->du, 40, 600, 1e-10, 1);
                if (lin_ok < 0)
                    lin_ok = pvk2d_gmres(c, c->rhs, c->du, 40, 600, 1e-8, 0);
                tr = pvk2d_lin_rel(c, c->du);
                if (getenv("PVK2D_DEBUG"))
                    fprintf(stderr, "[pvk2d] GMRES rel=%.2e\n", tr);
            }
            if (lin_ok < 0 && tr > 1e-2) {
                /* 小系统最后退直接解（n3 ≤ 1800），近 Voc 病态时最稳 */
                lin_ok = pvk2d_dense_lu(c, c->rhs, c->du);
                tr = pvk2d_lin_rel(c, c->du);
                if (getenv("PVK2D_DEBUG"))
                    fprintf(stderr, "[pvk2d] dense LU -> %d (rel=%.2e)\n",
                            lin_ok, tr);
            }
            if (lin_ok < 0) {
                if (tr <= 1e-2) {
                    approx = 1;         /* 部分解作非精确 Newton 步 */
                } else {
                    pvk2d_ilu_solve(c, c->rhs, c->du);
                    approx = 1;
                }
            }
            if (getenv("PVK2D_DEBUG"))
                fprintf(stderr, "[pvk2d] linear fallback: %s (base=%.2e)\n",
                        approx ? "approx step" : "exact ok", base);
        }
        /* 迭代精化：病态系统下 ILU-BiCGSTAB 的残差不足以保证分量精度 */
        if (!approx) {
            int ref;
            for (ref = 0; ref < 4; ++ref) {
                double num = 0.0, den = 0.0;
                matvec(c, c->du, c->rbuf);
                for (i = 0; i < c->n3; ++i) {
                    c->rbuf[i] = c->rhs[i] - c->rbuf[i];
                    num += c->rbuf[i] * c->rbuf[i];
                    den += c->rhs[i] * c->rhs[i];
                }
                if (sqrt(num / fmax(den, 1e-300)) < 1e-13) break;
                if (pvk2d_bicgstab(c, c->rbuf, c->du2, 400, 1e-13, 0) < 0) break;
                for (i = 0; i < c->n3; ++i) c->du[i] += c->du2[i];
            }
            if (getenv("PVK2D_DEBUG")) {
                double num = 0.0, den = 0.0;
                matvec(c, c->du, c->rbuf);
                for (i = 0; i < c->n3; ++i) {
                    double d = c->rhs[i] - c->rbuf[i];
                    num += d * d; den += c->rhs[i] * c->rhs[i];
                }
                fprintf(stderr, "[pvk2d]   refine true_rel=%.2e\n",
                        sqrt(num / fmax(den, 1e-300)));
            }
        }
        if (getenv("PVK2D_DEBUG")) {
            double mp = 0.0, my = 0.0, mz = 0.0;
            int ip = 0, iy = 0, iz = 0;
            for (i = 0; i < N; ++i) {
                if (fabs(c->du[i]) > mp) { mp = fabs(c->du[i]); ip = i; }
                if (fabs(c->du[N + i]) > my) { my = fabs(c->du[N + i]); iy = i; }
                if (fabs(c->du[2 * N + i]) > mz) { mz = fabs(c->du[2 * N + i]); iz = i; }
            }
            fprintf(stderr, "[pvk2d] it=%d base=%.2e (blk=%d j=%d i=%d) V=%.3f "
                    "du: |dpsi|=%.2e Vt|dlnY|=%.2e Vt|dlnZ|=%.2e "
                    "(psi %d,%d; Y %d,%d; Z %d,%d)\n",
                    it, base, rw0 / c->N, (rw0 % c->N) / c->nx,
                    (rw0 % c->N) % c->nx, V, mp, c->Vt * my, c->Vt * mz,
                    ip / c->nx, ip % c->nx, iy / c->nx, iy % c->nx,
                    iz / c->nx, iz % c->nx);
        }
        /* 保留未裁剪方向：逐分量裁剪失败时改沿该方向整体缩放 */
        memcpy(c->du2, c->du, sizeof(double) * (size_t)c->n3);
        for (i = 0; i < N; ++i) {
            c->du[i] = clampd(c->du[i], -0.3, 0.3);
            c->du[N + i] = clampd(c->du[N + i], -30.0, 30.0);
            c->du[2 * N + i] = clampd(c->du[2 * N + i], -30.0, 30.0);
        }
        upd_full = 0.0;
        for (i = 0; i < N; ++i) {
            double a = fabs(c->du[i]);
            double b = c->Vt * fabs(c->du[N + i]);
            double d = c->Vt * fabs(c->du[2 * N + i]);
            if (a > upd_full) upd_full = a;
            if (b > upd_full) upd_full = b;
            if (d > upd_full) upd_full = d;
        }
        lam = 1.0;
        {
            for (i = 0; i < N; ++i) {
                c->psi_bak[i] = psi[i];
                c->Yn_bak[i] = Yn[i];
                c->Zp_bak[i] = Zp[i];
            }
            for (ls = 0; ls < 12; ++ls) {
                for (i = 0; i < N; ++i) {
                    psi[i] = c->psi_bak[i] + lam * c->du[i];
                    Yn[i] = c->Yn_bak[i] * exp(lam * c->du[N + i]);
                    Zp[i] = c->Zp_bak[i] * exp(lam * c->du[2 * N + i]);
                }
                pvk2d_apply_pins(c, V, psi, Yn, Zp);
                pvk2d_assemble(c, V, G, psi, Yn, Zp, c->rtmp, 0);
                rt = residual_max_scaled(c, c->rtmp);
                if (getenv("PVK2D_DEBUG") && it == 0) {
                    int rw = 0, rr;
                    double mv = 0.0;
                    for (rr = 0; rr < c->n3; ++rr) {
                        double v = fabs(c->rtmp[rr] / c->srow[rr]);
                        if (v > mv) { mv = v; rw = rr; }
                    }
                    fprintf(stderr, "[pvk2d]   lam=%.3f rt=%.3e (base %.2e) "
                            "worst blk=%d node j=%d i=%d\n", lam, rt, base,
                            rw / c->N, (rw % c->N) / c->nx, (rw % c->N) % c->nx);
                    if (lam == 0.25 && c->ny > 25) {
                        int q1 = 25 * c->nx + 3, q2 = 25 * c->nx + 9;
                        fprintf(stderr, "[pvk2d]     Yn(25,3): R=%.4e srow=%.4e | "
                                "Yn(25,9): R=%.4e srow=%.4e | "
                                "Yn(25,0) val=%.3e Zp=%.3e\n",
                                c->rtmp[c->N + q1], c->srow[c->N + q1],
                                c->rtmp[c->N + q2], c->srow[c->N + q2],
                                Yn[q1], Zp[q1]);
                    }
                }
                if (isfinite(rt) && (rt <= base || rt < 1e-30)) { got = 1; break; }
                lam *= 0.5;
            }
            if (!got) {
                /* 逐分量裁剪会破坏 Newton 方向：极端贫化节点需要 Δln≈50，
                 * 而线性化在其它节点给出 1e14+ 的垃圾分量，裁剪后的方向
                 * 已不是下降方向。改沿未裁剪方向整体缩放（ψ≤0.5 V、
                 * ln≤3 每步，再线搜索）——小步长下必为下降方向。 */
                double ap = 0.0, ay = 0.0, az = 0.0, lam0, rawfull;
                int g2;
                for (i = 0; i < N; ++i) {
                    double a = fabs(c->du2[i]);
                    double b = fabs(c->du2[N + i]);
                    double d = fabs(c->du2[2 * N + i]);
                    if (a > ap) ap = a;
                    if (b > ay) ay = b;
                    if (d > az) az = d;
                }
                rawfull = ap;
                if (c->Vt * ay > rawfull) rawfull = c->Vt * ay;
                if (c->Vt * az > rawfull) rawfull = c->Vt * az;
                lam0 = 1.0;
                if (0.5 / (ap > 1e-30 ? ap : 1e-30) < lam0)
                    lam0 = 0.5 / (ap > 1e-30 ? ap : 1e-30);
                if (3.0 / (ay > 1e-30 ? ay : 1e-30) < lam0)
                    lam0 = 3.0 / (ay > 1e-30 ? ay : 1e-30);
                if (3.0 / (az > 1e-30 ? az : 1e-30) < lam0)
                    lam0 = 3.0 / (az > 1e-30 ? az : 1e-30);
                lam = lam0;
                for (g2 = 0; g2 < 24; ++g2) {
                    for (i = 0; i < N; ++i) {
                        psi[i] = c->psi_bak[i] + lam * c->du2[i];
                        Yn[i] = c->Yn_bak[i] * exp(lam * c->du2[N + i]);
                        Zp[i] = c->Zp_bak[i] * exp(lam * c->du2[2 * N + i]);
                    }
                    pvk2d_apply_pins(c, V, psi, Yn, Zp);
                    pvk2d_assemble(c, V, G, psi, Yn, Zp, c->rtmp, 0);
                    rt = residual_max_scaled(c, c->rtmp);
                    if (isfinite(rt) && (rt <= base || rt < 1e-30)) {
                        got = 1;
                        upd_full = rawfull;
                        break;
                    }
                    lam *= 0.5;
                }
                if (!got) {
                    /* 回滚本步 */
                    for (i = 0; i < N; ++i) {
                        psi[i] = c->psi_bak[i];
                        Yn[i] = c->Yn_bak[i];
                        Zp[i] = c->Zp_bak[i];
                    }
                    *res_out = base; *it_out = it;
                    return 0;
                }
            }
        }
        if (!isfinite(rt) || !isfinite(upd_full)) return 0;
        if (rt < 1e-30) rt = 1e-30;
        upd = lam * upd_full;
        *res_out = rt; *it_out = it + 1;
        /* B38：NaN/Inf 守卫。NaN 传播后 (NaN < tol) 为假，但 sch/ust 的
         * (rt < 1e-8)/(rt < 1e-7) 在 rt 钳位后可能误判；rt/upd 或状态非
         * 有限时直接判失败（不把坏解当收敛；E4.30：WY009 Cu2O 9e20 假收敛
         * rc=0 res=1.1e-16 但 state 全 NaN）。 */
        {
            int fi;
            for (fi = 0; fi < N; ++fi) {
                if (!isfinite(psi[fi]) || !isfinite(Yn[fi]) || !isfinite(Zp[fi]))
                    return 0;
            }
        }
        if (c->sch_mask && rt < 1e-8) return 1;
        if (c->ust_mask && c->ust_scale > 0.0 && rt < 1e-7) return 1;   /* B33：UST 残差平台 */
        if (upd < tol) return 1;
        if (rt < 1e-13) return 1;
        if (rt >= base * (1.0 - 1e-6)) ++stagnant; else stagnant = 0;
        if (stagnant >= 12) return 0;
    }
    return 0;
}

/* ------------------------------------------------------------------ */
/* 电流                                                                */
/* ------------------------------------------------------------------ */

static double pvk2d_current(pvk2d_ctx* c) {
    int nx = c->nx, e, m = c->iR - c->iL;
    double sum = 0.0;
    if (m <= 0) return 0.0;
    pvk2d_compute_edges(c, c->psi);
    {
        /* 每个内部层 j∈[iL,iR) 的 y 边电流之和，再对层取平均 */
        double* per = (double*)pvk2d_alloc(sizeof(double) * (size_t)m);
        if (!per) return 0.0;
        for (e = 0; e < c->nye; ++e) {
            pvk2d_edge* ed = &c->ye[e];
            int j0 = ed->k0 / nx;
            if (c->active && (!c->active[ed->k0] || !c->active[ed->k1]))
                continue;
            if (j0 < c->iL || j0 >= c->iR) continue;
            {
                double Jn = ed->cn * c->Yn[ed->k1] - ed->an * c->Yn[ed->k0];
                double Jp = ed->bp * c->Zp[ed->k0] - ed->ap * c->Zp[ed->k1];
                per[j0 - c->iL] += Jn + Jp;
            }
        }
        for (e = 0; e < m; ++e) sum += per[e];
        sum /= (double)m;
        free(per);
    }
    return -sum / c->width;
}

/* ------------------------------------------------------------------ */
/* 公开 API                                                            */
/* ------------------------------------------------------------------ */

int pvk2d_abi_version(void) { return PVK2D_ABI_VERSION; }

unsigned pvk2d_capabilities(void) {
    return (unsigned)(PVK2D_CAP_INIT_MODE | PVK2D_CAP_SET_STATE |
                      PVK2D_CAP_ACTIVE | PVK2D_CAP_IFACE_SRV |
                      PVK2D_CAP_BANDED | PVK2D_CAP_BANDED_FIRST |
                      PVK2D_CAP_SCHOTTKY | PVK2D_CAP_UST |
                      PVK2D_CAP_FLOAT_RECOM);
}

int pvk2d_set_init_mode(pvk2d_ctx* c, int mode) {
    if (!c) return PVK_EINVAL;
    if (mode != PVK2D_INIT_COLUMN1D && mode != PVK2D_INIT_NEUTRAL &&
        mode != PVK2D_INIT_NEUTRAL_POISSON)
        return PVK_EINVAL;
    c->init_mode = mode;
    c->have_state = 0;
    c->need_seed = 0;
    return PVK_OK;
}

pvk2d_ctx* pvk2d_create(void) {
    pvk2d_ctx* c = (pvk2d_ctx*)pvk2d_alloc(sizeof(pvk2d_ctx));
    if (c) {
        c->err[0] = '\0';
        c->trap_scale = 1.0;
        c->banded = 0;
        c->ust_scale = 1.0;
    }
    return c;
}

void pvk2d_destroy(pvk2d_ctx* c) {
    if (!c) return;
    pvk2d_free_arrays(c);
    free(c);
}

int pvk2d_last_error(pvk2d_ctx* c, char* buf, int buflen) {
    int n;
    if (!c || !buf || buflen <= 0) return 0;
    n = (int)strlen(c->err);
    if (n >= buflen) n = buflen - 1;
    memcpy(buf, c->err, (size_t)n);
    buf[n] = '\0';
    return n + 1;
}

int pvk2d_set_trap_scale(pvk2d_ctx* c, double scale) {
    if (!c) return PVK_EAPI;
    c->trap_scale = clampd(scale, 0.0, 1.0);
    return PVK_OK;
}

int pvk2d_equilibrium(pvk2d_ctx* c) {
    if (!c || !c->psi) return PVK_EAPI;
    return pvk2d_compute_equilibrium(c);
}

int pvk2d_solve(pvk2d_ctx* c, double V, pvk2d_info* info) {
    int it = 0;
    double res = INFINITY;
    int ok;
    double *sp = NULL, *sy = NULL, *sz = NULL;
    if (!c || !c->psi) return PVK_EAPI;
    if (!c->have_state) {
        int rc = pvk2d_compute_equilibrium(c);
        if (rc != PVK_OK) return rc;
    }
    int from_eq = c->need_seed;      /* 本次是否从平衡态冷启动 */
    if (c->need_seed) {
        /* 光生载流子初值（只改初值）：n≈G·τ */
        c->need_seed = 0;
        if (c->G && c->gen) {
            int i;
            double gmax = 0.0;
            for (i = 0; i < c->N; ++i) if (c->G[i] > gmax) gmax = c->G[i];
            if (gmax > 0.0) {
                for (i = 0; i < c->N; ++i) {
                    if (!c->gen[i] || c->G[i] <= 0.0) continue;
                    {
                        double nq = c->G[i] * c->taun[i] / c->ni[i];
                        double pq = c->G[i] * c->taup[i] / c->ni[i];
                        if (c->Yn[i] < nq) c->Yn[i] = nq;
                        if (c->Zp[i] < pq) c->Zp[i] = pq;
                    }
                }
                pvk2d_apply_pins(c, V, c->psi, c->Yn, c->Zp);
            }
        }
    }
    /* 失败回滚：记录本次求解前的状态，所有尝试都失败时恢复，
     * 避免坏解污染后续偏压（与 Python fv2d.solve_iv 的暖启动回滚同口径）。 */
    sp = (double*)pvk2d_alloc(sizeof(double) * (size_t)c->N);
    sy = (double*)pvk2d_alloc(sizeof(double) * (size_t)c->N);
    sz = (double*)pvk2d_alloc(sizeof(double) * (size_t)c->N);
    if (!sp || !sy || !sz) {
        free(sp); free(sy); free(sz);
        return PVK_EMEM;
    }
    memcpy(sp, c->psi, sizeof(double) * (size_t)c->N);
    memcpy(sy, c->Yn, sizeof(double) * (size_t)c->N);
    memcpy(sz, c->Zp, sizeof(double) * (size_t)c->N);
    ok = pvk2d_newton(c, V, c->G, c->psi, c->Yn, c->Zp, 80, 1e-9, &res, &it);
    if (!ok && c->sch_mask && res < 1e-8) {
        /* B32：Schottky 强耗尽层 Jacobian 条件数大（Robin/边 SG 比 ~1e3），
         * 带状直解残差 ~1e-11 放大后步长判据失效，残差会停在 ~1e-8 平台；
         * 行均衡残差 <1e-8 已远低于物理精度，直接接受。 */
        ok = 1;
    }
    if (!ok && c->ust_mask && c->ust_scale > 0.0 && res < 1e-7) {
        /* B33：UST 残差平台 ~1e-8–1e-7；仅 ust_mask 打开且 ust_scale>0 时
         * 生效，默认/scale=0 路径不受影响。 */
        ok = 1;
    }
    if (!ok && from_eq && c->G) {
        /* 光强 ramp 回退（与 Python fv2d.solve 同一序列）：从平衡态按
         * 1e-10…1 的几何序列逐步升光强，每步暖启动。细化网格下首步全光照
         * 的线性化跨 20+ 个量级，直接解会失败；逐步升光强每步跨 ~1 个
         * 量级，稳定收敛。 */
        double* gs = (double*)pvk2d_alloc(sizeof(double) * (size_t)c->N);
        int k, ramp_ok = 1;
        if (!gs) return PVK_EMEM;
        if (pvk2d_compute_equilibrium(c) != PVK_OK) {
            ramp_ok = 0;
        }
        for (k = 0; k < 11 && ramp_ok; ++k) {
            double alpha = pow(10.0, -10.0 + (double)k);
            int i;
            for (i = 0; i < c->N; ++i) gs[i] = c->G[i] * alpha;
            if (!pvk2d_newton(c, V, gs, c->psi, c->Yn, c->Zp,
                              80, 1e-9, &res, &it)) {
                ramp_ok = 0;
            }
        }
        free(gs);
        c->need_seed = 0;
        ok = ramp_ok;
    }
    if (!ok) {
        /* 回滚到本次求解前的状态（失败点不污染后续偏压） */
        memcpy(c->psi, sp, sizeof(double) * (size_t)c->N);
        memcpy(c->Yn, sy, sizeof(double) * (size_t)c->N);
        memcpy(c->Zp, sz, sizeof(double) * (size_t)c->N);
    }
    free(sp); free(sy); free(sz);
    if (info) {
        info->n_node = c->N;
        info->J_mA_cm2 = ok ? pvk2d_current(c) * 1e3 : 0.0;
        info->converged = ok;
        info->residual = res;
        info->iterations = it;
        info->v_applied = V;
    }
    if (!ok) {
        char buf[128];
        snprintf(buf, sizeof(buf), "Newton failed at V=%.4f (it=%d res=%.2e)", V, it, res);
        pvk2d_seterr(c, buf);
        return PVK_ECONV;
    }
    return PVK_OK;
}

int pvk2d_get_state(pvk2d_ctx* c, double* psi, double* Yn, double* Zp) {
    if (!c || !c->psi) return PVK_EAPI;
    if (psi) memcpy(psi, c->psi, sizeof(double) * (size_t)c->N);
    if (Yn) memcpy(Yn, c->Yn, sizeof(double) * (size_t)c->N);
    if (Zp) memcpy(Zp, c->Zp, sizeof(double) * (size_t)c->N);
    return PVK_OK;
}

int pvk2d_set_state(pvk2d_ctx* c,
                    const double* psi, const double* Yn, const double* Zp) {
    int i;
    if (!c || !c->psi || !c->Yn || !c->Zp) return PVK_EAPI;
    if (!psi && !Yn && !Zp) return PVK_EINVAL;
    for (i = 0; i < c->N; ++i) {
        if (psi && !isfinite(psi[i])) return PVK_EINVAL;
        if (Yn && (!isfinite(Yn[i]) || !(Yn[i] > 0.0))) return PVK_EINVAL;
        if (Zp && (!isfinite(Zp[i]) || !(Zp[i] > 0.0))) return PVK_EINVAL;
    }
    if (psi) memcpy(c->psi, psi, sizeof(double) * (size_t)c->N);
    if (Yn) memcpy(c->Yn, Yn, sizeof(double) * (size_t)c->N);
    if (Zp) memcpy(c->Zp, Zp, sizeof(double) * (size_t)c->N);
    pvk2d_apply_pins(c, 0.0, c->psi, c->Yn, c->Zp);
    pvk2d_init_inactive(c);
    c->have_state = 1;
    c->need_seed = 0;
    return PVK_OK;
}

int pvk2d_set_active(pvk2d_ctx* c, const unsigned char* active) {
    int i, na = 0;
    if (!c || !c->psi) return PVK_EAPI;       /* 须先 set_mesh */
    if (active) {
        for (i = 0; i < c->N; ++i) na += active[i] ? 1 : 0;
        if (na < 1) {
            pvk2d_seterr(c, "active mask disables all nodes");
            return PVK_EINVAL;
        }
    }
    free(c->active);
    c->active = NULL;
    if (active) {
        c->active = (unsigned char*)pvk2d_alloc((size_t)c->N);
        if (!c->active) return PVK_EMEM;
        for (i = 0; i < c->N; ++i) c->active[i] = active[i] ? 1 : 0;
    }
    c->have_state = 0;
    c->need_seed = 0;
    return PVK_OK;
}

int pvk2d_set_iface_srv(pvk2d_ctx* c, int n, const int* rows,
                        const double* sn, const double* sp) {
    int k;
    if (!c || !c->psi) return PVK_EAPI;       /* 须先 set_mesh */
    if (n < 0 || n > 8) {
        pvk2d_seterr(c, "iface_srv n out of range");
        return PVK_EINVAL;
    }
    if (n > 0 && (!rows || !sn || !sp)) return PVK_EINVAL;
    for (k = 0; k < n; ++k) {
        if (rows[k] < 0 || rows[k] >= c->ny) {
            pvk2d_seterr(c, "iface_srv row out of range");
            return PVK_EINVAL;
        }
        if (!(sn[k] > 0.0) || !(sp[k] > 0.0) ||
            !isfinite(sn[k]) || !isfinite(sp[k]))
            return PVK_EINVAL;
    }
    c->iface_srv_n = n;
    for (k = 0; k < n; ++k) {
        c->iface_srv_row[k] = rows[k];
        c->iface_srv_sn[k] = sn[k];
        c->iface_srv_sp[k] = sp[k];
    }
    c->have_state = 0;
    c->need_seed = 0;
    return PVK_OK;
}

int pvk2d_set_banded(pvk2d_ctx* c, int on) {
    if (!c) return PVK_EINVAL;
    c->banded = on ? 1 : 0;
    return PVK_OK;
}

int pvk2d_set_banded_mode(pvk2d_ctx* c, int mode) {
    if (!c) return PVK_EINVAL;
    if (mode < 0 || mode > 2) return PVK_EINVAL;
    c->banded = mode;
    return PVK_OK;
}

/* B32（ABI 9）：Schottky 接触电流边界（opt-in，默认 sch_mask=NULL 关闭）。 */
int pvk2d_set_schottky(pvk2d_ctx* c, const unsigned char* mask,
                       const double* psi_s0, const double* neq,
                       const double* peq, const double* vsurn,
                       const double* vsurp) {
    int i, n = 0;
    if (!c || !c->psi) return PVK_EAPI;       /* 须先 set_mesh */
    if (mask) {
        if (!psi_s0 || !neq || !peq || !vsurn || !vsurp) {
            pvk2d_seterr(c, "schottky arrays missing");
            return PVK_EINVAL;
        }
        for (i = 0; i < c->N; ++i) {
            if (!mask[i]) continue;
            ++n;
            if (!isfinite(psi_s0[i]) || !isfinite(neq[i]) || !isfinite(peq[i]) ||
                !isfinite(vsurn[i]) || !isfinite(vsurp[i]) ||
                neq[i] < 0.0 || peq[i] < 0.0 ||
                vsurn[i] < 0.0 || vsurp[i] < 0.0) {
                pvk2d_seterr(c, "schottky array invalid");
                return PVK_EINVAL;
            }
        }
        if (n < 1) {
            pvk2d_seterr(c, "schottky mask empty");
            return PVK_EINVAL;
        }
    }
    free(c->sch_mask); c->sch_mask = NULL;
    free(c->sch_psi0); c->sch_psi0 = NULL;
    free(c->sch_neq); c->sch_neq = NULL;
    free(c->sch_peq); c->sch_peq = NULL;
    free(c->sch_vsn); c->sch_vsn = NULL;
    free(c->sch_vsp); c->sch_vsp = NULL;
    c->have_state = 0;
    c->need_seed = 0;
    if (!mask) return PVK_OK;
    c->sch_mask = (unsigned char*)pvk2d_alloc((size_t)c->N);
    c->sch_psi0 = (double*)pvk2d_alloc(sizeof(double) * (size_t)c->N);
    c->sch_neq = (double*)pvk2d_alloc(sizeof(double) * (size_t)c->N);
    c->sch_peq = (double*)pvk2d_alloc(sizeof(double) * (size_t)c->N);
    c->sch_vsn = (double*)pvk2d_alloc(sizeof(double) * (size_t)c->N);
    c->sch_vsp = (double*)pvk2d_alloc(sizeof(double) * (size_t)c->N);
    if (!c->sch_mask || !c->sch_psi0 || !c->sch_neq || !c->sch_peq ||
        !c->sch_vsn || !c->sch_vsp) {
        pvk2d_seterr(c, "out of memory");
        return PVK_EMEM;
    }
    for (i = 0; i < c->N; ++i) {
        if (!mask[i]) continue;
        c->sch_mask[i] = 1;
        c->sch_psi0[i] = psi_s0[i];
        c->sch_neq[i] = neq[i];
        c->sch_peq[i] = peq[i];
        c->sch_vsn[i] = vsurn[i];
        c->sch_vsp[i] = vsurp[i];
    }
    return PVK_OK;
}

int pvk2d_set_ust_scale(pvk2d_ctx* c, double scale) {
    if (!c) return PVK_EAPI;
    if (!isfinite(scale)) return PVK_EINVAL;
    c->ust_scale = clampd(scale, 0.0, 1.0);
    return PVK_OK;
}

/* B37（ABI 11）：2D 浮动复合接触（opt-in，默认关）。
 * 语义见 pvk2d.h：n 个浮空节点 idx[k]，少子拉平内侧邻点 nb[k]（竖向邻点
 * |nb-idx|==nx 或 -1），R_j 仅支持 0。n=0/idx=NULL 清除。 */
int pvk2d_set_float_recomb(pvk2d_ctx* c, int n, const int* idx,
                           const int* nb, double R_j) {
    int k, i;
    if (!c || !c->psi) return PVK_EAPI;       /* 须先 set_mesh */
    pvk2d_fr_clear(c);
    if (n < 0) {
        pvk2d_seterr(c, "set_float_recomb: n<0");
        return PVK_EINVAL;
    }
    if (n == 0 || !idx) {
        c->have_state = 0;
        c->need_seed = 0;
        return PVK_OK;
    }
    if (!nb) {
        pvk2d_seterr(c, "set_float_recomb: nb NULL");
        return PVK_EINVAL;
    }
    if (!isfinite(R_j) || R_j < 0.0) {
        pvk2d_seterr(c, "set_float_recomb: invalid R_j");
        return PVK_EINVAL;
    }
    if (R_j != 0.0) {
        pvk2d_seterr(c, "set_float_recomb: R_j>0 not implemented (only R_j=0)");
        return PVK_EINVAL;
    }
    if (n > c->N) {
        pvk2d_seterr(c, "set_float_recomb: n>N");
        return PVK_EINVAL;
    }
    c->fr_idx = (int*)pvk2d_alloc(sizeof(int) * (size_t)n);
    c->fr_nb = (int*)pvk2d_alloc(sizeof(int) * (size_t)n);
    c->fr_mask = (unsigned char*)pvk2d_alloc((size_t)c->N);
    c->fr_pos = (int*)pvk2d_alloc(sizeof(int) * (size_t)c->N);
    if (!c->fr_idx || !c->fr_nb || !c->fr_mask || !c->fr_pos) {
        pvk2d_fr_clear(c);
        pvk2d_seterr(c, "out of memory");
        return PVK_EMEM;
    }
    for (i = 0; i < c->N; ++i) c->fr_pos[i] = -1;
    for (k = 0; k < n; ++k) {
        int ii = idx[k], nbb = nb[k];
        if (ii < 0 || ii >= c->N) {
            pvk2d_seterr(c, "set_float_recomb: idx out of range");
            pvk2d_fr_clear(c);
            return PVK_EINVAL;
        }
        if (c->fr_pos[ii] >= 0) {
            pvk2d_seterr(c, "set_float_recomb: duplicate idx");
            pvk2d_fr_clear(c);
            return PVK_EINVAL;
        }
        if (nbb != -1 &&
            (nbb < 0 || nbb >= c->N ||
             !(nbb == ii + c->nx || ii == nbb + c->nx))) {
            pvk2d_seterr(c, "set_float_recomb: nb must be vertical neighbor or -1");
            pvk2d_fr_clear(c);
            return PVK_EINVAL;
        }
        c->fr_pos[ii] = k;
    }
    for (k = 0; k < n; ++k) {
        c->fr_idx[k] = idx[k];
        c->fr_nb[k] = nb[k];
        c->fr_mask[idx[k]] = 1;
    }
    for (k = 0; k < n; ++k) {
        int nbb = nb[k];
        if (nbb >= 0 && c->fr_mask[nbb]) {
            pvk2d_seterr(c, "set_float_recomb: nb is a float node");
            pvk2d_fr_clear(c);
            return PVK_EINVAL;
        }
    }
    c->fr_n = n;
    c->fr_enable = 1;
    c->fr_R = 0.0;
    c->fr_vj = 0.0;
    c->have_state = 0;
    c->need_seed = 0;
    return PVK_OK;
}

int pvk2d_set_float_vj(pvk2d_ctx* c, double vj) {
    if (!c) return PVK_EINVAL;
    if (!isfinite(vj)) {
        pvk2d_seterr(c, "set_float_vj: invalid vj");
        return PVK_EINVAL;
    }
    c->fr_vj = vj;      /* 保持 have_state/need_seed：暖启动 */
    return PVK_OK;
}

int pvk2d_get_float_vj(pvk2d_ctx* c, double* vj) {
    if (!c || !vj) return PVK_EINVAL;
    *vj = c->fr_vj;
    return PVK_OK;
}

/* B33（ABI 10）：UST 局域隧穿率（opt-in，默认 ust_mask=NULL 关闭）。 */
int pvk2d_set_ust(pvk2d_ctx* c, const unsigned char* mask,
                  const double* barrier_n, const double* barrier_p,
                  const double* arich_n, const double* arich_p,
                  const double* mtun_n, const double* mtun_p) {
    int i, n = 0;
    if (!c || !c->psi) return PVK_EAPI;       /* 须先 set_mesh */
    if (mask) {
        if (!barrier_n || !barrier_p || !arich_n || !arich_p ||
            !mtun_n || !mtun_p) {
            pvk2d_seterr(c, "ust arrays missing");
            return PVK_EINVAL;
        }
        for (i = 0; i < c->N; ++i) {
            if (!mask[i]) continue;
            ++n;
            if (!isfinite(barrier_n[i]) || !isfinite(barrier_p[i]) ||
                !isfinite(arich_n[i]) || !isfinite(arich_p[i]) ||
                !isfinite(mtun_n[i]) || !isfinite(mtun_p[i]) ||
                barrier_n[i] < 0.0 || barrier_p[i] < 0.0 ||
                !(arich_n[i] > 0.0) || !(arich_p[i] > 0.0) ||
                !(mtun_n[i] > 0.0) || !(mtun_p[i] > 0.0)) {
                pvk2d_seterr(c, "ust array invalid");
                return PVK_EINVAL;
            }
        }
        if (n < 1) {
            pvk2d_seterr(c, "ust mask empty");
            return PVK_EINVAL;
        }
    }
    free(c->ust_mask); c->ust_mask = NULL;
    free(c->ust_bn); c->ust_bn = NULL;
    free(c->ust_bp); c->ust_bp = NULL;
    free(c->ust_arn); c->ust_arn = NULL;
    free(c->ust_arp); c->ust_arp = NULL;
    free(c->ust_mtn); c->ust_mtn = NULL;
    free(c->ust_mtp); c->ust_mtp = NULL;
    c->have_state = 0;
    c->need_seed = 0;
    if (!mask) return PVK_OK;
    c->ust_mask = (unsigned char*)pvk2d_alloc((size_t)c->N);
    c->ust_bn = (double*)pvk2d_alloc(sizeof(double) * (size_t)c->N);
    c->ust_bp = (double*)pvk2d_alloc(sizeof(double) * (size_t)c->N);
    c->ust_arn = (double*)pvk2d_alloc(sizeof(double) * (size_t)c->N);
    c->ust_arp = (double*)pvk2d_alloc(sizeof(double) * (size_t)c->N);
    c->ust_mtn = (double*)pvk2d_alloc(sizeof(double) * (size_t)c->N);
    c->ust_mtp = (double*)pvk2d_alloc(sizeof(double) * (size_t)c->N);
    if (!c->ust_mask || !c->ust_bn || !c->ust_bp ||
        !c->ust_arn || !c->ust_arp || !c->ust_mtn || !c->ust_mtp) {
        pvk2d_seterr(c, "out of memory");
        return PVK_EMEM;
    }
    for (i = 0; i < c->N; ++i) {
        if (!mask[i]) continue;
        c->ust_mask[i] = 1;
        c->ust_bn[i] = barrier_n[i];
        c->ust_bp[i] = barrier_p[i];
        c->ust_arn[i] = arich_n[i];
        c->ust_arp[i] = arich_p[i];
        c->ust_mtn[i] = mtun_n[i];
        c->ust_mtp[i] = mtun_p[i];
    }
    return PVK_OK;
}

int pvk2d_get_field(pvk2d_ctx* c, int field, double* out, int n) {
    int i, N;
    if (!c || !c->psi) return PVK_EAPI;
    N = c->N;
    if (!out || n < N) return PVK_EINVAL;
    for (i = 0; i < N; ++i) {
        switch (field) {
            case PVK2D_PSI:  out[i] = c->psi[i]; break;
            case PVK2D_N:    out[i] = c->ni[i] * c->Yn[i]; break;
            case PVK2D_P:    out[i] = c->ni[i] * c->Zp[i]; break;
            case PVK2D_PHIN:
                out[i] = c->psi[i] + c->u_off[i]
                         - c->Vt * log(fmax(c->Yn[i], 1e-300)); break;
            case PVK2D_PHIP:
                out[i] = c->psi[i] + c->u_off[i]
                         + c->Vt * log(fmax(c->Zp[i], 1e-300)); break;
            default: return PVK_EINVAL;
        }
    }
    return PVK_OK;
}

/* ------------------------------------------------------------------ */
/* ABI 7：可动离子迁移                                                  */
/* ------------------------------------------------------------------ */

static int pvk2d_ion_mask_count(const pvk2d_ctx* c) {
    int i, m = 0;
    if (!c || !c->gen) return 0;
    for (i = 0; i < c->N; ++i) if (c->gen[i]) ++m;
    return m;
}

int pvk2d_set_ion_migration(pvk2d_ctx* c, double z,
                            double D_cm2s, double c0_cm3) {
    if (!c) return PVK_EINVAL;
    if (!isfinite(z) || !isfinite(D_cm2s) || !isfinite(c0_cm3))
        return PVK_EINVAL;
    if (!c->psi || !c->ion_c) return PVK_EAPI;      /* 须先 set_mesh */

    /* D<=0 或 c0<=0 → 关闭（z=0 合法：纯扩散诊断） */
    if (!(D_cm2s > 0.0) || !(c0_cm3 > 0.0)) {
        c->ion_enable = 0;
        c->ion_z = 0.0;
        c->ion_D_cm2s = 0.0;
        c->ion_c0_cm3 = 0.0;
        memset(c->ion_c, 0, sizeof(double) * (size_t)c->N);
        c->have_state = 0;
        c->need_seed = 0;
        return PVK_OK;
    }
    if (pvk2d_ion_mask_count(c) < 1) {
        pvk2d_seterr(c, "ion region (mesh->gen) is empty");
        return PVK_EINVAL;
    }

    c->ion_enable = 1;
    c->ion_z = z;
    c->ion_D_cm2s = D_cm2s;
    c->ion_c0_cm3 = c0_cm3;
    pvk2d_ion_reset_profile(c);
    /* 固定电荷变了，旧 ψ 不再对应当前方程；下次 solve 重算平衡态。 */
    c->have_state = 0;
    c->need_seed = 0;
    return PVK_OK;
}

int pvk2d_set_ion_profile(pvk2d_ctx* c, const double* cvals) {
    int i;
    if (!c || !cvals) return PVK_EINVAL;
    if (!c->ion_enable || !c->ion_c) return PVK_EAPI;
    for (i = 0; i < c->N; ++i)
        if (!isfinite(cvals[i]) || cvals[i] < 0.0) return PVK_EINVAL;
    for (i = 0; i < c->N; ++i)
        c->ion_c[i] = (c->gen && c->gen[i]) ? cvals[i] : 0.0;
    return PVK_OK;
}

int pvk2d_get_ion_profile(pvk2d_ctx* c, double* cvals) {
    if (!c || !cvals) return PVK_EINVAL;
    if (!c->ion_enable || !c->ion_c) return PVK_EAPI;
    memcpy(cvals, c->ion_c, sizeof(double) * (size_t)c->N);
    return PVK_OK;
}

/* 离子子系统 y = A x：每行对角 = vol/dt + Σ_out a − Σ_in b；
 * 边 (r0,r1) 通量 F = a·x_r0 + b·x_r1（SG，b≤0），列和为 vol/dt。 */
static void pvk2d_ion_matvec(int m, int ne, const int* e0, const int* e1,
                             const double* ea, const double* eb,
                             const double* diag, const double* x, double* y) {
    int k, e;
    for (k = 0; k < m; ++k) y[k] = diag[k] * x[k];
    for (e = 0; e < ne; ++e) {
        y[e0[e]] += eb[e] * x[e1[e]];
        y[e1[e]] -= ea[e] * x[e0[e]];
    }
}

/* 对角预条件 BiCGSTAB（离子矩阵为严格对角占优的 M 矩阵）。
 * 返回迭代数；<0 表示失败。初值取当前剖面，均匀剖面可 0 步收敛。 */
static int pvk2d_ion_bicgstab(int m, int ne, const int* e0, const int* e1,
                              const double* ea, const double* eb,
                              const double* diag, const double* b, double* x,
                              int maxit, double tol) {
    int it, k, ret = -1;
    double bn = 0.0, rho = 1.0, alpha = 1.0, omega = 1.0;
    double *buf = (double*)pvk2d_alloc(sizeof(double) * (size_t)m * 8);
    double *r, *r0, *p, *v, *s, *t, *ph, *sh;
    if (!buf) return -1;
    r = buf; r0 = r + m; p = r0 + m; v = p + m;
    s = v + m; t = s + m; ph = t + m; sh = ph + m;

    for (k = 0; k < m; ++k) {
        if (!isfinite(b[k])) goto done;
        bn += b[k] * b[k];
    }
    bn = sqrt(bn);
    if (bn == 0.0) {
        memset(x, 0, sizeof(double) * (size_t)m);
        ret = 0;
        goto done;
    }
    pvk2d_ion_matvec(m, ne, e0, e1, ea, eb, diag, x, v);
    for (k = 0; k < m; ++k) r[k] = b[k] - v[k];
    if (norm2(r, m) / bn < tol) { ret = 0; goto done; }
    memcpy(r0, r, sizeof(double) * (size_t)m);
    memset(p, 0, sizeof(double) * (size_t)m);
    memset(v, 0, sizeof(double) * (size_t)m);

    for (it = 0; it < maxit; ++it) {
        double rho1 = dot(r0, r, m);
        double beta, den, rn;
        if (!isfinite(rho1) || fabs(rho) < 1e-300) break;
        if (!isfinite(alpha) || fabs(omega) < 1e-300) break;
        beta = (rho1 / rho) * (alpha / omega);
        rho = rho1;
        for (k = 0; k < m; ++k) p[k] = r[k] + beta * (p[k] - omega * v[k]);
        for (k = 0; k < m; ++k) ph[k] = p[k] / diag[k];
        pvk2d_ion_matvec(m, ne, e0, e1, ea, eb, diag, ph, v);
        den = dot(r0, v, m);
        if (!isfinite(den) || fabs(den) < 1e-300) break;
        alpha = rho / den;
        for (k = 0; k < m; ++k) s[k] = r[k] - alpha * v[k];
        rn = norm2(s, m);
        if (!isfinite(rn)) break;
        if (rn / bn < tol) {
            for (k = 0; k < m; ++k) x[k] += alpha * ph[k];
            ret = it + 1;
            break;
        }
        for (k = 0; k < m; ++k) sh[k] = s[k] / diag[k];
        pvk2d_ion_matvec(m, ne, e0, e1, ea, eb, diag, sh, t);
        omega = dot(t, s, m) / fmax(dot(t, t, m), 1e-300);
        if (!isfinite(omega) || fabs(omega) < 1e-300) break;
        for (k = 0; k < m; ++k) x[k] += alpha * ph[k] + omega * sh[k];
        for (k = 0; k < m; ++k) r[k] = s[k] - omega * t[k];
        if (norm2(r, m) / bn < tol) { ret = it + 1; break; }
    }
    if (ret < 0) {
        double rn = norm2(r, m);
        if (isfinite(rn) && rn / bn < tol) ret = it;
    }
done:
    free(buf);
    return ret;
}

int pvk2d_ion_step(pvk2d_ctx* c, double dt_s) {
    int N, nx, ny, i, j, k, e, m, ne = 0, rc = PVK_OK;
    int *idx = NULL, *loc = NULL, *e0 = NULL, *e1 = NULL;
    double *ea = NULL, *eb = NULL, *diag = NULL, *rhs = NULL, *x = NULL;
    double Vt, D, z;
    int necap;

    if (!c) return PVK_EINVAL;
    if (!c->ion_enable || !c->ion_c) return PVK_EINVAL;
    if (!(dt_s > 0.0) || !isfinite(dt_s)) return PVK_EINVAL;
    if (!c->have_state || !c->psi) return PVK_EAPI;
    if (!c->gen || !c->x || !c->y || !c->dxw || !c->dyw) return PVK_EAPI;

    N = c->N; nx = c->nx; ny = c->ny;
    m = pvk2d_ion_mask_count(c);
    if (m < 1) return PVK_EAPI;
    necap = c->nye + c->nxe;
    Vt = c->Vt; D = c->ion_D_cm2s; z = c->ion_z;
    if (!(Vt > 0.0) || !(D > 0.0)) return PVK_EAPI;

    idx = (int*)pvk2d_alloc(sizeof(int) * (size_t)m);
    loc = (int*)pvk2d_alloc(sizeof(int) * (size_t)N);
    e0 = (int*)pvk2d_alloc(sizeof(int) * (size_t)necap);
    e1 = (int*)pvk2d_alloc(sizeof(int) * (size_t)necap);
    ea = (double*)pvk2d_alloc(sizeof(double) * (size_t)necap);
    eb = (double*)pvk2d_alloc(sizeof(double) * (size_t)necap);
    diag = (double*)pvk2d_alloc(sizeof(double) * (size_t)m);
    rhs = (double*)pvk2d_alloc(sizeof(double) * (size_t)m);
    x = (double*)pvk2d_alloc(sizeof(double) * (size_t)m);
    if (!idx || !loc || !e0 || !e1 || !ea || !eb || !diag || !rhs || !x) {
        rc = PVK_EMEM;
        goto done;
    }

    for (i = 0; i < N; ++i) loc[i] = -1;
    {
        int cnt = 0;
        for (i = 0; i < N; ++i)
            if (c->gen[i]) { loc[i] = cnt; idx[cnt] = i; ++cnt; }
    }

    /* y 向边（面积 dxw[i]、步长 dy） */
    for (j = 0; j < ny - 1; ++j) {
        double h = c->y[j + 1] - c->y[j];
        if (!(h > 0.0)) { rc = PVK_EMATH; goto done; }
        for (i = 0; i < nx; ++i) {
            int k0 = j * nx + i, k1 = k0 + nx;
            double delta, a, b;
            if (!c->gen[k0] || !c->gen[k1]) continue;
            delta = z * (c->psi[k1] - c->psi[k0]) / Vt;
            a = D / h * bern(-delta) * c->dxw[i];
            b = -D / h * bern(delta) * c->dxw[i];
            if (!isfinite(a) || !isfinite(b)) { rc = PVK_EMATH; goto done; }
            e0[ne] = loc[k0]; e1[ne] = loc[k1];
            ea[ne] = a; eb[ne] = b;
            ++ne;
        }
    }
    /* x 向边（面积 dyw[j]、步长 dx） */
    for (j = 0; j < ny; ++j) {
        for (i = 0; i < nx - 1; ++i) {
            int k0 = j * nx + i, k1 = k0 + 1;
            double h = c->x[i + 1] - c->x[i];
            double delta, a, b;
            if (!c->gen[k0] || !c->gen[k1]) continue;
            if (!(h > 0.0)) { rc = PVK_EMATH; goto done; }
            delta = z * (c->psi[k1] - c->psi[k0]) / Vt;
            a = D / h * bern(-delta) * c->dyw[j];
            b = -D / h * bern(delta) * c->dyw[j];
            if (!isfinite(a) || !isfinite(b)) { rc = PVK_EMATH; goto done; }
            e0[ne] = loc[k0]; e1[ne] = loc[k1];
            ea[ne] = a; eb[ne] = b;
            ++ne;
        }
    }

    for (k = 0; k < m; ++k) {
        double vol = c->vol[idx[k]];
        if (!(vol > 0.0)) { rc = PVK_EMATH; goto done; }
        diag[k] = vol / dt_s;
        rhs[k] = diag[k] * c->ion_c[idx[k]];
        x[k] = c->ion_c[idx[k]];
    }
    for (e = 0; e < ne; ++e) {
        diag[e0[e]] += ea[e];
        diag[e1[e]] -= eb[e];
    }

    if (pvk2d_ion_bicgstab(m, ne, e0, e1, ea, eb, diag, rhs, x,
                           2000, 1e-14) < 0) {
        pvk2d_seterr(c, "ion step linear solve failed");
        rc = PVK_EMATH;
        goto done;
    }
    for (k = 0; k < m; ++k) {
        if (!isfinite(x[k])) { rc = PVK_EMATH; goto done; }
        c->ion_c[idx[k]] = x[k] > 0.0 ? x[k] : 0.0;
    }

done:
    free(idx); free(loc); free(e0); free(e1);
    free(ea); free(eb); free(diag); free(rhs); free(x);
    return rc;
}
