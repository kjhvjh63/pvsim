/*
 * solver.c — 一维漂移扩散 + 泊松，阻尼 Newton 求解。
 *
 * 未知量（每个节点 3 个，全部无量纲化：电位 / Vt）：
 *   u[3i+0] = ψ / Vt          静电势
 *   u[3i+1] = φn / Vt         电子准费米势
 *   u[3i+2] = φp / Vt         空穴准费米势
 *
 * 方程组：
 *   Poisson : d/dx(ε dψ/dx) = -q (p - n + Nd - Na)
 *   电子连续: dJn/dx =  q (R - G),  SG (Scharfetter-Gummel) 离散
 *   空穴连续: dJp/dx = -q (R - G)
 *
 * 载流子浓度（含异质结亲和势差）：
 *   n = Nc exp((ψ + χ + U_ref + φn) / Vt)
 *   p = Nv exp(-(ψ + χ + Eg + U_ref + φp) / Vt)
 *   U_ref 由阴极（x=0，层 0）的电中性平衡态定出，保证 V=0 时是平衡解。
 *
 * 边界与建模约定（v1）：
 *   - 只有真正的金属／透明电极层（is_contact）钉死 ψ/φn/φp 作为 Ohmic
 *     边界；ETL、HTL、吸收层全部按完整双载流子漂移扩散求解。
 *     （电极层内部少数载流子会掉到 1e-40 以下，连续性方程离散后是 0=0，
 *     数值上不可解，所以整层钉死。）
 *   - x=0 是阴极（layer 0，电子侧），x=L 是阳极（最后一层，空穴侧）。
 *     与 Python 侧 “J 为 anode→cathode、光照短路 J<0” 的约定一致：
 *     对外报的电流是内建 +x 电流取负。
 *   - Ohmic 接触；SCHOTTKY 暂按 Ohmic 处理。
 *
 * 异质结界面（两处关键处理，缺一则暗态无解）：
 *   1) SG 的 Bernoulli 自变量用“广义带边差”而不是单纯的静电势差：
 *        δn = Δψ/Vt + Δχ/Vt + ln(Nc_R/Nc_L)
 *        δp = Δψ/Vt + Δχ/Vt + ΔEg/Vt + ln(Nv_L/Nv_R)
 *      这样零电流条件恰好是界面两侧准费米能级连续（细致平衡），
 *      即界面热电子发射在 vn→∞ 的极限；少了带边项会多出 exp(Δχ/Vt)
 *      （最大 e^96）的残余通量。
 *   2) 电极层整层改用相邻半导体的 ε/Nc/Nv/χ/Eg（理想 Ohmic 接触：
 *      电极只提供电位与费米能级）。否则电极材料（Au: χ=4.7, Eg=1.0）
 *      与 HTL（Spiro: χ=2.5, Eg=3.0）之间 2.5 eV 的人为带边阶跃会要求
 *      半导体侧的载流子密度达到 1e38 才可能零电流，暗态平衡不存在。
 *
 * 数值：
 *   - 数值雅可比（前向差分）+ 稠密 LU（行均衡 + 部分选主元 + 对角正则）。
 *   - 连续性方程按当地载流子密度归一化，避免异质结界面处量级坍缩。
 *   - 线搜索用残差 2-范数。
 *   - 冷启动：从 equilibrium_guess 的平衡态 ψ（φn=φp=0）出发，先在几个
 *     小正偏压下直接解完整方程；只有直接解失败才退到产生率 homotopy
 *     （亮态按光强爬坡，暗态用吸收层里的合成产生率压到 0）。
 *     起点确定后按 ≤0.25 V 的电压 continuation 推到目标偏压。
 *   - 平衡态 ψ 本身用「带边 + 掺杂 homotopy」求：homo=0 时全器件本征、
 *     同一带结构（各层电中性电位都是 ψ=0，初值即精确解），再逐步把
 *     掺杂和 χ/Eg 差异拉到真实值，每步失败就折半步长重试。
 *
 * 符号：所有报告的电流（JN/JP/JTOTAL/info.J）都是“阳极→阴极”（-x）方向，
 *       单位 mA/cm²。
 *
 * SG 的 Bernoulli 函数 B(x) = x/(e^x - 1)，用稳定分支求值。
 */

#include "pvk_internal.h"
#include "pvk/mesh.h"
#include "pvk/optics.h"
#include "pvk/solver.h"

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

#define PVK_Q_C     1.602176634e-19
#define PVK_EPS0    8.8541878128e-14   /* F/cm */
#define PVK_KB_EV   8.617333262e-5     /* eV/K */

/* 缺陷 DOS 表（逐 layer；log10 网格 + log10 T + 俘获电荷 log10 分量） */
typedef struct {
    int ngrid;
    double* log_n;
    double* log_p;
    double* log_t;
    double* log_qp;   /* ABI 8：正俘获电荷分量 log10(P_t)（NULL=未启用） */
    double* log_qn;   /* ABI 8：负俘获电荷分量 log10(N_t)（NULL=未启用） */
} pvk_dos_table;

/* 单个求解点的模型参数（按节点展开） */
typedef struct {
    int     n;
    double  Vt;
    double  U_ref;      /* 参考准费米势 (eV) */
    double  V_app;      /* 准费米劈裂 (V) */
    double  psi_a;      /* 阳极电位 BC (V) */

    const double* x;    /* [n] cm */
    const double* h;    /* [n-1] cm */
    const int*    node_layer;

    double* eps;        /* F/cm */
    double* chi;        /* eV */
    double* Eg;
    double* Nc;
    double* Nv;
    double* mun;
    double* mup;
    double* mun0;       /* conmob fallback base mobility */
    double* mup0;
    unsigned char* conmob_node;
    int     conmob;
    int     auger;      /* Auger 全局开关（逐节点系数 augn/augp） */
    double  nref_n, nref_p, alpha_n, alpha_p;
    double  mu_max_n, mu_max_p;
    double* taun;
    double* taup;
    double* brad;       /* 辐射复合系数 B，cm³/s（0=关闭；R_rad=B(np-ni²)） */
    double* augn;       /* Auger 电子系数 cm⁶/s（0=关闭） */
    double* augp;       /* Auger 空穴系数 cm⁶/s（0=关闭） */
    int     trap_charge; /* ABI 6：单能级陷阱开关 */
    double* trap_Nt;    /* cm^-3 */
    double* trap_Et;    /* eV，相对 Ev */
    double* trap_sn;
    double* trap_sp;
    double* trap_dg;
    int*    trap_kind;  /* 0=acceptor, 1=donor */
    double* Nd;
    double* Na;
    double* G;          /* cm⁻³ s⁻¹ */
    double* ni;
    double* chis;       /* chi/Vt + U_ref/Vt */
    double* egs;        /* Eg/Vt */
    double* hc;         /* 控制体宽度 */
    /* ABI 7-lite：固定界面面电荷（#/cm²，负=受主型电子占据）。
     * iface_sheet_node<0 表示关闭；电荷按 sheet/hc 注入该节点 Poisson 行。 */
    int     iface_sheet_node;
    double  iface_sheet_cm2;
    /* ABI 7：界面态占据自洽（固定 sheet 关闭时生效）。 */
    int     iface_trap_enable;
    double  iface_trap_Nit;     /* #/cm² */
    double  iface_trap_Et;      /* eV，相对 Ev */
    double  iface_trap_sn, iface_trap_sp, iface_trap_dg;
    int     iface_trap_kind;    /* 0=acceptor, 1=donor */
    int     iface_trap_side;    /* 0=右侧节点, 1=左侧节点 */
    int     iface_trap_mode;    /* 0=Q+R, 1=R only, 2=Q only */
    int     bulk_slab_mode;     /* 0=Q+R, 1=R only, 2=Q only */
    int     bulk_slab_first, bulk_slab_last;
    int*    bc;         /* 0=求解, 1=阴极型 Dirichlet, 2=阳极型 Dirichlet */
    int     eq_minority;/* 1 = 少数载流子退化时用 φ_min=φ_maj 兜底 */
    /* ABI 7：固定离子电荷，ctx 拥有；层外为 0。
     * Poisson 与 trap 同口径：cterm += z*ion_c[i]。
     * ion_scale 跟随带边 homotopy 的 homo（homo 同时缩放掺杂）：
     * t=0 时固定电荷为零，t=1 还原全部离子电荷。 */
    const double* ion_c;
    double  ion_z;
    double  ion_scale;
    /* 接触层（隐式）：0=正常, 1=阴极侧接触层, 2=阳极侧接触层。
     * 这些节点的连续性行换成 φ 的边界方程：多数载流子钉在电极费米能级
     * （无限复合），少子沿层平到体内（零电流，选择性接触）。Poisson 仍求解。 */
    unsigned char* cpl;
    /* 接触层每个节点的多数载流子：1=电子, 2=空穴。
     * 选择性接触：多数载流子的 φ 钉在电极费米能级上（无限复合），
     * 少子的 φ 沿接触层平到体内（∂φ/∂x=0 ⇒ J=0，即少子被阻挡）。
     * 若两端都钉死两者，TiO2/钙钛矿这类有 ~1.9 eV 价带台阶的界面会在
     * 正偏下把空穴灌到 1e19 量级，接触层的少子通量发散。 */
    unsigned char* cpl_maj;
    /* 接触层掩码一旦在冷启动（平衡态）确定就冻结：否则偏压变化会让
     * 掩码随 ψ 漂移，方程组在不同偏压间切换，结果不可复现。 */
    int cpl_frozen;
    /* 接触模型：0=选择性 cpl（默认），1=cpl 层两端 QFL 都钉（欧姆）。 */
    int contact_mode;
    /* 本次 mark_contact_layer 里"被释放"（上一步还钉在接触层）的节点数。
     * >0 说明方程集刚变过一次、初值离真解较远，调用方应给 Newton 更多步。 */
    int cpl_released;

    /* 两端是否把「紧邻接触的两个自由节点」的连续性行排除出收敛判据。
     * 默认排除（金属电极/半导体界面的积累层网格解析不了，行残差是
     * 离散噪声）；只有端点本身是有源半导体（is_gen）且启用了有限 SRV
     * 时才不排除 —— 那时该行是真实的表面复合边界方程，排除会把电流
     * 不守恒也一并放行（FG026 的 Jsc 因此少 34%，且对 SRV 无响应）。 */
    int     iface_excl[2];
    /* 两端第一个/最后一个自由节点（不含被提升为 bc 的接触层节点）。
     * 有限 SRV 就作用在这两个节点的少子边界通量上。 */
    int     free_first, free_last;

    double  u_bc[2];
    double  wn_bc[2];
    double  wp_bc[2];
    /* 两端接触的有限表面复合速度 cm/s（0=无限，保持旧行为）。取该端
     * 边界节点所在层的 srv_cm_s。 */
    double  srv[2];
    /* opt-in（B2）：异质界面 SRV（环境变量 PVK_IFACE_SRV="sn,sp[,layer];..."）。
     * 默认 iface_srv_n=0 时完全不走新路径（逐位不变）。界面复合落在
     * 界面节点（左层节点，x=界面坐标）的 src 上。 */
    int     iface_srv_n;
    int     iface_srv_layer[8];
    double  iface_srv_sn[8];
    double  iface_srv_sp[8];
    int     iface_srv_mode[8];   /* 0=几何平均, 1=窄带隙侧(carrier 取该侧) */
    /* opt-in（B10 P3）：PVK_FD=1 用归一化 Fermi-Dirac F_{1/2} 代替 Boltzmann。
     * 默认 0=逐位不变。 */
    int     fd_enable;
    /* opt-in（B23）：PVK_NI_FERMI=1 用 FD 口径算 ni（Atlas NI.FERMI）；
     * PVK_BGN=1 开 Slotboom 带隙窄化（Atlas Eq 3-45/3-46/3-49，默认参数
     * BGN.E=9e-3 eV、BGN.N=1e17、BGN.C=0.5、ASYMMETRY=0.5）。默认 0=逐位不变。 */
    int     ni_fermi_enable;
    int     bgn_enable;
    int n_layers;              /* 层数（dos 数组长度） */
    pvk_dos_table* dos;        /* [n_layers]，NULL 表示该层无表 */
    /* ABI 9（B35）：有机层（opt-in）。organic_any=0 时以下指针为 NULL，
     * 所有有机分支不进入（默认路径逐位不变）。 */
    int     organic_any;
    unsigned char* org_flags;  /* [n] PVK_ORG_* 位或；0=非有机节点 */
    double* org_gamma;         /* [n] Langevin γ = q(μn+μp)/ε */
    double* org_kd0;           /* [n] 零场解离率 3γ/(4πa³)·exp(-Eb/kT) */
    double* org_kf;            /* [n] knrs + 1/taus */
    double* org_qe;
    double* org_rst;
    /* ABI 10（B36）：内部浮动复合接触（opt-in）。fr_node<0 关闭。
     * fr_node 为界面节点（左层末节点，x=界面坐标）：φn=φp=fr_V，
     * ψ/Poisson 照常；fr_V 为全局未知量，由界面总电流连续方程定。 */
    int     fr_node;
    double  fr_un0;     /* 左接触面（左层末节点）电中性 ψ/Vt（相对 U_ref） */
    double  fr_un1;     /* 右接触面（右层首节点）电中性 ψ/Vt */
    double  fr_V;       /* 当前 V_j（V） */
    double  fr_R;       /* 串联电阻（仅支持 0） */
} pvk_model;

/* ─────────────────────────────────────────────────────────────────────
 * 工具
 * ───────────────────────────────────────────────────────────────────── */

/* B(x) = x / (e^x - 1)，稳定求值 */
static double bern(double x) {
    /* Bernoulli 函数 B(x) = x/(e^x-1)。用 expm1 而不是 exp(x)-1：
     * |x| 略大于 1e-8 时 exp(x)-1 的绝对误差是 ~eps*e^x ≈ 1e-16，
     * 相对误差就是 1e-16/|x| ≈ 1e-8；而 SG 通量是两个 n·B(±Δ) 大项
     * 相消，这个 1e-8 直接成为 div J 的相对误差地板（低光时它比
     * |J|/hc 还大，0.1 mW 的 1e-9 精度要求正被它卡住）。
     * expm1 内部做补偿求和，相对误差回到 eps。数学上与原式完全相同。 */
    if (x > 1e-8) {
        if (x > 700.0) return 0.0;
        return x / expm1(x);
    }
    if (x < -1e-8) {
        double y = -x;
        if (y > 700.0) return y;
        return y / (-expm1(-y));
    }
    return 1.0 - 0.5 * x + x * x / 12.0;
}

static double clampd(double v, double lo, double hi) {
    return v < lo ? lo : (v > hi ? hi : v);
}

/* 归一化 Fermi-Dirac 积分 fd_half(η) = (2/√π) F_{1/2}(η)，Boltzmann 极限 e^η。
 * η≤-2 用级数 ∑(-1)^{k+1} e^{kη}/k^{3/2}；-2<η<4 用 [-2,4] 上 10 阶 Chebyshev
 * 拟合（对数值积分的最大相对误差 6.2e-5）；η≥4 用 Sommerfeld 三项展开
 * （η=4 误差 <7e-4，η→∞ 渐近 (4/(3√π))η^{3/2}）。 */
static double fd_half(double eta) {
    if (eta <= -2.0) {
        double e = exp(eta);
        double term = e;
        double sum = term;
        for (int k = 2; k <= 10; k++) {
            double s = pow((double)k, 1.5) / pow((double)(k - 1), 1.5);
            term *= -e / s;
            sum += term;
        }
        return sum > 0.0 ? sum : 0.0;
    }
    if (eta >= 4.0) {
        double sq = sqrt(eta);
        return 0.75225277806367508 * eta * sq
             + 0.92805466613861798 / sq
             + 0.80145908652015663 / (eta * eta * sq);
    }
    {
        static const double c[11] = {
            2.4763604798900003, 3.1590923672430948, 0.87043882592400779,
            0.030498990451193517, -0.028198412165696428, 0.0019387010991910153,
            0.0019538637461790696, -0.00045466699684848207,
            -0.00012603446842193147, 6.6497897273280006e-05,
            3.6911456130003425e-06
        };
        double t = (eta - 1.0) / 3.0;
        double b1 = 0.0, b2 = 0.0;
        for (int k = 10; k >= 0; k--) {
            double b0 = 2.0 * t * b1 - b2 + c[k];
            b2 = b1;
            b1 = b0;
        }
        return b1 - t * b2;
    }
}

static double fd_log(double a, double b) {
    return log(fmax(a, 1e-300) / fmax(b, 1e-300));
}

/* B23：Slotboom 带隙窄化（Atlas 手册 Eq 3-46，Table 3-3 默认值）：
 *   ΔEg(N) = BGN.E * [ ln(N/BGN.N) + sqrt(ln(N/BGN.N)^2 + BGN.C) ]  (eV)
 * N=|Nd-Na|（净掺杂浓度；solarex04 各层单掺杂，净=总）。N<=0 时 0。 */
static double bgn_slotboom_dEg(double N) {
    if (!(N > 0.0) || !isfinite(N)) return 0.0;
    double l = log(N / 1.0e17);
    double v = 9.0e-3 * (l + sqrt(l * l + 0.5));
    return v > 0.0 ? v : 0.0;
}

/* B23：FD 口径本征载流子浓度 ni（Atlas NI.FERMI，手册 Eq 3-27/3-28）：
 * 解 Nc*fd_half(η) = Nv*fd_half(-egs-η) 得 η_i（单调，二分），
 * ni = sqrt(n(η_i)·p(η_i))。Boltzmann 极限退化为 sqrt(NcNv)·exp(-egs/2)。 */
static double ni_fd_intrinsic(double Nc, double Nv, double egs) {
    double lo = -fabs(egs) - 5.0;
    double hi = 5.0;
    for (int it = 0; it < 100; it++) {
        double mid = 0.5 * (lo + hi);
        double n = Nc * fd_half(clampd(mid, -280.0, 280.0));
        double p = Nv * fd_half(clampd(-egs - mid, -280.0, 280.0));
        if (n < p) lo = mid; else hi = mid;
    }
    double eta = 0.5 * (lo + hi);
    double n = Nc * fd_half(clampd(eta, -280.0, 280.0));
    double p = Nv * fd_half(clampd(-egs - eta, -280.0, 280.0));
    return sqrt(fmax(n, 0.0) * fmax(p, 0.0));
}

/* 边 (i-1,i) 的属性取自右节点的层：节点落在界面上时归属左侧层，
 * 所以层号不同时这条边实际位于右节点的层里。 */
static void node_dens(const pvk_model* m, int i, const double* u,
                      double* nout, double* pout) {
    int n = m->n;
    double en = u[i] + m->chis[i] + u[n + i];
    double ep = -(u[i] + m->chis[i] + m->egs[i] + u[2*n + i]);
    en = clampd(en, -280.0, 280.0);
    ep = clampd(ep, -280.0, 280.0);
    if (m->fd_enable) {
        *nout = m->Nc[i] * fd_half(en);
        *pout = m->Nv[i] * fd_half(ep);
    } else {
        *nout = m->Nc[i] * exp(en);
        *pout = m->Nv[i] * exp(ep);
    }
}

/* 粒子通量（cm^-2 s^-1）：电子边 flux = μVt/h [nR B(dn) - nL B(-dn)]；
 * 空穴边 flux = μVt/h [pL B(dp) - pR B(-dp)]。 */
static double edge_flux_n(const pvk_model* m, int i, double nL, double nR,
                          double dn, double mu) {
    return mu * m->Vt / m->h[i] * (nR * bern(dn) - nL * bern(-dn));
}

static double edge_flux_p(const pvk_model* m, int i, double pL, double pR,
                          double dp, double mu) {
    return mu * m->Vt / m->h[i] * (pL * bern(dp) - pR * bern(-dp));
}

/* 端面表面复合的**外流**粒子通量（cm⁻²s⁻¹，正数 = 载流子离开器件）：
 *    J_out = S·(c_s - c0)，c_s 取端部第一个自由节点的少子密度。
 * 只在「端点本身就是半导体」的裸结 deck 上启用（srv>0）；金属电极
 * deck 的 srv 恒为 0，走原来的接触层处理。 */
static double srv_out_flux(double S, double ni, double n_i, double p_i) {
    if (n_i >= p_i) {                       /* 电子多数 → 空穴少子 */
        double p0 = ni * ni / (n_i > 1e-30 ? n_i : 1e-30);
        return S * (p_i - p0);
    }
    double n0 = ni * ni / (p_i > 1e-30 ? p_i : 1e-30);   /* 空穴多数 → 电子 */
    return S * (n_i - n0);
}

/* 异质界面 SRV（opt-in B2）。界面边 (i,i+1)：node_layer[i]=L、node_layer[i+1]=R
 * 且 |Δχ| 或 |ΔEg| > 0.01 eV 视为异质界面；界面节点 i 恰好落在界面坐标上，
 * 其有限体积控制体中心即界面 → 面复合率 U_s 全部计入节点 i 的 src（除以 hc[i]），
 * 两侧电流仍由边通量守恒。公式取 Atlas 表面复合 SRH 型：
 *   U_s = (n·p − ni²) / [(p + ni)/sp + (n + ni)/sn]   [cm⁻²s⁻¹，正=复合]
 * 界面载流子取两侧节点的几何（对数）平均：n=√(nL·nR)、p=√(pL·pR)、
 * ni=√(niL·niR)。平衡时每个节点 n·p=ni² ⇒ n·p−ni²≡0（细致平衡逐位成立）。 */
static const double* iface_srv_match(const pvk_model* m, int i,
                                     double* sn, double* sp, int* mode) {
    if (m->iface_srv_n <= 0 || i < 0 || i + 1 >= m->n) return NULL;
    if (m->node_layer[i] == m->node_layer[i + 1]) return NULL;
    if (fabs(m->chi[i + 1] - m->chi[i]) <= 0.01 &&
        fabs(m->Eg[i + 1] - m->Eg[i]) <= 0.01) return NULL;
    for (int k = 0; k < m->iface_srv_n; k++) {
        if (m->iface_srv_layer[k] == m->node_layer[i]) {
            *sn = m->iface_srv_sn[k];
            *sp = m->iface_srv_sp[k];
            *mode = m->iface_srv_mode[k];
            return &m->iface_srv_sn[k];
        }
    }
    return NULL;
}

/* 单条异质界面边 (i,i+1) 的面复合率 U [cm⁻²s⁻¹] 与承接节点 snk：
 * mode 0=几何平均（落在左界面节点 i）；mode 1=窄带隙侧电荷/ni（落在该侧节点，
 * 耦合局部、避免"用 Ge 密度却挂在 InGaP 节点上"的病态）。 */
static double iface_srv_edge_u(const pvk_model* m, int i,
                               const double* nbuf, const double* pbuf,
                               int* snk_node) {
    double sn, sp;
    int mode = 0;
    if (!iface_srv_match(m, i, &sn, &sp, &mode)) return 0.0;
    if (!(sn > 0.0) || !(sp > 0.0)) return 0.0;
    double n, p, ni;
    int snk = i;
    if (mode == 1) {
        int k = (m->Eg[i + 1] < m->Eg[i]) ? i + 1 : i;
        n = nbuf[k]; p = pbuf[k]; ni = m->ni[k]; snk = k;
    } else {
        n = sqrt(fmax(nbuf[i], 0.0) * fmax(nbuf[i + 1], 0.0));
        p = sqrt(fmax(pbuf[i], 0.0) * fmax(pbuf[i + 1], 0.0));
        ni = sqrt(fmax(m->ni[i], 0.0) * fmax(m->ni[i + 1], 0.0));
    }
    double den = (p + ni) / sp + (n + ni) / sn;
    if (!(den > 0.0)) return 0.0;
    double U = (n * p - ni * ni) / den;
    if (!isfinite(U)) return 0.0;
    *snk_node = snk;
    return U;
}

static double iface_srv_node_src(const pvk_model* m, int node,
                                 const double* nbuf, const double* pbuf) {
    if (m->iface_srv_n <= 0 || node < 0 || node >= m->n ||
        !(m->hc[node] > 0.0)) return 0.0;
    double tot = 0.0;
    if (node + 1 < m->n) {
        int snk = -1;
        double U = iface_srv_edge_u(m, node, nbuf, pbuf, &snk);
        if (snk == node) tot += U / m->hc[node];
    }
    if (node > 0) {
        int snk = -1;
        double U = iface_srv_edge_u(m, node - 1, nbuf, pbuf, &snk);
        if (snk == node) tot += U / m->hc[node];
    }
    return tot;
}

/* 连续方程行的归一尺度：max(本载流子边通量, 总电流, 全器件源项)/hc。
 *
 * 只除以当地载流子密度 n 时，接触积累层/异质结附近 n 可达 1e16–1e20，
 * SG 通量（~n·Vt/h）的 double 舍入噪声折算成相对残差就是 O(1)–O(10)，
 * Newton 永远压不下去（暗态 refine>0 停在 rel≈0.15 的根因）。改用
 * “电流守恒”的相对量纲：|div J - src| 与 |J|/hc 比较，舍入噪声只有
 * ~1e-10，物理不平衡仍是 O(1)。缩放因子恒正，不改变方程的根。
 *
 * 源项取**全器件** max(|R|,|G|,ni/τeff)（不是逐行）：高注入/正偏大电流区
 * 少数载流子行的 SG 一阶截断误差本身就是 O(R)，逐行尺度会把它判成不
 * 收敛（800 nm 卡 0.62–2.0 V，rel≈0.1 停滞）。ni/τeff 是暗态零偏
 * （R≡G≡0）时唯一非零的量纲。
 *
 * 总电流项是关键：中性区里电流几乎全由多数载流子承担，少数载流子行的
 * 自通量可以比它小十几个数量级；只用自通量归一，该行在低光下的截断
 * 误差会被放大成 O(1)（800 nm 0.1 mW 卡在 rel≈0.2，节点 106 的空穴行）。 */
static double cont_scale(double jSelfR, double jSelfL,
                         double jTotR, double jTotL,
                         double hc, double src_scale) {
    double s = fmax(fabs(jSelfR), fabs(jSelfL)) / hc;
    double jt = fmax(fabs(jTotR), fabs(jTotL)) / hc;
    if (jt > s) s = jt;
    if (src_scale > s) s = src_scale;
    if (!(s > 0.0) || !isfinite(s)) return 1.0;
    return s;
}

/* 累积相对残差：平方和 + 计数，最后取 RMS；同时记录峰值位置 */
#define REL_ACC_K(v, k) do { \
        double _v = (v); \
        if (!isfinite(_v)) _v = 1e6; \
        if (_v > 1e6) _v = 1e6; \
        if (_v < -1e6) _v = -1e6; \
        relsum += _v * _v; \
        relcnt++; \
        if (fabs(_v) > relpeak) { relpeak = fabs(_v); reli = i; relkind = (k); } \
    } while (0)

/* ─────────────────────────────────────────────────────────────────────
 * 残差 —— 返回按“最大项”归一化的相对残差 ∞-范数
 * ───────────────────────────────────────────────────────────────────── */
/* 复合率 R（正=复合）：SRH + 辐射 + 可选 Auger。
 * residual / 数值 Jacobian / 输出 R_NET 必须共用这一个公式，否则
 * 扰动节点的 rnet 与 residual 不一致，Auger 开启后 Newton 会发散。 */
/* DOS 总复合 T=log10 表插值（T=(defect+R_srh+R_rad)/(np−ni²)）。 */
static double dos_total_rate(const pvk_model* m, int i, double n, double p) {
    int li = m->node_layer ? m->node_layer[i] : -1;
    if (!m->dos || li < 0 || li >= m->n_layers) return 0.0;
    const pvk_dos_table* t = &m->dos[li];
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

/* 缺陷 DOS 稳态俘获电荷 Q/q = P_t - N_t（cm^-3，正值=正电荷）。
 * 与 dos_total_rate 同网格/同双线性插值；两电荷指针任一缺失返回 0.0。 */
static double dos_charge(const pvk_model* m, int i, double n, double p) {
    int li = m->node_layer ? m->node_layer[i] : -1;
    if (!m->dos || li < 0 || li >= m->n_layers) return 0.0;
    const pvk_dos_table* t = &m->dos[li];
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

/* 单能级陷阱：R（cm^-3 s^-1）与 Q（cm^-3，已除 q）。
 * 与 2D pvk2d_trap_eval 同式；Q 对 acceptor 为负、donor 为正。 */
static void trap_eval(const pvk_model* m, int i, double n, double p,
                      double* Rout, double* Qout) {
    *Rout = 0.0;
    *Qout = 0.0;
    if (!m->trap_charge) return;
    double Nt = m->trap_Nt[i];
    double Eg = m->Eg[i], Nc = m->Nc[i], Nv = m->Nv[i], ni = m->ni[i];
    double Vt = m->Vt;
    if (!(Nt > 0.0) || !isfinite(Nt) || !(Eg > 0.0) ||
        !(Nc > 0.0) || !(Nv > 0.0) || !(ni > 0.0) || !(Vt > 0.0))
        return;
    double Ei = 0.5 * Eg + 0.5 * Vt * log(Nv / Nc);
    double Et = clampd(m->trap_Et[i], 1e-6, Eg - 1e-6);
    double dg = (m->trap_dg[i] > 0.0 && isfinite(m->trap_dg[i]))
                ? m->trap_dg[i] : 1.0;
    double sn = (m->trap_sn[i] > 0.0 && isfinite(m->trap_sn[i]))
                ? m->trap_sn[i] : 1e-15;
    double sp = (m->trap_sp[i] > 0.0 && isfinite(m->trap_sp[i]))
                ? m->trap_sp[i] : 1e-15;
    const double vth = 1.0e7;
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
    if (m->trap_kind[i] == 0) {
        double R = Nt * (cn * (1.0 - FA) - enA * FA);
        double Q = -Nt * FA;
        *Rout = (isfinite(R) && R > 0.0) ? R : 0.0;
        *Qout = isfinite(Q) ? Q : 0.0;
    } else {
        double R = Nt * (cn * FD - enD * (1.0 - FD));
        double Q = Nt * FD;
        *Rout = (isfinite(R) && R > 0.0) ? R : 0.0;
        *Qout = isfinite(Q) ? Q : 0.0;
    }
}

/* 体薄层节点：只在 bulk_slab 覆盖范围内应用 mode。 */
static void trap_eval_mode(const pvk_model* m, int i, double n, double p,
                           double* Rout, double* Qout) {
    trap_eval(m, i, n, p, Rout, Qout);
    if (m->bulk_slab_first >= 0 &&
        i >= m->bulk_slab_first && i <= m->bulk_slab_last) {
        if (m->bulk_slab_mode == 1) *Qout = 0.0;
        else if (m->bulk_slab_mode == 2) *Rout = 0.0;
    }
}

/* ABI 7：界面态占据/复合。node 是占据所用的那一侧节点（由
 * iface_trap_node 选左/右）；越界时退回界面节点。
 * Rout 为净面复合率 R_it (#/cm²/s)，Qout 为面电荷 (#/cm²)。 */
static void iface_trap_eval(const pvk_model* m, int node,
                            double n, double p,
                            double* Rout, double* Qout) {
    double R = 0.0, Q = 0.0;
    if (!m->iface_trap_enable) goto out;
    double Nt = m->iface_trap_Nit;
    if (!(Nt > 0.0) || !isfinite(Nt)) goto out;
    if (node < 0 || node >= m->n) node = m->iface_sheet_node;
    if (node < 0 || node >= m->n) goto out;
    double Eg = m->Eg[node], Nc = m->Nc[node], Nv = m->Nv[node];
    double ni = m->ni[node], Vt = m->Vt;
    if (!(Eg > 0.0) || !(Nc > 0.0) || !(Nv > 0.0) ||
        !(ni > 0.0) || !(Vt > 0.0)) goto out;
    double Ei = 0.5 * Eg + 0.5 * Vt * log(Nv / Nc);
    double Et = clampd(m->iface_trap_Et, 1e-6, Eg - 1e-6);
    double dg = (m->iface_trap_dg > 0.0 && isfinite(m->iface_trap_dg))
                ? m->iface_trap_dg : 1.0;
    double sn = (m->iface_trap_sn > 0.0 && isfinite(m->iface_trap_sn))
                ? m->iface_trap_sn : 1e-15;
    double sp = (m->iface_trap_sp > 0.0 && isfinite(m->iface_trap_sp))
                ? m->iface_trap_sp : 1e-15;
    const double vth = 1.0e7;
    double e1 = exp(clampd((Et - Ei) / Vt, -700.0, 700.0));
    double e2 = exp(clampd((Ei - Et) / Vt, -700.0, 700.0));
    double cn = vth * sn * n;
    double cp = vth * sp * p;
    if (m->iface_trap_kind == 0) {
        double enA = dg * vth * sn * ni * e1;
        double epA = vth * sp * ni * e2 / dg;
        double denA = cn + cp + enA + epA;
        if (denA > 1e-300) {
            Q = -Nt * (cn + epA) / denA;
            R = Nt * (cn * cp - enA * epA) / denA;
        }
    } else {
        double enD = vth * sn * ni * e1 / dg;
        double epD = dg * vth * sp * ni * e2;
        double denD = cn + cp + enD + epD;
        if (denD > 1e-300) {
            Q = Nt * (cp + enD) / denD;
            R = Nt * (cn * cp - enD * epD) / denD;
        }
    }
out:
    if (Rout) *Rout = isfinite(R) ? R : 0.0;
    if (Qout) *Qout = isfinite(Q) ? Q : 0.0;
}

static double iface_trap_charge(const pvk_model* m, int node,
                                double n, double p) {
    double Q = 0.0;
    iface_trap_eval(m, node, n, p, NULL, &Q);
    return Q;
}

static double iface_trap_rate(const pvk_model* m, int node,
                              double n, double p) {
    double R = 0.0;
    iface_trap_eval(m, node, n, p, &R, NULL);
    return R;
}

/* 界面陷阱占据用界面哪一侧的节点：0=右侧(默认)，1=左侧。 */
static int iface_trap_node(const pvk_model* m, int i) {
    if (!m->iface_trap_enable) return i;
    if (m->iface_trap_side == 1 && i > 0) return i - 1;
    if (m->iface_trap_side == 0 && i + 1 < m->n) return i + 1;
    return i;
}

static double recomb_rate(const pvk_model* m, int i, double n, double p) {
    double ni = m->ni[i];
    double np = n * p;
    if (!isfinite(np)) np = 1e300;
    double dnp = np - ni * ni;
    double rad = m->brad[i] * dnp;
    if (!isfinite(rad)) rad = 0.0;
    double den = m->taup[i] * (n + ni) + m->taun[i] * (p + ni);
    double rbase;
    int li = m->node_layer ? m->node_layer[i] : -1;
    int has_dos = (m->dos && li >= 0 && li < m->n_layers &&
                   m->dos[li].ngrid >= 2);
    if (has_dos) {
        rbase = dnp * dos_total_rate(m, i, n, p);
    } else if (den > 0.0 && isfinite(den)) {
        rbase = dnp / den + rad;
    } else {
        rbase = rad;
    }
    if (m->auger) {
        double aug = (m->augn[i] * n + m->augp[i] * p) * dnp;
        if (!isfinite(aug)) aug = 0.0;
        rbase += aug;
    }
    if (m->trap_charge) {
        double Rt, Qt;
        trap_eval_mode(m, i, n, p, &Rt, &Qt);
        rbase += Rt;
    }
    return rbase;
}

/* ─────────────────────────────────────────────────────────────────────
 * ABI 9（B35）：有机太阳电池（opt-in）
 *
 * 单重态局域代数（lds=0）：P(F) = k_diss/(k_diss + knrs + 1/taus)，
 *   k_diss(F) = 3γ/(4πa³)·exp(-Eb/kT)·I1(2√(2b))/√(2b)，b=|F|·r_c/(2Vt)。
 * I1(2√(2b))/√(2b) 用级数 Σ (2b)^m/(m!(m+1)!) 求（b 大时用渐近式）。
 * 未启用有机参数时 organic_any=0，以下函数不被调用，默认路径逐位不变。
 * ───────────────────────────────────────────────────────────────────── */
#define PVK_PI_D 3.14159265358979323846

static double organic_onsager_b(double b) {
    if (!(b > 0.0)) return 1.0;
    if (b > 1.0e4) {
        double z = 2.0 * sqrt(2.0 * b);
        double i1 = exp(z) / sqrt(2.0 * PVK_PI_D * z) * (1.0 - 3.0 / (8.0 * z));
        return i1 / sqrt(2.0 * b);
    }
    double term = 1.0;
    double sum = term;
    for (int m = 0; m < 300; m++) {
        term *= 2.0 * b / (double)((m + 1) * (m + 2));
        sum += term;
        if (term <= 1e-16 * sum) break;
    }
    return sum;
}

/* 节点 i 的场强（V/cm，中心差分；端点单边）→ 解离概率 P(F)。 */
static double organic_P(const pvk_model* m, int i, const double* u) {
    int n = m->n;
    double Vt = m->Vt;
    double F;
    if (i <= 0) F = fabs((u[1] - u[0]) * Vt / (m->x[1] - m->x[0]));
    else if (i >= n - 1)
        F = fabs((u[n-1] - u[n-2]) * Vt / (m->x[n-1] - m->x[n-2]));
    else
        F = fabs((u[i+1] - u[i-1]) * Vt / (m->x[i+1] - m->x[i-1]));
    double rc = PVK_Q_C / (4.0 * PVK_PI_D * m->eps[i] * Vt);
    double b = F * rc / (2.0 * Vt);
    if (!(b > 0.0)) b = 0.0;
    double kd = m->org_kd0[i] * organic_onsager_b(b);
    double den = kd + m->org_kf[i];
    double P = (den > 0.0) ? kd / den : 1.0;
    if (!isfinite(P)) P = (kd > 0.0) ? 1.0 : 0.0;
    if (P < 0.0) P = 0.0;
    if (P > 1.0) P = 1.0;
    return P;
}

/* 自由载流子有效产生因子：[(1−qe)+qe·P]（SINGLET 未开时 1）。 */
static double organic_gfac(const pvk_model* m, int i, double P) {
    int fl = m->org_flags[i];
    if (!(fl & PVK_ORG_SINGLET)) return 1.0;
    double qe = m->org_qe[i];
    if (fl & PVK_ORG_S_DISSOC) return (1.0 - qe) + qe * P;
    return 1.0 - qe;
}

/* 有机节点净复合：R_eff=(1−rst·P)·γ(np−ni²)（Langevin），
 * 未开 LANGEVIN 时退化为对原 recomb_rate 乘 (1−rst·P)。 */
static double organic_rnet(const pvk_model* m, int i, double n, double p,
                           double P, double rbase) {
    int fl = m->org_flags[i];
    double rl;
    if (fl & PVK_ORG_LANGEVIN) {
        double np = n * p;
        if (!isfinite(np)) np = 1e300;
        rl = m->org_gamma[i] * (np - m->ni[i] * m->ni[i]);
        if (!isfinite(rl)) rl = 0.0;
    } else {
        rl = rbase;
    }
    double rf = (fl & PVK_ORG_S_DISSOC) ? (1.0 - m->org_rst[i] * P) : 1.0;
    double r = rf * rl;
    if (!isfinite(r)) r = 0.0;
    return r;
}

static double residual(const pvk_model* m, const double* u, double* r,
                       double* nbuf, double* pbuf, double* rnet,
                       double* rel_out, double* hidden_out) {
    const int n = m->n;

    for (int i = 0; i < n; i++) {
        node_dens(m, i, u, &nbuf[i], &pbuf[i]);
        if (!isfinite(nbuf[i])) nbuf[i] = 1e300;
        if (!isfinite(pbuf[i])) pbuf[i] = 1e300;
    }

    /* SRH 净复合 R（正=复合），叠加辐射复合与可选 Auger（关闭时逐位不变） */
    for (int i = 0; i < n; i++) {
        rnet[i] = recomb_rate(m, i, nbuf[i], pbuf[i]);
        if (!isfinite(rnet[i])) rnet[i] = 0.0;
        if (m->organic_any && m->org_flags && m->org_flags[i]) {
            int fl = m->org_flags[i];
            double P = (fl & (PVK_ORG_SINGLET | PVK_ORG_S_DISSOC))
                       ? organic_P(m, i, u) : 0.0;
            rnet[i] = organic_rnet(m, i, nbuf[i], pbuf[i], P, rnet[i]);
        }
    }

    double rmax = 0.0;
    double rsum2 = 0.0;
    int rmax_i = -1, rmax_k = 0;   /* 最大缩放残差的位置，仅 PVK_DEBUG 诊断用 */
    double relsum = 0.0;   /* 相对残差平方和（判收敛用） */
    int    relcnt = 0;
    double relpeak = 0.0;  /* 峰值相对残差及其位置（诊断用） */
    int    reli = -1, relkind = -1;
    /* 被 eq_minority 替换掉的行不再约束物理连续性；这里记录这些行
     * "按真实方程算"的最大相对不平衡度。塌缩解（全层钉扎）靠删方程
     * 让 rel/rn 同时假收敛，但隐藏行的物理不平衡仍是 O(1)，用它识破。 */
    double hidden = 0.0;
    int hid_node = -1, hid_kind = 0;      /* 隐藏行峰值位置（PVK_DEBUG 诊断） */
    double hid_num = 0.0, hid_scale = 0.0;
    /* 被排除的两端界面行按真实方程算的最大不平衡度。只做诊断：它随 1/h
     * 增长（实测 101→397 为 1.3e-3→6.1e-2），拿来当收敛门槛会把正常点
     * 全部拒掉，所以不参与判据。 */
    double iface_diag = 0.0;

    /* 全器件源项尺度：max over nodes of max(|R|,|G|,ni/τeff)，见 cont_scale。
     * 取 R 是为了暗态正偏时也有物理量纲（中性区 R 比 ni/τeff 大十几个
     * 数量级）；保留 ni/τeff 是因为暗态零偏（平衡态）R≡G≡0，完全没有
     * 下限时 cont_scale 会退回 1.0，舍入噪声把 rel 撑到 O(1)。 */
    double smax = 0.0;
    for (int i = 0; i < n; i++) {
        double t = 1.0 / (1.0 / m->taun[i] + 1.0 / m->taup[i]);
        double s = fmax(fabs(rnet[i]), fabs(m->G[i]));
        if (m->ni[i] / t > s) s = m->ni[i] / t;
        if (s > smax) smax = s;
    }

    /* 两端紧邻接触层的**两个**自由节点的连续性行不参与判据。
     * 理想 Ohmic 金属侧的载流子密度与体内相差十几个数量级，中间积累层
     * 只有 ~0.2 nm，实用网格解析不了；再往外一个节点仍落在同一层边界层里
     * （1.9 eV 价带台阶把空穴堆在头几个节点上，正偏 1.3 V 时 p≈9e18）。
     * 这些行的通量不平衡随 1/h 增长（实测 101→397：1.3e-3→6.1e-2），但
     * 不代表体内方程没解到位：同一偏压下 J 在 101/201/401 上只差 1e-3 级，
     * 而失败边界反而随加密往下掉——说明卡住的是判据而不是解。
     * 注意：这不影响 1500nm 的假收敛防线，那道防线用的是 eq_minority
     * 替换行上的 hid，与这里的界面行无关。 */
    int first_free = -1, first_free2 = -1, last_free = -1, last_free2 = -1;
    if (rel_out) {
        int cnt = 0;
        if (m->iface_excl[0])
        for (int i = 0; i < n && cnt < 2; i++) {
            if (m->bc[i] || m->cpl[i]) continue;
            if (cnt == 0) first_free = i; else first_free2 = i;
            cnt++;
        }
        cnt = 0;
        if (m->iface_excl[1])
        for (int i = n - 1; i >= 0 && cnt < 2; i--) {
            if (m->bc[i] || m->cpl[i]) continue;
            if (cnt == 0) last_free = i; else last_free2 = i;
            cnt++;
        }
    }

    for (int i = 0; i < n; i++) {
        if (m->bc[i]) {
            int e = m->bc[i] - 1;
            r[i]           = u[i]           - m->u_bc[e];
            r[n + i]       = u[n + i]       - m->wn_bc[e];
            r[2 * n + i]   = u[2 * n + i]   - m->wp_bc[e];
            double a = fabs(r[i]);
            if (fabs(r[n+i]) > a) a = fabs(r[n+i]);
            if (fabs(r[2*n+i]) > a) a = fabs(r[2*n+i]);
            if (a > rmax) rmax = a;
            rsum2 += r[i]*r[i] + r[n+i]*r[n+i] + r[2*n+i]*r[2*n+i];
            REL_ACC_K(a, 5);
            continue;
        }

        /* ABI 10（B36）：内部浮动欧姆电极（界面两侧双节点 42/43）：
         * 两侧都按理想 ohmic 接触钉死 ψ（各自层电中性值随 V_j 平移）、
         * φn=φp=V_j；V_j 由第 3n+1 行总电流平衡方程定。 */
        if (i == m->fr_node || i == m->fr_node + 1) {
            double uv = m->fr_V / m->Vt;
            int left = (i == m->fr_node);
            double un = left ? m->fr_un0 : m->fr_un1;
            int nb = left ? (i - 1) : (i + 1);     /* 内侧邻点（同子电池） */
            int maj_n = (m->Nd[i] >= m->Na[i]);    /* 多数载流子：电子? */
            r[i] = u[i] - (un - uv);
            if (maj_n) {
                r[n + i]     = u[n + i]     - uv;
                r[2 * n + i] = u[2 * n + i] - u[2 * n + nb];
            } else {
                r[2 * n + i] = u[2 * n + i] - uv;
                r[n + i]     = u[n + i]     - u[n + nb];
            }
            double a = fabs(r[i]);
            if (fabs(r[n+i]) > a) a = fabs(r[n+i]);
            if (fabs(r[2*n+i]) > a) a = fabs(r[2*n+i]);
            if (a > rmax) rmax = a;
            rsum2 += r[i]*r[i] + r[n+i]*r[n+i] + r[2*n+i]*r[2*n+i];
            REL_ACC_K(a, 9);
            continue;
        }

        double hL = m->h[i-1];
        double hR = m->h[i];
        double hc = m->hc[i];

        /* ---- Poisson ---- */
        double fluxR = m->eps[i+1] * (u[i+1] - u[i]) * m->Vt / hR;
        double fluxL = m->eps[i]   * (u[i]   - u[i-1]) * m->Vt / hL;
        double fterm = (fluxR - fluxL) / (PVK_Q_C * hc);
        double Qtrap = 0.0;
        if (m->trap_charge) {
            double Rt;
            trap_eval_mode(m, i, nbuf[i], pbuf[i], &Rt, &Qtrap);
        }
        double cterm = pbuf[i] - nbuf[i] + m->Nd[i] - m->Na[i] + Qtrap
                       + dos_charge(m, i, nbuf[i], pbuf[i]);
        if (m->ion_c) cterm += m->ion_z * m->ion_scale * m->ion_c[i];
        if (i == m->iface_sheet_node) {
            int sn = iface_trap_node(m, i);
            double qs = m->iface_sheet_cm2;
            if (m->iface_trap_enable)
                qs = (m->iface_trap_mode == 1)
                     ? 0.0 : iface_trap_charge(m, sn, nbuf[sn], pbuf[sn]);
            cterm += qs / m->hc[i];
        }
        r[i] = fterm + cterm;
        {
            double den = fabs(fterm);
            if (fabs(cterm) > den) den = fabs(cterm);
            if (den < 1.0) den = 1.0;
            double a = fabs(r[i]) / den;
            if (a > rmax) rmax = a;
            rsum2 += a * a;
            /* 收敛判据用的相对残差下限取 1e10 cm⁻³：界面附近 n、p 都
             * 极小（1e-17 / 1e5 量级）时，绝对残差 ~1e4 cm⁻³ 只是离散
             * 误差的噪声，却会让 |r|/max(|f|,|c|) 停在 1e-2 以上，把
             * 已经解到位的解判成未收敛。 */
            { double denm = den < 1e10 ? 1e10 : den;
              /* ABI 10：浮动电极旁的中性重掺杂节点 ct 近乎严格中和，
               * 绝对 Poisson 噪声 ~1e9–1e10 相对 1e10 下限成 O(0.4)。
               * fr 开启时把下限抬到密度尺度 1e-8·(n+p+Nd+Na)（1e12 对应
               * Na=1e20 → 电荷相对误差 1e-8，电场误差可忽略）。 */
              if (m->fr_node >= 0) {
                  double dscale = nbuf[i] + pbuf[i]
                                  + fabs(m->Nd[i]) + fabs(m->Na[i]);
                  if (1e-8 * dscale > denm) denm = 1e-8 * dscale;
              }
              REL_ACC_K(fabs(r[i]) / denm, 0); }
        }

        /* ---- 电子连续 ----
         * 按当地载流子密度归一化：异质结界面两侧可差几十个数量级，
         * 固定尺度会让该行残差塌到 1e-30 或涨到 1e30。
         *
         * 异质结界面：SG 的 Bernoulli 自变量必须是“广义带边差”，
         * 只用电势差 Δψ 时不满足界面细致平衡。推导（等准费米 ⇒ 零电流）：
         *   n_R/n_L = (Nc_R/Nc_L)·exp(Δψ/Vt + Δχ/Vt)
         *   零电流条件 n_R·B(δ) = n_L·B(-δ)，而 B(-δ)/B(δ) = e^δ
         *   ⇒ e^δ = n_R/n_L ⇒ δn = Δψ/Vt + Δχ/Vt + ln(Nc_R/Nc_L)
         * 少这一项时零电流条件会多出 exp(Δχ/Vt)（最大 e^96）的残余通量，
         * 暗态在界面处根本无解 —— 这就是 Spiro/Au、TiO2/钙钛矿节点的奇异源。
         * 等效地：δn 就是“带边 + kT·lnNc”这个广义能级之差除以 Vt。 */
        double duR = u[i+1] - u[i];
        double duL = u[i]   - u[i-1];
        double dnR, dnL, dpR, dpL;
        if (m->fd_enable) {
            /* FD 细致平衡：Bernoulli 自变量用 ln(浓度比)−Δ(un/Vt)/Δ(up/Vt)，
             * Boltzmann 极限下恒等于原带边差表达式。 */
            dnR = fd_log(nbuf[i+1], nbuf[i]) - (u[n+i+1] - u[n+i]);
            dnL = fd_log(nbuf[i], nbuf[i-1]) - (u[n+i] - u[n+i-1]);
            dpR = fd_log(pbuf[i], pbuf[i+1]) - (u[2*n+i+1] - u[2*n+i]);
            dpL = fd_log(pbuf[i-1], pbuf[i]) - (u[2*n+i] - u[2*n+i-1]);
        } else {
            dnR = duR + (m->chis[i+1] - m->chis[i]) + log(m->Nc[i+1] / m->Nc[i]);
            dnL = duL + (m->chis[i]   - m->chis[i-1]) + log(m->Nc[i] / m->Nc[i-1]);
            /* 空穴与之对称（Ev = Ec - Eg，注意 p 的指数里是 (Ev-Efp)/Vt，
             * 所以零电流条件 p_L/p_R = e^δp 给出的带边项符号与电子相反）：
             *   δp = Δψ/Vt + Δχ/Vt + ΔEg/Vt + ln(Nv_L/Nv_R) */
            dpR = duR + (m->chis[i+1] - m->chis[i])
                  + (m->egs[i+1] - m->egs[i]) + log(m->Nv[i] / m->Nv[i+1]);
            dpL = duL + (m->chis[i]   - m->chis[i-1])
                  + (m->egs[i]   - m->egs[i-1]) + log(m->Nv[i-1] / m->Nv[i]);
        }
        double jnR = edge_flux_n(m, i, nbuf[i], nbuf[i+1], dnR, m->mun[i+1]);
        double jnL = edge_flux_n(m, i - 1, nbuf[i-1], nbuf[i], dnL, m->mun[i]);
        double src = rnet[i] - m->G[i];
        if (m->organic_any && m->org_flags && m->org_flags[i]) {
            int fl = m->org_flags[i];
            double P = (fl & (PVK_ORG_SINGLET | PVK_ORG_S_DISSOC))
                       ? organic_P(m, i, u) : 0.0;
            src = rnet[i] - organic_gfac(m, i, P) * m->G[i];
        }
        if (i == m->iface_sheet_node && m->iface_trap_enable &&
            m->iface_trap_mode != 2) {
            int sn = iface_trap_node(m, i);
            src += iface_trap_rate(m, sn, nbuf[sn], pbuf[sn]) / m->hc[i];
        }
        if (m->iface_srv_n) src += iface_srv_node_src(m, i, nbuf, pbuf);
        int iface_row = (i == first_free || i == first_free2 ||
                         i == last_free || i == last_free2);

        /* ---- 空穴连续 ---- */
        double jpR = edge_flux_p(m, i, pbuf[i], pbuf[i+1], dpR, m->mup[i+1]);
        double jpL = edge_flux_p(m, i - 1, pbuf[i-1], pbuf[i], dpL, m->mup[i]);

        /* ---- 有限表面复合（端点即半导体的裸结 deck）----
         * 端部第一个自由节点的**少子**边界通量改用 J_surf = S·(c-c0)，
         * 不再用它与钉扎节点之间的 SG 通量：那条边落在网格解析不了的
         * 表面边界层里（2 nm 尺度，德拜/扩散长度都远小于它）。
         * 多数载流子仍走 SG（ohmic 电流不受影响）。
         * 符号：外流方向左端 -x、右端 +x。电子电流取 +x 为正、空穴同号，
         * 所以左端 jpL=-fo（空穴少子）、jnL=+fo（电子少子）；右端反之。 */
        if (m->srv[0] > 0.0 && i == m->free_first) {
            double fo = srv_out_flux(m->srv[0], m->ni[i], nbuf[i], pbuf[i]);
            if (nbuf[i] >= pbuf[i]) jpL = -fo;   /* 空穴少子 */
            else                    jnL = fo;    /* 电子少子 */
        }
        if (m->srv[1] > 0.0 && i == m->free_last) {
            double fo = srv_out_flux(m->srv[1], m->ni[i], nbuf[i], pbuf[i]);
            if (nbuf[i] >= pbuf[i]) jpR = fo;
            else                    jnR = -fo;
        }

        /* ---- 接触层隐式处理 ----
         * 电极旁的积累层德拜长度可到 0.1 nm，网格（哪怕 refine=2 的
         * 0.4 nm）解析不了。与其让连续性方程去追这个边界层（通量
         * 噪声把相对残差抬到 O(1)，Newton 永远停不下来），不如把这一层
         * 归入接触：**多数**载流子的 φ 钉在电极费米能级（无限复合），
         * **少数**载流子的 φ 沿接触层平到体内（∂φ/∂x=0 ⇔ J=0），即
         * 选择性接触。少子若也钉死，TiO2/钙钛矿这种 ~1.9 eV 价带台阶
         * 的界面会被当透明接触，正偏下把空穴灌到 1e19 且界面通量发散。
         * 载流子密度仍由 Poisson 与 ψ 自洽给出。Poisson 行保留。 */
        if (m->cpl[i]) {
            int e = m->cpl[i] - 1;
            if (m->contact_mode == 1) {
                /* 欧姆接触：两端 QFL 都钉在电极费米能级 */
                r[n + i]     = u[n + i]     - m->wn_bc[e];
                r[2 * n + i] = u[2*n + i]   - m->wp_bc[e];
            } else {
                int in = (m->cpl[i] == 1) ? i + 1 : i - 1;   /* 朝器件内部 */
                int has_in = (in >= 0 && in < n);
                int maj = m->cpl_maj ? m->cpl_maj[i] : 0;
                if (maj == 1) {      /* 电子多数：钉 φn，空穴零电流 */
                    r[n + i]     = u[n + i] - m->wn_bc[e];
                    r[2 * n + i] = has_in ? u[2*n + i] - u[2*n + in]
                                          : u[2*n + i] - m->wp_bc[e];
                } else if (maj == 2) { /* 空穴多数：钉 φp，电子零电流 */
                    r[2 * n + i] = u[2*n + i] - m->wp_bc[e];
                    r[n + i]     = has_in ? u[n + i] - u[n + in]
                                          : u[n + i] - m->wn_bc[e];
                } else {
                    r[n + i]     = u[n + i]     - m->wn_bc[e];
                    r[2 * n + i] = u[2*n + i]   - m->wp_bc[e];
                }
            }
            double sc = fabs(r[n+i]);
            if (fabs(r[2*n+i]) > sc) sc = fabs(r[2*n+i]);
            if (sc > rmax) rmax = sc;
            rsum2 += r[n+i]*r[n+i] + r[2*n+i]*r[2*n+i];
            REL_ACC_K(r[n + i], 9);
            REL_ACC_K(r[2*n + i], 10);
            continue;
        }

        if (m->eq_minority) {
            /* 少数载流子退化时换成 φn=φp。两种触发条件：
             *  - 相对：比另一种低 6 个数量级以上；
             *  - 绝对：比本层 ni 还低 20 个数量级（深耗尽区两者都极小）。 */
            int e_deg = (nbuf[i] < 1e-6 * pbuf[i]) || (nbuf[i] < 1e-20 * m->ni[i]);
            int p_deg = (pbuf[i] < 1e-6 * nbuf[i]) || (pbuf[i] < 1e-20 * m->ni[i]);
            if (e_deg && p_deg) p_deg = 0;   /* 两条都换会变成同一个方程 */
            if (e_deg) {
                r[n + i] = u[n + i] - u[2*n + i];
                REL_ACC_K(r[n + i], 3);
                if (hidden_out && !iface_row) {
                    double sc = cont_scale(jnR, jnL, jnR + jpR, jnL + jpL, hc, smax);
                    double hp = fabs((jnR - jnL) / hc - src) / sc;
                    if (!isfinite(hp)) hp = 1e6;
                    if (hp > hidden) {
                        hidden = hp; hid_node = i; hid_kind = 1;
                        hid_num = fabs((jnR - jnL) / hc - src); hid_scale = sc;
                    }
                }
            }
            if (p_deg) {
                r[2 * n + i] = u[2*n + i] - u[n + i];
                REL_ACC_K(r[2*n + i], 4);
                if (hidden_out && !iface_row) {
                    double sc = cont_scale(jpR, jpL, jnR + jpR, jnL + jpL, hc, smax);
                    double hp = fabs((jpR - jpL) / hc + src) / sc;
                    if (!isfinite(hp)) hp = 1e6;
                    if (hp > hidden) {
                        hidden = hp; hid_node = i; hid_kind = 2;
                        hid_num = fabs((jpR - jpL) / hc + src); hid_scale = sc;
                    }
                }
            }
            if (!e_deg) {
                double den = nbuf[i] > 1e-280 ? nbuf[i] : 1e-280;
                r[n + i] = ((jnR - jnL) / hc - src) / den;
                { double rc = fabs((jnR - jnL) / hc - src)
                                  / cont_scale(jnR, jnL, jnR + jpR, jnL + jpL, hc, smax);
                  if (!iface_row) REL_ACC_K(rc, 1); }
            }
            if (!p_deg) {
                double den = pbuf[i] > 1e-280 ? pbuf[i] : 1e-280;
                r[2 * n + i] = ((jpR - jpL) / hc + src) / den;
                { double rc = fabs((jpR - jpL) / hc + src)
                                  / cont_scale(jpR, jpL, jnR + jpR, jnL + jpL, hc, smax);
                  if (!iface_row) REL_ACC_K(rc, 2); }
            }
        } else {
            double den_n = nbuf[i] > 1e-280 ? nbuf[i] : 1e-280;
            double den_p = pbuf[i] > 1e-280 ? pbuf[i] : 1e-280;
            r[n + i] = ((jnR - jnL) / hc - src) / den_n;
            { double rc = fabs((jnR - jnL) / hc - src)
                              / cont_scale(jnR, jnL, jnR + jpR, jnL + jpL, hc, smax);
              if (!iface_row) REL_ACC_K(rc, 1); }
            r[2 * n + i] = ((jpR - jpL) / hc + src) / den_p;
            { double rc = fabs((jpR - jpL) / hc + src)
                              / cont_scale(jpR, jpL, jnR + jpR, jnL + jpL, hc, smax);
              if (!iface_row) REL_ACC_K(rc, 2); }
        }

        /* 被排除的界面行：只记诊断值（归一尺度与 REL_ACC 相同） */
        if (iface_row) {
            double rcn = fabs((jnR - jnL) / hc - src)
                       / cont_scale(jnR, jnL, jnR + jpR, jnL + jpL, hc, smax);
            double rcp = fabs((jpR - jpL) / hc + src)
                       / cont_scale(jpR, jpL, jnR + jpR, jnL + jpL, hc, smax);
            double rc = fmax(rcn, rcp);
            if (!isfinite(rc)) rc = 1e6;
            if (rc > iface_diag) iface_diag = rc;
        }

        {
            double scn = fabs(r[n+i]), scp = fabs(r[2*n+i]);
            double sc = scn > scp ? scn : scp;
            if (sc > rmax) { rmax = sc; rmax_i = i; rmax_k = (scn >= scp) ? 1 : 2; }
            rsum2 += r[n+i]*r[n+i] + r[2*n+i]*r[2*n+i];
        }
    }
    /* ABI 10（B36-C2）：V_j 由外层标量迭代给定，内层不再把界面电流平衡
     * 并入 2-范数（fr_node>=0 与默认路径的残差口径一致）。 */
    if (!isfinite(rmax) || !isfinite(rsum2)) {
        if (rel_out) *rel_out = 1e300;
        if (hidden_out) *hidden_out = 1e300;
        return 1e300;
    }
    if (rel_out) {
        *rel_out = relcnt > 0 ? sqrt(relsum / (double)relcnt) : 0.0;
        if (getenv("PVK_DEBUG") && relpeak > 1e-1 && reli >= 0) {
            /* kind: 0=Poisson 1=电子连续 2=空穴连续 3/4=φn=φp 5=边界 */
            fprintf(stderr,
                    "[pvk] rel peak=%.3e node=%d layer=%d kind=%d x=%.2f nm "
                    "n=%.3g p=%.3g\n",
                    relpeak, reli, m->node_layer[reli], relkind,
                    m->x[reli] * 1e7, nbuf[reli], pbuf[reli]);
        }
        /* 两端界面行（已排除在判据外）的不平衡度，仅诊断用 */
        if (getenv("PVK_DEBUG") && iface_diag > 1e-2)
            fprintf(stderr, "[pvk] iface rows (excluded): imbalance=%.2e\n",
                    iface_diag);
    }
    if (hidden_out) *hidden_out = hidden;
    if (getenv("PVK_DEBUG") && hidden > 1e-2 && hid_node >= 0) {
        fprintf(stderr,
                "[pvk] hid=%.3e node=%d layer=%d kind=%d x=%.2f nm "
                "n=%.3g p=%.3g num=%.3e scale=%.3e\n",
                hidden, hid_node, m->node_layer[hid_node], hid_kind,
                m->x[hid_node] * 1e7, nbuf[hid_node], pbuf[hid_node],
                hid_num, hid_scale);
    }
    if (getenv("PVK_DEBUG") && rmax > 1e-1 && rmax_i >= 0) {
        fprintf(stderr,
                "[pvk] rmax=%.3e node=%d layer=%d kind=%d x=%.2f nm n=%.3g p=%.3g\n",
                rmax, rmax_i, m->node_layer[rmax_i], rmax_k,
                m->x[rmax_i] * 1e7, nbuf[rmax_i], pbuf[rmax_i]);
    }
    /* 2-范数：Newton 方向是它的下降方向（∞-范数不保证），线搜索用它 */
    return sqrt(rsum2 / (double)(3 * n + (m->fr_node >= 0 ? 1 : 0)));
}

/* ─────────────────────────────────────────────────────────────────────
 * 局部残差（单节点三行）
 *
 * 数值雅可比只需要被扰动节点 ±1 的残差行，但 residual() 每次都扫全器件
 * （O(n)），3n 列的代价就是 O(n²)。这里把单节点的三行公式抽出来，
 * 配合预计算的 nbuf/pbuf/rnet 复用，使整块雅可比的代价降到 O(n)。
 * 公式必须与 residual() 逐项一致（含 bc / 接触层 / 少子退化分支）。
 * ───────────────────────────────────────────────────────────────────── */
static void residual_local(const pvk_model* m, const double* u, int i,
                           const double* nbuf, const double* pbuf,
                           const double* rnet, double out[3]) {
    const int n = m->n;

    if (m->bc[i]) {
        int e = m->bc[i] - 1;
        out[0] = u[i]           - m->u_bc[e];
        out[1] = u[n + i]       - m->wn_bc[e];
        out[2] = u[2 * n + i]   - m->wp_bc[e];
        return;
    }
    /* ABI 10（B36-C2）：内部浮动欧姆电极（双节点，选择性接触口径）：
     * ψ 钉中性值随 Vj 平移；多数载流子 φ=uv；少数载流子 φ 与内侧邻点
     * 拉平（零少子电流，与内核 cpl 接触模型/Stage 1 子电池端点一致）。 */
    if (i == m->fr_node || i == m->fr_node + 1) {
        double uv = m->fr_V / m->Vt;
        int left = (i == m->fr_node);
        double un = left ? m->fr_un0 : m->fr_un1;
        int nb = left ? (i - 1) : (i + 1);
        int maj_n = (m->Nd[i] >= m->Na[i]);
        out[0] = u[i] - (un - uv);
        if (maj_n) {
            out[1] = u[n + i]     - uv;
            out[2] = u[2 * n + i] - u[2 * n + nb];
        } else {
            out[2] = u[2 * n + i] - uv;
            out[1] = u[n + i]     - u[n + nb];
        }
        return;
    }

    double hL = m->h[i-1];
    double hR = m->h[i];
    double hc = m->hc[i];

    double fluxR = m->eps[i+1] * (u[i+1] - u[i]) * m->Vt / hR;
    double fluxL = m->eps[i]   * (u[i]   - u[i-1]) * m->Vt / hL;
    double fterm = (fluxR - fluxL) / (PVK_Q_C * hc);
    double Qtrap = 0.0;
    if (m->trap_charge) {
        double Rt;
        trap_eval(m, i, nbuf[i], pbuf[i], &Rt, &Qtrap);
    }
    out[0] = fterm + (pbuf[i] - nbuf[i] + m->Nd[i] - m->Na[i] + Qtrap
                      + dos_charge(m, i, nbuf[i], pbuf[i]));
    if (m->ion_c) out[0] += m->ion_z * m->ion_scale * m->ion_c[i];
    if (i == m->iface_sheet_node) {
        int sn = iface_trap_node(m, i);
        double qs = m->iface_sheet_cm2;
        if (m->iface_trap_enable)
            qs = (m->iface_trap_mode == 1)
                 ? 0.0 : iface_trap_charge(m, sn, nbuf[sn], pbuf[sn]);
        out[0] += qs / m->hc[i];
    }

    if (m->cpl[i]) {
        int e = m->cpl[i] - 1;
        if (m->contact_mode == 1) {
            out[1] = u[n + i]     - m->wn_bc[e];
            out[2] = u[2 * n + i] - m->wp_bc[e];
            return;
        }
        int in = (m->cpl[i] == 1) ? i + 1 : i - 1;
        int has_in = (in >= 0 && in < n);
        int maj = m->cpl_maj ? m->cpl_maj[i] : 0;
        if (maj == 1) {
            out[1] = u[n + i] - m->wn_bc[e];
            out[2] = has_in ? u[2*n + i] - u[2*n + in]
                            : u[2*n + i] - m->wp_bc[e];
        } else if (maj == 2) {
            out[2] = u[2*n + i] - m->wp_bc[e];
            out[1] = has_in ? u[n + i] - u[n + in]
                            : u[n + i] - m->wn_bc[e];
        } else {
            out[1] = u[n + i]     - m->wn_bc[e];
            out[2] = u[2 * n + i] - m->wp_bc[e];
        }
        return;
    }

    double duR = u[i+1] - u[i];
    double duL = u[i]   - u[i-1];
    double dnR, dnL, dpR, dpL;
    if (m->fd_enable) {
        dnR = fd_log(nbuf[i+1], nbuf[i]) - (u[n+i+1] - u[n+i]);
        dnL = fd_log(nbuf[i], nbuf[i-1]) - (u[n+i] - u[n+i-1]);
        dpR = fd_log(pbuf[i], pbuf[i+1]) - (u[2*n+i+1] - u[2*n+i]);
        dpL = fd_log(pbuf[i-1], pbuf[i]) - (u[2*n+i] - u[2*n+i-1]);
    } else {
        dnR = duR + (m->chis[i+1] - m->chis[i]) + log(m->Nc[i+1] / m->Nc[i]);
        dnL = duL + (m->chis[i]   - m->chis[i-1]) + log(m->Nc[i] / m->Nc[i-1]);
        dpR = duR + (m->chis[i+1] - m->chis[i])
              + (m->egs[i+1] - m->egs[i]) + log(m->Nv[i] / m->Nv[i+1]);
        dpL = duL + (m->chis[i]   - m->chis[i-1])
              + (m->egs[i]   - m->egs[i-1]) + log(m->Nv[i-1] / m->Nv[i]);
    }
    double jnR = edge_flux_n(m, i, nbuf[i], nbuf[i+1], dnR, m->mun[i+1]);
    double jnL = edge_flux_n(m, i - 1, nbuf[i-1], nbuf[i], dnL, m->mun[i]);
    double jpR = edge_flux_p(m, i, pbuf[i], pbuf[i+1], dpR, m->mup[i+1]);
    double jpL = edge_flux_p(m, i - 1, pbuf[i-1], pbuf[i], dpL, m->mup[i]);
    double src = rnet[i] - m->G[i];
    if (m->organic_any && m->org_flags && m->org_flags[i]) {
        int fl = m->org_flags[i];
        double P = (fl & (PVK_ORG_SINGLET | PVK_ORG_S_DISSOC))
                   ? organic_P(m, i, u) : 0.0;
        src = organic_rnet(m, i, nbuf[i], pbuf[i], P, rnet[i])
              - organic_gfac(m, i, P) * m->G[i];
    }
    if (i == m->iface_sheet_node && m->iface_trap_enable &&
        m->iface_trap_mode != 2) {
        int sn = iface_trap_node(m, i);
        src += iface_trap_rate(m, sn, nbuf[sn], pbuf[sn]) / m->hc[i];
    }
    if (m->iface_srv_n) src += iface_srv_node_src(m, i, nbuf, pbuf);

    /* 有限表面复合：与 residual() 中的边界通量替换逐项一致 */
    if (m->srv[0] > 0.0 && i == m->free_first) {
        double fo = srv_out_flux(m->srv[0], m->ni[i], nbuf[i], pbuf[i]);
        if (nbuf[i] >= pbuf[i]) jpL = -fo;
        else                    jnL = fo;
    }
    if (m->srv[1] > 0.0 && i == m->free_last) {
        double fo = srv_out_flux(m->srv[1], m->ni[i], nbuf[i], pbuf[i]);
        if (nbuf[i] >= pbuf[i]) jpR = fo;
        else                    jnR = -fo;
    }

    if (m->eq_minority) {
        int e_deg = (nbuf[i] < 1e-6 * pbuf[i]) || (nbuf[i] < 1e-20 * m->ni[i]);
        int p_deg = (pbuf[i] < 1e-6 * nbuf[i]) || (pbuf[i] < 1e-20 * m->ni[i]);
        if (e_deg && p_deg) p_deg = 0;
        if (!e_deg) {
            double den = nbuf[i] > 1e-280 ? nbuf[i] : 1e-280;
            out[1] = ((jnR - jnL) / hc - src) / den;
        } else {
            out[1] = u[n + i] - u[2 * n + i];
        }
        if (!p_deg) {
            double den = pbuf[i] > 1e-280 ? pbuf[i] : 1e-280;
            out[2] = ((jpR - jpL) / hc + src) / den;
        } else {
            out[2] = u[2 * n + i] - u[n + i];
        }
    } else {
        double den_n = nbuf[i] > 1e-280 ? nbuf[i] : 1e-280;
        double den_p = pbuf[i] > 1e-280 ? pbuf[i] : 1e-280;
        out[1] = ((jnR - jnL) / hc - src) / den_n;
        out[2] = ((jpR - jpL) / hc + src) / den_p;
    }
}

/* ─────────────────────────────────────────────────────────────────────
 * 带状 LU（部分选主元）
 *
 * 残差按（方程类型 t, 节点 i）排列、未知量按（变量类型 s, 节点 j）排列时，
 * 每个方程只耦合 j = i-1,i,i+1。把未知量和方程都重排成“节点主序”
 * （r = 3i+t, c = 3j+s）后，矩阵是带宽 5 的带状矩阵：
 *   |r-c| = |3(i-j)+(t-s)| <= 3+2 = 5
 * 带状 LU（下带宽 5、上带宽 5）配合部分选主元，复杂度 O(n)，且主元
 * 可以跨节点交换 —— 这是块 Thomas 做不到的（它对近奇异对角块不稳）。
 *
 * 选主元后上带宽会增长到 下带宽+上带宽 = 10（标准结论），所以按
 * BL=5、BU=10 存储，共 16 条对角线。A(r,c) 存在 ab[r*16 + (c-r+5)]。
 * ───────────────────────────────────────────────────────────────────── */
#define PVK_BW_L 5
#define PVK_BW_U 10
#define PVK_BW_W (PVK_BW_L + PVK_BW_U + 1)

/* 行均衡 + 对角正则 + 带状 LU + 回代；b 既作右端也作解。 */
static int band_solve(int nn, double* ab, double* b) {
    const int w = PVK_BW_W;

    for (int i = 0; i < nn; i++) {
        double* row = ab + (size_t)i * w;
        double s = 0.0;
        for (int k = 0; k < w; k++) {
            double v = fabs(row[k]);
            if (v > s) s = v;
        }
        if (!(s > 1e-290) || !isfinite(s)) {
            if (getenv("PVK_DEBUG"))
                fprintf(stderr, "[pvk] band row %d degenerate (freeze)\n", i);
            for (int k = 0; k < w; k++) row[k] = 0.0;
            row[PVK_BW_L] = 1.0;
            b[i] = 0.0;
            continue;
        }
        double inv = 1.0 / s;
        for (int k = 0; k < w; k++) row[k] *= inv;
        b[i] *= inv;
    }
    for (int i = 0; i < nn; i++) ab[(size_t)i * w + PVK_BW_L] += 1e-10;

    for (int k = 0; k < nn; k++) {
        int rmax = k + PVK_BW_L;
        if (rmax >= nn) rmax = nn - 1;
        int piv = k;
        double best = fabs(ab[(size_t)k * w + PVK_BW_L]);
        for (int r = k + 1; r <= rmax; r++) {
            double v = fabs(ab[(size_t)r * w + (k - r + PVK_BW_L)]);
            if (v > best) { best = v; piv = r; }
        }
        if (!(best > 1e-14) || !isfinite(best)) return -1;
        if (piv != k) {
            int c0 = piv - PVK_BW_L; if (c0 < 0) c0 = 0;
            int c1 = k + PVK_BW_U;   if (c1 >= nn) c1 = nn - 1;
            for (int c = c0; c <= c1; c++) {
                double* rk = ab + (size_t)k   * w + (c - k   + PVK_BW_L);
                double* rp = ab + (size_t)piv * w + (c - piv + PVK_BW_L);
                double t = *rk; *rk = *rp; *rp = t;
            }
            double t = b[k]; b[k] = b[piv]; b[piv] = t;
        }
        double akk = ab[(size_t)k * w + PVK_BW_L];
        for (int i = k + 1; i <= rmax; i++) {
            double* ri = ab + (size_t)i * w;
            double f = ri[k - i + PVK_BW_L] / akk;
            if (f == 0.0) continue;
            ri[k - i + PVK_BW_L] = 0.0;
            int cmax = k + PVK_BW_U; if (cmax >= nn) cmax = nn - 1;
            if (i + PVK_BW_U < cmax) cmax = i + PVK_BW_U;
            for (int c = k + 1; c <= cmax; c++)
                ri[c - i + PVK_BW_L] -= f * ab[(size_t)k * w + (c - k + PVK_BW_L)];
            b[i] -= f * b[k];
        }
    }

    for (int i = nn - 1; i >= 0; i--) {
        double s = b[i];
        int cmax = i + PVK_BW_U; if (cmax >= nn) cmax = nn - 1;
        for (int c = i + 1; c <= cmax; c++)
            s -= ab[(size_t)i * w + (c - i + PVK_BW_L)] * b[c];
        double aii = ab[(size_t)i * w + PVK_BW_L];
        if (!(fabs(aii) > 1e-300) || !isfinite(aii)) return -1;
        b[i] = s / aii;
    }
    for (int i = 0; i < nn; i++) if (!isfinite(b[i])) return -1;
    return 0;
}

/* ─────────────────────────────────────────────────────────────────────
 * 三对角 LU（部分选主元）
 *
 * 平衡态 Poisson 只有 ψ 一个未知量，每个方程只耦合 i-1,i,i+1。
 * 部分选主元会让上带宽增长到 2，所以按 BL=1、BU=2 存 4 条对角线：
 *   ab[i*4 + (c - i + 1)]
 * 复杂度 O(n)，替代原来 dense_solve 的 O(n^3)。行均衡 / 对角正则 /
 * 奇异行冻结的语义与 band_solve 保持一致。
 * ───────────────────────────────────────────────────────────────────── */
#define PVK_TRI_W 4
static int tri_solve(int nn, double* ab, double* b) {
    const int w = PVK_TRI_W;

    for (int i = 0; i < nn; i++) {
        double* row = ab + (size_t)i * w;
        double s = 0.0;
        for (int k = 0; k < w; k++) {
            double v = fabs(row[k]);
            if (v > s) s = v;
        }
        if (!(s > 1e-290) || !isfinite(s)) {
            if (getenv("PVK_DEBUG"))
                fprintf(stderr, "[pvk] tri row %d degenerate (freeze)\n", i);
            for (int k = 0; k < w; k++) row[k] = 0.0;
            row[1] = 1.0;
            b[i] = 0.0;
            continue;
        }
        double inv = 1.0 / s;
        for (int k = 0; k < w; k++) row[k] *= inv;
        b[i] *= inv;
    }
    for (int i = 0; i < nn; i++) ab[(size_t)i * w + 1] += 1e-10;

    for (int k = 0; k < nn; k++) {
        int rmax = k + 1;
        if (rmax >= nn) rmax = nn - 1;
        int piv = k;
        double best = fabs(ab[(size_t)k * w + 1]);
        for (int r = k + 1; r <= rmax; r++) {
            double v = fabs(ab[(size_t)r * w + (k - r + 1)]);
            if (v > best) { best = v; piv = r; }
        }
        if (!(best > 1e-14) || !isfinite(best)) return -1;
        if (piv != k) {
            /* 列 c<k 在消元后已显式置零，只需交换 c>=k 的部分 */
            int c0 = piv - 1;
            if (c0 < 0) c0 = 0;
            int c1 = k + 2;
            if (c1 >= nn) c1 = nn - 1;
            for (int c = c0; c <= c1; c++) {
                double* rk = ab + (size_t)k   * w + (c - k   + 1);
                double* rp = ab + (size_t)piv * w + (c - piv + 1);
                double t = *rk; *rk = *rp; *rp = t;
            }
            double t = b[k]; b[k] = b[piv]; b[piv] = t;
        }
        double akk = ab[(size_t)k * w + 1];
        int i = k + 1;
        if (i >= nn) continue;
        double f = ab[(size_t)i * w + (k - i + 1)] / akk;
        if (f != 0.0) {
            ab[(size_t)i * w + (k - i + 1)] = 0.0;
            int cmax = k + 2;
            if (cmax >= nn) cmax = nn - 1;
            if (i + 2 < cmax) cmax = i + 2;
            for (int c = k + 1; c <= cmax; c++)
                ab[(size_t)i * w + (c - i + 1)] -=
                    f * ab[(size_t)k * w + (c - k + 1)];
            b[i] -= f * b[k];
        }
    }

    for (int i = nn - 1; i >= 0; i--) {
        double s = b[i];
        int cmax = i + 2;
        if (cmax >= nn) cmax = nn - 1;
        for (int c = i + 1; c <= cmax; c++)
            s -= ab[(size_t)i * w + (c - i + 1)] * b[c];
        double aii = ab[(size_t)i * w + 1];
        if (!(fabs(aii) > 1e-300) || !isfinite(aii)) return -1;
        b[i] = s / aii;
    }
    for (int i = 0; i < nn; i++) if (!isfinite(b[i])) return -1;
    return 0;
}

/* ─────────────────────────────────────────────────────────────────────
 * 模型构建 / 释放
 * ───────────────────────────────────────────────────────────────────── */
static void model_free(pvk_model* m) {
    if (!m) return;
    pvk__free(m->eps);  pvk__free(m->chi); pvk__free(m->Eg);
    pvk__free(m->Nc);   pvk__free(m->Nv);
    pvk__free(m->mun);  pvk__free(m->mup);
    pvk__free(m->mun0); pvk__free(m->mup0);
    pvk__free(m->conmob_node);
    pvk__free(m->taun); pvk__free(m->taup); pvk__free(m->brad);
    pvk__free(m->augn); pvk__free(m->augp);
    pvk__free(m->trap_Nt); pvk__free(m->trap_Et);
    pvk__free(m->trap_sn); pvk__free(m->trap_sp);
    pvk__free(m->trap_dg); pvk__free(m->trap_kind);
    pvk__free(m->Nd);   pvk__free(m->Na);
    pvk__free(m->G);    pvk__free(m->ni);
    pvk__free(m->chis); pvk__free(m->egs);
    pvk__free(m->hc);
    pvk__free(m->bc);
    pvk__free(m->cpl);
    pvk__free(m->cpl_maj);
    pvk__free(m->org_flags);
    pvk__free(m->org_gamma);
    pvk__free(m->org_kd0);
    pvk__free(m->org_kf);
    pvk__free(m->org_qe);
    pvk__free(m->org_rst);
    if (m->dos) {
        for (int k = 0; k < m->n_layers; k++) {
            pvk__free(m->dos[k].log_n);
            pvk__free(m->dos[k].log_p);
            pvk__free(m->dos[k].log_t);
            pvk__free(m->dos[k].log_qp);
            pvk__free(m->dos[k].log_qn);
        }
        pvk__free(m->dos);
    }
    memset(m, 0, sizeof(*m));
}

/* homo=0 时把某层参数从参考值线性拉到 homo=1 的真实值。
 * 只用于平衡态求解的带边 homotopy（见 equilibrium_guess）。 */
static double homo_lerp(double v, double ref, double t) {
    return ref + t * (v - ref);
}

/* 某一层电中性时的 ψ/Vt（不含 U_ref）。
 * 解 A·e^z - B·e^-z = Nd - Na（A=Nc e^{χ/Vt}, B=Nv e^{-(χ+Eg)/Vt}）。
 *
 * 电极边界条件必须用它，而不是按“本征 / n 型 / p 型”分支套公式：
 * homotopy 里掺杂按 homo·Nd/Na 缩放，homo→0+ 时 Na→0，p 型分支的
 * -Vt·log(Na/Nv) 会跳到 +∞ 再掉回本征值，pin 住的接触电位在第一步
 * 就跳 0.2 V 以上。refine>0 时接触旁的网格只有 0.1 nm，这个跳变
 * 直接让 Poisson 的 Newton 在 it=0 线搜索失败。用统一的电中性解，
 * 电位随 homo 连续变化。
 *
 * 实现上用「本征点 + asinh」：ni = sqrt(Nc·Nv)·e^{-Eg/2Vt} 常常小到
 * 下溢（TiO2 的 Eg=3.2 eV 时 ni~1e-6），直接解二次式会丢精度，
 * 因此在 log 空间算 rho = (Nd-Na)/(2·ni)。 */
static double neutral_u(double Nc, double Nv, double chi, double eg,
                        double Nd, double Na, double Vt) {
    if (!(Nc > 0.0) || !(Nv > 0.0) || !(Vt > 0.0)) return 0.0;
    double ln_ni = 0.5 * (log(Nc) + log(Nv)) - eg / (2.0 * Vt);
    double u_i   = 0.5 * log(Nv / Nc) - chi / Vt - eg / (2.0 * Vt);
    double D = Nd - Na;
    if (D == 0.0 || !isfinite(ln_ni)) return u_i;

    /* delta = asinh(rho)，rho = D/(2·ni)，在 log 空间算模长 */
    double lrho = log(fabs(D)) - 0.6931471805599453 - ln_ni;
    double delta;
    if (lrho > 30.0)       delta = lrho + 0.6931471805599453;
    else if (lrho < -30.0) delta = exp(lrho);
    else                   delta = asinh(exp(lrho));
    return u_i + (D > 0.0 ? delta : -delta);
}

static int model_init(pvk_ctx* ctx, const pvk_device* dev, pvk_model* m,
                      double V_app, int eq_minority, double homo) {
    memset(m, 0, sizeof(*m));
    m->eq_minority = eq_minority;
    m->contact_mode = ctx->contact_mode;
    int n = ctx->mesh.n_node;
    if (n < 3) return PVK_EAPI;

    m->n = n;
    m->Vt = PVK_KB_EV * (dev->T_K > 0 ? dev->T_K : 300.0);
    m->V_app = V_app;
    m->x = ctx->mesh.x;
    m->h = ctx->mesh.dx;
    m->node_layer = ctx->mesh.node_layer;

    /* B24：逐节点掺杂剖面（opt-in）。启用且节点数匹配时 model_init 逐节点
     * 优先用 profile；homo 缩放照旧。默认关闭时以下分支全不进，逐位不变。 */
    int prof_on = (ctx->doping_prof_enable && ctx->doping_prof_nd &&
                   ctx->doping_prof_na && ctx->doping_prof_n == n);

    /* opt-in（B2）：解析 PVK_IFACE_SRV="sn,sp[,layer];..."（未设=关）。
     * 每项 layer 缺省 0（首层与第二层之间）；sn/sp 任一 <=0 视为该项关闭。 */
    m->iface_srv_n = 0;
    {
        const char* env = getenv("PVK_IFACE_SRV");
        if (env && env[0]) {
            char buf[512];
            strncpy(buf, env, sizeof(buf) - 1);
            buf[sizeof(buf) - 1] = '\0';
            char* tok = buf;
            while (tok && *tok && m->iface_srv_n < 8) {
                char* sep = strchr(tok, ';');
                if (sep) *sep = '\0';
                double sn = 0.0, sp = 0.0;
                int lay = 0, mode = 0;
                int got = sscanf(tok, "%lf,%lf,%d,%d", &sn, &sp, &lay, &mode);
                if (got >= 2 && sn > 0.0 && sp > 0.0 && isfinite(sn) &&
                    isfinite(sp) && lay >= 0) {
                    int k = m->iface_srv_n++;
                    m->iface_srv_layer[k] = lay;
                    m->iface_srv_sn[k] = sn;
                    m->iface_srv_sp[k] = sp;
                    m->iface_srv_mode[k] = (got >= 4 && mode == 1) ? 1 : 0;
                }
                tok = sep ? sep + 1 : NULL;
            }
            if (m->iface_srv_n > 0)
                pvk__log(ctx, PVK_LOG_INFO, "iface srv enabled (PVK_IFACE_SRV)");
        }
    }
    /* ABI 7：离子电荷指针（ctx 持久拥有；每次 model_init 重新挂接） */
    m->ion_c = (ctx->ion_enable && ctx->ion_c) ? ctx->ion_c : NULL;
    m->ion_z = ctx->ion_z;
    m->ion_scale = (homo > 0.0) ? (homo < 1.0 ? homo : 1.0) : 0.0;

    /* ABI 7-lite/7：定位固定 sheet 或界面 trap 的注入节点 */
    m->iface_sheet_node = -1;
    m->iface_sheet_cm2 = 0.0;
    m->iface_trap_enable = 0;
    m->iface_trap_side = 0;
    m->iface_trap_mode = 0;
    m->bulk_slab_mode = 0;
    m->bulk_slab_first = -1;
    m->bulk_slab_last = -1;
    if (ctx->iface_sheet_enable || ctx->iface_trap_enable) {
        int layer = ctx->iface_sheet_layer;
        if (layer < 0 || layer + 1 >= dev->n_layers) return PVK_EINVAL;
        for (int i = 0; i + 1 < n; i++) {
            if (m->node_layer[i] == layer &&
                m->node_layer[i + 1] == layer + 1) {
                m->iface_sheet_node = i;
                break;
            }
        }
        if (m->iface_sheet_node < 0) return PVK_EINVAL;
        m->iface_sheet_cm2 = ctx->iface_sheet_enable
                             ? ctx->iface_sheet_cm2 : 0.0;
        m->iface_trap_enable = ctx->iface_trap_enable ? 1 : 0;
        m->iface_trap_Nit  = ctx->iface_trap_Nit_cm2;
        m->iface_trap_Et   = ctx->iface_trap_Et_eV;
        m->iface_trap_sn   = ctx->iface_trap_sn_cm2;
        m->iface_trap_sp   = ctx->iface_trap_sp_cm2;
        m->iface_trap_dg   = ctx->iface_trap_degen;
        m->iface_trap_kind = ctx->iface_trap_kind;
        m->iface_trap_side = ctx->iface_trap_side ? 1 : 0;
        m->iface_trap_mode = ctx->iface_trap_mode;
        if (m->iface_trap_enable &&
            ((m->iface_trap_side == 1 && m->iface_sheet_node == 0) ||
             (m->iface_trap_side == 0 && m->iface_sheet_node + 1 >= n)))
            return PVK_EINVAL;
    }

    /* ABI 10（B36）：内部浮动复合接触（opt-in）。定位界面节点：layer 的末
     * 节点（x=界面坐标，node_layer=layer）与 layer+1 的首节点之间。 */
    m->fr_node = -1;
    m->fr_V = 0.0;
    m->fr_R = 0.0;
    if (ctx->fr_enable) {
        int layer = ctx->fr_layer;
        if (layer < 0 || layer + 1 >= dev->n_layers) return PVK_EINVAL;
        if (dev->layers[layer].is_contact || dev->layers[layer + 1].is_contact)
            return PVK_EINVAL;
        int fnode = -1;
        for (int i = 0; i + 1 < n; i++) {
            if (m->node_layer[i] == layer &&
                m->node_layer[i + 1] == layer + 1) { fnode = i; break; }
        }
        if (fnode <= 0 || fnode + 2 >= n) return PVK_EINVAL;
        m->fr_node = fnode;       /* 双节点浮动欧姆电极：界面两侧节点 */
        m->fr_V = ctx->fr_vj;
        m->fr_R = ctx->fr_R;
    }

    double Vt = m->Vt;
    const pvk_layer* C = &dev->layers[0];
    const pvk_layer* A = &dev->layers[dev->n_layers - 1];

    /* opt-in（B10 P3）：PVK_FD=1 开 Fermi-Dirac 载流子统计，默认 0。 */
    m->fd_enable = 0;
    {
        const char* env = getenv("PVK_FD");
        if (env && env[0]) {
            char* end = NULL;
            long v = strtol(env, &end, 10);
            if (end != env && v == 1) m->fd_enable = 1;
        }
    }
    /* opt-in（B23）：PVK_NI_FERMI=1（FD 口径 ni）、PVK_BGN=1（Slotboom BGN）。 */
    m->ni_fermi_enable = 0;
    m->bgn_enable = 0;
    {
        const char* env = getenv("PVK_NI_FERMI");
        if (env && env[0]) {
            char* end = NULL;
            long v = strtol(env, &end, 10);
            if (end != env && v == 1) m->ni_fermi_enable = 1;
        }
        env = getenv("PVK_BGN");
        if (env && env[0]) {
            char* end = NULL;
            long v = strtol(env, &end, 10);
            if (end != env && v == 1) m->bgn_enable = 1;
        }
    }

    /* 带边 homotopy 的参考点：全器件带隙最小的一层（含电极）。
     * 这是历史沿用的路径：参考点带隙越窄、本征载流子越少（Au 的
     * Eg=1.0 eV 时 ni~1e11），t=0 时器件近似“空”的，Poisson 近 Laplace，
     * 对初值偏压最不敏感。homo=1 时所有插值退化成真实参数。
     * 只改参考点会改变整条 homotopy 路径（exp 型 Poisson 有多解），
     * 亮态冷启动对路径敏感，所以这里保持原样。 */
    int iref = 0;
    for (int i = 1; i < dev->n_layers; i++)
        if (dev->layers[i].Eg_eV < dev->layers[iref].Eg_eV) iref = i;
    double chi_ref = dev->layers[iref].chi_eV;
    double eg_ref  = dev->layers[iref].Eg_eV;

    /* 电极层的带参数在下面会被换成相邻半导体的（理想 Ohmic 接触），
     * 所以边界电位也必须用相邻半导体的 Nc/Nv/χ/Eg 来算，只保留电极
     * 自己的掺杂。否则 pin 住的电位和接触节点的带参数差 ~1.5 eV
     * （Au 4.7/1.0 vs Spiro 2.5/3.0），粗网格把这台阶摊在 16 nm 上还能
     * 忍，interface.refine>0 时首格 0.1 nm，电场 1e8 V/cm，Poisson 的
     * Newton 在 t≈0.4 就停滞。 */
    int lic = 0;
    while (lic + 1 < dev->n_layers && dev->layers[lic].is_contact) lic++;
    int lia = dev->n_layers - 1;
    while (lia > 0 && dev->layers[lia].is_contact) lia--;
    const pvk_layer* Cb = &dev->layers[lic];
    const pvk_layer* Ab = &dev->layers[lia];

    /* opt-in（B30）：U_ref/psi_a 的参考层掺杂改取相邻半导体层（Cb/Ab），
     * 与现有「带参数取 Cb/Ab、掺杂取首/末层 C/A」的路径并存。默认关 0
     * 逐位不变；PVK_UREF_CB=1 时参考层掺杂也取 Cb/Ab（prof_on 用 Cb 首
     * 节点 / Ab 末节点），使钉扎边界节点的多数载流子密度与其自身掺杂
     * 自洽（solarex08：玻璃/ZnO 电极后 p-i-n 的中间导体层 ZnO）。 */
    int uref_cb = 0;
    {
        const char* env = getenv("PVK_UREF_CB");
        if (env && env[0]) {
            char* end = NULL;
            long v = strtol(env, &end, 10);
            if (end != env && v == 1) uref_cb = 1;
        }
    }
    const pvk_layer* Cdop = uref_cb ? Cb : C;
    const pvk_layer* Adop = uref_cb ? Ab : A;
    int cidx = 0, aidx = n - 1;
    if (uref_cb) {
        cidx = -1;
        for (int i = 0; i < n; i++) {
            if (m->node_layer[i] == lic) { cidx = i; break; }
        }
        if (cidx < 0) cidx = 0;
        aidx = -1;
        for (int i = n - 1; i >= 0; i--) {
            if (m->node_layer[i] == lia) { aidx = i; break; }
        }
        if (aidx < 0) aidx = n - 1;
    }

    /* U_ref：让 x=0 处 ψ=0、φ=0 时满足阴极层的电中性。
     * homo 同时缩放掺杂：homo=0 时整个器件是本征、同一带结构，
     * 各层电中性电位全是 ψ=0（含两个电极的边界值），初值即精确解。 */
    double chi_C = homo_lerp(Cb->chi_eV, chi_ref, homo);
    double eg_C  = homo_lerp(Cb->Eg_eV,  eg_ref,  homo);
    double nc_C  = Cb->Nc_cm3 > 0 ? Cb->Nc_cm3 : 1.0;
    double nv_C  = Cb->Nv_cm3 > 0 ? Cb->Nv_cm3 : 1.0;
    double Nd_C  = homo * (prof_on ? ctx->doping_prof_nd[cidx] : Cdop->Nd_cm3);
    double Na_C  = homo * (prof_on ? ctx->doping_prof_na[cidx] : Cdop->Na_cm3);
    double u_neu_C = neutral_u(nc_C, nv_C, chi_C, eg_C, Nd_C, Na_C, Vt);
    m->U_ref = Vt * u_neu_C;

    /* 阳极 ψ 的 Dirichlet 值（电中性 + 准费米劈裂）。
     * 注意电化学势符号：阳极静电势比阴极高 V_app 时，电子的准费米势
     * 下降 q·V_app —— 所以 φ = -V_app，ψ 上则是 +V_app。 */
    double chi_A = homo_lerp(Ab->chi_eV, chi_ref, homo);
    double eg_A  = homo_lerp(Ab->Eg_eV,  eg_ref,  homo);
    double nc_A  = Ab->Nc_cm3 > 0 ? Ab->Nc_cm3 : 1.0;
    double nv_A  = Ab->Nv_cm3 > 0 ? Ab->Nv_cm3 : 1.0;
    double Nd_A  = homo * (prof_on ? ctx->doping_prof_nd[aidx] : Adop->Nd_cm3);
    double Na_A  = homo * (prof_on ? ctx->doping_prof_na[aidx] : Adop->Na_cm3);
    double u_neu_A = neutral_u(nc_A, nv_A, chi_A, eg_A, Nd_A, Na_A, Vt);
    m->psi_a = Vt * (u_neu_A - u_neu_C) + V_app;

    size_t dn = sizeof(double) * (size_t)n;
    m->eps  = (double*)pvk__malloc(dn);
    m->chi  = (double*)pvk__malloc(dn);
    m->Eg   = (double*)pvk__malloc(dn);
    m->Nc   = (double*)pvk__malloc(dn);
    m->Nv   = (double*)pvk__malloc(dn);
    m->mun  = (double*)pvk__malloc(dn);
    m->mup  = (double*)pvk__malloc(dn);
    m->mun0 = (double*)pvk__malloc(dn);
    m->mup0 = (double*)pvk__malloc(dn);
    m->conmob_node = (unsigned char*)pvk__malloc((size_t)n);
    m->conmob = dev->conmob ? 1 : 0;
    m->nref_n = dev->nref_n_cm3 > 0 ? dev->nref_n_cm3 : 3e17;
    m->nref_p = dev->nref_p_cm3 > 0 ? dev->nref_p_cm3 : 3e17;
    m->alpha_n = dev->alpha_n > 0 ? dev->alpha_n : 1.0;
    m->alpha_p = dev->alpha_p > 0 ? dev->alpha_p : 1.0;
    m->mu_max_n = dev->mu_max_n_cm2Vs > 0 ? dev->mu_max_n_cm2Vs : 50.0;
    m->mu_max_p = dev->mu_max_p_cm2Vs > 0 ? dev->mu_max_p_cm2Vs : 50.0;
    if (m->conmob_node) memset(m->conmob_node, 0, (size_t)n);
    m->taun = (double*)pvk__malloc(dn);
    m->taup = (double*)pvk__malloc(dn);
    m->brad = (double*)pvk__malloc(dn);
    m->augn = (double*)pvk__malloc(dn);
    m->augp = (double*)pvk__malloc(dn);
    m->auger = dev->auger ? 1 : 0;
    m->trap_charge = dev->trap_charge ? 1 : 0;
    m->trap_Nt = (double*)pvk__malloc(dn);
    m->trap_Et = (double*)pvk__malloc(dn);
    m->trap_sn = (double*)pvk__malloc(dn);
    m->trap_sp = (double*)pvk__malloc(dn);
    m->trap_dg = (double*)pvk__malloc(dn);
    m->trap_kind = (int*)pvk__malloc(sizeof(int) * (size_t)n);
    m->Nd   = (double*)pvk__malloc(dn);
    m->Na   = (double*)pvk__malloc(dn);
    m->G    = (double*)pvk__malloc(dn);
    m->ni   = (double*)pvk__malloc(dn);
    m->chis = (double*)pvk__malloc(dn);
    m->egs  = (double*)pvk__malloc(dn);
    m->hc   = (double*)pvk__malloc(dn);
    m->bc   = (int*)pvk__malloc(sizeof(int) * (size_t)n);
    m->cpl  = (unsigned char*)pvk__malloc(sizeof(unsigned char) * (size_t)n);
    m->cpl_maj = (unsigned char*)pvk__malloc(sizeof(unsigned char) * (size_t)n);
    if (!m->eps || !m->chi || !m->Eg || !m->Nc || !m->Nv || !m->mun ||
        !m->mup || !m->mun0 || !m->mup0 || !m->conmob_node ||
        !m->taun || !m->taup || !m->brad || !m->augn || !m->augp ||
        !m->trap_Nt || !m->trap_Et || !m->trap_sn || !m->trap_sp ||
        !m->trap_dg || !m->trap_kind ||
        !m->Nd || !m->Na || !m->G ||
        !m->ni || !m->chis || !m->egs || !m->hc || !m->bc || !m->cpl ||
        !m->cpl_maj) {
        model_free(m);
        return PVK_EMEM;
    }
    memset(m->cpl, 0, sizeof(unsigned char) * (size_t)n);
    memset(m->cpl_maj, 0, sizeof(unsigned char) * (size_t)n);
    m->cpl_frozen = 0;

    /* ABI 9（B35）：有机层逐节点数组（仅启用时分配，默认全 NULL）。 */
    if (ctx->organic_enable && ctx->organic_n > 0) {
        size_t dn_o = sizeof(double) * (size_t)n;
        m->org_flags = (unsigned char*)pvk__malloc((size_t)n);
        m->org_gamma = (double*)pvk__malloc(dn_o);
        m->org_kd0   = (double*)pvk__malloc(dn_o);
        m->org_kf    = (double*)pvk__malloc(dn_o);
        m->org_qe    = (double*)pvk__malloc(dn_o);
        m->org_rst   = (double*)pvk__malloc(dn_o);
        if (!m->org_flags || !m->org_gamma || !m->org_kd0 ||
            !m->org_kf || !m->org_qe || !m->org_rst) {
            model_free(m);
            return PVK_EMEM;
        }
    }

    /* DOS 表：逐层深拷贝（Python 侧生命周期不依赖）。 */
    m->n_layers = dev->n_layers > 0 ? dev->n_layers : 0;
    if (m->n_layers > 0) {
        m->dos = (pvk_dos_table*)pvk__malloc(
            sizeof(pvk_dos_table) * (size_t)m->n_layers);
        if (!m->dos) { model_free(m); return PVK_EMEM; }
        memset(m->dos, 0, sizeof(pvk_dos_table) * (size_t)m->n_layers);
        for (int k = 0; k < m->n_layers; k++) {
            const pvk_layer* L = &dev->layers[k];
            int ng = L->defect_ngrid;
            if (ng < 2 || !L->defect_log_n || !L->defect_log_p ||
                !L->defect_log_t)
                continue;
            m->dos[k].ngrid = ng;
            m->dos[k].log_n = (double*)pvk__malloc(sizeof(double) * (size_t)ng);
            m->dos[k].log_p = (double*)pvk__malloc(sizeof(double) * (size_t)ng);
            m->dos[k].log_t = (double*)pvk__malloc(
                sizeof(double) * (size_t)ng * (size_t)ng);
            if (!m->dos[k].log_n || !m->dos[k].log_p ||
                !m->dos[k].log_t) {
                model_free(m);
                return PVK_EMEM;
            }
            memcpy(m->dos[k].log_n, L->defect_log_n,
                   sizeof(double) * (size_t)ng);
            memcpy(m->dos[k].log_p, L->defect_log_p,
                   sizeof(double) * (size_t)ng);
            memcpy(m->dos[k].log_t, L->defect_log_t,
                   sizeof(double) * (size_t)ng * (size_t)ng);
            if (L->defect_log_qp && L->defect_log_qn) {
                size_t nq = sizeof(double) * (size_t)ng * (size_t)ng;
                m->dos[k].log_qp = (double*)pvk__malloc(nq);
                m->dos[k].log_qn = (double*)pvk__malloc(nq);
                if (!m->dos[k].log_qp || !m->dos[k].log_qn) {
                    model_free(m);
                    return PVK_EMEM;
                }
                memcpy(m->dos[k].log_qp, L->defect_log_qp, nq);
                memcpy(m->dos[k].log_qn, L->defect_log_qn, nq);
            }
        }
    }

    const double* gopt = ctx->state.fields[PVK_FIELD_G_OPT];
    m->srv[0] = 0.0;
    m->srv[1] = 0.0;
    /* 默认保留旧的「界面两节点不参与判据」行为；只有端点本身是半导体
     * 且启用了有限 SRV 时，才把第一个自由节点的少子边界行纳入判据
     * （那行现在是真实的表面复合边界方程，不是网格噪声）。 */
    m->iface_excl[0] = 1;
    m->iface_excl[1] = 1;

    double conmob_eg_min = 0.0;
    int conmob_has_abs = 0;
    if (m->conmob) {
        for (int li = 0; li < dev->n_layers; li++) {
            const pvk_layer* L = &dev->layers[li];
            if (!L->is_gen || L->is_contact || !(L->Eg_eV > 0)) continue;
            if (!conmob_has_abs || L->Eg_eV < conmob_eg_min)
                conmob_eg_min = L->Eg_eV;
            conmob_has_abs = 1;
        }
    }

    for (int i = 0; i < n; i++) {
        int li = m->node_layer[i];
        if (li < 0 || li >= dev->n_layers) li = 0;
        const pvk_layer* L = &dev->layers[li];

        double chi_i = homo_lerp(L->chi_eV, chi_ref, homo);
        double eg_i  = homo_lerp(L->Eg_eV,  eg_ref,  homo);
        double Nd_i  = homo * (prof_on ? ctx->doping_prof_nd[i] : L->Nd_cm3);
        double Na_i  = homo * (prof_on ? ctx->doping_prof_na[i] : L->Na_cm3);
        /* opt-in（B23）：Slotboom BGN。Eg_eff = Eg − ΔEg；χ_eff = χ + ASYMMETRY·ΔEg
         * （Atlas Eq 3-49，ASYMMETRY 默认 0.5 → Ec 降 ΔEg/2、Ev 升 ΔEg/2）。
         * 默认关时不进此分支，chi/eg 与旧路径逐位相同。 */
        if (m->bgn_enable) {
            double Nnet = prof_on ? fabs(Nd_i - Na_i)
                                  : homo * fabs(L->Nd_cm3 - L->Na_cm3);
            double dEg = bgn_slotboom_dEg(Nnet);
            chi_i += 0.5 * dEg;
            eg_i  -= dEg;
        }

        m->eps[i]  = PVK_EPS0 * (L->eps_r > 0 ? L->eps_r : 1.0);
        m->chi[i]  = chi_i;
        m->Eg[i]   = eg_i;
        m->Nc[i]   = L->Nc_cm3 > 0 ? L->Nc_cm3 : 1.0;
        m->Nv[i]   = L->Nv_cm3 > 0 ? L->Nv_cm3 : 1.0;
        m->mun[i]  = L->mun_cm2Vs > 0 ? L->mun_cm2Vs : 1e-6;
        m->mup[i]  = L->mup_cm2Vs > 0 ? L->mup_cm2Vs : 1e-6;
        m->mun0[i] = m->mun[i];
        m->mup0[i] = m->mup[i];
        if (m->conmob && conmob_has_abs && L->is_gen && !L->is_contact &&
            fabs(L->Eg_eV - conmob_eg_min) < 1e-9)
            m->conmob_node[i] = 1;
        m->taun[i] = L->taun_s > 0 ? L->taun_s : 1e-12;
        m->taup[i] = L->taup_s > 0 ? L->taup_s : 1e-12;
        m->brad[i] = L->b_rad_cm3_s > 0 ? L->b_rad_cm3_s : 0.0;
        m->augn[i] = (L->augn_cm6_s > 0.0 && isfinite(L->augn_cm6_s))
                     ? L->augn_cm6_s : 0.0;
        m->augp[i] = (L->augp_cm6_s > 0.0 && isfinite(L->augp_cm6_s))
                     ? L->augp_cm6_s : 0.0;
        m->trap_kind[i] = L->trap_kind;
        m->trap_Nt[i] = (L->trap_Nt_cm3 > 0.0 && isfinite(L->trap_Nt_cm3))
                        ? L->trap_Nt_cm3 : 0.0;
        m->trap_Et[i] = L->trap_Et_eV;
        m->trap_sn[i] = (L->trap_sig_n_cm2 > 0.0)
                        ? L->trap_sig_n_cm2 : 1e-15;
        m->trap_sp[i] = (L->trap_sig_p_cm2 > 0.0)
                        ? L->trap_sig_p_cm2 : 1e-15;
        m->trap_dg[i] = (L->trap_degen > 0.0) ? L->trap_degen : 1.0;
        m->Nd[i]   = Nd_i;
        m->Na[i]   = Na_i;
        /* opt-in（B23）：PVK_NI_FERMI=1 → FD 口径 ni（用 eg_eff，含 BGN）；
         * 默认 Boltzmann 口径，BGN 开时 eg_i 已含窄化（Eq 3-45 自动生效）。 */
        if (m->ni_fermi_enable)
            m->ni[i] = ni_fd_intrinsic(m->Nc[i], m->Nv[i], eg_i / Vt);
        else
            m->ni[i] = sqrt(m->Nc[i] * m->Nv[i]) * exp(-eg_i / (2.0 * Vt));
        m->chis[i] = chi_i / Vt + m->U_ref / Vt;
        m->egs[i]  = eg_i / Vt;
        m->G[i]    = gopt ? fmax(gopt[i], 0.0) : 0.0;

        /* ABI 9（B35）：按 node_layer 匹配有机配置（layer=li 或 -1 非接触层，
         * 后者靠后覆盖前者）。未启用时 org_flags 为 NULL，不进此分支。 */
        if (m->org_flags) {
            const pvk_organic_cfg* oc = NULL;
            for (int k = 0; k < ctx->organic_n; k++) {
                const pvk_organic_cfg* c = &ctx->organic[k];
                if (c->layer == li ||
                    (c->layer == -1 && !dev->layers[li].is_contact))
                    oc = c;
            }
            if (oc && oc->flags) {
                double eps_i = m->eps[i];
                double gamma = PVK_Q_C * (m->mun[i] + m->mup[i]) / eps_i;
                double a_cm = oc->a_singlet_nm * 1e-7;
                double kd0 = 3.0 * gamma /
                             (4.0 * PVK_PI_D * a_cm * a_cm * a_cm) *
                             exp(-oc->s_binding_eV / Vt);
                m->org_flags[i] = (unsigned char)oc->flags;
                m->org_gamma[i] = gamma;
                m->org_kd0[i] = kd0;
                m->org_kf[i] = oc->knrs_s +
                               (oc->taus_s > 0.0 ? 1.0 / oc->taus_s : 0.0);
                m->org_qe[i] = oc->qe_exciton;
                m->org_rst[i] = oc->rst_exciton;
                m->organic_any = 1;
            }
        }

        /* 电极层（is_contact 且 is_gen=0，如 FTO/Au）当作理想电极处理：
         * 整层钉在电极电位上，不参与有限载流子的漂移扩散求解。否则少数
         * 载流子会掉到 1e-40 以下，连续性方程在数值上退化成零方程。
         *
         * 半导体接触层（is_contact 且 is_gen=1，如裸 p-n 结 deck 的 n-Si /
         * p-Si）本身就是器件的有源区，只在两端边界节点钉扎，层内照常按
         * 漂移扩散求解——否则整段掺杂层被当电极钉死，光生载流子无处收集
         * （Jsc≈0，且暗态 J-V 表现为纯二极管）。 */
        if (i == 0) {
            m->bc[i] = 1;
        } else if (i == n - 1) {
            m->bc[i] = 2;
        } else if (dev->layers[li].is_contact && !dev->layers[li].is_gen) {
            m->bc[i] = (li * 2 < dev->n_layers) ? 1 : 2;
        } else {
            m->bc[i] = 0;
        }
        /* 端面 SRV：只取器件两个端点节点自己所属层的 srv_cm_s
         * （0 保持无限复合）。金属电极层的边界节点不参与有限 SRV：
         * 那种 deck 的少子复合发生在电极/半导体界面，由接触层隐式处理，
         * 不在本机制的覆盖范围（端点必须是 is_gen 的有源半导体）。 */
        if ((i == 0 || i == n - 1) && dev->layers[li].srv_cm_s > 0.0 &&
            dev->layers[li].is_gen) {
            int e = m->bc[i] - 1;
            m->srv[e] = dev->layers[li].srv_cm_s;
            m->iface_excl[e] = 0;
        }

        if (i == 0) {
            m->hc[i] = 0.5 * m->h[0];
        } else if (i == n - 1) {
            m->hc[i] = 0.5 * m->h[n-2];
        } else {
            m->hc[i] = 0.5 * (m->h[i-1] + m->h[i]);
        }
    }

    /* ABI 7：界面附近体陷阱薄层（Atlas trap y 区间）。覆盖该层起点
     * 起 depth_nm 以内的节点；占用/复合仍走 ABI6 的 trap_eval。 */
    if (ctx->bulk_slab_enable) {
        int layer = ctx->bulk_slab_layer;
        double depth = ctx->bulk_slab_depth_nm * 1e-7;   /* cm */
        double x0 = 1e300;
        for (int i = 0; i < n; i++)
            if (m->node_layer[i] == layer && m->x[i] < x0) x0 = m->x[i];
        if (x0 < 1e299) {
            int any = 0;
            for (int i = 0; i < n; i++) {
                if (m->node_layer[i] != layer) continue;
                if (m->x[i] > x0 + depth + 1e-12) continue;
                m->trap_kind[i] = ctx->bulk_slab_kind;
                m->trap_Nt[i]   = ctx->bulk_slab_Nt_cm3;
                m->trap_Et[i]   = ctx->bulk_slab_Et_eV;
                m->trap_sn[i]   = ctx->bulk_slab_sn_cm2 > 0.0
                                  ? ctx->bulk_slab_sn_cm2 : 1e-15;
                m->trap_sp[i]   = ctx->bulk_slab_sp_cm2 > 0.0
                                  ? ctx->bulk_slab_sp_cm2 : 1e-15;
                m->trap_dg[i]   = ctx->bulk_slab_degen > 0.0
                                  ? ctx->bulk_slab_degen : 1.0;
                if (m->bulk_slab_first < 0) m->bulk_slab_first = i;
                m->bulk_slab_last = i;
                any = 1;
            }
            if (any) {
                m->trap_charge = 1;
                m->bulk_slab_mode = ctx->bulk_slab_mode;
            }
        }
    }

    /* 理想 Ohmic 接触：整个电极层改用相邻半导体的 ε/Nc/Nv/χ/Eg
     * （电极只提供电位和费米能级）。
     *
     * 否则界面两侧带边会按电极材料（Au: χ=4.7, Eg=1.0；Spiro: χ=2.5,
     * Eg=3.0）算出 2.5 eV 的“能带阶跃”，细致平衡要求半导体一侧的
     * 载流子密度是 1e38 量级才可能零电流 —— 暗态平衡方程根本无解，
     * 紧邻电极的那个自由节点的连续性行就成了整个雅可比的奇异块。
     * 电极节点整层钉死，这些密度只用于界面边上算通量，不影响 BC 行；
     * 整层一起改是为了让电极内部的边也自洽（否则层内会出现虚假电流）。 */
    for (int i = 0; i + 1 < n; i++) {
        if (m->bc[i] == m->bc[i+1]) continue;
        int jsemi = m->bc[i] ? i + 1 : i;          /* 半导体侧节点 */
        int lcont = m->bc[i] ? m->node_layer[i] : m->node_layer[i+1];
        if (getenv("PVK_DEBUG_MODEL"))
            fprintf(stderr, "[pvk] copy: i=%d bc=%d/%d jsemi=%d lcont=%d chi_semi=%.3f\n",
                    i, m->bc[i], m->bc[i+1], jsemi, lcont, m->chi[jsemi]);
        for (int k = 0; k < n; k++) {
            if (!m->bc[k] || m->node_layer[k] != lcont) continue;
            m->eps[k]  = m->eps[jsemi];
            m->chi[k]  = m->chi[jsemi];
            m->Eg[k]   = m->Eg[jsemi];
            m->Nc[k]   = m->Nc[jsemi];
            m->Nv[k]   = m->Nv[jsemi];
            m->ni[k]   = m->ni[jsemi];
            m->chis[k] = m->chis[jsemi];
            m->egs[k]  = m->egs[jsemi];
        }
    }

    /* 理想 Ohmic 接触的边界条件施加在紧邻电极的那个半导体节点上。
     * 电极层整层仍钉死，但它与半导体之间的亚纳米积累层不再参与离散：
     * 1e20 的金属接触贴着本征层时德拜长度只有 ~0.2 nm，要求网格解析
     * 这层会让暗态连续性残差按 1/h 增长（101→397 从 4.5 涨到 436）。
     *
     * 前提：转换后该层必须还留有自由节点。否则整个薄层会被并入电极
     * （1500nm 吸收层时 40nm TiO2 在 101 节点网格下只剩 1 个节点），
     * mark_contact_layer 的首个自由节点就落进吸收层，"限本层"防线
     * 失效，吸收层的积累尾巴被整段钉扎成电极——产生载流子没有输运
     * 方程，亮态 Jsc 从 -21 塌到 -0.07 还被宽松判据报成收敛。
     * 留不下第二个节点时不转换，该节点由 cpl 掩码按积累层处理，
     * φ 钉扎效果等价，但吸收层不会再被卷进标记起点。 */
    {
        int first_free = -1, last_free = -1;
        for (int i = 0; i < n; i++) if (!m->bc[i]) { first_free = i; break; }
        for (int i = n - 1; i >= 0; i--) if (!m->bc[i]) { last_free = i; break; }
        /* 端点若是半导体（裸 p-n 结），最内侧的钉扎节点（由下面“首个自由
         * 节点提升为边界”得到）就是有限 SRV 的施加位置；金属电极 deck
         * 的 srv 恒为 0，不受影响。 */
        /* ABI 9（B35）：有机节点不提升——单层有机 deck 的端点本身就是
         * Schottky Dirichlet 接触，提升会额外钉死 1 和 n-2（缩短 1–2 网格）。 */
        if (first_free > 0 &&
            first_free + 1 < n && !m->bc[first_free + 1] &&
            !(m->org_flags && m->org_flags[first_free]) &&
            m->node_layer[first_free + 1] == m->node_layer[first_free])
            m->bc[first_free] = m->bc[first_free - 1];
        if (last_free >= 0 && last_free < n - 1 &&
            last_free - 1 >= 0 && !m->bc[last_free - 1] &&
            !(m->org_flags && m->org_flags[last_free]) &&
            m->node_layer[last_free - 1] == m->node_layer[last_free])
            m->bc[last_free] = m->bc[last_free + 1];
    }

    /* ABI 10（B36）：浮动欧姆电极两侧接触面的电中性 ψ/Vt（相对 U_ref） */
    if (m->fr_node >= 0) {
        int f0 = m->fr_node, f1 = m->fr_node + 1;
        m->fr_un0 = neutral_u(m->Nc[f0], m->Nv[f0], m->chi[f0], m->Eg[f0],
                              m->Nd[f0], m->Na[f0], m->Vt) - m->U_ref / m->Vt;
        m->fr_un1 = neutral_u(m->Nc[f1], m->Nv[f1], m->chi[f1], m->Eg[f1],
                              m->Nd[f1], m->Na[f1], m->Vt) - m->U_ref / m->Vt;
    }

    m->free_first = -1;
    m->free_last = -1;
    for (int k = 0; k < n; k++) if (!m->bc[k]) { m->free_first = k; break; }
    for (int k = n - 1; k >= 0; k--) if (!m->bc[k]) { m->free_last = k; break; }

    m->u_bc[0]  = 0.0;
    m->u_bc[1]  = m->psi_a / Vt;
    m->wn_bc[0] = 0.0;
    m->wn_bc[1] = -V_app / Vt;
    m->wp_bc[0] = 0.0;
    m->wp_bc[1] = -V_app / Vt;

    /* Schottky 接触：接触层仍用半导体带参数，边界 ψ 按金属功函数平移。
     * n/p 两型的接触载流子密度都归结为
     *   n = Nc exp((ψ + χ + U_ref + φn)/Vt) = Nc exp(-(WF-χ)/Vt)
     * 即 ψ = -WF - U_ref（阴极）、ψ = V_app - WF - U_ref（阳极），
     * 与半导体类型无关。QFL 仍钉在电极费米能级。 */
    if (ctx->last_bias.bc_type == 1) {
        double wf_c = ctx->last_bias.work_fn_cathode_eV;
        double wf_a = ctx->last_bias.work_fn_anode_eV;
        m->u_bc[0] = (-wf_c - m->U_ref) / Vt;
        m->psi_a   = V_app - wf_a - m->U_ref;
        m->u_bc[1] = m->psi_a / Vt;
    }

    if (getenv("PVK_DEBUG") && getenv("PVK_DEBUG_MODEL")) {
        fprintf(stderr, "[pvk] model homo=%g V=%g n=%d u_bc=%.4f/%.4f\n",
                homo, V_app, n, m->u_bc[0], m->u_bc[1]);
        for (int i = 0; i < n; i++) {
            if (m->bc[i] || (i + 1 < n && m->bc[i+1])) {
                fprintf(stderr,
                        "[pvk]   node=%d layer=%d bc=%d x=%.3f chi=%.3f eg=%.3f "
                        "Nc=%.2e Nd=%.2e\n",
                        i, m->node_layer[i], m->bc[i], m->x[i] * 1e7,
                        m->chi[i], m->Eg[i], m->Nc[i], m->Nd[i]);
            }
        }
    }

    return PVK_OK;
}

/* ─────────────────────────────────────────────────────────────────────
 * Newton
 * ───────────────────────────────────────────────────────────────────── */

/* 收敛失败诊断：打印违反最大的 3 行（仅 PVK_DEBUG=1）。 */
static void dump_worst_rows(const pvk_model* m, const double* r,
                            const double* u, int nn) {
    int n = m->n;
    int picked[3] = { -1, -1, -1 };
    for (int k = 0; k < 3; k++) {
        int worst = -1;
        double wv = -1.0;
        for (int i = 0; i < nn; i++) {
            int skip = 0;
            for (int q = 0; q < k; q++) if (picked[q] == i) { skip = 1; break; }
            if (skip) continue;
            double v = fabs(r[i]);
            if (v > wv) { wv = v; worst = i; }
        }
        if (worst < 0) break;
        picked[k] = worst;
        int t = worst / n, node = worst % n;
        double nv = 0.0, pv = 0.0;
        node_dens(m, node, u, &nv, &pv);
        fprintf(stderr, "[pvk]   worst %s node=%d x=%.4g nm |r|=%.3e n=%.3e p=%.3e\n",
                t == 0 ? "psi " : (t == 1 ? "phin" : "phip"),
                node, m->x[node] * 1e7, wv, nv, pv);
    }
}

/* conmob：经验载流子密度增强（不是 Atlas CONMOB 复刻）。
 * mu = mu0 + (mu_max-mu0)*(N/(N+nref))^alpha，N 取局部 max(|n|,|p|)；
 * Atlas CONMOB 是 Si/GaAs 的掺杂-迁移率查表（随掺杂降低），方向不同。
 * 默认 mu_max=50/nref=3e17/alpha=1 是 HQ041 标定值，不是材料表；
 * 只在 conmob_node=1 的吸收层节点更新，其余节点保持常数。 */
static double conmob_mu(double mu0, double N, double nref, double alpha,
                        double mu_max) {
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

static void update_mobilities(pvk_model* m, const double* nbuf,
                              const double* pbuf) {
    if (!m->conmob) return;
    for (int i = 0; i < m->n; i++) {
        if (!m->conmob_node[i]) continue;
        double N = fmax(fabs(nbuf[i]), fabs(pbuf[i]));
        m->mun[i] = conmob_mu(m->mun0[i], N,
                              m->nref_n, m->alpha_n, m->mu_max_n);
        m->mup[i] = conmob_mu(m->mup0[i], N,
                              m->nref_p, m->alpha_p, m->mu_max_p);
    }
}

/* 终端电流（与 fill_fields 的 JL/JR 同公式、同取边规则）：cathode 侧边 =
 * 首个 pin→free 边，anode 侧边 = 最后一个 free→pin 边；只算这两条边。
 * 用于 E1 的 opt-in 守恒判据（不改 fill_fields 默认数值路径）。 */
static int terminal_currents(const pvk_model* m, const double* u,
                             double* JL_out, double* JR_out) {
    int n = m->n;
    int iL = -1, iR = -1;
    for (int i = 0; i + 1 < n; i++) {
        int pinL = m->bc[i] || m->cpl[i];
        int pinR = m->bc[i + 1] || m->cpl[i + 1];
        if (pinL && !pinR && iL < 0) iL = i;
        if (!pinL && pinR) iR = i;
    }
    if (iL < 0 || iR < 0) return 0;
    double jl = 0.0, jr = 0.0;
    int idx[2] = { iL, iR };
    for (int e = 0; e < 2; e++) {
        int i = idx[e];
        double n0, p0, n1, p1;
        node_dens(m, i, u, &n0, &p0);
        node_dens(m, i + 1, u, &n1, &p1);
        double duR = u[i + 1] - u[i];
        double dn, dp;
        if (m->fd_enable) {
            dn = fd_log(n1, n0) - (u[n + i + 1] - u[n + i]);
            dp = fd_log(p0, p1) - (u[2*n + i + 1] - u[2*n + i]);
        } else {
            dn = duR + (m->chis[i + 1] - m->chis[i])
                 + log(m->Nc[i + 1] / m->Nc[i]);
            dp = duR + (m->chis[i + 1] - m->chis[i])
                 + (m->egs[i + 1] - m->egs[i])
                 + log(m->Nv[i] / m->Nv[i + 1]);
        }
        double jn_e = edge_flux_n(m, i, n0, n1, dn, m->mun[i + 1]);
        double jp_e = edge_flux_p(m, i, p0, p1, dp, m->mup[i + 1]);
        double jne = -jn_e * PVK_Q_C * 1000.0;
        double jpe = -jp_e * PVK_Q_C * 1000.0;
        if (e == 0 && m->srv[0] > 0.0) {
            int k = iL + 1;
            double nk, pk;
            node_dens(m, k, u, &nk, &pk);
            double fo = srv_out_flux(m->srv[0], m->ni[k], nk, pk);
            if (nk >= pk) jpe = fo * PVK_Q_C * 1000.0;
            else          jne = -fo * PVK_Q_C * 1000.0;
        }
        if (e == 1 && m->srv[1] > 0.0) {
            int k = iR;
            double nk, pk;
            node_dens(m, k, u, &nk, &pk);
            double fo = srv_out_flux(m->srv[1], m->ni[k], nk, pk);
            if (nk >= pk) jpe = -fo * PVK_Q_C * 1000.0;
            else          jne = fo * PVK_Q_C * 1000.0;
        }
        if (e == 0) jl = jne + jpe;
        else        jr = jne + jpe;
    }
    *JL_out = jl;
    *JR_out = jr;
    return 1;
}

/* E1 opt-in：|JL-JR|/max(|JL|,|JR|,1e-30) <= tol；找不到两端时放行(1)。 */
static int conserve_ok(const pvk_model* m, const double* u, double tol,
                       double* jl_out, double* jr_out, double* imb_out) {
    double jl = 0.0, jr = 0.0;
    if (!terminal_currents(m, u, &jl, &jr)) {
        if (jl_out) *jl_out = jl;
        if (jr_out) *jr_out = jr;
        if (imb_out) *imb_out = 0.0;
        return 1;
    }
    double den = fmax(fmax(fabs(jl), fabs(jr)), 1e-30);
    double imb = fabs(jl - jr) / den;
    if (!isfinite(imb)) imb = 1e300;
    if (jl_out) *jl_out = jl;
    if (jr_out) *jr_out = jr;
    if (imb_out) *imb_out = imb;
    return imb <= tol;
}

static int solve_newton(pvk_model* m, double* u,
                        const pvk_solver_opts* opts, pvk_solve_info* out) {
    const int n = m->n;
    const int nn = 3 * n;

    double* r      = (double*)pvk__malloc(sizeof(double) * nn);
    double* rtmp   = (double*)pvk__malloc(sizeof(double) * nn);
    double* utmp   = (double*)pvk__malloc(sizeof(double) * nn);
    double* du     = (double*)pvk__malloc(sizeof(double) * nn);
    /* 带状 LU：方程/未知量按节点主序（3i+t），带宽 5，
     * 存储宽度 BL+BU=15（选主元后上带宽增长，见 band_solve） */
    double* band   = (double*)pvk__malloc(sizeof(double) * PVK_BW_W * (size_t)nn);
    double* bvec   = (double*)pvk__malloc(sizeof(double) * nn);
    double* nbuf   = (double*)pvk__malloc(sizeof(double) * n);
    double* pbuf   = (double*)pvk__malloc(sizeof(double) * n);
    double* rnet   = (double*)pvk__malloc(sizeof(double) * n);
    double* nb2    = (double*)pvk__malloc(sizeof(double) * n);
    double* pb2    = (double*)pvk__malloc(sizeof(double) * n);
    double* rn2    = (double*)pvk__malloc(sizeof(double) * n);

    if (!r || !rtmp || !utmp || !du || !band || !bvec ||
        !nbuf || !pbuf || !rnet || !nb2 || !pb2 || !rn2) {
        pvk__free(r); pvk__free(rtmp); pvk__free(utmp); pvk__free(du);
        pvk__free(band); pvk__free(bvec);
        pvk__free(nbuf); pvk__free(pbuf); pvk__free(rnet);
        pvk__free(nb2); pvk__free(pb2); pvk__free(rn2);
        return PVK_EMEM;
    }

    int maxit = opts && opts->max_iter > 0 ? opts->max_iter : 60;
    double tol = opts && opts->res_tol > 0 ? opts->res_tol : 1e-8;
    double alpha0 = opts && opts->damping > 0 ? opts->damping : 1.0;
    if (alpha0 > 1.0) alpha0 = 1.0;

    /* E1 opt-in（PVK_CONSERVE_TOL，默认 0/未设=旧路径逐位不变）：
     * >0 时所有 accept 路径额外要求 |JL-JR|/max(|JL|,|JR|,1e-30) <= tol。 */
    double conserve_tol = 0.0;
    {
        const char* env = getenv("PVK_CONSERVE_TOL");
        if (env && env[0]) {
            char* end = NULL;
            double v = strtod(env, &end);
            if (end != env && isfinite(v) && v > 0.0) conserve_tol = v;
        }
    }
    /* B38 opt-in（PVK_FR_STRICT，默认未设=旧路径逐位不变）：fr 外层在内层
     * 求固定 V_j 的解时，对施加偏压 V_app 超过阈值的点禁用两条宽松放行
     * ——relaxed-accept (rel<1e-3 && rn<1e3，高偏压 1D C2 伪支的来源) 与
     * 「步长停滞」(alpha*dumax<1e-7 且 rel<1e-2)，只保留 rn<tol 严格收敛。
     * 阈值：PVK_FR_STRICT=1 → 1.62 V（1D C2 首个伪支点）；env 值 >1 时取该
     * 值作阈值。≤ 阈值 的偏压点路径不变（逐位一致），只拒 > 阈值 的伪支点。
     * 仅 fr（m->fr_node>=0）路径读取；非 fr 1D 默认路径不受影响。 */
    int fr_strict = 0;
    if (m->fr_node >= 0) {   /* 仅 fr 浮动复合接触时读取；非 fr 路径不影响 */
        const char* env = getenv("PVK_FR_STRICT");
        if (env && env[0]) {
            char* end = NULL;
            double v = strtod(env, &end);
            if (end != env && isfinite(v) && v > 0.0) {
                double thr = (v > 1.0) ? v : 1.62;
                if (fabs(m->V_app) > thr) fr_strict = 1;   /* fr 路径 V_app 可为负 */
            }
        }
    }

    double rn = residual(m, u, r, nbuf, pbuf, rnet, NULL, NULL);
    if (m->conmob) {
        update_mobilities(m, nbuf, pbuf);
        rn = residual(m, u, r, nbuf, pbuf, rnet, NULL, NULL);
    }
    int converged = 0;
    int iters = 0;
    int status = PVK_OK;
    /* 预算：默认 maxit+20；只要残差仍在明显下降，就每 20 步再续 20 步，
     * 上限 4×maxit。
     *
     * 高偏压（>Voc）处 2-范数以 ~3%/步线性下降，200 步只够从 1e13 降到
     * ~1e3；旧逻辑（仅当 rel<1e-2 且 >2%/步时才多给 20 步）在 220 步判
     * 失败，随后触发 continuation 折半 + 冷启动重试风暴 —— 401/801 节点
     * 的 J-V 里有 76%~94% 的时间花在这上面。实测 maxit=800 时 401/801
     * 的 1.34~1.40 V 全部首次尝试即收敛（401@1.40 用 699 步），且 J 与
     * 细网格一致到 0.3%，说明解本身没问题、只是预算不够。 */
    int maxit_ext = maxit + 20;
    int maxit_cap = maxit * 4;
    if (maxit_cap < maxit_ext) maxit_cap = maxit_ext;
    double rn_chk = rn;

    for (int it = 0; it < maxit_ext; it++) {
        if (rn < tol) {
            int cok = 1;
            if (conserve_tol > 0.0) {
                double jl = 0.0, jr = 0.0, imb = 0.0;
                cok = conserve_ok(m, u, conserve_tol, &jl, &jr, &imb);
                if (!cok && getenv("PVK_DEBUG"))
                    fprintf(stderr, "[pvk] rn<tol conserve reject it=%d imb=%.3e (cath=%.5g an=%.5g tol=%.3g)\n",
                            it, imb, jl, jr, conserve_tol);
            }
            if (cok) { converged = 1; break; }
        }

        if (getenv("PVK_DEBUG"))
            fprintf(stderr, "[pvk] it=%d rn=%.6e\n", it, rn);

        /* ---- 数值雅可比（前向差分，只算被扰动节点 ±1 的三行） ----
         * 先按当前 u 预计算密度与 SRH（与 residual 完全一致），
         * 扰动 (s,jn) 只改变 jn 自身的 n/p/R，邻居行通过数组复用。 */
        for (int i = 0; i < n; i++) {
            node_dens(m, i, u, &nbuf[i], &pbuf[i]);
            if (!isfinite(nbuf[i])) nbuf[i] = 1e300;
            if (!isfinite(pbuf[i])) pbuf[i] = 1e300;
            rnet[i] = recomb_rate(m, i, nbuf[i], pbuf[i]);
            if (!isfinite(rnet[i])) rnet[i] = 0.0;
        }

        if (m->conmob) {
            update_mobilities(m, nbuf, pbuf);
            rn = residual(m, u, r, nbuf, pbuf, rnet, NULL, NULL);
            if (rn < tol) { converged = 1; break; }
        }

        memset(band, 0, sizeof(double) * PVK_BW_W * (size_t)nn);
        for (int jn = 0; jn < n; jn++) {
            for (int s = 0; s < 3; s++) {
                int j = s * n + jn;
                double save = u[j];
                double hstep = 1e-7 * (fabs(save) > 1.0 ? fabs(save) : 1.0);
                u[j] = save + hstep;

                double sn = nbuf[jn], sp = pbuf[jn], sr = rnet[jn];
                node_dens(m, jn, u, &nbuf[jn], &pbuf[jn]);
                if (!isfinite(nbuf[jn])) nbuf[jn] = 1e300;
                if (!isfinite(pbuf[jn])) pbuf[jn] = 1e300;
                {
                    rnet[jn] = recomb_rate(m, jn, nbuf[jn], pbuf[jn]);
                    if (!isfinite(rnet[jn])) rnet[jn] = 0.0;
                }

                double inv = 1.0 / hstep;
                for (int i = jn - 1; i <= jn + 1; i++) {
                    if (i < 0 || i >= n) continue;
                    double vloc[3];
                    residual_local(m, u, i, nbuf, pbuf, rnet, vloc);
                    for (int t = 0; t < 3; t++) {
                        int row = 3 * i + t;
                        int col = 3 * jn + s;
                        band[(size_t)row * PVK_BW_W + (col - row + PVK_BW_L)] =
                            (vloc[t] - r[t * n + i]) * inv;
                    }
                }
                u[j] = save;
                nbuf[jn] = sn; pbuf[jn] = sp; rnet[jn] = sr;
            }
        }

        /* b = -r（节点主序：3i+t） */
        for (int i = 0; i < n; i++)
            for (int t = 0; t < 3; t++)
                bvec[3 * i + t] = -r[t * n + i];

        /* ABI 10（B36-C2）：浮动电极 V_j 由外层标量迭代给定（m->fr_V 固定），
         * 内层是标准 3n 线性系统：界面对两节点是 Dirichlet 行，直接复用
         * 带状 LU，不再需要增广未知量/Schur。 */
        if (band_solve(nn, band, bvec) != 0) {
            if (getenv("PVK_DEBUG"))
                fprintf(stderr, "[pvk] band solve failed at it=%d\n", it);
            status = PVK_ECONV;
            break;
        }
        for (int i = 0; i < n; i++)
            for (int s = 0; s < 3; s++)
                du[s * n + i] = bvec[3 * i + s];

        double dumax = 0.0;
        for (int i = 0; i < nn; i++) {
            /* 步长限幅：病态方向上 Newton 步可能爆到 1e9，先截到 40（≈1 V） */
            if (du[i] > 40.0) du[i] = 40.0;
            if (du[i] < -40.0) du[i] = -40.0;
            double v = fabs(du[i]);
            if (v > dumax) dumax = v;
        }
        if (m->fr_node >= 0 && getenv("PVK_DEBUG") && (it < 5 || it % 10 == 0))
            fprintf(stderr, "[pvk] it=%d fr fixed Vj=%.6f dumax=%.3e\n",
                    it, m->fr_V, dumax);

        /* ---- 回溯线搜索 ---- */
        double alpha = alpha0;
        double rn_new = rn;
        int accepted = 0;
        for (int t = 0; t < 16; t++) {
            for (int i = 0; i < nn; i++) utmp[i] = u[i] + alpha * du[i];
            rn_new = residual(m, utmp, rtmp, nb2, pb2, rn2, NULL, NULL);
            if (isfinite(rn_new) && rn_new <= rn * (1.0 - 1e-4 * alpha)) {
                accepted = 1;
                break;
            }
            if (isfinite(rn_new) && rn_new < tol) { accepted = 1; break; }
            alpha *= 0.5;
        }
        if (!accepted) {
            if (getenv("PVK_DEBUG"))
                fprintf(stderr, "[pvk] line search failed at it=%d rn=%.3e\n", it, rn);
            status = PVK_ECONV;
            break;
        }

        memcpy(u, utmp, sizeof(double) * nn);
        memcpy(r, rtmp, sizeof(double) * nn);
        rn = rn_new;
        iters = it + 1;

        /* 注：低光/暗态下 SG 通量的 double 舍入给残差设了 ~1e15 cm-3 s-1 的
         * 地板（缩放后 1e3~1e4），rn 到不了 tol。已试过两种放行方式：
         *   * 抬高 smax 到 1e-3*(净掺杂/tau)：1 mW/cm2 的 Jsc 会错 1.9 倍；
         *   * 步长判据 dumax<1e-6：1 mW/cm2 正确，但 0.1/0.01 mW/cm2 会停在
         *     错误解上（Jsc 偏小 1.5 倍、Voc 反而更高）。
         * 两者都不可接受，已回退。根因是源项尺度取了全器件最大值（暗态
         * 只剩 ni/τ）；现在改成 max(|R|,|G|) 并用总电流通量 |Jn+Jp|/hc
         * 参与归一（见 cont_scale）。
         * 另外试过"终端电流连续 2 次迭代相对变化 <1e-4"作为第二判据：
         * 端电流取自接触层旁的交界边，SG 一阶截断误差给它的噪声地板就是
         * 1e-5~1e-4（1 mW 的 V=0 实测 1.4e-5），正常收敛点会被大面积拒掉
         * （800 nm 1 sun 从 80/101 掉到 44/101），不可用。
         *
         * 0.1/0.01 mW（800 nm 卡）仍是 0/101。已试过并证伪的路径，勿重复：
         *   * 中心差分雅可比（h=1e-6，O(h²)）：1 sun 80→79 且 Voc 变 nan；
         *   * 电势步长限幅（ψ 0.25 V / φn,φp 0.13 V）：1 sun 80→67；
         *   * 种子加 V=0.02/0（从平衡态起步）、亮态 100×/10× 光强加码
         *     （后者能解到 10×，但压回 1× 仍失败）、rn 阈值放到 1e4。
         * 停滞点固定在中性区**多数**载流子行（p=4e16，n~1e-5），需要把
         * div Jp 解到 |Jn+Jp|/hc 的 1e-9 量级才够 1e-3；这是离散精度/
         * 条件数层面的限制，改判据只会放行错解（Jsc 曾错 1.9 倍）。 */

        /* 物理判据提前放行：通量相对残差（局部电流守恒/泊松/边界）已经
         * < 1e-3 时，2-范数可能仍被"按 n 或 p 归一"的少数载流子行撑在
         * O(10–1e3)。高注入下界面处 p 很大而空穴通量更大，这一行本来就
         * 只是噪声（绝对不平衡 < 产生率的 1e-3），再往下是 SG 在异质结
         * 上的一阶截断误差，Newton 压不动 —— 201/refine=2 在 V>1.1
         * 卡满 60 步就是这个原因。
         *
         * 必须同时要求 rn < 1e3：rel 只保证"相对当地通量"守恒，若某个
         * 局部通量被算得极大（错误解），rel 也可以很小。加上这条，低偏压
         * 下 rn~1e19 的病态解不会被误当成收敛（101/refine=1 的 J-V 曾
         * 因此出现 J 符号乱跳）。
         *
         * 不要放宽这个门槛：实测放到 1e6 会让 0.3~1.1 V 的点提前放行
         * （rel<1e-3 但 rn~1e4），J 系统性偏低 0.5%~4%，FF 掉 1.4 个点。
         * 高偏压的收敛问题由上面的预算续期解决 —— 续到 800 步时 401/801
         * 的 1.34~1.40 V 都能把 rn 压到 ~997（刚好在 1e3 以下）。 */
        {
            double rel_now = 0.0, hid_now = 0.0;
            residual(m, u, utmp, nb2, pb2, rn2, &rel_now, &hid_now);
            /* hid_now：被 eq_minority 替换的行按真实方程算的最大不平衡度。
             * 1500nm 亮态的塌缩解（吸收层全层钉扎）rel/rn 双假收敛，
             * 但隐藏行不平衡 ~O(1)（产生率无处泄放），在这里被拦下。 */
            int cok = 1;
            if (conserve_tol > 0.0) {
                double jl = 0.0, jr = 0.0, imb = 0.0;
                cok = conserve_ok(m, u, conserve_tol, &jl, &jr, &imb);
                if (!cok && getenv("PVK_DEBUG"))
                    fprintf(stderr, "[pvk] conserve reject it=%d imb=%.3e (cath=%.5g an=%.5g tol=%.3g)\n",
                            it, imb, jl, jr, conserve_tol);
            }
            if (!fr_strict && rel_now < 1e-3 && rn < 1e3 && hid_now < 1e-2 && cok)
                converged = 1;
            if (converged && getenv("PVK_DEBUG"))
                fprintf(stderr, "[pvk] relaxed accept: rel=%.2e rn=%.2e hid=%.2e\n",
                        rel_now, rn, hid_now);
            if (converged) break;
        }

        /* 步长停滞后再用相对不平衡度确认，避免把"伪收敛"当收敛。
         * 阈值 1e-2 比上面的提前放行（1e-3）宽松：这里 Newton 已经走不动，
         * 只能确认解没有明显不平衡；正常收敛仍靠 rn<tol 或上面的 1e-3。 */
        if (alpha * dumax < 1e-7) {
            double rel_now = 0.0, hid_now = 0.0;
            residual(m, u, utmp, nb2, pb2, rn2, &rel_now, &hid_now);
            int cok = 1;
            if (conserve_tol > 0.0) {
                double jl = 0.0, jr = 0.0, imb = 0.0;
                cok = conserve_ok(m, u, conserve_tol, &jl, &jr, &imb);
                if (!cok && getenv("PVK_DEBUG"))
                    fprintf(stderr, "[pvk] 步长停滞 conserve reject imb=%.3e (cath=%.5g an=%.5g tol=%.3g)\n",
                            imb, jl, jr, conserve_tol);
            }
            converged = (!fr_strict && rel_now < 1e-2 && hid_now < 1e-2 && cok) ? 1 : 0;
            if (!converged && getenv("PVK_DEBUG"))
                fprintf(stderr, "[pvk] 步长停滞但 rel=%.3e hid=%.3e，判为未收敛\n",
                        rel_now, hid_now);
            break;
        }

        /* 预算续期：每 20 步检查一次，残差至少降 20% 才续。 */
        if (it + 1 >= maxit_ext && maxit_ext < maxit_cap && rn < 0.8 * rn_chk) {
            maxit_ext += 20;
            rn_chk = rn;
        }
    }

    if (!converged && getenv("PVK_DEBUG")) {
        fprintf(stderr, "[pvk] not converged: status=%d iters=%d rn=%.3e\n",
                status, iters, rn);
        if (isfinite(rn)) dump_worst_rows(m, r, u, nn);
    }

    /* 诊断输出：最终解的无量纲相对不平衡度（判据见循环尾部）。 */
    {
        double rel = 1e300, hid = 0.0;
        residual(m, u, r, nbuf, pbuf, rnet, &rel, &hid);
        if (getenv("PVK_DEBUG")) {
            fprintf(stderr, "[pvk] rel_residual=%.3e hid=%.3e (converged=%d)\n",
                    rel, hid, converged);
            if (!isfinite(rel)) {
                for (int i2 = 0; i2 < nn; i2++) {
                    if (!isfinite(r[i2])) {
                        fprintf(stderr,
                                "[pvk] non-finite row %d (node %d, kind %d) r=%g "
                                "u=%.6g %.6g %.6g\n",
                                i2, i2 % n, i2 / n, r[i2],
                                u[i2 % n], u[n + (i2 % n)], u[2*n + (i2 % n)]);
                        break;
                    }
                }
            }
        }
    }

    out->iterations = iters;
    out->residual = rn;
    out->converged = converged ? 1 : 0;

    pvk__free(r); pvk__free(rtmp); pvk__free(utmp); pvk__free(du);
    pvk__free(band); pvk__free(bvec);
    pvk__free(nbuf); pvk__free(pbuf); pvk__free(rnet);
    pvk__free(nb2); pvk__free(pb2); pvk__free(rn2);
    return status;
}

/* ─────────────────────────────────────────────────────────────────────
 * 平衡态初值：V=0、无光、φn=φp=0，只解非线性 Poisson
 *
 * 未知量只有 ψ/Vt（n 个），没有连续性方程。它本身仍是强非线性的
 * （电荷按 exp(ψ/Vt) 变），所以不能直接一步 Newton 从电中性解到真解，
 * 要沿带边 homotopy 走（见 equilibrium_guess）。
 * ───────────────────────────────────────────────────────────────────── */
static void eq_dens(const pvk_model* m, int i, double u, double* nout, double* pout) {
    double en = clampd(u + m->chis[i], -280.0, 280.0);
    double ep = clampd(-(u + m->chis[i] + m->egs[i]), -280.0, 280.0);
    if (m->fd_enable) {
        *nout = m->Nc[i] * fd_half(en);
        *pout = m->Nv[i] * fd_half(ep);
    } else {
        *nout = m->Nc[i] * exp(en);
        *pout = m->Nv[i] * exp(ep);
    }
}

static double eq_residual(const pvk_model* m, const double* u, double* r,
                          double* nb, double* pb, double* relrow_out) {
    int n = m->n;
    double Vt = m->Vt;
    double rsum2 = 0.0;
    double relsum2 = 0.0;

    for (int i = 0; i < n; i++) {
        eq_dens(m, i, u[i], &nb[i], &pb[i]);
        if (!isfinite(nb[i])) nb[i] = 1e300;
        if (!isfinite(pb[i])) pb[i] = 1e300;
    }

    /* 线搜索用的 merit：全器件统一尺度 Cref 归一。
     * 逐节点归一化的 den 会随迭代变化，界面节点 den~1e20、体内节点
     * den~1e-5，舍入噪声就能让 RMS 不下降，Newton 方向并非它的下降
     * 方向 —— refine>0 时 homotopy 在 t=0 就卡死就是这个原因。
     * 统一尺度等价于给方程乘常数，不改变 Newton 方向。 */
    double Cref = 1e10;
    for (int i = 0; i < n; i++) {
        double s = m->Nc[i] > m->Nv[i] ? m->Nc[i] : m->Nv[i];
        double d = m->Nd[i] + m->Na[i];
        if (i == m->iface_sheet_node) {
            double qmax = m->iface_trap_enable
                          ? m->iface_trap_Nit : fabs(m->iface_sheet_cm2);
            d += qmax / m->hc[i];
        }
        if (d > s) s = d;
        if (s > Cref) Cref = s;
    }

    for (int i = 0; i < n; i++) {
        if (m->bc[i]) {
            r[i] = u[i] - m->u_bc[m->bc[i] - 1];
            rsum2 += r[i] * r[i];
            relsum2 += r[i] * r[i];
            continue;
        }
        if (i == m->fr_node || i == m->fr_node + 1) {
            double un = (i == m->fr_node) ? m->fr_un0 : m->fr_un1;
            r[i] = u[i] - (un - m->fr_V / Vt);
            rsum2 += r[i] * r[i];
            relsum2 += r[i] * r[i];
            continue;
        }
        double hL = m->h[i-1], hR = m->h[i], hc = m->hc[i];
        double fluxR = m->eps[i+1] * (u[i+1] - u[i]) * Vt / hR;
        double fluxL = m->eps[i]   * (u[i]   - u[i-1]) * Vt / hL;
        double ft = (fluxR - fluxL) / (PVK_Q_C * hc);
        double Qtrap = 0.0;
        if (m->trap_charge) {
            double Rt;
            trap_eval_mode(m, i, nb[i], pb[i], &Rt, &Qtrap);
        }
        double ct = pb[i] - nb[i] + m->Nd[i] - m->Na[i] + Qtrap
                    + dos_charge(m, i, nb[i], pb[i]);
        if (m->ion_c) ct += m->ion_z * m->ion_scale * m->ion_c[i];
        if (i == m->iface_sheet_node) {
            int sn = iface_trap_node(m, i);
            double qs = m->iface_sheet_cm2;
            if (m->iface_trap_enable)
                qs = (m->iface_trap_mode == 1)
                     ? 0.0 : iface_trap_charge(m, sn, nb[sn], pb[sn]);
            ct += qs / m->hc[i];
        }
        r[i] = ft + ct;
        double a = r[i] / Cref;
        rsum2 += a * a;
        /* 逐节点相对残差只做“收敛确认”，不参与线搜索：界面节点的通量
         * 尺度 ~1e20、体内 ~1e-5，用它当 merit 会让线搜索永远不下降。
         * 下限取 1e10 cm⁻³（而不是 1）：绝对残差即使已到机器精度
         * （rn~1e-17 即 ~1e3 cm⁻³），除以下限 1 也会得到 O(1) 的假
         * “不平衡”。1e10 cm⁻³ 折算到 1 nm 网格只有 ~1e-3 V/cm 的场误差。 */
        double den = fabs(ft);
        if (fabs(ct) > den) den = fabs(ct);
        if (den < 1e10) den = 1e10;
        double ar = r[i] / den;
        relsum2 += ar * ar;
    }
    if (relrow_out) {
        *relrow_out = isfinite(relsum2) ? sqrt(relsum2 / (double)n) : 1e300;
    }
    if (!isfinite(rsum2)) return 1e300;
    return sqrt(rsum2 / (double)n);
}

/* 单行 Poisson 残差 —— 与 eq_residual 里的 r[i] 逐项一致。
 * 只依赖 u[i-1..i+1] 与当地 nb[i]/pb[i]，所以数值雅可比扰动 u[j] 时
 * 只有 j-1..j+1 三行会变，邻居的密度数组可以复用（O(n) 组装）。 */
static double eq_row(const pvk_model* m, const double* u, int i,
                     const double* nb, const double* pb) {
    if (m->bc[i]) return u[i] - m->u_bc[m->bc[i] - 1];
    if (i == m->fr_node || i == m->fr_node + 1) {
        double un = (i == m->fr_node) ? m->fr_un0 : m->fr_un1;
        return u[i] - (un - m->fr_V / m->Vt);
    }
    double Vt = m->Vt;
    double hL = m->h[i-1], hR = m->h[i], hc = m->hc[i];
    double fluxR = m->eps[i+1] * (u[i+1] - u[i]) * Vt / hR;
    double fluxL = m->eps[i]   * (u[i]   - u[i-1]) * Vt / hL;
    double ft = (fluxR - fluxL) / (PVK_Q_C * hc);
    double Qtrap = 0.0;
    if (m->trap_charge) {
        double Rt;
        trap_eval_mode(m, i, nb[i], pb[i], &Rt, &Qtrap);
    }
    double ct = pb[i] - nb[i] + m->Nd[i] - m->Na[i] + Qtrap
                + dos_charge(m, i, nb[i], pb[i]);
    if (m->ion_c) ct += m->ion_z * m->ion_scale * m->ion_c[i];
    if (i == m->iface_sheet_node) {
        int sn = iface_trap_node(m, i);
        double qs = m->iface_sheet_cm2;
        if (m->iface_trap_enable)
            qs = (m->iface_trap_mode == 1)
                 ? 0.0 : iface_trap_charge(m, sn, nb[sn], pb[sn]);
        ct += qs / m->hc[i];
    }
    return ft + ct;
}

/* 电中性初值：按层解 A·e^u - B·e^-u = Nd - Na */
static void eq_neutral_guess(const pvk_model* m, double* u) {
    int n = m->n;
    for (int i = 0; i < n; i++) {
        if (m->bc[i]) {
            u[i] = m->u_bc[m->bc[i] - 1];
            continue;
        }
        if (i == m->fr_node || i == m->fr_node + 1) {
            double un = (i == m->fr_node) ? m->fr_un0 : m->fr_un1;
            u[i] = un - m->fr_V / m->Vt;
            continue;
        }
        double A_ = m->Nc[i] * exp(clampd(m->chis[i], -280.0, 280.0));
        double B_ = m->Nv[i] * exp(clampd(-(m->chis[i] + m->egs[i]), -280.0, 280.0));
        double D = m->Nd[i] - m->Na[i];
        if (m->ion_c) D += m->ion_z * m->ion_scale * m->ion_c[i];
        if (i == m->iface_sheet_node)
            D += m->iface_sheet_cm2 / m->hc[i];
        double disc = D * D + 4.0 * A_ * B_;
        double z = 1.0;
        if (disc > 0.0 && A_ > 0.0) {
            double sq = sqrt(disc);
            z = (D >= 0.0) ? (D + sq) / (2.0 * A_) : (2.0 * B_) / (sq - D);
        }
        if (!(z > 0.0) || !isfinite(z)) z = 1.0;
        u[i] = clampd(log(z), -150.0, 150.0);
    }
}

/* 从给定初值解非线性 Poisson（只解 ψ，φn=φp=0），返回最终归一化残差。
 * relrow_out（可空）返回最后的逐节点相对残差，供 homotopy 判质量。 */
static double solve_poisson_newton(const pvk_model* m, double* u,
                                   const pvk_solver_opts* opts,
                                   double* relrow_out) {
    int n = m->n;
    double rn = 1e300;
    if (relrow_out) *relrow_out = 1e300;
    double* r  = (double*)pvk__malloc(sizeof(double) * n);
    double* rt = (double*)pvk__malloc(sizeof(double) * n);
    double* ut = (double*)pvk__malloc(sizeof(double) * n);
    double* nb = (double*)pvk__malloc(sizeof(double) * n);
    double* pb = (double*)pvk__malloc(sizeof(double) * n);
    double* nb2 = (double*)pvk__malloc(sizeof(double) * n);
    double* pb2 = (double*)pvk__malloc(sizeof(double) * n);
    double* ab = (double*)pvk__malloc(sizeof(double) * PVK_TRI_W * (size_t)n);
    double* du = (double*)pvk__malloc(sizeof(double) * n);
    if (!r || !rt || !ut || !nb || !pb || !nb2 || !pb2 || !ab || !du) goto done_free;

    double tol = opts && opts->res_tol > 0 ? opts->res_tol : 1e-8;
    double rr = 1e300;
    rn = eq_residual(m, u, r, nb, pb, &rr);

    /* 双判据：全局尺度 rn 保证“大项”都解到位，逐节点相对 rr 保证体内
     * 那些绝对值很小、但相对自身量级仍差很多的方程也解到位。只用 rn
     * 会在 1e-8 就放行（此时界面节点的通量还差 ~80%），亮态随后发散；
     * 只用 rr 则线搜索不下降（见 eq_residual 的注释）。 */
    for (int it = 0; it < 80 && (rn > tol || rr > 1e-3); it++) {
        memset(ab, 0, sizeof(double) * PVK_TRI_W * (size_t)n);
        /* 数值雅可比（前向差分）：Poisson 每行只耦合 i-1..i+1，所以
         * 扰动 u[j] 只重算 j-1..j+1 三行，O(n)（旧版每列都重扫全器件
         * 是 O(n^2)，再叠加 dense_solve 的 O(n^3)）。 */
        for (int j = 0; j < n; j++) {
            double save = u[j];
            double sn = nb[j], sp = pb[j];
            double hstep = 1e-7 * (fabs(save) > 1.0 ? fabs(save) : 1.0);
            u[j] = save + hstep;
            eq_dens(m, j, u[j], &nb[j], &pb[j]);
            if (!isfinite(nb[j])) nb[j] = 1e300;
            if (!isfinite(pb[j])) pb[j] = 1e300;
            double inv = 1.0 / hstep;
            for (int i = j - 1; i <= j + 1; i++) {
                if (i < 0 || i >= n) continue;
                ab[(size_t)i * PVK_TRI_W + (j - i + 1)] =
                    (eq_row(m, u, i, nb, pb) - r[i]) * inv;
            }
            u[j] = save;
            nb[j] = sn; pb[j] = sp;
        }
        for (int i = 0; i < n; i++) du[i] = -r[i];
        if (tri_solve(n, ab, du) != 0) {
            if (getenv("PVK_DEBUG")) fprintf(stderr, "[pvk] eq: tri_solve failed it=%d\n", it);
            break;
        }

        /* 步长限幅（≈3 V）：界面处带边差可达 ~2 eV（≈80 Vt），限得太死
         * 会把 Newton 方向截断成非下降方向，线搜索在 it=0 就必然失败。 */
        double dumax = 0.0;
        for (int i = 0; i < n; i++) {
            if (m->bc[i]) continue;
            if (du[i] > 120.0) du[i] = 120.0;
            if (du[i] < -120.0) du[i] = -120.0;
            if (fabs(du[i]) > dumax) dumax = fabs(du[i]);
        }

        double alpha = 1.0, rnew = rn, rrnew = rr;
        int ok = 0;
        for (int t = 0; t < 16; t++) {
            for (int i = 0; i < n; i++) ut[i] = u[i] + alpha * du[i];
            rnew = eq_residual(m, ut, rt, nb2, pb2, &rrnew);
            if (isfinite(rnew) && rnew <= rn * (1.0 - 1e-4 * alpha)) { ok = 1; break; }
            alpha *= 0.5;
        }
        if (!ok) {
            if (getenv("PVK_DEBUG")) {
                fprintf(stderr, "[pvk] eq: line search failed it=%d rn=%.3e dumax=%.3e\n",
                        it, rn, dumax);
                for (int k = 0; k < 3; k++) {
                    int imax = -1; double vmax = 0.0;
                    for (int i = 0; i < n; i++) {
                        double v = fabs(r[i]);
                        if (v > vmax) { vmax = v; imax = i; }
                    }
                    if (imax < 0) break;
                    fprintf(stderr,
                            "[pvk]   worst r=%.3e node=%d layer=%d x=%.3f nm u=%.4f\n",
                            r[imax], imax, m->node_layer[imax],
                            m->x[imax] * 1e7, u[imax]);
                    r[imax] = 0.0;
                }
            }
            break;
        }
        memcpy(u, ut, sizeof(double) * n);
        for (int i = 0; i < n; i++) r[i] = rt[i];
        /* nb2/pb2 是线搜索那次 eq_residual 在 ut 上算的密度，必须同步回来：
         * 下一步的局部雅可比要复用它（旧版每列都重算全器件，所以不需要）。 */
        memcpy(nb, nb2, sizeof(double) * n);
        memcpy(pb, pb2, sizeof(double) * n);
        rn = rnew;
        rr = rrnew;
        /* 注意：不能用 du[0] 判停 —— 节点 0 是钉死的 Dirichlet 行，
         * du[0] 恒为 0，会让平衡态 Newton 只走一步（这正是暗态初值
         * 一直不收敛的根因之一）。用自由节点的最大步长。 */
        if (alpha * dumax < 1e-10) break;
    }
    if (relrow_out) *relrow_out = rr;
    if (getenv("PVK_DEBUG")) {
        if (relrow_out)
            fprintf(stderr, "[pvk] solve_equilibrium: rn=%.3e relrow=%.3e\n",
                    rn, rr);
        else
            fprintf(stderr, "[pvk] solve_equilibrium: rn=%.3e\n", rn);
    }

done_free:
    pvk__free(r); pvk__free(rt); pvk__free(ut);
    pvk__free(nb); pvk__free(pb); pvk__free(nb2); pvk__free(pb2);
    pvk__free(ab); pvk__free(du);
    return rn;
}

/* 平衡态 ψ：沿“带边 homotopy”解非线性 Poisson。
 *
 * 直接拿各层电中性当起点时，层与层之间 ψ 要跳 0.9~1.4 V（TiO2/Spiro
 * 与吸收层的带边差），Poisson 在界面节点的残差是电荷项的 1e20 量级，
 * 指数型电荷让 Newton 第一步就踏进不可解区、线搜索必然失败。
 *
 * 做法：homo=0 时把所有层的 χ/Eg 拉平到吸收层的值 —— 这时各层电中性
 * 算出的 ψ 完全相同，初值就是精确解，Poisson 一步收敛；再把带边差按
 * homo 逐步打开，每步用上一步的 ψ 作起点。带边差是解析参数，解随它
 * 连续演化，最后 homo=1 落回真实参数。 */
static void equilibrium_guess(pvk_ctx* ctx, const pvk_device* dev,
                              pvk_model* m, double* u, const pvk_solver_opts* opts) {
    /* 掺杂按数量级变化（1e20 → 5e19 …）比带边差（~1 eV）陡得多，
     * 所以起点附近的对数刻度要密。每步若解不动就把步长折半重试。 */
    static const double hs[] = {0.0, 1e-6, 1e-4, 1e-3, 0.01, 0.05,
                                0.15, 0.35, 0.6, 0.8, 1.0};
    const int nh = (int)(sizeof(hs) / sizeof(hs[0]));
    const int n  = m->n;
    pvk_model lm;
    memset(&lm, 0, sizeof(lm));

    double* usave = (double*)pvk__malloc(sizeof(double) * n);
    int did = 0;
    double t_done = 0.0;

    for (int k = 0; k < nh && usave; k++) {
        double t_try = hs[k];
        int ok = 0;
        for (int tries = 0; tries < 12; tries++) {
            if (model_init(ctx, dev, &lm, m->V_app, 0, t_try) != PVK_OK) break;
            /* 平衡态带边 homotopy 先按无 trap 解：强 trap（如 n 侧
             * Nt=1e19、Et 近 Ev）会让 Poisson 在 t=0 就线搜索失败。
             * 陷阱在随后的完整 Newton 里用 trap homotopy 0→1 加上。 */
            lm.trap_charge = 0;
            if (did) {
                memcpy(u, usave, sizeof(double) * n);
            } else {
                /* 首个 homotopy 台阶（homo=0：全器件本征、同一带结构）：
                 * 泊松方程的首阶解就是两接触之间的线性电势。旧代码用电
                 * 中性初值把所有自由节点置 ψ=0，等于把 V_app 整个压到紧邻
                 * 接触的第一层网格上 —— 网格越细这个台阶的相对跨度越大，
                 * nodes=797（1.28 nm）时 Newton 在 it=0 就线搜索失败，
                 * homotopy 直接停在 t=0。线性插值让接触附近的电势梯度与
                 * 网格无关。
                 *
                 * 锚点必须取**首末自由节点**：理想 Ohmic 的 Dirichlet 行
                 * 被内移到紧邻电极的半导体节点上，若仍按 x[0]/x[n-1] 插值，
                 * 那个 pin 住的节点与其后第一个自由节点（refine>0 时相距
                 * 0.1 nm）之间会多出一个 V_app 的台阶，Poisson 残差 1e20。 */
                int ifree = 0, ilast = n - 1;
                while (ifree + 1 < n && lm.bc[ifree]) ifree++;
                while (ilast > 0 && lm.bc[ilast]) ilast--;
                double uL = lm.u_bc[0];
                double uR = lm.u_bc[1];
                double x0 = lm.x[ifree], x1 = lm.x[ilast];
                double dx = (x1 > x0) ? (x1 - x0) : 1.0;
                for (int i = 0; i < n; i++) {
                    if (lm.bc[i]) continue;
                    u[i] = uL + (uR - uL) * (lm.x[i] - x0) / dx;
                }
            }
            /* psi_a 随 homo 变，钉死节点每次重试都重置到本步边界值 */
            for (int i = 0; i < n; i++)
                if (lm.bc[i]) u[i] = lm.u_bc[lm.bc[i] - 1];
            /* ABI 10：浮动欧姆电极两侧 ψ 的 Dirichlet 值随 homo/Vj 重置 */
            if (lm.fr_node >= 0) {
                double uv = lm.fr_V / lm.Vt;
                u[lm.fr_node]     = lm.fr_un0 - uv;
                u[lm.fr_node + 1] = lm.fr_un1 - uv;
            }

            double relrow = 1e300;
            double rn = solve_poisson_newton(&lm, u, opts, &relrow);
            model_free(&lm);

            /* 这里是“初值的初值”，不要求解到机器精度，但必须真的是
             * 平衡态：只看全局尺度 rn 会在体内电荷仍差 ~1e17 cm⁻³ 时
             * 就放行，亮态随后在 TiO2/钙钛矿界面处把 n 推到 1e25 发散。
             * 所以再加一道逐节点相对残差（<1e-3）。 */
            if (rn < 1e-3 && relrow < 1e-3) {
                ok = 1;
                did = 1;
                t_done = t_try;
                memcpy(usave, u, sizeof(double) * n);
                break;
            }
            /* 失败：在上一个成功点与当前点之间折半 */
            t_try = 0.5 * (t_done + t_try);
            if (t_try - t_done < 1e-8 * (1.0 - t_done)) break;
        }
        if (!ok) break;
    }
    if (!did) eq_neutral_guess(m, u);
    pvk__free(usave);
    if (getenv("PVK_DEBUG"))
        fprintf(stderr, "[pvk] equilibrium homotopy: t=%.4g done=%d\n", t_done, did);

    /* φn=φp=0（钉死节点取边界值，否则 V_app≠0 时会把阳极的
     * 准费米劈裂抹掉）。 */
    for (int i = 0; i < n; i++) {
        int e = m->bc[i] ? m->bc[i] - 1 : -1;
        u[n + i]   = (e >= 0) ? m->wn_bc[e] : 0.0;
        u[2*n + i] = (e >= 0) ? m->wp_bc[e] : 0.0;
    }
}

/* ─────────────────────────────────────────────────────────────────────
 * 初始猜测
 * ───────────────────────────────────────────────────────────────────── */

/* 标记接触层（隐式欧姆接触）。
 *
 * 从紧邻电极的第一个自由节点往里走，只要该层的**平衡**载流子密度
 * （φ=0，只由 ψ 决定）还比 max(ni,1) 高 3 个数量级以上，就把它归入
 * 接触层：这层即电极注入的积累层，厚度由德拜长度决定（~0.1–10 nm），
 * 网格解析不了，连续性方程在这一层没有可靠的离散解。归入接触后，
 * **多数**载流子的 φ 钉在电极值上（无限复合），**少数**载流子的 φ
 * 沿接触层平到体内（∂φ/∂x=0 ⇔ J=0，即被阻挡的选择性接触），ψ 仍由
 * Poisson 求解。
 *
 * 用平衡密度而不是当前密度：亮态下吸收层的 n 可以很高，但它不是
 * 接触层，必须保留完整的双载流子方程。走到层边界就停，避免把 ETL/HTL
 * 之外的吸收层卷进来。
 *
 * 【已知物理后果：亮态理想因子 >2】本模型把整个简并 ETL/HTL 归入
 * 钉扎层后，选择性提取集中在单网格节点完成，钉扎区内 SRH 恒为 0。
 * Voc 处体内 SRH≈总产生仍是主导，但环流电流（=Jsc）把
 * 吸收层边缘撕出随光强增大的 n/p 失衡（1 sun 时前端 p/n≈115），
 * SRH=np/(τ(n+p)) 中 (n+p) 增速超过 e^(V/2Vt)，导致 dVoc/dlnG 的
 * 表观理想因子升到 ~3（0.1–1 sun 段峰值），偏离高注入 SRH 理论值 2。
 * 已验证与网格无关（101/1 与 201/2 差 <0.05），非串联电阻（Voc 处
 * J=0），也非插值伪影（二分法精确求 Voc 同值）。回归锚点见
 * python/scripts/analytic_benchmarks.py 第 7 项。
 *
 * 少子边界改成零电流（选择性接触）后锚点一位数字都没变：钉扎层里少子
 * 密度只有 1e-33 量级，它的 φ 无论钉在电极还是平到体内，对 Poisson
 * 电荷和界面通量的贡献都小到可以忽略——这条边界方程实际是个哑变量。
 * 实测真正的瓶颈在吸收层一侧：1.87 eV 价带台阶把空穴堆在紧邻界面
 * 的头几个自由节点上（正偏 1.3 V 时 p≈9e18），那里 SG 通量的截断误差
 * 让空穴连续性行的相对残差卡在 0.6 左右，Newton 再也压不下去。 */
/* ABI 10（B36-C2）：层中性平衡密度（只依赖材料/掺杂）。fr 路径的接触层
 * 掩码用它在所有偏压/光强下保持一致；默认路径仍用 eq_dens(u[i])。 */
static void layer_neutral_dens(const pvk_model* m, int i,
                               double* nout, double* pout) {
    double un = neutral_u(m->Nc[i], m->Nv[i], m->chi[i], m->Eg[i],
                          m->Nd[i], m->Na[i], m->Vt);
    double en = clampd(un + m->chi[i] / m->Vt, -280.0, 280.0);
    double ep = clampd(-(un + (m->chi[i] + m->Eg[i]) / m->Vt), -280.0, 280.0);
    if (m->fd_enable) {
        *nout = m->Nc[i] * fd_half(en);
        *pout = m->Nv[i] * fd_half(ep);
    } else {
        *nout = m->Nc[i] * exp(en);
        *pout = m->Nv[i] * exp(ep);
    }
}

static void mark_contact_layer(pvk_ctx* ctx, pvk_model* m, double* u, int warm) {
    int n = m->n;
    memset(m->cpl, 0, sizeof(unsigned char) * (size_t)n);

    /* opt-in（B1）：接触层少子密度下限，默认 1.0 与原逻辑逐位等价。
     * 宽禁带窗层（InGaP：ni≈417, 平衡少子 p0≈2e-13 < 1）会被整层标成
     * cpl 而删掉少子连续性；PVK_CPL_MINOR_FLOOR>0 时放宽门槛，保留其
     * 少子方程。每次标记读一次（非 Newton 热点），未设/<=0/非有限取 1.0。 */
    double minor_floor = 1.0;
    {
        const char* env = getenv("PVK_CPL_MINOR_FLOOR");
        if (env && env[0]) {
            char* end = NULL;
            double v = strtod(env, &end);
            if (end != env && isfinite(v) && v > 0.0) minor_floor = v;
        }
    }

    /* 只在「少数载流子数值上已经消失」的重掺杂层里整层钉扎（电极/简并层）：
     * 这类节点的连续性方程退化成 0=0，不钉会把雅可比搞奇异。
     * 少子密度 >= floor cm⁻³（默认 1）的半导体层（如裸 p-n 结 deck 的
     * 1e15 n-Si/p-Si）是真正的有源区，必须保留漂移扩散——否则光生载流子
     * 无处收集（Jsc≈0）。 */
    int i = 0;
    while (i < n && m->bc[i]) i++;
    if (i < n) {
        int lay = m->node_layer[i];
        for (; i < n && !m->bc[i] && m->node_layer[i] == lay; i++) {
            /* ABI 9（B35）：有机节点不走 cpl 选择性接触（接触由 bc_type=1
             * 的 Schottky Dirichlet 边界承担，主体保留完整漂移扩散）。 */
            if (m->org_flags && m->org_flags[i]) break;
            double nn, pp, thr;
            /* ABI 10（B36-C2）：fr 路径用实际密度（含准费米劈裂）。暖启动
             * 平移保持 u+φ 不变，判据不受偏压/温启动 ψ 平移影响；默认路径
             * 仍用 eq_dens（逐位不变）。 */
            if (m->fr_node >= 0) layer_neutral_dens(m, i, &nn, &pp);
            else eq_dens(m, i, u[i], &nn, &pp);
            thr = 1e3 * (m->ni[i] > 1.0 ? m->ni[i] : 1.0);
            if (!(fmax(nn, pp) > thr)) break;
            if (fmin(nn, pp) > minor_floor) break;  /* 少子可解：留给漂移扩散 */
            m->cpl[i] = 1;
            m->cpl_maj[i] = (nn >= pp) ? 1 : 2;
        }
    }

    int j = n - 1;
    while (j >= 0 && m->bc[j]) j--;
    if (j >= 0) {
        int lay = m->node_layer[j];
        for (; j >= 0 && !m->bc[j] && m->node_layer[j] == lay; j--) {
            if (m->org_flags && m->org_flags[j]) break;
            double nn, pp, thr;
            if (m->fr_node >= 0) layer_neutral_dens(m, j, &nn, &pp);
            else eq_dens(m, j, u[j], &nn, &pp);
            thr = 1e3 * (m->ni[j] > 1.0 ? m->ni[j] : 1.0);
            if (!(fmax(nn, pp) > thr)) break;
            if (fmin(nn, pp) > minor_floor) break;  /* 同上：半导体层不整层钉 */
            m->cpl[j] = 2;
            m->cpl_maj[j] = (nn >= pp) ? 1 : 2;
        }
    }

    /* 掩码随偏压收缩：上一步还被钉在接触层里、这一步被释放的节点，
     * 其 φn/φp 仍是**电极的**准费米能级（钉扎值）。拿它当暖启动初值，
     * 相当于让这些节点的载流子密度停在平衡值附近，而连续性方程要求的
     * 是偏压下的密度，残差直接爆到 1e63 —— Cs2AgBiBr6 复刻卡在
     * 0.90→0.92 V 阳极掩码从 20 个节点骤降到 6 个，之后整段扫描全
     * 发散就是这个原因。这些节点改从相邻自由节点取 φ（两侧都有就取
     * 平均），ψ 仍用上一步的值。 */
    if (warm && ctx->cpl_prev && ctx->cpl_prev_n == n) {
        for (int k = 0; k < n; k++) {
            if (m->bc[k] || m->cpl[k] || !ctx->cpl_prev[k]) continue;
            /* 只掉一个边界节点（掩码收缩一格）时，电极准费米能级仍是好初值，
             * 保持原行为；成片释放说明发生了整层翻转，才需要重新起算。 */
            int adj_pin = (k > 0 && m->cpl[k-1]) || (k + 1 < n && m->cpl[k+1]);
            int adj_rel = (k > 0 && !m->cpl[k-1] && ctx->cpl_prev[k-1]) ||
                          (k + 1 < n && !m->cpl[k+1] && ctx->cpl_prev[k+1]);
            if (adj_pin && !adj_rel) continue;
            int kl = -1, kr = -1;
            for (int q = k - 1; q >= 0; q--)
                if (!m->bc[q] && !m->cpl[q]) { kl = q; break; }
            for (int q = k + 1; q < n; q++)
                if (!m->bc[q] && !m->cpl[q]) { kr = q; break; }
            if (kl < 0 && kr < 0) continue;
            if (kl >= 0 && kr >= 0) {
                u[n + k]     = 0.5 * (u[n + kl] + u[n + kr]);
                u[2 * n + k] = 0.5 * (u[2*n + kl] + u[2*n + kr]);
            } else {
                int q = (kl >= 0) ? kl : kr;
                u[n + k]     = u[n + q];
                u[2 * n + k] = u[2*n + q];
            }
            m->cpl_released++;
        }
    }

    /* 记下本次掩码，供下一个偏压点识别"被释放"的节点 */
    if (!ctx->cpl_prev || ctx->cpl_prev_n != n) {
        pvk__free(ctx->cpl_prev);
        ctx->cpl_prev = (unsigned char*)pvk__malloc(sizeof(unsigned char) * (size_t)n);
        ctx->cpl_prev_n = ctx->cpl_prev ? n : 0;
    }
    if (ctx->cpl_prev && ctx->cpl_prev_n == n)
        memcpy(ctx->cpl_prev, m->cpl, sizeof(unsigned char) * (size_t)n);

    if (getenv("PVK_DEBUG")) {
        int c1 = 0, c2 = 0, k0 = -1, k1 = -1, k2 = -1, k3 = -1;
        for (int k = 0; k < n; k++) {
            if (m->cpl[k] == 1) { c1++; if (k0 < 0) k0 = k; k1 = k; }
            else if (m->cpl[k] == 2) { c2++; if (k2 < 0) k2 = k; k3 = k; }
        }
        fprintf(stderr, "[pvk] contact layer: cathode %d nodes (%.1f..%.1f nm, lay=%d, maj=%d), "
                        "anode %d nodes (%.1f..%.1f nm, lay=%d, maj=%d)\n",
                c1, k0 >= 0 ? m->x[k0]*1e7 : -1.0, k1 >= 0 ? m->x[k1]*1e7 : -1.0,
                k0 >= 0 ? m->node_layer[k0] : -1,
                k1 >= 0 ? m->cpl_maj[k1] : -1,
                c2, k2 >= 0 ? m->x[k2]*1e7 : -1.0, k3 >= 0 ? m->x[k3]*1e7 : -1.0,
                k2 >= 0 ? m->node_layer[k2] : -1,
                k2 >= 0 ? m->cpl_maj[k2] : -1);
    }
}

/* 接触层节点的 φ：多数载流子取电极费米能级（与 residual 中的方程一致），
 * 少子沿接触层平到器件内部（选择性接触，零少子电流）。传播方向必须
 * 从内侧往外，否则链上的值还是上一轮留下的。 */
static void apply_contact_layer_qfl(const pvk_model* m, double* u) {
    int n = m->n;
    for (int i = n - 1; i >= 0; i--) {          /* 阴极侧：内侧 → 外侧 */
        if (m->cpl[i] != 1) continue;
        int maj = m->cpl_maj ? m->cpl_maj[i] : 0;
        if (maj == 2) {
            u[2 * n + i] = m->wp_bc[0];
            u[n + i]     = (i + 1 < n) ? u[n + i + 1] : m->wn_bc[0];
        } else if (maj == 1) {
            u[n + i]     = m->wn_bc[0];
            u[2 * n + i] = (i + 1 < n) ? u[2*n + i + 1] : m->wp_bc[0];
        } else {
            u[n + i]     = m->wn_bc[0];
            u[2 * n + i] = m->wp_bc[0];
        }
    }
    for (int i = 0; i < n; i++) {               /* 阳极侧：内侧 → 外侧 */
        if (m->cpl[i] != 2) continue;
        int maj = m->cpl_maj ? m->cpl_maj[i] : 0;
        if (maj == 1) {
            u[n + i]     = m->wn_bc[1];
            u[2 * n + i] = (i > 0) ? u[2*n + i - 1] : m->wp_bc[1];
        } else if (maj == 2) {
            u[2 * n + i] = m->wp_bc[1];
            u[n + i]     = (i > 0) ? u[n + i - 1] : m->wn_bc[1];
        } else {
            u[n + i]     = m->wn_bc[1];
            u[2 * n + i] = m->wp_bc[1];
        }
    }
}

static void initial_guess(pvk_ctx* ctx, const pvk_device* dev, pvk_model* m,
                          double* u, int warm) {
    const int n = m->n;
    double Vt = m->Vt;
    double L = m->x[n-1] > 0 ? m->x[n-1] : 1.0;

    if (warm) {
        const double* ppsi = ctx->state.fields[PVK_FIELD_PSI];
        const double* pfin = ctx->state.fields[PVK_FIELD_PHIN];
        const double* pfp  = ctx->state.fields[PVK_FIELD_PHIP];
        if (ppsi && pfin && pfp) {
            double dV = m->V_app - ctx->last_V_applied;
            for (int i = 0; i < n; i++) {
                if (m->bc[i]) continue;
                double s = m->x[i] / L;
                u[i]         = ppsi[i] / Vt + dV * s / Vt;
                u[n + i]     = (pfin[i] - m->U_ref) / Vt - dV * s / Vt;
                u[2*n + i]   = (pfp[i]  - m->U_ref) / Vt - dV * s / Vt;
            }
            for (int i = 0; i < n; i++) {
                if (!m->bc[i]) continue;
                int e = m->bc[i] - 1;
                u[i]       = m->u_bc[e];
                u[n + i]   = m->wn_bc[e];
                u[2*n + i] = m->wp_bc[e];
            }
            /* ABI 10（B36）：浮动欧姆电极节点（ψ、φn、φp 全钉） */
            if (m->fr_node >= 0) {
                double uv = m->fr_V / m->Vt;
                int f0 = m->fr_node, f1 = f0 + 1;
                u[f0] = m->fr_un0 - uv;
                u[f1] = m->fr_un1 - uv;
                if (m->Nd[f0] >= m->Na[f0]) {
                    u[n + f0] = uv;   u[2*n + f0] = u[2*n + f0 - 1];
                } else {
                    u[2*n + f0] = uv; u[n + f0] = u[n + f0 - 1];
                }
                if (m->Nd[f1] >= m->Na[f1]) {
                    u[n + f1] = uv;   u[2*n + f1] = u[2*n + f1 + 1];
                } else {
                    u[2*n + f1] = uv; u[n + f1] = u[n + f1 + 1];
                }
            }
            /* 掩码在首次冷启动时按平衡态冻结，暖启动只套用，不重算。
             * 收缩时被释放的节点由 mark_contact_layer 内部改初值。 */
            if (!m->cpl_frozen) mark_contact_layer(ctx, m, u, 1);
            apply_contact_layer_qfl(m, u);
            return;
        }
    }

    /* 冷启动：先用非线性 Poisson 解出平衡态 ψ（带边 homotopy），
     * 再令 φn=φp=0。局域电中性初值在有 ~1 V 内建电势的器件里离真解
     * 差几十个 Vt，暗态（无光生载流子抬高密度）Newton 一步就能把残差
     * 推到 1e25 以上。 */
    equilibrium_guess(ctx, dev, m, u, &ctx->solver_opts);

    /* 光照下初值必须包含光生载流子。平衡态 homotopy 给的是 np=ni²，
     * 而亮态稳态要求 np ≈ ni² + G·τ；少这一项时少子密度只有 ~ni，
     * 空穴连续性方程第一步就要求它跨十几个数量级，Newton 必然发散。
     *
     * 劈裂必须相对**当地平衡 np**（而不是 ni²）来定，并且只抬少子：
     * 接触积累层里 n0 可比 ni 高十几个数量级，按 ni² 算出的 split
     * （TiO2 里可达 1.4 eV）再均分到两端，会把 n 抬到 1e31 —— 亮态
     * V=0 冷启动的初始残差 1e39 就是这么来的。只抬少子则多数载流子
     * 不动，np 恰好达标。 */
    for (int i = 0; i < n; i++) {
        if (m->bc[i] || !(m->G[i] > 0.0)) continue;
        double ni = m->ni[i];
        if (!(ni > 0.0)) continue;
        double n0, p0;
        node_dens(m, i, u, &n0, &p0);
        double np0 = n0 * p0;
        if (!(np0 > 0.0) || !isfinite(np0)) continue;
        /* ABI 9（B35）：有机节点按 Langevin/单重态平衡 np 定初值，且
         * n/p 对称抬升（本征层平衡态 n=p=ni，只抬少子会得到 1e22/1e8
         * 的极端失衡，V=0 冷启动首步线搜索必败）。 */
        if (m->organic_any && m->org_flags && m->org_flags[i]) {
            int fl = m->org_flags[i];
            double P0 = (fl & (PVK_ORG_SINGLET | PVK_ORG_S_DISSOC))
                        ? organic_P(m, i, u) : 0.0;
            double gf = organic_gfac(m, i, P0);
            double rf = (fl & PVK_ORG_S_DISSOC)
                        ? (1.0 - m->org_rst[i] * P0) : 1.0;
            double rate = (fl & PVK_ORG_LANGEVIN)
                          ? m->org_gamma[i] * rf
                          : (1.0 / (1.0 / m->taun[i] + 1.0 / m->taup[i]));
            double np_t;
            if (rate > 1e-300 && isfinite(rate))
                np_t = ni * ni + gf * m->G[i] / rate;
            else
                np_t = np0;
            if (!isfinite(np_t) || np_t < np0) np_t = np0;
            double d = 0.5 * log(np_t / np0);
            if (!isfinite(d) || d < 0.0) continue;
            if (d > 60.0) d = 60.0;
            u[n + i]   += d;
            u[2*n + i] -= d;
            continue;
        }
        double tau = 1.0 / (1.0 / m->taun[i] + 1.0 / m->taup[i]);
        /* 辐射复合与 SRH 并联：np-ni² = G·τ/(1+B·τ)。漏掉 B·τ 会把初值
         * 的目标 np 抬得过高（劈裂偏大），亮态首步残差反而变大。 */
        double np_t = ni * ni + m->G[i] * tau / (1.0 + m->brad[i] * tau);
        double split = Vt * log(np_t / np0);
        if (!(split > 0.0) || !isfinite(split)) continue;
        if (split > 1.2) split = 1.2;   /* 上限 ≈ 1.2 eV，避免初值过冲 */
        if (n0 >= p0) {
            u[2*n + i] = -split / Vt;   /* n 型：抬空穴（少子） */
        } else {
            u[n + i]   =  split / Vt;   /* p 型：抬电子（少子） */
        }
    }

    /* 电极层所有节点钉死 */
    for (int i = 0; i < n; i++) {
        if (!m->bc[i]) continue;
        int e = m->bc[i] - 1;
        u[i]         = m->u_bc[e];
        u[n + i]     = m->wn_bc[e];
        u[2*n + i]   = m->wp_bc[e];
    }
    /* ABI 10（B36-C2）：浮动欧姆电极节点（选择性接触口径） */
    if (m->fr_node >= 0) {
        double uv = m->fr_V / m->Vt;
        int f0 = m->fr_node, f1 = f0 + 1;
        u[f0] = m->fr_un0 - uv;
        u[f1] = m->fr_un1 - uv;
        if (m->Nd[f0] >= m->Na[f0]) {
            u[n + f0] = uv;   u[2*n + f0] = u[2*n + f0 - 1];
        } else {
            u[2*n + f0] = uv; u[n + f0] = u[n + f0 - 1];
        }
        if (m->Nd[f1] >= m->Na[f1]) {
            u[n + f1] = uv;   u[2*n + f1] = u[2*n + f1 + 1];
        } else {
            u[2*n + f1] = uv; u[n + f1] = u[n + f1 + 1];
        }
    }

    mark_contact_layer(ctx, m, u, 0);
    m->cpl_frozen = 1;
    apply_contact_layer_qfl(m, u);
}

/* ─────────────────────────────────────────────────────────────────────
 * 场量回填
 * ───────────────────────────────────────────────────────────────────── */
static void fill_fields(pvk_ctx* ctx, pvk_model* m, const double* u,
                        double* J_out) {
    const int n = m->n;
    double Vt = m->Vt;

    double* psi  = ctx->state.fields[PVK_FIELD_PSI];
    double* phin = ctx->state.fields[PVK_FIELD_PHIN];
    double* phip = ctx->state.fields[PVK_FIELD_PHIP];
    double* nd   = ctx->state.fields[PVK_FIELD_N];
    double* pd   = ctx->state.fields[PVK_FIELD_P];
    double* ef   = ctx->state.fields[PVK_FIELD_EFIELD];
    double* jn   = ctx->state.fields[PVK_FIELD_JN];
    double* jp   = ctx->state.fields[PVK_FIELD_JP];
    double* jt   = ctx->state.fields[PVK_FIELD_JTOTAL];
    double* rnet = ctx->state.fields[PVK_FIELD_R_NET];
    double* cb   = ctx->state.fields[PVK_FIELD_CB];
    double* vb   = ctx->state.fields[PVK_FIELD_VB];
    double* xf   = ctx->state.fields[PVK_FIELD_X];

    double* nbuf  = (double*)pvk__malloc(sizeof(double) * n);
    double* pbuf  = (double*)pvk__malloc(sizeof(double) * n);
    double* eedge = (double*)pvk__malloc(sizeof(double) * (n - 1));
    double* jne   = (double*)pvk__malloc(sizeof(double) * (n - 1));
    double* jpe   = (double*)pvk__malloc(sizeof(double) * (n - 1));

    if (!nbuf || !pbuf || !eedge || !jne || !jpe) {
        pvk__free(nbuf); pvk__free(pbuf); pvk__free(eedge);
        pvk__free(jne); pvk__free(jpe);
        if (J_out) *J_out = 0.0;
        return;
    }

    for (int i = 0; i < n; i++) {
        node_dens(m, i, u, &nbuf[i], &pbuf[i]);
        double psi_i = u[i] * Vt;
        if (psi)  psi[i]  = psi_i;
        if (phin) phin[i] = m->U_ref + u[n + i] * Vt;
        if (phip) phip[i] = m->U_ref + u[2*n + i] * Vt;
        if (nd)   nd[i]   = nbuf[i];
        if (pd)   pd[i]   = pbuf[i];
        if (cb)   cb[i]   = -psi_i - m->chi[i];
        if (vb)   vb[i]   = -psi_i - m->chi[i] - m->Eg[i];
        if (xf)   xf[i]   = m->x[i] * 1e7;   /* nm */
        if (rnet) {
            rnet[i] = recomb_rate(m, i, nbuf[i], pbuf[i]) - m->G[i];
        }
    }

    /* 边上的电场与电流；对外符号取“阳极→阴极”（-x）。
     * Bernoulli 的自变量与 residual() 中一致：用广义带边差（含 Δχ、ΔEg
     * 和 lnNc），否则界面处算出的电流和实际求解的方程不是同一个量。 */
    for (int i = 0; i < n - 1; i++) {
        double hR = m->h[i];
        double duR = u[i+1] - u[i];
        double dn, dp;
        if (m->fd_enable) {
            dn = fd_log(nbuf[i+1], nbuf[i]) - (u[n+i+1] - u[n+i]);
            dp = fd_log(pbuf[i], pbuf[i+1]) - (u[2*n+i+1] - u[2*n+i]);
        } else {
            dn = duR + (m->chis[i+1] - m->chis[i]) + log(m->Nc[i+1] / m->Nc[i]);
            dp = duR + (m->chis[i+1] - m->chis[i])
                 + (m->egs[i+1] - m->egs[i]) + log(m->Nv[i] / m->Nv[i+1]);
        }
        eedge[i] = -duR * Vt / hR;
        double jn_e = edge_flux_n(m, i, nbuf[i], nbuf[i+1], dn, m->mun[i+1]);
        double jp_e = edge_flux_p(m, i, pbuf[i], pbuf[i+1], dp, m->mup[i+1]);
        jne[i] = -jn_e * PVK_Q_C * 1000.0;   /* mA/cm² */
        jpe[i] = -jp_e * PVK_Q_C * 1000.0;
    }

    /* 终端电流：取「电极层/半导体」交界那两条边上的通量。
     * 电极内部节点全被 Dirichlet 钉死，那里的边电流恒为 0；体内的 J
     * 又会因产生/复合随位置变化（dJn/dx=q(R-G)，dJp/dx=-q(R-G)，但
     * Jn+Jp 守恒）。旧实现把全部 n-1 条边（含两段电极）做无权平均，
     * 得到的既不是终端电流，也随网格/加密方式漂移 —— 这就是同一器件
     * 在 101/201/397/797 上 Jsc 各不相同、一开界面加密就跳到 4.2 的来源。 */
    int iL = -1, iR = -1;
    for (int i = 0; i < n - 1; i++) {
        int pinL = m->bc[i] || m->cpl[i];
        int pinR = m->bc[i+1] || m->cpl[i+1];
        if (pinL && !pinR && iL < 0) iL = i;
        if (!pinL && pinR) iR = i;
    }
    /* 有限 SRV：终端电流的少子分量改用表面复合通量 S·(c-c0)，
     * 与 residual()/residual_local() 里的边界方程保持一致。否则取到的
     * 是边界层内的 SG 通量，两端终端电流会对不上。 */
    if (iL >= 0 && m->srv[0] > 0.0) {
        int k = iL + 1;
        double fo = srv_out_flux(m->srv[0], m->ni[k], nbuf[k], pbuf[k]);
        if (nbuf[k] >= pbuf[k]) jpe[iL] = fo * PVK_Q_C * 1000.0;
        else                    jne[iL] = -fo * PVK_Q_C * 1000.0;
    }
    if (iR >= 0 && m->srv[1] > 0.0) {
        int k = iR;
        double fo = srv_out_flux(m->srv[1], m->ni[k], nbuf[k], pbuf[k]);
        if (nbuf[k] >= pbuf[k]) jpe[iR] = -fo * PVK_Q_C * 1000.0;
        else                    jne[iR] = fo * PVK_Q_C * 1000.0;
    }
    if (J_out) {
        if (iL >= 0 && iR >= 0) {
            double JL = jne[iL] + jpe[iL];
            double JR = jne[iR] + jpe[iR];
            *J_out = 0.5 * (JL + JR);
            /* 收敛解两端的终端电流必须相等；不等说明连续方程没解到位 */
            if (getenv("PVK_DEBUG"))
                fprintf(stderr, "[pvk] terminal J: cathode=%.6g anode=%.6g\n", JL, JR);
        } else if (n > 1) {
            double jsum = 0.0;
            for (int i = 0; i < n - 1; i++) jsum += jne[i] + jpe[i];
            *J_out = jsum / (double)(n - 1);
        } else {
            *J_out = 0.0;
        }
    }

    for (int i = 0; i < n; i++) {
        int eL = (i > 0) ? i - 1 : 0;
        int eR = (i < n - 1) ? i : n - 2;
        if (ef) ef[i] = 0.5 * (eedge[eL] + eedge[eR]);
        if (jn) jn[i] = 0.5 * (jne[eL] + jne[eR]);
        if (jp) jp[i] = 0.5 * (jpe[eL] + jpe[eR]);
        if (jt) jt[i] = 0.5 * ((jne[eL] + jpe[eL]) + (jne[eR] + jpe[eR]));
    }

    pvk__free(nbuf); pvk__free(pbuf); pvk__free(eedge);
    pvk__free(jne); pvk__free(jpe);
}

/* ─────────────────────────────────────────────────────────────────────
 * mesh 复用判断
 * ───────────────────────────────────────────────────────────────────── */
static int mesh_matches(const pvk_ctx* ctx, const pvk_device* dev) {
    if (!ctx->mesh.sig_valid || ctx->mesh.n_node < 3) return 0;
    if (ctx->mesh.sig_n_layers != dev->n_layers) return 0;
    if (ctx->mesh.sig_nodes != dev->nodes) return 0;
    if (fabs(ctx->mesh.sig_refine - dev->interface_refine) > 1e-12) return 0;
    double total = 0.0;
    for (int i = 0; i < dev->n_layers; i++) total += dev->layers[i].thick_nm;
    return fabs(total - ctx->mesh.sig_total_nm) < 1e-9;
}

/* ─────────────────────────────────────────────────────────────────────
 * solver.h exports
 * ───────────────────────────────────────────────────────────────────── */

PVK_API int pvk_set_solver_opts(pvk_ctx* ctx, const pvk_solver_opts* opts) {
    if (!ctx || !opts) return PVK_EINVAL;
    ctx->solver_opts = *opts;
    pvk__log(ctx, PVK_LOG_INFO, "pvk_set_solver_opts applied");
    return PVK_OK;
}

/* 内部：复制 device/optics/bias 到 ctx（避免 Python 侧 free 掉后悬空指针） */
static void pvk__cache_inputs(pvk_ctx* ctx,
                              const pvk_device* dev,
                              const pvk_optics_in* opt,
                              const pvk_bias* bias) {
    if (!ctx) return;

    pvk_device cached = *dev;
    cached.layers = NULL;
    int n = dev->n_layers;
    if (n > 0) {
        pvk_layer* arr = (pvk_layer*)pvk__malloc(sizeof(pvk_layer) * n);
        if (arr) {
            for (int i = 0; i < n; i++) {
                arr[i] = dev->layers[i];
                arr[i].name     = pvk__strdup(dev->layers[i].name);
                arr[i].material = pvk__strdup(dev->layers[i].material);
            }
            cached.layers = arr;
        }
    }
    pvk__release_cached_device(ctx);
    ctx->last_device = cached;

    /* wl_nm/flux 借用调用方的指针，不 free；nk_dir 要 strdup */
    pvk_optics_in oc = *opt;
    oc.nk_dir = pvk__strdup(opt->nk_dir);
    pvk__free((void*)ctx->last_optics.nk_dir);
    ctx->last_optics = oc;

    ctx->last_bias = *bias;
    ctx->inputs_valid = 1;
}

/* 把当前解写回 PSI/PHIN/PHIP 场，供下一步 continuation 当 warm start。 */
static void store_guess(pvk_ctx* ctx, const pvk_model* m, const double* u) {
    int n = m->n;
    double* psi  = ctx->state.fields[PVK_FIELD_PSI];
    double* phin = ctx->state.fields[PVK_FIELD_PHIN];
    double* phip = ctx->state.fields[PVK_FIELD_PHIP];
    if (!psi || !phin || !phip) return;
    for (int i = 0; i < n; i++) {
        psi[i]  = u[i] * m->Vt;
        phin[i] = m->U_ref + u[n + i] * m->Vt;
        phip[i] = m->U_ref + u[2*n + i] * m->Vt;
    }
    if (m->fr_node >= 0) ctx->fr_vj = m->fr_V;
}

/* 冷启动重试的递归深度（只为防无限递归；正常最多 1 层）。 */
static int g_retry_depth = 0;

/* 上一次 optics_compute 的输入是否与本次相同（device + optics）。
 * 只做逐字段比较；wl_nm/flux 只比指针（调用方在整个扫描里复用同一组
 * numpy 数组，而解引用 last_optics 里借用的指针可能已经悬空）。 */
static int same_optics_inputs(const pvk_ctx* ctx, const pvk_device* dev,
                              const pvk_optics_in* opt) {
    if (!ctx->inputs_valid || !ctx->optics_valid) return 0;
    const pvk_device* d0 = &ctx->last_device;
    if (d0->layers == NULL || d0->n_layers != dev->n_layers) return 0;
    if (d0->T_K != dev->T_K || d0->nodes != dev->nodes ||
        d0->interface_refine != dev->interface_refine) return 0;
    for (int i = 0; i < dev->n_layers; i++) {
        const pvk_layer* a = &d0->layers[i];
        const pvk_layer* b = &dev->layers[i];
        if (a->thick_nm != b->thick_nm || a->eps_r != b->eps_r ||
            a->Eg_eV != b->Eg_eV || a->chi_eV != b->chi_eV ||
            a->Nc_cm3 != b->Nc_cm3 || a->Nv_cm3 != b->Nv_cm3 ||
            a->mun_cm2Vs != b->mun_cm2Vs || a->mup_cm2Vs != b->mup_cm2Vs ||
            a->taun_s != b->taun_s || a->taup_s != b->taup_s ||
            a->Nd_cm3 != b->Nd_cm3 || a->Na_cm3 != b->Na_cm3 ||
            a->is_contact != b->is_contact || a->is_gen != b->is_gen ||
            a->b_rad_cm3_s != b->b_rad_cm3_s ||
            a->augn_cm6_s != b->augn_cm6_s ||
            a->augp_cm6_s != b->augp_cm6_s) return 0;
        /* material 决定 n,k 查表 */
        if ((a->material == NULL) != (b->material == NULL)) return 0;
        if (a->material && strcmp(a->material, b->material) != 0) return 0;
    }
    const pvk_optics_in* o0 = &ctx->last_optics;
    if (o0->n_wl != opt->n_wl ||
        o0->intensity_mW_cm2 != opt->intensity_mW_cm2 ||
        o0->bounces != opt->bounces ||
        o0->bandgap_mask != opt->bandgap_mask ||
        o0->coherent != opt->coherent || o0->atlas_ray != opt->atlas_ray)
        return 0;
    if (o0->wl_nm != opt->wl_nm || o0->flux != opt->flux) return 0;
    if ((o0->nk_dir == NULL) != (opt->nk_dir == NULL)) return 0;
    if (o0->nk_dir && strcmp(o0->nk_dir, opt->nk_dir) != 0) return 0;
    return 1;
}

static int solve_dc_core(pvk_ctx* ctx,
                          const pvk_device* dev,
                         const pvk_optics_in* opt,
                         const pvk_bias* bias,
                         pvk_solve_info* out_info) {
    if (!ctx || !dev || !opt || !bias || !out_info) return PVK_EINVAL;
    if (dev->n_layers <= 0 || dev->layers == NULL) return PVK_EINVAL;

    int optics_dirty = !same_optics_inputs(ctx, dev, opt);
    if (!mesh_matches(ctx, dev)) {
        int rc = pvk_build_mesh(ctx, dev);
        if (rc != PVK_OK) return rc;
        optics_dirty = 1;
    }
    pvk__cache_inputs(ctx, dev, opt, bias);

    /* ABI 10（B36）：逐节点光生率注入优先：跳过 optics，直接写 G_OPT。 */
    if (ctx->gen_prof_enable && ctx->gen_prof && ctx->gen_prof_n > 0) {
        int nn = ctx->mesh.n_node;
        if (ctx->gen_prof_n != nn) {
            pvk__set_error(ctx, PVK_EINVAL,
                           "gen_profile: n=%d != mesh n_node=%d",
                           ctx->gen_prof_n, nn);
            return PVK_EINVAL;
        }
        if (!ctx->state.fields[PVK_FIELD_G_OPT]) {
            int rc = pvk__ensure_field_buf(ctx, PVK_FIELD_G_OPT);
            if (rc != PVK_OK) return rc;
        }
        memcpy(ctx->state.fields[PVK_FIELD_G_OPT], ctx->gen_prof,
               sizeof(double) * (size_t)nn);
        ctx->optics_valid = 1;
    } else if (ctx->organic_gen_enable && ctx->organic_gen_n > 0) {
        int nn = ctx->mesh.n_node;
        if (!ctx->state.fields[PVK_FIELD_G_OPT]) {
            int rc = pvk__ensure_field_buf(ctx, PVK_FIELD_G_OPT);
            if (rc != PVK_OK) return rc;
        }
        double* g = ctx->state.fields[PVK_FIELD_G_OPT];
        memset(g, 0, sizeof(double) * (size_t)nn);
        for (int k = 0; k < ctx->organic_gen_n; k++) {
            int layer = ctx->organic_gen[k].layer;
            double Gv = ctx->organic_gen[k].G_cm3s;
            for (int i = 0; i < nn; i++) {
                int li = ctx->mesh.node_layer ? ctx->mesh.node_layer[i] : 0;
                if (li < 0 || li >= dev->n_layers) continue;
                if (layer == li ||
                    (layer == -1 && !dev->layers[li].is_contact))
                    g[i] = Gv;
            }
        }
        ctx->optics_valid = 1;
    } else if (opt->n_wl > 0 && opt->wl_nm && opt->flux) {
        if (optics_dirty) {
            int rc = pvk_optics_compute(ctx, dev, opt, NULL, NULL);
            if (rc != PVK_OK) return rc;
        }
        ctx->optics_valid = 1;
    } else {
        double* g = ctx->state.fields[PVK_FIELD_G_OPT];
        if (g) memset(g, 0, sizeof(double) * ctx->mesh.n_node);
        ctx->optics_valid = 1;
    }

    int n = ctx->mesh.n_node;
    double V_app = bias->anode_V - bias->cathode_V;
    /* 分支跳变防护用的"上一点"电流（要在本次求解改写 last_J 之前取） */
    int    had_prev = ctx->have_solution;
    double J_prev   = ctx->last_J;
    double V_prev0  = ctx->last_V_applied;

    double* u = (double*)pvk__malloc(sizeof(double) * 3 * n);
    if (!u) return PVK_EMEM;

    /* 上一次收敛解的快照：本次若不收敛，用它恢复场量，
     * 避免把失败解留给下一个偏压点当 warm start。 */
    double* snap = NULL;
    if (ctx->have_solution) {
        const double* a = ctx->state.fields[PVK_FIELD_PSI];
        const double* b = ctx->state.fields[PVK_FIELD_PHIN];
        const double* c = ctx->state.fields[PVK_FIELD_PHIP];
        if (a && b && c) {
            snap = (double*)pvk__malloc(sizeof(double) * 3 * n);
            if (snap) {
                memcpy(snap,     a, sizeof(double) * n);
                memcpy(snap + n, b, sizeof(double) * n);
                memcpy(snap + 2*n, c, sizeof(double) * n);
            }
        }
    }

    pvk_model m;
    memset(&m, 0, sizeof(m));

    /* 冷启动：依次在几个小正偏压下试，第一个收敛的作为起点，再从它
     * continuation 到目标偏压。
     *
     * 初值来自 equilibrium_guess（沿带边+掺杂 homotopy 解出的平衡态 ψ，
     * φn=φp=0），这个初值本身已经满足 Poisson，正常器件直接解就收敛。
     * 直接解失败时按顺序退：
     *  1) τ homotopy：SRH 寿命 ×1e5 → ×1，先把少子堆到高注入；
     *  2) 产生率 homotopy：亮态光强 0.01→1 爬坡；暗态用吸收层里的
     *     合成产生率 1e20 cm⁻³s⁻¹ 按十进位压到 0。
     * 每一步都先解完整双载流子方程，不收敛才用 φ_min=φ_maj 兜底。 */
    if (!ctx->have_solution) {
        static const double seeds[] = {0.15, 0.25, 0.35, 0.10, 0.05};
        static const double ramp[]  = {1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2,
                                       0.05, 0.15, 0.35, 0.6, 0.85, 1.0};
        static const double daux[]  = {1.0, 0.3, 0.1, 0.03, 0.01, 3e-3, 1e-3,
                                       3e-4, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-10,
                                       1e-12, 0.0};
        const int nseed = (int)(sizeof(seeds) / sizeof(seeds[0]));
        const int nramp = (int)(sizeof(ramp) / sizeof(ramp[0]));
        const int ndaux = (int)(sizeof(daux) / sizeof(daux[0]));
        int seeded = 0;

        /* 种子按与目标偏压的距离排序：先试离目标最近的。
         * 否则 0 V 目标会从 0.15 V 种子一路往下爬（801 节点上这一串失败
         * 尝试约 4400 次 Newton、6.7 s，占整条 J-V 的一半）。种子集合
         * 不变，只是顺序变了；某个种子失败仍会落到其余种子。 */
        double srt[sizeof(seeds) / sizeof(seeds[0])];
        for (int i2 = 0; i2 < nseed; i2++) srt[i2] = seeds[i2];
        for (int a = 1; a < nseed; a++) {
            double key = srt[a];
            int b = a - 1;
            while (b >= 0 && fabs(srt[b] - V_app) > fabs(key - V_app)) {
                srt[b + 1] = srt[b];
                b--;
            }
            srt[b + 1] = key;
        }

        int dark = 1;
        for (int i = 0; i < n; i++) if (ctx->state.fields[PVK_FIELD_G_OPT] &&
                                       ctx->state.fields[PVK_FIELD_G_OPT][i] > 0.0) dark = 0;

        for (int si = 0; si < nseed && !seeded; si++) {
            double V_seed = srt[si];

            for (int md = 0; md < 2 && !seeded; md++) {
                model_free(&m);
                memset(&m, 0, sizeof(m));
                if (model_init(ctx, dev, &m, V_seed, md, 1.0) != PVK_OK) break;

                initial_guess(ctx, dev, &m, u, 0);

                const double* gr = ctx->state.fields[PVK_FIELD_G_OPT];
                double* ubak = (double*)pvk__malloc(sizeof(double) * 3 * n);
                if (!ubak) break;
                memcpy(ubak, u, sizeof(double) * 3 * n);

                pvk_solve_info rinfo;
                int ok;

                /* 1) 直接用真实产生率解一次（暗态就是 G≡0）。初值来自
                 *    平衡态 homotopy，正常器件这一步就收敛。 */
                for (int i = 0; i < n; i++) m.G[i] = gr ? gr[i] : 0.0;
                memset(&rinfo, 0, sizeof(rinfo));
                rinfo.n = n;
                solve_newton(&m, u, &ctx->solver_opts, &rinfo);
                ok = rinfo.converged;
                if (!ok && rinfo.residual < 1e-3) ok = 1;
                if (getenv("PVK_DEBUG"))
                    fprintf(stderr, "[pvk] seed V=%.2f direct mode=%d conv=%d it=%d r=%.2e\n",
                            V_seed, md, rinfo.converged, rinfo.iterations, rinfo.residual);

                /* 1b) trap charge homotopy：强陷阱直接解会把 Poisson 推入
                 *     极端势垒。先解无 trap 态，再按 Nt×1e-3…1 逐步加回
                 *     陷阱电荷/复合，每一步用上一步解暖启动。 */
                if (!ok && m.trap_charge) {
                    memcpy(u, ubak, sizeof(double) * 3 * n);
                    double* tnt = (double*)pvk__malloc(sizeof(double) * n);
                    if (tnt) {
                        memcpy(tnt, m.trap_Nt, sizeof(double) * n);
                        m.trap_charge = 0;
                        memset(&rinfo, 0, sizeof(rinfo));
                        rinfo.n = n;
                        solve_newton(&m, u, &ctx->solver_opts, &rinfo);
                        ok = rinfo.converged;
                        if (!ok && rinfo.residual < 1e-3) ok = 1;
                        if (ok) {
                            m.trap_charge = 1;
                            static const double trscale[] = {
                                1e-8, 1e-7, 1e-6, 1e-5, 1e-4,
                                1e-3, 1e-2, 0.03, 0.1, 0.3, 1.0};
                            const int ntr = (int)(sizeof(trscale)
                                                  / sizeof(trscale[0]));
                            for (int k = 0; k < ntr; k++) {
                                for (int i = 0; i < n; i++)
                                    m.trap_Nt[i] = tnt[i] * trscale[k];
                                memset(&rinfo, 0, sizeof(rinfo));
                                rinfo.n = n;
                                solve_newton(&m, u, &ctx->solver_opts,
                                             &rinfo);
                                ok = rinfo.converged;
                                if (!ok && rinfo.residual < 1e-3) ok = 1;
                                if (getenv("PVK_DEBUG"))
                                    fprintf(stderr,
                                            "[pvk] seed V=%.2f trap*%.0e mode=%d conv=%d it=%d r=%.2e\n",
                                            V_seed, trscale[k], md,
                                            rinfo.converged,
                                            rinfo.iterations,
                                            rinfo.residual);
                                if (!ok) break;
                            }
                        }
                        m.trap_charge = 1;
                        memcpy(m.trap_Nt, tnt, sizeof(double) * n);
                        pvk__free(tnt);
                    }
                    if (!ok) memcpy(u, ubak, sizeof(double) * 3 * n);
                }

                /* 2) τ homotopy：把 SRH 寿命放大 1e5 倍（复合几乎关闭），
                 *    少子可以从平衡态的 ni 直接堆到高注入水平，再按十进位
                 *    压回真实寿命，每一步用上一步的解做初值。
                 *    亮态直接解失败的根因就是少子停在 1e-29 量级、Newton
                 *    一步要跨几十个数量级；先关掉复合比光强爬坡更对症。 */
                if (!ok) {
                    memcpy(u, ubak, sizeof(double) * 3 * n);
                    static const double tscale[] = {1e5, 1e4, 1e3, 1e2, 10.0, 1.0};
                    const int nts = (int)(sizeof(tscale) / sizeof(tscale[0]));
                    double* tn = (double*)pvk__malloc(sizeof(double) * n);
                    double* tp = (double*)pvk__malloc(sizeof(double) * n);
                    if (tn && tp) {
                        memcpy(tn, m.taun, sizeof(double) * n);
                        memcpy(tp, m.taup, sizeof(double) * n);
                        for (int k = 0; k < nts; k++) {
                            for (int i = 0; i < n; i++) {
                                m.taun[i] = tn[i] * tscale[k];
                                m.taup[i] = tp[i] * tscale[k];
                            }
                            memset(&rinfo, 0, sizeof(rinfo));
                            rinfo.n = n;
                            solve_newton(&m, u, &ctx->solver_opts, &rinfo);
                            ok = rinfo.converged;
                            if (!ok && rinfo.residual < 1e-3) ok = 1;
                            if (getenv("PVK_DEBUG"))
                                fprintf(stderr,
                                        "[pvk] seed V=%.2f tau*%.0e mode=%d conv=%d it=%d r=%.2e\n",
                                        V_seed, tscale[k], md, rinfo.converged,
                                        rinfo.iterations, rinfo.residual);
                            if (!ok) break;
                        }
                        for (int i = 0; i < n; i++) {
                            m.taun[i] = tn[i];
                            m.taup[i] = tp[i];
                        }
                    }
                    pvk__free(tn);
                    pvk__free(tp);
                    if (!ok) memcpy(u, ubak, sizeof(double) * 3 * n);
                }

                /* 3) 产生率 homotopy 兜底。暗态没有光可爬坡，改用吸收层里的
                 *    合成产生率 1e20 逐十倍压到 0。 */
                if (!ok) {
                    memcpy(u, ubak, sizeof(double) * 3 * n);
                    double* gs = (double*)pvk__malloc(sizeof(double) * n);
                    if (!gs) { pvk__free(ubak); break; }
                    if (dark) {
                        int ia = 0;
                        for (int i = 1; i < n; i++)
                            if (m.Eg[i] < m.Eg[ia]) ia = i;
                        int la = m.node_layer[ia];
                        for (int i = 0; i < n; i++)
                            gs[i] = (m.node_layer[i] == la) ? 1e20 : 0.0;
                    } else {
                        for (int i = 0; i < n; i++) gs[i] = gr ? gr[i] : 0.0;
                    }
                    for (int k = 0; k < (dark ? ndaux : nramp); k++) {
                        for (int i = 0; i < n; i++)
                            m.G[i] = gs[i] * (dark ? daux[k] : ramp[k]);
                        memset(&rinfo, 0, sizeof(rinfo));
                        rinfo.n = n;
                        solve_newton(&m, u, &ctx->solver_opts, &rinfo);
                        ok = rinfo.converged;
                        if (getenv("PVK_DEBUG"))
                            fprintf(stderr, "[pvk] seed V=%.2f G*%.3f mode=%d conv=%d it=%d r=%.2e\n",
                                    V_seed, dark ? daux[k] : ramp[k], md, rinfo.converged,
                                    rinfo.iterations, rinfo.residual);
                        if (!ok) {
                            /* 残差已经很小但再压不动：作为 seed 足够 */
                            if (rinfo.residual < 1e-3) ok = 1;
                            break;
                        }
                    }
                    pvk__free(gs);
                    /* 恢复真实产生率（暗态下是 0，不能把合成 1e20 留下） */
                    for (int i = 0; i < n; i++) m.G[i] = gr ? gr[i] : 0.0;
                }
                pvk__free(ubak);

                if (ok) {
                    store_guess(ctx, &m, u);
                    ctx->have_solution = 1;
                    ctx->last_V_applied = V_seed;
                    ctx->last_J = 0.0;
                    seeded = 1;
                }
            }
        }

        model_free(&m);
        memset(&m, 0, sizeof(m));
    }

    int warm0 = ctx->have_solution;

    double V_prev = ctx->last_V_applied;

    pvk_solve_info info;
    memset(&info, 0, sizeof(info));
    info.n = n;
    info.v_applied = V_app;

    /* 自适应电压 continuation：从当前电压按步长走向目标，失败就把步长
     * 减半重试，成功后逐步放大（上限 0.25 V）。这样单点直接跳到 1.8 V
     * 也能走稳，而正常 0.05 V 扫描时只会走一步。 */
    double V_cur = V_prev;
    double step  = (V_app >= V_cur) ? 0.2 : -0.2;
    int done = 0;
    pvk_solve_info sub;
    memset(&sub, 0, sizeof(sub));
    sub.n = n;
    sub.v_applied = V_app;

    for (int attempt = 1; attempt <= 400 && !done; attempt++) {
        double Vk;
        if (fabs(V_app - V_cur) < 1e-9) {
            Vk = V_app;
        } else {
            Vk = V_cur + step;
            /* 不越过目标 */
            if ((V_app - Vk) * step <= 0.0) Vk = V_app;
            if (fabs(Vk - V_cur) < 1e-12) Vk = V_app;
        }

        /* 每个偏压点都先解完整双载流子方程；只有它不收敛时才退到
         * φ_min=φ_maj 的兜底（深耗尽区少数载流子掉到 1e-30 以下，
         * 那几行在数值上已经是 0=0）。不因为上一个点用了兜底就一直用。 */
        int good = 0;

        for (int md = 0; md < 2 && !good; md++) {

            model_free(&m);
            memset(&m, 0, sizeof(m));
            int rc2 = model_init(ctx, dev, &m, Vk, md, 1.0);
            if (rc2 != PVK_OK) {
                model_free(&m);
                pvk__free(u);
                pvk__free(snap);
                return rc2;
            }

            initial_guess(ctx, dev, &m, u, (attempt == 1 && md == 0) ? warm0 : 1);

            /* 接触层掩码刚收缩过：被释放的节点是从相邻自由节点重新起算的，
             * 初值离真解较远，这一个偏压点需要更多 Newton 步（实测 80 步
             * 不够、150 步左右收敛）。只对这类点放宽预算，正常点不受影响。 */
            pvk_solver_opts opts = ctx->solver_opts;
            if (m.cpl_released > 0 && opts.max_iter > 0) opts.max_iter *= 3;

            pvk_solve_info trial;
            memset(&trial, 0, sizeof(trial));
            trial.n = n;
            solve_newton(&m, u, &opts, &trial);

            int ok = trial.converged;
            if (ok) {
                for (int i = 0; i < 3 * n; i++) {
                    if (!isfinite(u[i])) { ok = 0; break; }
                }
            }
            if (ok) {
                sub = trial;
                sub.n = n;
                sub.v_applied = V_app;
                good = 1;
                if (getenv("PVK_DEBUG"))
                    fprintf(stderr, "[pvk] V=%.3f mode=%d ok it=%d r=%.2e\n",
                            Vk, md, trial.iterations, trial.residual);
            }
        }

        if (!good) {
            /* 折半步长只有折到"目标真的变了"才有意义：
             *   0.01 V 的扫描从 1.35 走向 1.36 时，step 0.2..0.0125 都会
             *   被夹到同一个 1.36 V，重跑只是同一个 Newton（实测 rn 轨迹
             *   逐位相同）；折到 0.00625 才出现中间点 1.35625 V，是有用
             *   的一步。这里一次折到出现新目标为止，省掉中间的重复。 */
            double gap = fabs(V_app - V_cur);
            double next = step;
            int moved = 0;
            for (int t = 0; t < 12; t++) {
                next *= 0.5;
                if (fabs(next) < 0.005) break;
                double Vnext;
                if (gap < 1e-9) {
                    Vnext = V_app;
                } else {
                    Vnext = V_cur + next;
                    if ((V_app - Vnext) * next <= 0.0) Vnext = V_app;
                    if (fabs(Vnext - V_cur) < 1e-12) Vnext = V_app;
                }
                if (fabs(Vnext - Vk) >= 1e-12) { moved = 1; break; }
            }
            if (!moved) break;
            step = next;
            continue;
        }

        V_cur = Vk;
        if (fabs(V_app - Vk) < 1e-9) {
            done = 1;
        } else {
            store_guess(ctx, &m, u);
            ctx->have_solution = 1;
            ctx->last_V_applied = Vk;
            /* 逐步放大步长，但不超过 0.25 V */
            if (fabs(step) < 0.25) {
                step *= 1.5;
                if (fabs(step) > 0.25) step = (step > 0 ? 0.25 : -0.25);
            }
        }
    }

    info = sub;
    info.n = n;
    info.v_applied = V_app;
    if (!done) info.converged = 0;

    /* 延续失败：目标点改为冷启动重解一次。高偏压（>Voc）时热启动解可能
     * 落在另一条解支上，步长减半救不回来；而冷启动沿 V=0.15→… 的种子
     * 路径能解到同一个物理解（800 nm 卡 1.30 V：热启动 line search 失败
     * rn~1e12，冷启动 J=+22.8 mA/cm² 与旧版一致）。 */
    int from_retry = 0;
    if (!info.converged && ctx->have_solution && g_retry_depth == 0) {
        g_retry_depth++;
        ctx->have_solution = 0;
        pvk_solve_info r2;
        memset(&r2, 0, sizeof(r2));
        r2.n = n;
        if (solve_dc_core(ctx, dev, opt, bias, &r2) == PVK_OK && r2.converged) {
            info = r2;
            info.v_applied = V_app;
            from_retry = 1;
            done = 1;
        }
        if (getenv("PVK_DEBUG"))
            fprintf(stderr, "[pvk] cold retry V=%.3f -> conv=%d it=%d r=%.2e\n",
                    V_app, r2.converged, r2.iterations, r2.residual);
        g_retry_depth--;
    }

    /* 失败点救援（opt-in，默认关闭）：J≈0 拐点处 J-V 曲率极大且存在
     * 多支，正向 warm-start 的 Newton 会在 4–6 步后步长停滞
     * （rel≈5e-2），但物理解连续存在（从高偏压侧反走可与低支在
     * 1.12 V 衔接）。救援用「欧姆接触高偏压锚点 + 目标接触两次
     * 重试」：锚点改变初值/接触层掩码路径，切回目标 contact_mode 后
     * 第一次重试（冷启动）更新掩码并留下 seed 暖启动状态，第二次接到
     * 与两侧衔接的连续支。最终解在目标 contact_mode 下收敛
     * （rel<1e-3、两端电流一致）。 */
    if (!info.converged && ctx->rescue_enable && ctx->rescue_depth == 0 &&
        ctx->contact_mode == 0) {
        static const double anch_dv[] = {0.04, 0.02, 0.06, 0.08};
        const int nanch = (int)(sizeof(anch_dv) / sizeof(anch_dv[0]));
        int saved_have = had_prev;
        double saved_V = ctx->last_V_applied;
        double saved_J = ctx->last_J;
        int rescued = 0;
        ctx->rescue_depth++;
        for (int a = 0; a < nanch && !rescued; a++) {
            pvk_bias b_hi = *bias;
            b_hi.anode_V = bias->anode_V + anch_dv[a];
            ctx->contact_mode = 1;      /* 与 pvk_set_contact_mode 同语义 */
            ctx->have_solution = 0;
            pvk_solve_info hi;
            memset(&hi, 0, sizeof(hi));
            hi.n = n;
            int rc = solve_dc_core(ctx, dev, opt, &b_hi, &hi);
            ctx->contact_mode = 0;
            ctx->have_solution = 0;     /* 目标接触第一次重试走冷启动 */
            if (rc == PVK_OK && hi.converged) {
                /* 只在切回目标接触模式时清一次 warm-start（与
                 * pvk_set_contact_mode 同语义）。后续重试保留第一次
                 * 冷启动失败后内核留下的 seed/平衡态暖启动状态——
                 * 第二次能落到中间支解正是靠这个状态。 */
                for (int t = 0; t < 2 && !rescued; t++) {
                    pvk_solve_info rt;
                    memset(&rt, 0, sizeof(rt));
                    rt.n = n;
                    rc = solve_dc_core(ctx, dev, opt, bias, &rt);
                    if (rc == PVK_OK && rt.converged) {
                        info = rt;
                        info.v_applied = V_app;
                        from_retry = 1;
                        done = 1;
                        rescued = 1;
                    }
                }
            }
            if (!rescued) {
                ctx->have_solution = saved_have;
                ctx->last_V_applied = saved_V;
                ctx->last_J = saved_J;
            }
        }
        ctx->rescue_depth--;
        if (!rescued) {
            ctx->contact_mode = 0;
            ctx->have_solution = saved_have;
            ctx->last_V_applied = saved_V;
            ctx->last_J = saved_J;
        }
    }

    double J = 0.0;
    if (info.converged && from_retry) {
        J = ctx->last_J;          /* 内层已写好 fields 与 last_J */
    } else if (info.converged) {
        fill_fields(ctx, &m, u, &J);
        /* 分支跳变防护：隐式接触层让方程有多条解支（例如吸收层被整层
         * 钉扎、电流几乎为零的"死"解）。继续法从正确解支出发时，若某一步
         * Newton 跑到另一条支上，终端电流会在 0.02 V 内反向并跳变几个
         * Jsc —— Cs2AgBiBr6 复刻卡 1.28→1.30 V 就从 -16 跳到 +22 mA/cm²
         * 并被宽松判据当成收敛。正常 J-V 在 Voc 附近也会反号，但 |ΔJ|
         * 只有几 mA，所以阈值保守地取 10 mA/cm²。但 Voc 附近是指数段，
         * 20 mV 内 |J| 就能涨好几倍（1.28→1.30 实测 -3.06→+22.8），
         * 所以只有 |J| 缩到前一点的 20% 以下（死解特征）才判为跳支。 */
        int branch_jump = (m.fr_node < 0) && had_prev && fabs(V_app - V_prev0) < 0.1 &&
                          isfinite(J_prev) && fabs(J_prev) > 1.0 &&
                          J * J_prev < 0.0 &&
                          fabs(J) < 0.2 * fabs(J_prev) &&
                          fabs(J - J_prev) > 10.0;   /* mA/cm²：只拦大幅跳变 */
        if (!isfinite(J) || fabs(J) > 1e5 || branch_jump) {
            /* 解出来的电流不物理（发散状态但残差判据被绕过），按失败处理 */
            if (branch_jump && getenv("PVK_DEBUG"))
                fprintf(stderr, "[pvk] branch jump at V=%.3f: J %.4g -> %.4g\n",
                        V_app, J_prev, J);
            info.converged = 0;
            J = NAN;
        } else {
            if (m.fr_node >= 0) ctx->fr_vj = m.fr_V;
            if (m.fr_node >= 0 && getenv("PVK_DEBUG"))
                fprintf(stderr, "[pvk] fr accept V_app=%.4f Vj=%.6f J=%.4f\n",
                        V_app, m.fr_V, J);
            ctx->have_solution = 1;
            ctx->last_V_applied = V_app;
            ctx->last_J = J;
        }
    }
    if (!info.converged && snap) {
        /* 回滚到上一次收敛解，并沿用它的电流 */
        memcpy(ctx->state.fields[PVK_FIELD_PSI],  snap,     sizeof(double) * n);
        memcpy(ctx->state.fields[PVK_FIELD_PHIN], snap + n, sizeof(double) * n);
        memcpy(ctx->state.fields[PVK_FIELD_PHIP], snap + 2*n, sizeof(double) * n);
        J = ctx->last_J;
    } else if (!info.converged) {
        /* 没有任何可用解：写回平衡态（数值有界），电流报 NaN，
         * 绝不要把发散状态的 1e40 量级 dump 出去。 */
        equilibrium_guess(ctx, dev, &m, u, &ctx->solver_opts);
        fill_fields(ctx, &m, u, &J);
        J = NAN;
    }

    info.J_total_mA_cm2 = J;

    *out_info = info;

    model_free(&m);
    pvk__free(u);
    pvk__free(snap);

    if (info.converged) {
        char msg[160];
        snprintf(msg, sizeof(msg),
                 "pvk_solve_dc: converged, J(mA/cm2)=%.4g, iters=%d",
                 info.J_total_mA_cm2, info.iterations);
        pvk__log(ctx, PVK_LOG_INFO, msg);
    } else {
        pvk__set_error(ctx, PVK_ECONV,
                       "Newton not converged: V=%.4f, residual=%.3g, iters=%d",
                       V_app, info.residual, info.iterations);
    }
    return PVK_OK;
}

/* ─────────────────────────────────────────────────────────────────────
 * ABI 10（B36-C2）：内部浮动电极的外层标量 V_j 迭代
 *
 * 固定 V_j 时，界面两侧节点（fr_node / fr_node+1）全部按 Dirichlet 钉死
 * （ψ=各层电中性值随 Vj 平移、φn=φp=Vj），两子电池在界面处完全解耦，
 * 内层直接走标准 3n 带状 Newton（无增广未知量、无 Schur 抵消）。
 * 外层调 V_j 使终端电流差 f(V_j)=J_cathode(V_j)−J_anode(V_j)=0，等价于
 * 界面净流入为 0（=Atlas com 电极 resist=1e16 浮动、零外部电流）。
 * 求解器：先从 warm 点（或 0）单边扩步找变号 bracket，再割线+二分保护。
 * ───────────────────────────────────────────────────────────────────── */
typedef struct {
    double vj, f, jl, jr;
    pvk_solve_info info;
} fr_pt;

static int fr_eval_vj(pvk_ctx* ctx, const pvk_device* dev,
                      const pvk_optics_in* opt, const pvk_bias* bias,
                      double vj_target, fr_pt* out, double vstep) {
    const double V_app = bias->anode_V - bias->cathode_V;
    const int n = ctx->mesh.n_node;
    double last_good = ctx->have_solution ? ctx->fr_vj : vj_target;
    double vj_cur = ctx->have_solution ? ctx->fr_vj : vj_target;
    double dv = vj_target - vj_cur;
    int nst = 1;
    if (ctx->have_solution && vstep > 0.0 && fabs(dv) > vstep) {
        double ad = fabs(dv);
        nst = (int)(ad / vstep);
        if ((double)nst * vstep < ad) nst++;
        if (nst > 40) nst = 40;
    }
    pvk_solve_info info;
    memset(&info, 0, sizeof(info));
    for (int k = 1; k <= nst; k++) {
        double vk = vj_cur + dv * (double)k / (double)nst;
        if (k == nst) vk = vj_target;
        ctx->fr_vj = vk;
        memset(&info, 0, sizeof(info));
        info.n = n;
        int rc = solve_dc_core(ctx, dev, opt, bias, &info);
        if (rc != PVK_OK || !info.converged) {
            ctx->fr_vj = last_good;
            return 0;
        }
        if (ctx->have_solution) last_good = vk;
    }

    /* 终端电流（与 fill_fields 同式，用当前收敛场量重建 u） */
    double jl = 0.0, jr = 0.0;
    {
        pvk_model m;
        memset(&m, 0, sizeof(m));
        if (model_init(ctx, dev, &m, V_app, 0, 1.0) != PVK_OK) {
            model_free(&m);
            return 0;
        }
        double* u = (double*)pvk__malloc(sizeof(double) * 3 * (size_t)n);
        if (!u) {
            model_free(&m);
            return 0;
        }
        /* 暖启动读回 PSI/PHIN/PHIP，并重建接触层掩码（cpl，终端电流
         * 定位依赖它；mark_contact_layer 只需 u 的平衡态密度）。 */
        initial_guess(ctx, dev, &m, u, 1);
        int ok = terminal_currents(&m, u, &jl, &jr);
        pvk__free(u);
        model_free(&m);
        if (!ok) return 0;
    }
    out->vj = vj_target;
    out->jl = jl;
    out->jr = jr;
    out->f = jl - jr;
    out->info = info;
    return 1;
}

static int fr_outer_solve(pvk_ctx* ctx, const pvk_device* dev,
                          const pvk_optics_in* opt, const pvk_bias* bias,
                          pvk_solve_info* out_info) {
    const double V_app = bias->anode_V - bias->cathode_V;
    const double VS = 0.25;          /* 内层单步最大 ΔVj (V) */
    const double F_ABS = 0.005;      /* 电流平衡绝对容差 (mA/cm²) */
    const double F_REL = 1e-3;
    fr_pt p0, p1, pv;
    memset(&p0, 0, sizeof(p0));
    memset(&p1, 0, sizeof(p1));
    memset(&pv, 0, sizeof(pv));

    double v0 = ctx->have_solution ? ctx->fr_vj : 0.0;
    if (!fr_eval_vj(ctx, dev, opt, bias, v0, &p0, VS)) {
        if (ctx->have_solution && fabs(v0) > 1e-9) {
            ctx->have_solution = 0;
            v0 = 0.0;
            if (!fr_eval_vj(ctx, dev, opt, bias, v0, &p0, 0.0)) goto fail;
        } else goto fail;
    }
    double ftol = fmax(F_ABS, F_REL * fmax(fabs(p0.jl), fabs(p0.jr)));
    if (getenv("PVK_DEBUG"))
        fprintf(stderr, "[pvk] fr outer V=%.4f init vj=%.5f Jc=%.5f Ja=%.5f f=%.5f\n",
                V_app, p0.vj, p0.jl, p0.jr, p0.f);
    if (fabs(p0.f) <= ftol) { pv = p0; goto final; }

    /* 方向探测：f(Vj) 的单调方向事先未知（本栈 Jc 随 Vj 增而减、Ja 随
     * Vj 增而增，f 递减）。先在 v0±h 各探一步：有变号直接用；否则沿
     * |f| 减小的一侧扩步找变号点。 */
    int have_b = 0;
    {
        double h = 0.1;
        double cand[2] = { p0.vj + h, p0.vj - h };
        fr_pt best = p0;
        for (int q = 0; q < 2 && !have_b; q++) {
            if (fabs(cand[q]) > 2.0) continue;
            fr_pt pt;
            if (!fr_eval_vj(ctx, dev, opt, bias, cand[q], &pt, VS)) continue;
            if (getenv("PVK_DEBUG"))
                fprintf(stderr, "[pvk] fr outer  try vj=%.5f Jc=%.5f Ja=%.5f f=%.5f\n",
                        pt.vj, pt.jl, pt.jr, pt.f);
            if (pt.f == 0.0 || ((pt.f < 0.0) != (p0.f < 0.0))) {
                p1 = pt; have_b = 1; break;
            }
            if (fabs(pt.f) < fabs(best.f)) best = pt;
        }
        if (!have_b) {
            int dir = (best.vj >= p0.vj) ? +1 : -1;
            fr_pt anchor = best;
            h = 0.2;
            for (int k = 0; k < 12 && !have_b; k++) {
                double v1 = anchor.vj + dir * h;
                if (fabs(v1) > 2.0) break;
                fr_pt pt;
                if (fr_eval_vj(ctx, dev, opt, bias, v1, &pt, VS)) {
                    if (getenv("PVK_DEBUG"))
                        fprintf(stderr, "[pvk] fr outer  try vj=%.5f Jc=%.5f Ja=%.5f f=%.5f\n",
                                pt.vj, pt.jl, pt.jr, pt.f);
                    if (pt.f == 0.0 || ((pt.f < 0.0) != (anchor.f < 0.0))) {
                        p0 = anchor; p1 = pt; have_b = 1; break;
                    }
                    if (fabs(pt.f) < fabs(anchor.f)) anchor = pt;
                }
                h *= 1.5;
            }
        }
    }
    if (!have_b) goto fail;

    {
        fr_pt a = p0, b = p1;
        if (a.vj > b.vj) { fr_pt t = a; a = b; b = t; }
        for (int it = 0; it < 30; it++) {
            ftol = fmax(F_ABS, F_REL * fmax(fabs(a.jl), fabs(a.jr)));
            if (fabs(a.f) <= ftol) { pv = a; break; }
            if (fabs(b.f) <= ftol) { pv = b; break; }
            if (fabs(b.vj - a.vj) < 2e-4) {
                pv = (fabs(a.f) <= fabs(b.f)) ? a : b;
                break;
            }
            double v = a.vj + (b.vj - a.vj) * a.f / (a.f - b.f);
            double lo = a.vj + 0.05 * (b.vj - a.vj);
            double hi = b.vj - 0.05 * (b.vj - a.vj);
            if (!isfinite(v) || v < lo || v > hi) v = 0.5 * (a.vj + b.vj);
            fr_pt pv2;
            if (!fr_eval_vj(ctx, dev, opt, bias, v, &pv2, VS)) {
                v = 0.5 * (a.vj + b.vj);
                if (!fr_eval_vj(ctx, dev, opt, bias, v, &pv2, VS)) goto fail;
            }
            if (getenv("PVK_DEBUG"))
                fprintf(stderr, "[pvk] fr outer  it=%d vj=%.5f Jc=%.5f Ja=%.5f f=%.5f\n",
                        it, pv2.vj, pv2.jl, pv2.jr, pv2.f);
            if ((pv2.f < 0.0) == (a.f < 0.0)) a = pv2; else b = pv2;
            if (it == 29) pv = (fabs(a.f) <= fabs(b.f)) ? a : b;
        }
    }

final:
    /* 保证 ctx 里的场量/状态就是最终 Vj* 的解（最后评估点可能不是 pv） */
    if (!ctx->have_solution || fabs(ctx->fr_vj - pv.vj) > 1e-12) {
        fr_pt pf;
        if (!fr_eval_vj(ctx, dev, opt, bias, pv.vj, &pf, 0.0)) goto fail;
        pv = pf;
    }
    memset(out_info, 0, sizeof(*out_info));
    *out_info = pv.info;
    out_info->n = ctx->mesh.n_node;
    out_info->v_applied = V_app;
    out_info->converged = 1;
    out_info->J_total_mA_cm2 = 0.5 * (pv.jl + pv.jr);
    if (getenv("PVK_DEBUG"))
        fprintf(stderr, "[pvk] fr outer done V=%.4f vj*=%.5f Jc=%.5f Ja=%.5f\n",
                V_app, pv.vj, pv.jl, pv.jr);
    return PVK_OK;

fail:
    memset(out_info, 0, sizeof(*out_info));
    out_info->n = ctx->mesh.n_node;
    out_info->v_applied = V_app;
    out_info->converged = 0;
    out_info->J_total_mA_cm2 = NAN;
    pvk__set_error(ctx, PVK_ECONV,
                   "fr outer Vj iteration failed: V=%.4f", V_app);
    return PVK_OK;
}

PVK_API int pvk_solve_dc(pvk_ctx* ctx,
                         const pvk_device* dev,
                         const pvk_optics_in* opt,
                         const pvk_bias* bias,
                         pvk_solve_info* out_info) {
    if (!ctx || !dev || !opt || !bias || !out_info) return PVK_EINVAL;
    if (dev->n_layers <= 0 || dev->layers == NULL) return PVK_EINVAL;
    if (ctx->fr_enable)
        return fr_outer_solve(ctx, dev, opt, bias, out_info);
    return solve_dc_core(ctx, dev, opt, bias, out_info);
}

PVK_API int pvk_sweep_dc(pvk_ctx* ctx,
                         const pvk_device* dev,
                         const pvk_optics_in* opt,
                         const pvk_bias* bias,
                         double v_start,
                         double v_stop,
                         int    n_points,
                         pvk_point_cb cb,
                         void* cb_user,
                         pvk_solve_info* out_infos_out) {
    if (!ctx || !dev || !opt || !bias || n_points < 1) return PVK_EINVAL;
    if (n_points > 1 && v_start > v_stop) return PVK_EINVAL;

    for (int k = 0; k < n_points; k++) {
        double frac = (n_points == 1) ? 0.0 : (double)k / (double)(n_points - 1);
        double v_applied = v_start + frac * (v_stop - v_start);

        /* 扫描的是阳极（x=L，p 侧），阴极电位保持不变 */
        pvk_bias b = *bias;
        b.anode_V = v_applied;

        pvk_solve_info info;
        memset(&info, 0, sizeof(info));

        int rc = pvk_solve_dc(ctx, dev, opt, &b, &info);
        if (rc != PVK_OK) return rc;

        info.v_applied = v_applied;
        if (out_infos_out) out_infos_out[k] = info;

        if (cb) {
            int cb_rc = cb(cb_user, &info);
            if (cb_rc != 0) return PVK_EAPI;
        }
    }

    pvk__log(ctx, PVK_LOG_INFO, "pvk_sweep_dc: sweep complete");
    return PVK_OK;
}

/* 导出上一次 solve 的模型数组（供 Python 原型/诊断对齐）。 */
PVK_API int pvk_export_model(pvk_ctx* ctx, int n_cap,
                             double* x_cm, double* eps, double* chis,
                             double* egs, double* Nc, double* Nv,
                             double* ni, double* Nd, double* Na,
                             double* hc, int* node_layer, double* u_ref) {
    if (!ctx || !ctx->inputs_valid || !ctx->last_device.layers) {
        return PVK_EAPI;
    }
    int n = ctx->mesh.n_node;
    if (n < 3 || n_cap < n || !ctx->mesh.x || !x_cm || !eps || !chis ||
        !egs || !Nc || !Nv || !ni || !Nd || !Na || !hc || !node_layer ||
        !u_ref) {
        return PVK_EINVAL;
    }
    pvk_model m;
    memset(&m, 0, sizeof(m));
    if (model_init(ctx, &ctx->last_device, &m, 0.0, 0, 1.0) != PVK_OK) {
        model_free(&m);
        return PVK_EAPI;
    }
    for (int i = 0; i < n; i++) {
        x_cm[i] = ctx->mesh.x[i];
        eps[i] = m.eps[i];
        chis[i] = m.chis[i];
        egs[i] = m.egs[i];
        Nc[i] = m.Nc[i];
        Nv[i] = m.Nv[i];
        ni[i] = m.ni[i];
        Nd[i] = m.Nd[i];
        Na[i] = m.Na[i];
        hc[i] = m.hc[i];
        node_layer[i] = m.node_layer ? m.node_layer[i] : -1;
    }
    *u_ref = m.U_ref;
    model_free(&m);
    return PVK_OK;
}
