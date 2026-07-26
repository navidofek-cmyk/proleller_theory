// vlm.hpp — vortex-lattice solver: Biot-Savart, matrix assembly, linear solve,
// Kutta-Joukowski force integration, and propeller performance coefficients.
#pragma once
#include "geometry.hpp"
#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>

namespace prop {

// 2D airfoil section characteristics (real polar) for blade-element coupling.
//   cl(alpha) = cl_alpha*(alpha - alpha0), clamped at +-cl_max (stall)
//   cd(cl)    = cd_min + cd_k*(cl - cl_ref)^2
struct Airfoil {
    // parametrický fallback (když není tabulka)
    double alpha0   = -4.0 * PI / 180.0; // zero-lift angle [rad]
    double cl_alpha = 6.28;              // lift-curve slope [1/rad]
    double cl_max   = 1.5;
    double cd_min   = 0.006;
    double cd_k     = 0.010;
    double cl_ref   = 0.4;
    // reálná polára jako tabulka (alpha[rad], cl, cd); použije se, když je neprázdná
    std::vector<double> ta, tcl, tcd;

    static double interp(const std::vector<double>& x, const std::vector<double>& y, double xi) {
        if (x.empty()) return 0.0;
        if (xi <= x.front()) return y.front();
        if (xi >= x.back())  return y.back();
        for (std::size_t i = 1; i < x.size(); ++i)
            if (xi <= x[i]) {
                const double t = (xi - x[i-1]) / (x[i] - x[i-1]);
                return y[i-1] + t * (y[i] - y[i-1]);
            }
        return y.back();
    }
    double cl(double alpha) const {
        if (!ta.empty()) return interp(ta, tcl, alpha);
        return std::clamp(cl_alpha * (alpha - alpha0), -cl_max, cl_max);
    }
    double cd(double alpha) const {                    // teď funkce ALPHA (ne cl)
        if (!ta.empty()) return interp(ta, tcd, alpha);
        const double clv = cl(alpha);
        return cd_min + cd_k * (clv - cl_ref) * (clv - cl_ref);
    }
};

struct Fluid {
    double rho = 1.225;      // air density [kg/m^3]
    double a   = 340.0;      // speed of sound [m/s]
    double nu  = 1.5e-5;     // kinematic viscosity [m^2/s]
    // legacy parametric polar (used when use_polar = false): cd = cd0 + k*cl^2
    double cd0 = 0.008;
    double k   = 0.020;
    // real section characteristics (used when use_polar = true; needs Mc == 1)
    bool    use_polar = false;
    Airfoil af;
};

struct Operating {
    double Va    = 30.0;     // axial freestream / advance speed [m/s]
    double Omega = 157.0;    // rotation rate [rad/s]
};

struct Result {
    double T = 0, Q = 0, P = 0;      // thrust [N], torque [N·m], power [W]
    double CT = 0, CP = 0, J = 0, eta = 0;
    double M_tip = 0;                // tip Mach number
    std::vector<double> gamma;       // circulation per panel
    std::vector<double> r_strip;     // mid radius per radial strip
    std::vector<double> gamma_strip; // chord-summed circulation per radial strip
    std::vector<double> dT_strip;    // thrust per radial strip
    std::vector<double> cl_strip;    // section lift coefficient per radial strip
    std::vector<double> alpha_strip; // section angle of attack [rad] per radial strip
};

// --- Biot-Savart: velocity induced at p by a straight vortex segment a->b, unit Gamma ---
inline Vec3 segment_vel(const Vec3& p, const Vec3& a, const Vec3& b) {
    const Vec3 r1 = p - a, r2 = p - b, r0 = b - a;
    const Vec3 cr = cross(r1, r2);
    const double c2 = norm2(cr);
    const double n1 = norm(r1), n2 = norm(r2);
    constexpr double eps = 1e-10;
    if (c2 < eps || n1 < eps || n2 < eps) return {};   // desingularize
    const double coeff = dot(r0, r1 / n1 - r2 / n2) / (4.0 * PI * c2);
    return cr * coeff;
}

// Velocity at p induced by a full horseshoe (its filament polyline), unit Gamma.
inline Vec3 horseshoe_vel(const Vec3& p, const std::vector<Vec3>& fil) {
    Vec3 v{};
    for (std::size_t k = 0; k + 1 < fil.size(); ++k)
        v += segment_vel(p, fil[k], fil[k + 1]);
    return v;
}

// Onset (relative) flow at a point:  U = -Va*e_z - Omega x r_vec.
inline Vec3 onset(const Vec3& pos, const Operating& op) {
    return { op.Omega * pos.y, -op.Omega * pos.x, -op.Va };
}

// --- dense Gaussian elimination with partial pivoting:  solve A x = b ---
inline std::vector<double> solve_linear(std::vector<double> A, std::vector<double> b, int n) {
    for (int col = 0; col < n; ++col) {
        int piv = col;
        double best = std::abs(A[col * n + col]);
        for (int r = col + 1; r < n; ++r) {
            const double v = std::abs(A[r * n + col]);
            if (v > best) { best = v; piv = r; }
        }
        if (piv != col) {
            for (int c = 0; c < n; ++c) std::swap(A[col * n + c], A[piv * n + c]);
            std::swap(b[col], b[piv]);
        }
        if (best < 1e-14)                                  // singular / near-singular
            return std::vector<double>(n, std::numeric_limits<double>::quiet_NaN());
        const double diag = A[col * n + col];
        for (int r = col + 1; r < n; ++r) {
            const double f = A[r * n + col] / diag;
            if (f == 0.0) continue;
            for (int c = col; c < n; ++c) A[r * n + c] -= f * A[col * n + c];
            b[r] -= f * b[col];
        }
    }
    std::vector<double> x(n);
    for (int r = n - 1; r >= 0; --r) {
        double s = b[r];
        for (int c = r + 1; c < n; ++c) s -= A[r * n + c] * x[c];
        x[r] = s / A[r * n + r];
    }
    return x;
}

// --- assemble influence matrix + RHS and solve for circulation ---
inline std::vector<double> solve_gamma(const Mesh& mesh, const Operating& op) {
    const int n = mesh.size();
    std::vector<double> A(static_cast<std::size_t>(n) * n), b(n);
    for (int i = 0; i < n; ++i) {
        const Panel& pi = mesh.panels[i];
        for (int j = 0; j < n; ++j) {
            const Vec3 v = horseshoe_vel(pi.cp, mesh.panels[j].filament);
            A[static_cast<std::size_t>(i) * n + j] = dot(v, pi.normal);
        }
        b[i] = -dot(onset(pi.cp, op), pi.normal);
    }
    return solve_linear(std::move(A), std::move(b), n);
}

// --- nonlinear blade-element coupling: circulation from the airfoil polar ---
// Each section carries Gamma = 1/2 * c * W * cl(alpha), with alpha and the induced
// velocities from the same Biot-Savart wake. Fixed-point iteration. Needs Mc == 1
// (one lattice element per radial station = one blade element).
inline std::vector<double> solve_gamma_polar(const Blade& bl, const Mesh& mesh,
                                             const Operating& op, const Fluid& fl) {
    const int n = mesh.size();
    std::vector<double> gamma(n, 0.0);
    for (int iter = 0; iter < 60; ++iter) {
        std::vector<double> gnew(n);
        double maxdiff = 0.0;
        for (int i = 0; i < n; ++i) {
            const Panel& p = mesh.panels[i];
            Vec3 W = onset(p.rmid, op);
            for (int j = 0; j < n; ++j)
                W += horseshoe_vel(p.rmid, mesh.panels[j].filament) * gamma[j];
            const double Wmag = norm(W);
            if (Wmag < 1e-9) { gnew[i] = 0.0; continue; }
            const double alpha = std::asin(std::clamp(dot(W, p.normal) / Wmag, -1.0, 1.0));
            const double cl = fl.af.cl(alpha);
            // Prandtl tip/hub-loss factor F (Adkins eq. 18-19): offload the extremes.
            const double xi = p.r / bl.R;
            const double phi_t = std::atan2(op.Va, op.Omega * bl.R);
            const double s = std::max(1e-3, std::sin(phi_t));
            const double f_tip = 0.5 * bl.B * (1.0 - xi) / s;
            const double f_hub = 0.5 * bl.B * (xi - bl.r_hub / bl.R) / s;
            const double F = (2.0 / PI) * std::acos(std::min(1.0, std::exp(-f_tip)))
                           * (2.0 / PI) * std::acos(std::min(1.0, std::exp(-f_hub)));
            const double gtarget = 0.5 * bl.c(p.r) * Wmag * cl * F;   // Mc==1: full chord
            gnew[i] = 0.5 * gamma[i] + 0.5 * gtarget;             // under-relax
            maxdiff = std::max(maxdiff, std::abs(gnew[i] - gamma[i]));
        }
        gamma.swap(gnew);
        if (maxdiff < 1e-7) break;
    }
    return gamma;
}

// --- integrate forces (Kutta-Joukowski) + viscous strip drag; build coefficients ---
inline Result evaluate(const Blade& bl, const Mesh& mesh, const Operating& op,
                       const Fluid& fl) {
    const int n = mesh.size();
    std::vector<double> gamma = fl.use_polar ? solve_gamma_polar(bl, mesh, op, fl)
                                             : solve_gamma(mesh, op);

    Result res;
    res.gamma = gamma;
    const Vec3 ez{0, 0, 1};
    double T = 0, Q = 0;

    const int Nr = mesh.Nr, Mc = mesh.Mc;
    std::vector<double> dtz(Nr, 0.0);                      // raw Fz per radial strip
    std::vector<double> clp(n, 0.0), alp(n, 0.0);          // per-panel cl, alpha (diag)
    for (int i = 0; i < n; ++i) {
        const Panel& p = mesh.panels[i];
        // total local velocity at the bound midpoint = onset + induced from all panels
        Vec3 W = onset(p.rmid, op);
        for (int j = 0; j < n; ++j)
            W += horseshoe_vel(p.rmid, mesh.panels[j].filament) * gamma[j];

        const Vec3 ell = p.boundB - p.boundA;              // bound vortex vector
        const Vec3 Finv = fl.rho * gamma[i] * cross(W, ell); // inviscid KJ force

        // viscous strip drag along local W (opposing relative motion)
        const double Wmag = norm(W);
        const double q = 0.5 * fl.rho * Wmag * Wmag;
        const double dS = p.cpanel * p.dr;                 // panel planform area
        const double cl = (q * dS > 1e-9)
                        ? std::abs(fl.rho * gamma[i] * Wmag) / (q * (bl.c(p.r) / mesh.Mc)) : 0.0;
        const double alpha = (Wmag > 1e-9) ? std::asin(std::clamp(dot(W, p.normal)/Wmag, -1.0, 1.0)) : 0.0;
        clp[i] = cl; alp[i] = alpha;
        const double cd = fl.use_polar ? fl.af.cd(alpha) : (fl.cd0 + fl.k * cl * cl);
        const Vec3 Fvis = normalized(W) * (q * dS * cd);   // drag along +W (downstream)

        const Vec3 F = Finv + Fvis;
        const double fz = dot(F, ez);
        T += fz;
        const Vec3 rvec{p.rmid.x, p.rmid.y, 0.0};
        Q += dot(cross(rvec, F), ez);
        if (Mc > 0) dtz[(i / Mc) % Nr] += fz;              // radial strip (all blades)
    }

    // Sign convention (verified against the baseline): raw Fz is already the
    // forward thrust (+z), so no flip on T. Shaft torque = -(aero torque about z)
    // so a driving prop needs P>0. NO per-value abs => windmill/braking states
    // correctly come out with negative T and P.
    res.T = T;
    res.Q = -Q;                                            // shaft torque (engine side)
    res.P = op.Omega * res.Q;
    res.dT_strip.assign(Nr, 0.0);
    for (int i = 0; i < Nr; ++i) res.dT_strip[i] = dtz[i];

    const double n_rev = op.Omega / (2.0 * PI);
    const double D = 2.0 * bl.R;
    res.J   = (n_rev > 1e-9) ? op.Va / (n_rev * D) : 0.0;
    res.CT  = (n_rev > 1e-9) ? res.T / (fl.rho * n_rev * n_rev * std::pow(D, 4)) : 0.0;
    res.CP  = (n_rev > 1e-9) ? res.P / (fl.rho * std::pow(n_rev, 3) * std::pow(D, 5)) : 0.0;
    res.eta = (res.P > 1e-9) ? res.T * op.Va / res.P : 0.0;
    const double W_tip = std::sqrt(op.Va * op.Va + std::pow(op.Omega * bl.R, 2));
    res.M_tip = W_tip / fl.a;

    // per-strip aggregation (sum over chordwise panels; first blade for the profile)
    res.r_strip.assign(Nr, 0.0);
    res.gamma_strip.assign(Nr, 0.0);
    res.cl_strip.assign(Nr, 0.0);
    res.alpha_strip.assign(Nr, 0.0);
    for (int i = 0; i < Nr; ++i) {
        double gsum = 0, rr = 0, clsum = 0, alsum = 0;
        for (int m = 0; m < Mc; ++m) {
            const int idx = (i * Mc + m);
            gsum += gamma[idx];
            clsum += clp[idx]; alsum += alp[idx];
            rr = mesh.panels[idx].r;
        }
        res.r_strip[i] = rr;
        res.gamma_strip[i] = gsum;
        res.cl_strip[i] = clsum;              // sum over chord (Mc==1 => section cl)
        res.alpha_strip[i] = alsum / Mc;
    }
    return res;
}

// Gauss-Legendre nodes x_i and weights w_i on [-1,1] (Newton on Legendre P_n).
// A continuous, high-order quadrature: integral = sum w_i * f(x_i).
inline void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w) {
    x.assign(n, 0.0); w.assign(n, 0.0);
    for (int i = 0; i < n; ++i) {
        double xi = std::cos(PI * (i + 0.75) / (n + 0.5));   // initial guess for root i
        double p1 = 0.0, dp = 1.0;
        for (int it = 0; it < 100; ++it) {
            double p0 = 1.0; p1 = xi;                        // P_0, P_1
            for (int k = 2; k <= n; ++k) {                   // Legendre recurrence
                const double p2 = ((2*k - 1) * xi * p1 - (k - 1) * p0) / k;
                p0 = p1; p1 = p2;
            }
            dp = n * (xi * p1 - p0) / (xi * xi - 1.0);        // P_n'
            const double dx = -p1 / dp;
            xi += dx;
            if (std::abs(dx) < 1e-14) break;
        }
        x[i] = xi;
        w[i] = 2.0 / ((1.0 - xi * xi) * dp * dp);
    }
}

// ============================================================================
//  BEMT — blade-element momentum theory (Adkins & Liebeck analysis, eqs 22-25).
//  Self-consistent induced flow via interference factors a, a'. Uses the airfoil
//  polar (fl.af). Independent of the VLM mesh/wake. Matches the reference method.
// ============================================================================
inline Result solve_bemt(const Blade& bl, const Operating& op, const Fluid& fl, int N = 60) {
    Result res;
    const double Va = op.Va, Om = op.Omega, R = bl.R;
    std::vector<double> gx, gw;
    gauss_legendre(N, gx, gw);                        // continuous Gauss-Legendre quadrature
    const double half = 0.5 * (R - bl.r_hub), mid = 0.5 * (R + bl.r_hub);
    double T = 0.0, Q = 0.0;
    for (int i = 0; i < N; ++i) {
        const double r  = mid + half * gx[i];          // Gauss node mapped to [r_hub, R]
        const double wq = gw[i] * half;                // weight (absorbs dr)
        const double xi = r / R;
        const double c  = bl.c(r);
        const double beta  = bl.beta(r);
        const double sigma = bl.B * c / (2.0 * PI * r);          // local solidity

        double a = 0.0, ap = 0.0, phi = std::atan2(Va, Om * r);
        double W = 0, cl = 0, Cy = 0, Cx = 0;
        for (int it = 0; it < 200; ++it) {
            const double alpha = beta - phi;
            cl = fl.af.cl(alpha);
            const double cd = fl.af.cd(alpha);
            const double cph = std::cos(phi), sph = std::sin(phi);
            Cy = cl * cph - cd * sph;                            // thrust-wise (eq 24)
            Cx = cl * sph + cd * cph;                            // torque-wise
            const double phi_t = std::atan2(Va * (1 + a), Om * R * (1 - ap));  // tip flow angle
            const double spt = std::max(1e-3, std::sin(phi_t));
            const double ftip = 0.5 * bl.B * (1.0 - xi) / spt;                 // Adkins eq. 19
            double F = (2.0 / PI) * std::acos(std::min(1.0, std::exp(-ftip))); // eq. 18 (tip only)
            F = std::max(F, 1e-3);
            const double K  = Cy / (4.0 * sph * sph);            // eq 24a
            const double Kp = Cx / (4.0 * cph * sph);            // eq 24b
            double a_new  = sigma * K  / (F - sigma * K);        // eq 23a
            double ap_new = sigma * Kp / (F + sigma * Kp);       // eq 23b
            if (!std::isfinite(a_new)  || a_new  < -0.7 || a_new  > 5.0) a_new  = a;
            if (!std::isfinite(ap_new) || ap_new < -0.7 || ap_new > 5.0) ap_new = ap;
            a  = 0.5 * a  + 0.5 * a_new;
            ap = 0.5 * ap + 0.5 * ap_new;
            const double phi_new = std::atan2(Va * (1 + a), Om * r * (1 - ap));  // eq 25
            if (std::abs(phi_new - phi) < 1e-8) { phi = phi_new; break; }
            phi = phi_new;
        }
        W = Va * (1 + a) / std::sin(phi);
        const double q = 0.5 * fl.rho * W * W;
        T += q * bl.B * c * Cy * wq;                             // eq 22a, Gauss-integrated
        Q += q * bl.B * c * Cx * r * wq;
        res.r_strip.push_back(xi);
        res.gamma_strip.push_back(0.5 * c * W * cl);
        res.cl_strip.push_back(cl);
    }
    res.T = T; res.Q = Q; res.P = Om * Q;
    const double n_rev = Om / (2.0 * PI), D = 2.0 * R;
    res.J   = Va / (n_rev * D);
    res.CT  = T / (fl.rho * n_rev * n_rev * std::pow(D, 4));
    res.CP  = res.P / (fl.rho * std::pow(n_rev, 3) * std::pow(D, 5));
    res.eta = (res.P > 1e-9) ? T * Va / res.P : 0.0;
    res.M_tip = std::sqrt(Va * Va + std::pow(Om * R, 2)) / fl.a;
    return res;
}

// ============================================================================
//  Wake model — prescribed (rigid) vs relaxed (self-consistent / free-ish)
// ============================================================================
//
//  Prescribed : rigid helix, pitch = Va/Omega. One solve. Cheap.
//  Relaxed    : iterate the helix pitch to match the induced inflow at the disk
//               (self-consistent wake). N_relax solves per evaluation -> in a
//               genetic run this multiplies the cost by ~N_relax.
//               (Full free-vortex-wake with moving nodes is future work — see
//                NOTES.md; refs: Leishman; Bagai & Leishman relaxation method.)
enum class WakeMode { Prescribed, Relaxed };

struct WakeConfig {
    WakeMode mode        = WakeMode::Prescribed;
    int      relax_iters = 5;
    int      wake_seg    = 40;
    double   psi_max     = 5.0 * PI;
    double   contraction = 0.10;
};

// mean induced axial (z) velocity at the control points (downstream is -z)
inline double mean_induced_axial(const Mesh& mesh, const std::vector<double>& gamma) {
    const int n = mesh.size();
    double s = 0.0;
    for (int i = 0; i < n; ++i) {
        Vec3 W{};
        for (int j = 0; j < n; ++j)
            W += horseshoe_vel(mesh.panels[i].cp, mesh.panels[j].filament) * gamma[j];
        s += W.z;
    }
    return (n > 0) ? s / n : 0.0;
}

// Solve one operating point with the chosen wake model.
inline Result solve_case(const Blade& bl, int Nr, int Mc, const Operating& op,
                         const Fluid& fl, const WakeConfig& wk) {
    if (wk.mode == WakeMode::Prescribed) {
        Mesh m = build_mesh(bl, Nr, Mc, op.Va, op.Omega, wk.wake_seg, wk.psi_max,
                            wk.contraction);
        return evaluate(bl, m, op, fl);
    }
    // Relaxed: iterate the wake pitch from the induced inflow.
    double pitch = op.Va / op.Omega;                 // initial (prescribed) guess
    for (int it = 0; it < wk.relax_iters; ++it) {
        Mesh m = build_mesh(bl, Nr, Mc, op.Va, op.Omega, wk.wake_seg, wk.psi_max,
                            wk.contraction, pitch);
        const std::vector<double> g = solve_gamma(m, op);
        double w = std::clamp(-mean_induced_axial(m, g), 0.0, op.Va);  // induced axial
        const double pitch_new = (op.Va + w) / op.Omega;   // wake convects at Va+w
        pitch = 0.5 * pitch + 0.5 * pitch_new;             // under-relax
    }
    Mesh m = build_mesh(bl, Nr, Mc, op.Va, op.Omega, wk.wake_seg, wk.psi_max,
                        wk.contraction, pitch);
    return evaluate(bl, m, op, fl);
}

} // namespace prop
