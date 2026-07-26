// main.cpp — propeller VLM solver + genetic optimizer.
//
//   ./propvlm analyze     run a single analysis of the baseline blade
//   ./propvlm optimize    evolve twist+chord to maximize efficiency at a
//                         thrust target, then analyze the winner
//
// Frame & physics: see include/prop/*.hpp. Dependency-free (only STL + OpenMP).
#include "prop/vlm.hpp"
#include "prop/ga.hpp"

#include <iostream>
#include <iomanip>
#include <fstream>
#include <string>
#include <string_view>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <utility>
#include <filesystem>

using namespace prop;

namespace {

constexpr double deg = PI / 180.0;

const char* wake_name(WakeMode m);   // forward decl (defined below)

// open an output file, warn if it cannot be created (finding #3)
std::ofstream ofs(const std::string& path) {
    std::ofstream f{path};
    if (!f) std::cerr << "! nelze zapsat výstup: " << path << "\n";
    return f;
}

// radial control stations (r/R) shared by twist & chord distributions
const std::vector<double> KNOTS = {0.15, 0.36, 0.57, 0.78, 1.00};

// ---- design case (scenarios will extend this later) ----
struct Case {
    double R = 1.0, r_hub = 0.15;
    int    B = 3;
    Operating op;               // Va, Omega
    Fluid    fl;                // rho, a, polar
    double   CT_target = 0.045; // required thrust coefficient (hold thrust while gaining eta)
    double   M_limit   = 0.75;  // keep the tip subsonic — no shocks
    WakeMode wake      = WakeMode::Prescribed;  // Prescribed (fast) | Relaxed (free-ish)
};

WakeConfig wake_cfg(const Case& cs, bool ga) {
    WakeConfig wk;
    wk.mode = cs.wake;
    if (ga) { wk.wake_seg = 24; wk.psi_max = 4.0 * PI; wk.relax_iters = 4; }  // cheaper in GA
    else    { wk.wake_seg = 40; wk.psi_max = 5.0 * PI; wk.relax_iters = 5; }
    return wk;
}

Blade make_blade(const Genome& g, const Case& cs) {
    Blade bl;
    bl.R = cs.R; bl.r_hub = cs.r_hub; bl.B = cs.B;
    const int NT = static_cast<int>(KNOTS.size());
    bl.twist.knots = KNOTS; bl.chord.knots = KNOTS;
    bl.twist.smooth = true; bl.chord.smooth = true;   // smooth Bezier from control points
    for (int i = 0; i < NT; ++i) bl.twist.vals.push_back(g[i] * deg);
    for (int i = 0; i < NT; ++i) bl.chord.vals.push_back(g[NT + i] * cs.R);
    return bl;
}

// geometric-pitch baseline: beta(r) = atan(P / (2 pi r)),  chord/R tapered
Genome baseline_genome(const Case& cs) {
    Genome g;
    const double P = 0.8 * 2.0 * cs.R;     // pitch/diameter = 0.8
    for (double xi : KNOTS) {
        const double r = xi * cs.R;
        g.push_back(std::atan(P / (2.0 * PI * r)) / deg);
    }
    for (double xi : KNOTS) {
        const double taper = 0.9 + 0.6 * std::sin(PI * xi);   // fat mid, thin tip/root
        g.push_back(0.06 * taper);
    }
    return g;
}

// Penalize unrealistic blade shape: twist should decrease root->tip (monotonic),
// and chord should be smooth (small second differences of the control points).
double smoothness_penalty(const Genome& g) {
    const int NT = static_cast<int>(KNOTS.size());
    double pen = 0.0;
    for (int i = 0; i + 1 < NT; ++i) {
        const double d_beta = g[i + 1] - g[i];          // twist [deg]; want <= 0
        if (d_beta > 0.0) pen += d_beta;                // penalize any increase toward tip
    }
    for (int i = 1; i + 1 < NT; ++i) {                  // chord curvature (anti-wiggle)
        const double d2 = g[NT + i + 1] - 2.0 * g[NT + i] + g[NT + i - 1];
        pen += 8.0 * std::abs(d2);
    }
    return pen;
}

void print_result(const std::string& tag, const Blade& bl, const Result& r) {
    std::cout << "\n  " << tag << "\n";
    std::cout << "  " << std::string(48, '-') << "\n";
    std::cout << std::fixed << std::setprecision(4);
    std::cout << "   J (advance ratio)   " << std::setw(10) << r.J   << "\n";
    std::cout << "   CT                  " << std::setw(10) << r.CT  << "\n";
    std::cout << "   CP                  " << std::setw(10) << r.CP  << "\n";
    std::cout << "   eta (efficiency)    " << std::setw(10) << r.eta << "\n";
    std::cout << std::setprecision(1);
    std::cout << "   Thrust  T [N]       " << std::setw(10) << r.T   << "\n";
    std::cout << "   Torque  Q [N·m]     " << std::setw(10) << r.Q   << "\n";
    std::cout << "   Power   P [W]       " << std::setw(10) << r.P   << "\n";
    std::cout << std::setprecision(3);
    std::cout << "   Tip Mach            " << std::setw(10) << r.M_tip
              << (r.M_tip > 0.75 ? "   (! near shocks)" : "   (subsonic, no shocks)") << "\n";
    std::cout << std::setprecision(1);
    std::cout << "   beta(0.75R) [deg]   " << std::setw(10) << bl.beta(0.75 * bl.R) / deg << "\n";
    std::cout << "   c(0.75R)/R          " << std::setprecision(3) << std::setw(10)
              << bl.c(0.75 * bl.R) / bl.R << "\n";
}

void write_gamma_csv(const std::string& path, const Result& r) {
    std::ofstream f = ofs(path);
    f << "r_over_R,Gamma_strip\n";
    for (std::size_t i = 0; i < r.r_strip.size(); ++i)
        f << r.r_strip[i] << "," << r.gamma_strip[i] << "\n";
}

// blade geometry curves: twist beta(r) and chord c(r) along the span
void write_geometry_csv(const std::string& path, const Blade& bl) {
    std::ofstream f = ofs(path);
    f << "r_over_R,beta_deg,chord_over_R\n";
    const int N = 40;
    const double xi0 = bl.r_hub / bl.R;
    for (int i = 0; i <= N; ++i) {
        const double xi = xi0 + (1.0 - xi0) * i / N;
        const double r = xi * bl.R;
        f << xi << "," << bl.beta(r) * 180.0 / PI << "," << bl.c(r) / bl.R << "\n";
    }
}

// 3D mean (camber) surface as a point cloud — all B blades
void write_surface_xyz(const std::string& path, const Blade& bl, int Nr = 30, int Nc = 10) {
    std::ofstream f = ofs(path);
    f << "blade,r_over_R,chord_frac,x,y,z\n";
    for (int b = 0; b < bl.B; ++b) {
        const double phi0 = 2.0 * PI * b / bl.B;
        for (int i = 0; i <= Nr; ++i) {
            const double r = bl.r_hub + (bl.R - bl.r_hub) * i / Nr;
            for (int j = 0; j <= Nc; ++j) {
                const double frac = static_cast<double>(j) / Nc;
                const Vec3 p = blade_point(bl, phi0, r, frac);
                f << b << "," << r / bl.R << "," << frac << ","
                  << p.x << "," << p.y << "," << p.z << "\n";
            }
        }
    }
}

// 3D mean surface as an OBJ mesh (vertices + quad faces) for 3D viewers
void write_surface_obj(const std::string& path, const Blade& bl, int Nr = 30, int Nc = 10) {
    std::ofstream f = ofs(path);
    f << "# propeller mean (camber) surface — " << bl.B << " blades\n";
    const int cols = Nc + 1;
    for (int b = 0; b < bl.B; ++b) {
        const double phi0 = 2.0 * PI * b / bl.B;
        for (int i = 0; i <= Nr; ++i) {
            const double r = bl.r_hub + (bl.R - bl.r_hub) * i / Nr;
            for (int j = 0; j <= Nc; ++j) {
                const Vec3 p = blade_point(bl, phi0, r, static_cast<double>(j) / Nc);
                f << "v " << p.x << " " << p.y << " " << p.z << "\n";
            }
        }
    }
    const int per_blade = (Nr + 1) * cols;
    for (int b = 0; b < bl.B; ++b) {
        const int base = b * per_blade + 1;             // OBJ is 1-indexed
        for (int i = 0; i < Nr; ++i)
            for (int j = 0; j < Nc; ++j) {
                const int v00 = base + i * cols + j,       v10 = base + (i + 1) * cols + j;
                const int v11 = base + (i + 1) * cols + j + 1, v01 = base + i * cols + j + 1;
                f << "f " << v00 << " " << v10 << " " << v11 << " " << v01 << "\n";
            }
    }
}

// clean PARAMETRIC description of the blade — the values that fully define it
void write_params(const std::string& path, const Blade& bl, const Case& cs) {
    std::ofstream f = ofs(path);
    f << std::fixed;
    f << "# ============================================================\n";
    f << "#  PARAMETRICKÝ POPIS VRTULE  (propvlm)\n";
    f << "#  tvar listu je plně dán těmito parametry (lze editovat)\n";
    f << "# ============================================================\n\n";
    f << "[global]\n" << std::setprecision(4);
    f << "  diameter_m = " << 2.0 * cs.R << "\n";
    f << "  radius_m   = " << cs.R << "\n";
    f << "  hub_m      = " << cs.r_hub << "\n";
    f << "  blades     = " << cs.B << "\n\n";
    f << "# tvar = BEZIER křivka nad řídicími body (hladká; prochází 1. a posl. bodem)\n";
    f << "# P/D = pi*(r/R)*tan(beta)   ... geometrický pitch / průměr\n\n";
    f << "[control_points]   # řídicí body Bezierovy křivky = genom\n";
    f << "#   i    r/R     beta[deg]   c/R\n";
    for (std::size_t i = 0; i < bl.twist.knots.size(); ++i) {
        char line[96];
        std::snprintf(line, sizeof line, "   %2zu   %5.3f    %7.2f    %6.4f\n",
                      i, bl.twist.knots[i], bl.twist.vals[i] * 180.0 / PI,
                      bl.chord.vals[i] / cs.R);
        f << line;
    }
    f << "\n[curve]   # skutečná hladká křivka navzorkovaná po rozpětí\n";
    f << "#   r/R     beta[deg]   c/R       P/D\n";
    const int NS = 9; const double x0 = cs.r_hub / cs.R;
    for (int i = 0; i <= NS; ++i) {
        const double xi = x0 + (1.0 - x0) * i / NS;
        const double beta = bl.beta(xi * cs.R), cR = bl.c(xi * cs.R) / cs.R;
        const double PD = PI * xi * std::tan(beta);
        char line[96];
        std::snprintf(line, sizeof line, "   %5.3f    %7.2f    %6.4f    %6.3f\n",
                      xi, beta * 180.0 / PI, cR, PD);
        f << line;
    }
    f << "\n[polar]\n" << std::setprecision(4);
    f << "  cd0 = " << cs.fl.cd0 << "     # cd = cd0 + k*cl^2\n";
    f << "  k   = " << cs.fl.k << "\n\n";
    f << "# --- zatím pevné / neparametrizované (roadmap) ---\n";
    f << "#   profil: plochá střední plocha (bez prohnutí a tloušťky)\n";
    f << "#   sweep=0, rake=0, skew=0\n";
}

// performance characteristic: sweep advance ratio J (vary Va at fixed RPM)
struct SweepData { std::vector<double> J, CT, CP, eta, T, P; };

SweepData compute_sweep(const Blade& bl, const Case& cs) {
    SweepData s;
    const double D = 2.0 * bl.R, nrev = cs.op.Omega / (2.0 * PI);
    for (double J = 0.20; J <= 1.7001; J += 0.05) {
        Operating op = cs.op;
        op.Va = J * nrev * D;                    // advance speed for this J
        const Result r = solve_case(bl, 12, 2, op, cs.fl, wake_cfg(cs, false));
        s.J.push_back(J); s.CT.push_back(r.CT); s.CP.push_back(r.CP);
        s.eta.push_back(r.eta); s.T.push_back(r.T); s.P.push_back(r.P);
    }
    return s;
}

void write_sweep_csv(const std::string& path, const SweepData& s) {
    std::ofstream f = ofs(path);
    f << "J,CT,CP,eta,T_N,P_W\n";
    for (std::size_t i = 0; i < s.J.size(); ++i)
        f << s.J[i] << "," << s.CT[i] << "," << s.CP[i] << "," << s.eta[i] << ","
          << s.T[i] << "," << s.P[i] << "\n";
}

// --- ASCII line chart: one or more series sharing the same x axis ---
void ascii_chart(std::ostream& o, const std::string& title, const std::string& xlabel,
                 const std::vector<double>& xs,
                 const std::vector<std::pair<std::string, std::vector<double>>>& series,
                 int W = 62, int H = 15) {
    double xmin = 1e30, xmax = -1e30, ymin = 1e30, ymax = -1e30;
    for (double x : xs) { xmin = std::min(xmin, x); xmax = std::max(xmax, x); }
    for (const auto& s : series)
        for (double y : s.second)
            if (std::isfinite(y)) { ymin = std::min(ymin, y); ymax = std::max(ymax, y); }
    if (xmax <= xmin) xmax = xmin + 1;
    if (ymax <= ymin) ymax = ymin + 1;
    std::vector<std::string> grid(H, std::string(W, ' '));
    const char* marks = "*o+x#";
    for (std::size_t si = 0; si < series.size(); ++si) {
        const char m = marks[si % 5];
        const auto& ys = series[si].second;
        for (std::size_t k = 0; k < xs.size() && k < ys.size(); ++k) {
            if (!std::isfinite(ys[k])) continue;
            const int col = static_cast<int>(std::lround((xs[k] - xmin) / (xmax - xmin) * (W - 1)));
            const int row = static_cast<int>(std::lround((H - 1) - (ys[k] - ymin) / (ymax - ymin) * (H - 1)));
            if (col >= 0 && col < W && row >= 0 && row < H) grid[row][col] = m;
        }
    }
    o << "\n" << title << "\n";
    char buf[32];
    for (int r = 0; r < H; ++r) {
        const double yv = ymax - (ymax - ymin) * r / (H - 1);
        std::snprintf(buf, sizeof buf, "%9.3f", yv);
        o << buf << " | " << grid[r] << "\n";
    }
    o << std::string(10, ' ') << "+" << std::string(W, '-') << "\n";
    char lb[16], rb[16];
    std::snprintf(lb, sizeof lb, "%.2f", xmin);
    std::snprintf(rb, sizeof rb, "%.2f", xmax);
    const int pad = W - static_cast<int>(std::strlen(lb)) - static_cast<int>(std::strlen(rb));
    o << std::string(12, ' ') << lb << std::string(std::max(1, pad), ' ') << rb
      << "   " << xlabel << "\n";
    o << std::string(12, ' ');
    for (std::size_t si = 0; si < series.size(); ++si)
        o << marks[si % 5] << " = " << series[si].first << "   ";
    o << "\n";
}

// full text report with geometry table + ASCII graphs
void write_txt_report(const std::string& path, const std::string& scenario, const Case& cs,
                      const Blade& bl, const Result& r, const std::string& target,
                      int n_designs, const SweepData& sw) {
    std::ofstream f = ofs(path);
    const double D = 2.0 * cs.R, nrev = cs.op.Omega / (2.0 * PI);
    f << std::fixed;
    f << "================================================================\n";
    f << " REPORT NAVRHU VRTULE  —  " << scenario << "\n";
    f << "================================================================\n\n";
    f << std::setprecision(1);
    f << "ZADANI\n";
    f << "  provozni bod : Va=" << cs.op.Va * 3.6 << " km/h (" << cs.op.Va << " m/s)  n="
      << nrev * 60 << " rpm\n";
    f << std::setprecision(2);
    f << "  geometrie    : D=" << D << " m  B=" << cs.B << "  r_hub=" << cs.r_hub << " m\n";
    f << std::setprecision(3);
    f << "  polara       : cd=" << cs.fl.cd0 << "+" << cs.fl.k << "*cl^2\n";
    f << "  uplav        : " << wake_name(cs.wake) << "\n";
    f << "  omezeni      : " << target << "  |  M_tip<=" << cs.M_limit << "\n";
    f << "  navrhu (GA)  : " << n_designs << "\n\n";
    f << "VYSLEDEK\n" << std::setprecision(4);
    f << "  J=" << r.J << "  CT=" << r.CT << "  CP=" << r.CP << "  eta=" << r.eta << "\n"
      << std::setprecision(1);
    f << "  Tah=" << r.T << " N   Vykon=" << r.P << " W   Moment=" << r.Q << " Nm"
      << std::setprecision(3) << "   tipMach=" << r.M_tip << "\n\n";

    // geometry table
    f << "GEOMETRIE LISTU\n";
    f << "   r/R     beta[deg]   c/R\n" << std::setprecision(3);
    const int NG = 11; const double xi0 = cs.r_hub / cs.R;
    std::vector<double> gx, gb, gc;
    for (int i = 0; i <= NG; ++i) {
        const double xi = xi0 + (1.0 - xi0) * i / NG, rr = xi * cs.R;
        gx.push_back(xi); gb.push_back(bl.beta(rr) * 180.0 / PI); gc.push_back(bl.c(rr) / cs.R);
        char line[64];
        std::snprintf(line, sizeof line, "  %5.3f   %8.2f    %6.4f\n", xi, gb.back(), gc.back());
        f << line;
    }

    // ASCII graphs
    f << "\n---------------- GRAFY ----------------\n";
    ascii_chart(f, "Ucinnost  eta(J)", "J", sw.J, {{"eta", sw.eta}});
    ascii_chart(f, "Soucinitele  CT(J), CP(J)", "J", sw.J, {{"CT", sw.CT}, {"CP", sw.CP}});
    ascii_chart(f, "Twist  beta(r/R) [deg]", "r/R", gx, {{"beta", gb}});
    ascii_chart(f, "Tetiva  c/R (r/R)", "r/R", gx, {{"c/R", gc}});
    if (!r.r_strip.empty())
        ascii_chart(f, "Cirkulace  Gamma(r/R)", "r/R", r.r_strip, {{"Gamma", r.gamma_strip}});
    f << "\n(číselná data: geometry_*.csv, sweep_*.csv, gamma_*.csv)\n";
}

void write_convergence(const std::string& path, const std::vector<double>& h) {
    std::ofstream f = ofs(path);
    f << "generation,best_fitness\n";
    for (std::size_t i = 0; i < h.size(); ++i) f << i << "," << h[i] << "\n";
}

// human-readable markdown report of the whole design
void write_report(const std::string& path, const std::string& scenario, const Case& cs,
                  const Blade& bl, const Result& r, const std::string& target,
                  int n_designs, const std::string& files) {
    std::ofstream f = ofs(path);
    const double D = 2.0 * cs.R, nrev = cs.op.Omega / (2.0 * PI);
    f << std::fixed << std::setprecision(4);
    f << "# Report návrhu vrtule — " << scenario << "\n\n";
    f << "## Zadání\n\n";
    f << std::setprecision(1);
    f << "- Provozní bod: Va = " << cs.op.Va * 3.6 << " km/h (" << cs.op.Va << " m/s), n = "
      << nrev * 60 << " rpm, Omega = " << cs.op.Omega << " rad/s\n";
    f << std::setprecision(2);
    f << "- Geometrie: D = " << D << " m, R = " << cs.R << " m, r_hub = " << cs.r_hub
      << " m, B = " << cs.B << " listů\n";
    f << std::setprecision(3);
    f << "- Polára: cd = " << cs.fl.cd0 << " + " << cs.fl.k << "·cl^2\n";
    f << "- Úplav: " << wake_name(cs.wake) << "\n";
    f << "- Omezení: " << target << ", tip Mach <= " << cs.M_limit << "\n";
    f << "- Vyhodnoceno návrhů (GA): " << n_designs << "\n\n";
    f << "## Výsledek\n\n";
    f << "| veličina | hodnota |\n|---|---|\n" << std::setprecision(4);
    f << "| J (advance ratio) | " << r.J << " |\n";
    f << "| CT | " << r.CT << " |\n";
    f << "| CP | " << r.CP << " |\n";
    f << "| eta (účinnost) | " << r.eta << " |\n" << std::setprecision(1);
    f << "| Tah T [N] | " << r.T << " |\n";
    f << "| Výkon P [W] | " << r.P << " |\n";
    f << "| Moment Q [N·m] | " << r.Q << " |\n" << std::setprecision(3);
    f << "| Tip Mach | " << r.M_tip << " |\n" << std::setprecision(1);
    f << "| beta(0.75R) [deg] | " << bl.beta(0.75 * bl.R) * 180.0 / PI << " |\n"
      << std::setprecision(3);
    f << "| c(0.75R)/R | " << bl.c(0.75 * bl.R) / bl.R << " |\n\n";
    f << "## Exportované křivky\n\n" << files << "\n";
}

const char* wake_name(WakeMode m) {
    return (m == WakeMode::Relaxed) ? "RELAXED (doiterovaný úplav)" : "PRESCRIBED (tuhá šroubovice)";
}

// Prints EVERYTHING that is switched on for this run.
void banner(const std::string& scenario, const Case& cs, const std::string& target) {
    const double D = 2.0 * cs.R, nrev = cs.op.Omega / (2.0 * PI);
    const double J = cs.op.Va / (nrev * D);
    const double Mtip = std::sqrt(cs.op.Va * cs.op.Va + std::pow(cs.op.Omega * cs.R, 2)) / cs.fl.a;
    std::cout << "\n+-- KONFIGURACE " << std::string(42, '-') << "\n" << std::fixed;
    std::cout << "  scénář      : " << scenario << "\n";
    std::cout << std::setprecision(1)
              << "  provozní bod: Va=" << cs.op.Va * 3.6 << " km/h (" << cs.op.Va
              << " m/s)  n=" << nrev * 60 << " rpm  Omega=" << cs.op.Omega << " rad/s\n";
    std::cout << std::setprecision(2)
              << "  geometrie   : D=" << D << " m  R=" << cs.R << "  r_hub=" << cs.r_hub
              << "  B=" << cs.B << "   J=" << J << "  tipMach=" << Mtip << "\n";
    std::cout << std::setprecision(3)
              << "  tekutina    : rho=" << cs.fl.rho << "  a=" << cs.fl.a
              << "  polára cd=" << cs.fl.cd0 << "+" << cs.fl.k << "·cl^2\n";
    std::cout << "  úplav       : " << wake_name(cs.wake) << "\n";
    std::cout << "  omezení     : " << target << "  |  M_tip <= "
              << std::setprecision(2) << cs.M_limit << "\n";
    std::cout << "+" << std::string(57, '-') << "\n";
}

void print_ga(const GAConfig& c) {
    std::cout << "  genetika    : pop=" << c.pop_size << " gen=" << c.generations
              << " turnaj=" << c.tournament << " elita=" << c.elite
              << " pcross=" << c.p_cross << " BLXalpha=" << c.blx_alpha
              << " pmut=" << c.p_mut << " sigma=" << c.mut_sigma << " seed=" << c.seed << "\n";
}

void print_usage() {
    std::cout <<
      "\npropvlm — VLM solver vrtule + genetika\n\n"
      "  ./propvlm analyze [free]      rozbor baseline vrtule (jeden výpočet)\n"
      "  ./propvlm optimize [free]     max účinnost při stejném tahu\n"
      "  ./propvlm design [free]       SCÉNÁŘ B: pohltit 100 kW → max tah\n"
      "  ./propvlm thrust <N> [free]   SCÉNÁŘ A: dodat přesně <N> newtonů → max účinnost\n"
      "  ./propvlm help                tato nápověda\n\n"
      "  přepínač 'free'  = relaxovaný (doiterovaný) úplav místo tuhého\n"
      "  každý běh nejdřív vypíše blok KONFIGURACE se vším, co je zaplé.\n\n";
}

int run_analyze(const Case& cs) {
    const Genome g = baseline_genome(cs);
    const Blade  bl = make_blade(g, cs);
    const Result r = solve_case(bl, 12, 2, cs.op, cs.fl, wake_cfg(cs, false));

    banner("ANALÝZA — baseline (geometrický pitch P/D=0.8)", cs, "žádné (jen výpočet)");
    std::cout << "  panely      : 12x2x" << cs.B << " = " << (12 * 2 * cs.B) << "\n";
    print_result("baseline (geometric pitch P/D=0.8)", bl, r);
    write_gamma_csv("out/gamma_baseline.csv", r);
    std::cout << "\n  -> wrote out/gamma_baseline.csv\n\n";
    return 0;
}

int run_optimize(Case cs) {
    const int NT = static_cast<int>(KNOTS.size());

    // Fair benchmark: hold the baseline thrust, maximize efficiency.
    const Blade  bl0 = make_blade(baseline_genome(cs), cs);
    const Result r0  = solve_case(bl0, 12, 2, cs.op, cs.fl, wake_cfg(cs, false));
    cs.CT_target = r0.CT;   // GA must match baseline thrust and beat its efficiency

    // bounds: twist [deg] high at root, low at tip; chord/R
    Genome lo(2 * NT), hi(2 * NT);
    for (int i = 0; i < NT; ++i) { lo[i] = 5.0;  hi[i] = 60.0; }        // twist
    for (int i = 0; i < NT; ++i) { lo[NT + i] = 0.03; hi[NT + i] = 0.16; } // chord/R

    // objective: maximize eta, penalize missing thrust target / exceeding tip Mach
    const WakeConfig wk_ga = wake_cfg(cs, true);
    auto objective = [&](const Genome& g) -> double {
        const Blade  bl = make_blade(g, cs);
        const Result r  = solve_case(bl, 8, 1, cs.op, cs.fl, wk_ga);
        if (!std::isfinite(r.eta) || r.eta < 0 || r.eta > 1.0) return -10.0;
        double pen = 0.0;
        if (r.CT < cs.CT_target) pen += 25.0 * (cs.CT_target - r.CT) / cs.CT_target;
        if (r.M_tip > cs.M_limit) pen += 5.0 * (r.M_tip - cs.M_limit);
        pen += 0.015 * smoothness_penalty(g);                     // realistic blade shape
        return r.eta - pen;
    };

    GAConfig cfg;
    cfg.pop_size = 60; cfg.generations = 80; cfg.seed = 2026;
    GeneticOptimizer ga(lo, hi, objective, cfg);

    banner("OPTIMALIZACE — max účinnost při stejném tahu", cs,
           "CT >= " + std::to_string(cs.CT_target) + " (drž baseline tah)");
    print_ga(cfg);
    std::cout << "  evolving...\n";

    GAReport rep = ga.run();

    // re-evaluate the winner at higher resolution for the report
    const Blade  bl = make_blade(rep.best, cs);
    const Result r  = solve_case(bl, 12, 2, cs.op, cs.fl, wake_cfg(cs, false));

    print_result("baseline", bl0, r0);
    print_result("GA-optimized", bl, r);
    std::cout << std::setprecision(2)
              << "\n  efficiency gain: " << (r.eta - r0.eta) * 100.0 << " pts  ("
              << r0.eta << " -> " << r.eta << ")\n";

    write_gamma_csv("out/gamma_optimized.csv", r);
    std::ofstream conv("out/convergence.csv");
    conv << "generation,best_fitness\n";
    for (std::size_t i = 0; i < rep.history.size(); ++i)
        conv << i << "," << rep.history[i] << "\n";
    std::cout << "  -> wrote out/gamma_optimized.csv, out/convergence.csv\n\n";
    return 0;
}

// Scenario B — absorb a given power, maximize thrust (== max eta at fixed P, Va).
int run_design(Case cs, double P_target) {
    const int NT = static_cast<int>(KNOTS.size());
    Genome lo(2 * NT), hi(2 * NT);
    for (int i = 0; i < NT; ++i) { lo[i] = 5.0;  hi[i] = 60.0; }
    for (int i = 0; i < NT; ++i) { lo[NT + i] = 0.03; hi[NT + i] = 0.16; }

    const WakeConfig wk_ga = wake_cfg(cs, true);
    auto objective = [&](const Genome& g) -> double {
        const Blade  bl = make_blade(g, cs);
        const Result r  = solve_case(bl, 8, 1, cs.op, cs.fl, wk_ga);
        if (!std::isfinite(r.eta) || r.eta < 0 || r.eta > 1.0) return -10.0;
        double pen = 6.0 * std::abs(r.P - P_target) / P_target;   // absorb the power
        if (r.M_tip > cs.M_limit) pen += 5.0 * (r.M_tip - cs.M_limit);
        pen += 0.015 * smoothness_penalty(g);                     // realistic blade shape
        return r.eta - pen;
    };

    GAConfig cfg; cfg.pop_size = 60; cfg.generations = 100; cfg.seed = 2026;
    GeneticOptimizer ga(lo, hi, objective, cfg);

    const std::string target = "P = " + std::to_string(static_cast<int>(P_target / 1000))
                             + " kW (pohltit přesně)";
    banner("SCÉNÁŘ B — pohltit zadaný výkon → max tah", cs, target);
    print_ga(cfg);
    std::cout << "  evolving...\n";

    GAReport rep = ga.run();

    // Trim overall pitch so the absorbed power hits P_target EXACTLY.
    auto build_trim = [&](double dbeta_deg) {
        Blade b = make_blade(rep.best, cs);
        for (auto& v : b.twist.vals) v += dbeta_deg * deg;
        return b;
    };
    auto power_at = [&](double dbeta_deg) {
        return solve_case(build_trim(dbeta_deg), 12, 2, cs.op, cs.fl, wake_cfg(cs, false)).P;
    };
    double dlo = -15.0, dhi = 15.0;                       // power increases with pitch
    const double p_lo = power_at(dlo), p_hi = power_at(dhi);
    if ((p_lo - P_target) * (p_hi - P_target) > 0.0)
        std::cout << "  ! výkon " << P_target / 1000 << " kW je mimo dosah pitch trimu ["
                  << p_lo / 1000 << ", " << p_hi / 1000 << "] kW — beru nejbližší\n";
    for (int it = 0; it < 44; ++it) {
        const double dm = 0.5 * (dlo + dhi);
        ((power_at(dm) < P_target) ? dlo : dhi) = dm;
    }
    const double dbest = 0.5 * (dlo + dhi);
    const Blade  bl = build_trim(dbest);
    const Result r  = solve_case(bl, 12, 2, cs.op, cs.fl, wake_cfg(cs, false));

    // representative cd/cl at 0.75R
    const double clr = 0.55, cdr = cs.fl.cd0 + cs.fl.k * clr * clr;
    print_result("navržená vrtule", bl, r);
    std::cout << std::setprecision(2) << "  (pitch trim: " << dbest << "°)\n";
    std::cout << "  vyhodnoceno " << (cfg.pop_size * cfg.generations)
              << " návrhů vrtule (populace " << cfg.pop_size << " × " << cfg.generations
              << " generací) + " << 44 << " při trimu\n";
    std::cout << std::setprecision(0)
              << "\n  pohlcený výkon P = " << r.P << " W (cíl " << P_target << ", odchylka "
              << std::setprecision(2) << 100.0 * (r.P - P_target) / P_target << " %)\n"
              << std::setprecision(0) << "  TAH T = " << r.T << " N\n"
              << std::setprecision(3)
              << "  cd/cl @ cl≈" << clr << "  ≈ " << cdr / clr << "\n"
              << std::setprecision(0)
              << "  (hybnostní odhad byl ≈ 1550 N při η≈0.86)\n";
    const SweepData sw = compute_sweep(bl, cs);
    write_gamma_csv("out/gamma_design.csv", r);
    write_geometry_csv("out/geometry_design.csv", bl);
    write_params("out/params_design.txt", bl, cs);
    write_surface_xyz("out/surface_design.csv", bl);
    write_surface_obj("out/surface_design.obj", bl);
    write_sweep_csv("out/sweep_design.csv", sw);
    write_convergence("out/convergence_design.csv", rep.history);
    write_txt_report("out/report_design.txt", "Scénář B — zadaný výkon", cs, bl, r, target,
                     cfg.pop_size * cfg.generations, sw);
    const std::string files =
        "- `params_design.txt` — parametrický popis vrtule (r/R, beta, c/R, P/D)\n"
        "- `report_design.txt` — čitelný report s ASCII grafy (geometrie + křivky)\n"
        "- `surface_design.obj` — 3D střední plocha listů (mesh, do Blenderu/MeshLabu)\n"
        "- `surface_design.csv` — 3D body střední plochy (x,y,z point cloud)\n"
        "- `geometry_design.csv` — r/R, beta[deg], c/R (tvar listu)\n"
        "- `gamma_design.csv` — r/R, cirkulace Gamma\n"
        "- `sweep_design.csv` — J, CT, CP, eta, T, P (výkonová charakteristika)\n"
        "- `convergence_design.csv` — vývoj fitness po generacích";
    write_report("out/report_design.md", "Scénář B — zadaný výkon", cs, bl, r, target,
                 cfg.pop_size * cfg.generations, files);
    std::cout << "\n  -> out/report_design.txt + surface_design.obj (3D) + *_design.csv\n\n";
    return 0;
}

// Scenario A — deliver an exact thrust, maximize efficiency (=> minimum power).
int run_thrust(Case cs, double T_target) {
    const int NT = static_cast<int>(KNOTS.size());
    Genome lo(2 * NT), hi(2 * NT);
    for (int i = 0; i < NT; ++i) { lo[i] = 5.0;  hi[i] = 60.0; }
    for (int i = 0; i < NT; ++i) { lo[NT + i] = 0.03; hi[NT + i] = 0.16; }

    const WakeConfig wk_ga = wake_cfg(cs, true);
    auto objective = [&](const Genome& g) -> double {
        const Blade  bl = make_blade(g, cs);
        const Result r  = solve_case(bl, 8, 1, cs.op, cs.fl, wk_ga);
        if (!std::isfinite(r.eta) || r.eta < 0 || r.eta > 1.0) return -10.0;
        double pen = 15.0 * std::abs(r.T - T_target) / T_target;  // hit the thrust exactly
        if (r.M_tip > cs.M_limit) pen += 5.0 * (r.M_tip - cs.M_limit);
        pen += 0.015 * smoothness_penalty(g);                     // realistic blade shape
        return r.eta - pen;
    };

    GAConfig cfg; cfg.pop_size = 60; cfg.generations = 120; cfg.seed = 2026;
    GeneticOptimizer ga(lo, hi, objective, cfg);

    const std::string target = "T = " + std::to_string(static_cast<int>(T_target))
                             + " N (dodat přesně)";
    banner("SCÉNÁŘ A — dodat zadaný tah → max účinnost", cs, target);
    print_ga(cfg);
    std::cout << "  evolving...\n";

    GAReport rep = ga.run();

    // Trim the overall pitch (like setting a variable-pitch prop) so the thrust
    // is hit EXACTLY at report resolution — removes the GA-vs-report mesh mismatch.
    auto build_trim = [&](double dbeta_deg) {
        Blade b = make_blade(rep.best, cs);
        for (auto& v : b.twist.vals) v += dbeta_deg * deg;
        return b;
    };
    auto thrust_at = [&](double dbeta_deg) {
        return solve_case(build_trim(dbeta_deg), 12, 2, cs.op, cs.fl, wake_cfg(cs, false)).T;
    };
    double dlo = -15.0, dhi = 15.0;                       // thrust increases with pitch
    const double f_lo = thrust_at(dlo), f_hi = thrust_at(dhi);
    if ((f_lo - T_target) * (f_hi - T_target) > 0.0)
        std::cout << "  ! cíl " << T_target << " N je mimo dosah pitch trimu ["
                  << f_lo << ", " << f_hi << "] N — beru nejbližší dosažitelný\n";
    for (int it = 0; it < 44; ++it) {
        const double dm = 0.5 * (dlo + dhi);
        ((thrust_at(dm) < T_target) ? dlo : dhi) = dm;
    }
    const double dbest = 0.5 * (dlo + dhi);
    const Blade  bl = build_trim(dbest);
    const Result r  = solve_case(bl, 12, 2, cs.op, cs.fl, wake_cfg(cs, false));

    print_result("navržená vrtule", bl, r);
    std::cout << std::setprecision(2) << "  (pitch trim: " << dbest << "°)\n";
    std::cout << "  vyhodnoceno " << (cfg.pop_size * cfg.generations)
              << " návrhů vrtule (populace " << cfg.pop_size << " × " << cfg.generations
              << " generací) + " << 44 << " při trimu\n";
    std::cout << std::setprecision(1)
              << "\n  TAH T = " << r.T << " N   (cíl " << T_target << " N, odchylka "
              << 100.0 * (r.T - T_target) / T_target << " %)\n"
              << std::setprecision(0)
              << "  potřebný výkon P = " << r.P << " W (" << r.P / 1000.0 << " kW)\n"
              << std::setprecision(3) << "  účinnost η = " << r.eta << "\n";
    const SweepData sw = compute_sweep(bl, cs);
    write_gamma_csv("out/gamma_thrust.csv", r);
    write_geometry_csv("out/geometry_thrust.csv", bl);
    write_params("out/params_thrust.txt", bl, cs);
    write_surface_xyz("out/surface_thrust.csv", bl);
    write_surface_obj("out/surface_thrust.obj", bl);
    write_sweep_csv("out/sweep_thrust.csv", sw);
    write_convergence("out/convergence_thrust.csv", rep.history);
    write_txt_report("out/report_thrust.txt", "Scénář A — zadaný tah", cs, bl, r, target,
                     cfg.pop_size * cfg.generations, sw);
    const std::string files =
        "- `params_thrust.txt` — parametrický popis vrtule (r/R, beta, c/R, P/D)\n"
        "- `report_thrust.txt` — čitelný report s ASCII grafy (geometrie + křivky)\n"
        "- `surface_thrust.obj` — 3D střední plocha listů (mesh)\n"
        "- `surface_thrust.csv` — 3D body střední plochy (x,y,z point cloud)\n"
        "- `geometry_thrust.csv` — r/R, beta[deg], c/R (tvar listu)\n"
        "- `gamma_thrust.csv` — r/R, cirkulace Gamma\n"
        "- `sweep_thrust.csv` — J, CT, CP, eta, T, P (výkonová charakteristika)\n"
        "- `convergence_thrust.csv` — vývoj fitness po generacích";
    write_report("out/report_thrust.md", "Scénář A — zadaný tah", cs, bl, r, target,
                 cfg.pop_size * cfg.generations, files);
    std::cout << "  -> out/report_thrust.txt + surface_thrust.obj (3D) + *_thrust.csv\n\n";
    return 0;
}

// Validation against Adkins & Liebeck (1994) "Design of Optimum Propellers",
// worked example (Table 1/2): 2 blades, D=5.75 ft, NACA 4415, Cl=0.7, 110 mph,
// 2400 rpm. Reference output: thrust = 207.61 lb (923.5 N), eta = 0.870.
int run_validate() {
    constexpr double FT = 0.3048, MPH = 0.44704, LB = 4.4482;
    Blade bl;
    bl.R = 2.875 * FT; bl.r_hub = 0.5 * FT; bl.B = 2;
    // Table 1: radial station r[ft], chord c[ft], twist beta[deg]
    const std::vector<double> r_ft = {0.5, 0.8958, 1.2917, 1.6875, 2.0833, 2.4792, 2.875};
    const std::vector<double> c_ft = {0.3424, 0.4605, 0.4269, 0.3569, 0.2796, 0.1913, 0.02};
    const std::vector<double> b_dg = {58.3125, 41.8645, 32.2669, 22.2978, 18.7971, 15.9619, 13.8552};
    bl.twist.smooth = false; bl.chord.smooth = false;   // linear interp of the tabulated stations
    for (std::size_t i = 0; i < r_ft.size(); ++i) {
        const double xi = r_ft[i] / 2.875;
        bl.twist.knots.push_back(xi); bl.twist.vals.push_back(b_dg[i] * deg);
        bl.chord.knots.push_back(xi); bl.chord.vals.push_back(c_ft[i] * FT);
    }
    Operating op; op.Va = 110.0 * MPH; op.Omega = 2.0 * PI * 2400.0 / 60.0;

    // Reálná polára NACA 4415 (tabulka cl(α), cd(α) — publikovaná data, Re~0.5-1e6)
    Fluid fl;
    fl.use_polar = true;
    fl.af.ta  = { -8*deg, -4*deg, 0*deg, 2*deg, 4*deg, 6*deg, 8*deg, 10*deg, 12*deg, 14*deg, 16*deg };
    fl.af.tcl = { -0.35,  0.00,  0.44,  0.66,  0.86,  1.05,  1.22,  1.36,  1.46,  1.48,  1.35 };
    fl.af.tcd = {  0.020, 0.010, 0.0066,0.0068,0.0080,0.0098,0.0130,0.0170,0.0250,0.0400,0.0700 };

    const Result rv = solve_case(bl, 16, 1, op, fl, WakeConfig{});   // VLM (prescribed wake)
    const Result rb = solve_bemt(bl, op, fl);                        // BEMT (self-consistent)

    const double T_ref = 923.5, eta_ref = 0.870;
    std::cout << "\n=== VALIDACE — Adkins & Liebeck 1994 (Table 1/2) ===\n" << std::fixed;
    std::cout << std::setprecision(3)
              << "  vstup: 2 listy, D=" << 2*bl.R << " m, V=" << op.Va << " m/s, 2400 rpm, J="
              << rb.J << "\n\n";
    std::cout << "                      VLM        BEMT       paper\n";
    std::cout << std::setprecision(1);
    std::cout << "  tah T [N]        " << std::setw(8) << rv.T << "   " << std::setw(8) << rb.T
              << "   " << std::setw(8) << T_ref << "\n";
    std::cout << "  tah [lb]         " << std::setw(8) << rv.T/LB << "   " << std::setw(8) << rb.T/LB
              << "   " << std::setw(8) << T_ref/LB << "\n";
    std::cout << std::setprecision(3);
    std::cout << "  účinnost eta     " << std::setw(8) << rv.eta << "   " << std::setw(8) << rb.eta
              << "   " << std::setw(8) << eta_ref << "\n";
    std::cout << "  CT               " << std::setw(8) << rv.CT << "   " << std::setw(8) << rb.CT << "\n";
    std::cout << "  CP               " << std::setw(8) << rv.CP << "   " << std::setw(8) << rb.CP << "\n";
    std::cout << std::setprecision(1);
    std::cout << "\n  BEMT vs paper:  tah " << 100.0*(rb.T-T_ref)/T_ref << " %,  eta "
              << std::setprecision(1) << 100.0*(rb.eta-eta_ref)/eta_ref << " %\n";
    write_gamma_csv("out/gamma_vlm.csv", rv);
    write_gamma_csv("out/gamma_bemt.csv", rb);

    // cirkulace Γ(r) — kde se metody liší (to je ten rozdíl v tahu)
    auto gmax = [](const Result& r){ double m=0; for(double g:r.gamma_strip) m=std::max(m,g); return m; };
    std::cout << "\n  cirkulace Γ(r):  max VLM = " << std::setprecision(3) << gmax(rv)
              << ",  max BEMT = " << gmax(rb) << "   (→ out/gamma_vlm.csv, gamma_bemt.csv)\n";

    // cl(r) — na jakém vztlaku list běží vs. návrhové Cl=0.7 článku
    std::cout << "\n  cl(r) BEMT vs návrhové Cl=0.7 článku:\n    r/R  ";
    for (std::size_t i = 0; i < rb.r_strip.size(); i += std::max<std::size_t>(1, rb.r_strip.size()/8))
        std::cout << std::setw(6) << std::setprecision(2) << rb.r_strip[i];
    std::cout << "\n    cl   ";
    for (std::size_t i = 0; i < rb.cl_strip.size(); i += std::max<std::size_t>(1, rb.cl_strip.size()/8))
        std::cout << std::setw(6) << std::setprecision(2) << rb.cl_strip[i];
    double clsum = 0; for (double c : rb.cl_strip) clsum += c;
    std::cout << "\n    průměr cl = " << std::setprecision(3) << clsum/rb.cl_strip.size()
              << "   (článek navrhoval na 0.70)\n";

    const bool okT = std::abs(rb.T - T_ref) / T_ref < 0.15;
    const bool okE = std::abs(rb.eta - eta_ref) / eta_ref < 0.10;
    std::cout << "  " << ((okT && okE) ? "BEMT PASS" : "BEMT MIMO TOLERANCI")
              << "  (tah ±15 %, eta ±10 %)\n\n";
    return (okT && okE) ? 0 : 1;
}

// Romberg: integruj SPOJITOU funkci f na [a,b]. Trapéz při h, h/2, h/4 … +
// Richardsonova extrapolace (ruší chybové členy h^2, h^4, …). Vrací i #vyhodnocení.
template <class F>
double romberg(F f, double a, double b, long& evals, int maxk = 18, double tol = 1e-9) {
    std::vector<std::vector<double>> R(maxk, std::vector<double>(maxk, 0.0));
    double h = b - a;
    R[0][0] = 0.5 * h * (f(a) + f(b)); evals += 2;
    for (int k = 1; k < maxk; ++k) {
        h *= 0.5;
        double sum = 0.0;
        const long n = 1L << (k - 1);
        for (long i = 1; i <= n; ++i) { sum += f(a + (2 * i - 1) * h); ++evals; }
        R[k][0] = 0.5 * R[k - 1][0] + h * sum;
        double p4 = 1.0;
        for (int j = 1; j <= k; ++j) {
            p4 *= 4.0;
            R[k][j] = R[k][j - 1] + (R[k][j - 1] - R[k - 1][j - 1]) / (p4 - 1.0);
        }
        if (k >= 4 && std::abs(R[k][k] - R[k - 1][k - 1]) < tol) return R[k][k];
    }
    return R[maxk - 1][maxk - 1];
}

// Demonstrace: integrace ÚPLAVU. Indukovaná rychlost v kontrolním bodě od jedné
// šroubovicové vírové stopy = křivkový integrál Biot-Savarta podél vlákna.
// Ukazuje konvergenci s počtem segmentů (numerická integrace té wake funkce).
int run_wake_demo() {
    const double R = 1.0, r_e = 0.7;               // poloměr šroubovice
    const double J = 0.6, pitch = J * R / PI;      // axiální posuv na radián
    const double psi_max = 8.0 * PI;               // 4 otočky
    const Vec3 P{0.75, 0.0, 0.05};                 // kontrolní bod poblíž disku

    std::cout << "\n=== INTEGRACE ÚPLAVU — Biot-Savart podél šroubovice ===\n";
    std::cout << "  vlákno: r=" << r_e << ", J=" << J << ", délka " << psi_max/PI
              << "π (4 otočky)\n";
    std::cout << "  kontrolní bod P=(0.75, 0, 0.05), Γ=1\n\n";
    std::cout << "  segmentů N    krok Δψ      |v_ind|         v_z          Δ vs jemnější\n";
    std::cout << "  " << std::string(64, '-') << "\n";

    double prev = 0.0;
    for (int N : {2, 4, 8, 16, 32, 64, 128, 256, 512, 1024}) {
        std::vector<Vec3> fil;                     // navzorkuj šroubovici na N segmentů
        fil.reserve(N + 1);
        for (int k = 0; k <= N; ++k) {
            const double psi = psi_max * k / N;
            fil.push_back({r_e * std::cos(-psi), r_e * std::sin(-psi), -pitch * psi});
        }
        Vec3 v{};                                  // Σ Biot-Savart přes rovné segmenty
        for (std::size_t k = 0; k + 1 < fil.size(); ++k)
            v += segment_vel(P, fil[k], fil[k + 1]);
        const double mag = norm(v);
        char line[128];
        std::snprintf(line, sizeof line, "  %6d      %8.4f    %11.6f   %11.6f    %s\n",
                      N, psi_max / N, mag, v.z,
                      prev == 0.0 ? "-" : (std::abs(mag - prev) < 1e-5 ? "konverguje" : ""));
        std::cout << line;
        prev = mag;
    }
    // --- ROMBERG na SPOJITÉ funkci v(ψ) (parametrizovaný Biot-Savart, ne segmenty) ---
    // v(ψ) = (Γ/4π) · (dl/dψ × r) / |r|³ ,  r = P − x(ψ)
    // r_c = 0 → čistý 1/r³ (blízko píky, riziko dělení nulou); r_c > 0 → jádro víru.
    auto biot = [&](double psi, double rc) -> Vec3 {
        const Vec3 xf{ r_e * std::cos(psi), -r_e * std::sin(psi), -pitch * psi };  // bod šroubovice
        const Vec3 dl{ -r_e * std::sin(psi), -r_e * std::cos(psi), -pitch };       // tečna dl/dψ
        const Vec3 rv = P - xf;
        const double r2 = norm2(rv) + rc * rc;                    // + jádro → nikdy 0
        const double denom = 4.0 * PI * std::pow(r2, 1.5);
        return cross(dl, rv) * (1.0 / denom);
    };
    auto integrate = [&](double rc, long& ev) {
        return Vec3{ romberg([&](double p){ return biot(p, rc).x; }, 0.0, psi_max, ev),
                     romberg([&](double p){ return biot(p, rc).y; }, 0.0, psi_max, ev),
                     romberg([&](double p){ return biot(p, rc).z; }, 0.0, psi_max, ev) };
    };
    long e0 = 0, ec = 0;
    const Vec3 v0 = integrate(1e-6, e0);       // jen anti-dělení-nulou (skoro čistý 1/r³)
    const Vec3 vc = integrate(0.03, ec);       // fyzikální jádro r_c=0.03 (vyhlazeno)

    std::cout << "\n  ROMBERG (spojitá funkce v(ψ)):\n";
    std::cout << std::setprecision(6);
    std::cout << "     r_c=1e-6 (anti-nula):    |v| = " << norm(v0) << "   vyhodnocení = " << e0 << "\n";
    std::cout << "     r_c=0.03 (jádro víru):   |v| = " << norm(vc) << "   vyhodnocení = " << ec << "\n";
    std::cout << "\n  => Romberg integruje SPOJITÝ integrand — žádné rovné segmenty.\n"
                 "     Sedne na stejnou hodnotu; kolik vyhodnocení potřebuje ukazuje,\n"
                 "     jak moc ho blízké pole (1/r³ pík) brzdí.\n\n";
    return 0;
}

// Validace Rombergu: (1) integrály se známou hodnotou, (2) Biot-Savart na vírovém
// prstenci, kde je indukovaná rychlost ve středu analyticky v_z = Γ/(2R).
int run_romberg_validate() {
    std::cout << "\n=== VALIDACE ROMBERGA ===\n\n  1) Známé integrály:\n";
    auto rep = [](const char* nm, double got, double exact, long ev) {
        char line[128];
        std::snprintf(line, sizeof line, "     %-22s  Romberg=%.10f  exact=%.10f  err=%.1e  (%ld ev)\n",
                      nm, got, exact, std::abs(got - exact), ev);
        std::cout << line;
    };
    long e;
    e = 0; rep("int_0^pi sin x = 2", romberg([](double x){ return std::sin(x); }, 0.0, PI, e), 2.0, e);
    e = 0; rep("int_0^1 4/(1+x^2)=pi", romberg([](double x){ return 4.0/(1.0+x*x); }, 0.0, 1.0, e), PI, e);
    e = 0; rep("int_0^1 e^x = e-1", romberg([](double x){ return std::exp(x); }, 0.0, 1.0, e), std::exp(1.0)-1.0, e);
    e = 0; rep("int_0^1 x^7 = 1/8", romberg([](double x){ return std::pow(x,7); }, 0.0, 1.0, e), 0.125, e);
    // sin(x)/x — odstranitelná singularita v 0: nedělíme nulou, vrátíme limitu = 1
    e = 0; rep("int_0^1 sin(x)/x=Si(1)",
               romberg([](double x){ return x == 0.0 ? 1.0 : std::sin(x)/x; }, 0.0, 1.0, e),
               0.9460830703671830, e);

    std::cout << "\n  2) Biot-Savart na vírovém prstenci (R=1, Gamma=1, střed):\n"
                 "     analyticky  v_z = Gamma/(2R) = 0.5\n";
    const double R = 1.0;
    const Vec3 P{0.0, 0.0, 0.0};
    auto ring = [&](double t) -> Vec3 {                       // parametrizace prstence
        const Vec3 x{ R*std::cos(t), R*std::sin(t), 0.0 };
        const Vec3 dl{ -R*std::sin(t), R*std::cos(t), 0.0 };
        const Vec3 rv = P - x;
        return cross(dl, rv) * (1.0 / (4.0*PI*std::pow(norm2(rv), 1.5)));
    };
    long er = 0;
    const double vz_r = romberg([&](double t){ return ring(t).z; }, 0.0, 2.0*PI, er);
    const int Nseg = 2000;                                    // pro srovnání: součet segmentů
    std::vector<Vec3> fil; fil.reserve(Nseg+1);
    for (int k = 0; k <= Nseg; ++k) { const double t = 2.0*PI*k/Nseg; fil.push_back({R*std::cos(t), R*std::sin(t), 0.0}); }
    Vec3 vs{}; for (std::size_t k = 0; k+1 < fil.size(); ++k) vs += segment_vel(P, fil[k], fil[k+1]);
    char l1[128], l2[128];
    std::snprintf(l1, sizeof l1, "     Romberg    v_z = %.8f   err = %.1e   (%ld vyhodnocení)\n", vz_r, std::abs(vz_r-0.5), er);
    std::snprintf(l2, sizeof l2, "     segmenty   v_z = %.8f   err = %.1e   (%d segmentů)\n", vs.z, std::abs(vs.z-0.5), Nseg);
    std::cout << l1 << l2 << "\n";
    return 0;
}

// Ukázka DVOU indukovaných rychlostí po sekcích: axiální (a·Va) a tangenciální
// (a'·Ωr). Počítá je BEMT iterace a,a' (Adkinsův list).
int run_induced_demo() {
    constexpr double FT = 0.3048, MPH = 0.44704;
    Blade bl; bl.R = 2.875*FT; bl.r_hub = 0.5*FT; bl.B = 2;
    const std::vector<double> r_ft = {0.5,0.8958,1.2917,1.6875,2.0833,2.4792,2.875};
    const std::vector<double> c_ft = {0.3424,0.4605,0.4269,0.3569,0.2796,0.1913,0.02};
    const std::vector<double> b_dg = {58.3125,41.8645,32.2669,22.2978,18.7971,15.9619,13.8552};
    bl.twist.smooth=false; bl.chord.smooth=false;
    for (std::size_t i=0;i<r_ft.size();++i){ const double xi=r_ft[i]/2.875;
        bl.twist.knots.push_back(xi); bl.twist.vals.push_back(b_dg[i]*deg);
        bl.chord.knots.push_back(xi); bl.chord.vals.push_back(c_ft[i]*FT); }
    const double Va = 110.0*MPH, Om = 2.0*PI*2400.0/60.0, R = bl.R;
    Airfoil af; af.alpha0=-4.0*PI/180.0; af.cl_alpha=6.28;

    std::cout << "\n=== DVĚ INDUKOVANÉ RYCHLOSTI (BEMT a, a') — Adkinsův list ===\n";
    std::cout << "  Va=" << Va << " m/s,  ΩR=" << Om*R << " m/s\n\n";
    std::cout << "   r/R     axiální a·Va    tangenc. a'·Ωr     a        a'      φ[deg]\n";
    std::cout << "  " << std::string(64,'-') << "\n";
    for (double xi : {0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,0.98}) {
        const double r = xi*R, beta = bl.beta(r), c = bl.c(r);
        const double sigma = bl.B*c/(2.0*PI*r);
        double a=0, ap=0, phi=std::atan2(Va, Om*r);
        for (int it=0; it<200; ++it) {
            const double al = beta-phi, cl = af.cl(al), cd = af.cd(al);
            const double cph=std::cos(phi), sph=std::sin(phi);
            const double Cy = cl*cph - cd*sph, Cx = cl*sph + cd*cph;
            const double pt = std::atan2(Va*(1+a), Om*R*(1-ap)), s = std::max(1e-3,std::sin(pt));
            const double ft = 0.5*bl.B*(1.0-xi)/s;
            const double F = std::max(1e-3, (2.0/PI)*std::acos(std::min(1.0,std::exp(-ft))));
            const double K = Cy/(4*sph*sph), Kp = Cx/(4*cph*sph);
            double an = sigma*K/(F-sigma*K), apn = sigma*Kp/(F+sigma*Kp);
            if(!std::isfinite(an)||an<-0.7||an>5) an=a;
            if(!std::isfinite(apn)||apn<-0.7||apn>5) apn=ap;
            a=0.5*a+0.5*an; ap=0.5*ap+0.5*apn;
            const double pn=std::atan2(Va*(1+a), Om*r*(1-ap));
            if(std::abs(pn-phi)<1e-9){phi=pn;break;} phi=pn;
        }
        char line[160];
        std::snprintf(line,sizeof line,"  %5.2f   %10.3f m/s   %10.3f m/s   %7.4f  %7.4f   %6.2f\n",
                      xi, a*Va, ap*Om*r, a, ap, phi*180.0/PI);
        std::cout << line;
    }
    std::cout << "\n  => axiální = urychlení proudu (dělá tah), tangenciální = swirl (moment).\n\n";
    return 0;
}

// Porovnání VLM vs Adkins (BEMT) na STEJNÉM listu a STEJNÉM profilu, sweep J.
int run_compare() {
    // vymyšlený profil (rozumné charakteristiky)
    Fluid fl; fl.use_polar = true;
    fl.af.alpha0   = -2.0 * deg;   // mírné prohnutí (α0 = -2°)
    fl.af.cl_alpha = 6.0;          // sklon vztlakové čáry ~2π
    fl.af.cl_max   = 1.4;
    fl.af.cd_min   = 0.008;
    fl.af.cd_k     = 0.020;
    fl.af.cl_ref   = 0.4;

    // jednoduchý list: R=1 m, 3 listy, konst. geom. pitch P/D=1.0, tětiva c/R~0.10
    Blade bl; bl.R = 1.0; bl.r_hub = 0.15; bl.B = 3;
    bl.twist.smooth = false; bl.chord.smooth = false;
    const double P = 1.0 * 2.0 * bl.R;                 // pitch/diameter = 1.0
    for (double xi : {0.15, 0.36, 0.57, 0.78, 1.0}) {
        const double r = xi * bl.R;
        bl.twist.knots.push_back(xi); bl.twist.vals.push_back(std::atan(P / (2.0 * PI * r)));
        bl.chord.knots.push_back(xi); bl.chord.vals.push_back(0.10 * (0.6 + 0.5 * std::sin(PI * xi)) * bl.R);
    }
    const double Om = 2.0 * PI * 30.0, D = 2.0 * bl.R, n = Om / (2.0 * PI);

    std::cout << "\n=== VLM  vs  ADKINS (BEMT) — stejný list i profil, sweep J ===\n";
    std::cout << "  profil: α0=-2°, clα=6.0, cd=0.008+0.02(cl-0.4)²\n";
    std::cout << "  list:   R=1 m, B=3, P/D=1.0, c/R~0.10;  30 rev/s\n\n";
    std::cout << "     J      CT_vlm   CT_bemt    η_vlm    η_bemt     Δη\n";
    std::cout << "  " << std::string(56, '-') << "\n";
    for (double J = 0.4; J <= 1.201; J += 0.1) {
        Operating op; op.Va = J * n * D; op.Omega = Om;
        const Result rv = solve_case(bl, 14, 1, op, fl, WakeConfig{});   // VLM (lifting line + polára)
        const Result rb = solve_bemt(bl, op, fl);                        // Adkins BEMT
        char line[160];
        std::snprintf(line, sizeof line, "  %5.2f   %7.4f  %7.4f    %6.3f   %6.3f   %+6.3f\n",
                      J, rv.CT, rb.CT, rv.eta, rb.eta, rv.eta - rb.eta);
        std::cout << line;
    }
    std::cout << "\n  VLM = Biot-Savart úplav (globální matice) · BEMT = momentum a,a' (lokální)\n"
                 "  stejný profil → rozdíl = jen model indukce.\n\n";
    return 0;
}

// Cross-check: vezmi geometrii navrzenou tvym Python skriptem (Adkins/Larrabee
// design) a analyzuj ji nasim solverem. Musi vyjit ~jejich T=2522 N, eta=0.763.
int run_xcheck() {
    const std::vector<double> xi_d = {0.0476,0.1071,0.1667,0.2262,0.2857,0.3452,0.4048,0.4643,0.5238,0.5833,0.6429,0.7024,0.7619,0.8214,0.8810,0.9405,1.0000};
    const std::vector<double> c_d  = {0.0626,0.2355,0.3766,0.4435,0.4572,0.4431,0.4166,0.3856,0.3536,0.3220,0.2909,0.2601,0.2286,0.1952,0.1577,0.1106,0.0000};
    const std::vector<double> b_d  = {81.5669,67.6159,56.3445,47.6782,41.0877,36.0309,32.0852,28.9481,26.4083,24.3178,22.5714,21.0931,19.8272,18.7320,17.7758,16.9342,16.1880};

    Blade bl; bl.R = 1.05; bl.r_hub = 0.05; bl.B = 2;
    bl.twist.smooth = false; bl.chord.smooth = false;
    for (std::size_t i = 0; i < xi_d.size(); ++i) {
        bl.twist.knots.push_back(xi_d[i]); bl.twist.vals.push_back(b_d[i] * deg);
        bl.chord.knots.push_back(std::max(xi_d[i], bl.r_hub/bl.R)); bl.chord.vals.push_back(std::max(1e-4, c_d[i]));
    }
    Operating op; op.Va = 40.0; op.Omega = 2.0 * PI * (2100.0/60.0);

    // profil odpovidajici jejich designu: cl=0.5 @ alpha=4deg (=> clalpha=7.16), cd=eps*cl~0.0075
    Fluid fl; fl.use_polar = true;
    fl.af.alpha0 = 0.0; fl.af.cl_alpha = 0.5/(4.0*deg); fl.af.cl_max = 2.0;
    fl.af.cd_min = 0.0075; fl.af.cd_k = 0.0; fl.af.cl_ref = 0.0; fl.af.ta.clear();

    const Result rv = solve_case(bl, 17, 1, op, fl, WakeConfig{});
    const Result rb = solve_bemt(bl, op, fl);

    const double T_py = 2522.0, eta_py = 0.763;
    std::cout << "\n=== CROSS-CHECK — tvuj Python design -> nas solver ===\n" << std::fixed;
    std::cout << "  V=40 m/s, P=132 kW, 2 listy, R=1.05 m, 35 ot/s, profil cl=0.5@4deg\n\n";
    std::cout << std::setprecision(1);
    std::cout << "                    VLM        BEMT       tvuj Python\n";
    std::cout << "  tah T [N]      " << std::setw(8) << rv.T << "   " << std::setw(8) << rb.T
              << "   " << std::setw(8) << T_py << "\n";
    std::cout << std::setprecision(3);
    std::cout << "  ucinnost eta   " << std::setw(8) << rv.eta << "   " << std::setw(8) << rb.eta
              << "   " << std::setw(8) << eta_py << "\n";
    std::cout << std::setprecision(1);
    std::cout << "\n  BEMT vs Python: tah " << 100.0*(rb.T-T_py)/T_py << " %,  eta "
              << 100.0*(rb.eta-eta_py)/eta_py << " %\n";

    std::cout << "\n  cl(r) nas BEMT (design mel byt konst. 0.5):\n    r/R  ";
    for (std::size_t i = 0; i < rb.r_strip.size(); i += std::max<std::size_t>(1, rb.r_strip.size()/8))
        std::cout << std::setw(6) << std::setprecision(2) << rb.r_strip[i];
    std::cout << "\n    cl   ";
    for (std::size_t i = 0; i < rb.cl_strip.size(); i += std::max<std::size_t>(1, rb.cl_strip.size()/8))
        std::cout << std::setw(6) << std::setprecision(2) << rb.cl_strip[i];
    double s = 0; for (double c : rb.cl_strip) s += c;
    std::cout << "\n    prumer cl = " << std::setprecision(3) << s/rb.cl_strip.size() << "\n\n";
    return 0;
}

// Cross-check #2: geometrie z tveho ZUKOVSKEHO variacniho optima -> nas solver.
// Musi vyjit ~T=1185 N, eta=0.848, cl(r)~0.7.
int run_xcheck2() {
    const std::vector<double> xi_z = {0.3000,0.3368,0.3737,0.4105,0.4474,0.4842,0.5211,0.5579,0.5947,0.6316,0.6684,0.7053,0.7421,0.7789,0.8158,0.8526,0.8895,0.9263,0.9632,1.0000};
    const std::vector<double> b_z  = {46.1053,42.8392,39.9603,37.4151,35.1566,33.1446,31.3447,29.7280,28.2700,26.9500,25.7504,24.6565,23.6555,22.7367,21.8906,21.1094,20.3862,19.7148,19.0902,18.5077};
    const std::vector<double> c_z  = {0.1639,0.1708,0.1739,0.1741,0.1722,0.1688,0.1643,0.1592,0.1536,0.1478,0.1419,0.1360,0.1302,0.1246,0.1190,0.1137,0.1086,0.1037,0.0990,0.0945};

    Blade bl; bl.R = 0.9; bl.r_hub = 0.27; bl.B = 2;
    bl.twist.smooth = false; bl.chord.smooth = false;
    for (std::size_t i = 0; i < xi_z.size(); ++i) {
        bl.twist.knots.push_back(xi_z[i]); bl.twist.vals.push_back(b_z[i] * deg);
        bl.chord.knots.push_back(xi_z[i]); bl.chord.vals.push_back(c_z[i]);
    }
    Operating op; op.Va = 50.1; op.Omega = 2.0 * PI * (2100.0/60.0);

    Fluid fl; fl.use_polar = true;                         // jejich polara NACA4415-like
    fl.af.alpha0 = -4.3312500 * deg; fl.af.cl_alpha = 5.436; fl.af.cl_max = 2.0;
    fl.af.cd_min = 0.023 * 0.7; fl.af.cd_k = 0.0; fl.af.cl_ref = 0.0; fl.af.ta.clear();

    const Result rb = solve_bemt(bl, op, fl);
    const Result rv = solve_case(bl, 20, 1, op, fl, WakeConfig{});
    std::cout << std::fixed << "\n  DIAGNOSTIKA VLM — kde se sesypava cirkulace (cil: cl~0.7, alpha~6deg):\n    r/R   ";
    for (std::size_t i = 0; i < rv.r_strip.size(); i += 2)
        std::cout << std::setw(7) << std::setprecision(2) << rv.r_strip[i];
    std::cout << "\n    a[d] ";
    for (std::size_t i = 0; i < rv.alpha_strip.size(); i += 2)
        std::cout << std::setw(7) << std::setprecision(1) << rv.alpha_strip[i]/deg;
    std::cout << "\n    cl   ";
    for (std::size_t i = 0; i < rv.cl_strip.size(); i += 2)
        std::cout << std::setw(7) << std::setprecision(2) << rv.cl_strip[i];
    std::cout << "\n    G    ";
    for (std::size_t i = 0; i < rv.gamma_strip.size(); i += 2)
        std::cout << std::setw(7) << std::setprecision(2) << rv.gamma_strip[i];
    std::cout << "\n";
    const double T_py = 1184.8, eta_py = 0.848;
    std::cout << "\n=== CROSS-CHECK #2 — tvuj ZUKOVSKY variacni optimum -> nas solver ===\n" << std::fixed;
    std::cout << "  V=50.1 m/s, P=70 kW, 2 listy, R=0.9 m, 35 ot/s, polara NACA4415-like\n\n";
    std::cout << std::setprecision(1);
    std::cout << "                    VLM        nas BEMT   tvuj Zukovsky\n";
    std::cout << "  tah T [N]      " << std::setw(8) << rv.T << "   " << std::setw(8) << rb.T
              << "   " << std::setw(8) << T_py << "\n";
    std::cout << std::setprecision(3);
    std::cout << "  ucinnost eta   " << std::setw(8) << rv.eta << "   " << std::setw(8) << rb.eta
              << "   " << std::setw(8) << eta_py << "\n";
    std::cout << std::setprecision(1);
    std::cout << "\n  VLM  vs Zukovsky: tah " << 100.0*(rv.T-T_py)/T_py << " %,  eta "
              << 100.0*(rv.eta-eta_py)/eta_py << " %\n";
    std::cout << "  BEMT vs Zukovsky: tah " << 100.0*(rb.T-T_py)/T_py << " %,  eta "
              << 100.0*(rb.eta-eta_py)/eta_py << " %\n";
    std::cout << "\n  cl(r) nas BEMT (design mel byt konst. 0.7):\n    r/R  ";
    for (std::size_t i = 0; i < rb.r_strip.size(); i += std::max<std::size_t>(1, rb.r_strip.size()/8))
        std::cout << std::setw(6) << std::setprecision(2) << rb.r_strip[i];
    std::cout << "\n    cl   ";
    for (std::size_t i = 0; i < rb.cl_strip.size(); i += std::max<std::size_t>(1, rb.cl_strip.size()/8))
        std::cout << std::setw(6) << std::setprecision(2) << rb.cl_strip[i];
    double s = 0; for (double c : rb.cl_strip) s += c;
    std::cout << "\n    prumer cl = " << std::setprecision(3) << s/rb.cl_strip.size() << "\n\n";
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    const std::string_view mode = (argc > 1) ? argv[1] : "analyze";
    if (mode == "help" || mode == "--help" || mode == "-h") { print_usage(); return 0; }
    std::error_code ec; std::filesystem::create_directories("out", ec);  // ensure out/ exists
    Case cs;
    // design point: J = Va/(n D). Va=30, D=2 => n=25 rev/s for J=0.6
    cs.op.Va = 30.0;
    cs.op.Omega = 2.0 * PI * 25.0;   // 157.08 rad/s

    // optional: "free" enables the relaxed (iterated) wake
    for (int i = 1; i < argc; ++i)
        if (std::string_view(argv[i]) == "free") cs.wake = WakeMode::Relaxed;

    if (mode == "design") {
        // real case: D=1.6 m, 2000 rpm, 100 kW, 200 km/h, cd/cl≈0.02
        Case d = cs;
        d.R = 0.8; d.r_hub = 0.10; d.B = 3;
        d.op.Va = 200.0 / 3.6;              // 55.56 m/s
        d.op.Omega = 2.0 * PI * 2000.0 / 60.0;  // 209.44 rad/s
        d.fl.cd0 = 0.007; d.fl.k = 0.013;   // tuned so cd/cl ≈ 0.02 near design
        return run_design(d, 100.0e3);
    }
    if (mode == "thrust") {
        // same operating point, but design for an exact required thrust
        Case d = cs;
        d.R = 0.8; d.r_hub = 0.10; d.B = 3;
        d.op.Va = 200.0 / 3.6;
        d.op.Omega = 2.0 * PI * 2000.0 / 60.0;
        d.fl.cd0 = 0.007; d.fl.k = 0.013;
        double T_target = 1200.0;                          // default
        if (argc > 2 && std::string_view(argv[2]) != "free") {
            char* end = nullptr;
            const double v = std::strtod(argv[2], &end);
            if (end == argv[2] || *end != '\0' || v <= 0.0) {
                std::cerr << "! neplatný tah '" << argv[2]
                          << "' — zadej kladné číslo v N (nebo 'free')\n";
                return 1;
            }
            T_target = v;
        }
        return run_thrust(d, T_target);
    }
    if (mode == "wake") return run_wake_demo();
    if (mode == "rvalid") return run_romberg_validate();
    if (mode == "induced") return run_induced_demo();
    if (mode == "validate") return run_validate();
    if (mode == "compare") return run_compare();
    if (mode == "xcheck") return run_xcheck();
    if (mode == "xcheck2") return run_xcheck2();
    if (mode == "optimize") return run_optimize(cs);
    return run_analyze(cs);
}
