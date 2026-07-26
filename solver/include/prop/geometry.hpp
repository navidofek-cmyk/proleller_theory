// geometry.hpp — propeller blade parametrization and vortex-lattice construction.
//
// Frame:  z = shaft axis (thrust / flight direction, +z).
//         Blades rotate about +z with rate Omega (right-hand => motion along +e_t).
//         e_r = (cos φ, sin φ, 0)   radial (root->tip)
//         e_t = (-sin φ, cos φ, 0)  tangential (direction of blade motion)
//         Prescribed helical wake trails downstream toward -z with pitch Va/Omega.
#pragma once
#include "vec3.hpp"
#include <vector>
#include <cmath>
#include <numbers>
#include <functional>
#include <algorithm>

namespace prop {

inline constexpr double PI = std::numbers::pi;

// Radial distribution sampled at NC control stations in [r_hub/R, 1], linearly
// interpolated. Used for both twist (beta, radians) and chord (c/R).
struct Distribution {
    std::vector<double> knots;  // radial fractions xi = r/R, ascending
    std::vector<double> vals;   // value at each knot / Bezier control point
    bool smooth = false;        // false = piecewise-linear; true = Bezier (control points)

    double at(double xi) const {
        if (knots.empty()) return 0.0;
        if (smooth) return bezier(xi);
        if (xi <= knots.front()) return vals.front();
        if (xi >= knots.back())  return vals.back();
        for (std::size_t i = 1; i < knots.size(); ++i) {
            if (xi <= knots[i]) {
                const double t = (xi - knots[i-1]) / (knots[i] - knots[i-1]);
                return vals[i-1] + t * (vals[i] - vals[i-1]);
            }
        }
        return vals.back();
    }

    // Bezier curve over the control values (De Casteljau), parameter t in [0,1]
    // mapped across [knots.front(), knots.back()]. Smooth by construction; passes
    // through the first and last control points (hub & tip exact).
    double bezier(double xi) const {
        const double a = knots.front(), b = knots.back();
        double t = (b > a) ? (xi - a) / (b - a) : 0.0;
        t = std::clamp(t, 0.0, 1.0);
        std::vector<double> p(vals);
        for (std::size_t k = 1; k < p.size(); ++k)
            for (std::size_t i = 0; i + k < p.size(); ++i)
                p[i] = p[i] * (1.0 - t) + p[i + 1] * t;
        return p.empty() ? 0.0 : p[0];
    }
};

struct Blade {
    double R      = 1.0;     // tip radius [m]
    double r_hub  = 0.15;    // hub radius fraction * R start [m]
    int    B      = 3;       // number of blades
    Distribution twist;      // beta(r) [rad] from rotation plane
    Distribution chord;      // c(r) [m]

    double beta(double r)  const { return twist.at(r / R); }
    double c(double r)     const { return chord.at(r / R); }
};

// One lattice panel = one horseshoe vortex.
struct Panel {
    Vec3 boundA, boundB;     // bound vortex endpoints (1/4-chord of the panel strip)
    Vec3 cp;                 // control point (3/4-chord, mid-span)
    Vec3 normal;            // unit surface normal (suction side, +z-ish)
    Vec3 rmid;               // position of bound-vortex midpoint
    double dr = 0.0;         // radial width of the strip [m]
    double cpanel = 0.0;     // chordwise extent of this panel [m]
    double r = 0.0;          // mid radius [m]
    // Full horseshoe filament as an ordered polyline: wake_in -> boundA -> boundB -> wake_out
    std::vector<Vec3> filament;
};

struct Mesh {
    std::vector<Panel> panels;
    int Nr = 0, Mc = 0, B = 0;
    int size() const { return static_cast<int>(panels.size()); }
};

// Build a point on the blade surface: radius r, chordwise fraction f in [0,1]
// (0 = leading edge, 1 = trailing edge). Quarter-chord line is the pitch axis.
inline Vec3 blade_point(const Blade& bl, double phi0, double r, double f) {
    const Vec3 e_r{std::cos(phi0), std::sin(phi0), 0.0};
    const Vec3 e_t{-std::sin(phi0), std::cos(phi0), 0.0};
    const Vec3 e_z{0.0, 0.0, 1.0};
    const double beta = bl.beta(r);
    // chord direction LE->TE: trailing (-e_t) and, for positive pitch, toward -z.
    const Vec3 chat = (e_t * -std::cos(beta)) + (e_z * -std::sin(beta));
    const double c = bl.c(r);
    return e_r * r + chat * ((f - 0.25) * c);
}

// Append a prescribed helical wake filament trailing from `start` at radius r_e,
// azimuth phi0, into `out` (age increasing). Downstream is -z.
inline void helical_wake(std::vector<Vec3>& out, double phi0, double r_e,
                         double pitch_per_rad, double psi_max, int nseg,
                         double contraction) {
    for (int k = 1; k <= nseg; ++k) {
        const double psi = psi_max * static_cast<double>(k) / nseg;
        const double th  = phi0 - psi;                       // blade swept azimuth
        const double rw  = r_e * (1.0 - contraction * (1.0 - std::exp(-psi / 2.4)));
        out.push_back({rw * std::cos(th), rw * std::sin(th), -pitch_per_rad * psi});
    }
    // Semi-infinite closure: extend far downstream along the last tangent-ish axis.
    if (!out.empty()) {
        Vec3 last = out.back();
        out.push_back({last.x, last.y, last.z - 40.0 * pitch_per_rad * PI});
    }
}

// Assemble the full lattice for a given operating point (needs Va, Omega to set
// the wake pitch). Nr radial panels, Mc chordwise panels, B blades.
inline Mesh build_mesh(const Blade& bl, int Nr, int Mc, double Va, double Omega,
                       int wake_seg = 60, double psi_max = 6.0 * PI,
                       double contraction = 0.10, double pitch_override = -1.0) {
    Mesh mesh;
    mesh.Nr = Nr; mesh.Mc = Mc; mesh.B = bl.B;
    // Prescribed pitch = Va/Omega; a relaxed (free) wake overrides it with the
    // pitch implied by the induced inflow (see solve_case in vlm.hpp).
    const double pitch = (pitch_override > 0.0) ? pitch_override
                       : ((Omega > 1e-9) ? Va / Omega : bl.R);  // axial advance per rad

    for (int b = 0; b < bl.B; ++b) {
        const double phi0 = 2.0 * PI * b / bl.B;
        for (int i = 0; i < Nr; ++i) {
            const double r_in  = bl.r_hub + (bl.R - bl.r_hub) * i / Nr;
            const double r_out = bl.r_hub + (bl.R - bl.r_hub) * (i + 1) / Nr;
            const double r_mid = 0.5 * (r_in + r_out);
            for (int m = 0; m < Mc; ++m) {
                const double f_bound = (m + 0.25) / Mc;
                const double f_ctrl  = (m + 0.75) / Mc;
                const double f_le    = static_cast<double>(m) / Mc;
                const double f_te    = static_cast<double>(m + 1) / Mc;

                Panel p;
                p.boundA = blade_point(bl, phi0, r_in,  f_bound);
                p.boundB = blade_point(bl, phi0, r_out, f_bound);
                p.cp     = blade_point(bl, phi0, r_mid, f_ctrl);
                p.rmid   = (p.boundA + p.boundB) * 0.5;
                p.r      = r_mid;
                p.dr     = r_out - r_in;
                p.cpanel = bl.c(r_mid) / Mc;

                // normal from panel edge vectors (auto-includes twist)
                const Vec3 d_span  = blade_point(bl, phi0, r_out, f_ctrl)
                                   - blade_point(bl, phi0, r_in,  f_ctrl);
                const Vec3 d_chord = blade_point(bl, phi0, r_mid, f_te)
                                   - blade_point(bl, phi0, r_mid, f_le);
                Vec3 n = normalized(cross(d_span, d_chord));
                if (n.z < 0) n = n * -1.0;     // suction side toward +z
                p.normal = n;

                // Horseshoe as ONE continuous filament, integrated from the panel's
                // straight (bound) part outward into the spiral:
                //   wake_in(reversed) -> boundA -> boundB -> wake_out
                // The straight bound segment A->B and the helical trailing legs are
                // the same polyline, so Biot-Savart sums seamlessly across them.
                std::vector<Vec3> wa, wb;
                helical_wake(wa, phi0, r_in,  pitch, psi_max, wake_seg, contraction);
                helical_wake(wb, phi0, r_out, pitch, psi_max, wake_seg, contraction);
                auto& fil = p.filament;
                fil.reserve(wa.size() + wb.size() + 2);
                for (auto it = wa.rbegin(); it != wa.rend(); ++it) fil.push_back(*it);
                fil.push_back(p.boundA);
                fil.push_back(p.boundB);
                for (const auto& w : wb) fil.push_back(w);

                mesh.panels.push_back(std::move(p));
            }
        }
    }
    return mesh;
}

} // namespace prop
