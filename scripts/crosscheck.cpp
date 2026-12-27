// Independent zero-dependency C++17 RK4 integrator for PC-111 cross-checks:
// 1. Peebles-Vilenkin (astro-ph/9810509) inverse-power late-time quintessence ODE
// 2. Alpha-attractor Exp-model-I & Exp-model-II late-time quintessence ODE
// 3. Kaneta-Oda-Yoshimura (arXiv:2503.02409v2) eJBD right-branch late-time ODE
//    and exact Dicke superradiance master equation (Eq. 91) for J = 10, 25, 50, 100
// 4. Logarithmic-QI (arXiv:2402.04316 Eq. 4.12) inflationary slow-roll & e-fold quadrature
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

struct State2 {
    double phi;
    double dphi; // dphi / dN where N = ln(a)
};

// Generic flat FLRW scalar field + matter + radiation ODE in N = ln(a):
// phi'' + (3 - epsH) phi' + (1/E^2) (dV/dphi / (3 H0^2)) = 0
// with E^2 = (Omega_r e^{-4N} + Omega_m e^{-3N} + v(phi)) / (1 - phi'^2 / 6)
// and 3 - epsH = 3 - 0.5*phi'^2 - (2*Omega_r e^{-4N} + 1.5*Omega_m e^{-3N}) / E^2.
template <typename PotFn, typename DPotFn>
State2 integrate_quintessence(
    double N_start, double N_end, int steps,
    double phi0, double dphi0,
    double Om, double Or,
    PotFn v_fn, DPotFn dv_fn,
    double& out_E_end, double& out_w_end, double& out_OmPhi_end
) {
    auto rhs = [&](double N, const State2& s) -> State2 {
        double e3 = std::exp(-3.0 * N);
        double e4 = e3 * std::exp(-N);
        double vp = v_fn(s.phi);
        double dvp = dv_fn(s.phi);
        double denom = 1.0 - s.dphi * s.dphi / 6.0;
        double E2 = (Or * e4 + Om * e3 + vp) / denom;
        double three_minus_epsH = 3.0 - 0.5 * s.dphi * s.dphi - (2.0 * Or * e4 + 1.5 * Om * e3) / E2;
        double ddphi = -three_minus_epsH * s.dphi - dvp / E2;
        return {s.dphi, ddphi};
    };

    double h = (N_end - N_start) / static_cast<double>(steps);
    State2 s{phi0, dphi0};
    double N = N_start;
    for (int i = 0; i < steps; ++i) {
        State2 k1 = rhs(N, s);
        State2 s2{s.phi + 0.5 * h * k1.phi, s.dphi + 0.5 * h * k1.dphi};
        State2 k2 = rhs(N + 0.5 * h, s2);
        State2 s3{s.phi + 0.5 * h * k2.phi, s.dphi + 0.5 * h * k2.dphi};
        State2 k3 = rhs(N + 0.5 * h, s3);
        State2 s4{s.phi + h * k3.phi, s.dphi + h * k3.dphi};
        State2 k4 = rhs(N + h, s4);
        s.phi += (h / 6.0) * (k1.phi + 2.0 * k2.phi + 2.0 * k3.phi + k4.phi);
        s.dphi += (h / 6.0) * (k1.dphi + 2.0 * k2.dphi + 2.0 * k3.dphi + k4.dphi);
        N += h;
    }
    double e3 = std::exp(-3.0 * N_end);
    double e4 = e3 * std::exp(-N_end);
    double vp = v_fn(s.phi);
    double E2 = (Or * e4 + Om * e3 + vp) / (1.0 - s.dphi * s.dphi / 6.0);
    double kin = E2 * s.dphi * s.dphi / 6.0;
    out_E_end = std::sqrt(E2);
    out_w_end = (kin - vp) / (kin + vp);
    out_OmPhi_end = (kin + vp) / E2;
    return s;
}

// Integrate Dicke master equation (using correct J = N_s / 2):
// dP_M / dtau = (J - M)(J + M + 1) P_{M+1} - (J + M)(J - M + 1) P_M, tau = Gamma_B * t
// Returns peak time tau_peak and peak normalized flux I_max / J^2.
void run_dicke(int J, double& tau_peak, double& peak_flux_norm, double& final_sum, double& final_P_minusJ) {
    int dim = 2 * J + 1;
    std::vector<double> P(dim, 0.0);
    P[dim - 1] = 1.0; // M = +J initially (index = M + J)

    auto rhs = [&](const std::vector<double>& y, std::vector<double>& dy) {
        for (int idx = 0; idx < dim; ++idx) {
            int M = idx - J;
            double gain = 0.0;
            if (idx + 1 < dim) {
                int Mp = M + 1;
                double c_in = static_cast<double>(J + Mp) * static_cast<double>(J - Mp + 1);
                gain = c_in * y[idx + 1];
            }
            double c_out = static_cast<double>(J + M) * static_cast<double>(J - M + 1);
            dy[idx] = gain - c_out * y[idx];
        }
    };

    double tau_end = 1.2 * std::log(2.0 * J + 1.0) / static_cast<double>(J);
    int steps = 20000;
    double dt = tau_end / static_cast<double>(steps);
    std::vector<double> k1(dim), k2(dim), k3(dim), k4(dim), tmp(dim);
    tau_peak = 0.0;
    peak_flux_norm = -1.0;
    double tau = 0.0;
    for (int s = 0; s < steps; ++s) {
        rhs(P, k1);
        double flux = 0.0;
        for (int idx = 0; idx < dim; ++idx) flux -= static_cast<double>(idx - J) * k1[idx];
        flux /= (static_cast<double>(J) * static_cast<double>(J));
        if (flux > peak_flux_norm) {
            peak_flux_norm = flux;
            tau_peak = tau;
        }
        for (int i = 0; i < dim; ++i) tmp[i] = P[i] + 0.5 * dt * k1[i];
        rhs(tmp, k2);
        for (int i = 0; i < dim; ++i) tmp[i] = P[i] + 0.5 * dt * k2[i];
        rhs(tmp, k3);
        for (int i = 0; i < dim; ++i) tmp[i] = P[i] + dt * k3[i];
        rhs(tmp, k4);
        for (int i = 0; i < dim; ++i) P[i] += (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        tau += dt;
    }
    final_sum = 0.0;
    for (double v : P) final_sum += v;
    final_P_minusJ = P[0];
}

int main() {
    std::cout << std::setprecision(15);
    const double Om = 0.305, Or = 9.0e-5;
    const double N0 = -std::log(1.0 + 1.0e5);
    const int steps = 50000;

    // 1. Peebles-Vilenkin alpha=4 inverse-power tail: v(phi) = V0_norm * phi^{-4}, frozen at phi_f = 20.0
    {
        double phi_f = 20.0;
        double v0 = (1.0 - Om - Or) * std::pow(phi_f, 4.0);
        double E, w, Op;
        State2 sf = integrate_quintessence(N0, 0.0, steps, phi_f, 0.0, Om, Or,
            [&](double x) { return v0 * std::pow(x, -4.0); },
            [&](double x) { return (-12.0) * v0 * std::pow(x, -5.0); },
            E, w, Op);
        std::cout << "PV_A4 " << sf.phi << " " << sf.dphi << " " << E << " " << w << " " << Op << "\n";
    }

    // 2. Exp-model-I: alpha=5/3, phi_f = -2.0, gamma=120
    {
        double alpha = 5.0 / 3.0, gamma = 120.0, phi_f = -2.0;
        double sq = std::sqrt(6.0 * alpha);
        double base_f = std::exp(gamma * (std::tanh(phi_f / sq) - 1.0));
        double c0 = (1.0 - Om - Or) / base_f;
        auto v_fn = [&](double x) { return c0 * std::exp(gamma * (std::tanh(x / sq) - 1.0)); };
        auto dv_fn = [&](double x) {
            double ch = std::cosh(x / sq);
            return 3.0 * (v_fn(x) * gamma / (sq * ch * ch));
        };
        double E, w, Op;
        State2 sf = integrate_quintessence(N0, 0.0, steps, phi_f, 0.0, Om, Or, v_fn, dv_fn, E, w, Op);
        std::cout << "EXP1_A53 " << sf.phi << " " << sf.dphi << " " << E << " " << w << " " << Op << "\n";
    }

    // 3. Exp-model-II: alpha=7/3, phi_f = -3.0, gamma=120
    {
        double alpha = 7.0 / 3.0, gamma = 120.0, phi_f = -3.0;
        double sq = std::sqrt(6.0 * alpha);
        auto shape = [&](double x) {
            double t = std::tanh(x / sq) + 1.0;
            return std::expm1(gamma * t);
        };
        double c0 = (1.0 - Om - Or) / shape(phi_f);
        auto v_fn = [&](double x) { return c0 * shape(x); };
        auto dv_fn = [&](double x) {
            double t = std::tanh(x / sq) + 1.0;
            double ch = std::cosh(x / sq);
            return 3.0 * (c0 * std::exp(gamma * t) * gamma / (sq * ch * ch));
        };
        double E, w, Op;
        State2 sf = integrate_quintessence(N0, 0.0, steps, phi_f, 0.0, Om, Or, v_fn, dv_fn, E, w, Op);
        std::cout << "EXP2_A73 " << sf.phi << " " << sf.dphi << " " << E << " " << w << " " << Op << "\n";
    }

    // 4. KOY25 right-branch tail: v(x) = c0 * x^2 * exp(-gamma_x * x), gamma_x = 0.5, x_f = 10.0
    {
        double gx = 0.5, xf = 10.0;
        double c0 = (1.0 - Om - Or) / (xf * xf * std::exp(-gx * xf));
        auto v_fn = [&](double x) { return c0 * x * x * std::exp(-gx * x); };
        auto dv_fn = [&](double x) { return 3.0 * (v_fn(x) * (2.0 / x - gx)); };
        double E, w, Op;
        State2 sf = integrate_quintessence(N0, 0.0, steps, xf, 0.0, Om, Or, v_fn, dv_fn, E, w, Op);
        std::cout << "KOY25_G05 " << sf.phi << " " << sf.dphi << " " << E << " " << w << " " << Op << "\n";
    }

    // 5. Log-QI (arXiv:2402.04316 Eq. 4.12): exact slow-roll N_e=50, 60 quadrature (V = V0 ln(1+x^2))
    {
        auto eps_fn = [](double x) {
            double u = 2.0 * x / ((1.0 + x * x) * std::log(1.0 + x * x));
            return 0.5 * u * u;
        };
        // Bisect x_end where eps=1
        double lo = 0.2, hi = 3.0;
        for (int i = 0; i < 100; ++i) {
            double mid = 0.5 * (lo + hi);
            if (eps_fn(mid) > 1.0) lo = mid; else hi = mid;
        }
        double xe = 0.5 * (lo + hi);
        auto integ = [&](double xs) {
            int n = 4000;
            double hh = (xs - xe) / n;
            double sum = 0.0;
            for (int i = 0; i <= n; ++i) {
                double u = xe + i * hh;
                double f = ((1.0 + u * u) / (2.0 * u)) * std::log(1.0 + u * u);
                sum += ((i == 0 || i == n) ? 1.0 : (i % 2 == 1 ? 4.0 : 2.0)) * f;
            }
            return sum * hh / 3.0;
        };
        for (double Nt : {50.0, 60.0}) {
            double a = xe + 1e-6, b = 15.0;
            for (int i = 0; i < 100; ++i) {
                double mid = 0.5 * (a + b);
                if (integ(mid) < Nt) a = mid; else b = mid;
            }
            double xs = 0.5 * (a + b);
            double e = eps_fn(xs);
            double L = std::log(1.0 + xs * xs);
            double et = (2.0 * (1.0 - xs * xs) / ((1.0 + xs * xs) * (1.0 + xs * xs))) / L;
            double ns = 1.0 - 6.0 * e + 2.0 * et;
            double r = 16.0 * e;
            std::cout << "LOGQI_N" << static_cast<int>(Nt) << " " << xe << " " << xs << " " << ns << " " << r << "\n";
        }
    }

    // 6. Dicke master equation peak times for J = 10, 25, 50, 100
    for (int J : {10, 25, 50, 100}) {
        double tp = 0.0, fmax = 0.0, fsum = 0.0, pmj = 0.0;
        run_dicke(J, tp, fmax, fsum, pmj);
        std::cout << "DICKE_J" << J << " " << tp << " " << fmax << " " << fsum << " " << pmj << "\n";
    }
    return 0;
}
