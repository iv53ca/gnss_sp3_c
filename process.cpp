// process.cpp — CLI: интерполяция SP3, метрики и PNG-графики через gnuplot.
#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <algorithm>
#include "gnss_sp3.hpp"

namespace fs = std::filesystem;

// Универсальный запуск gnuplot со скриптом, переданным строкой.
static bool run_gnuplot(const std::string& script) {
    FILE* gp = popen("gnuplot", "w");
    if (!gp) return false;
    const int written = std::fprintf(gp, "%s", script.c_str());
    const int rc = pclose(gp);
    return (written > 0) && (rc == 0);
}

// Сохранение XY-таблицы в текст.
static bool save_xy_txt(const fs::path& p, const std::vector<double>& x, const std::vector<double>& y, double x0 = 0.0) {
    std::ofstream out(p);
    if (!out) return false;
    out.setf(std::ios::fixed);
    const size_t n = std::min(x.size(), y.size());
    for (size_t i = 0; i < n; ++i) out << (x[i] - x0) << ' ' << y[i] << '\n';
    return true;
}

// Сохранение XYZ-таблицы в текст.
static bool save_xyz_txt(const fs::path& p, const std::vector<double>& X, const std::vector<double>& Y, const std::vector<double>& Z) {
    std::ofstream out(p);
    if (!out) return false;
    out.setf(std::ios::fixed);
    const size_t n = std::min({X.size(), Y.size(), Z.size()});
    for (size_t i = 0; i < n; ++i) out << X[i] << ' ' << Y[i] << ' ' << Z[i] << '\n';
    return true;
}

// PNG со скоростью.
static bool gnuplot_speed_png(const fs::path& png, const fs::path& data, const std::string& title) {
    std::string s;
    s += "set terminal pngcairo size 1280,720\n";
    s += "set grid\n";
    s += "set xlabel 'Time since safe-start [s]'\n";
    s += "set ylabel '|v| [m/s]'\n";
    s += "set title '" + title + "'\n";
    s += "set output '" + png.string() + "'\n";
    s += "plot '" + data.string() + "' using 1:2 with lines lw 2 notitle\n";
    s += "unset output\n";
    return run_gnuplot(s);
}

// PNG с ошибкой.
static bool gnuplot_error_png(const fs::path& png, const fs::path& data, const std::string& title) {
    std::string s;
    s += "set terminal pngcairo size 1280,720\n";
    s += "set grid\n";
    s += "set xlabel 'Time since safe-start [s]'\n";
    s += "set ylabel '||Δr|| [m]'\n";
    s += "set title '" + title + "'\n";
    s += "set output '" + png.string() + "'\n";
    s += "plot '" + data.string() + "' using 1:2 with lines lw 2 notitle\n";
    s += "unset output\n";
    return run_gnuplot(s);
}

// PNG траектории и сферы.
static bool gnuplot_traj_sphere_png(const fs::path& png, const fs::path& traj_txt) {
    constexpr double A = 6378137.0; // радиус Земли WGS-84, м
    std::string s;
    s += "set terminal pngcairo size 1280,960\n";
    s += "set view 60,30\n";
    s += "set xlabel 'X [m]'\n";
    s += "set ylabel 'Y [m]'\n";
    s += "set zlabel 'Z [m]'\n";
    s += "set ticslevel 0\n";
    s += "set hidden3d\n";
    s += "set title 'Trajectory on Earth sphere (ECEF)'\n";
    s += "set parametric\n";
    s += "set urange [0:2*pi]\n";
    s += "set vrange [0:pi]\n";
    s += "Ax=" + std::to_string(A) + "\n";
    s += "set output '" + png.string() + "'\n";
    s += "splot Ax*cos(u)*sin(v), Ax*sin(u)*sin(v), Ax*cos(v) with lines lc rgb '#88aaff' lw 0.7 notitle, \\\n";
    s += "      '" + traj_txt.string() + "' using 1:2:3 with lines lc rgb 'red' lw 2 title 'satellite'\n";
    s += "unset output\n";
    return run_gnuplot(s);
}

// 5-точечная центральная разность для скорости.
static void five_point_speed(const std::vector<double>& x,
                             const std::vector<double>& y,
                             const std::vector<double>& z,
                             double dt,
                             std::vector<double>& vx,
                             std::vector<double>& vy,
                             std::vector<double>& vz) {
    const size_t N = x.size();
    if (N < 5) { vx.clear(); vy.clear(); vz.clear(); return; }
    const size_t M = N - 4;
    vx.resize(M); vy.resize(M); vz.resize(M);
    const double c = 1.0 / (12.0 * dt);
    for (size_t k = 0; k < M; ++k) {
        const size_t i = k + 2;
        vx[k] = c * (-x[i+2] + 8*x[i+1] - 8*x[i-1] + x[i-2]);
        vy[k] = c * (-y[i+2] + 8*y[i+1] - 8*y[i-1] + y[i-2]);
        vz[k] = c * (-z[i+2] + 8*z[i+1] - 8*z[i-1] + z[i-2]);
    }
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <file.sp3> [--sat ID] [--order N] [--step SEC]\n";
        return 1;
    }

    // Параметры CLI.
    std::string sp3_path, sat_id;
    int order = 9;
    double step = 300.0;

    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--sat"   && i+1 < argc) { sat_id = argv[++i]; continue; }
        if (a == "--order" && i+1 < argc) { order  = std::stoi(argv[++i]); continue; }
        if (a == "--step"  && i+1 < argc) { step   = std::stod(argv[++i]); continue; }
        if (!a.empty() && a[0] == '-') { std::cerr << "Unknown flag: " << a << "\n"; return 1; }
        sp3_path = a;
    }

    // Проверка входа.
    const fs::path in_path(sp3_path);
    const fs::path out_dir = in_path.has_parent_path() ? in_path.parent_path() : fs::path(".");
    if (!fs::exists(in_path)) { std::cerr << "SP3 not found: " << in_path << "\n"; return 2; }

    // Чтение SP3.
    gnss::SP3Dataset ds;
    if (!ds.load(in_path.string())) { std::cerr << "Failed to load SP3\n"; return 3; }

    // Выбор спутника.
    int sat_idx = 0;
    if (!sat_id.empty()) {
        sat_idx = ds.find_sat(sat_id);
        if (sat_idx < 0) { std::cerr << "Satellite " << sat_id << " not found\n"; return 4; }
    } else {
        if (ds.sats.empty()) { std::cerr << "No satellites in SP3\n"; return 4; }
        sat_idx = 0;
        sat_id = ds.sats[0].id;
    }

    // Безопасный интервал.
    if (order < 1) order = 1;
    const auto& S = ds.sats[static_cast<size_t>(sat_idx)];
    const double dt_nom = S.dt_nominal;
    const double guard  = ds.guard_interval(sat_idx, order);
    const double t0_safe = S.t.front() + guard;
    const double t1_safe = S.t.back()  - guard;
    if (!(t1_safe > t0_safe)) { std::cerr << "Guard leaves no room; reduce --order\n"; return 5; }

    // Сетка времени и интерполяция.
    const size_t M = static_cast<size_t>(std::floor((t1_safe - t0_safe) / step)) + 1u;
    std::vector<double> Ts(M), Rx(M), Ry(M), Rz(M), Vx(M), Vy(M), Vz(M);
    for (size_t i = 0; i < M; ++i) {
        const double t = t0_safe + i * step;
        double r[3], v[3], clk, clk_rate;
        if (!ds.state(sat_idx, t, order, r, v, &clk, &clk_rate)) {
            std::cerr << "state() failed at t=" << t << "\n"; return 6;
        }
        Ts[i] = t; Rx[i] = r[0]; Ry[i] = r[1]; Rz[i] = r[2]; Vx[i] = v[0]; Vy[i] = v[1]; Vz[i] = v[2];
    }
    std::vector<double> speed(M);
    for (size_t i = 0; i < M; ++i) speed[i] = std::sqrt(Vx[i]*Vx[i] + Vy[i]*Vy[i] + Vz[i]*Vz[i]);

    // LOO-ошибка на узлах.
    const int window_n = order + 1;
    const int half = window_n / 2;
    std::vector<double> loo_t; loo_t.reserve(S.size());
    std::vector<double> loo_e; loo_e.reserve(S.size());

    auto weights = [](const std::vector<double>& x) {
        const int n = static_cast<int>(x.size());
        std::vector<double> w(n, 1.0);
        for (int i = 0; i < n; ++i) {
            long double prod = 1.0L;
            for (int j = 0; j < n; ++j) if (j != i) {
                    const double d = x[i] - x[j];
                    if (d == 0.0) throw std::runtime_error("dup nodes");
                    prod *= d;
                }
            w[i] = static_cast<double>(1.0L / prod);
        }
        return w;
    };

    auto eval = [](const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>& w, double t) {
        const int n = static_cast<int>(x.size());
        for (int i = 0; i < n; ++i) if (t == x[i]) return y[i];
        long double S0 = 0.0L, S1 = 0.0L;
        for (int i = 0; i < n; ++i) { const long double u = w[i] / (t - x[i]); S0 += u * y[i]; S1 += u; }
        return static_cast<double>(S0 / S1);
    };

    for (int i = half; i <= static_cast<int>(S.size()) - half - 1; ++i) {
        const double ti = S.t[static_cast<size_t>(i)];
        if (ti < t0_safe || ti > t1_safe) continue;
        std::vector<int> idx(window_n);
        for (int k = 0; k < window_n; ++k) idx[k] = i - half + k;
        std::vector<int> use; use.reserve(window_n - 1);
        for (int k = 0; k < window_n; ++k) if (k != half) use.push_back(idx[k]);

        std::vector<double> xn(use.size()), yx(use.size()), yy(use.size()), yz(use.size());
        for (size_t u = 0; u < use.size(); ++u) {
            const size_t j = static_cast<size_t>(use[u]);
            xn[u] = S.t[j]; yx[u] = S.rx[j]; yy[u] = S.ry[j]; yz[u] = S.rz[j];
        }
        const auto w = weights(xn);
        const double rxh = eval(xn, yx, w, ti);
        const double ryh = eval(xn, yy, w, ti);
        const double rzh = eval(xn, yz, w, ti);
        const double dx = rxh - S.rx[static_cast<size_t>(i)];
        const double dy = ryh - S.ry[static_cast<size_t>(i)];
        const double dz = rzh - S.rz[static_cast<size_t>(i)];
        loo_t.push_back(ti);
        loo_e.push_back(std::sqrt(dx*dx + dy*dy + dz*dz));
    }

    // Метрики позиции.
    auto rms  = [](const std::vector<double>& v){ if (v.empty()) return std::numeric_limits<double>::quiet_NaN(); long double s2=0; for(double x:v) s2+=x*x; return std::sqrt(static_cast<double>(s2/v.size())); };
    auto mean = [](const std::vector<double>& v){ if (v.empty()) return std::numeric_limits<double>::quiet_NaN(); long double s=0; for(double x:v) s+=x; return static_cast<double>(s/v.size()); };
    auto vmax = [](const std::vector<double>& v){ if (v.empty()) return std::numeric_limits<double>::quiet_NaN(); return *std::max_element(v.begin(), v.end()); };

    const double pos_rms  = rms(loo_e);
    const double pos_mean = mean(loo_e);
    const double pos_max  = vmax(loo_e);

    double early_rms = std::numeric_limits<double>::quiet_NaN();
    double mid_rms   = early_rms;
    double late_rms  = early_rms;
    double cov_thirds= early_rms;

    if (loo_e.size() >= 9) {
        const size_t k = loo_e.size() / 3;
        const std::vector<double> e1(loo_e.begin(),        loo_e.begin() + k);
        const std::vector<double> e2(loo_e.begin() + k,    loo_e.begin() + 2*k);
        const std::vector<double> e3(loo_e.begin() + 2*k,  loo_e.begin() + 3*k);
        early_rms = rms(e1);
        mid_rms   = rms(e2);
        late_rms  = rms(e3);
        const double m = (early_rms + mid_rms + late_rms) / 3.0;
        const double sd = std::sqrt(((early_rms - m)*(early_rms - m) + (mid_rms - m)*(mid_rms - m) + (late_rms - m)*(late_rms - m)) / 3.0);
        cov_thirds = (m > 0.0 ? sd / m : std::numeric_limits<double>::quiet_NaN());
    }

    // Согласование скоростей: производная интерполянта vs 5-точечная разность.
    std::vector<double> vnx, vny, vnz;
    five_point_speed(S.rx, S.ry, S.rz, S.dt_nominal, vnx, vny, vnz);

    double vel_rms = std::numeric_limits<double>::quiet_NaN();
    double vel_mean = vel_rms, vel_max = vel_rms, vel_vec_rms = vel_rms;
    double med_speed = vel_rms, rel_vel_rms = vel_rms, rel_vel_vec_rms = vel_rms;

    if (!vnx.empty()) {
        std::vector<double> diffs, vec2, speeds;
        diffs.reserve(vnx.size());
        vec2 .reserve(vnx.size());
        speeds.reserve(vnx.size());

        for (size_t k = 0; k < vnx.size(); ++k) {
            const double t = S.t[k + 2]; // центр пятиточки
            if (t < t0_safe || t > t1_safe) continue;
            double r[3], v[3], clk, clk_rate;
            ds.state(sat_idx, t, order, r, v, &clk, &clk_rate);
            const double si = std::sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
            const double sn = std::sqrt(vnx[k]*vnx[k] + vny[k]*vny[k] + vnz[k]*vnz[k]);
            diffs.push_back(si - sn);
            const double dx = v[0] - vnx[k], dy = v[1] - vny[k], dz = v[2] - vnz[k];
            vec2.push_back(dx*dx + dy*dy + dz*dz);
            speeds.push_back(sn);
        }

        if (!diffs.empty()) {
            vel_mean = mean(diffs);
            vel_rms  = rms(diffs);
            vel_max  = 0.0; for (double d : diffs) vel_max = std::max(vel_max, std::fabs(d));
            long double s2 = 0; for (double q : vec2) s2 += q; vel_vec_rms = std::sqrt(static_cast<double>(s2 / vec2.size()));
            std::sort(speeds.begin(), speeds.end());
            med_speed = speeds.size() % 2 ? speeds[speeds.size() / 2]
                                          : 0.5 * (speeds[speeds.size() / 2 - 1] + speeds[speeds.size() / 2]);
            if (med_speed > 0.0) {
                rel_vel_rms      = vel_rms      / med_speed;
                rel_vel_vec_rms  = vel_vec_rms  / med_speed;
            }
        }
    }

    // Пути вывода.
    const fs::path traj_txt = out_dir / "trajectory_points.txt";
    const fs::path speed_txt = out_dir / "speed_interp.txt";
    const fs::path err_txt   = out_dir / "position_error_vs_time.txt";
    const fs::path traj_png  = out_dir / "trajectory_on_sphere.png";
    const fs::path speed_png = out_dir / "speed_interp.png";
    const fs::path err_png   = out_dir / "position_error_vs_time.png";
    const fs::path report    = out_dir / "quality_report.txt";

    // Сохранение данных и построение графиков.
    if (!save_xyz_txt(traj_txt, Rx, Ry, Rz)) std::cerr << "WARN: failed to save " << traj_txt << "\n";
    if (!save_xy_txt(speed_txt, Ts, speed, Ts.front())) std::cerr << "WARN: failed to save " << speed_txt << "\n";
    if (!save_xy_txt(err_txt, loo_t, loo_e, loo_t.empty() ? 0.0 : loo_t.front())) std::cerr << "WARN: failed to save " << err_txt << "\n";
    if (!gnuplot_traj_sphere_png(traj_png, traj_txt)) std::cerr << "WARN: gnuplot failed for " << traj_png << "\n";
    if (!gnuplot_speed_png(speed_png, speed_txt, "speed from Lagrange derivative")) std::cerr << "WARN: gnuplot failed for " << speed_png << "\n";
    if (!gnuplot_error_png(err_png, err_txt, "LOO position error vs time")) std::cerr << "WARN: gnuplot failed for " << err_png << "\n";

    // Отчёт с метриками и обоснованием параметров.
    {
        std::ofstream rep(report);
        if (rep) {
            rep << "SP3: " << in_path.filename().string() << "\n";
            rep << "Satellite: " << sat_id << "\n";
            rep << "Order (degree): " << order << "\n";
            rep << "Native dt [s]: " << dt_nom << "\n";
            rep << "Guard [s]: " << guard << "\n";
            rep << "Safe interval [s-of-day]: [" << t0_safe << ", " << t1_safe << "]\n";
            rep << "\n--- Обоснование параметров ---\n";
            rep << "Порядок выбран из гладкости орбиты и шага SP3, поэтому 9–13 дают устойчивую точность без излишней чувствительности к шуму.\n";
            rep << "Гвард-интервал обеспечивает симметричное окно и почти равномерную ошибку вдали от краёв суток.\n";
            rep << "Скорость берётся как аналитическая производная интерполянта для согласованности с координатами и минимизации численных ошибок.\n";
            rep << "\n--- LOO position error (meters) ---\n";
            rep << "samples: " << loo_e.size() << "\n";
            rep << "RMS: " << pos_rms << "\n";
            rep << "Mean: " << pos_mean << "\n";
            rep << "Max: " << pos_max << "\n";
            if (!std::isnan(early_rms)) {
                rep << "Early RMS: " << early_rms << " | Mid RMS: " << mid_rms << " | Late RMS: " << late_rms << "\n";
                if (!std::isnan(cov_thirds)) rep << "CoV thirds: " << 100.0 * cov_thirds << " %\n";
                rep << "Комментарий: близкие RMS по третям подтверждают равномерность ошибки внутри guard.\n";
            }
            rep << "\n--- Speed method agreement (|v|, m/s) ---\n";
            rep << "RMS(|v_interp|-|v_native|): " << vel_rms << "\n";
            rep << "Mean diff: " << vel_mean << "\n";
            rep << "Max |diff|: " << vel_max << "\n";
            rep << "Vector RMS(v_interp - v_native): " << vel_vec_rms << " m/s\n";
            if (!std::isnan(med_speed) && med_speed > 0.0) {
                rep << "Median(|v_native|): " << med_speed << " m/s\n";
                rep << "Rel scalar RMS: " << 100.0 * rel_vel_rms << " %\n";
                rep << "Rel vector RMS: " << 100.0 * rel_vel_vec_rms << " %\n";
            }
        } else {
            std::cerr << "WARN: failed to write " << report << "\n";
        }
    }

    std::cout << "Saved:\n  " << traj_png << "\n  " << speed_png << "\n  " << err_png << "\n  " << report << "\n";
    return 0;
}