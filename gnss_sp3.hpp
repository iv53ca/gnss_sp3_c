// gnss_sp3.hpp — SP3-парсер и барицентрический Лагранж с производной (C++17, header-only).
#pragma once
#include <vector>
#include <string>
#include <string_view>
#include <fstream>
#include <stdexcept>
#include <algorithm>
#include <cmath>
#include <limits>
#include <cstdio>   // std::sscanf

namespace gnss {

// Ряд одного спутника: секунды суток и координаты/часы в СИ.
    struct SatSeries {
        std::string id;
        std::vector<double> t, rx, ry, rz, clk;
        double dt_nominal = std::numeric_limits<double>::quiet_NaN();
        size_t size() const { return t.size(); }
    };

// Полный набор спутников из SP3.
    struct SP3Dataset {
        std::vector<SatSeries> sats;

        // Найти индекс спутника по его ID или вернуть -1.
        int find_sat(std::string_view id) const {
            for (size_t i = 0; i < sats.size(); ++i)
                if (sats[i].id == id) return static_cast<int>(i);
            return -1;
        }

        // Загрузить SP3 (позиции в км и часы в мкс преобразуются в СИ).
        bool load(const std::string& path) {
            sats.clear();
            std::ifstream in(path);
            if (!in) return false;

            auto seconds_of_day = [](int h, int m, double s) { return h*3600.0 + m*60.0 + s; };

            auto median = [](std::vector<double>& v) {
                if (v.empty()) return std::numeric_limits<double>::quiet_NaN();
                const size_t k = v.size() / 2;
                std::nth_element(v.begin(), v.begin() + k, v.end());
                const double m0 = v[k];
                if (v.size() % 2) return m0;
                std::nth_element(v.begin(), v.begin() + k - 1, v.end());
                return 0.5 * (m0 + v[k - 1]);
            };

            // Вернуть уже существующую серию по ID или создать новую.
            auto get_or_add = [&](std::string_view sid) -> SatSeries& {
                if (int i = find_sat(sid); i >= 0) return sats[static_cast<size_t>(i)];
                sats.push_back(SatSeries{std::string(sid)});
                return sats.back();
            };

            std::string line;
            bool have_epoch = false;
            int Y = 0, M = 0, D = 0, h = 0, m = 0;
            double ss = 0.0;
            const double pscale = 1000.0; // км→м
            const double cscale = 1e-6;   // мкс→с

            while (std::getline(in, line)) {
                if (line.empty()) continue;

                if (line[0] == '*') {
                    // Формат "*  YYYY MM DD hh mm ss.sssss".
                    have_epoch = std::sscanf(line.c_str() + 1, " %d %d %d %d %d %lf",
                                             &Y, &M, &D, &h, &m, &ss) == 6;
                    continue;
                }

                if (line[0] == 'P' && have_epoch) {
                    char sat[32] = {0};
                    double x = 0, y = 0, z = 0, clk = 0;

                    if (std::sscanf(line.c_str(), " P%31s %lf %lf %lf %lf", sat, &x, &y, &z, &clk) != 5)
                        continue;

                    // Пропускаем явные пропуски/сентинелы.
                    if (std::fabs(x) > 1e8 || std::fabs(y) > 1e8 || std::fabs(z) > 1e8 || std::fabs(clk) > 1e8)
                        continue;

                    auto& S = get_or_add(sat);
                    S.t  .push_back(seconds_of_day(h, m, ss));
                    S.rx .push_back(x * pscale);
                    S.ry .push_back(y * pscale);
                    S.rz .push_back(z * pscale);
                    S.clk.push_back(clk * cscale);
                }
            }

            // Оценим медианный шаг дискретизации.
            for (auto& S : sats) {
                if (S.size() < 2) continue;
                std::vector<double> d; d.reserve(S.size() - 1);
                for (size_t i = 1; i < S.size(); ++i) d.push_back(S.t[i] - S.t[i - 1]);
                S.dt_nominal = median(d);
            }

            return !sats.empty();
        }

        // Гвард-интервал в секундах для симметричного окна и ровной ошибки.
        double guard_interval(int sat_idx, int order) const {
            const auto& S = sats.at(static_cast<size_t>(sat_idx));
            const int half_steps = (order + 1) / 2;
            return half_steps * S.dt_nominal;
        }

        // Интерполировать состояние в секунды суток t (r, v, clk, clk_rate).
        bool state(int sat_idx, double t, int order,
                   double r_out[3], double v_out[3],
                   double* clk_out, double* clk_rate_out) const
        {
            const auto& S = sats.at(static_cast<size_t>(sat_idx));
            const int n = order + 1;
            if (static_cast<size_t>(n) > S.size()) return false;

            // Возвращает индексы окна из n узлов вокруг x.
            auto select_window = [](const std::vector<double>& nodes, double x, int n) {
                std::vector<int> idx(n);
                const size_t pos = std::lower_bound(nodes.begin(), nodes.end(), x) - nodes.begin();
                int left = static_cast<int>(pos) - n / 2;
                if (left < 0) left = 0;
                if (left + n > static_cast<int>(nodes.size())) left = static_cast<int>(nodes.size()) - n;
                for (int k = 0; k < n; ++k) idx[k] = left + k;
                return idx;
            };

            const auto idx = select_window(S.t, t, n);

            // Вычисляет первые барицентрические веса w_i = 1 / ∏_{j≠i}(x_i − x_j).
            auto bary_weights = [](const std::vector<double>& x) {
                const int n = static_cast<int>(x.size());
                std::vector<double> w(n, 1.0);
                for (int i = 0; i < n; ++i) {
                    long double prod = 1.0L;
                    for (int j = 0; j < n; ++j) if (j != i) {
                            const double d = x[i] - x[j];
                            if (d == 0.0) throw std::runtime_error("duplicate nodes");
                            prod *= d;
                        }
                    w[i] = static_cast<double>(1.0L / prod);
                }
                return w;
            };

            // Значение интерполянта в t (совпадение с узлом возвращает y узла).
            auto bary_eval = [](const std::vector<double>& x,
                                const std::vector<double>& y,
                                const std::vector<double>& w,
                                double t) {
                const int n = static_cast<int>(x.size());
                for (int i = 0; i < n; ++i) if (t == x[i]) return y[i];
                long double S0 = 0.0L, S1 = 0.0L;
                for (int i = 0; i < n; ++i) {
                    const long double u = w[i] / (t - x[i]);
                    S0 += u * y[i];
                    S1 += u;
                }
                return static_cast<double>(S0 / S1);
            };

            // Первая производная интерполянта в t (устойчивое выражение).
            auto bary_deriv = [](const std::vector<double>& x,
                                 const std::vector<double>& y,
                                 const std::vector<double>& w,
                                 double t) {
                const int n = static_cast<int>(x.size());

                // Предельное значение в узле.
                for (int k = 0; k < n; ++k) if (t == x[k]) {
                        long double s = 0.0L;
                        for (int j = 0; j < n; ++j) if (j != k)
                                s += (w[j] / w[k]) * ((y[k] - y[j]) / (x[k] - x[j]));
                        return static_cast<double>(s);
                    }

                // Общий случай.
                long double S0 = 0.0L, S1 = 0.0L, C = 0.0L, D = 0.0L;
                for (int i = 0; i < n; ++i) {
                    const long double d = t - x[i];
                    const long double u = w[i] / d;
                    S0 += u * y[i];
                    S1 += u;
                    const long double um = w[i] / (d * d);
                    C += um * y[i];
                    D += um;
                }
                return static_cast<double>((-C * S1 + S0 * D) / (S1 * S1));
            };

            // Подготовка узлов окна.
            std::vector<double> xn(n);
            for (int i = 0; i < n; ++i) xn[i] = S.t[static_cast<size_t>(idx[i])];
            const auto w = bary_weights(xn);

            // Интерполяция координат и их производной.
            for (int k = 0; k < 3; ++k) {
                const std::vector<double>* src = (k == 0 ? &S.rx : (k == 1 ? &S.ry : &S.rz));
                std::vector<double> y(n);
                for (int i = 0; i < n; ++i) y[i] = (*src)[static_cast<size_t>(idx[i])];
                r_out[k] = bary_eval (xn, y, w, t);
                v_out[k] = bary_deriv(xn, y, w, t);
            }

            // Интерполяция часов и их производной.
            {
                std::vector<double> y(n);
                for (int i = 0; i < n; ++i) y[i] = S.clk[static_cast<size_t>(idx[i])];
                *clk_out      = bary_eval (xn, y, w, t);
                *clk_rate_out = bary_deriv(xn, y, w, t);
            }

            return true;
        }
    };

} // namespace gnss