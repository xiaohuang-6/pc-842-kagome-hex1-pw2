// Fast multi-threaded C++17 L-BFGS soft-min maximizer for PC-842 overlapping pivotal-state LP.
// Maximizes softmin_beta(qq - A * y) over y in R^nr, where A = [R(0)^T; R(1)^T] (or K blocks).
// Input binary format:
//   int64 nc2, nr, nnz
//   double qq[nc2]
//   int64 row_ptr[nc2 + 1]
//   int32 col_idx[nnz]
//   double val[nnz]
//   double y_init[nr]
// Output binary format:
//   double y_best[nr]
//   (also prints progress & best true_min_slack to stdout)
// Compile: g++ -std=c++17 -O3 -march=native -pthread -Wall -Wextra -Werror lbfgs_softmin.cpp -o lbfgs_softmin

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

struct CSR {
    int64_t m = 0, n = 0, nnz = 0;
    std::vector<int64_t> ptr;
    std::vector<int32_t> col;
    std::vector<double> val;
};

static bool read_exact(std::ifstream& f, void* dst, size_t bytes) {
    return bool(f.read(reinterpret_cast<char*>(dst), static_cast<std::streamsize>(bytes)));
}

static bool write_exact(std::ofstream& f, const void* src, size_t bytes) {
    return bool(f.write(reinterpret_cast<const char*>(src), static_cast<std::streamsize>(bytes)));
}

// Compute transpose CSR of A for fast, race-free parallel At * w!
static CSR transpose_csr(const CSR& A) {
    CSR At;
    At.m = A.n;
    At.n = A.m;
    At.nnz = A.nnz;
    At.ptr.assign(static_cast<size_t>(At.m) + 1, 0);
    for (int64_t k = 0; k < A.nnz; ++k) {
        At.ptr[static_cast<size_t>(A.col[static_cast<size_t>(k)]) + 1]++;
    }
    for (int64_t j = 0; j < At.m; ++j) {
        At.ptr[static_cast<size_t>(j) + 1] += At.ptr[static_cast<size_t>(j)];
    }
    At.col.resize(static_cast<size_t>(At.nnz));
    At.val.resize(static_cast<size_t>(At.nnz));
    std::vector<int64_t> cur = At.ptr;
    for (int64_t i = 0; i < A.m; ++i) {
        for (int64_t k = A.ptr[static_cast<size_t>(i)]; k < A.ptr[static_cast<size_t>(i) + 1]; ++k) {
            int64_t j = A.col[static_cast<size_t>(k)];
            int64_t p = cur[static_cast<size_t>(j)]++;
            At.col[static_cast<size_t>(p)] = static_cast<int32_t>(i);
            At.val[static_cast<size_t>(p)] = A.val[static_cast<size_t>(k)];
        }
    }
    return At;
}

static void parallel_for(int64_t total, int nthreads, const std::function<void(int64_t, int64_t, int)>& fn) {
    if (nthreads <= 1 || total < 4096) {
        fn(0, total, 0);
        return;
    }
    std::vector<std::thread> ts;
    ts.reserve(static_cast<size_t>(nthreads));
    int64_t chunk = (total + nthreads - 1) / nthreads;
    for (int t = 0; t < nthreads; ++t) {
        int64_t lo = t * chunk;
        int64_t hi = std::min(total, lo + chunk);
        if (lo >= hi) break;
        ts.emplace_back(fn, lo, hi, t);
    }
    for (auto& th : ts) th.join();
}

static double eval_fg(
    const CSR& A,
    const CSR& At,
    const std::vector<double>& qq,
    const std::vector<double>& y,
    double beta,
    int nthreads,
    std::vector<double>& S,
    std::vector<double>& w,
    std::vector<double>& g,
    double& true_min_out
) {
    // 1. S = qq - A * y, find true min
    std::vector<double> tmin(static_cast<size_t>(nthreads), std::numeric_limits<double>::infinity());
    parallel_for(A.m, nthreads, [&](int64_t lo, int64_t hi, int tid) {
        double lm = std::numeric_limits<double>::infinity();
        for (int64_t i = lo; i < hi; ++i) {
            double acc = 0.0;
            int64_t p0 = A.ptr[static_cast<size_t>(i)];
            int64_t p1 = A.ptr[static_cast<size_t>(i) + 1];
            for (int64_t k = p0; k < p1; ++k) {
                acc += A.val[static_cast<size_t>(k)] * y[static_cast<size_t>(A.col[static_cast<size_t>(k)])];
            }
            double si = qq[static_cast<size_t>(i)] - acc;
            S[static_cast<size_t>(i)] = si;
            if (si < lm) lm = si;
        }
        tmin[static_cast<size_t>(tid)] = lm;
    });
    double m = std::numeric_limits<double>::infinity();
    for (double v : tmin) if (v < m) m = v;
    true_min_out = m;

    // 2. w = exp(-beta * (S - m)), Z = sum(w)
    std::vector<double> tsum(static_cast<size_t>(nthreads), 0.0);
    parallel_for(A.m, nthreads, [&](int64_t lo, int64_t hi, int tid) {
        double ls = 0.0;
        for (int64_t i = lo; i < hi; ++i) {
            double e = -beta * (S[static_cast<size_t>(i)] - m);
            double wi = (e > -745.0) ? std::exp(e) : 0.0;
            w[static_cast<size_t>(i)] = wi;
            ls += wi;
        }
        tsum[static_cast<size_t>(tid)] = ls;
    });
    double Z = 0.0;
    for (double v : tsum) Z += v;
    double invZ = 1.0 / Z;
    parallel_for(A.m, nthreads, [&](int64_t lo, int64_t hi, int) {
        for (int64_t i = lo; i < hi; ++i) w[static_cast<size_t>(i)] *= invZ;
    });

    // 3. g = At * w (gradient of -softmin)
    parallel_for(At.m, nthreads, [&](int64_t lo, int64_t hi, int) {
        for (int64_t j = lo; j < hi; ++j) {
            double acc = 0.0;
            int64_t p0 = At.ptr[static_cast<size_t>(j)];
            int64_t p1 = At.ptr[static_cast<size_t>(j) + 1];
            for (int64_t k = p0; k < p1; ++k) {
                acc += At.val[static_cast<size_t>(k)] * w[static_cast<size_t>(At.col[static_cast<size_t>(k)])];
            }
            g[static_cast<size_t>(j)] = acc;
        }
    });

    // Return objective to MINIMIZE: -softmin = -(m - log(Z)/beta) = -m + log(Z)/beta
    return -m + std::log(Z) / beta;
}

static double dot_vec(const std::vector<double>& a, const std::vector<double>& b, int nthreads) {
    std::vector<double> tsum(static_cast<size_t>(nthreads), 0.0);
    parallel_for(static_cast<int64_t>(a.size()), nthreads, [&](int64_t lo, int64_t hi, int tid) {
        double s = 0.0;
        for (int64_t i = lo; i < hi; ++i) s += a[static_cast<size_t>(i)] * b[static_cast<size_t>(i)];
        tsum[static_cast<size_t>(tid)] = s;
    });
    double tot = 0.0;
    for (double v : tsum) tot += v;
    return tot;
}

int main(int argc, char** argv) {
    if (argc < 6) {
        std::cerr << "usage: lbfgs_softmin in.bin out.bin threads total_seconds betas_csv [maxcor=30]\n";
        return 2;
    }
    const std::string in_path = argv[1];
    const std::string out_path = argv[2];
    const int nthreads = std::max(1, std::atoi(argv[3]));
    const double total_sec = std::atof(argv[4]);
    const std::string betas_str = argv[5];
    const int maxcor = (argc >= 7) ? std::max(5, std::atoi(argv[6])) : 30;

    std::vector<double> betas;
    {
        std::stringstream ss(betas_str);
        std::string tok;
        while (std::getline(ss, tok, ',')) {
            if (!tok.empty()) betas.push_back(std::stod(tok));
        }
    }
    if (betas.empty()) {
        std::cerr << "empty betas\n";
        return 2;
    }

    std::ifstream fin(in_path, std::ios::binary);
    if (!fin) {
        std::cerr << "cannot open " << in_path << "\n";
        return 2;
    }
    CSR A;
    if (!read_exact(fin, &A.m, sizeof(int64_t)) ||
        !read_exact(fin, &A.n, sizeof(int64_t)) ||
        !read_exact(fin, &A.nnz, sizeof(int64_t))) {
        std::cerr << "bad header\n";
        return 2;
    }
    std::vector<double> qq(static_cast<size_t>(A.m));
    A.ptr.resize(static_cast<size_t>(A.m) + 1);
    A.col.resize(static_cast<size_t>(A.nnz));
    A.val.resize(static_cast<size_t>(A.nnz));
    std::vector<double> y(static_cast<size_t>(A.n));
    if (!read_exact(fin, qq.data(), qq.size() * sizeof(double)) ||
        !read_exact(fin, A.ptr.data(), A.ptr.size() * sizeof(int64_t)) ||
        !read_exact(fin, A.col.data(), A.col.size() * sizeof(int32_t)) ||
        !read_exact(fin, A.val.data(), A.val.size() * sizeof(double)) ||
        !read_exact(fin, y.data(), y.size() * sizeof(double))) {
        std::cerr << "truncated input\n";
        return 2;
    }
    fin.close();

    auto t_start = std::chrono::steady_clock::now();
    auto elapsed = [&]() -> double {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    };

    CSR At = transpose_csr(A);
    std::cout << "Loaded m=" << A.m << " n=" << A.n << " nnz=" << A.nnz
              << " threads=" << nthreads << " maxcor=" << maxcor
              << " transpose=" << std::fixed << std::setprecision(2) << elapsed() << "s\n" << std::flush;

    std::vector<double> S(static_cast<size_t>(A.m)), w(static_cast<size_t>(A.m));
    std::vector<double> g(static_cast<size_t>(A.n)), y_try(static_cast<size_t>(A.n)), g_try(static_cast<size_t>(A.n));
    std::vector<double> d(static_cast<size_t>(A.n)), q(static_cast<size_t>(A.n));
    std::vector<double> y_best = y;
    double best_min = -std::numeric_limits<double>::infinity();

    for (size_t bi = 0; bi < betas.size(); ++bi) {
        double beta = betas[bi];
        double rem = total_sec - elapsed();
        if (rem <= 0.0) break;
        double stage_budget = rem / static_cast<double>(betas.size() - bi);
        double stage_end = elapsed() + stage_budget;

        std::vector<std::vector<double>> s_hist, y_hist;
        std::vector<double> rho_hist;
        std::vector<double> alpha(static_cast<size_t>(maxcor));

        double tmin = 0.0;
        double f = eval_fg(A, At, qq, y, beta, nthreads, S, w, g, tmin);
        if (tmin > best_min) { best_min = tmin; y_best = y; }

        int it = 0;
        int nfev = 1;
        while (elapsed() < stage_end) {
            double gnorm2 = dot_vec(g, g, nthreads);
            if (gnorm2 < 1e-30) break;

            // Two-loop L-BFGS direction d = -H * g
            q = g;
            int ksz = static_cast<int>(s_hist.size());
            for (int k = ksz - 1; k >= 0; --k) {
                double ak = rho_hist[static_cast<size_t>(k)] * dot_vec(s_hist[static_cast<size_t>(k)], q, nthreads);
                alpha[static_cast<size_t>(k)] = ak;
                parallel_for(A.n, nthreads, [&](int64_t lo, int64_t hi, int) {
                    for (int64_t j = lo; j < hi; ++j) q[static_cast<size_t>(j)] -= ak * y_hist[static_cast<size_t>(k)][static_cast<size_t>(j)];
                });
            }
            double gamma = 1.0;
            if (ksz > 0) {
                double sy = dot_vec(s_hist.back(), y_hist.back(), nthreads);
                double yy = dot_vec(y_hist.back(), y_hist.back(), nthreads);
                if (yy > 1e-30 && sy > 0.0) gamma = sy / yy;
            } else {
                gamma = 1.0 / std::max(1.0, std::sqrt(gnorm2));
            }
            parallel_for(A.n, nthreads, [&](int64_t lo, int64_t hi, int) {
                for (int64_t j = lo; j < hi; ++j) d[static_cast<size_t>(j)] = gamma * q[static_cast<size_t>(j)];
            });
            for (int k = 0; k < ksz; ++k) {
                double bval = rho_hist[static_cast<size_t>(k)] * dot_vec(y_hist[static_cast<size_t>(k)], d, nthreads);
                double coeff = alpha[static_cast<size_t>(k)] - bval;
                parallel_for(A.n, nthreads, [&](int64_t lo, int64_t hi, int) {
                    for (int64_t j = lo; j < hi; ++j) d[static_cast<size_t>(j)] += s_hist[static_cast<size_t>(k)][static_cast<size_t>(j)] * coeff;
                });
            }
            parallel_for(A.n, nthreads, [&](int64_t lo, int64_t hi, int) {
                for (int64_t j = lo; j < hi; ++j) d[static_cast<size_t>(j)] = -d[static_cast<size_t>(j)];
            });

            double dg = dot_vec(d, g, nthreads);
            if (dg >= 0.0 || !std::isfinite(dg)) {
                // reset history
                s_hist.clear(); y_hist.clear(); rho_hist.clear();
                double invg = 1.0 / std::max(1.0, std::sqrt(gnorm2));
                parallel_for(A.n, nthreads, [&](int64_t lo, int64_t hi, int) {
                    for (int64_t j = lo; j < hi; ++j) d[static_cast<size_t>(j)] = -invg * g[static_cast<size_t>(j)];
                });
                dg = dot_vec(d, g, nthreads);
            }

            // Backtracking Armijo + weak curvature check
            double step = (ksz == 0) ? 1.0 : 1.0;
            bool accepted = false;
            double f_try = f, tm_try = tmin;
            for (int ls = 0; ls < 30; ++ls) {
                parallel_for(A.n, nthreads, [&](int64_t lo, int64_t hi, int) {
                    for (int64_t j = lo; j < hi; ++j) y_try[static_cast<size_t>(j)] = y[static_cast<size_t>(j)] + step * d[static_cast<size_t>(j)];
                });
                f_try = eval_fg(A, At, qq, y_try, beta, nthreads, S, w, g_try, tm_try);
                nfev++;
                if (tm_try > best_min) { best_min = tm_try; y_best = y_try; }
                if (std::isfinite(f_try) && f_try <= f + 1e-4 * step * dg) {
                    accepted = true;
                    break;
                }
                step *= 0.5;
            }
            if (!accepted) {
                if (ksz > 0) {
                    s_hist.clear(); y_hist.clear(); rho_hist.clear();
                    continue;
                }
                break;
            }

            std::vector<double> sk(static_cast<size_t>(A.n)), yk(static_cast<size_t>(A.n));
            parallel_for(A.n, nthreads, [&](int64_t lo, int64_t hi, int) {
                for (int64_t j = lo; j < hi; ++j) {
                    sk[static_cast<size_t>(j)] = y_try[static_cast<size_t>(j)] - y[static_cast<size_t>(j)];
                    yk[static_cast<size_t>(j)] = g_try[static_cast<size_t>(j)] - g[static_cast<size_t>(j)];
                }
            });
            double sy = dot_vec(sk, yk, nthreads);
            if (sy > 1e-20 * dot_vec(sk, sk, nthreads) && sy > 1e-30) {
                if (static_cast<int>(s_hist.size()) == maxcor) {
                    s_hist.erase(s_hist.begin());
                    y_hist.erase(y_hist.begin());
                    rho_hist.erase(rho_hist.begin());
                }
                s_hist.push_back(std::move(sk));
                y_hist.push_back(std::move(yk));
                rho_hist.push_back(1.0 / sy);
            }
            y.swap(y_try);
            g.swap(g_try);
            f = f_try;
            tmin = tm_try;
            it++;
            if (it % 200 == 0) {
                std::cout << "beta=" << std::scientific << std::setprecision(1) << beta
                          << " it=" << it << " nfev=" << nfev
                          << " f=" << std::setprecision(6) << f
                          << " tmin=" << std::setprecision(6) << tmin
                          << " best=" << best_min
                          << " t=" << std::fixed << std::setprecision(1) << elapsed() << "s\n" << std::flush;
            }
        }
        std::cout << "STAGE beta=" << std::scientific << std::setprecision(1) << beta
                  << " it=" << it << " nfev=" << nfev
                  << " tmin=" << std::setprecision(6) << tmin
                  << " best=" << best_min
                  << " t=" << std::fixed << std::setprecision(1) << elapsed() << "s\n" << std::flush;
    }

    std::ofstream fout(out_path, std::ios::binary);
    if (!fout || !write_exact(fout, y_best.data(), y_best.size() * sizeof(double))) {
        std::cerr << "write failed: " << out_path << "\n";
        return 2;
    }
    std::cout << "BEST_TRUE_MIN_SLACK " << std::scientific << std::setprecision(10) << best_min << "\n" << std::flush;
    return 0;
}
