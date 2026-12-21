// Small dense symmetric linear algebra used to learn the composition metric.
#pragma once
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

// Cyclic Jacobi eigen decomposition of a symmetric n x n matrix (row major).
// Columns of `vec` hold eigenvectors; values are sorted descending.
inline void symmetric_eigen(std::vector<double> m, int n, std::vector<double>& val, std::vector<double>& vec) {
    std::vector<double> v((size_t)n * n, 0.0);
    for (int i = 0; i < n; ++i) v[i * n + i] = 1;
    for (int sweep = 0; sweep < 60; ++sweep) {
        double off = 0, diag = 0;
        for (int i = 0; i < n; ++i) {
            diag += m[i * n + i] * m[i * n + i];
            for (int j = i + 1; j < n; ++j) off += m[i * n + j] * m[i * n + j];
        }
        if (off <= 1e-22 * diag) break;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q) {
                double apq = m[p * n + q];
                if (std::fabs(apq) < 1e-300) continue;
                double theta = (m[q * n + q] - m[p * n + p]) / (2 * apq);
                double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1));
                double c = 1 / std::sqrt(t * t + 1), s = t * c;
                double *rp = &m[p * n], *rq = &m[q * n];
                for (int k = 0; k < n; ++k) {
                    double x = rp[k], y = rq[k];
                    rp[k] = c * x - s * y;
                    rq[k] = s * x + c * y;
                }
                for (int k = 0; k < n; ++k) {
                    double x = m[k * n + p], y = m[k * n + q];
                    m[k * n + p] = c * x - s * y;
                    m[k * n + q] = s * x + c * y;
                }
                double *vp = &v[p * n], *vq = &v[q * n];  // rows hold vectors while iterating
                for (int k = 0; k < n; ++k) {
                    double x = vp[k], y = vq[k];
                    vp[k] = c * x - s * y;
                    vq[k] = s * x + c * y;
                }
            }
    }
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int x, int y) { return m[x * n + x] > m[y * n + y]; });
    val.resize(n);
    vec.assign((size_t)n * n, 0.0);
    for (int k = 0; k < n; ++k) {
        val[k] = m[order[k] * n + order[k]];
        // Fix the sign so that the largest component is positive.
        const double* row = &v[order[k] * n];
        int top = 0;
        for (int i = 1; i < n; ++i)
            if (std::fabs(row[i]) > std::fabs(row[top]) + 1e-12) top = i;
        double sign = row[top] < 0 ? -1 : 1;
        for (int i = 0; i < n; ++i) vec[i * n + k] = sign * row[i];
    }
}

// In-place Cholesky factor (lower) of a positive definite matrix; returns false on failure.
inline bool cholesky(std::vector<double>& m, int n) {
    for (int j = 0; j < n; ++j) {
        double d = m[j * n + j];
        for (int k = 0; k < j; ++k) d -= m[j * n + k] * m[j * n + k];
        if (d <= 0) return false;
        d = std::sqrt(d);
        m[j * n + j] = d;
        for (int i = j + 1; i < n; ++i) {
            double s = m[i * n + j];
            for (int k = 0; k < j; ++k) s -= m[i * n + k] * m[j * n + k];
            m[i * n + j] = s / d;
        }
        for (int i = 0; i < j; ++i) m[i * n + j] = 0;
    }
    return true;
}
