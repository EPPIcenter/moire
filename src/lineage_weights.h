#pragma once

#include <vector>

/// The law of the per-locus lineage count.
///
/// Both of MOIRE's within-host models make the number \(d\) of distinct
/// lineages contributing at a locus a shifted binomial,
///
///     d = base + Binom(n, q),
///
/// and the likelihood reads nothing else about the within-host state: the
/// transmission process weights the per-draw-count factors
/// \(f(d) = (1 - \mathrm{pam}(d))(\sum_{a \in S} p_a)^d\) by it, and the
/// eff-COI move sums the same product over candidate states. So the law is
/// the seam between the models (ADR-0009). COI and relatedness give
/// (base, n, q) = (1, m - 1, 1 - r), each strain after the first being an
/// independent draw with probability 1 - r; the co-transmission model gives
/// (J, B, psi), each of the B inoculations that carried co-transmitted
/// siblings showing a second lineage with probability psi.
///
/// One call fills a whole weight set, so no dispatch reaches the inner
/// loops.
class LineageWeights
{
  public:
    /// Tables for n up to max_n.
    void resize(int max_n)
    {
        pow_q_.assign(max_n + 1, 0.0);
        pow_1mq_.assign(max_n + 1, 0.0);
        choose_.assign(max_n + 1, std::vector<double>(max_n + 1, 0.0));
        for (int n = 0; n <= max_n; ++n)
        {
            choose_[n][0] = 1.0;
            for (int i = 1; i <= n; ++i)
            {
                choose_[n][i] =
                    choose_[n - 1][i - 1] + (i <= n - 1 ? choose_[n - 1][i] : 0.0);
            }
        }
    }

    /// P(d) for d = base to base + n, written to `out[d - 1]`. Entries
    /// outside that range are left as they were; every caller reads only
    /// inside it. `out` must hold at least base + n entries.
    ///
    /// In linear space, from the coefficient table and two power tables, so
    /// that q at 0 or 1 gives exact zeros rather than the infinities a log
    /// form produces. The complement index is deliberate: the weight is
    /// \(\binom{n}{n-k} (1-q)^{n-k} q^k\) rather than the equivalent
    /// \(\binom{n}{k} q^k (1-q)^{n-k}\), which is the order (and so the
    /// rounding) of the linear-space relatedness sum this replaced. The
    /// coefficient table is built by addition, so C(n, k) and C(n, n - k)
    /// agree bit for bit and the draws do not move.
    void fill(int base, int n, double q, std::vector<double> &out)
    {
        const double one_minus_q = 1.0 - q;
        pow_q_[0] = 1.0;
        pow_1mq_[0] = 1.0;
        for (int i = 1; i <= n; ++i)
        {
            pow_q_[i] = pow_q_[i - 1] * q;
            pow_1mq_[i] = pow_1mq_[i - 1] * one_minus_q;
        }
        const auto &row = choose_[n];
        for (int k = 0; k <= n; ++k)
        {
            out[base + k - 1] = row[n - k] * pow_1mq_[n - k] * pow_q_[k];
        }
    }

  private:
    // C(n, i) for n <= max_n, exact for every n the COI bound allows.
    std::vector<std::vector<double>> choose_{};
    std::vector<double> pow_q_{};
    std::vector<double> pow_1mq_{};
};
