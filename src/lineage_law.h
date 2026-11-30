#pragma once

#include <vector>

/// One within-host model, as the likelihood sees it.
///
/// The transmission process at a locus is a sum over the number \(d\) of
/// distinct lineages contributing there,
///
///     P(S_il | .) = sum_d nu_i(d) f_l(d),
///     f_l(d) = (1 - pam_l(d)) (sum_{a in S_il} p_a)^d,
///
/// and the per-locus factors \(f_l\) depend on the data and the allele
/// frequencies alone. So a within-host model reaches the likelihood only as
/// the law \(\nu\) of the lineage count: fix \(\nu\) and the rest of MOIRE
/// cannot tell two models apart. That makes \(\nu\) the seam, and a model
/// a parameterised family of laws plus a prior over the parameters
/// (ADR-0009, design doc §2c).
///
/// Every model MOIRE has had, or plans, is a shifted binomial
///
///     d = base + Binom(trials, rate),
///
/// so the family is three coordinates and an instance is a choice of which
/// are free and what priors they carry. The named constructors below are
/// those instances; construct one rather than filling the coordinates by
/// hand, so that a reader can see which model is in play.
///
/// The rest of the sampler reads the state through three functionals of the
/// law and nothing else: the weights (`LineageWeights`), the top of the
/// support (`max_lineages`, the largest latent genotype the law admits) and
/// the mean (`effective_coi`, which centres the split-merge table
/// proposals and is the coordinate the eff-COI move walks in).
struct LineageLaw
{
    int base{1};
    int trials{0};
    double rate{0.0};

    /// MOIRE without relatedness (`allow_relatedness = FALSE`): \(m\)
    /// strains, every one an independent draw, so every locus sees exactly
    /// \(m\) lineages. The degenerate member of the family, a point mass,
    /// and the reason the family needs a shift at all.
    static LineageLaw independent_strains(int m) { return {m, 0, 0.0}; }

    /// MOIRE with relatedness: each strain after the first is an
    /// independent draw with probability \(1 - r\), otherwise a copy of one
    /// already there.
    static LineageLaw related_strains(int m, double r)
    {
        return {1, m - 1, 1.0 - r};
    }

    /// The same instance, given the independent-draw probability
    /// \(q = 1 - r\) directly. The eff-COI move sweeps \(q\), so taking
    /// \(r\) there and undoing it would move the arithmetic.
    static LineageLaw related_strains_by_rate(int m, double q)
    {
        return {1, m - 1, q};
    }

    /// The co-transmission model (ADR-0009): \(J\) inoculations, \(B\) of
    /// them carrying co-transmitted siblings, each of those showing a
    /// second lineage at a locus with probability \(\psi\).
    static LineageLaw co_transmission(int j, int b, double psi)
    {
        return {j, b, psi};
    }

    /// The law of a sample whose strains include `clones` shared clones
    /// (ADR-0014, amended 2026-11-29): each clone's strain is a lineage of
    /// its own, so the base rises to the number of clones and the other
    /// strains are the trials. Under the relatedness model that is
    /// \(d = \max(1, c) + \mathrm{Binom}(m - \max(1, c), 1 - r)\): a
    /// strain that is not a clone copies one already there with
    /// probability \(r\), whichever strain that is. A law whose base
    /// already holds the clones is returned as it is. `clones` must not
    /// exceed `max_lineages()`.
    LineageLaw with_clone_strains(int clones) const
    {
        if (clones <= base)
        {
            return *this;
        }
        return {clones, base + trials - clones, rate};
    }

    /// Effective COI, \(E[d]\). The functional the data pin down.
    double effective_coi() const { return base + trials * rate; }

    /// \(\mathrm{Var}[d]\): how much the lineage count varies from locus to
    /// locus. All that separates two instances at equal effective COI, and
    /// weakly identified (design doc §4 slice 9), which is why an instance
    /// can afford about two free parameters per sample before the rest has
    /// to be borrowed across samples.
    double dispersion() const { return trials * rate * (1.0 - rate); }

    /// The largest lineage count the law gives positive probability, and so
    /// the largest latent genotype it admits.
    int max_lineages() const { return base + trials; }
};

/// The weights of a lineage law, P(d) for each d in its support.
class LineageWeights
{
  public:
    /// Tables for laws with up to max_trials trials.
    void resize(int max_trials)
    {
        pow_rate_.assign(max_trials + 1, 0.0);
        pow_comp_.assign(max_trials + 1, 0.0);
        choose_.assign(max_trials + 1,
                       std::vector<double>(max_trials + 1, 0.0));
        for (int n = 0; n <= max_trials; ++n)
        {
            choose_[n][0] = 1.0;
            for (int i = 1; i <= n; ++i)
            {
                choose_[n][i] =
                    choose_[n - 1][i - 1] + (i <= n - 1 ? choose_[n - 1][i] : 0.0);
            }
        }
    }

    /// P(d) for d = law.base to law.max_lineages(), written to
    /// `out[d - 1]`. Entries outside that range are left as they were;
    /// every caller reads only inside it. `out` must hold at least
    /// `law.max_lineages()` entries.
    ///
    /// In linear space, from the coefficient table and two power tables, so
    /// that a rate of 0 or 1 gives exact zeros rather than the infinities a
    /// log form produces. The complement index is deliberate: the weight is
    /// \(\binom{n}{n-k} (1-q)^{n-k} q^k\) rather than the equivalent
    /// \(\binom{n}{k} q^k (1-q)^{n-k}\), which is the order (and so the
    /// rounding) of the linear-space relatedness sum this replaced. The
    /// coefficient table is built by addition, so C(n, k) and C(n, n - k)
    /// agree bit for bit and the draws do not move.
    void fill(LineageLaw const &law, std::vector<double> &out)
    {
        const int n = law.trials;
        const double complement = 1.0 - law.rate;
        pow_rate_[0] = 1.0;
        pow_comp_[0] = 1.0;
        for (int i = 1; i <= n; ++i)
        {
            pow_rate_[i] = pow_rate_[i - 1] * law.rate;
            pow_comp_[i] = pow_comp_[i - 1] * complement;
        }
        const auto &row = choose_[n];
        for (int k = 0; k <= n; ++k)
        {
            out[law.base + k - 1] = row[n - k] * pow_comp_[n - k] * pow_rate_[k];
        }
    }

  private:
    // C(n, i) for n <= max_trials, exact for every n the COI bound allows.
    std::vector<std::vector<double>> choose_{};
    std::vector<double> pow_rate_{};
    std::vector<double> pow_comp_{};
};
