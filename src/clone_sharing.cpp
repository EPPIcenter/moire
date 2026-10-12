// Shared clones (ADR-0014): the clone state, its prior terms and its moves.
//
// A sample has n = min(m, max_shared_clones) clone slots. A slot holds a
// shared clone with the clone fill rate rho, and filled slots seat at
// shared clones by a Chinese restaurant process with clone concentration
// gamma. A sample may not hold one clone in two slots; the target is the
// product of these terms with that restriction, unnormalised, so that rho
// and gamma keep their conjugate updates. Each shared clone has a founder
// allele per locus, a draw from the shared table (the population's at
// K = 1, the ancestral one at K > 1), and its carriers' transmission terms
// take their founders (TransmissionProcess) and the founder mismatch rate
// eta. A carrier's latent-genotype proposal keeps its founders, dropping
// each with probability eta (founder_latent_proposal.h).
//
// A sample's clones are kept without slot positions. Its slot term is then
// n! / (n - f)! rho^f (1 - rho)^(n - f): the positioned slots summed over
// the n! / (n - f)! ways to place f distinct clones. The slot move puts the
// clones back into uniformly random positions (their exact conditional),
// runs a Gibbs step on each positioned slot, and forgets the positions.

#include "chain.h"
#include "founder_latent_proposal.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace
{
constexpr double neg_inf = -std::numeric_limits<double>::infinity();

// log sum_a exp(x[a]) of a row of log weights.
double log_sum_exp(std::vector<double> const &x)
{
    double peak = neg_inf;
    for (const double v : x)
    {
        peak = std::max(peak, v);
    }
    if (peak == neg_inf)
    {
        return neg_inf;
    }
    double sum = 0.0;
    for (const double v : x)
    {
        sum += std::exp(v - peak);
    }
    return peak + std::log(sum);
}
}  // namespace

void Chain::initialize_clones()
{
    const std::size_t num_samples = genotyping_data.num_samples;
    const std::size_t num_loci = genotyping_data.num_loci;
    carried_clones.assign(num_samples, {});
    clone_founders.clear();
    clone_carriers.clear();
    clone_slot_prior_new.clear();
    clone_slot_prior_old.clear();
    founder_prior_new.clear();
    founder_prior_old.clear();
    if (!params.clone_sharing)
    {
        return;
    }
    clone_slot_prior_new.assign(num_samples, 0.0f);
    clone_slot_prior_old.assign(num_samples, 0.0f);
    founder_prior_new.assign(num_loci, 0.0f);
    founder_prior_old.assign(num_loci, 0.0f);
    clone_with_.assign(num_loci, {});
    clone_base_.assign(num_loci, 0.0);
    // Slots start empty, and the rates at their prior means, so that
    // starting the layer spends no draws.
    clone_fill_rate = params.clone_fill_alpha /
                      (params.clone_fill_alpha + params.clone_fill_beta);
    clone_concentration =
        params.clone_concentration_shape / params.clone_concentration_rate;
    founder_mismatch_rate =
        params.founder_mismatch_alpha /
        (params.founder_mismatch_alpha + params.founder_mismatch_beta);
    founder_mismatch_var = 1.0f;
    founder_mismatch_accept = 0;
}

std::vector<float> const &Chain::founder_table(int locus) const
{
    // A clone's carriers may sit in any population, so with several its
    // founders come from the table they all drift from.
    return uses_f_model() ? p_anc[locus] : p[0][locus];
}

double Chain::clone_slot_log_prior(int coi, int carried) const
{
    const int n = std::min(coi, params.max_shared_clones);
    if (carried > n)
    {
        return neg_inf;
    }
    double res = std::lgamma(n + 1.0) - std::lgamma(n - carried + 1.0);
    // Guarded so that an exponent of zero never meets a log of zero.
    if (carried > 0)
    {
        res += carried * std::log(static_cast<double>(clone_fill_rate));
    }
    if (n - carried > 0)
    {
        res += (n - carried) *
               std::log1p(-static_cast<double>(clone_fill_rate));
    }
    return res;
}

std::vector<int> const &Chain::founders_at(int sample, int locus)
{
    founder_scratch_.clear();
    for (const int c : carried_clones[sample])
    {
        founder_scratch_.push_back(clone_founders[c][locus]);
    }
    return founder_scratch_;
}

float Chain::founder_transmission(int sample, int locus,
                                  std::vector<int> const &founders)
{
    return calc_transmission_process(latent_genotypes_new[locus][sample],
                                     frequency_table(sample, locus),
                                     sample_law(sample), founders);
}

void Chain::founder_row(int sample, int locus, int except,
                        std::vector<double> &row, double &base)
{
    row.assign(genotyping_data.num_alleles[locus], 0.0);
    base = 0.0;
    if (genotyping_data.is_missing(locus, sample))
    {
        return;
    }
    founder_plus_.clear();
    for (const int c : carried_clones[sample])
    {
        if (c != except)
        {
            founder_plus_.push_back(clone_founders[c][locus]);
        }
    }
    base = founder_transmission(sample, locus, founder_plus_);
    // A founder outside the latent genotype cannot be present, so adding
    // it multiplies every lineage term by eta.
    const double absent =
        std::log(static_cast<double>(founder_mismatch_rate)) + base;
    std::fill(row.begin(), row.end(), absent);
    founder_plus_.push_back(-1);
    for (const int a : latent_genotypes_new[locus][sample])
    {
        founder_plus_.back() = a;
        row[a] = founder_transmission(sample, locus, founder_plus_);
    }
}

void Chain::founder_tables(int sample, int except)
{
    for (std::size_t l = 0; l < genotyping_data.num_loci; ++l)
    {
        founder_row(sample, static_cast<int>(l), except, clone_with_[l],
                    clone_base_[l]);
    }
}

int Chain::new_clone_from_tables()
{
    const std::size_t num_loci = genotyping_data.num_loci;
    int id = 0;
    while (id < static_cast<int>(clone_carriers.size()) and
           clone_carriers[id] > 0)
    {
        ++id;
    }
    if (id == static_cast<int>(clone_carriers.size()))
    {
        clone_carriers.push_back(0);
        clone_founders.emplace_back(num_loci, 0);
    }
    for (std::size_t l = 0; l < num_loci; ++l)
    {
        const auto &table = founder_table(static_cast<int>(l));
        clone_log_weights_.resize(table.size());
        for (std::size_t a = 0; a < table.size(); ++a)
        {
            clone_log_weights_[a] = static_cast<float>(
                std::log(static_cast<double>(table[a])) +
                temp * clone_with_[l][a]);
        }
        clone_founders[id][l] =
            sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
    }
    return id;
}

void Chain::commit_clone_sample(int sample)
{
    for (std::size_t l = 0; l < genotyping_data.num_loci; ++l)
    {
        calculate_genotype_likelihood(sample, l);
        save_genotype_likelihood(sample, l);
    }
    calculate_clone_slot_prior(sample);
    save_clone_slot_prior(sample);
}

void Chain::calculate_clone_slot_prior(int sample)
{
    if (!params.clone_sharing)
    {
        return;
    }
    sample_prior_total_.set(
        clone_slot_prior_new, sample,
        static_cast<float>(
            clone_slot_log_prior(m[sample], carried_count(sample))));
}

void Chain::save_clone_slot_prior(int sample)
{
    if (params.clone_sharing)
    {
        clone_slot_prior_old[sample] = clone_slot_prior_new[sample];
    }
}

void Chain::restore_clone_slot_prior(int sample)
{
    if (params.clone_sharing)
    {
        sample_prior_total_.set(clone_slot_prior_new, sample,
                                clone_slot_prior_old[sample]);
    }
}

void Chain::calculate_founder_prior(int locus)
{
    if (!params.clone_sharing)
    {
        return;
    }
    const auto &table = founder_table(locus);
    double res = 0.0;
    for (std::size_t c = 0; c < clone_founders.size(); ++c)
    {
        if (clone_carriers[c] > 0)
        {
            res += std::log(static_cast<double>(table[clone_founders[c][locus]]));
        }
    }
    founder_prior_total_.set(founder_prior_new, locus, static_cast<float>(res));
}

void Chain::save_founder_prior(int locus)
{
    if (params.clone_sharing)
    {
        founder_prior_old[locus] = founder_prior_new[locus];
    }
}

void Chain::restore_founder_prior(int locus)
{
    if (params.clone_sharing)
    {
        founder_prior_total_.set(founder_prior_new, locus,
                                 founder_prior_old[locus]);
    }
}

void Chain::count_clone_carriers()
{
    clone_carriers.assign(clone_founders.size(), 0);
    for (auto const &carried : carried_clones)
    {
        for (const int c : carried)
        {
            ++clone_carriers[c];
        }
    }
}

void Chain::calculate_clone_hyper_prior()
{
    if (!params.clone_sharing)
    {
        clone_hyper_prior_ = 0.0;
        return;
    }
    const double gamma = clone_concentration;
    const double rho = clone_fill_rate;
    int filled = 0;
    int clones = 0;
    double ewens = 0.0;
    for (const int n_c : clone_carriers)
    {
        if (n_c > 0)
        {
            filled += n_c;
            ++clones;
            ewens += std::lgamma(static_cast<double>(n_c));
        }
    }
    ewens += clones * std::log(gamma) + std::lgamma(gamma) -
             std::lgamma(gamma + filled);
    const double a = params.clone_fill_alpha;
    const double b = params.clone_fill_beta;
    const double fill_prior = (a - 1.0) * std::log(rho) +
                              (b - 1.0) * std::log1p(-rho) + std::lgamma(a + b) -
                              std::lgamma(a) - std::lgamma(b);
    const double shape = params.clone_concentration_shape;
    const double rate = params.clone_concentration_rate;
    const double concentration_prior = shape * std::log(rate) -
                                       std::lgamma(shape) +
                                       (shape - 1.0) * std::log(gamma) -
                                       rate * gamma;
    const double eta = founder_mismatch_rate;
    const double ea = params.founder_mismatch_alpha;
    const double eb = params.founder_mismatch_beta;
    const double mismatch_prior = (ea - 1.0) * std::log(eta) +
                                  (eb - 1.0) * std::log1p(-eta) +
                                  std::lgamma(ea + eb) - std::lgamma(ea) -
                                  std::lgamma(eb);
    clone_hyper_prior_ =
        ewens + fill_prior + concentration_prior + mismatch_prior;
}

void Chain::update_clone_slots(int iteration)
{
    if (!params.clone_sharing)
    {
        return;
    }
    const std::size_t num_loci = genotyping_data.num_loci;
    const double log_rho = std::log(static_cast<double>(clone_fill_rate));
    const double log_not_rho = std::log1p(-static_cast<double>(clone_fill_rate));
    const double gamma = clone_concentration;
    std::vector<double> row{};

    auto indices = std::vector<int>(genotyping_data.num_samples);
    std::iota(indices.begin(), indices.end(), 0);
    sampler.shuffle_vec(indices);

    for (const int i : indices)
    {
        const int n = std::min(m[i], params.max_shared_clones);
        slot_scratch_ = carried_clones[i];
        slot_scratch_.resize(n, -1);
        sampler.shuffle_vec(slot_scratch_);
        bool changed = false;
        bool clones_changed = false;

        for (int s = 0; s < n; ++s)
        {
            const int held = slot_scratch_[s];
            auto &carried = carried_clones[i];
            if (held >= 0)
            {
                carried.erase(std::find(carried.begin(), carried.end(), held));
                --clone_carriers[held];
            }
            founder_tables(i, -1);
            int filled_elsewhere = 0;
            for (const int n_c : clone_carriers)
            {
                filled_elsewhere += n_c;
            }
            const double log_seat = std::log(filled_elsewhere + gamma);

            double base = 0.0;
            for (const double b : clone_base_)
            {
                base += b;
            }
            clone_choices_.assign(1, -1);
            clone_log_weights_.assign(1, static_cast<float>(log_not_rho + temp * base));
            for (int c = 0; c < static_cast<int>(clone_carriers.size()); ++c)
            {
                if (clone_carriers[c] == 0 or
                    std::find(carried.begin(), carried.end(), c) != carried.end())
                {
                    continue;
                }
                double lik = 0.0;
                for (std::size_t l = 0; l < num_loci; ++l)
                {
                    lik += clone_with_[l][clone_founders[c][l]];
                }
                clone_choices_.push_back(c);
                clone_log_weights_.push_back(static_cast<float>(
                    log_rho + std::log(static_cast<double>(clone_carriers[c])) -
                    log_seat + temp * lik));
            }
            // A new clone, its founders summed against the table.
            double new_lik = 0.0;
            for (std::size_t l = 0; l < num_loci; ++l)
            {
                const auto &table = founder_table(static_cast<int>(l));
                row.resize(table.size());
                for (std::size_t a = 0; a < table.size(); ++a)
                {
                    row[a] = std::log(static_cast<double>(table[a])) +
                             temp * clone_with_[l][a];
                }
                new_lik += log_sum_exp(row);
            }
            constexpr int new_clone = -2;
            clone_choices_.push_back(new_clone);
            clone_log_weights_.push_back(static_cast<float>(
                log_rho + std::log(gamma) - log_seat + new_lik));

            int chosen = clone_choices_[sampler.sample_categorical_log(
                clone_log_weights_, clone_probs_)];
            if (chosen == new_clone)
            {
                // It may take the id `held` has just freed, with new
                // founders, so it is a change even then.
                chosen = new_clone_from_tables();
                clones_changed = true;
                changed = true;
            }
            if (chosen >= 0)
            {
                carried.push_back(chosen);
                ++clone_carriers[chosen];
            }
            if (held >= 0 and clone_carriers[held] == 0)
            {
                clones_changed = true;
            }
            changed = changed or chosen != held;
            slot_scratch_[s] = chosen;
        }

        if (changed)
        {
            commit_clone_sample(i);
        }
        if (clones_changed)
        {
            for (std::size_t l = 0; l < num_loci; ++l)
            {
                calculate_founder_prior(static_cast<int>(l));
                save_founder_prior(static_cast<int>(l));
            }
        }
    }
    calculate_clone_hyper_prior();
    llik = calc_new_likelihood();
    prior = calc_new_prior();
}

void Chain::update_founders(int iteration)
{
    if (!params.clone_sharing)
    {
        return;
    }
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int num_clones = static_cast<int>(clone_founders.size());
    std::vector<std::vector<int>> holders(num_clones);
    for (int i = 0; i < static_cast<int>(carried_clones.size()); ++i)
    {
        for (const int c : carried_clones[i])
        {
            holders[c].push_back(i);
        }
    }
    std::vector<double> weights{};
    std::vector<double> row{};
    double base = 0.0;
    for (int c = 0; c < num_clones; ++c)
    {
        if (clone_carriers[c] == 0)
        {
            continue;
        }
        for (int l = 0; l < num_loci; ++l)
        {
            const auto &table = founder_table(l);
            weights.resize(table.size());
            for (std::size_t a = 0; a < table.size(); ++a)
            {
                weights[a] = std::log(static_cast<double>(table[a]));
            }
            for (const int i : holders[c])
            {
                founder_row(i, l, c, row, base);
                for (std::size_t a = 0; a < table.size(); ++a)
                {
                    weights[a] += temp * row[a];
                }
            }
            clone_log_weights_.assign(weights.begin(), weights.end());
            const int founder =
                sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
            if (founder == clone_founders[c][l])
            {
                continue;
            }
            clone_founders[c][l] = founder;
            for (const int i : holders[c])
            {
                calculate_genotype_likelihood(i, l);
                save_genotype_likelihood(i, l);
            }
        }
    }
    for (int l = 0; l < num_loci; ++l)
    {
        calculate_founder_prior(l);
        save_founder_prior(l);
    }
    llik = calc_new_likelihood();
    prior = calc_new_prior();
}

void Chain::update_clone_fill(int iteration)
{
    if (!params.clone_sharing)
    {
        return;
    }
    int filled = 0;
    int slots = 0;
    for (std::size_t i = 0; i < carried_clones.size(); ++i)
    {
        filled += static_cast<int>(carried_clones[i].size());
        slots += std::min(m[i], params.max_shared_clones);
    }
    clone_fill_rate =
        sampler.sample_beta(params.clone_fill_alpha + filled,
                            params.clone_fill_beta + slots - filled,
                            min_sampled, max_fraction);
    for (int i = 0; i < static_cast<int>(carried_clones.size()); ++i)
    {
        calculate_clone_slot_prior(i);
        save_clone_slot_prior(i);
    }
    calculate_clone_hyper_prior();
    prior = calc_new_prior();
}

// Escobar and West (1995), section 6: given an auxiliary x ~ Beta(gamma +
// 1, N) over the N filled slots, gamma is a two-component mixture of Gamma
// draws with rate b - log x, shapes a + C and a + C - 1 for C clones,
// weighted (a + C - 1) : N (b - log x).
void Chain::update_clone_concentration(int iteration)
{
    if (!params.clone_sharing)
    {
        return;
    }
    int filled = 0;
    int clones = 0;
    for (const int n_c : clone_carriers)
    {
        if (n_c > 0)
        {
            filled += n_c;
            ++clones;
        }
    }
    const float shape = params.clone_concentration_shape;
    float rate = params.clone_concentration_rate;
    float draw_shape = shape;
    if (filled > 0)
    {
        const float aux = sampler.sample_beta(clone_concentration + 1.0f,
                                              static_cast<float>(filled),
                                              min_sampled, max_fraction);
        rate -= std::log(aux);
        const float odds = (shape + clones - 1.0f) / (filled * rate);
        draw_shape = shape + clones -
                     (sampler.sample_unif() < odds / (1.0f + odds) ? 0.0f : 1.0f);
    }
    clone_concentration =
        std::max(sampler.sample_gamma(draw_shape, 1.0f / rate), min_sampled);
    calculate_clone_hyper_prior();
    prior = calc_new_prior();
}

void Chain::update_founder_mismatch(int iteration)
{
    if (!params.clone_sharing)
    {
        return;
    }
    const auto prop_adj = sampler.sample_constrained(
        founder_mismatch_rate, founder_mismatch_var, min_sampled, max_fraction);
    const float prev = founder_mismatch_rate;
    founder_mismatch_rate = std::get<0>(prop_adj);
    const int num_samples = static_cast<int>(carried_clones.size());
    const std::size_t num_loci = genotyping_data.num_loci;
    // eta enters only the carriers' transmission terms.
    for (int i = 0; i < num_samples; ++i)
    {
        if (carried_count(i) == 0)
        {
            continue;
        }
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            calculate_genotype_likelihood(i, l);
        }
    }
    calculate_clone_hyper_prior();
    const double new_llik = calc_new_likelihood();
    const double new_prior = calc_new_prior();
    const bool reject =
        mh_reject(new_llik * temp + new_prior - get_posterior() +
                  std::get<1>(prop_adj));
    if (reject)
    {
        founder_mismatch_rate = prev;
        calculate_clone_hyper_prior();
    }
    else
    {
        llik = new_llik;
        prior = new_prior;
        ++founder_mismatch_accept;
    }
    for (int i = 0; i < num_samples; ++i)
    {
        if (carried_count(i) == 0)
        {
            continue;
        }
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            if (reject)
            {
                restore_genotype_likelihood(i, l);
            }
            else
            {
                save_genotype_likelihood(i, l);
            }
        }
    }

    // Robbins-Monro towards the usual 0.23, as for the other random walks.
    if (iteration < params.burnin and iteration > 15)
    {
        founder_mismatch_var +=
            (founder_mismatch_accept / float(iteration) - .23f) /
            std::pow(iteration + 1, .5f);
        founder_mismatch_var = std::max(founder_mismatch_var, .01f);
    }
}

float Chain::sample_latent_proposal(int sample, int locus, int bound,
                                    SampleErrorState const &state,
                                    std::vector<int> &latent)
{
    const Observation observed = observation_at(locus, sample);
    if (carried_count(sample) == 0)
    {
        return obs_.model().sample_latent_genotype(sampler, observed, bound,
                                                   state, latent);
    }
    std::vector<int> founders;
    for (const int c : carried_clones[sample])
    {
        founders.push_back(clone_founders[c][locus]);
    }
    return sample_founder_latent_genotype(obs_.model(), sampler, observed,
                                          bound, state, founders,
                                          founder_mismatch_rate, latent);
}

float Chain::latent_proposal_log_density(int sample, int locus, int bound,
                                         SampleErrorState const &state,
                                         std::vector<int> const &latent) const
{
    const Observation observed = observation_at(locus, sample);
    if (carried_count(sample) == 0)
    {
        return obs_.model().latent_genotype_log_density(observed, bound, state,
                                                        latent);
    }
    std::vector<int> founders;
    for (const int c : carried_clones[sample])
    {
        founders.push_back(clone_founders[c][locus]);
    }
    return founder_latent_genotype_log_density(obs_.model(), observed, bound,
                                               state, founders,
                                               founder_mismatch_rate, latent);
}
