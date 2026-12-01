// Shared clones (ADR-0014): the clone state, its prior terms and its moves.
//
// A sample has n = min(m, max_shared_clones) clone slots. A slot holds a
// shared clone with the clone fill rate rho, and filled slots seat at
// shared clones by a Chinese restaurant process with clone concentration
// gamma. A sample may not hold one clone in two slots, and a clone's
// carriers share one population, the clone's; the target is the product of
// these terms with those restrictions, unnormalised, so that rho and gamma
// keep their conjugate updates. Each shared clone has a founder allele per
// locus, a draw from its population's table, and its carriers' transmission
// terms take their founders (TransmissionProcess) and the founder mismatch
// rate eta.
//
// At K > 1 a carrier's label moves only with its clone group (the clones
// linked through carriers of several, and their carriers): the single-sample
// label moves skip carriers, slot moves offer only clones of the sample's
// population, and split-merge allocates clone groups whole. A carrier's latent-genotype proposal keeps its founders, dropping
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
#include <functional>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>

namespace
{
constexpr double neg_inf = -std::numeric_limits<double>::infinity();

// Burn-in adaptation of the founder mismatch rate's and the group drift's
// rate's random-walk steps (Robbins-Monro), with the values the sampler's other random walks use.
// Iterations before adapting starts, so that the acceptance rate is not read
// from a handful of proposals.
constexpr int adaptation_start = 15;
// The acceptance rate the step size is steered towards (Roberts, Gelman and
// Gilks 1997).
constexpr float target_acceptance = .23f;
// Exponent of the step's decay, (iteration + 1)^-0.5: the steps shrink
// slowly enough to reach the target and fast enough to settle.
constexpr float adaptation_decay = .5f;
// Smallest step, so that a run of rejections cannot freeze the walk.
constexpr float min_logit_step = .01f;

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
    clones_.clear();
    clone_slot_prior_new.clear();
    clone_slot_prior_old.clear();
    founder_prior_new.clear();
    founder_prior_old.clear();
    initialize_families();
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
    if (!params.initial_clones.empty() or !params.initial_families.empty())
    {
        start_given_clones();
    }
}

void Chain::start_given_clones()
{
    const int num_samples = static_cast<int>(genotyping_data.num_samples);
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    auto label_of = [](std::vector<int> const &labels, int i) {
        return labels.empty() ? -1 : labels[i];
    };
    // Clones: one per clone label, and one for each sample with a family
    // label alone. claim_clone_id skips ids with carriers, so count each
    // carrier as it is placed.
    std::map<int, int> clone_of_label;
    std::vector<int> family_label_of_clone;
    for (int i = 0; i < num_samples; ++i)
    {
        const int clone_label = label_of(params.initial_clones, i);
        const int family_label = label_of(params.initial_families, i);
        if (clone_label < 0 and family_label < 0)
        {
            continue;
        }
        int c = -1;
        if (clone_label >= 0)
        {
            const auto found = clone_of_label.find(clone_label);
            if (found != clone_of_label.end())
            {
                c = found->second;
            }
        }
        if (c < 0)
        {
            c = claim_clone_id(z[i]);
            if (clone_label >= 0)
            {
                clone_of_label[clone_label] = c;
            }
        }
        family_label_of_clone.resize(clones_.size(), -1);
        if (family_label >= 0)
        {
            if (family_label_of_clone[c] >= 0 and
                family_label_of_clone[c] != family_label)
            {
                Rcpp::stop("the carriers of one initial clone have different "
                           "initial families");
            }
            family_label_of_clone[c] = family_label;
        }
        if (!params.free_origin and clones_[c].population != z[i])
        {
            Rcpp::stop("the carriers of one initial clone are at different "
                       "populations; that needs free_origin");
        }
        carried_clones[i].push_back(c);
        ++clones_[c].carriers;
    }
    family_label_of_clone.resize(clones_.size(), -1);

    // Families: clones with one label together, every other clone alone.
    // A family's clones share an origin: the first clone's population.
    if (params.clone_families)
    {
        for (auto &meta : clones_)
        {
            meta.family = no_family;
            meta.descent = full_member_descent;
            meta.outcross = no_outcross;
        }
        families_.clear();
        family_members_.clear();
        std::map<int, int> family_of_label;
        for (int c = 0; c < static_cast<int>(clones_.size()); ++c)
        {
            if (!clones_[c].is_live())
            {
                continue;
            }
            const int label = family_label_of_clone[c];
            int f = no_family;
            if (label >= 0)
            {
                const auto found = family_of_label.find(label);
                if (found != family_of_label.end())
                {
                    f = found->second;
                    if (!params.free_origin and
                        families_[f].population != clones_[c].population)
                    {
                        Rcpp::stop("an initial family spans populations; that "
                                   "needs free_origin");
                    }
                    clones_[c].population = families_[f].population;
                }
            }
            if (f == no_family)
            {
                f = free_family_id();
                if (label >= 0)
                {
                    family_of_label[label] = f;
                }
            }
            join_family(c, f);
            // Its outsider origin at its group's origin.
            if (two_origins())
            {
                clones_[c].outsider = clones_[c].population;
            }
        }
    }

    // Founders: at each locus, the allele in every carrier's latent
    // genotype (or, if none is, in any carrier's) that is most frequent in
    // the clone's table.
    std::vector<int> carriers;
    std::vector<int> count;
    for (int c = 0; c < static_cast<int>(clones_.size()); ++c)
    {
        if (!clones_[c].is_live())
        {
            continue;
        }
        carriers.clear();
        for (int i = 0; i < num_samples; ++i)
        {
            if (std::find(carried_clones[i].begin(), carried_clones[i].end(),
                          c) != carried_clones[i].end())
            {
                carriers.push_back(i);
            }
        }
        for (int l = 0; l < num_loci; ++l)
        {
            const auto &table = p[clones_[c].population][l];
            count.assign(table.size(), 0);
            int observed = 0;
            for (const int i : carriers)
            {
                if (genotyping_data.is_missing(l, i))
                {
                    continue;
                }
                ++observed;
                if (params.marginalize_latents)
                {
                    const auto &obs = genotyping_data.get_observed_alleles(l, i);
                    for (std::size_t a = 0; a < obs.size(); ++a)
                    {
                        count[a] += (obs[a] & 1);
                    }
                }
                else
                {
                    for (const int a : latent_genotypes_new[l][i])
                    {
                        ++count[a];
                    }
                }
            }
            const int most = *std::max_element(count.begin(), count.end());
            int best = 0;
            for (int a = 0; a < static_cast<int>(table.size()); ++a)
            {
                const bool candidate =
                    observed == 0 or (most > 0 and count[a] == most);
                const bool best_candidate =
                    observed == 0 or (most > 0 and count[best] == most);
                if (candidate and (!best_candidate or table[a] > table[best]))
                {
                    best = a;
                }
            }
            clone_founders[c][l] = best;
        }
    }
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

void Chain::founders_at_into(int sample, int locus,
                             std::vector<int> &out) const
{
    out.clear();
    for (const int c : carried_clones[sample])
    {
        out.push_back(clone_founders[c][locus]);
    }
}

std::vector<int> const &Chain::founders_at(int sample, int locus)
{
    founders_at_into(sample, locus, founder_scratch_);
    return founder_scratch_;
}

float Chain::founder_transmission(int sample, int locus,
                                  std::vector<int> const &founders)
{
    if (params.marginalize_latents)
    {
        return marginalized_locus_llik(sample, locus,
                                       frequency_table(sample, locus),
                                       sample_law(sample), founders);
    }
    return calc_transmission_process(latent_genotypes_new[locus][sample],
                                     frequency_table(sample, locus),
                                     sample_law(sample), founders);
}

double Chain::founder_mass_change(LineageLaw const &law, int num_founders)
{
    const double eta = founder_mismatch_rate;
    return transmission_.founder_log_mass(law, num_founders, eta) -
           transmission_.founder_log_mass(law, num_founders + 1, eta);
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
    if (params.marginalize_latents)
    {
        double q_pos = 0.0;
        double q_neg = 0.0;
        binary_per_allele_rates(sample, locus, q_pos, q_neg);
        ++tx_evals_;
        egf_marginal_.founder_row(
            genotyping_data.get_observed_alleles(locus, sample),
            frequency_table(sample, locus), q_pos, q_neg, sample_law(sample),
            founder_plus_, founder_mismatch_rate, row, base);
        return;
    }
    base = founder_transmission(sample, locus, founder_plus_);
    // A founder outside the latent genotype cannot be present, so adding
    // it multiplies every lineage term by eta; the term's divisor Z moves
    // from that of the other founders to that of all of them.
    const double absent =
        std::log(static_cast<double>(founder_mismatch_rate)) + base +
        founder_mass_change(sample_law(sample),
                            static_cast<int>(founder_plus_.size()));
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

int Chain::claim_clone_id(int population)
{
    int id = 0;
    while (id < static_cast<int>(clones_.size()) and clones_[id].is_live())
    {
        ++id;
    }
    if (id == static_cast<int>(clones_.size()))
    {
        clones_.emplace_back();
        clone_founders.emplace_back(genotyping_data.num_loci, 0);
    }
    // Born a full member, in no family or outcross, at side *, and with
    // outsider origin at its origin (two origins) until drawn.
    CloneMeta fresh{};
    fresh.population = population;
    if (two_origins())
    {
        fresh.outsider = population;
    }
    clones_[id] = fresh;
    return id;
}

int Chain::new_clone_from_tables(int population)
{
    const std::size_t num_loci = genotyping_data.num_loci;
    const int id = claim_clone_id(population);
    for (std::size_t l = 0; l < num_loci; ++l)
    {
        const auto &table = p[population][l];
        clone_log_weights_.resize(table.size());
        for (std::size_t a = 0; a < table.size(); ++a)
        {
            clone_log_weights_[a] = static_cast<float>(
                std::log(static_cast<double>(table[a])) +
                tx_temp() * clone_with_[l][a]);
        }
        clone_founders[id][l] =
            sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
    }
    // In no family its outsider origin enters its prior alone.
    draw_outsider(id);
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
    founder_prior_total_.set(founder_prior_new, locus,
                             static_cast<float>(founder_prior_sum(locus)));
}

double Chain::founder_prior_sum(int locus)
{
    double res = 0.0;
    if (params.clone_families)
    {
        // Each family's founders with its family founders summed out; the
        // clones carried once, in no family, follow.
        collect_family_members();
        for (int f = 0; f < static_cast<int>(family_members_.size()); ++f)
        {
            if (!family_members_[f].empty())
            {
                res += family_founder_term(f, locus);
            }
        }
    }
    for (std::size_t c = 0; c < clone_founders.size(); ++c)
    {
        if (clones_[c].is_live() and !in_family(static_cast<int>(c)))
        {
            res += lone_founder_term(static_cast<int>(c), locus);
        }
    }
    return res;
}

double Chain::family_founder_term(int family, int locus)
{
    auto const &members = family_members_[family];
    auto const &table = p[clones_[members[0]].population][locus];
    if (!family_predictives_open_)
    {
        return family_locus_log_mass(family, table, members, -1, locus, nullptr);
    }
    // While the cache of predictives is open, from it: members are
    // collected in id order, as the moves that open it pass them.
    reserve_family_predictives(family + 1);
    auto &filled = family_predictive_filled_[family];
    if (filled.empty())
    {
        filled.assign(genotyping_data.num_loci, 0);
        family_predictives_[family].resize(3 * genotyping_data.num_loci);
        family_log_predictives_[family].resize(3 * genotyping_data.num_loci);
    }
    auto &terms = family_terms_[family];
    terms.resize(genotyping_data.num_loci);
    if (!(filled[locus] & 4))
    {
        terms[locus] = family_locus_log_mass(family, table, members, -1, locus, nullptr);
        filled[locus] |= 4;
    }
    return terms[locus];
}

double Chain::lone_founder_term(int clone, int locus) const
{
    const auto &table = p[clones_[clone].population][locus];
    return std::log(static_cast<double>(table[clone_founders[clone][locus]]));
}

void Chain::index_founder_terms(int locus)
{
    if (!params.clone_sharing)
    {
        return;
    }
    // calculate_founder_prior's terms, in its order.
    founder_terms_.resize(genotyping_data.num_loci);
    auto &terms = founder_terms_[locus];
    terms.value.clear();
    terms.origin.clear();
    terms.reads.clear();
    terms.unit.clear();
    if (params.clone_families)
    {
        collect_family_members();
        for (int f = 0; f < static_cast<int>(family_members_.size()); ++f)
        {
            if (!family_members_[f].empty())
            {
                terms.value.push_back(family_founder_term(f, locus));
                terms.origin.push_back(clones_[family_members_[f][0]].population);
                terms.reads.push_back(family_outsider_sites(f));
                terms.unit.push_back(f);
            }
        }
    }
    for (std::size_t c = 0; c < clone_founders.size(); ++c)
    {
        if (clones_[c].is_live() and !in_family(static_cast<int>(c)))
        {
            terms.value.push_back(lone_founder_term(static_cast<int>(c), locus));
            terms.origin.push_back(clones_[c].population);
            terms.reads.emplace_back();
            terms.unit.push_back(-1 - static_cast<int>(c));
        }
    }
    terms.proposed = terms.value;
}

std::vector<int> Chain::family_outsider_sites(int family) const
{
    std::vector<int> res;
    if (!two_origins())
    {
        return res;
    }
    auto const &members = family_members_[family];
    const int origin = clones_[members[0]].population;
    for (const int c : members)
    {
        const int e = clones_[c].outsider;
        if (clones_[c].is_partial() and e != origin and
            std::find(res.begin(), res.end(), e) == res.end())
        {
            res.push_back(e);
        }
    }
    return res;
}

void Chain::index_all_founder_terms()
{
    for (int l = 0; l < static_cast<int>(genotyping_data.num_loci); ++l)
    {
        index_founder_terms(l);
    }
}

double Chain::family_founder_term_with(int family, int locus,
                                       UrnFounderLaw &law,
                                       FamilyLawInputScratch &in) const
{
    auto const &members = family_members_[family];
    auto const &table = p[clones_[members[0]].population][locus];
    bool partial = false;
    bool crossed = false;
    bool sided = false;
    fill_family_law_inputs_into(in, table, members, -1, locus, partial, crossed,
                                sided);
    return law.locus_log_mass(
        family, locus, table, in.founders, nullptr,
        partial ? &in.shares : nullptr, partial ? &in.fresh : nullptr,
        crossed ? &in.outcross : nullptr, likeness_of(family),
        sided ? &in.sides : nullptr, nullptr);
}

double Chain::founder_prior_sum_with(int locus, UrnFounderLaw &law,
                                     FamilyLawInputScratch &in) const
{
    double res = 0.0;
    if (params.clone_families)
    {
        for (int f = 0; f < static_cast<int>(family_members_.size()); ++f)
        {
            if (!family_members_[f].empty())
            {
                res += family_founder_term_with(f, locus, law, in);
            }
        }
    }
    for (std::size_t c = 0; c < clone_founders.size(); ++c)
    {
        if (clones_[c].is_live() and !in_family(static_cast<int>(c)))
        {
            res += lone_founder_term(static_cast<int>(c), locus);
        }
    }
    return res;
}

double Chain::founder_prior_for_pop_with(int locus, int population,
                                         UrnFounderLaw &law,
                                         FamilyLawInputScratch &in)
{
    if (!params.clone_sharing)
    {
        return 0.0;
    }
    auto &terms = founder_terms_[locus];
    double res = 0.0;
    for (std::size_t t = 0; t < terms.value.size(); ++t)
    {
        const int unit = terms.unit[t];
        terms.proposed[t] =
            !founder_term_reads(terms, t, population) ? terms.value[t]
            : unit >= 0 ? family_founder_term_with(unit, locus, law, in)
                        : lone_founder_term(-1 - unit, locus);
        res += terms.proposed[t];
    }
    return res;
}

void Chain::calculate_founder_prior(int locus, int population)
{
    if (!params.clone_sharing)
    {
        return;
    }
    auto &terms = founder_terms_[locus];
    double res = 0.0;
    for (std::size_t t = 0; t < terms.value.size(); ++t)
    {
        const int unit = terms.unit[t];
        terms.proposed[t] = !founder_term_reads(terms, t, population) ? terms.value[t]
                            : unit >= 0 ? family_founder_term(unit, locus)
                                        : lone_founder_term(-1 - unit, locus);
        res += terms.proposed[t];
    }
    founder_prior_total_.set(founder_prior_new, locus, static_cast<float>(res));
}

void Chain::keep_founder_terms(int locus)
{
    if (params.clone_sharing)
    {
        auto &terms = founder_terms_[locus];
        terms.value = terms.proposed;
    }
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

void Chain::index_clone_populations()
{
    clones_.resize(clone_founders.size());
    for (auto &meta : clones_)
    {
        meta.population = no_population;
    }
    for (std::size_t i = 0; i < carried_clones.size(); ++i)
    {
        for (const int c : carried_clones[i])
        {
            clones_[c].population = z[i];
        }
    }
}

void Chain::count_clone_carriers()
{
    clones_.resize(clone_founders.size());
    for (auto &meta : clones_)
    {
        meta.carriers = 0;
    }
    for (auto const &carried : carried_clones)
    {
        for (const int c : carried)
        {
            ++clones_[c].carriers;
        }
    }
}

Chain::FilledSlots Chain::count_filled_slots() const
{
    FilledSlots res{};
    for (auto const &meta : clones_)
    {
        if (meta.is_live())
        {
            res.filled += meta.carriers;
            ++res.clones;
        }
    }
    return res;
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
    const FilledSlots counts = count_filled_slots();
    const int filled = counts.filled;
    const int clones = counts.clones;
    double ewens = 0.0;
    for (auto const &meta : clones_)
    {
        if (meta.is_live())
        {
            ewens += std::lgamma(static_cast<double>(meta.carriers));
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
    if (params.clone_families)
    {
        clone_hyper_prior_ += family_hyper_log_prior();
    }
    if (two_origins())
    {
        clone_hyper_prior_ += outsider_log_prior_sum();
    }
    if (sides_active())
    {
        clone_hyper_prior_ += side_log_prior_sum();
    }
    // Each origin, uniform over the sites.
    if (params.free_origin)
    {
        clone_hyper_prior_ -=
            origin_count() * std::log(static_cast<double>(p.size()));
    }
}

double Chain::family_partition_log_prior(int n, int families, double xi) const
{
    if (n <= 1)
    {
        return 0.0;
    }
    const double delta = family_concentration_at(n, xi);
    return families * std::log(delta) + std::lgamma(delta) - std::lgamma(delta + n);
}

double Chain::family_hyper_log_prior() const
{
    // The partition of shared clones into families (Ewens at delta(n)), and
    // the rescaled Beta prior on phi and the Beta prior on xi.
    int clones = 0;
    int families = 0;
    double res = 0.0;
    for (auto const &fam : families_)
    {
        if (fam.is_live())
        {
            clones += fam.clones;
            ++families;
            res += std::lgamma(static_cast<double>(fam.clones));
        }
    }
    const double xi = family_joining_rate;
    res += family_partition_log_prior(clones, families, xi);
    // Each family's parent likeness, with two parents.
    if (likeness_active())
    {
        for (auto const &fam : families_)
        {
            if (fam.is_live())
            {
                res += likeness_log_prior(fam.likeness);
            }
        }
    }
    // (F - F_min) / (F_max - F_min) ~ Beta(a, b), so F's density carries
    // 1 / (F_max - F_min). The parent law has no F.
    if (params.group_parents == 0)
    {
        const double drift_min = params.group_drift_min;
        const double drift_range = params.group_drift_max - drift_min;
        const double u = (urn_law.drift - drift_min) / drift_range;
        const double a = params.group_drift_alpha;
        const double b = params.group_drift_beta;
        res += (a - 1.0) * std::log(u) + (b - 1.0) * std::log1p(-u) +
               std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) -
               std::log(drift_range);
    }
    const double ja = params.family_join_alpha;
    const double jb = params.family_join_beta;
    res += (ja - 1.0) * std::log(xi) + (jb - 1.0) * std::log1p(-xi) +
           std::lgamma(ja + jb) - std::lgamma(ja) - std::lgamma(jb);
    // Each clone's descent level while it is in a family, and the Beta
    // prior on the partial members' share.
    if (descent_active())
    {
        for (int c = 0; c < static_cast<int>(clones_.size()); ++c)
        {
            if (in_family(c))
            {
                res += descent_log_prior(clones_[c].descent);
            }
        }
        // With outcrosses, each family's partial members' blocks, a Chinese
        // restaurant process at theta over its n partial members:
        // theta^blocks prod_blocks (size - 1)! / prod_(i < n) (theta + i).
        if (outcross_active())
        {
            const double theta = params.outcross_concentration;
            std::vector<int> partial(families_.size(), 0);
            std::vector<int> blocks(families_.size(), 0);
            int ids = 1;
            for (auto const &meta : clones_)
            {
                ids = std::max(ids, meta.outcross + 1);
            }
            std::vector<int> block_size(ids, 0);
            for (int c = 0; c < static_cast<int>(clones_.size()); ++c)
            {
                if (!in_family(c) or !clones_[c].is_partial())
                {
                    continue;
                }
                const int g = clones_[c].family;
                ++partial[g];
                const int s = clones_[c].outcross;
                if (s == no_outcross or block_size[s]++ == 0)
                {
                    ++blocks[g];
                }
            }
            for (const int size : block_size)
            {
                if (size > 1)
                {
                    res += std::lgamma(static_cast<double>(size));
                }
            }
            for (std::size_t g = 0; g < families_.size(); ++g)
            {
                if (partial[g] > 0)
                {
                    res += blocks[g] * std::log(theta) + std::lgamma(theta) -
                           std::lgamma(theta + partial[g]);
                }
            }
        }
        const double w = partial_member_rate;
        const double da = params.descent_share_alpha;
        const double db = params.descent_share_beta;
        res += (da - 1.0) * std::log(w) + (db - 1.0) * std::log1p(-w) +
               std::lgamma(da + db) - std::lgamma(da) - std::lgamma(db);
    }
    return res;
}

void Chain::fill_slot_families(int sample, int except)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int families = static_cast<int>(families_.size());
    slot_family_locus_.assign(static_cast<std::size_t>(families) * num_loci, 0);
    slot_family_score_.assign(families, -1);
    slot_family_candidates_.clear();
    for (int c = 0; c < static_cast<int>(clones_.size()); ++c)
    {
        // The groups the new clone could join (new_clone_family_log_weights).
        if (c == except or !in_family(c) or
            (!params.free_origin and clones_[c].population != z[sample]))
        {
            continue;
        }
        const int g = clones_[c].family;
        if (slot_family_score_[g] < 0)
        {
            slot_family_score_[g] = 0;
            slot_family_candidates_.push_back(g);
        }
        char *held = &slot_family_locus_[static_cast<std::size_t>(g) * num_loci];
        for (int l = 0; l < num_loci; ++l)
        {
            if (!held[l] and slot_latent_[l][clone_founders[c][l]])
            {
                held[l] = 1;
                ++slot_family_score_[g];
            }
        }
    }
    // The K highest scores and every group tied with the K-th: no tie is
    // broken by id, which the model does not have (a new clone or group
    // takes the lowest free one), so that the set is the same however the
    // state's clones and groups are numbered.
    slot_family_allowed_.assign(families, 0);
    auto &candidates = slot_family_candidates_;
    const int limit = params.slot_group_limit;
    int least = 0;
    if (static_cast<int>(candidates.size()) > limit)
    {
        slot_family_ranked_.clear();
        for (const int g : candidates)
        {
            slot_family_ranked_.push_back(slot_family_score_[g]);
        }
        std::nth_element(slot_family_ranked_.begin(), slot_family_ranked_.begin() + (limit - 1),
                         slot_family_ranked_.end(), std::greater<int>());
        least = slot_family_ranked_[limit - 1];
    }
    for (const int g : candidates)
    {
        slot_family_allowed_[g] = slot_family_score_[g] >= least;
    }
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
    // The move is Gibbs and reads no founder prior, so the founder prior is
    // rescored once, after the last sample, if any sample's clones changed.
    bool any_clones_changed = false;
    {
        FamilyPredictiveScope predictive_scope(*this);
        // With families active a new clone enters the family process, summed
        // over the families it could join; otherwise over its founders alone.
        const bool new_in_family = families_active();
        slot_families_limited_ = new_in_family and params.slot_group_limit > 0;
        if (new_in_family)
        {
            if (params.free_origin)
            {
                origin_tables_.fill(p);
            }
        }
        else
        {
            slot_log_tables_.resize(p.size());
            for (std::size_t k = 0; k < p.size(); ++k)
            {
                slot_log_tables_[k].resize(num_loci);
                for (std::size_t l = 0; l < num_loci; ++l)
                {
                    auto const &table = p[k][l];
                    auto &logs = slot_log_tables_[k][l];
                    logs.resize(table.size());
                    for (std::size_t a = 0; a < table.size(); ++a)
                    {
                        logs[a] = std::log(static_cast<double>(table[a]));
                    }
                }
            }
        }

        // A slot's options (clone_choices_) and their log weights
        // (clone_log_weights_) for sample i, given the clones it carries.
        const auto fill_slot_weights = [&](int i) {
            const int pop = z[i];
            auto const &carried = carried_clones[i];
            founder_tables(i, -1);
            int filled_elsewhere = 0;
            for (auto const &meta : clones_)
            {
                filled_elsewhere += meta.carriers;
            }
            const double log_seat = std::log(filled_elsewhere + gamma);

            double base = 0.0;
            for (const double b : clone_base_)
            {
                base += b;
            }
            clone_choices_.assign(1, empty_slot_choice);
            clone_log_weights_.assign(1, static_cast<float>(log_not_rho + tx_temp() * base));
            for (int c = 0; c < static_cast<int>(clones_.size()); ++c)
            {
                // Only clones of the sample's population: their carriers
                // share it. With free origins, any clone.
                if (!clones_[c].is_live() or
                    (!params.free_origin and clones_[c].population != pop) or
                    std::find(carried.begin(), carried.end(), c) != carried.end())
                {
                    continue;
                }
                double lik = 0.0;
                for (std::size_t l = 0; l < num_loci; ++l)
                {
                    lik += clone_with_[l][clone_founders[c][l]];
                }
                // With families active the clone is in a family already
                // (clone_joins_families), so taking it changes no family.
                clone_choices_.push_back(c);
                clone_log_weights_.push_back(static_cast<float>(
                    log_rho + std::log(static_cast<double>(clones_[c].carriers)) -
                    log_seat + tx_temp() * lik));
            }
            // A new clone in the sample's population, its founders summed
            // against that population's table, or over the families it could
            // join.
            double new_lik = 0.0;
            if (new_in_family)
            {
                new_lik = new_clone_family_log_weights(pop);
            }
            else
            {
                // With free origins, summed over its origin too.
                const int sites = params.free_origin ? static_cast<int>(p.size()) : 1;
                origin_by_site_.assign(sites, 0.0);
                for (int d = 0; d < sites; ++d)
                {
                    const int k = params.free_origin ? d : pop;
                    for (std::size_t l = 0; l < num_loci; ++l)
                    {
                        const auto &logs = slot_log_tables_[k][l];
                        row.resize(logs.size());
                        for (std::size_t a = 0; a < logs.size(); ++a)
                        {
                            row[a] = logs[a] + tx_temp() * clone_with_[l][a];
                        }
                        origin_by_site_[d] += log_sum_exp(row);
                    }
                }
                new_lik = params.free_origin ? origin_log_mass(origin_by_site_)
                                             : origin_by_site_[0];
            }
            clone_choices_.push_back(new_clone_choice);
            clone_log_weights_.push_back(static_cast<float>(
                log_rho + std::log(gamma) - log_seat + new_lik));
        };

        for (const int i : indices)
        {
            const int pop = z[i];
            const int n = std::min(m[i], params.max_shared_clones);
            if (slot_families_limited_ and n > 0)
            {
                slot_latent_.resize(num_loci);
                for (std::size_t l = 0; l < num_loci; ++l)
                {
                    slot_latent_[l].assign(genotyping_data.num_alleles[l], 0);
                    if (params.marginalize_latents)
                    {
                        if (!genotyping_data.is_missing(l, i))
                        {
                            const auto &obs =
                                genotyping_data.get_observed_alleles(l, i);
                            for (std::size_t a = 0; a < obs.size(); ++a)
                            {
                                slot_latent_[l][a] = (obs[a] & 1) ? 1 : 0;
                            }
                        }
                    }
                    else
                    {
                        for (const int a : latent_genotypes_new[l][i])
                        {
                            slot_latent_[l][a] = 1;
                        }
                    }
                }
            }
            slot_scratch_ = carried_clones[i];
            slot_scratch_.resize(n, empty_slot_choice);
            sampler.shuffle_vec(slot_scratch_);
            bool changed = false;
            bool clones_changed = false;
            // A slot left empty leaves the state as its weights took it, so an
            // empty slot after it has the same weights.
            bool weights_current = false;

            for (int s = 0; s < n; ++s)
            {
                const int held = slot_scratch_[s];
                // A clone carried here only and in an outcross stays: the move
                // makes no outcross clone, so it could not propose the reverse.
                // On the other states it is the Gibbs step restricted to them.
                if (held != empty_slot_choice and clones_[held].carriers == 1 and
                    clone_in_outcross(held))
                {
                    continue;
                }
                // With a limit on the groups a new clone may join, the step
                // is the Gibbs step restricted to the states in which the
                // slot is empty, holds a clone carried elsewhere, holds a new
                // clone in a group of its own or holds a new clone in an
                // allowed group. The allowed groups are a function of what
                // the slot's state leaves alone, read without ids
                // (fill_slot_families: the slot's clone is left out where it
                // has no other carrier, and with it goes any group it was
                // alone in), so they are the same from every one of those
                // states, and the draw from their conditional keeps the
                // posterior. A slot whose clone, carried here only, is in a
                // group of two or more that is not allowed is outside them,
                // and stays: from inside, no draw reaches it, so the step is
                // the identity there and the restricted Gibbs step elsewhere,
                // each reversible. The family step and the kin moves join and
                // leave every group, so the chain still reaches each one.
                if (slot_families_limited_ and (held != empty_slot_choice or !weights_current))
                {
                    const bool alone = held != empty_slot_choice and clones_[held].carriers == 1;
                    fill_slot_families(i, alone ? held : empty_slot_choice);
                    if (alone and in_family(held) and families_[clones_[held].family].clones >= 2 and
                        !slot_family_allowed_[clones_[held].family])
                    {
                        continue;
                    }
                }
                auto &carried = carried_clones[i];
                if (held != empty_slot_choice)
                {
                    carried.erase(std::find(carried.begin(), carried.end(), held));
                    --clones_[held].carriers;
                    // A clone that leaves the family process (left with no
                    // carrier) leaves its family.
                    if (in_family(held) and !clone_joins_families(held))
                    {
                        leave_family(held);
                        clones_changed = true;
                    }
                }
                if (held != empty_slot_choice or !weights_current)
                {
                    fill_slot_weights(i);
                }

                int chosen = clone_choices_[sampler.sample_categorical_log(
                    clone_log_weights_, clone_probs_)];
                weights_current = chosen == empty_slot_choice;
                if (chosen == new_clone_choice)
                {
                    // It may take the id `held` has just freed, with new
                    // founders, so it is a change even then.
                    chosen = new_in_family      ? new_clone_in_family(pop)
                             : params.free_origin ? new_clone_from_tables(draw_origin())
                                                  : new_clone_from_tables(pop);
                    clones_changed = true;
                    changed = true;
                }
                if (chosen >= 0)
                {
                    carried.push_back(chosen);
                    ++clones_[chosen].carriers;
                }
                if (held != empty_slot_choice and !clones_[held].is_live())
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
            any_clones_changed = any_clones_changed or clones_changed;
        }
    }
    slot_families_limited_ = false;
    if (any_clones_changed)
    {
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            calculate_founder_prior(static_cast<int>(l));
            save_founder_prior(static_cast<int>(l));
        }
    }
    calculate_clone_hyper_prior();
    accept_llik(calc_new_likelihood());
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
    if (params.clone_families)
    {
        collect_family_members();
    }
    // Clones in random order. Ids say nothing about the clone state in the
    // posterior, but the chain does not keep them exchangeable (a new clone
    // takes the lowest free id), so a scan in id order would make the
    // move's effect on the clone state depend on them, and it then failed
    // to keep the posterior after the slot move.
    founder_order_.resize(num_clones);
    std::iota(founder_order_.begin(), founder_order_.end(), 0);
    sampler.shuffle_vec(founder_order_);
    for (const int c : founder_order_)
    {
        if (!clones_[c].is_live())
        {
            continue;
        }
        for (int l = 0; l < num_loci; ++l)
        {
            const auto &table = p[clones_[c].population][l];
            weights.resize(table.size());
            if (clone_in_outcross(c))
            {
                // In an outcross: the family's founders' mass at each allele.
                outcross_founder_log_weights(c, l, table, weights);
            }
            else if (in_family(c))
            {
                // The founder's prior given its family's other founders, at
                // its side.
                const int side = side_of(c);
                const int g = clones_[c].family;
                family_locus_log_mass(g, table, family_members_[g], c, l, &weights,
                                      side != side_index(ParentSide::Any) ? &family_side_scratch_
                                                                          : nullptr);
                if (side != side_index(ParentSide::Any))
                {
                    weights.swap(family_side_scratch_[side - 1]);
                }
                // At a partial member's share, less of the parents' part,
                // its other alleles from its outsider origin's table. Alone
                // in its family, its share of the table and the rest of its
                // outsider origin's; without two origins that is the table
                // at any share.
                if (clone_is_partial(c) and (two_origins() or family_members_[g].size() >= 2))
                {
                    const double total = table_total(table);
                    const double share = descent_share_of(c);
                    auto const &outsider = p[outsider_of(c)][l];
                    const double outsider_total = table_total(outsider);
                    for (std::size_t a = 0; a < table.size(); ++a)
                    {
                        const double pa = table[a] / total;
                        weights[a] = urn_law.share_predictive(weights[a], pa, share,
                                                              outsider[a] / outsider_total);
                    }
                }
                for (double &w : weights)
                {
                    w = std::log(w);
                }
            }
            else
            {
                for (std::size_t a = 0; a < table.size(); ++a)
                {
                    weights[a] = std::log(static_cast<double>(table[a]));
                }
            }
            for (const int i : holders[c])
            {
                founder_row(i, l, c, row, base);
                for (std::size_t a = 0; a < table.size(); ++a)
                {
                    weights[a] += sample_temp(i) * row[a];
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
    accept_llik(calc_new_likelihood());
    prior = calc_new_prior();
}

void Chain::outcross_founder_log_weights(int clone, int locus,
                                         std::vector<float> const &table,
                                         std::vector<double> &weights)
{
    // The clone's founder enters the parents' sum through its outcross's
    // factor, which has no closed form per allele: the sum at each allele,
    // as the share of the family's mass the founder takes.
    const int family = clones_[clone].family;
    const int held = clone_founders[clone][locus];
    double peak = -std::numeric_limits<double>::infinity();
    for (std::size_t a = 0; a < table.size(); ++a)
    {
        clone_founders[clone][locus] = static_cast<int>(a);
        weights[a] =
            family_locus_log_mass(family, table, family_members_[family], -1, locus, nullptr);
        peak = std::max(peak, weights[a]);
    }
    clone_founders[clone][locus] = held;
    for (double &w : weights)
    {
        w -= peak;
    }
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
    const FilledSlots counts = count_filled_slots();
    const int filled = counts.filled;
    const int clones = counts.clones;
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
        mh_reject(tempered_llik(new_llik) + new_prior - get_posterior() +
                  std::get<1>(prop_adj));
    if (reject)
    {
        founder_mismatch_rate = prev;
        calculate_clone_hyper_prior();
    }
    else
    {
        accept_llik(new_llik);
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

    adapt_logit_step(founder_mismatch_var, founder_mismatch_accept, iteration);
}

void Chain::adapt_logit_step(float &var, int accepted, int iteration,
                             int first) const
{
    const int runs = iteration - first;
    if (iteration < params.burnin and runs > adaptation_start)
    {
        var += (accepted / float(runs) - target_acceptance) /
               std::pow(runs + 1, adaptation_decay);
        var = std::max(var, min_logit_step);
    }
}

template <typename Rng>
float Chain::sample_latent_proposal_with(Rng &rng, int sample, int locus,
                                         int bound,
                                         SampleErrorState const &state,
                                         std::vector<int> &latent,
                                         std::vector<int> &founder_buf) const
{
    founders_at_into(sample, locus, founder_buf);
    return sample_founder_latent_genotype(
        obs_.model(), rng, observation_at(locus, sample), bound, state,
        founder_buf, founder_mismatch_rate, latent);
}

template float Chain::sample_latent_proposal_with<Sampler>(
    Sampler &, int, int, int, SampleErrorState const &, std::vector<int> &,
    std::vector<int> &) const;
template float Chain::sample_latent_proposal_with<moire_parallel::DetRng>(
    moire_parallel::DetRng &, int, int, int, SampleErrorState const &,
    std::vector<int> &, std::vector<int> &) const;

float Chain::latent_proposal_log_density_with(
    int sample, int locus, int bound, SampleErrorState const &state,
    std::vector<int> const &latent, std::vector<int> &founder_buf) const
{
    founders_at_into(sample, locus, founder_buf);
    return founder_latent_genotype_log_density(
        obs_.model(), observation_at(locus, sample), bound, state, founder_buf,
        founder_mismatch_rate, latent);
}

float Chain::sample_latent_proposal(int sample, int locus, int bound,
                                    SampleErrorState const &state,
                                    std::vector<int> &latent)
{
    return sample_latent_proposal_with(sampler, sample, locus, bound, state,
                                       latent, founder_scratch_);
}

float Chain::latent_proposal_log_density(int sample, int locus, int bound,
                                         SampleErrorState const &state,
                                         std::vector<int> const &latent)
{
    return latent_proposal_log_density_with(sample, locus, bound, state, latent,
                                            founder_scratch_);
}

std::vector<Chain::CloneGroup> Chain::find_clone_groups() const
{
    const int num_clones = static_cast<int>(clone_founders.size());
    std::vector<int> parent(num_clones);
    std::iota(parent.begin(), parent.end(), 0);
    const auto root = [&parent](int c) {
        while (parent[c] != c)
        {
            parent[c] = parent[parent[c]];
            c = parent[c];
        }
        return c;
    };
    for (auto const &carried : carried_clones)
    {
        for (std::size_t q = 1; q < carried.size(); ++q)
        {
            parent[root(carried[q])] = root(carried[0]);
        }
    }
    if (params.clone_families)
    {
        // A family's clones share a population too.
        std::vector<int> first(families_.size(), -1);
        for (int c = 0; c < num_clones; ++c)
        {
            if (!in_family(c))
            {
                continue;
            }
            int &f = first[clones_[c].family];
            if (f < 0)
            {
                f = c;
            }
            else
            {
                parent[root(c)] = root(f);
            }
        }
    }
    std::vector<int> group_of(num_clones, -1);
    std::vector<CloneGroup> groups;
    for (int i = 0; i < static_cast<int>(carried_clones.size()); ++i)
    {
        if (carried_clones[i].empty())
        {
            continue;
        }
        const int r = root(carried_clones[i][0]);
        if (group_of[r] < 0)
        {
            group_of[r] = static_cast<int>(groups.size());
            groups.emplace_back();
        }
        groups[group_of[r]].samples.push_back(i);
    }
    for (int c = 0; c < num_clones; ++c)
    {
        if (clones_[c].is_live())
        {
            groups[group_of[root(c)]].clones.push_back(c);
        }
    }
    return groups;
}

void Chain::group_locus_classes(CloneGroup const &group, int locus,
                                GroupLocusClasses &out) const
{
    const int num_clones = static_cast<int>(group.clones.size());
    const int num_alleles = genotyping_data.num_alleles[locus];
    out.alleles.resize(num_clones);
    out.rest.resize(num_clones);
    out.radix.assign(num_clones, 0);
    out.configurations = 1;
    auto &seen = group_seen_;
    seen.resize(num_alleles);
    for (int q = 0; q < num_clones; ++q)
    {
        const int c = group.clones[q];
        out.alleles[q].clear();
        out.rest[q].clear();
        if (params.marginalize_latents)
        {
            // Under EGF marginalization every allele can belong to a latent
            // genotype via false negative and carries its own frequency, so no
            // two alleles share an equivalence class.
            out.alleles[q].resize(num_alleles);
            std::iota(out.alleles[q].begin(), out.alleles[q].end(), 0);
            out.radix[q] = num_alleles;
            out.configurations = std::min(out.configurations * out.radix[q],
                                          max_group_founder_classes + 1);
            continue;
        }
        std::fill(seen.begin(), seen.end(), 0);
        for (const int i : group.samples)
        {
            auto const &carried = carried_clones[i];
            if (genotyping_data.is_missing(locus, i) or
                std::find(carried.begin(), carried.end(), c) == carried.end())
            {
                continue;
            }
            for (const int a : latent_genotypes_new[locus][i])
            {
                seen[a] = 1;
            }
        }
        for (int a = 0; a < num_alleles; ++a)
        {
            (seen[a] ? out.alleles[q] : out.rest[q]).push_back(a);
        }
        out.radix[q] = static_cast<int>(out.alleles[q].size()) +
                       (out.rest[q].empty() ? 0 : 1);
        // Saturates past the bound rather than overflow.
        out.configurations = std::min(out.configurations * out.radix[q],
                                      max_group_founder_classes + 1);
    }
}

void Chain::carrier_class_terms(std::vector<int> const &samples,
                                std::vector<std::vector<int>> const &held,
                                GroupLocusClasses const &classes, int locus,
                                std::vector<float> const &table)
{
    carrier_tx_.resize(samples.size());
    auto &founders = carrier_founders_;
    for (std::size_t s = 0; s < samples.size(); ++s)
    {
        const int i = samples[s];
        auto &terms = carrier_tx_[s];
        terms.clear();
        if (genotyping_data.is_missing(locus, i))
        {
            continue;
        }
        auto const &latent = latent_genotypes_new[locus][i];
        const LineageLaw law = sample_law(i);
        int size = 1;
        for (const int q : held[s])
        {
            size *= classes.radix[q];
        }
        terms.resize(size);
        for (int key = 0; key < size; ++key)
        {
            int rem = key;
            founders.clear();
            for (const int q : held[s])
            {
                const int d = rem % classes.radix[q];
                rem /= classes.radix[q];
                founders.push_back(d < static_cast<int>(classes.alleles[q].size())
                                       ? classes.alleles[q][d]
                                       : classes.rest[q][0]);
            }
            terms[key] = params.marginalize_latents
                             ? marginalized_locus_llik(i, locus, table, law,
                                                       founders)
                             : calc_transmission_process(latent, table, law,
                                                         founders);
        }
    }
}

int Chain::carrier_class_key(std::vector<int> const &held,
                             GroupLocusClasses const &classes,
                             std::vector<int> const &digit)
{
    int key = 0;
    int stride = 1;
    for (const int q : held)
    {
        key += digit[q] * stride;
        stride *= classes.radix[q];
    }
    return key;
}

void Chain::held_positions(CloneGroup const &group,
                           std::vector<std::vector<int>> &held) const
{
    held.resize(group.samples.size());
    for (std::size_t s = 0; s < group.samples.size(); ++s)
    {
        held[s].clear();
        for (const int c : carried_clones[group.samples[s]])
        {
            held[s].push_back(static_cast<int>(
                std::find(group.clones.begin(), group.clones.end(), c) -
                group.clones.begin()));
        }
    }
}

double Chain::group_locus_log_weights(CloneGroup const &group,
                                      std::vector<std::vector<int>> const &held,
                                      int locus, int k,
                                      GroupLocusClasses const &classes,
                                      std::vector<double> &out)
{
    const int num_clones = static_cast<int>(group.clones.size());
    const auto &table = p[k][locus];
    // Each class's log table mass; the rest class is represented by any
    // of its alleles, absent in every carrier.
    auto &log_mass = group_log_mass_;
    log_mass.resize(num_clones);
    for (int q = 0; q < num_clones; ++q)
    {
        log_mass[q].clear();
        for (const int a : classes.alleles[q])
        {
            log_mass[q].push_back(std::log(static_cast<double>(table[a])));
        }
        if (!classes.rest[q].empty())
        {
            double mass = 0.0;
            for (const int a : classes.rest[q])
            {
                mass += table[a];
            }
            log_mass[q].push_back(std::log(mass));
        }
    }
    carrier_class_terms(group.samples, held, classes, locus, table);
    out.assign(classes.configurations, 0.0);
    auto &digit = group_digit_;
    digit.assign(num_clones, 0);
    for (int t = 0; t < classes.configurations; ++t)
    {
        int rem = t;
        double w = 0.0;
        for (int q = 0; q < num_clones; ++q)
        {
            digit[q] = rem % classes.radix[q];
            rem /= classes.radix[q];
            w += log_mass[q][digit[q]];
        }
        double tx = 0.0;
        for (std::size_t s = 0; s < group.samples.size(); ++s)
        {
            if (!carrier_tx_[s].empty())
            {
                tx += carrier_tx_[s][carrier_class_key(held[s], classes, digit)];
            }
        }
        out[t] = w + tx_temp() * tx;
    }
    return log_sum_exp(out);
}

int Chain::move_clone_group(CloneGroup const &group, std::vector<float> &probs)
{
    const int num_populations = params.num_populations;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    auto &classes = group_classes_;
    classes.resize(num_loci);
    for (int l = 0; l < num_loci; ++l)
    {
        group_locus_classes(group, l, classes[l]);
        if (classes[l].configurations > max_group_founder_classes)
        {
            return -1;
        }
    }
    auto &lw = group_log_weights_;
    lw.resize(num_populations);
    for (auto &by_locus : lw)
    {
        by_locus.resize(num_loci);
    }
    auto &held = group_held_;
    held_positions(group, held);

    // The population's conditional: every carrier's label terms, and the
    // founders summed out locus by locus.
    for (int k = 0; k < num_populations; ++k)
    {
        double w = 0.0;
        for (const int i : group.samples)
        {
            w += std::log(static_cast<double>(pi[k])) + label_log_prior(i, k);
        }
        for (int l = 0; l < num_loci; ++l)
        {
            w += group_locus_log_weights(group, held, l, k, classes[l], lw[k][l]);
        }
        z_log_weights_[k] = static_cast<float>(w);
    }
    const int k_new = sampler.sample_categorical_log(z_log_weights_, probs);

    // Then its founders from their conditional under that population.
    const int num_clones = static_cast<int>(group.clones.size());
    for (int l = 0; l < num_loci; ++l)
    {
        auto const &cl = classes[l];
        clone_log_weights_.assign(lw[k_new][l].begin(), lw[k_new][l].end());
        int rem = sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
        for (int q = 0; q < num_clones; ++q)
        {
            const int d = rem % cl.radix[q];
            rem /= cl.radix[q];
            int founder;
            if (d < static_cast<int>(cl.alleles[q].size()))
            {
                founder = cl.alleles[q][d];
            }
            else
            {
                const auto &table = p[k_new][l];
                clone_log_weights_.clear();
                for (const int a : cl.rest[q])
                {
                    clone_log_weights_.push_back(std::log(table[a]));
                }
                founder = cl.rest[q][sampler.sample_categorical_log(
                    clone_log_weights_, clone_probs_)];
            }
            clone_founders[group.clones[q]][l] = founder;
        }
    }
    return k_new;
}

int Chain::move_clone_group_fixed_founders(CloneGroup const &group,
                                           std::vector<float> &probs)
{
    const int num_populations = params.num_populations;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    std::vector<double> lw(num_populations, 0.0);
    for (int k = 0; k < num_populations; ++k)
    {
        double w = 0.0;
        for (const int i : group.samples)
        {
            double tx = 0.0;
            for (int l = 0; l < num_loci; ++l)
            {
                if (!genotyping_data.is_missing(l, i))
                {
                    tx += static_cast<double>(sample_transmission(i, l, p[k][l]));
                }
            }
            w += std::log(static_cast<double>(pi[k])) + label_log_prior(i, k) +
                 sample_temp(i) * tx;
        }
        for (const int c : group.clones)
        {
            for (int l = 0; l < num_loci; ++l)
            {
                w += std::log(static_cast<double>(p[k][l][clone_founders[c][l]]));
            }
        }
        lw[k] = w;
    }
    const double max_w = *std::max_element(lw.begin(), lw.end());
    for (int k = 0; k < num_populations; ++k)
    {
        z_log_weights_[k] = static_cast<float>(lw[k] - max_w);
    }
    return sampler.sample_categorical_log(z_log_weights_, probs);
}

void Chain::update_clone_groups(int iteration)
{
    const int num_populations = params.num_populations;
    if (!params.clone_sharing or num_populations == 1 or params.fixed_labels)
    {
        return;
    }
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    // The move conditions on the group tables, drawn from their
    // conditional for it and summed out again after it.
    {
        HeldGroupTablesScope held_tables(*this, iteration);
        clone_groups_seen_ = find_clone_groups();
        clone_group_probs_.assign(clone_groups_seen_.size(), {});
        clone_group_fixed_founders_.assign(clone_groups_seen_.size(), 0);
        std::vector<float> probs;

        for (std::size_t g = 0; g < clone_groups_seen_.size(); ++g)
        {
            auto const &group = clone_groups_seen_[g];
            ++clone_group_attempts;
            const int k_old = z[group.samples[0]];
            auto &founders_before = group_founders_before_;
            founders_before.resize(group.clones.size());
            for (std::size_t q = 0; q < group.clones.size(); ++q)
            {
                founders_before[q] = clone_founders[group.clones[q]];
            }
            bool capped_fixed_founders = false;
            int k_new = params.clone_families ? move_urn_family_group(group, probs)
                                              : move_clone_group(group, probs);
            if (k_new < 0)
            {
                ++clone_group_capped;
                if (params.marginalize_latents and !params.clone_families)
                {
                    // Under EGF marginalization every allele forms its own
                    // class, so multi-clone groups at polymorphic loci exceed
                    // the collapsed-founder cap. Draw the group's population
                    // from its exact Gibbs conditional holding current founders
                    // fixed; the cap depends only on clone and allele counts.
                    k_new = move_clone_group_fixed_founders(group, probs);
                    capped_fixed_founders = true;
                }
                else
                {
                    for (const int i : group.samples)
                    {
                        std::fill(membership[i].begin(), membership[i].end(), 0.0f);
                        membership[i][z[i]] = 1.0f;
                    }
                    continue;
                }
            }
            clone_group_probs_[g].assign(probs.begin(), probs.end());
            clone_group_fixed_founders_[g] = capped_fixed_founders ? 1 : 0;
            if (k_new != z[group.samples[0]])
            {
                ++clone_group_moves;
            }

            for (const int c : group.clones)
            {
                clones_[c].population = k_new;
            }
            // A carrier's term at a locus changes with its population or its
            // clones' founders there.
            for (const int i : group.samples)
            {
                z[i] = k_new;
                membership[i].assign(probs.begin(), probs.end());
                for (int l = 0; l < num_loci; ++l)
                {
                    bool changed = k_new != k_old;
                    for (std::size_t q = 0; q < group.clones.size() and !changed; ++q)
                    {
                        changed = clone_founders[group.clones[q]][l] != founders_before[q][l] and
                                  carries(i, group.clones[q]);
                    }
                    if (changed)
                    {
                        calculate_genotype_likelihood(i, l);
                        save_genotype_likelihood(i, l);
                    }
                }
                commit_label_prior(i);
            }
        }
    }

    index_samples_by_population();
    index_family_populations();
    for (int l = 0; l < num_loci; ++l)
    {
        calculate_founder_prior(l);
        save_founder_prior(l);
    }
    calculate_population_prior();
    population_prior_old = population_prior_new;
    accept_llik(calc_new_likelihood());
    prior = calc_new_prior();
}
