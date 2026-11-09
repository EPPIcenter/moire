// Kin-table moves (ADR-0017, step 4): Metropolis-Hastings moves that change
// which samples are kin together with the tables of their sites.
//
// With fitted site tables (site_field), a site's table takes in the alleles
// of kin it does not hold as kin: with the kin dropped, the table moves
// toward their alleles, and the table so moved leaves little for the kin
// to explain, so the chain keeps them dropped. Started from the kin, it
// keeps them, and the table stays where the other sites put it. The clone
// moves change the kin one carrier at a time under a fixed table, and the
// field moves change the table under fixed kin, so neither crosses.
//
// Each move here adds or removes carriers of a clone and, at each such
// carrier's site d, shifts the site's field g_d at the clone's founder
// alleles by -delta / n_d per carrier added, +delta / n_d per carrier
// removed (n_d the samples at d, delta ~ U(0, kin_shift_max) drawn per
// attempt). A shift is a translation, so it has unit Jacobian, and the
// reverse move shifts back by the same delta. Three kinds, one drawn per
// attempt:
//
//   carrier: a sample joins or leaves a clone with another carrier, the
//     clone's founders and family unchanged;
//   member:  (families active) a sample gains or drops a clone carried by
//     it alone in a related group, the founders drawn from the group's
//     predictive times the sample's row;
//   pair:    two samples form a clone of their own (in a new group alone,
//     or in none while families are held), or such a clone with two
//     carriers dissolves; its origin and founders are drawn from their
//     conditional given both samples' rows.
//
// A drawn clone's founders and origin are scored on the tables of the state
// without it, in both directions, so a birth and the death that reverses it
// use one proposal density.

#include "chain.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "mcmc_utils.h"

namespace
{
constexpr double kin_shift_max = 2.0;
constexpr int kin_kind_carrier = 0;
constexpr int kin_kind_member = 1;
constexpr int kin_kind_pair = 2;

double log_sum_exp(std::vector<double> const &x)
{
    return UtilFunctions::logSumExp(x.begin(), x.end());
}
}  // namespace

void Chain::update_kin_tables(int iteration)
{
    if (!params.kin_table_moves)
    {
        return;
    }
    const int attempts = std::max(1, static_cast<int>(genotyping_data.num_samples) / 4);
    for (int t = 0; t < attempts; ++t)
    {
        const int kind = sampler.sample_random_int(0, 2);
        if (kind == kin_kind_carrier)
        {
            kin_carrier_attempt();
        }
        else if (kind == kin_kind_member)
        {
            if (families_active())
            {
                kin_member_attempt();
            }
        }
        else
        {
            kin_pair_attempt();
        }
    }
}

bool Chain::carries(int sample, int clone) const
{
    auto const &held = carried_clones[sample];
    return std::find(held.begin(), held.end(), clone) != held.end();
}

int Chain::slot_capacity(int sample) const
{
    return std::min(m[sample], params.max_shared_clones);
}

void Chain::add_kin_shift(std::vector<KinShift> &shifts, int clone, int site,
                          double amount) const
{
    const double per = amount / static_cast<double>(samples_by_population_[site].size());
    for (int l = 0; l < static_cast<int>(genotyping_data.num_loci); ++l)
    {
        shifts.push_back({site, l, clone_founders[clone][l], per});
    }
}

bool Chain::shift_site_field(std::vector<KinShift> const &shifts, FieldSave &save)
{
    auto &f = site_field_;
    const int n = f.num_sites;
    save.prior = site_field_prior_;
    save.entries.clear();
    save.tables.clear();
    for (auto const &s : shifts)
    {
        const auto has_entry = std::any_of(
            save.entries.begin(), save.entries.end(), [&](FieldSave::Entry const &e) {
                return e.locus == s.locus and e.allele == s.allele;
            });
        if (!has_entry)
        {
            save.entries.push_back({s.locus, s.allele, f.g[s.locus][s.allele],
                                    f.precision_g[s.locus][s.allele],
                                    f.quad[s.locus][s.allele], f.term[s.locus][s.allele]});
        }
        const auto has_table = std::any_of(
            save.tables.begin(), save.tables.end(), [&](FieldSave::Table const &t) {
                return t.site == s.site and t.locus == s.locus;
            });
        if (!has_table)
        {
            save.tables.push_back({s.site, s.locus, p[s.site][s.locus]});
        }
    }
    for (auto const &s : shifts)
    {
        auto &x = f.g[s.locus][s.allele];
        auto &pg = f.precision_g[s.locus][s.allele];
        f.quad[s.locus][s.allele] += 2.0 * s.amount * pg[s.site] +
                                     s.amount * s.amount * f.precision[s.site * n + s.site];
        x[s.site] += s.amount;
        for (int e = 0; e < n; ++e)
        {
            pg[e] += s.amount * f.precision[e * n + s.site];
        }
    }
    for (auto const &e : save.entries)
    {
        const double term =
            f.log_density(f.quad[e.locus][e.allele], f.scale(p_anc[e.locus][e.allele]));
        site_field_prior_ += term - f.term[e.locus][e.allele];
        f.term[e.locus][e.allele] = term;
    }
    bool ok = true;
    for (auto const &t : save.tables)
    {
        ok = site_field_table(t.site, t.locus, p[t.site][t.locus]) and ok;
    }
    return ok;
}

void Chain::restore_site_field(FieldSave &save)
{
    auto &f = site_field_;
    for (auto &e : save.entries)
    {
        f.g[e.locus][e.allele] = std::move(e.g);
        f.precision_g[e.locus][e.allele] = std::move(e.precision_g);
        f.quad[e.locus][e.allele] = e.quad;
        f.term[e.locus][e.allele] = e.term;
    }
    for (auto &t : save.tables)
    {
        p[t.site][t.locus] = std::move(t.table);
    }
    site_field_prior_ = save.prior;
}

std::vector<int> Chain::kin_affected(std::vector<int> sites) const
{
    std::sort(sites.begin(), sites.end());
    sites.erase(std::unique(sites.begin(), sites.end()), sites.end());
    std::vector<int> res;
    for (const int d : sites)
    {
        auto const &members = samples_by_population_[d];
        res.insert(res.end(), members.begin(), members.end());
    }
    return res;
}

bool Chain::accept_kin_proposal(std::vector<int> const &affected,
                                std::vector<int> const &slot_samples, CloneState saved,
                                FieldSave &field, double log_q_ratio)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    for (const int s : affected)
    {
        for (int l = 0; l < num_loci; ++l)
        {
            calculate_genotype_likelihood(s, l);
        }
    }
    for (const int s : slot_samples)
    {
        calculate_clone_slot_prior(s);
    }
    for (int l = 0; l < num_loci; ++l)
    {
        calculate_founder_prior(l);
    }
    calculate_clone_hyper_prior();
    const double new_llik = calc_new_likelihood();
    const double new_prior = calc_new_prior();
    const bool reject =
        mh_reject(tempered_llik_change(new_llik) + (new_prior - prior) + log_q_ratio);
    if (reject)
    {
        restore_clone_state(std::move(saved));
        restore_site_field(field);
        calculate_clone_hyper_prior();
    }
    else
    {
        accept_llik(new_llik);
        prior = new_prior;
    }
    for (const int s : affected)
    {
        for (int l = 0; l < num_loci; ++l)
        {
            if (reject)
            {
                restore_genotype_likelihood(s, l);
            }
            else
            {
                save_genotype_likelihood(s, l);
            }
        }
    }
    for (const int s : slot_samples)
    {
        if (reject)
        {
            restore_clone_slot_prior(s);
        }
        else
        {
            save_clone_slot_prior(s);
        }
    }
    for (int l = 0; l < num_loci; ++l)
    {
        if (reject)
        {
            restore_founder_prior(l);
        }
        else
        {
            save_founder_prior(l);
        }
    }
    return !reject;
}

void Chain::reject_kin_shift(CloneState saved, FieldSave &field)
{
    restore_clone_state(std::move(saved));
    restore_site_field(field);
}

// ---------------------------------------------------------------------------
// carrier: a sample joins or leaves a clone that has another carrier. The
// candidates, clones with a carrier other than the sample (of its
// population without free origins), are the same before and after, and the
// clone's founders do not change, so the proposal is symmetric.

void Chain::kin_carrier_attempt()
{
    const int num_samples = static_cast<int>(genotyping_data.num_samples);
    const int i = sampler.sample_random_int(0, num_samples - 1);
    std::vector<int> candidates;
    for (int c = 0; c < static_cast<int>(clone_carriers.size()); ++c)
    {
        const int others = clone_carriers[c] - (carries(i, c) ? 1 : 0);
        if (others >= 1 and (params.free_origin or clone_population[c] == z[i]))
        {
            candidates.push_back(c);
        }
    }
    if (candidates.empty())
    {
        return;
    }
    const int c = candidates[sampler.sample_random_int(
        0, static_cast<int>(candidates.size()) - 1)];
    const bool leave = carries(i, c);
    if (!leave and carried_count(i) >= slot_capacity(i))
    {
        return;
    }
    ++kin_attempt[kin_kind_carrier];
    const double delta = sampler.sample_unif() * kin_shift_max;
    CloneState saved = save_clone_state();
    auto &held = carried_clones[i];
    if (leave)
    {
        held.erase(std::find(held.begin(), held.end(), c));
        --clone_carriers[c];
    }
    else
    {
        held.push_back(c);
        ++clone_carriers[c];
    }
    std::vector<KinShift> shifts;
    add_kin_shift(shifts, c, z[i], leave ? delta : -delta);
    FieldSave field;
    if (!shift_site_field(shifts, field))
    {
        reject_kin_shift(std::move(saved), field);
        return;
    }
    if (accept_kin_proposal(kin_affected({z[i]}), {i}, std::move(saved), field, 0.0))
    {
        ++kin_accept[kin_kind_carrier];
    }
}

// ---------------------------------------------------------------------------
// member: a sample gains or drops a clone carried by it alone in a related
// group. The groups it may pick, those with a clone that is not its alone,
// are the same before and after. A drop picks uniformly among the group's
// clones carried by the sample alone.

double Chain::kin_member_founders(int sample, int family, int clone, bool draw)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    std::vector<int> members;
    for (int c = 0; c < static_cast<int>(clone_family.size()); ++c)
    {
        if (c != clone and in_family(c) and clone_family[c] == family)
        {
            members.push_back(c);
        }
    }
    const int k = family_population_[family];
    const CarrierRows rows = carrier_rows(sample, clone);
    std::vector<double> pred;
    std::vector<double> terms;
    double log_q = 0.0;
    for (int l = 0; l < num_loci; ++l)
    {
        family_locus_log_mass(family, p[k][l], members, -1, l, &pred);
        terms.resize(pred.size());
        for (std::size_t a = 0; a < pred.size(); ++a)
        {
            terms[a] = std::log(pred[a]) + rows[l][a];
        }
        if (draw)
        {
            clone_log_weights_.assign(terms.begin(), terms.end());
            clone_founders[clone][l] =
                sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
        }
        log_q += terms[clone_founders[clone][l]] - log_sum_exp(terms);
    }
    return log_q;
}

std::vector<int> Chain::kin_alone_in(int sample, int family) const
{
    std::vector<int> res;
    for (const int c : carried_clones[sample])
    {
        if (clone_carriers[c] == 1 and in_family(c) and clone_family[c] == family)
        {
            res.push_back(c);
        }
    }
    return res;
}

void Chain::kin_member_attempt()
{
    const int num_samples = static_cast<int>(genotyping_data.num_samples);
    const int i = sampler.sample_random_int(0, num_samples - 1);
    std::vector<int> families;
    for (int c = 0; c < static_cast<int>(clone_family.size()); ++c)
    {
        if (!in_family(c) or (clone_carriers[c] == 1 and carries(i, c)))
        {
            continue;
        }
        const int g = clone_family[c];
        if (std::find(families.begin(), families.end(), g) == families.end())
        {
            families.push_back(g);
        }
    }
    if (families.empty())
    {
        return;
    }
    const int f = families[sampler.sample_random_int(
        0, static_cast<int>(families.size()) - 1)];
    if (!params.free_origin and family_population_[f] != z[i])
    {
        return;
    }
    const bool birth = sampler.sample_unif() < 0.5;
    const double delta = sampler.sample_unif() * kin_shift_max;
    std::vector<KinShift> shifts;
    FieldSave field;
    if (birth)
    {
        if (carried_count(i) >= slot_capacity(i))
        {
            return;
        }
        ++kin_attempt[kin_kind_member];
        CloneState saved = save_clone_state();
        const int c = claim_clone_id(family_population_[f]);
        // Drawn in the state without it: its carrier's row leaves it out.
        const double log_q = kin_member_founders(i, f, c, true);
        carried_clones[i].push_back(c);
        clone_carriers[c] = 1;
        join_family(c, f);
        const double log_pick =
            -std::log(static_cast<double>(kin_alone_in(i, f).size()));
        add_kin_shift(shifts, c, z[i], -delta);
        if (!shift_site_field(shifts, field))
        {
            reject_kin_shift(std::move(saved), field);
            return;
        }
        if (accept_kin_proposal(kin_affected({z[i]}), {i}, std::move(saved), field,
                                log_pick - log_q))
        {
            ++kin_accept[kin_kind_member];
        }
        return;
    }
    const auto alone = kin_alone_in(i, f);
    if (alone.empty())
    {
        return;
    }
    ++kin_attempt[kin_kind_member];
    const int c = alone[sampler.sample_random_int(0, static_cast<int>(alone.size()) - 1)];
    const double log_pick = -std::log(static_cast<double>(alone.size()));
    CloneState saved = save_clone_state();
    add_kin_shift(shifts, c, z[i], delta);
    auto &held = carried_clones[i];
    held.erase(std::find(held.begin(), held.end(), c));
    clone_carriers[c] = 0;
    leave_family(c);
    if (!shift_site_field(shifts, field))
    {
        reject_kin_shift(std::move(saved), field);
        return;
    }
    // The birth's density, in the state it would start from: this one.
    const double log_q = kin_member_founders(i, f, c, false);
    if (accept_kin_proposal(kin_affected({z[i]}), {i}, std::move(saved), field,
                            log_q - log_pick))
    {
        ++kin_accept[kin_kind_member];
    }
}

// ---------------------------------------------------------------------------
// pair: two samples form a clone of their own, or one with two carriers,
// alone in its group (or in none while families are held), dissolves. A
// birth draws a sample uniformly, then a partner: with free origins, one at
// its site with probability 1/2 (when there is one), otherwise any other
// sample; without, one at its site. A death draws such a clone uniformly.

double Chain::kin_partner_log_prob(int i, int j) const
{
    const int num_samples = static_cast<int>(genotyping_data.num_samples);
    const int here = static_cast<int>(samples_by_population_[z[i]].size()) - 1;
    const double same = z[j] == z[i] ? 1.0 : 0.0;
    if (!params.free_origin)
    {
        return here > 0 ? std::log(same / here) : -std::numeric_limits<double>::infinity();
    }
    if (here == 0)
    {
        return -std::log(static_cast<double>(num_samples - 1));
    }
    return std::log(0.5 * same / here + 0.5 / (num_samples - 1));
}

// The pair {i, j} drawn in either order.
double Chain::kin_pair_log_prob(int i, int j) const
{
    const double a = kin_partner_log_prob(i, j);
    const double b = kin_partner_log_prob(j, i);
    const double top = std::max(a, b);
    if (!std::isfinite(top))
    {
        return top;
    }
    return top + std::log(std::exp(a - top) + std::exp(b - top)) -
           std::log(static_cast<double>(genotyping_data.num_samples));
}

int Chain::kin_draw_partner(int i)
{
    const int num_samples = static_cast<int>(genotyping_data.num_samples);
    auto const &here = samples_by_population_[z[i]];
    const bool local = !params.free_origin or
                       (here.size() > 1 and sampler.sample_unif() < 0.5);
    if (local)
    {
        if (here.size() < 2)
        {
            return -1;
        }
        int j = i;
        while (j == i)
        {
            j = here[sampler.sample_random_int(0, static_cast<int>(here.size()) - 1)];
        }
        return j;
    }
    int j = sampler.sample_random_int(0, num_samples - 2);
    return j >= i ? j + 1 : j;
}

std::vector<int> Chain::kin_pair_clones() const
{
    std::vector<int> res;
    for (int c = 0; c < static_cast<int>(clone_carriers.size()); ++c)
    {
        if (clone_carriers[c] != 2)
        {
            continue;
        }
        if (in_family(c) and family_clones[clone_family[c]] != 1)
        {
            continue;
        }
        res.push_back(c);
    }
    return res;
}

double Chain::kin_pair_founders(int i, int j, int clone, bool draw)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int sites = static_cast<int>(p.size());
    const CarrierRows a = carrier_rows(i, clone);
    const CarrierRows b = carrier_rows(j, clone);
    CarrierRows rows(num_loci);
    for (int l = 0; l < num_loci; ++l)
    {
        rows[l].resize(a[l].size());
        for (std::size_t x = 0; x < a[l].size(); ++x)
        {
            rows[l][x] = a[l][x] + b[l][x];
        }
    }
    std::vector<double> terms;
    double log_q = 0.0;
    int origin = z[i];
    if (params.free_origin)
    {
        origin_by_site_.assign(sites, 0.0);
        for (int d = 0; d < sites; ++d)
        {
            for (int l = 0; l < num_loci; ++l)
            {
                auto const &table = p[d][l];
                terms.resize(table.size());
                for (std::size_t x = 0; x < table.size(); ++x)
                {
                    terms[x] = std::log(static_cast<double>(table[x])) + rows[l][x];
                }
                origin_by_site_[d] += log_sum_exp(terms);
            }
        }
        const double total = origin_log_mass(origin_by_site_);
        if (draw)
        {
            origin = draw_origin();
            clone_population[clone] = origin;
        }
        else
        {
            origin = clone_population[clone];
        }
        log_q += origin_weights_[origin] - total;
    }
    else if (draw)
    {
        clone_population[clone] = origin;
    }
    for (int l = 0; l < num_loci; ++l)
    {
        auto const &table = p[origin][l];
        terms.resize(table.size());
        for (std::size_t x = 0; x < table.size(); ++x)
        {
            terms[x] = std::log(static_cast<double>(table[x])) + rows[l][x];
        }
        if (draw)
        {
            clone_log_weights_.assign(terms.begin(), terms.end());
            clone_founders[clone][l] =
                sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
        }
        log_q += terms[clone_founders[clone][l]] - log_sum_exp(terms);
    }
    return log_q;
}

void Chain::kin_pair_attempt()
{
    const int num_samples = static_cast<int>(genotyping_data.num_samples);
    const bool birth = sampler.sample_unif() < 0.5;
    const double delta = sampler.sample_unif() * kin_shift_max;
    std::vector<KinShift> shifts;
    FieldSave field;
    if (birth)
    {
        const int i = sampler.sample_random_int(0, num_samples - 1);
        const int j = kin_draw_partner(i);
        if (j < 0 or carried_count(i) >= slot_capacity(i) or
            carried_count(j) >= slot_capacity(j))
        {
            return;
        }
        ++kin_attempt[kin_kind_pair];
        const double log_pair = kin_pair_log_prob(i, j);
        CloneState saved = save_clone_state();
        const int c = claim_clone_id(z[i]);
        const double log_q = kin_pair_founders(i, j, c, true);
        carried_clones[i].push_back(c);
        carried_clones[j].push_back(c);
        clone_carriers[c] = 2;
        if (families_active())
        {
            join_family(c, free_family_id());
        }
        const double log_pick =
            -std::log(static_cast<double>(kin_pair_clones().size()));
        add_kin_shift(shifts, c, z[i], -delta);
        add_kin_shift(shifts, c, z[j], -delta);
        if (!shift_site_field(shifts, field))
        {
            reject_kin_shift(std::move(saved), field);
            return;
        }
        if (accept_kin_proposal(kin_affected({z[i], z[j]}), {i, j}, std::move(saved),
                                field, log_pick - log_pair - log_q))
        {
            ++kin_accept[kin_kind_pair];
        }
        return;
    }
    const auto pairs = kin_pair_clones();
    if (pairs.empty())
    {
        return;
    }
    ++kin_attempt[kin_kind_pair];
    const int c = pairs[sampler.sample_random_int(0, static_cast<int>(pairs.size()) - 1)];
    const double log_pick = -std::log(static_cast<double>(pairs.size()));
    const auto carriers = clone_carrier_samples(c);
    const int i = carriers[0];
    const int j = carriers[1];
    const double log_pair = kin_pair_log_prob(i, j);
    CloneState saved = save_clone_state();
    add_kin_shift(shifts, c, z[i], delta);
    add_kin_shift(shifts, c, z[j], delta);
    for (const int s : carriers)
    {
        auto &held = carried_clones[s];
        held.erase(std::find(held.begin(), held.end(), c));
    }
    clone_carriers[c] = 0;
    if (in_family(c))
    {
        leave_family(c);
    }
    if (!shift_site_field(shifts, field) or !std::isfinite(log_pair))
    {
        reject_kin_shift(std::move(saved), field);
        return;
    }
    const double log_q = kin_pair_founders(i, j, c, false);
    if (accept_kin_proposal(kin_affected({z[i], z[j]}), carriers, std::move(saved), field,
                            log_pair + log_q - log_pick))
    {
        ++kin_accept[kin_kind_pair];
    }
}
