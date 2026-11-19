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
// The moves need clone sharing, not the site field: without it, or with
// kin_table_shift = 0, they shift no table and score on the populations'
// tables as they stand, which lets them form kin in one step under fixed
// tables (site_freqs) or any population model too.
//
// Each move here adds or removes carriers of a clone and, at each such
// carrier's site d, shifts the site's field g_d at the clone's founder
// alleles by -delta / n_d per carrier added, +delta / n_d per carrier
// removed (n_d the samples at d, delta ~ U(0, kin_table_shift) drawn per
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
//   sib:     (families active) two samples each gain a clone of their own,
//     the two clones a new related group of their own, or such a group
//     dissolves: siblings, which one shared clone cannot stand for when
//     the founder mismatch rate is held near 0. Each locus's two founders
//     are drawn jointly from the group's founder mass times both rows.
//     The sib kind shifts no table.
//
// A drawn clone's founders and origin are scored on the tables of the state
// without it, in both directions, so a birth and the death that reverses it
// use one proposal density.
//
// With params.kin_neighbours above 0, each kind draws its target half the
// time through the sample's likeliest kin by the data (kin_neighbours.h), a
// list fixed by the data alone: a partner from the list, or a clone or
// related group of a sample drawn from it. Drawn uniformly, a target is
// kin about once in the number of samples, clones or groups; from the
// list, about once in three on the Namibia data. The list does not depend
// on the state, and a carrier or member move leaves every other sample's
// clones as they were, so the chance of a target is the same before and
// after the move, as it is for the uniform draw.

#include "chain.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "kin_neighbours.h"
#include "mcmc_utils.h"

namespace
{
constexpr int kin_kind_carrier = 0;
constexpr int kin_kind_member = 1;
constexpr int kin_kind_pair = 2;
constexpr int kin_kind_sib = 3;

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
    // The cache serves the founder prior of an attempt that shifts a
    // table, which is summed afresh.
    open_family_predictives();
    kin_log_filled_.assign(p.size(), 0);
    if (params.free_origin)
    {
        origin_tables_.fill(p);
    }
    // The founder prior's sums in the current state, which an attempt
    // changes by the terms of the families it changes.
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    kin_founder_prior_.resize(num_loci);
    for (int l = 0; l < num_loci; ++l)
    {
        kin_founder_prior_[l] = founder_prior_sum(l);
    }
    for (int t = 0; t < attempts; ++t)
    {
        const int kind = sampler.sample_random_int(0, 3);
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
        else if (kind == kin_kind_pair)
        {
            kin_pair_attempt();
        }
        else if (families_active())
        {
            kin_sib_attempt();
        }
    }
    close_family_predictives();
}

void Chain::build_kin_neighbours()
{
    kin_neighbours_.clear();
    if (params.kin_table_moves and params.kin_neighbours > 0)
    {
        kin_neighbours_ = kin_neighbour_lists(genotyping_data, params.kin_neighbours);
    }
}

bool Chain::kin_neighbour_of(int i, int j) const
{
    auto const &list = kin_neighbours_[i];
    return std::binary_search(list.begin(), list.end(), j);
}

std::vector<int> Chain::kin_neighbour_clones(int i, int k) const
{
    std::vector<int> res;
    for (const int c : carried_clones[k])
    {
        if (params.free_origin or clone_population[c] == z[i])
        {
            res.push_back(c);
        }
    }
    return res;
}

std::vector<int> Chain::kin_neighbour_families(int k) const
{
    std::vector<int> res;
    for (const int c : carried_clones[k])
    {
        if (in_family(c) and std::find(res.begin(), res.end(), clone_family[c]) == res.end())
        {
            res.push_back(clone_family[c]);
        }
    }
    return res;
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
    if (amount == 0.0)
    {
        return;  // kin_table_shift = 0: the tables stay as they are
    }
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
    save.saved = true;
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
    forget_shifted_tables(save);
    return ok;
}

void Chain::forget_shifted_tables(FieldSave const &save)
{
    int last = -1;
    for (auto const &t : save.tables)
    {
        if (t.site == last)
        {
            continue;  // a site's tables are saved together
        }
        last = t.site;
        kin_log_filled_[t.site] = 0;
        if (params.free_origin)
        {
            origin_tables_.refill_site(p, t.site);
        }
        for (int g = 0; g < static_cast<int>(family_clones.size()); ++g)
        {
            if (family_clones[g] > 0 and family_population_[g] == t.site)
            {
                forget_family_predictive(g);
            }
        }
        // With two origins, a family whose partial member draws its other
        // alleles from the site's table, at another origin.
        for (int c = 0; two_origins() and c < static_cast<int>(clone_family.size()); ++c)
        {
            if (in_family(c) and clone_descent[c] != 0 and clone_outsider[c] == t.site and
                family_population_[clone_family[c]] != t.site)
            {
                forget_family_predictive(clone_family[c]);
            }
        }
    }
}

void Chain::restore_site_field(FieldSave &save)
{
    if (!save.saved)
    {
        return;  // no shift was applied (the sib kind)
    }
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
    forget_shifted_tables(save);
}

std::vector<std::vector<double>> const &Chain::kin_log_table(int site)
{
    kin_log_tables_.resize(p.size());
    auto &logs = kin_log_tables_[site];
    if (!kin_log_filled_[site])
    {
        logs.resize(p[site].size());
        for (std::size_t l = 0; l < logs.size(); ++l)
        {
            auto const &table = p[site][l];
            logs[l].resize(table.size());
            for (std::size_t x = 0; x < table.size(); ++x)
            {
                logs[l][x] = std::log(static_cast<double>(table[x]));
            }
        }
        kin_log_filled_[site] = 1;
    }
    return logs;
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

Chain::KinSave Chain::begin_kin_proposal(std::vector<int> const &samples)
{
    KinSave save{clone_carriers, clone_population, clone_family, family_clones,
                 family_population_, {}, {}, clone_founders.size(), clone_descent,
                 clone_outcross, clone_outsider, family_likeness, clone_side};
    for (const int s : samples)
    {
        save.carried.emplace_back(s, carried_clones[s]);
    }
    kin_founder_change_.assign(genotyping_data.num_loci, 0.0);
    return save;
}

int Chain::kin_claim_clone(KinSave &save, int population)
{
    const int id = claim_clone_id(population);
    if (id < static_cast<int>(save.num_clones))
    {
        save.founders.emplace_back(id, clone_founders[id]);
    }
    return id;
}

void Chain::restore_kin_state(KinSave save)
{
    for (auto &[s, clones] : save.carried)
    {
        carried_clones[s] = std::move(clones);
    }
    clone_founders.resize(save.num_clones);
    for (auto &[c, founders] : save.founders)
    {
        clone_founders[c] = std::move(founders);
    }
    clone_carriers = std::move(save.clone_carriers);
    clone_population = std::move(save.clone_population);
    clone_family = std::move(save.clone_family);
    family_clones = std::move(save.family_clones);
    family_population_ = std::move(save.family_population);
    clone_descent = std::move(save.clone_descent);
    clone_outcross = std::move(save.clone_outcross);
    clone_outsider = std::move(save.clone_outsider);
    family_likeness = std::move(save.family_likeness);
    clone_side = std::move(save.clone_side);
    forget_changed_families();
}

void Chain::kin_family_founder_change(int family, double sign)
{
    std::vector<int> members;
    for (int c = 0; c < static_cast<int>(clone_family.size()); ++c)
    {
        if (in_family(c) and clone_family[c] == family)
        {
            members.push_back(c);
        }
    }
    if (members.empty())
    {
        return;
    }
    const int k = clone_population[members[0]];
    for (int l = 0; l < static_cast<int>(genotyping_data.num_loci); ++l)
    {
        kin_founder_change_[l] +=
            sign * family_locus_log_mass(family, p[k][l], members, -1, l, nullptr);
    }
}

void Chain::kin_clone_founder_change(int clone, double sign)
{
    if (in_family(clone))
    {
        kin_family_founder_change(clone_family[clone], sign);
        return;
    }
    for (int l = 0; l < static_cast<int>(genotyping_data.num_loci); ++l)
    {
        kin_founder_change_[l] += sign * lone_founder_term(clone, l);
    }
}

bool Chain::accept_kin_proposal(std::vector<int> const &affected,
                                std::vector<int> const &slot_samples, KinSave saved,
                                FieldSave &field, double log_q_ratio)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    // Without a shift the tables stay put, so only the samples whose clones
    // changed have new likelihoods, and only the families the attempt
    // changed new founder terms (kin_founder_change_).
    const bool shifted = !field.tables.empty();
    auto const &rescored = shifted ? affected : slot_samples;
    for (const int s : rescored)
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
    kin_founder_proposed_.resize(num_loci);
    for (int l = 0; l < num_loci; ++l)
    {
        kin_founder_proposed_[l] = shifted ? founder_prior_sum(l)
                                           : kin_founder_prior_[l] + kin_founder_change_[l];
        founder_prior_total_.set(founder_prior_new, l,
                                 static_cast<float>(kin_founder_proposed_[l]));
    }
    const double hyper_before = clone_hyper_prior_;
    calculate_clone_hyper_prior();
    const double new_llik = calc_new_likelihood();
    const double new_prior = calc_new_prior();
    const bool reject =
        mh_reject(tempered_llik_change(new_llik) + (new_prior - prior) + log_q_ratio);
    if (reject)
    {
        restore_kin_state(std::move(saved));
        restore_site_field(field);
        clone_hyper_prior_ = hyper_before;
    }
    else
    {
        accept_llik(new_llik);
        prior = new_prior;
        clear_forgotten_families();
        kin_founder_prior_.swap(kin_founder_proposed_);
    }
    for (const int s : rescored)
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

void Chain::reject_kin_shift(KinSave saved, FieldSave &field)
{
    restore_kin_state(std::move(saved));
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
    int c = -1;
    if (!kin_neighbours_.empty() and !kin_neighbours_[i].empty() and
        sampler.sample_unif() < 0.5)
    {
        // A clone of one of i's likeliest kin; every such clone has a
        // carrier other than i, so it is among the candidates.
        auto const &list = kin_neighbours_[i];
        const int k = list[sampler.sample_random_int(0, static_cast<int>(list.size()) - 1)];
        const auto held = kin_neighbour_clones(i, k);
        if (held.empty())
        {
            return;
        }
        c = held[sampler.sample_random_int(0, static_cast<int>(held.size()) - 1)];
    }
    else
    {
        c = candidates[sampler.sample_random_int(0, static_cast<int>(candidates.size()) - 1)];
    }
    const bool leave = carries(i, c);
    if (!leave and carried_count(i) >= slot_capacity(i))
    {
        return;
    }
    ++kin_attempt[kin_kind_carrier];
    const double delta = sampler.sample_unif() * params.kin_table_shift;
    // The clone keeps a carrier, its founders and its family, so the
    // founder prior does not change.
    KinSave saved = begin_kin_proposal({i});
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
    // Its side from the prior over the sides no member holds, then its
    // founders from the family's predictive at that side.
    double log_q = draw ? draw_member_side(clone, members)
                        : member_side_log_density(clone, members);
    const int side = side_of(clone);
    for (int l = 0; l < num_loci; ++l)
    {
        family_locus_log_mass(family, p[k][l], members, -1, l, &pred,
                              side != 0 ? &family_side_scratch_ : nullptr);
        if (side != 0)
        {
            pred.swap(family_side_scratch_[side - 1]);
        }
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
        // Members only: the birth makes a member, so a partial member is
        // not one it could have made.
        if (clone_carriers[c] == 1 and in_family(c) and clone_family[c] == family and
            (!descent_active() or clone_descent[c] == 0))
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
    int f = -1;
    if (!kin_neighbours_.empty() and !kin_neighbours_[i].empty() and
        sampler.sample_unif() < 0.5)
    {
        // A group of one of i's likeliest kin's clones; such a clone is not
        // i's alone, so its group is among the candidates.
        auto const &list = kin_neighbours_[i];
        const int k = list[sampler.sample_random_int(0, static_cast<int>(list.size()) - 1)];
        const auto groups = kin_neighbour_families(k);
        if (groups.empty())
        {
            return;
        }
        f = groups[sampler.sample_random_int(0, static_cast<int>(groups.size()) - 1)];
    }
    else
    {
        f = families[sampler.sample_random_int(0, static_cast<int>(families.size()) - 1)];
    }
    if (!params.free_origin and family_population_[f] != z[i])
    {
        return;
    }
    const bool birth = sampler.sample_unif() < 0.5;
    const double delta = sampler.sample_unif() * params.kin_table_shift;
    std::vector<KinShift> shifts;
    FieldSave field;
    if (birth)
    {
        if (carried_count(i) >= slot_capacity(i))
        {
            return;
        }
        ++kin_attempt[kin_kind_member];
        KinSave saved = begin_kin_proposal({i});
        kin_family_founder_change(f, -1.0);
        const int c = kin_claim_clone(saved, family_population_[f]);
        // Drawn in the state without it: its carrier's row leaves it out.
        // With two origins, its outsider origin from its prior.
        const double log_q = kin_member_founders(i, f, c, true) + draw_outsider(c);
        carried_clones[i].push_back(c);
        clone_carriers[c] = 1;
        join_family(c, f);
        kin_family_founder_change(f, 1.0);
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
    KinSave saved = begin_kin_proposal({i});
    kin_family_founder_change(f, -1.0);
    add_kin_shift(shifts, c, z[i], delta);
    auto &held = carried_clones[i];
    held.erase(std::find(held.begin(), held.end(), c));
    clone_carriers[c] = 0;
    leave_family(c);
    kin_family_founder_change(f, 1.0);
    if (!shift_site_field(shifts, field))
    {
        reject_kin_shift(std::move(saved), field);
        return;
    }
    // The birth's density, in the state it would start from: this one,
    // with its outsider origin's prior.
    const double log_q = kin_member_founders(i, f, c, false) + outsider_log_prior_of(c);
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
// sample; without, one at its site. With params.kin_neighbours, half the
// time a partner from the sample's list instead (refused, without free
// origins, at another site). A death draws such a clone uniformly.

double Chain::kin_partner_log_prob(int i, int j) const
{
    const double drawn = kin_partner_log_prob_drawn(i, j);
    if (kin_neighbours_.empty() or kin_neighbours_[i].empty())
    {
        return drawn;
    }
    const double listed =
        kin_neighbour_of(i, j) ? 1.0 / static_cast<double>(kin_neighbours_[i].size()) : 0.0;
    return std::log(0.5 * listed + 0.5 * std::exp(drawn));
}

double Chain::kin_partner_log_prob_drawn(int i, int j) const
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
    if (!kin_neighbours_.empty() and !kin_neighbours_[i].empty() and
        sampler.sample_unif() < 0.5)
    {
        // One of i's likeliest kin, wherever it is: without free origins a
        // pair at two sites is then refused.
        auto const &list = kin_neighbours_[i];
        return list[sampler.sample_random_int(0, static_cast<int>(list.size()) - 1)];
    }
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
        // A member, as the birth makes it.
        if (descent_active() and clone_descent[c] != 0)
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
        origin_tables_.add_row_log_mass(rows, origin_by_site_);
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
    auto const &logs = kin_log_table(origin);
    for (int l = 0; l < num_loci; ++l)
    {
        terms.resize(logs[l].size());
        for (std::size_t x = 0; x < terms.size(); ++x)
        {
            terms[x] = logs[l][x] + rows[l][x];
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
    const double delta = sampler.sample_unif() * params.kin_table_shift;
    std::vector<KinShift> shifts;
    FieldSave field;
    if (birth)
    {
        const int i = sampler.sample_random_int(0, num_samples - 1);
        const int j = kin_draw_partner(i);
        if (j < 0 or (!params.free_origin and z[j] != z[i]) or
            carried_count(i) >= slot_capacity(i) or carried_count(j) >= slot_capacity(j))
        {
            return;
        }
        ++kin_attempt[kin_kind_pair];
        const double log_pair = kin_pair_log_prob(i, j);
        KinSave saved = begin_kin_proposal({i, j});
        const int c = kin_claim_clone(saved, z[i]);
        double log_q = kin_pair_founders(i, j, c, true);
        log_q += draw_outsider(c);
        carried_clones[i].push_back(c);
        carried_clones[j].push_back(c);
        clone_carriers[c] = 2;
        if (families_active())
        {
            // A group of its own, its parent likeness and the clone's side
            // from the prior.
            const int g = free_family_id();
            log_q += draw_likeness(g);
            log_q += draw_lone_side(c);
            join_family(c, g);
        }
        kin_clone_founder_change(c, 1.0);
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
    KinSave saved = begin_kin_proposal(carriers);
    kin_clone_founder_change(c, -1.0);
    add_kin_shift(shifts, c, z[i], delta);
    add_kin_shift(shifts, c, z[j], delta);
    for (const int s : carriers)
    {
        auto &held = carried_clones[s];
        held.erase(std::find(held.begin(), held.end(), c));
    }
    clone_carriers[c] = 0;
    // The birth's density takes the parent likeness of its group of one.
    double log_q = 0.0;
    if (in_family(c))
    {
        log_q += likeness_log_prior_of(clone_family[c]) + lone_side_log_density(c);
        leave_family(c);
    }
    if (!shift_site_field(shifts, field) or !std::isfinite(log_pair))
    {
        reject_kin_shift(std::move(saved), field);
        return;
    }
    log_q += kin_pair_founders(i, j, c, false) + outsider_log_prior_of(c);
    if (accept_kin_proposal(kin_affected({z[i], z[j]}), carriers, std::move(saved), field,
                            log_pair + log_q - log_pick))
    {
        ++kin_accept[kin_kind_pair];
    }
}

// ---------------------------------------------------------------------------
// sib: two samples each gain a clone carried by it alone, the two a new
// related group of their own, or such a group dissolves. A birth draws the
// pair as the pair kind does; the clones' origin (free origins) from the
// samples' rows taken apart under each site's table, and then each locus's
// two founders jointly. The founders are drawn for the pair in sample
// order, so the birth that a death reverses has one density. A death draws
// such a group uniformly.

std::vector<int> Chain::kin_sib_families() const
{
    // The carrier of each clone carried once.
    std::vector<int> owner(clone_carriers.size(), -1);
    for (int s = 0; s < static_cast<int>(carried_clones.size()); ++s)
    {
        for (const int c : carried_clones[s])
        {
            owner[c] = s;
        }
    }
    std::vector<int> count(family_clones.size(), 0);
    std::vector<int> first(family_clones.size(), -1);
    std::vector<char> ok(family_clones.size(), 1);
    for (int c = 0; c < static_cast<int>(clone_family.size()); ++c)
    {
        if (!in_family(c))
        {
            continue;
        }
        const int g = clone_family[c];
        ++count[g];
        // Two members, as the birth makes them.
        if (clone_carriers[c] != 1 or (descent_active() and clone_descent[c] != 0))
        {
            ok[g] = 0;
        }
        else if (first[g] < 0)
        {
            first[g] = c;
        }
        else if (owner[first[g]] == owner[c])
        {
            ok[g] = 0;
        }
    }
    std::vector<int> res;
    for (int g = 0; g < static_cast<int>(count.size()); ++g)
    {
        if (count[g] == 2 and ok[g])
        {
            res.push_back(g);
        }
    }
    return res;
}

double Chain::kin_sib_founders(int i, int j, int ci, int cj, int family, bool draw)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int sites = static_cast<int>(p.size());
    const CarrierRows a = carrier_rows(i, ci);
    const CarrierRows b = carrier_rows(j, cj);
    std::vector<double> terms;
    double log_q = 0.0;
    int origin = z[i];
    if (params.free_origin)
    {
        origin_by_site_.assign(sites, 0.0);
        origin_tables_.add_row_log_mass(a, origin_by_site_);
        origin_tables_.add_row_log_mass(b, origin_by_site_);
        const double total = origin_log_mass(origin_by_site_);
        if (draw)
        {
            origin = draw_origin();
        }
        else
        {
            origin = clone_population[ci];
        }
        log_q += origin_weights_[origin] - total;
    }
    if (draw)
    {
        clone_population[ci] = origin;
        clone_population[cj] = origin;
    }
    std::vector<double> pred;
    std::vector<int> one(1);
    // With sides, the first founder at ci's and the second's predictive at
    // cj's.
    const std::vector<int> one_side(1, side_of(ci));
    const int second_side = side_of(cj);
    SidePredictives by_side;
    for (int l = 0; l < num_loci; ++l)
    {
        auto const &table = p[origin][l];
        const int k = static_cast<int>(table.size());
        // terms[x * k + y]: log of the group's founder mass at (x, y), the
        // first founder's mass times the second's predictive given it.
        terms.resize(static_cast<std::size_t>(k) * k);
        for (int x = 0; x < k; ++x)
        {
            one[0] = x;
            const double first = family_law().locus_log_mass(
                family, l, table, one, &pred, nullptr, nullptr, nullptr, likeness_of(family),
                sides_active() ? &one_side : nullptr, sides_active() ? &by_side : nullptr);
            auto const &second = second_side == 0 ? pred : by_side[second_side - 1];
            for (int y = 0; y < k; ++y)
            {
                terms[x * k + y] = first + std::log(second[y]) + a[l][x] + b[l][y];
            }
        }
        int pick;
        if (draw)
        {
            clone_log_weights_.assign(terms.begin(), terms.end());
            pick = sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
            clone_founders[ci][l] = pick / k;
            clone_founders[cj][l] = pick % k;
        }
        else
        {
            pick = clone_founders[ci][l] * k + clone_founders[cj][l];
        }
        log_q += terms[pick] - log_sum_exp(terms);
    }
    return log_q;
}

void Chain::kin_sib_attempt()
{
    const int num_samples = static_cast<int>(genotyping_data.num_samples);
    FieldSave field;  // the sib kind shifts no table
    if (sampler.sample_unif() < 0.5)
    {
        const int draw_i = sampler.sample_random_int(0, num_samples - 1);
        const int draw_j = kin_draw_partner(draw_i);
        if (draw_j < 0 or (!params.free_origin and z[draw_j] != z[draw_i]))
        {
            return;
        }
        const int i = std::min(draw_i, draw_j);
        const int j = std::max(draw_i, draw_j);
        if (carried_count(i) >= slot_capacity(i) or carried_count(j) >= slot_capacity(j))
        {
            return;
        }
        ++kin_attempt[kin_kind_sib];
        const double log_pair = kin_pair_log_prob(i, j);
        KinSave saved = begin_kin_proposal({i, j});
        const int ci = kin_claim_clone(saved, z[i]);
        clone_carriers[ci] = 1;  // so that the second claim takes another id
        const int cj = kin_claim_clone(saved, z[i]);
        clone_carriers[cj] = 1;
        const int f = free_family_id();
        // The group's parent likeness and its members' sides from their
        // prior, then the founders given them.
        double log_q = draw_likeness(f);
        log_q += draw_member_sides({ci, cj});
        log_q += kin_sib_founders(i, j, ci, cj, f, true);
        log_q += draw_outsider(ci);
        log_q += draw_outsider(cj);
        carried_clones[i].push_back(ci);
        carried_clones[j].push_back(cj);
        join_family(ci, f);
        join_family(cj, f);
        kin_family_founder_change(f, 1.0);
        const double log_pick = -std::log(static_cast<double>(kin_sib_families().size()));
        if (accept_kin_proposal({}, {i, j}, std::move(saved), field,
                                log_pick - log_pair - log_q))
        {
            ++kin_accept[kin_kind_sib];
        }
        return;
    }
    const auto groups = kin_sib_families();
    if (groups.empty())
    {
        return;
    }
    ++kin_attempt[kin_kind_sib];
    const int f = groups[sampler.sample_random_int(0, static_cast<int>(groups.size()) - 1)];
    const double log_pick = -std::log(static_cast<double>(groups.size()));
    int ci = -1;
    int cj = -1;
    for (int c = 0; c < static_cast<int>(clone_family.size()); ++c)
    {
        if (in_family(c) and clone_family[c] == f)
        {
            (ci < 0 ? ci : cj) = c;
        }
    }
    int i = clone_carrier_samples(ci)[0];
    int j = clone_carrier_samples(cj)[0];
    if (i > j)
    {
        std::swap(i, j);
        std::swap(ci, cj);
    }
    const double log_pair = kin_pair_log_prob(i, j);
    KinSave saved = begin_kin_proposal({i, j});
    kin_family_founder_change(f, -1.0);
    for (const auto &[s, c] : {std::pair{i, ci}, std::pair{j, cj}})
    {
        auto &held = carried_clones[s];
        held.erase(std::find(held.begin(), held.end(), c));
        clone_carriers[c] = 0;
        leave_family(c);
    }
    if (!std::isfinite(log_pair))
    {
        reject_kin_shift(std::move(saved), field);
        return;
    }
    const double log_q = likeness_log_prior_of(f) + member_sides_log_density({ci, cj}) +
                         kin_sib_founders(i, j, ci, cj, f, false) +
                         outsider_log_prior_of(ci) + outsider_log_prior_of(cj);
    if (accept_kin_proposal({}, {i, j}, std::move(saved), field,
                            log_pair + log_q - log_pick))
    {
        ++kin_accept[kin_kind_sib];
    }
}
