// Clone split-merge (ADR-0015, amended after the split diagnosis): a
// Metropolis-Hastings move that merges two clones into one or splits a
// clone's carriers in two, after Jain and Neal (2007) as the population
// split-merge is (ADR-0005). The slot move moves one carrier at a time, so
// a clone split into pieces, each with its own founders, stays split when
// moving a carrier alone costs more than the pieces do together.
//
// An attempt draws two anchors: a carrier and one of its clones, uniformly
// over the filled slots, then a filled slot of another sample of that
// clone's population, by category (the same clone, another clone of its
// family, another clone of its population; each non-empty category equally
// likely, then uniformly within it), so that pairs of one family, which the
// diagnosis found split, are proposed as often as the rest. Anchors of one
// clone propose splitting it: each other carrier is allocated in a random
// order to the anchors' pieces by sequential allocation (Dahl 2003), scored
// by the pieces' founders summed out as two clones of one family. Anchors
// of two clones propose merging
// them, impossible when a sample carries both. The clones a move creates
// take a family and founders from their joint conditional given every other
// clone, the founders summed out of that conditional's normaliser: a clone
// with families over the families of its population and a new one, any
// clone while families are held (clone formation) in none. A split places the first anchor's piece, then
// the second given it. Clones never change population.
//
// The anchors are auxiliary: the same anchors reverse a move, so the
// acceptance ratio takes their probability in both states with the target,
// the allocation and the families and founders.

#include "chain.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "mcmc_utils.h"

namespace
{
// Attempts per sweep, at most: as many as there could be shared clones
// (half the filled slots), which the move leaves unchanged, so the count
// does not depend on the state it moves. The cap bounds the cost on large
// data sets, where 20 attempts suffice to drain the split pieces the
// diagnosis found.
constexpr int max_clone_split_merge_attempts = 20;
// Second-anchor categories.
constexpr int same_clone = 0;
constexpr int same_family = 1;
constexpr int same_population = 2;
constexpr int num_anchor_categories = 3;

double log_sum_exp(std::vector<double> const &x)
{
    return UtilFunctions::logSumExp(x.begin(), x.end());
}
}  // namespace

void Chain::update_clone_split_merge(int iteration)
{
    if (!params.clone_families)
    {
        return;
    }
    int filled = 0;
    for (const int n_c : clone_carriers)
    {
        filled += n_c;
    }
    const int attempts = std::min(max_clone_split_merge_attempts, filled / 2);
    open_family_predictives();
    for (int t = 0; t < attempts; ++t)
    {
        clone_split_merge_attempt();
    }
    close_family_predictives();
}

Chain::CloneState Chain::save_clone_state() const
{
    return {carried_clones, clone_founders,  clone_carriers,     clone_population,
            clone_family,   family_clones,   family_population_, clone_descent,
            clone_outcross, clone_outsider,  family_likeness,    clone_side};
}

void Chain::restore_clone_state(CloneState state)
{
    carried_clones = std::move(state.carried_clones);
    clone_founders = std::move(state.clone_founders);
    clone_carriers = std::move(state.clone_carriers);
    clone_population = std::move(state.clone_population);
    clone_family = std::move(state.clone_family);
    family_clones = std::move(state.family_clones);
    family_population_ = std::move(state.family_population);
    clone_descent = std::move(state.clone_descent);
    clone_outcross = std::move(state.clone_outcross);
    clone_outsider = std::move(state.clone_outsider);
    family_likeness = std::move(state.family_likeness);
    clone_side = std::move(state.clone_side);
    forget_changed_families();
}

void Chain::forget_changed_families()
{
    // Every family a proposal changed went through join_family or
    // leave_family, so forgetting those again covers the restored state.
    const std::vector<int> forgotten = family_predictive_forgotten_;
    for (const int g : forgotten)
    {
        forget_family_predictive(g);
    }
    clear_forgotten_families();
}

std::vector<int> Chain::clone_carrier_samples(int clone) const
{
    std::vector<int> res;
    for (int i = 0; i < static_cast<int>(carried_clones.size()); ++i)
    {
        auto const &held = carried_clones[i];
        if (std::find(held.begin(), held.end(), clone) != held.end())
        {
            res.push_back(i);
        }
    }
    return res;
}

Chain::CarrierRows Chain::carrier_rows(int sample, int except)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    CarrierRows rows(num_loci);
    double base = 0.0;
    for (int l = 0; l < num_loci; ++l)
    {
        founder_row(sample, l, except, rows[l], base);
        for (double &v : rows[l])
        {
            v *= sample_temp(sample);
        }
    }
    return rows;
}

int Chain::clone_anchor_category(int first, int second) const
{
    if (second == first)
    {
        return same_clone;
    }
    if (in_family(first) and in_family(second) and
        clone_family[first] == clone_family[second])
    {
        return same_family;
    }
    return same_population;
}

double Chain::clone_anchor_log_prob(int i, int ci, int j, int cj) const
{
    int filled = 0;
    std::array<int, num_anchor_categories> size{};
    const int k = clone_population[ci];
    for (int s = 0; s < static_cast<int>(carried_clones.size()); ++s)
    {
        filled += static_cast<int>(carried_clones[s].size());
        if (s == i)
        {
            continue;
        }
        for (const int d : carried_clones[s])
        {
            if (clone_population[d] == k)
            {
                ++size[clone_anchor_category(ci, d)];
            }
        }
    }
    const int categories = static_cast<int>(
        std::count_if(size.begin(), size.end(), [](int n) { return n > 0; }));
    return -std::log(static_cast<double>(filled)) -
           std::log(static_cast<double>(categories)) -
           std::log(static_cast<double>(size[clone_anchor_category(ci, cj)]));
}

void Chain::clone_split_merge_attempt()
{
    std::vector<std::pair<int, int>> slots;
    for (int s = 0; s < static_cast<int>(carried_clones.size()); ++s)
    {
        for (const int d : carried_clones[s])
        {
            slots.emplace_back(s, d);
        }
    }
    const auto first =
        slots[sampler.sample_random_int(0, static_cast<int>(slots.size()) - 1)];
    const int i = first.first;
    const int ci = first.second;
    std::array<std::vector<std::pair<int, int>>, num_anchor_categories> by_category;
    for (auto const &slot : slots)
    {
        if (slot.first != i and clone_population[slot.second] == clone_population[ci])
        {
            by_category[clone_anchor_category(ci, slot.second)].push_back(slot);
        }
    }
    std::vector<int> categories;
    for (int g = 0; g < num_anchor_categories; ++g)
    {
        if (!by_category[g].empty())
        {
            categories.push_back(g);
        }
    }
    if (categories.empty())
    {
        return;
    }
    auto const &pool = by_category[categories[sampler.sample_random_int(
        0, static_cast<int>(categories.size()) - 1)]];
    const auto second =
        pool[sampler.sample_random_int(0, static_cast<int>(pool.size()) - 1)];
    const double log_anchor = clone_anchor_log_prob(i, ci, second.first, second.second);
    if (second.second == ci)
    {
        propose_clone_split(i, second.first, ci, log_anchor);
    }
    else
    {
        propose_clone_merge(i, ci, second.first, second.second, log_anchor);
    }
}

double Chain::allocate_clone_carriers(int k, std::vector<CarrierRows> const &rows,
                                      int anchor_a, int anchor_b,
                                      std::vector<int> const &others,
                                      std::vector<int> &labels, bool draw)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    auto const &law = family_law();
    // Each piece's members' summed rows so far, per locus.
    std::array<CarrierRows, 2> members;
    for (int piece = 0; piece < 2; ++piece)
    {
        members[piece] = rows[piece == 0 ? anchor_a : anchor_b];
    }
    std::array<int, 2> size{1, 1};
    if (draw)
    {
        labels.assign(others.size(), 0);
    }
    double log_q = 0.0;
    std::vector<double> with_carrier;
    for (std::size_t idx = 0; idx < others.size(); ++idx)
    {
        auto const &row = rows[others[idx]];
        // log of the piece's size times the joint marginal of both pieces'
        // founders with the carrier in it, over the joint without it.
        std::array<double, 2> score{};
        for (int piece = 0; piece < 2; ++piece)
        {
            double w = std::log(static_cast<double>(size[piece]));
            for (int l = 0; l < num_loci; ++l)
            {
                auto const &current = members[piece][l];
                with_carrier.resize(current.size());
                for (std::size_t a = 0; a < current.size(); ++a)
                {
                    with_carrier[a] = current[a] + row[l][a];
                }
                auto const &other = members[1 - piece][l];
                auto const &table = p[k][l];
                w += piece == 0
                         ? law.pieces_locus_log_mass(table, with_carrier, other) -
                               law.pieces_locus_log_mass(table, current, other)
                         : law.pieces_locus_log_mass(table, other, with_carrier) -
                               law.pieces_locus_log_mass(table, other, current);
            }
            score[piece] = w;
        }
        // log P(piece 0) and log P(piece 1), stably.
        const double d = score[1] - score[0];
        const double log_first = -std::log1p(std::exp(-std::abs(d))) - std::max(d, 0.0);
        const double log_second = log_first + d;
        if (draw)
        {
            labels[idx] = sampler.sample_unif() < std::exp(log_first) ? 0 : 1;
        }
        const int piece = labels[idx];
        log_q += piece == 0 ? log_first : log_second;
        ++size[piece];
        for (int l = 0; l < num_loci; ++l)
        {
            for (std::size_t a = 0; a < members[piece][l].size(); ++a)
            {
                members[piece][l][a] += row[l][a];
            }
        }
    }
    return log_q;
}

double Chain::place_clone(int clone, int k, CarrierRows const &tx, int family,
                          bool draw)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const bool shared = families_active() and clone_joins_families(clone);
    // The options: each family of population k by its other clones, then a
    // new family (or, outside the family process or with families held,
    // none), id -1.
    std::vector<int> options;
    std::vector<std::vector<int>> members;
    if (shared)
    {
        std::vector<int> index(family_clones.size(), -1);
        for (int d = 0; d < static_cast<int>(clone_family.size()); ++d)
        {
            const int g = clone_family[d];
            if (d == clone or g < 0 or !in_family(d) or
                clone_population[d] != k)
            {
                continue;
            }
            if (index[g] < 0)
            {
                index[g] = static_cast<int>(options.size());
                options.push_back(g);
                members.emplace_back();
            }
            members[index[g]].push_back(d);
        }
    }
    options.push_back(-1);
    members.emplace_back();

    // Each option's founder prior per locus (the family's predictive, or
    // the table) and its log weight: the Ewens term and the founders
    // summed out. The clone takes the family process from n clones to
    // n + 1, so a new family is weighted by delta(n + 1); the weights are
    // normalised over the options, so the factor every option shares (the
    // rest of the partition's prior ratio) drops out. Alone in the
    // process, a new family is the only option.
    int in_process = 0;
    for (const int n_g : family_clones)
    {
        in_process += n_g;
    }
    const double log_delta =
        in_process >= 1
            ? std::log(family_concentration_at(in_process + 1, family_joining_rate))
            : 0.0;
    // Each option's founders summed out: at each locus its founder prior
    // (a family's predictive, a new family's table) against the carriers'
    // row, the row's exponentials taken once for every option and the
    // loci's masses multiplied.
    place_weights_.resize(num_loci);
    place_peak_.resize(num_loci);
    double peaks = 0.0;
    for (int l = 0; l < num_loci; ++l)
    {
        place_peak_[l] = relative_weights(tx[l], place_weights_[l]);
        peaks += place_peak_[l];
    }
    // With sides, each family's options are the clone's side there as a
    // member, weighted by its prior given the family's members; a new
    // family's side is drawn from the prior after, its founders not
    // reading it. Option o at side s is index o * sides + s.
    const int sides = sides_active() and shared ? 3 : 1;
    std::vector<double> weight(options.size() * sides,
                               -std::numeric_limits<double>::infinity());
    std::array<int, 3> held{};
    for (std::size_t o = 0; o < options.size(); ++o)
    {
        const int n_members =
            sides > 1 and options[o] >= 0 ? count_member_sides(members[o], -1, held) : 0;
        for (int side = 0; side < sides; ++side)
        {
            if (options[o] < 0 and side > 0)
            {
                continue;
            }
            const double side_prior =
                sides > 1 and options[o] >= 0
                    ? member_side_join_log_prior(side, n_members, held)
                    : 0.0;
            if (!std::isfinite(side_prior))
            {
                continue;
            }
            LogProduct masses;
            for (int l = 0; l < num_loci; ++l)
            {
                const auto &table = p[k][l];
                auto const &row = place_weights_[l];
                double mass = 0.0;
                if (options[o] < 0)
                {
                    for (std::size_t a = 0; a < table.size(); ++a)
                    {
                        mass += table[a] * row[a];
                    }
                }
                else
                {
                    auto const &predictive =
                        family_predictive(options[o], table, members[o], l, side);
                    for (std::size_t a = 0; a < table.size(); ++a)
                    {
                        mass += predictive[a] * row[a];
                    }
                }
                masses.multiply(mass);
            }
            weight[o * sides + side] =
                (options[o] < 0 ? (shared ? log_delta : 0.0)
                                : std::log(static_cast<double>(members[o].size()))) +
                side_prior + peaks + masses.log();
        }
    }

    std::size_t chosen = (options.size() - 1) * sides;
    if (draw)
    {
        clone_log_weights_.assign(weight.begin(), weight.end());
        chosen = sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
    }
    else if (family >= 0)
    {
        const auto at = std::find(options.begin(), options.end(), family);
        if (at != options.end())
        {
            chosen = (at - options.begin()) * sides + (sides > 1 ? clone_side[clone] : 0);
        }
    }
    double log_q = weight[chosen] - log_sum_exp(weight);
    const std::size_t option = chosen / sides;
    const int side = static_cast<int>(chosen % sides);
    // A new family takes its parent likeness from the prior, and the clone
    // its side; the clone's former family, left empty, would have taken
    // them so.
    int made = -1;
    if (shared and options[option] < 0)
    {
        if (draw)
        {
            made = free_family_id();
            log_q += draw_likeness(made);
            log_q += draw_lone_side(clone);
        }
        else if (family >= 0)
        {
            log_q += likeness_log_prior_of(family);
            log_q += lone_side_log_density(clone);
        }
    }
    else if (draw and sides > 1)
    {
        clone_side[clone] = side;
    }
    std::vector<double> terms;
    for (int l = 0; l < num_loci; ++l)
    {
        // The chosen option's log founder prior: a family's log predictive
        // at the side, a new family's log table.
        const auto &table = p[k][l];
        terms.resize(table.size());
        if (options[option] < 0)
        {
            for (std::size_t a = 0; a < table.size(); ++a)
            {
                terms[a] = std::log(static_cast<double>(table[a])) + tx[l][a];
            }
        }
        else
        {
            auto const &log_prior =
                family_log_predictive(options[option], table, members[option], l, side);
            for (std::size_t a = 0; a < table.size(); ++a)
            {
                terms[a] = log_prior[a] + tx[l][a];
            }
        }
        if (draw)
        {
            clone_log_weights_.assign(terms.begin(), terms.end());
            clone_founders[clone][l] =
                sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
        }
        log_q += terms[clone_founders[clone][l]] - log_sum_exp(terms);
    }
    if (draw and shared)
    {
        join_family(clone, options[option] < 0 ? made : options[option]);
    }
    return log_q;
}

void Chain::propose_clone_split(int i, int j, int clone, double log_anchor)
{
    // A member splits into two members, which a merge takes back; a
    // partial member is left to the family step (ADR-0017, step 6).
    if (descent_active() and clone_descent[clone] != 0)
    {
        return;
    }
    ++clone_split_attempt;
    const int k = clone_population[clone];
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    CloneState saved = save_clone_state();
    const std::vector<int> carriers = clone_carrier_samples(clone);
    const int n = static_cast<int>(carriers.size());
    std::vector<CarrierRows> rows(n);
    int anchor_a = -1;
    int anchor_b = -1;
    std::vector<int> others;
    for (int q = 0; q < n; ++q)
    {
        rows[q] = carrier_rows(carriers[q], clone);
        if (carriers[q] == i)
        {
            anchor_a = q;
        }
        else if (carriers[q] == j)
        {
            anchor_b = q;
        }
        else
        {
            others.push_back(q);
        }
    }
    sampler.shuffle_vec(others);
    std::vector<int> labels;
    const double log_alloc =
        allocate_clone_carriers(k, rows, anchor_a, anchor_b, others, labels, true);

    // The pieces' summed transmission terms, and the clone's for the
    // reverse merge.
    const auto zeros = [&]() {
        CarrierRows res(num_loci);
        for (int l = 0; l < num_loci; ++l)
        {
            res[l].assign(genotyping_data.num_alleles[l], 0.0);
        }
        return res;
    };
    std::array<CarrierRows, 2> piece_tx{zeros(), zeros()};
    std::vector<int> piece_of(n, 0);
    piece_of[anchor_b] = 1;
    for (std::size_t idx = 0; idx < others.size(); ++idx)
    {
        piece_of[others[idx]] = labels[idx];
    }
    CarrierRows tx = zeros();
    for (int q = 0; q < n; ++q)
    {
        for (int l = 0; l < num_loci; ++l)
        {
            for (std::size_t a = 0; a < rows[q][l].size(); ++a)
            {
                piece_tx[piece_of[q]][l][a] += rows[q][l][a];
                tx[l][a] += rows[q][l][a];
            }
        }
    }

    // Reverse: the merge would draw the clone's family and founders given
    // every other clone.
    // In none while families are held.
    const int family = clone_family[clone];
    if (family >= 0)
    {
        leave_family(clone);
    }
    double log_q_ratio = place_clone(clone, k, tx, family, false);

    // Apply: the second piece moves to a new clone id, then each piece
    // takes its family and founders, the first anchor's first.
    const int other = claim_clone_id(k);
    if (clone_family[other] >= 0)
    {
        forget_family_predictive(clone_family[other]);
    }
    clone_family[other] = -1;
    for (int q = 0; q < n; ++q)
    {
        if (piece_of[q] == 1)
        {
            auto &held = carried_clones[carriers[q]];
            *std::find(held.begin(), held.end(), clone) = other;
        }
    }
    clone_carriers[other] =
        static_cast<int>(std::count(piece_of.begin(), piece_of.end(), 1));
    clone_carriers[clone] = n - clone_carriers[other];
    log_q_ratio -= log_anchor + log_alloc;
    log_q_ratio -= place_clone(clone, k, piece_tx[0], -1, true);
    log_q_ratio -= place_clone(other, k, piece_tx[1], -1, true);
    // The new clone's outsider origin from its prior (two origins); the
    // first keeps its own, as the merge keeps the first anchor's.
    log_q_ratio -= draw_outsider(other);
    log_q_ratio += clone_anchor_log_prob(i, clone, j, other);

    if (accept_clone_proposal(carriers, std::move(saved), log_q_ratio))
    {
        ++clone_split_accept;
    }
}

void Chain::propose_clone_merge(int i, int ci, int j, int cj, double log_anchor)
{
    // Members only, as a split's pieces are (ADR-0017, step 6).
    if (descent_active() and (clone_descent[ci] != 0 or clone_descent[cj] != 0))
    {
        return;
    }
    ++clone_merge_attempt;
    const int k = clone_population[ci];
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const std::vector<int> first = clone_carrier_samples(ci);
    const std::vector<int> second = clone_carrier_samples(cj);
    for (const int s : first)
    {
        if (std::find(second.begin(), second.end(), s) != second.end())
        {
            return;
        }
    }
    CloneState saved = save_clone_state();
    std::vector<int> carriers(first);
    carriers.insert(carriers.end(), second.begin(), second.end());
    const int n = static_cast<int>(carriers.size());
    const int n_first = static_cast<int>(first.size());
    std::vector<CarrierRows> rows(n);
    int anchor_a = -1;
    int anchor_b = -1;
    std::vector<int> others;
    std::vector<int> labels;
    for (int q = 0; q < n; ++q)
    {
        const int piece = q < n_first ? 0 : 1;
        rows[q] = carrier_rows(carriers[q], piece == 0 ? ci : cj);
        if (carriers[q] == i)
        {
            anchor_a = q;
        }
        else if (carriers[q] == j)
        {
            anchor_b = q;
        }
        else
        {
            others.push_back(q);
        }
    }
    // Reverse: the split's allocation, in a random order, reproducing the
    // two clones' carriers, then their families and founders, ci's first.
    sampler.shuffle_vec(others);
    for (const int q : others)
    {
        labels.push_back(q < n_first ? 0 : 1);
    }
    double log_q_ratio =
        allocate_clone_carriers(k, rows, anchor_a, anchor_b, others, labels, false);
    std::array<CarrierRows, 2> piece_tx;
    for (int piece = 0; piece < 2; ++piece)
    {
        piece_tx[piece].resize(num_loci);
        for (int l = 0; l < num_loci; ++l)
        {
            piece_tx[piece][l].assign(genotyping_data.num_alleles[l], 0.0);
        }
    }
    CarrierRows tx = piece_tx[0];
    for (int q = 0; q < n; ++q)
    {
        for (int l = 0; l < num_loci; ++l)
        {
            for (std::size_t a = 0; a < rows[q][l].size(); ++a)
            {
                piece_tx[q < n_first ? 0 : 1][l][a] += rows[q][l][a];
                tx[l][a] += rows[q][l][a];
            }
        }
    }
    const int family_i = clone_family[ci];
    const int family_j = clone_family[cj];
    if (family_i >= 0)
    {
        leave_family(ci);
    }
    if (family_j >= 0)
    {
        leave_family(cj);
    }
    log_q_ratio += place_clone(ci, k, piece_tx[0], family_i, false);
    if (family_i >= 0)
    {
        join_family(ci, family_i);
    }
    log_q_ratio += place_clone(cj, k, piece_tx[1], family_j, false);
    if (family_i >= 0)
    {
        leave_family(ci);
    }

    // Apply: ci takes every carrier and its family and founders are drawn.
    for (const int s : second)
    {
        auto &held = carried_clones[s];
        *std::find(held.begin(), held.end(), cj) = ci;
    }
    clone_carriers[ci] = n;
    clone_carriers[cj] = 0;
    // The split would draw cj's outsider origin from its prior.
    log_q_ratio += outsider_log_prior_of(cj);
    log_q_ratio -= log_anchor + place_clone(ci, k, tx, -1, true);
    log_q_ratio += clone_anchor_log_prob(i, ci, j, ci);

    if (accept_clone_proposal(carriers, std::move(saved), log_q_ratio))
    {
        ++clone_merge_accept;
    }
}

bool Chain::accept_clone_proposal(std::vector<int> const &carriers,
                                  CloneState saved, double log_q_ratio)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    for (const int s : carriers)
    {
        for (int l = 0; l < num_loci; ++l)
        {
            calculate_genotype_likelihood(s, l);
        }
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
        calculate_clone_hyper_prior();
    }
    else
    {
        accept_llik(new_llik);
        prior = new_prior;
        clear_forgotten_families();
    }
    for (const int s : carriers)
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
