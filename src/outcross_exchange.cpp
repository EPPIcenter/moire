// Outcross exchange (ADR-0017, step 8): a Metropolis-Hastings pair between
// the two readings of a sibship B whose parent is of another group A's
// lineage. B is either a related group of its own or one outcross of A's
// group, and the family Gibbs step, which moves one clone at a time, cannot
// cross between them: a clone of B that leaves its group alone gives up its
// siblings.
//
//   absorb:  a related group B of two or more clones, every one a member,
//            becomes one new outcross of another group A: its clones join
//            A's group as partial members in one block, each at a partial
//            level drawn from the levels' prior (uniform over the partial
//            levels; the law does not read the level of a clone in an
//            outcross), and B's group, with its origin, ceases to be.
//   release: an outcross (a block of two or more) of a group A that holds a
//            clone outside it becomes a group of its own: its clones leave
//            A's group as members (level 0) of a new group, whose origin
//            (free origins) is drawn from its conditional given their
//            founders.
//
// Each is the other's exact reverse: an absorb leaves a block of two or
// more beside A's clones, and a release leaves a group of two or more
// members and A with a clone. Founders, carriers and tables are unchanged,
// so the likelihood is too, and the target's ratio is the founder prior's
// three group terms (A with the outcross; A without; B alone at its
// origin) and the hyper prior's: the family partition (one group fewer,
// and A's size), B's clones' levels (member against partial), A's partial
// members' blocks (the Chinese restaurant process with one block more),
// and with free origins B's origin.
//
// An absorb draws B uniformly among the groups it may take, then A in
// proportion to the target's terms that depend on A
// (outcross_absorb_log_weights), whose sum enters the ratio; a release
// draws its outcross uniformly. The reverse of a release is scored on the
// state after it, the same sum there. The coin between the two is a half
// either way.

#include "chain.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "mcmc_utils.h"

namespace
{
// Attempts a sweep. Each costs about one clone's family Gibbs step (a
// founder mass at every locus for each candidate group, and with free
// origins at each site), so a few keep it to a small share of the sweep
// on data with about 100 related groups.
constexpr int outcross_exchange_attempts = 4;
}  // namespace

void Chain::update_outcross_exchange(int iteration)
{
    if (!outcross_active() or !families_active())
    {
        return;
    }
    index_family_populations();
    open_family_predictives();
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    // The founder prior's sums in the current state, which an attempt
    // changes by the terms of the groups it changes (as the kin moves'
    // accept_kin_proposal reads them).
    kin_founder_prior_.resize(num_loci);
    for (int l = 0; l < num_loci; ++l)
    {
        kin_founder_prior_[l] = founder_prior_sum(l);
    }
    for (int t = 0; t < outcross_exchange_attempts; ++t)
    {
        if (sampler.sample_unif() < 0.5)
        {
            outcross_absorb();
        }
        else
        {
            outcross_release();
        }
    }
    close_family_predictives();
}

std::vector<int> Chain::outcross_absorbable() const
{
    std::vector<int> res;
    for (int g = 0; g < static_cast<int>(family_clones.size()); ++g)
    {
        if (family_clones[g] < 2)
        {
            continue;
        }
        bool members = true;
        for (const int c : family_members_[g])
        {
            members = members and clone_descent[c] == 0;
        }
        if (members)
        {
            res.push_back(g);
        }
    }
    return res;
}

std::vector<std::pair<int, int>> Chain::outcross_releasable() const
{
    std::vector<std::pair<int, int>> res;
    for (int g = 0; g < static_cast<int>(family_clones.size()); ++g)
    {
        if (family_clones[g] == 0)
        {
            continue;
        }
        auto const &members = family_members_[g];
        for (std::size_t i = 0; i < members.size(); ++i)
        {
            const int block = clone_outcross[members[i]];
            if (block <= 0)
            {
                continue;
            }
            // Each block once, at its first clone; and only beside another
            // clone of the group.
            int size = 0;
            bool first = true;
            for (std::size_t j = 0; j < members.size(); ++j)
            {
                if (clone_outcross[members[j]] == block)
                {
                    first = first and j >= i;
                    ++size;
                }
            }
            if (first and size < family_clones[g])
            {
                res.emplace_back(block, g);
            }
        }
    }
    return res;
}

double Chain::outcross_absorb_log_weights(int family, std::vector<int> const &members)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const double theta = params.outcross_concentration;
    const int n_b = static_cast<int>(members.size());
    outcross_targets_.clear();
    outcross_weights_.clear();
    // B's clones as one outcross for the law, which reads neither their
    // level (any partial level) nor their block's id; put back after. With
    // two origins, A is weighed with the outcross's outsider origin at B's
    // origin, and the absorb then draws it given A
    // (outcross_outsider_log_weights).
    // With sides, the outcross at side *; the absorb draws its side given
    // A (outcross_side_log_weights).
    const int block = free_outcross_id();
    const int home = family_population_[family];
    outcross_saved_outsiders_.clear();
    outcross_saved_sides_.clear();
    for (const int c : members)
    {
        clone_descent[c] = 1;
        clone_outcross[c] = block;
        if (two_origins())
        {
            outcross_saved_outsiders_.push_back(clone_outsider[c]);
            clone_outsider[c] = home;
        }
        if (sides_active())
        {
            outcross_saved_sides_.push_back(clone_side[c]);
            clone_side[c] = 0;
        }
    }
    for (int g = 0; g < static_cast<int>(family_clones.size()); ++g)
    {
        if (g == family or family_clones[g] == 0 or
            (!params.free_origin and family_population_[g] != home))
        {
            continue;
        }
        auto const &own = family_members_[g];
        // A's clones and B's in id order, as the founder prior passes them.
        outcross_joined_.resize(own.size() + members.size());
        std::merge(own.begin(), own.end(), members.begin(), members.end(),
                   outcross_joined_.begin());
        const int kg = family_population_[g];
        double w = 0.0;
        for (int l = 0; l < num_loci; ++l)
        {
            w += family_locus_log_mass(g, p[kg][l], outcross_joined_, -1, l, nullptr) -
                 family_founder_term(g, l);
        }
        const int n_g = family_clones[g];
        const int partial = count_partial(own);
        w += std::lgamma(static_cast<double>(n_g + n_b)) -
             std::lgamma(static_cast<double>(n_g)) + std::lgamma(theta + partial) -
             std::lgamma(theta + partial + n_b);
        outcross_targets_.push_back(g);
        outcross_weights_.push_back(w);
    }
    for (std::size_t i = 0; i < members.size(); ++i)
    {
        clone_descent[members[i]] = 0;
        clone_outcross[members[i]] = 0;
        if (two_origins())
        {
            clone_outsider[members[i]] = outcross_saved_outsiders_[i];
        }
        if (sides_active())
        {
            clone_side[members[i]] = outcross_saved_sides_[i];
        }
    }
    if (outcross_weights_.empty())
    {
        return -std::numeric_limits<double>::infinity();
    }
    return UtilFunctions::logSumExp(outcross_weights_.begin(), outcross_weights_.end());
}

double Chain::outcross_outsider_log_weights(int target, std::vector<int> const &members)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int sites = static_cast<int>(p.size());
    auto const &own = family_members_[target];
    outcross_joined_.resize(own.size() + members.size());
    std::merge(own.begin(), own.end(), members.begin(), members.end(),
               outcross_joined_.begin());
    const int origin = family_population_[target];
    const int block = free_outcross_id();
    outcross_saved_outsiders_.clear();
    std::vector<int> saved_descent;
    std::vector<int> saved_outcross;
    outcross_saved_sides_.clear();
    for (const int c : members)
    {
        saved_descent.push_back(clone_descent[c]);
        saved_outcross.push_back(clone_outcross[c]);
        outcross_saved_outsiders_.push_back(clone_outsider[c]);
        clone_descent[c] = 1;
        clone_outcross[c] = block;
        if (sides_active())
        {
            outcross_saved_sides_.push_back(clone_side[c]);
            clone_side[c] = 0;
        }
    }
    outsider_weights_.resize(sites);
    for (int e = 0; e < sites; ++e)
    {
        for (const int c : members)
        {
            clone_outsider[c] = e;
        }
        double w = outsider_log_prior(e, origin);
        for (int l = 0; l < num_loci; ++l)
        {
            w += family_locus_log_mass(target, p[origin][l], outcross_joined_, -1, l, nullptr);
        }
        outsider_weights_[e] = w;
    }
    for (std::size_t i = 0; i < members.size(); ++i)
    {
        clone_descent[members[i]] = saved_descent[i];
        clone_outcross[members[i]] = saved_outcross[i];
        clone_outsider[members[i]] = outcross_saved_outsiders_[i];
        if (sides_active())
        {
            clone_side[members[i]] = outcross_saved_sides_[i];
        }
    }
    return UtilFunctions::logSumExp(outsider_weights_.begin(), outsider_weights_.end());
}

double Chain::outcross_side_log_weights(int target, std::vector<int> const &members,
                                        int outsider)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    auto const &own = family_members_[target];
    outcross_joined_.resize(own.size() + members.size());
    std::merge(own.begin(), own.end(), members.begin(), members.end(),
               outcross_joined_.begin());
    const int origin = family_population_[target];
    const int block = free_outcross_id();
    struct Saved
    {
        int descent, outcross, outsider, side;
    };
    std::vector<Saved> saved;
    for (const int c : members)
    {
        saved.push_back({clone_descent[c], clone_outcross[c],
                         two_origins() ? clone_outsider[c] : 0, clone_side[c]});
        clone_descent[c] = 1;
        clone_outcross[c] = block;
        if (two_origins())
        {
            clone_outsider[c] = outsider;
        }
    }
    for (int side = 0; side < 3; ++side)
    {
        for (const int c : members)
        {
            clone_side[c] = side;
        }
        double w = partial_side_log_prior(side);
        for (int l = 0; l < num_loci; ++l)
        {
            w += family_locus_log_mass(target, p[origin][l], outcross_joined_, -1, l, nullptr);
        }
        outcross_side_weights_[side] = w;
    }
    for (std::size_t i = 0; i < members.size(); ++i)
    {
        const int c = members[i];
        clone_descent[c] = saved[i].descent;
        clone_outcross[c] = saved[i].outcross;
        if (two_origins())
        {
            clone_outsider[c] = saved[i].outsider;
        }
        clone_side[c] = saved[i].side;
    }
    return UtilFunctions::logSumExp(outcross_side_weights_.begin(),
                                    outcross_side_weights_.end());
}

double Chain::outcross_origin_log_mass(int family, std::vector<int> const &members)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int sites = static_cast<int>(p.size());
    origin_by_site_.assign(sites, 0.0);
    for (int d = 0; d < sites; ++d)
    {
        for (int l = 0; l < num_loci; ++l)
        {
            origin_by_site_[d] += family_locus_log_mass(family, p[d][l], members, -1, l, nullptr);
        }
    }
    return origin_log_mass(origin_by_site_);
}

void Chain::outcross_absorb()
{
    collect_family_members();
    const auto groups = outcross_absorbable();
    if (groups.empty())
    {
        return;
    }
    const int b = groups[sampler.sample_random_int(0, static_cast<int>(groups.size()) - 1)];
    const std::vector<int> members = family_members_[b];
    const int n_b = static_cast<int>(members.size());
    const double log_s = outcross_absorb_log_weights(b, members);
    if (!std::isfinite(log_s))
    {
        return;
    }
    const double high = *std::max_element(outcross_weights_.begin(), outcross_weights_.end());
    clone_log_weights_.clear();
    for (const double w : outcross_weights_)
    {
        clone_log_weights_.push_back(static_cast<float>(w - high));
    }
    const int pick = sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
    const int a = outcross_targets_[pick];
    // Forward: B, A, and each clone's level, uniform over the partial
    // levels.
    double log_forward = -std::log(static_cast<double>(groups.size())) +
                         outcross_weights_[pick] - log_s -
                         n_b * std::log(static_cast<double>(descent_levels()));
    // Reverse: the outcross among the releasable ones after, B's parent
    // likeness from its prior, and B's origin, from its conditional as the
    // release draws it (B now).
    double log_reverse = likeness_log_prior_of(b);
    if (params.free_origin)
    {
        const double total = outcross_origin_log_mass(b, members);
        log_reverse += origin_weights_[family_population_[b]] - total;
    }
    // With two origins, the outcross's outsider origin from its
    // conditional given A; the reverse draws each of B's members' from its
    // prior given B's origin.
    int outsider = -1;
    if (two_origins())
    {
        const double total = outcross_outsider_log_weights(a, members);
        origin_draw_.assign(outsider_weights_.begin(), outsider_weights_.end());
        outsider = sampler.sample_categorical_log(origin_draw_, origin_probs_);
        log_forward += outsider_weights_[outsider] - total;
        for (const int c : members)
        {
            log_reverse += outsider_log_prior(clone_outsider[c], family_population_[b]);
        }
    }
    // With sides, the outcross's side from its conditional given A and its
    // outsider origin; the reverse draws B's members' sides from their
    // prior.
    int side = 0;
    if (sides_active())
    {
        log_reverse += member_sides_log_density(members);
        const double total = outcross_side_log_weights(a, members, outsider);
        const double high =
            *std::max_element(outcross_side_weights_.begin(), outcross_side_weights_.end());
        clone_log_weights_.clear();
        for (const double w : outcross_side_weights_)
        {
            clone_log_weights_.push_back(static_cast<float>(w - high));
        }
        side = sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
        log_forward += outcross_side_weights_[side] - total;
    }
    ++outcross_absorb_attempt;
    KinSave saved = begin_kin_proposal({});
    kin_family_founder_change(a, -1.0);
    kin_family_founder_change(b, -1.0);
    const int block = free_outcross_id();
    for (const int c : members)
    {
        leave_family(c);
        clone_descent[c] = sampler.sample_random_int(1, descent_levels());
        clone_outcross[c] = block;
        clone_population[c] = family_population_[a];
        if (outsider >= 0)
        {
            clone_outsider[c] = outsider;
        }
        if (sides_active())
        {
            clone_side[c] = side;
        }
        join_family(c, a);
    }
    kin_family_founder_change(a, 1.0);
    collect_family_members();
    log_reverse -= std::log(static_cast<double>(outcross_releasable().size()));
    FieldSave field;
    if (accept_kin_proposal({}, {}, std::move(saved), field, log_reverse - log_forward))
    {
        ++outcross_absorb_accept;
    }
}

void Chain::outcross_release()
{
    collect_family_members();
    const auto blocks = outcross_releasable();
    if (blocks.empty())
    {
        return;
    }
    const auto [block, a] =
        blocks[sampler.sample_random_int(0, static_cast<int>(blocks.size()) - 1)];
    double log_forward = -std::log(static_cast<double>(blocks.size()));
    std::vector<int> members;
    for (const int c : family_members_[a])
    {
        if (clone_outcross[c] == block)
        {
            members.push_back(c);
        }
    }
    const int n_b = static_cast<int>(members.size());
    const int outsider = two_origins() ? clone_outsider[members[0]] : -1;
    const int side = side_of(members[0]);
    ++outcross_release_attempt;
    KinSave saved = begin_kin_proposal({});
    kin_family_founder_change(a, -1.0);
    for (const int c : members)
    {
        leave_family(c);
        clone_descent[c] = 0;
        clone_outcross[c] = 0;
    }
    const int b = free_family_id();
    // B's parent likeness and its members' sides from their prior, which
    // its origin's weights read.
    log_forward += draw_likeness(b);
    log_forward += draw_member_sides(members);
    if (params.free_origin)
    {
        const double total = outcross_origin_log_mass(b, members);
        const int origin = draw_origin();
        log_forward += origin_weights_[origin] - total;
        for (const int c : members)
        {
            clone_population[c] = origin;
        }
    }
    // With two origins, each new member's outsider origin from its prior
    // given B's origin.
    for (const int c : members)
    {
        log_forward += draw_outsider(c);
    }
    for (const int c : members)
    {
        join_family(c, b);
    }
    kin_family_founder_change(a, 1.0);
    kin_family_founder_change(b, 1.0);
    // Reverse: the absorb of B, among the groups it may take, into A, each
    // clone at the level it had.
    collect_family_members();
    const double log_s = outcross_absorb_log_weights(b, members);
    const auto at = std::find(outcross_targets_.begin(), outcross_targets_.end(), a);
    double log_reverse =
        -std::log(static_cast<double>(outcross_absorbable().size())) +
        outcross_weights_[at - outcross_targets_.begin()] - log_s -
        n_b * std::log(static_cast<double>(descent_levels()));
    // And the outcross's outsider origin from its conditional given A,
    // then its side given both.
    if (two_origins())
    {
        const double total = outcross_outsider_log_weights(a, members);
        log_reverse += outsider_weights_[outsider] - total;
    }
    if (sides_active())
    {
        const double total = outcross_side_log_weights(a, members, outsider);
        log_reverse += outcross_side_weights_[side] - total;
    }
    FieldSave field;
    if (accept_kin_proposal({}, {}, std::move(saved), field, log_reverse - log_forward))
    {
        ++outcross_release_accept;
    }
}
