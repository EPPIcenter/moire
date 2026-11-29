// The group-status move: several clones of one related group take new
// descent levels and sides together, founders and groups unchanged.
//
// The family step draws one clone's level and side given the rest of its
// group. When the group's members are few, that one-clone step can be
// trapped: with one member A and its full siblings B, C and D read as
// partial members, B alone gains little by becoming a member (it matches
// A at about half its loci, and the group's other parent is unconstrained
// there), while B, C and D as members together pin that other parent and
// gain a great deal. Over many loci the one-clone step's log ratio then
// stays far from zero, and chains keep the reading they formed (the
// pedigree fits at 100 and 150 loci, data-raw/shared_clone_checks/
// pedigree_sides.R).
//
// The move is a sequential reallocation. It picks a group of two or more
// clones, a subset S of them leaving at least one behind, and an order of
// S, all uniformly and whatever the state; takes S out of the group; and
// puts its clones back one at a time, each at a level and side drawn from
// the family step's conditional given the group as it then stands (the
// clones left behind and those of S put back so far). Those conditionals
// are the joint law's ratios: clone i's weights are pi(rest, x_1..x_i) /
// pi(rest, x_1..x_(i-1)) up to a constant that does not depend on the
// levels and sides. So the target's ratio telescopes, and with the
// proposal's density, the product of the draws' weights over their
// normalisers Z_i, the Metropolis-Hastings ratio is the product of the
// normalisers along the new path over those along the old one (the old
// levels and sides put back in the same order). Z_1 is the same on both.
//
// Not with outcrosses: a block's clones share their side and outsider and
// enter the partial members' block prior, which the one-clone conditional
// weighs only for a clone alone in its block.

#include "chain.h"

#include <algorithm>
#include <cmath>

double Chain::status_log_sum(int clone, int family)
{
    const double member_log = family_descent_terms(clone, family);
    if (sides_active())
    {
        return side_level_log_sum(side_terms_, descent_fresh_, 0.0);
    }
    return descent_level_log_sum(member_log, descent_part_, descent_fresh_, 0.0);
}

void Chain::draw_status(int clone, int family)
{
    const double member_log = family_descent_terms(clone, family);
    if (sides_active())
    {
        side_level_log_sum(side_terms_, descent_fresh_, 0.0);
        int level = full_member_descent;
        clones_[clone].side = parent_side(draw_side_level(side_terms_, descent_fresh_, 0.0, level));
        if (descent_active())
        {
            clones_[clone].descent = level;
        }
        return;
    }
    descent_level_weights(member_log, descent_part_, descent_fresh_, 0.0);
    clones_[clone].descent = draw_descent_level();
}

void Chain::update_group_status(int iteration)
{
    if (!families_active() or outcross_active() or
        !(descent_active() or sides_active()))
    {
        return;
    }
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    collect_family_members();
    index_family_populations();
    bool changed = false;
    {
        FamilyPredictiveScope predictive_scope(*this);
        family_table_totals_.resize(p.size());
        for (std::size_t k = 0; k < p.size(); ++k)
        {
            family_table_totals_[k].resize(num_loci);
            for (int l = 0; l < num_loci; ++l)
            {
                family_table_totals_[k][l] = table_total(p[k][l]);
            }
        }

        std::vector<int> order;
        std::vector<int> old_descent;
        std::vector<ParentSide> old_side;
        for (int g = 0; g < static_cast<int>(family_members_.size()); ++g)
        {
            auto &members = family_members_[g];
            const int n = static_cast<int>(members.size());
            if (n < 2)
            {
                continue;
            }
            // S: a uniform size from 1 to min(n - 1, status_move_max), then a
            // uniform subset of that size in a uniform order.
            const int most = std::min(n - 1, status_move_max);
            const int size = sampler.sample_random_int(1, most);
            order = members;
            sampler.shuffle_vec(order);
            order.resize(size);
            const std::vector<int> all = members;
            auto rest = all;
            rest.erase(std::remove_if(rest.begin(), rest.end(),
                                      [&](int c) {
                                          return std::find(order.begin(), order.end(), c) !=
                                                 order.end();
                                      }),
                       rest.end());
            old_descent.clear();
            old_side.clear();
            for (const int c : order)
            {
                old_descent.push_back(descent_active() ? clones_[c].descent : full_member_descent);
                old_side.push_back(sides_active() ? clones_[c].side : ParentSide::Any);
            }
            ++group_status_attempt;

            // The old path: S's clones put back at their own levels and sides.
            double log_ratio = 0.0;
            members = rest;
            forget_family_predictive(g);
            for (std::size_t i = 0; i < order.size(); ++i)
            {
                if (i > 0)
                {
                    log_ratio -= status_log_sum(order[i], g);
                }
                members.push_back(order[i]);
                forget_family_predictive(g);
            }
            // The new path: each drawn given those put back before it.
            members = rest;
            forget_family_predictive(g);
            for (std::size_t i = 0; i < order.size(); ++i)
            {
                const int c = order[i];
                if (i > 0)
                {
                    log_ratio += status_log_sum(c, g);
                }
                draw_status(c, g);
                members.push_back(c);
                forget_family_predictive(g);
            }

            bool same = true;
            for (std::size_t i = 0; i < order.size(); ++i)
            {
                same = same and
                       (!descent_active() or clones_[order[i]].descent == old_descent[i]) and
                       (!sides_active() or clones_[order[i]].side == old_side[i]);
            }
            if (same or !mh_reject(log_ratio))
            {
                group_status_accept += !same;
                changed = changed or !same;
            }
            else
            {
                for (std::size_t i = 0; i < order.size(); ++i)
                {
                    if (descent_active())
                    {
                        clones_[order[i]].descent = old_descent[i];
                    }
                    if (sides_active())
                    {
                        clones_[order[i]].side = old_side[i];
                    }
                }
            }
            // Members in id order, as collect_family_members leaves them.
            members = all;
            forget_family_predictive(g);
        }
    }
    if (!changed)
    {
        return;
    }
    for (int l = 0; l < num_loci; ++l)
    {
        calculate_founder_prior(l);
        save_founder_prior(l);
    }
    calculate_clone_hyper_prior();
    prior = calc_new_prior();
}
