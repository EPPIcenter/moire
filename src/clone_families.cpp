// Clone families (ADR-0015): shared clones related by a recent ancestor.
//
// The n shared clones of two or more carriers join clone families by a
// Chinese restaurant process with family concentration delta(n) =
// (n - 1)(1 - xi) / xi, so that a clone joins another's family with the
// family joining rate xi whatever n; delta changes with n, so a move that
// changes n scores the whole partition (family_partition_log_prior). A
// clone carried once is in no family (clone_family -1) and has ADR-0014's founder prior, the
// same as a clone alone in its family. A clone enters the family process
// when a second sample takes it, in the slot move, which then draws its
// family, and leaves it when it drops to one carrier. Through clone
// formation families are held (hold_families): every clone is in no
// family, so the chain is clone sharing alone, where a duplicate piece of a
// clone costs its founders' full prior and is merged away rather than kept
// cheaply in one family. A family has a family founder at each locus,
// a draw from its population's table p, and a clone's founder copies it with
// the family copying rate phi and is otherwise a fresh draw from p. The
// family founders are summed out: at a locus, a family's clone founders
// have probability
//   Q = sum_a p_a prod_c [phi 1(F_c = a) + (1 - phi) p_(F_c)],
// which for a clone alone is p_(F_c), so a clone alone in its family has
// exactly ADR-0014's founder prior. The founder prior is then the sum over
// families of log Q, and log p_(F_c) for each clone carried once
// (calculate_founder_prior). A family, its clones and
// their carriers share one population, and Q takes that population's table.
//
// With the family founder posterior w(a) = p_a prod_c [...] / Q, a further
// clone's founder has the predictive (1 - phi) p_a + phi w(a): it copies a
// family founder drawn from w, or is fresh. The moves use it in three
// places: a clone's family Gibbs step (the predictive of each family at the
// clone's founders), its founders' Gibbs step (the predictive of its family
// without it, in place of p), and a clone entering the family process in
// the slot move (the predictive of each family at its founders, over p).
//
// At K > 1 the group-label move acts on family groups: clones linked
// through carriers of several or through a family. Given its family
// founders, a family group's founders factorise over its clone groups
// (parts), so the move sums each family founder over its classes (the
// alleles some clone of the family sees, and one class for the rest), and
// within that each part's clone classes as ADR-0014's move does; a clone's
// factor is (1 - phi) times its class's table mass, plus phi when the
// family founder falls in that class.

#include "chain.h"

#include <algorithm>
#include <cmath>
#include <numeric>

#include "mcmc_utils.h"

void Chain::initialize_families()
{
    clone_family.clear();
    family_clones.clear();
    family_log_lift_.clear();
    family_pred_stale_.clear();
    family_population_.clear();
    if (!params.clone_families)
    {
        return;
    }
    // Clones start empty, so families do too, and the rates start at their
    // prior means so that starting the layer spends no draws. phi / phi_max
    // has the Beta prior.
    family_copying_rate = params.family_copy_max * params.family_copy_alpha /
                          (params.family_copy_alpha + params.family_copy_beta);
    family_joining_rate = params.family_join_alpha /
                          (params.family_join_alpha + params.family_join_beta);
    family_copying_var = 1.0f;
    family_copying_accept = 0;
    families_held_ = false;
    families_started_at_ = 0;
}

void Chain::hold_families()
{
    families_held_ = true;
    std::fill(clone_family.begin(), clone_family.end(), -1);
    count_family_clones();
    rescore_families();
}

void Chain::start_families(int iteration)
{
    families_held_ = false;
    families_started_at_ = iteration;
    // Each shared clone alone: its founders keep the table prior they had
    // while held, so the founder prior is unchanged and the family Gibbs
    // step, which runs next in the sweep, draws the families from their
    // conditional. No draws are spent.
    for (int c = 0; c < static_cast<int>(clone_carriers.size()); ++c)
    {
        if (clone_is_shared(c))
        {
            join_family(c, free_family_id());
        }
    }
    rescore_families();
}

void Chain::rescore_families()
{
    for (int l = 0; l < static_cast<int>(genotyping_data.num_loci); ++l)
    {
        calculate_founder_prior(l);
        save_founder_prior(l);
    }
    calculate_clone_hyper_prior();
    prior = calc_new_prior();
}

double Chain::family_locus_log_mass(std::vector<float> const &table,
                                    std::vector<int> const &clones, int except,
                                    int locus, std::vector<double> *predictive)
{
    const std::size_t num_alleles = table.size();
    int n = 0;
    int last = -1;
    for (const int c : clones)
    {
        if (c != except)
        {
            ++n;
            last = clone_founders[c][locus];
        }
    }
    if (n == 0 or (n == 1 and predictive == nullptr))
    {
        if (predictive != nullptr)
        {
            predictive->assign(table.begin(), table.end());
        }
        return n == 0 ? 0.0 : std::log(static_cast<double>(table[last]));
    }
    // Each clone contributes (1 - phi) p_(F_c) at every family founder and
    // a further phi at its own: factor out the first, and the second is a
    // factor 1 + phi / ((1 - phi) p_a) per clone with founder a. So
    // Q / prod_c (1 - phi) p_(F_c) = Z = sum_a p_a (1 + r_a)^(n_a), and an
    // allele no clone holds adds only its table mass.
    const double phi = family_copying_rate;
    const double log_fresh = std::log1p(-phi);
    family_allele_counts_.assign(num_alleles, 0);
    family_held_.clear();
    double res = 0.0;
    for (const int c : clones)
    {
        if (c != except)
        {
            const int a = clone_founders[c][locus];
            if (family_allele_counts_[a]++ == 0)
            {
                family_held_.push_back(a);
            }
            res += log_fresh + std::log(static_cast<double>(table[a]));
        }
    }
    double rest = 0.0;
    for (std::size_t a = 0; a < num_alleles; ++a)
    {
        if (family_allele_counts_[a] == 0)
        {
            rest += table[a];
        }
    }
    family_log_weights_.clear();
    if (rest > 0.0)
    {
        family_log_weights_.push_back(std::log(rest));
    }
    for (const int a : family_held_)
    {
        const double pa = table[a];
        family_log_weights_.push_back(
            std::log(pa) +
            family_allele_counts_[a] * std::log1p(phi / ((1.0 - phi) * pa)));
    }
    const double total =
        UtilFunctions::logSumExp(family_log_weights_.begin(), family_log_weights_.end());
    if (predictive != nullptr)
    {
        // A held allele's share of Z is exp(its weight - total); any other
        // allele's is its table mass over Z.
        const double fresh_share = std::exp(-total);
        predictive->resize(num_alleles);
        for (std::size_t a = 0; a < num_alleles; ++a)
        {
            (*predictive)[a] =
                (1.0 - phi) * table[a] + phi * table[a] * fresh_share;
        }
        const std::size_t first = rest > 0.0 ? 1 : 0;
        for (std::size_t h = 0; h < family_held_.size(); ++h)
        {
            const int a = family_held_[h];
            (*predictive)[a] =
                (1.0 - phi) * table[a] +
                phi * std::exp(family_log_weights_[first + h] - total);
        }
    }
    return res + total;
}

void Chain::collect_family_members()
{
    family_members_.resize(family_clones.size());
    for (auto &members : family_members_)
    {
        members.clear();
    }
    for (std::size_t c = 0; c < clone_family.size(); ++c)
    {
        if (in_family(static_cast<int>(c)))
        {
            family_members_[clone_family[c]].push_back(static_cast<int>(c));
        }
    }
}

int Chain::free_family_id()
{
    int id = 0;
    while (id < static_cast<int>(family_clones.size()) and family_clones[id] > 0)
    {
        ++id;
    }
    if (id == static_cast<int>(family_clones.size()))
    {
        family_clones.push_back(0);
        family_population_.push_back(-1);
        family_log_lift_.emplace_back();
        family_pred_stale_.push_back(1);
        family_members_.emplace_back();
    }
    return id;
}

void Chain::leave_family(int clone)
{
    const int g = clone_family[clone];
    --family_clones[g];
    family_pred_stale_[g] = 1;
    clone_family[clone] = -1;
}

void Chain::join_family(int clone, int family)
{
    clone_family[clone] = family;
    ++family_clones[family];
    family_population_[family] = clone_population[clone];
    family_pred_stale_[family] = 1;
}

void Chain::count_family_clones()
{
    if (!params.clone_families)
    {
        return;
    }
    // A clone carried once or not at all is in no family, nor is any while
    // families are held.
    for (std::size_t c = 0; c < clone_family.size(); ++c)
    {
        if (families_held_ or !clone_is_shared(static_cast<int>(c)))
        {
            clone_family[c] = -1;
        }
    }
    int size = static_cast<int>(family_clones.size());
    for (const int f : clone_family)
    {
        size = std::max(size, f + 1);
    }
    family_clones.assign(size, 0);
    family_population_.assign(size, -1);
    family_log_lift_.resize(size);
    family_pred_stale_.assign(size, 1);
    for (const int f : clone_family)
    {
        if (f >= 0)
        {
            ++family_clones[f];
        }
    }
    index_family_populations();
}

void Chain::index_family_populations()
{
    if (!params.clone_families)
    {
        return;
    }
    family_population_.assign(family_clones.size(), -1);
    for (std::size_t c = 0; c < clone_family.size(); ++c)
    {
        if (in_family(static_cast<int>(c)))
        {
            family_population_[clone_family[c]] = clone_population[c];
        }
    }
}

void Chain::refresh_family_pred(int family)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    family_members_.resize(family_clones.size());
    auto &members = family_members_[family];
    members.clear();
    for (std::size_t c = 0; c < clone_family.size(); ++c)
    {
        if (in_family(static_cast<int>(c)) and clone_family[c] == family)
        {
            members.push_back(static_cast<int>(c));
        }
    }
    family_log_lift_[family].resize(num_loci);
    const int k = clone_population[members[0]];
    for (int l = 0; l < num_loci; ++l)
    {
        auto &lift = family_log_lift_[family][l];
        family_locus_log_mass(p[k][l], members, -1, l, &lift);
        for (std::size_t a = 0; a < lift.size(); ++a)
        {
            lift[a] = std::log(lift[a]) - std::log(static_cast<double>(p[k][l][a]));
        }
    }
    family_pred_stale_[family] = 0;
    family_lift_stamp_.resize(family_clones.size(), 0);
    family_lift_stamp_[family] = ++family_lift_refreshes_;
}

void Chain::clear_family_entry_sums(int clone)
{
    family_entry_sum_.resize(clone_founders.size());
    family_entry_stamp_.resize(clone_founders.size());
    family_entry_stamp_[clone].clear();
}

double Chain::family_entry_log_weights(int clone)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int k = clone_population[clone];
    int clones = 0;
    int families = 0;
    for (const int n_g : family_clones)
    {
        clones += n_g;
        families += n_g > 0;
    }
    // The clone takes the family process from n to n + 1 clones, and delta
    // with it, so its Ewens terms are ratios of the partition's prior: by
    // family size (n_g) into an existing family, by delta(n + 1) into a
    // new one.
    const double xi = family_joining_rate;
    const double before = family_partition_log_prior(clones, families, xi);
    const double log_join = family_partition_log_prior(clones + 1, families, xi) - before;
    const double log_new = family_partition_log_prior(clones + 1, families + 1, xi) - before;
    // Each family of the clone's population: its Ewens term, and the
    // clone's founders under the family's predictive in place of the
    // table. Then a new family, where the founders keep the table.
    family_options_.clear();
    family_entry_weights_.clear();
    for (int g = 0; g < static_cast<int>(family_clones.size()); ++g)
    {
        if (family_clones[g] == 0 or family_population_[g] != k)
        {
            continue;
        }
        if (family_pred_stale_[g])
        {
            refresh_family_pred(g);
        }
        auto &stamps = family_entry_stamp_[clone];
        auto &sums = family_entry_sum_[clone];
        if (stamps.size() < family_clones.size())
        {
            stamps.resize(family_clones.size(), 0);
            sums.resize(family_clones.size());
        }
        if (stamps[g] != family_lift_stamp_[g])
        {
            double sum = 0.0;
            for (int l = 0; l < num_loci; ++l)
            {
                sum += family_log_lift_[g][l][clone_founders[clone][l]];
            }
            sums[g] = sum;
            stamps[g] = family_lift_stamp_[g];
        }
        const double w =
            std::log(static_cast<double>(family_clones[g])) + log_join + sums[g];
        family_options_.push_back(g);
        family_entry_weights_.push_back(static_cast<float>(w));
    }
    family_options_.push_back(-1);
    family_entry_weights_.push_back(static_cast<float>(log_new));
    return UtilFunctions::logSumExp(family_entry_weights_.begin(),
                                    family_entry_weights_.end());
}

void Chain::enter_family(int clone)
{
    family_entry_log_weights(clone);
    int g = family_options_[sampler.sample_categorical_log(family_entry_weights_,
                                                           clone_probs_)];
    if (g < 0)
    {
        g = free_family_id();
    }
    join_family(clone, g);
}

void Chain::update_clone_families(int iteration)
{
    if (!families_active())
    {
        return;
    }
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    collect_family_members();
    index_family_populations();
    std::vector<int> order;
    for (int c = 0; c < static_cast<int>(clone_carriers.size()); ++c)
    {
        if (in_family(c))
        {
            order.push_back(c);
        }
    }
    sampler.shuffle_vec(order);
    // Every clone in the order stays in the family process, so n and
    // delta(n) hold through the step: given the others, a clone joins a
    // family by its size or starts one by delta(n), the Ewens conditional.
    const int n = static_cast<int>(order.size());
    const double log_delta =
        n >= 2 ? std::log(family_concentration_at(n, family_joining_rate)) : 0.0;
    std::vector<double> pred;

    for (const int c : order)
    {
        const int k = clone_population[c];
        const int g0 = clone_family[c];
        auto &old_members = family_members_[g0];
        old_members.erase(std::find(old_members.begin(), old_members.end(), c));
        leave_family(c);

        // Each family of c's population, by its clones and the predictive
        // of c's founders; or a new family, c's founders fresh from the
        // table. The Ewens denominator is the same for every option.
        family_options_.clear();
        clone_log_weights_.clear();
        for (int g = 0; g < static_cast<int>(family_clones.size()); ++g)
        {
            if (family_clones[g] == 0 or family_population_[g] != k)
            {
                continue;
            }
            double w = std::log(static_cast<double>(family_clones[g]));
            for (int l = 0; l < num_loci; ++l)
            {
                family_locus_log_mass(p[k][l], family_members_[g], -1, l, &pred);
                w += std::log(pred[clone_founders[c][l]]);
            }
            family_options_.push_back(g);
            clone_log_weights_.push_back(static_cast<float>(w));
        }
        double w = log_delta;
        for (int l = 0; l < num_loci; ++l)
        {
            w += std::log(static_cast<double>(p[k][l][clone_founders[c][l]]));
        }
        family_options_.push_back(-1);
        clone_log_weights_.push_back(static_cast<float>(w));

        int g1 = family_options_[sampler.sample_categorical_log(
            clone_log_weights_, clone_probs_)];
        if (g1 < 0)
        {
            g1 = free_family_id();
        }
        join_family(c, g1);
        family_members_[g1].push_back(c);
    }

    for (int l = 0; l < num_loci; ++l)
    {
        calculate_founder_prior(l);
        save_founder_prior(l);
    }
    calculate_clone_hyper_prior();
    prior = calc_new_prior();
}

void Chain::update_family_copying(int iteration)
{
    if (!families_active())
    {
        return;
    }
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    // A logit random walk on phi / phi_max, which has the Beta prior.
    const float phi_max = params.family_copy_max;
    const auto prop_adj = sampler.sample_constrained(
        family_copying_rate / phi_max, family_copying_var, min_sampled,
        max_fraction);
    const float prev = family_copying_rate;
    family_copying_rate = phi_max * std::get<0>(prop_adj);
    // phi enters only the founder prior and its own prior.
    for (int l = 0; l < num_loci; ++l)
    {
        calculate_founder_prior(l);
    }
    calculate_clone_hyper_prior();
    const double new_prior = calc_new_prior();
    const bool reject = mh_reject(llik * temp + new_prior - get_posterior() +
                                  std::get<1>(prop_adj));
    if (reject)
    {
        family_copying_rate = prev;
        calculate_clone_hyper_prior();
    }
    else
    {
        prior = new_prior;
        ++family_copying_accept;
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
    adapt_logit_step(family_copying_var, family_copying_accept, iteration,
                     families_started_at_);
}

double Chain::family_joining_log_target(double x, int n, int families) const
{
    // xi = expit(x): the partition's prior, xi's Beta prior and the
    // Jacobian xi (1 - xi).
    const double log_xi = -std::log1p(std::exp(-x));
    const double log_not_xi = -std::log1p(std::exp(x));
    const double xi = std::exp(log_xi);
    return family_partition_log_prior(n, families, xi) +
           params.family_join_alpha * log_xi + params.family_join_beta * log_not_xi;
}

// Slice sampling on the logit scale (Neal 2003, stepping out and
// shrinkage), as for co-transmission's psi: xi enters only the partition's
// prior, a few lgamma calls given the number of shared clones and families,
// so a slice step is cheap and leaves xi close to independent of where it
// started.
void Chain::update_family_joining(int iteration)
{
    if (!families_active())
    {
        return;
    }
    int n = 0;
    int families = 0;
    for (const int n_g : family_clones)
    {
        n += n_g;
        families += n_g > 0;
    }
    // Initial width of the slice's bracket and the most steps it may grow
    // by, on the logit scale, where xi's conditional is a few units wide.
    constexpr double width = 1.0;
    constexpr int max_steps = 20;
    const double xi = family_joining_rate;
    const double x0 = std::log(xi) - std::log1p(-xi);
    const auto target = [this, n, families](double x) {
        return family_joining_log_target(x, n, families);
    };
    const double log_y = target(x0) + std::log(sampler.sample_unif());
    double left = x0 - width * sampler.sample_unif();
    double right = left + width;
    int steps_left = static_cast<int>(max_steps * sampler.sample_unif());
    int steps_right = max_steps - 1 - steps_left;
    while (steps_left > 0 and target(left) > log_y)
    {
        left -= width;
        --steps_left;
    }
    while (steps_right > 0 and target(right) > log_y)
    {
        right += width;
        --steps_right;
    }
    double x1 = x0;
    for (int attempt = 0; attempt < 100; ++attempt)
    {
        x1 = left + (right - left) * sampler.sample_unif();
        if (target(x1) > log_y)
        {
            break;
        }
        if (x1 < x0)
        {
            left = x1;
        }
        else
        {
            right = x1;
        }
        x1 = x0;
    }
    family_joining_rate = std::clamp(static_cast<float>(1.0 / (1.0 + std::exp(-x1))),
                                     min_sampled, max_fraction);
    calculate_clone_hyper_prior();
    prior = calc_new_prior();
}

Chain::FamilyGroupLayout Chain::family_group_layout(CloneGroup const &group) const
{
    FamilyGroupLayout layout;
    // The parts: the group's clones linked through carriers of several.
    const int num_clones = static_cast<int>(group.clones.size());
    std::vector<int> parent(num_clones);
    std::iota(parent.begin(), parent.end(), 0);
    const auto local = [&group](int c) {
        return static_cast<int>(
            std::find(group.clones.begin(), group.clones.end(), c) -
            group.clones.begin());
    };
    const auto root = [&parent](int q) {
        while (parent[q] != q)
        {
            parent[q] = parent[parent[q]];
            q = parent[q];
        }
        return q;
    };
    for (const int i : group.samples)
    {
        auto const &carried = carried_clones[i];
        for (std::size_t q = 1; q < carried.size(); ++q)
        {
            parent[root(local(carried[q]))] = root(local(carried[0]));
        }
    }
    std::vector<int> part_of(num_clones, -1);
    for (const int i : group.samples)
    {
        const int r = root(local(carried_clones[i][0]));
        if (part_of[r] < 0)
        {
            part_of[r] = static_cast<int>(layout.parts.size());
            layout.parts.emplace_back();
        }
        layout.parts[part_of[r]].samples.push_back(i);
    }
    // Families of two or more clones, in order of their first clone.
    std::vector<int> index(family_clones.size(), -1);
    layout.family_index.assign(layout.parts.size(), {});
    for (int q = 0; q < num_clones; ++q)
    {
        const int c = group.clones[q];
        const int h = part_of[root(q)];
        const int f = clone_family[c];
        int idx = -1;
        if (f >= 0 and family_clones[f] > 1)
        {
            if (index[f] < 0)
            {
                index[f] = static_cast<int>(layout.families.size());
                layout.families.emplace_back();
            }
            idx = index[f];
            layout.families[idx].push_back(c);
        }
        layout.parts[h].clones.push_back(c);
        layout.family_index[h].push_back(idx);
    }
    return layout;
}

void Chain::family_group_classes(FamilyGroupLayout const &layout, int locus,
                                 FamilyGroupClasses &out) const
{
    const int num_parts = static_cast<int>(layout.parts.size());
    const int num_families = static_cast<int>(layout.families.size());
    const int num_alleles = genotyping_data.num_alleles[locus];
    out.parts.resize(num_parts);
    out.fits = true;
    // The alleles each family's clones see, from their part classes.
    std::vector<std::vector<char>> seen(num_families,
                                        std::vector<char>(num_alleles, 0));
    for (int h = 0; h < num_parts; ++h)
    {
        group_locus_classes(layout.parts[h], locus, out.parts[h]);
        out.fits = out.fits and
                   out.parts[h].configurations <= max_group_founder_classes;
        for (std::size_t r = 0; r < layout.parts[h].clones.size(); ++r)
        {
            const int f = layout.family_index[h][r];
            if (f < 0)
            {
                continue;
            }
            for (const int a : out.parts[h].alleles[r])
            {
                seen[f][a] = 1;
            }
        }
    }
    out.alleles.assign(num_families, {});
    out.rest.assign(num_families, {});
    out.radix.assign(num_families, 0);
    out.configurations = 1;
    for (int f = 0; f < num_families; ++f)
    {
        for (int a = 0; a < num_alleles; ++a)
        {
            (seen[f][a] ? out.alleles[f] : out.rest[f]).push_back(a);
        }
        out.radix[f] = static_cast<int>(out.alleles[f].size()) +
                       (out.rest[f].empty() ? 0 : 1);
        // Saturates past the bound rather than overflow.
        out.configurations = std::min(out.configurations * out.radix[f],
                                      max_group_founder_classes + 1);
    }
    out.fits = out.fits and out.configurations <= max_group_founder_classes;
}

double Chain::family_clone_log_factor(FamilyGroupClasses const &classes,
                                      FamilyGroupScore const &score, int part,
                                      int r, int family, int d, int b) const
{
    const double log_mass = score.log_mass[part][r][d];
    if (family < 0)
    {
        return log_mass;
    }
    auto const &seen = classes.parts[part].alleles[r];
    const bool rest_class = d == static_cast<int>(seen.size());
    bool in_class;
    if (b < static_cast<int>(classes.alleles[family].size()))
    {
        // The family founder is allele a: in the clone's class if that is
        // a itself, or is the rest and the clone's carriers do not see a.
        const int a = classes.alleles[family][b];
        in_class = rest_class
                       ? std::find(seen.begin(), seen.end(), a) == seen.end()
                       : seen[d] == a;
    }
    else
    {
        // The family's rest: no clone of the family sees it, so it is in
        // every clone's rest.
        in_class = rest_class;
    }
    const double phi = family_copying_rate;
    return std::log((1.0 - phi) * std::exp(log_mass) + (in_class ? phi : 0.0));
}

void Chain::family_part_log_weights(FamilyGroupLayout const &layout,
                                    FamilyGroupClasses const &classes,
                                    FamilyGroupScore const &score, int part,
                                    std::vector<int> const &family_class,
                                    std::vector<double> &out) const
{
    auto const &cl = classes.parts[part];
    const int num_clones = static_cast<int>(layout.parts[part].clones.size());
    out.assign(score.tx[part].begin(), score.tx[part].end());
    for (int t = 0; t < cl.configurations; ++t)
    {
        int rem = t;
        for (int r = 0; r < num_clones; ++r)
        {
            const int d = rem % cl.radix[r];
            rem /= cl.radix[r];
            const int f = layout.family_index[part][r];
            out[t] += family_clone_log_factor(classes, score, part, r, f, d,
                                              f < 0 ? 0 : family_class[f]);
        }
    }
}

void Chain::score_family_group(FamilyGroupLayout const &layout, int locus, int k,
                               FamilyGroupClasses const &classes,
                               FamilyGroupScore &out)
{
    const auto &table = p[k][locus];
    const int num_parts = static_cast<int>(layout.parts.size());
    const int num_families = static_cast<int>(layout.families.size());
    const auto class_log_mass = [&table](std::vector<int> const &alleles,
                                         std::vector<int> const &rest,
                                         std::vector<double> &res) {
        res.clear();
        for (const int a : alleles)
        {
            res.push_back(std::log(static_cast<double>(table[a])));
        }
        if (!rest.empty())
        {
            double mass = 0.0;
            for (const int a : rest)
            {
                mass += table[a];
            }
            res.push_back(std::log(mass));
        }
    };

    // Each part's carriers' tempered transmission terms per joint clone
    // class, the rest class represented by any of its alleles.
    out.tx.resize(num_parts);
    out.log_mass.resize(num_parts);
    for (int h = 0; h < num_parts; ++h)
    {
        auto const &part = layout.parts[h];
        auto const &cl = classes.parts[h];
        const int num_clones = static_cast<int>(part.clones.size());
        out.log_mass[h].resize(num_clones);
        for (int r = 0; r < num_clones; ++r)
        {
            class_log_mass(cl.alleles[r], cl.rest[r], out.log_mass[h][r]);
        }
        std::vector<std::vector<int>> held(part.samples.size());
        for (std::size_t s = 0; s < part.samples.size(); ++s)
        {
            for (const int c : carried_clones[part.samples[s]])
            {
                held[s].push_back(static_cast<int>(
                    std::find(part.clones.begin(), part.clones.end(), c) -
                    part.clones.begin()));
            }
        }
        carrier_class_terms(part.samples, held, cl, locus, table);
        out.tx[h].assign(cl.configurations, 0.0);
        std::vector<int> clone_class(num_clones, 0);
        for (int t = 0; t < cl.configurations; ++t)
        {
            int rem = t;
            for (int r = 0; r < num_clones; ++r)
            {
                clone_class[r] = rem % cl.radix[r];
                rem /= cl.radix[r];
            }
            double tx = 0.0;
            for (std::size_t s = 0; s < part.samples.size(); ++s)
            {
                if (!carrier_tx_[s].empty())
                {
                    tx += carrier_tx_[s][carrier_class_key(held[s], cl, clone_class)];
                }
            }
            out.tx[h][t] = temp * tx;
        }
    }

    // Each joint family founder class: the family founders' masses, and
    // each part summed over its clone classes given them.
    out.family_log_mass.resize(num_families);
    for (int f = 0; f < num_families; ++f)
    {
        class_log_mass(classes.alleles[f], classes.rest[f],
                       out.family_log_mass[f]);
    }
    out.by_family_class.assign(classes.configurations, 0.0);
    std::vector<int> family_class(num_families, 0);
    std::vector<double> part_weights;
    for (int b = 0; b < classes.configurations; ++b)
    {
        int rem = b;
        double w = 0.0;
        for (int f = 0; f < num_families; ++f)
        {
            family_class[f] = rem % classes.radix[f];
            rem /= classes.radix[f];
            w += out.family_log_mass[f][family_class[f]];
        }
        for (int h = 0; h < num_parts; ++h)
        {
            family_part_log_weights(layout, classes, out, h, family_class,
                                    part_weights);
            w += UtilFunctions::logSumExp(part_weights.begin(), part_weights.end());
        }
        out.by_family_class[b] = w;
    }
    out.total = UtilFunctions::logSumExp(out.by_family_class.begin(),
                                         out.by_family_class.end());
}

int Chain::move_family_group(CloneGroup const &group, std::vector<float> &probs)
{
    const int num_populations = params.num_populations;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const FamilyGroupLayout layout = family_group_layout(group);
    std::vector<FamilyGroupClasses> classes(num_loci);
    for (int l = 0; l < num_loci; ++l)
    {
        family_group_classes(layout, l, classes[l]);
        if (!classes[l].fits)
        {
            return -1;
        }
    }

    // The population's conditional: every carrier's label terms, and the
    // founders and family founders summed out locus by locus.
    std::vector<std::vector<FamilyGroupScore>> scores(
        num_populations, std::vector<FamilyGroupScore>(num_loci));
    for (int k = 0; k < num_populations; ++k)
    {
        double w = 0.0;
        for (const int i : group.samples)
        {
            w += std::log(static_cast<double>(pi[k])) + label_log_prior(i, k);
        }
        for (int l = 0; l < num_loci; ++l)
        {
            score_family_group(layout, l, k, classes[l], scores[k][l]);
            w += scores[k][l].total;
        }
        z_log_weights_[k] = static_cast<float>(w);
    }
    const int k_new = sampler.sample_categorical_log(z_log_weights_, probs);

    // Then, under that population, the family founder classes, each part's
    // clone classes given them, and the founders within their classes.
    const int num_families = static_cast<int>(layout.families.size());
    const double phi = family_copying_rate;
    std::vector<int> family_class(num_families);
    std::vector<int> family_founder(num_families);
    std::vector<double> part_weights;
    for (int l = 0; l < num_loci; ++l)
    {
        auto const &cl = classes[l];
        auto const &score = scores[k_new][l];
        const auto &table = p[k_new][l];
        clone_log_weights_.assign(score.by_family_class.begin(),
                                  score.by_family_class.end());
        int rem = sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
        for (int f = 0; f < num_families; ++f)
        {
            family_class[f] = rem % cl.radix[f];
            rem /= cl.radix[f];
            // A family founder in the family's rest is drawn when a clone
            // needs it.
            family_founder[f] =
                family_class[f] < static_cast<int>(cl.alleles[f].size())
                    ? cl.alleles[f][family_class[f]]
                    : -1;
        }
        for (int h = 0; h < static_cast<int>(layout.parts.size()); ++h)
        {
            auto const &part_cl = cl.parts[h];
            family_part_log_weights(layout, cl, score, h, family_class,
                                    part_weights);
            clone_log_weights_.assign(part_weights.begin(), part_weights.end());
            int t = sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
            for (std::size_t r = 0; r < layout.parts[h].clones.size(); ++r)
            {
                const int d = t % part_cl.radix[r];
                t /= part_cl.radix[r];
                const int c = layout.parts[h].clones[r];
                if (d < static_cast<int>(part_cl.alleles[r].size()))
                {
                    clone_founders[c][l] = part_cl.alleles[r][d];
                    continue;
                }
                const int f = layout.family_index[h][r];
                if (f >= 0 and family_founder[f] < 0)
                {
                    clone_log_weights_.clear();
                    for (const int a : cl.rest[f])
                    {
                        clone_log_weights_.push_back(std::log(table[a]));
                    }
                    family_founder[f] = cl.rest[f][sampler.sample_categorical_log(
                        clone_log_weights_, clone_probs_)];
                }
                // Within its rest: from the table, or copying the family
                // founder with phi.
                clone_log_weights_.clear();
                for (const int a : part_cl.rest[r])
                {
                    const double w =
                        f < 0 ? static_cast<double>(table[a])
                              : (1.0 - phi) * table[a] +
                                    (a == family_founder[f] ? phi : 0.0);
                    clone_log_weights_.push_back(static_cast<float>(std::log(w)));
                }
                clone_founders[c][l] = part_cl.rest[r][sampler.sample_categorical_log(
                    clone_log_weights_, clone_probs_)];
            }
        }
    }
    return k_new;
}
