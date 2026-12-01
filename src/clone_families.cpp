// Related groups (ADR-0016, extending ADR-0015's clone families), which
// the code calls families: clones related by recent descent.
//
// Every clone with a carrier joins a family by a Chinese restaurant process
// with family concentration delta(n) = (n - 1)(1 - xi) / xi over the n
// clones in the family process, so that a clone joins another's family
// with the family joining rate xi whatever n; delta changes with n, so a
// move that changes n scores the whole partition
// (family_partition_log_prior). A group can hold relatives that share no
// clone: the slot move's new clone draws its family, and a clone leaves
// when it loses its last carrier (clone_joins_families). Through clone
// formation families are held (hold_families): every clone is in no
// family, so the chain is clone sharing alone, where a duplicate piece of a
// clone costs its founders' full prior and is merged away rather than kept
// cheaply in one family. How a family's founders are drawn from its
// population's table is the founder law (family_founder_law.h), under
// which a clone alone in its family has exactly ADR-0014's founder prior.
// The founder prior is the sum over families of the law's log prior of
// their founders, and log p_(F_c) for each clone in no family
// (calculate_founder_prior). A family, its clones and their carriers share
// one population, whose table the law takes.
//
// The law's predictive of one more clone's founder is used in three
// places: a clone's family Gibbs step (the predictive of each family at the
// clone's founders), its founders' Gibbs step (the predictive of its family
// without it, in place of p), and the slot move's new clone (summed over
// each family's predictive against the carrier's row).
//
// At K > 1 the group-label move acts on family groups: clones linked
// through carriers of several or through a family. The chain finds a
// family group's clone groups (parts) and their classes and transmission
// terms as ADR-0014's move does; the move draws the families' group tables
// and, given them, the founders factorise over the parts.

#include "chain.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <numeric>

#include "mcmc_utils.h"

void Chain::initialize_families()
{
    families_.clear();
    for (auto &meta : clones_)
    {
        meta.family = no_family;
        meta.descent = full_member_descent;
        meta.outcross = no_outcross;
        meta.side = ParentSide::Any;
        meta.outsider = two_origins() ? 0 : no_population;
    }
    if (!params.clone_families)
    {
        return;
    }
    // Clones start empty, so families do too, and the rates start at their
    // prior means so that starting the layer spends no draws. F, rescaled
    // onto [F_min, F_max], has the Beta prior.
    family_joining_rate = params.family_join_alpha /
                          (params.family_join_alpha + params.family_join_beta);
    urn_law.drift = params.group_drift_min +
                    (params.group_drift_max - params.group_drift_min) *
                        params.group_drift_alpha /
                        (params.group_drift_alpha + params.group_drift_beta);
    urn_law.parents = params.group_parents;
    urn_law.mismatch = params.parent_mismatch_rate;
    outsider_local_rate = params.outsider_local_alpha /
                          (params.outsider_local_alpha + params.outsider_local_beta);
    partial_member_rate =
        descent_active() ? params.descent_share_alpha /
                               (params.descent_share_alpha + params.descent_share_beta)
                         : 0.0f;
    urn_law.held = false;
    urn_law.log_tables.clear();
    member_side_rate = params.member_side_alpha /
                       (params.member_side_alpha + params.member_side_beta);
    partial_side_rate = params.partial_side_alpha /
                        (params.partial_side_alpha + params.partial_side_beta);
    group_drift_var = 1.0f;
    group_drift_accept = 0;
    families_held_ = false;
    families_started_at_ = 0;
}

void Chain::hold_families()
{
    families_held_ = true;
    for (auto &meta : clones_)
    {
        meta.family = no_family;
        meta.descent = full_member_descent;
        meta.outcross = no_outcross;
        meta.side = ParentSide::Any;
    }
    count_family_clones();
    rescore_families();
}

void Chain::start_families(int iteration)
{
    families_held_ = false;
    families_started_at_ = iteration;
    // Each clone of the family process alone: its founders keep the table
    // prior they had while held, so the founder prior is unchanged and the
    // family Gibbs step, which runs next in the sweep, draws the families
    // from their conditional. No draws are spent.
    for (int c = 0; c < static_cast<int>(clones_.size()); ++c)
    {
        if (clone_joins_families(c))
        {
            const int g = free_family_id();
            // A family of one, whose founders do not read its h or the
            // clone's side, at *.
            if (likeness_active())
            {
                families_[g].likeness = likeness_prior_mean();
            }
            if (sides_active())
            {
                clones_[c].side = ParentSide::Any;
            }
            join_family(c, g);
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

double Chain::family_locus_log_mass(int family, std::vector<float> const &table,
                                    std::vector<int> const &clones, int except,
                                    int locus, std::vector<double> *predictive,
                                    SidePredictives *side_predictives)
{
    bool partial = false;
    bool crossed = false;
    bool sided = false;
    auto &in = serial_family_inputs_;
    fill_family_law_inputs_into(in, table, clones, except, locus, partial,
                                crossed, sided);
    std::vector<double> const *log_table = nullptr;
    for (std::size_t k = 0; k < p.size(); ++k)
    {
        if (static_cast<std::size_t>(locus) < p[k].size() and
            &table == &p[k][locus])
        {
            log_table = &log_p[k][locus];
            break;
        }
    }
    return family_law().locus_log_mass(
        family, locus, table, in.founders, predictive,
        partial ? &in.shares : nullptr, partial ? &in.fresh : nullptr,
        crossed ? &in.outcross : nullptr, likeness_of(family),
        sided ? &in.sides : nullptr,
        predictive != nullptr ? side_predictives : nullptr, log_table);
}

void Chain::fill_family_law_inputs_into(FamilyLawInputScratch &in,
                                        std::vector<float> const &table,
                                        std::vector<int> const &clones,
                                        int except, int locus, bool &partial,
                                        bool &crossed, bool &sided) const
{
    in.founders.clear();
    in.shares.clear();
    in.fresh.clear();
    in.sides.clear();
    sided = false;
    partial = false;
    crossed = false;
    if (outcross_active())
    {
        in.outcross.clear();
    }
    for (const int c : clones)
    {
        if (c != except)
        {
            const int a = clone_founders[c][locus];
            in.founders.push_back(a);
            if (descent_active())
            {
                in.shares.push_back(descent_share_of(c));
                in.fresh.push_back(clone_fresh(c, table, locus, a));
                partial = partial or clones_[c].is_partial();
            }
            if (outcross_active())
            {
                in.outcross.push_back(clones_[c].outcross);
                crossed = crossed or clones_[c].in_outcross();
            }
            if (sides_active())
            {
                in.sides.push_back(side_index(clones_[c].side));
                sided = sided or clones_[c].has_side();
            }
        }
    }
    if (crossed)
    {
        crossed = keep_outcross_blocks(in.outcross);
    }
}

void Chain::fill_family_law_inputs_double(
    FamilyLawInputScratch &in, std::vector<std::vector<double>> const &tables,
    std::vector<int> const &clones, int origin, int locus, bool &partial,
    bool &crossed, bool &sided) const
{
    in.founders.clear();
    in.shares.clear();
    in.fresh.clear();
    in.sides.clear();
    sided = false;
    partial = false;
    crossed = false;
    if (outcross_active())
    {
        in.outcross.clear();
    }
    for (const int c : clones)
    {
        const int a = clone_founders[c][locus];
        in.founders.push_back(a);
        if (descent_active())
        {
            in.shares.push_back(descent_share_of(c));
            const int src_site =
                (two_origins() && clones_[c].is_partial()) ? clones_[c].outsider
                                                           : origin;
            in.fresh.push_back(tables[src_site][a]);
            partial = partial or clones_[c].is_partial();
        }
        if (outcross_active())
        {
            in.outcross.push_back(clones_[c].outcross);
            crossed = crossed or clones_[c].in_outcross();
        }
        if (sides_active())
        {
            in.sides.push_back(side_index(clones_[c].side));
            sided = sided or clones_[c].has_side();
        }
    }
    if (crossed)
    {
        crossed = keep_outcross_blocks(in.outcross);
    }
}

void Chain::fill_family_law_inputs(std::vector<float> const &table,
                                   std::vector<int> const &clones, int except, int locus,
                                   bool &partial, bool &crossed, bool &sided)
{
    fill_family_law_inputs_into(serial_family_inputs_, table, clones, except,
                                locus, partial, crossed, sided);
    family_founders_ = serial_family_inputs_.founders;
    family_shares_ = serial_family_inputs_.shares;
    family_fresh_ = serial_family_inputs_.fresh;
    family_sides_ = serial_family_inputs_.sides;
    if (outcross_active())
    {
        family_outcross_ = serial_family_inputs_.outcross;
    }
}

bool Chain::keep_outcross_blocks(std::vector<int> &ids)
{
    bool any = false;
    for (std::size_t i = 0; i < ids.size(); ++i)
    {
        if (ids[i] <= no_outcross)
        {
            continue;
        }
        if (std::count(ids.begin(), ids.end(), ids[i]) < 2)
        {
            ids[i] = no_outcross;
            continue;
        }
        any = true;
    }
    return any;
}

int Chain::free_outcross_id() const
{
    int largest = 0;
    for (auto const &meta : clones_)
    {
        largest = std::max(largest, meta.outcross);
    }
    std::vector<char> held(largest + 2, 0);
    for (auto const &meta : clones_)
    {
        if (meta.in_outcross())
        {
            held[meta.outcross] = 1;
        }
    }
    int id = 1;
    while (held[id])
    {
        ++id;
    }
    return id;
}

int Chain::count_partial(std::vector<int> const &members) const
{
    int n = 0;
    for (const int c : members)
    {
        n += clones_[c].is_partial();
    }
    return n;
}

double Chain::outcross_join_log_mass(int family, std::vector<int> const &members,
                                     int clone, int with, int locus)
{
    auto const &table = p[families_[family].population][locus];
    // An id no outcross holds, for `with` and the clone when `with` is
    // alone in its block.
    constexpr int new_block = std::numeric_limits<int>::max();
    const int block = clones_[with].in_outcross() ? clones_[with].outcross : new_block;
    family_founders_.clear();
    family_shares_.clear();
    family_fresh_.clear();
    family_outcross_.clear();
    family_sides_.clear();
    bool sided = false;
    for (const int c : members)
    {
        const int a = clone_founders[c][locus];
        family_founders_.push_back(a);
        family_shares_.push_back(descent_share_of(c));
        family_fresh_.push_back(clone_fresh(c, table, locus, a));
        family_outcross_.push_back(c == with ? block : clones_[c].outcross);
        family_sides_.push_back(side_of(c));
        sided = sided or clone_has_side(c);
    }
    // The clone as a partial member: its share is not read in an outcross,
    // its other alleles' mass is a partial member's (any partial level's),
    // from its outsider origin, which is the block's.
    const int a = clone_founders[clone][locus];
    family_founders_.push_back(a);
    family_shares_.push_back(descent_grid_share(1));
    family_fresh_.push_back(two_origins() ? descent_fresh(p[clones_[clone].outsider][locus], a)
                                          : descent_fresh(table, a));
    family_outcross_.push_back(block);
    // It takes the block's side, `with`'s.
    family_sides_.push_back(side_of(with));
    return family_law().locus_log_mass(family, locus, table, family_founders_, nullptr,
                                       &family_shares_, &family_fresh_, &family_outcross_,
                                       likeness_of(family), sided ? &family_sides_ : nullptr);
}

double Chain::descent_level_weights(double member_log, std::vector<double> const &part,
                                    std::vector<double> const &fresh,
                                    double partial_log_factor)
{
    auto &weights = descent_weights_;
    weights.resize(descent_levels() + 1);
    weights[full_member_descent] = descent_log_prior(full_member_descent) + member_log;
    for (int level = 1; level <= descent_levels(); ++level)
    {
        const double share = descent_grid_share(level);
        LogProduct product;
        for (std::size_t l = 0; l < part.size(); ++l)
        {
            product.multiply(share * part[l] + (1.0 - share) * fresh[l]);
        }
        weights[level] = descent_log_prior(level) + product.log();
        if (partial_log_factor != 0.0)
        {
            weights[level] += partial_log_factor;
        }
    }
    return UtilFunctions::logSumExp(weights.begin(), weights.end());
}

double const *Chain::fresh_base_logs(std::vector<double> const *base_logs)
{
    if (base_logs == nullptr)
    {
        return nullptr;
    }
    level_fresh_base_.clear();
    for (std::size_t e = 0; e < level_fresh_site_.size(); ++e)
    {
        if (level_fresh_site_[e] >= 0)
        {
            level_fresh_base_.push_back((*base_logs)[e]);
        }
    }
    return level_fresh_base_.data();
}

bool Chain::fresh_positive(std::vector<double> const &fresh)
{
    return std::all_of(fresh.begin(), fresh.end(), [](double f) { return f > 0.0; });
}

void Chain::level_products(std::vector<double> const *const *fresh, int num_fresh,
                           std::vector<double> const *const *parts, int num_parts,
                           double const *base_logs)
{
    const int levels = descent_levels();
    if (static_cast<int>(level_shares_.size()) != levels)
    {
        level_shares_.resize(levels);
        for (int j = 0; j < levels; ++j)
        {
            level_shares_[j] = descent_grid_share(j + 1);
        }
    }
    // Each level's product over loci of share part + (1 - share) fresh is
    // the fresh masses' product times prod_l (1 - share + share part /
    // fresh), every factor at least 1 - share: the levels run together,
    // rescaled by their largest every few loci so that none leaves a
    // double's range. Every pair of a fresh and a part runs in one pass
    // over the loci; each pair's products, rescalings and sum are those it
    // takes alone.
    const int blocks = num_fresh * num_parts;
    level_products_.assign(static_cast<std::size_t>(blocks) * levels, 1.0);
    level_scale_.assign(blocks, 0.0);
    level_log_total_.resize(blocks);
    level_base_.assign(num_fresh, LogProduct{});
    level_base_log_.resize(num_fresh);
    double *const products = level_products_.data();
    const double *const share = level_shares_.data();
    const std::size_t num_loci = parts[0]->size();
    constexpr std::size_t check_every = 8;
    for (std::size_t l = 0; l < num_loci; ++l)
    {
        for (int f = 0; f < num_fresh; ++f)
        {
            const double fl = (*fresh[f])[l];
            if (base_logs == nullptr)
            {
                level_base_[f].multiply(fl);
            }
            for (int c = 0; c < num_parts; ++c)
            {
                const double ratio = (*parts[c])[l] / fl - 1.0;
                double *const product =
                    products + static_cast<std::size_t>(f * num_parts + c) * levels;
                for (int j = 0; j < levels; ++j)
                {
                    product[j] *= 1.0 + share[j] * ratio;
                }
            }
        }
        if ((l + 1) % check_every == 0 or l + 1 == num_loci)
        {
            for (int b = 0; b < blocks; ++b)
            {
                double *const product = products + static_cast<std::size_t>(b) * levels;
                const double largest = *std::max_element(product, product + levels);
                if (largest > 1e100 or (largest < 1e-100 and largest > 0.0))
                {
                    for (int j = 0; j < levels; ++j)
                    {
                        product[j] /= largest;
                    }
                    level_scale_[b] += std::log(largest);
                }
            }
        }
    }
    for (int b = 0; b < blocks; ++b)
    {
        const double *const product = products + static_cast<std::size_t>(b) * levels;
        double total = 0.0;
        for (int j = 0; j < levels; ++j)
        {
            total += product[j];
        }
        level_log_total_[b] = std::log(total);
    }
    for (int f = 0; f < num_fresh; ++f)
    {
        level_base_log_[f] = base_logs != nullptr ? base_logs[f] : level_base_[f].log();
    }
}

double Chain::level_log_sum_at(double member_log, int f, int block,
                               double partial_log_factor) const
{
    const double member = descent_log_prior(full_member_descent) + member_log;
    double partial = descent_log_prior(1) + level_base_log_[f] + level_scale_[block] +
                     level_log_total_[block];
    if (partial_log_factor != 0.0)
    {
        partial += partial_log_factor;
    }
    const double high = std::max(member, partial);
    if (high == -std::numeric_limits<double>::infinity())
    {
        return high;
    }
    if (!std::isfinite(high))
    {
        return high + std::log(std::exp(member - high) + std::exp(partial - high));
    }
    // The larger's exponential is exp(0), 1.
    const double low = member < partial ? member : partial;
    return high + std::log(1.0 + std::exp(low - high));
}

double Chain::descent_level_log_sum(double member_log, std::vector<double> const &part,
                                    std::vector<double> const &fresh,
                                    double partial_log_factor)
{
    if (!fresh_positive(fresh))
    {
        return descent_level_weights(member_log, part, fresh, partial_log_factor);
    }
    const std::vector<double> *fresh_ptr = &fresh;
    const std::vector<double> *part_ptr = &part;
    level_products(&fresh_ptr, 1, &part_ptr, 1);
    return level_log_sum_at(member_log, 0, 0, partial_log_factor);
}

int Chain::draw_descent_level()
{
    clone_log_weights_.assign(descent_weights_.begin(), descent_weights_.end());
    return sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
}

double Chain::outsider_level_log_sum(double member_log, std::vector<double> const &part,
                                     std::vector<std::vector<double>> const &fresh_at,
                                     int origin, double partial_log_factor,
                                     std::vector<double> const *base_logs)
{
    const int sites = static_cast<int>(p.size());
    // The sites whose fresh masses are all positive in one pass.
    level_fresh_.clear();
    level_fresh_site_.assign(sites, -1);
    for (int e = 0; e < sites; ++e)
    {
        if (fresh_positive(fresh_at[e]))
        {
            level_fresh_site_[e] = static_cast<int>(level_fresh_.size());
            level_fresh_.push_back(&fresh_at[e]);
        }
    }
    if (!level_fresh_.empty())
    {
        const std::vector<double> *part_ptr = &part;
        level_products(level_fresh_.data(), static_cast<int>(level_fresh_.size()), &part_ptr,
                       1, fresh_base_logs(base_logs));
    }
    outsider_weights_.resize(sites);
    for (int e = 0; e < sites; ++e)
    {
        const int f = level_fresh_site_[e];
        outsider_weights_[e] =
            outsider_log_prior(e, origin) +
            (f >= 0 ? level_log_sum_at(member_log, f, f, partial_log_factor)
                    : descent_level_weights(member_log, part, fresh_at[e], partial_log_factor));
    }
    return UtilFunctions::logSumExp(outsider_weights_.begin(), outsider_weights_.end());
}

int Chain::draw_outsider_level(double member_log, std::vector<double> const &part,
                               std::vector<std::vector<double>> const &fresh_at,
                               double partial_log_factor, int &level)
{
    origin_draw_.assign(outsider_weights_.begin(), outsider_weights_.end());
    const int e = sampler.sample_categorical_log(origin_draw_, origin_probs_);
    descent_level_weights(member_log, part, fresh_at[e], partial_log_factor);
    level = draw_descent_level();
    return e;
}

void Chain::fill_lone_masses(int clone)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int sites = static_cast<int>(p.size());
    lone_masses_.resize(sites);
    lone_member_log_.resize(sites);
    for (int d = 0; d < sites; ++d)
    {
        lone_masses_[d].resize(num_loci);
        double member = 0.0;
        for (int l = 0; l < num_loci; ++l)
        {
            lone_masses_[d][l] = descent_fresh(p[d][l], clone_founders[clone][l]);
            member += std::log(lone_masses_[d][l]);
        }
        lone_member_log_[d] = member;
    }
}

void Chain::update_partial_member_rate(int iteration)
{
    if (!descent_active() or !families_active())
    {
        return;
    }
    int members = 0;
    int partial = 0;
    for (int c = 0; c < static_cast<int>(clones_.size()); ++c)
    {
        if (in_family(c))
        {
            ++(clones_[c].is_partial() ? partial : members);
        }
    }
    partial_member_rate =
        sampler.sample_beta(params.descent_share_alpha + partial,
                            params.descent_share_beta + members, min_sampled,
                            max_fraction);
    calculate_clone_hyper_prior();
    prior = calc_new_prior();
}

namespace
{
// family_predictive_filled_'s bits.
constexpr char predictive_star_bit = 1;
constexpr char predictive_sides_bit = 8;
constexpr char log_predictive_bits[3] = {2, 16, 32};
// The predictives at sides 1 and 2 equal the one at *, bit for bit.
constexpr char predictive_alike_bit = 64;
}  // namespace

std::vector<double> const &Chain::family_predictive(int family,
                                                     std::vector<float> const &table,
                                                     std::vector<int> const &members,
                                                     int locus, int side)
{
    auto &scratch = family_predictive_scratch_;
    if (!family_predictives_open_)
    {
        const bool sided = side != side_index(ParentSide::Any);
        family_locus_log_mass(family, table, members, -1, locus, &scratch[0],
                              sided ? &family_side_scratch_ : nullptr);
        if (sided)
        {
            scratch[side].swap(family_side_scratch_[side - 1]);
        }
        return scratch[side];
    }
    reserve_family_predictives(family + 1);
    auto &filled = family_predictive_filled_[family];
    auto &pred = family_predictives_[family];
    if (filled.empty())
    {
        filled.assign(genotyping_data.num_loci, 0);
        pred.resize(3 * genotyping_data.num_loci);
        family_log_predictives_[family].resize(3 * genotyping_data.num_loci);
    }
    // With sides every side's at once: one sum over the parents gives
    // them.
    const char want = sides_active() ? predictive_star_bit | predictive_sides_bit
                                     : predictive_star_bit;
    if ((filled[locus] & want) != want)
    {
        family_locus_log_mass(family, table, members, -1, locus, &pred[3 * locus],
                              sides_active() ? &family_side_scratch_ : nullptr);
        filled[locus] &= ~predictive_alike_bit;
        if (sides_active())
        {
            pred[3 * locus + 1].swap(family_side_scratch_[0]);
            pred[3 * locus + 2].swap(family_side_scratch_[1]);
            if (pred[3 * locus + 1] == pred[3 * locus] and pred[3 * locus + 2] == pred[3 * locus])
            {
                filled[locus] |= predictive_alike_bit;
            }
        }
        filled[locus] |= want;
    }
    return pred[3 * locus + side];
}

bool Chain::family_sides_alike(int family, int locus) const
{
    return family_predictives_open_ and
           (family_predictive_filled_[family][locus] & predictive_alike_bit) != 0;
}

std::vector<double> const &Chain::family_log_predictive(int family,
                                                         std::vector<float> const &table,
                                                         std::vector<int> const &members,
                                                         int locus, int side)
{
    auto const &pred = family_predictive(family, table, members, locus, side);
    if (!family_predictives_open_)
    {
        family_log_predictive_scratch_.resize(pred.size());
        for (std::size_t a = 0; a < pred.size(); ++a)
        {
            family_log_predictive_scratch_[a] = std::log(pred[a]);
        }
        return family_log_predictive_scratch_;
    }
    auto &filled = family_predictive_filled_[family][locus];
    auto &logs = family_log_predictives_[family][3 * locus + side];
    if (!(filled & log_predictive_bits[side]))
    {
        logs.resize(pred.size());
        for (std::size_t a = 0; a < pred.size(); ++a)
        {
            logs[a] = std::log(pred[a]);
        }
        filled |= log_predictive_bits[side];
    }
    return logs;
}

void Chain::reserve_family_predictives(int families)
{
    if (families > static_cast<int>(family_predictives_.size()))
    {
        family_predictives_.resize(families);
        family_log_predictives_.resize(families);
        family_terms_.resize(families);
        family_predictive_filled_.resize(families);
    }
}

void Chain::open_family_predictives()
{
    assert(!family_predictives_open_);
    for (auto &filled : family_predictive_filled_)
    {
        std::fill(filled.begin(), filled.end(), 0);
    }
    family_predictive_forgotten_.clear();
    family_predictives_open_ = true;
}

void Chain::close_family_predictives()
{
    family_predictives_open_ = false;
}

void Chain::forget_family_predictive(int family)
{
    if (family_predictives_open_)
    {
        family_predictive_forgotten_.push_back(family);
        if (family < static_cast<int>(family_predictive_filled_.size()))
        {
            auto &filled = family_predictive_filled_[family];
            std::fill(filled.begin(), filled.end(), 0);
        }
    }
}

void Chain::collect_family_members()
{
    family_members_.resize(families_.size());
    for (auto &members : family_members_)
    {
        members.clear();
    }
    for (std::size_t c = 0; c < clones_.size(); ++c)
    {
        if (in_family(static_cast<int>(c)))
        {
            family_members_[clones_[c].family].push_back(static_cast<int>(c));
        }
    }
}

int Chain::free_family_id()
{
    int id = 0;
    while (id < static_cast<int>(families_.size()) and families_[id].is_live())
    {
        ++id;
    }
    if (id == static_cast<int>(families_.size()))
    {
        families_.push_back({0, no_population, likeness_prior_mean()});
        family_members_.emplace_back();
    }
    return id;
}

void Chain::leave_family(int clone)
{
    const int g = clones_[clone].family;
    --families_[g].clones;
    clones_[clone].family = no_family;
    forget_family_predictive(g);
}

void Chain::join_family(int clone, int family)
{
    forget_family_predictive(family);
    clones_[clone].family = family;
    ++families_[family].clones;
    families_[family].population = clones_[clone].population;
}

void Chain::count_family_clones()
{
    if (!params.clone_families)
    {
        return;
    }
    // A clone outside the family process is in no family, nor is any while
    // families are held.
    int size = static_cast<int>(families_.size());
    for (int c = 0; c < static_cast<int>(clones_.size()); ++c)
    {
        if (families_held_ or !clone_joins_families(c))
        {
            clones_[c].family = no_family;
        }
        else if (clones_[c].family != no_family)
        {
            size = std::max(size, clones_[c].family + 1);
        }
    }
    if (size > static_cast<int>(families_.size()))
    {
        families_.resize(size, FamilyMeta{0, no_population, likeness_prior_mean()});
    }
    for (auto &fam : families_)
    {
        fam.clones = 0;
        fam.population = no_population;
    }
    for (auto const &meta : clones_)
    {
        if (meta.family != no_family)
        {
            ++families_[meta.family].clones;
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
    for (auto &fam : families_)
    {
        fam.population = no_population;
    }
    for (std::size_t c = 0; c < clones_.size(); ++c)
    {
        if (in_family(static_cast<int>(c)))
        {
            families_[clones_[c].family].population = clones_[c].population;
        }
    }
}

double Chain::new_clone_family_log_weights(int population)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const double theta = urn_law.theta();
    // At each locus, the urn's predictive of a family of n clones of which
    // n_a have founder a is (theta p_a + n_a) / (theta T + n), T the table's
    // total, so the founder summed against the carrier's row x is
    // (theta sum_a p_a e^(x_a) + sum_c e^(x_(F_c))) / (theta T + n): one
    // term per clone, not per allele.
    new_clone_rows_.resize(num_loci);
    new_clone_exp_.resize(num_loci);
    new_clone_peak_.resize(num_loci);
    new_clone_mass_.resize(num_loci);
    new_clone_total_.resize(num_loci);
    for (int l = 0; l < num_loci; ++l)
    {
        auto const &table = p[population][l];
        auto &rows = new_clone_rows_[l];
        auto &exps = new_clone_exp_[l];
        rows.resize(table.size());
        exps.resize(table.size());
        double peak = -std::numeric_limits<double>::infinity();
        for (std::size_t a = 0; a < table.size(); ++a)
        {
            rows[a] = tx_temp() * clone_with_[l][a];
            peak = std::max(peak, rows[a]);
        }
        double mass = 0.0;
        double total = 0.0;
        for (std::size_t a = 0; a < table.size(); ++a)
        {
            rows[a] -= peak;
            exps[a] = std::exp(rows[a]);
            mass += table[a] * exps[a];
            total += table[a];
        }
        new_clone_peak_[l] = peak;
        new_clone_mass_[l] = mass;
        new_clone_total_[l] = total;
    }
    new_clone_fresh_.resize(p.size());
    new_clone_fresh_ready_.assign(p.size(), 0);

    // With two origins, the rows' mass under each site's normalised table:
    // where a partial member's other alleles may be drawn from, and a new
    // family's origin.
    if (two_origins())
    {
        origin_tables_.locus_masses(new_clone_exp_, new_clone_by_locus_);
        const int sites = static_cast<int>(p.size());
        new_clone_site_mass_.resize(sites);
        new_clone_site_base_.resize(sites);
        for (int e = 0; e < sites; ++e)
        {
            new_clone_site_mass_[e].resize(num_loci);
            LogProduct base;
            for (int l = 0; l < num_loci; ++l)
            {
                new_clone_site_mass_[e][l] =
                    new_clone_by_locus_[l][e] / origin_tables_.total(l, e);
                base.multiply(new_clone_site_mass_[e][l]);
            }
            new_clone_site_base_[e] = base.log();
        }
    }

    // Each family of the population: under the parent law its clones,
    // under the urn its clones' rows.
    const bool parent_law = urn_law.parents > 0;
    new_family_options_.clear();
    new_family_index_.assign(families_.size(), -1);
    auto &sizes = new_family_sizes_;
    auto &rows_of = new_family_rows_;
    auto &members_of = new_family_members_;
    sizes.clear();
    for (int c = 0; c < static_cast<int>(clones_.size()); ++c)
    {
        if (!in_family(c) or
            (!params.free_origin and clones_[c].population != population) or
            (slot_families_limited_ and !slot_family_allowed_[clones_[c].family]))
        {
            continue;
        }
        int &o = new_family_index_[clones_[c].family];
        if (o < 0)
        {
            o = static_cast<int>(new_family_options_.size());
            new_family_options_.push_back(clones_[c].family);
            sizes.push_back(0);
            if (o == static_cast<int>(members_of.size()))
            {
                members_of.emplace_back();
                rows_of.emplace_back();
            }
            members_of[o].clear();
            rows_of[o].assign(parent_law ? 0 : num_loci, 0.0);
        }
        ++sizes[o];
        if (parent_law)
        {
            members_of[o].push_back(c);
            continue;
        }
        for (int l = 0; l < num_loci; ++l)
        {
            rows_of[o][l] += new_clone_exp_[l][clone_founders[c][l]];
        }
    }

    // The clone takes the family process from n to n + 1 clones, and delta
    // with it, so its Ewens terms are ratios of the partition's prior: by
    // family size (n_g) into an existing family, by delta(n + 1) into a
    // new one.
    int clones = 0;
    int families = 0;
    for (auto const &fam : families_)
    {
        clones += fam.clones;
        families += fam.is_live();
    }
    const double xi = family_joining_rate;
    const double before = family_partition_log_prior(clones, families, xi);
    const double log_join = family_partition_log_prior(clones + 1, families, xi) - before;
    const double log_new = family_partition_log_prior(clones + 1, families + 1, xi) - before;
    auto &weights = new_family_log_weights_;
    weights.clear();
    const double peaks =
        std::accumulate(new_clone_peak_.begin(), new_clone_peak_.end(), 0.0);
    for (std::size_t o = 0; o < new_family_options_.size(); ++o)
    {
        double w = std::log(static_cast<double>(sizes[o])) + log_join;
        if (parent_law)
        {
            // The parent law's predictive has no per-clone closed form:
            // sum it against the carrier's row allele by allele.
            auto const &members = members_of[o];
            if (descent_active() or sides_active())
            {
                // The new clone's descent level and side summed out. It
                // joins no outcross: a partial member is alone in its block.
                const double member_log =
                    new_clone_descent_terms(new_family_options_[o], members);
                const double alone =
                    descent_active() and outcross_active()
                        ? outcross_join_log_prior(0, count_partial(members))
                        : 0.0;
                // With two origins its outsider origin summed out too.
                const int origin = clones_[members[0]].population;
                double sum;
                if (sides_active())
                {
                    sum = two_origins() ? side_outsider_level_log_sum(
                                              side_terms_, new_clone_site_mass_, origin, alone,
                                              &new_clone_site_base_)
                                        : side_level_log_sum(side_terms_, descent_fresh_, alone);
                }
                else
                {
                    sum = two_origins()
                              ? outsider_level_log_sum(member_log, descent_part_,
                                                       new_clone_site_mass_, origin, alone,
                                                       &new_clone_site_base_)
                              : descent_level_log_sum(member_log, descent_part_,
                                                      descent_fresh_, alone);
                }
                weights.push_back(w + peaks + sum);
                continue;
            }
            LogProduct masses;
            for (int l = 0; l < num_loci; ++l)
            {
                auto const &pred =
                    family_predictive(new_family_options_[o],
                                      p[clones_[members[0]].population][l], members, l);
                double mass = 0.0;
                for (std::size_t a = 0; a < pred.size(); ++a)
                {
                    mass += pred[a] * new_clone_exp_[l][a];
                }
                masses.multiply(mass);
            }
            weights.push_back(w + peaks + masses.log());
            continue;
        }
        LogProduct with_row;
        LogProduct without;
        for (int l = 0; l < num_loci; ++l)
        {
            with_row.multiply(theta * new_clone_mass_[l] + rows_of[o][l]);
            without.multiply(theta * new_clone_total_[l] + sizes[o]);
        }
        weights.push_back(w + peaks + with_row.log() - without.log());
    }
    double w = log_new;
    if (two_origins())
    {
        // A new family's origin, summed over the sites, each with the
        // clone's level and outsider origin summed out: alone, a partial
        // member's founders are its share of the origin's table and the
        // rest of its outsider origin's (drawn by new_clone_in_family).
        const int sites = static_cast<int>(p.size());
        origin_by_site_.resize(sites);
        for (int d = 0; d < sites; ++d)
        {
            double member_log = 0.0;
            for (int l = 0; l < num_loci; ++l)
            {
                member_log += std::log(new_clone_site_mass_[d][l]);
            }
            origin_by_site_[d] =
                peaks + outsider_level_log_sum(member_log, new_clone_site_mass_[d],
                                               new_clone_site_mass_, d, 0.0,
                                               &new_clone_site_base_);
        }
        w += origin_log_mass(origin_by_site_);
    }
    else if (params.free_origin)
    {
        // A new family's origin, summed over the sites (drawn by
        // new_clone_in_family).
        origin_by_site_.assign(p.size(), 0.0);
        origin_tables_.add_log_mass(new_clone_exp_, new_clone_peak_, origin_by_site_);
        w += origin_log_mass(origin_by_site_);
    }
    else
    {
        for (int l = 0; l < num_loci; ++l)
        {
            w += new_clone_peak_[l] + std::log(new_clone_mass_[l]);
        }
    }
    new_family_options_.push_back(new_family_option);
    weights.push_back(w);
    new_family_weights_.assign(weights.begin(), weights.end());
    return UtilFunctions::logSumExp(weights.begin(), weights.end());
}

std::vector<double> const &Chain::new_clone_table_fresh(int population)
{
    auto &fresh = new_clone_fresh_[population];
    if (!new_clone_fresh_ready_[population])
    {
        const int num_loci = static_cast<int>(genotyping_data.num_loci);
        fresh.resize(num_loci);
        for (int l = 0; l < num_loci; ++l)
        {
            auto const &table = p[population][l];
            double from_table = 0.0;
            double total = 0.0;
            for (std::size_t a = 0; a < table.size(); ++a)
            {
                from_table += table[a] * new_clone_exp_[l][a];
                total += table[a];
            }
            fresh[l] = from_table / total;
        }
        new_clone_fresh_ready_[population] = 1;
    }
    return fresh;
}

double Chain::new_clone_descent_terms(int family, std::vector<int> const &members)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int k = clones_[members[0]].population;
    descent_part_.resize(num_loci);
    // The carrier's row summed against the family's origin's table.
    descent_fresh_ = new_clone_table_fresh(k);
    auto &terms = side_terms_;
    fill_side_priors(members, terms);
    std::array<LogProduct, 3> member{};
    for (int side = 0; side < terms.sides; ++side)
    {
        terms.part[side].resize(num_loci);
    }
    for (int l = 0; l < num_loci; ++l)
    {
        double star_mass = 0.0;
        for (int side = 0; side < terms.sides; ++side)
        {
            // The carrier's row summed against the predictive at a member's
            // share; at a side whose predictive is *'s, *'s sum.
            double mass = star_mass;
            if (side == 0 or !family_sides_alike(family, l))
            {
                auto const &pred = family_predictive(family, p[k][l], members, l, side);
                auto const &exps = new_clone_exp_[l];
                mass = 0.0;
                for (std::size_t a = 0; a < pred.size(); ++a)
                {
                    mass += pred[a] * exps[a];
                }
            }
            if (side == 0)
            {
                star_mass = mass;
            }
            terms.part[side][l] = urn_law.parent_part(mass, descent_fresh_[l]);
            member[side].multiply(mass);
        }
    }
    for (int side = 0; side < terms.sides; ++side)
    {
        terms.member_log[side] = member[side].log();
    }
    descent_part_ = terms.part[0];
    return terms.member_log[0];
}

int Chain::new_clone_in_family(int population)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const double theta = urn_law.theta();
    int g = new_family_options_[sampler.sample_categorical_log(new_family_weights_,
                                                               clone_probs_)];
    // With free origins its origin: its family's, or a new family's from
    // its conditional. Otherwise its carrier's population.
    int level = full_member_descent;
    if (params.free_origin)
    {
        population = g != new_family_option ? families_[g].population : draw_origin();
    }
    const int id = claim_clone_id(population);
    // The founders from the family's predictive, (theta p_a + n_a), or the
    // table, times the carrier's row (normalised by the draw).
    std::vector<std::vector<int>> counts(num_loci);
    for (int l = 0; l < num_loci; ++l)
    {
        counts[l].assign(p[population][l].size(), 0);
    }
    for (int c = 0; g != new_family_option and c < static_cast<int>(clones_.size()); ++c)
    {
        if (c != id and in_family(c) and clones_[c].family == g)
        {
            for (int l = 0; l < num_loci; ++l)
            {
                ++counts[l][clone_founders[c][l]];
            }
        }
    }
    std::vector<int> members;
    for (int c = 0;
         urn_law.parents > 0 and g != new_family_option and c < static_cast<int>(clones_.size());
         ++c)
    {
        if (c != id and in_family(c) and clones_[c].family == g)
        {
            members.push_back(c);
        }
    }
    // Its descent level: in a family, from the levels' weights given the
    // carrier's rows, which new_clone_family_log_weights summed; in a
    // family of its own, where its founders are its origin's table's at
    // any level, from the prior. With two origins, its outsider origin and
    // level jointly from their weights, in a family of its own too.
    int side = side_index(ParentSide::Any);
    if (sides_active() and g != new_family_option)
    {
        // Its side, level and outsider origin jointly from their weights,
        // as new_clone_family_log_weights summed them.
        new_clone_descent_terms(g, members);
        const double alone = descent_active() and outcross_active()
                                 ? outcross_join_log_prior(0, count_partial(members))
                                 : 0.0;
        if (two_origins())
        {
            side_outsider_level_log_sum(side_terms_, new_clone_site_mass_, population, alone);
            clones_[id].outsider =
                draw_side_outsider_level(side_terms_, new_clone_site_mass_, alone, side, level);
        }
        else
        {
            side_level_log_sum(side_terms_, descent_fresh_, alone);
            side = draw_side_level(side_terms_, descent_fresh_, alone, level);
        }
        clones_[id].side = parent_side(side);
        if (descent_active())
        {
            clones_[id].descent = level;
        }
    }
    else if (descent_active())
    {
        if (g != new_family_option)
        {
            const double member_log = new_clone_descent_terms(g, members);
            const double alone =
                outcross_active() ? outcross_join_log_prior(0, count_partial(members)) : 0.0;
            if (two_origins())
            {
                outsider_level_log_sum(member_log, descent_part_, new_clone_site_mass_,
                                       population, alone);
                clones_[id].outsider = draw_outsider_level(
                    member_log, descent_part_, new_clone_site_mass_, alone, level);
            }
            else
            {
                descent_level_weights(member_log, descent_part_, descent_fresh_, alone);
                level = draw_descent_level();
            }
        }
        else if (two_origins())
        {
            double member_log = 0.0;
            for (int l = 0; l < num_loci; ++l)
            {
                member_log += std::log(new_clone_site_mass_[population][l]);
            }
            outsider_level_log_sum(member_log, new_clone_site_mass_[population],
                                   new_clone_site_mass_, population);
            clones_[id].outsider = draw_outsider_level(member_log,
                                                       new_clone_site_mass_[population],
                                                       new_clone_site_mass_, 0.0, level);
        }
        else
        {
            descent_level_weights(0.0, {}, {});
            level = draw_descent_level();
        }
        clones_[id].descent = level;
    }
    const double share = descent_active() ? descent_share_of(id) : 1.0;
    for (int l = 0; l < num_loci; ++l)
    {
        auto const &table = p[population][l];
        // The family's members share its population, so this is the
        // predictive new_clone_family_log_weights took.
        auto const *pred = urn_law.parents > 0 and g != new_family_option
                               ? &family_predictive(g, table, members, l, side)
                               : nullptr;
        // A partial member: of a family, or with two origins alone too.
        const bool partial =
            level != full_member_descent and (g != new_family_option or two_origins());
        const double total = partial ? table_total(table) : 1.0;
        auto const &outsider = two_origins() ? p[clones_[id].outsider][l] : table;
        const double outsider_total = partial ? table_total(outsider) : 1.0;
        clone_log_weights_.resize(table.size());
        for (std::size_t a = 0; a < table.size(); ++a)
        {
            double prior;
            if (partial)
            {
                // A partial member: the parents' part at its share (alone,
                // the table's), and its other alleles' mass.
                const double pa = table[a] / total;
                const double fresh = outsider[a] / outsider_total;
                prior = g != new_family_option
                            ? urn_law.share_predictive((*pred)[a], pa, share, fresh)
                            : share * pa + (1.0 - share) * fresh;
            }
            else
            {
                prior = g == new_family_option ? static_cast<double>(table[a])
                        : urn_law.parents > 0  ? (*pred)[a]
                                               : theta * table[a] + counts[l][a];
            }
            clone_log_weights_[a] =
                static_cast<float>(std::log(prior) + new_clone_rows_[l][a]);
        }
        clone_founders[id][l] =
            sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
    }
    if (g == new_family_option)
    {
        // A family of one, its h and the clone's side from the prior: its
        // founders do not read them, so the step is the Gibbs draw of the
        // new family with them.
        g = free_family_id();
        draw_likeness(g);
        draw_lone_side(id);
    }
    join_family(id, g);
    return id;
}

void Chain::family_locus_founders(std::vector<int> const &clones, int locus)
{
    family_founders_.clear();
    for (const int c : clones)
    {
        family_founders_.push_back(clone_founders[c][locus]);
    }
}

void Chain::update_group_tables(int iteration)
{
    if (!params.clone_families)
    {
        return;
    }
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    collect_family_members();
    urn_law.log_tables.assign(family_members_.size(), {});
    for (std::size_t f = 0; f < family_members_.size(); ++f)
    {
        auto const &members = family_members_[f];
        if (members.size() < 2)
        {
            continue;
        }
        const int k = clones_[members[0]].population;
        auto &tables = urn_law.log_tables[f];
        tables.resize(num_loci);
        for (int l = 0; l < num_loci; ++l)
        {
            family_locus_founders(members, l);
            urn_law.draw_table(sampler, p[k][l], family_founders_, tables[l],
                               &log_p[k][l]);
        }
    }
    urn_law.held = true;
}

double Chain::family_descent_terms(int clone, int family)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int kg = families_[family].population;
    auto const &members = family_members_[family];
    descent_part_.resize(num_loci);
    descent_fresh_.resize(num_loci);
    auto &terms = side_terms_;
    fill_side_priors(members, terms);
    // The founder's normalised table mass, and a partial member's other
    // alleles' from its outsider origin, which the family step holds.
    descent_table_mass_.resize(num_loci);
    for (int l = 0; l < num_loci; ++l)
    {
        const int a = clone_founders[clone][l];
        const double pa = p[kg][l][a] / family_table_totals_[kg][l];
        descent_table_mass_[l] = pa;
        descent_fresh_[l] =
            two_origins()
                ? p[clones_[clone].outsider][l][a] / family_table_totals_[clones_[clone].outsider][l]
                : pa;
    }
    std::array<double, num_parent_sides> member_log{};
    for (int side = 0; side < terms.sides; ++side)
    {
        terms.part[side].resize(num_loci);
    }
    for (int l = 0; l < num_loci; ++l)
    {
        auto const &table = p[kg][l];
        const int a = clone_founders[clone][l];
        for (int side = 0; side < terms.sides; ++side)
        {
            // At a side whose predictive is *'s, *'s terms.
            if (side > 0 and family_sides_alike(family, l))
            {
                terms.part[side][l] = terms.part[0][l];
                member_log[side] += family_log_predictive(family, table, members, l, 0)[a];
                continue;
            }
            auto const &pred = family_predictive(family, table, members, l, side);
            terms.part[side][l] = urn_law.parent_part(pred[a], descent_table_mass_[l]);
            // The predictive's logs are kept with it while the cache is
            // open.
            member_log[side] += family_log_predictive(family, table, members, l, side)[a];
        }
    }
    for (int side = 0; side < terms.sides; ++side)
    {
        terms.member_log[side] = member_log[side];
    }
    descent_part_ = terms.part[0];
    return terms.member_log[0];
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
    for (int c = 0; c < static_cast<int>(clones_.size()); ++c)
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

        for (const int c : order)
        {
            const int k = clones_[c].population;
            const int g0 = clones_[c].family;
            auto &old_members = family_members_[g0];
            old_members.erase(std::find(old_members.begin(), old_members.end(), c));
            // Out of its outcross: a partner left alone in the block is a
            // partial member again, at the level it kept.
            if (clone_in_outcross(c))
            {
                const int block = clones_[c].outcross;
                clones_[c].outcross = no_outcross;
                int left = -1;
                int count = 0;
                for (const int d : old_members)
                {
                    if (clones_[d].outcross == block)
                    {
                        left = d;
                        ++count;
                    }
                }
                if (count == 1)
                {
                    clones_[left].outcross = no_outcross;
                }
            }
            leave_family(c);

            // Each family of c's population, by its clones and the predictive
            // of c's founders; or a new family, c's founders fresh from the
            // table. The Ewens denominator is the same for every option.
            family_options_.clear();
            family_option_block_.clear();
            clone_log_weights_.clear();
            for (int g = 0; g < static_cast<int>(families_.size()); ++g)
            {
                // With free origins any family, under its origin's table.
                if (!families_[g].is_live() or
                    (!params.free_origin and families_[g].population != k))
                {
                    continue;
                }
                const int kg = families_[g].population;
                const double log_size = std::log(static_cast<double>(families_[g].clones));
                double w = log_size;
                // With outcrosses, the family's partial members, among whom c
                // as a partial member alone in its block takes the outcross
                // prior's factor.
                const int partial = outcross_active() ? count_partial(family_members_[g]) : 0;
                if (descent_active())
                {
                    // c's descent level summed out, and with sides its side.
                    const double member_log = family_descent_terms(c, g);
                    const double alone =
                        outcross_active() ? outcross_join_log_prior(0, partial) : 0.0;
                    w += sides_active()
                             ? side_level_log_sum(side_terms_, descent_fresh_, alone)
                             : descent_level_log_sum(member_log, descent_part_, descent_fresh_,
                                                     alone);
                    // Its outsider origin, held, given the family's origin.
                    if (two_origins())
                    {
                        w += outsider_log_prior(clones_[c].outsider, kg);
                    }
                }
                else if (sides_active())
                {
                    family_descent_terms(c, g);
                    w += side_level_log_sum(side_terms_, descent_fresh_);
                }
                else
                {
                    for (int l = 0; l < num_loci; ++l)
                    {
                        auto const &pred =
                            family_predictive(g, p[kg][l], family_members_[g], l);
                        w += std::log(pred[clone_founders[c][l]]);
                    }
                }
                family_options_.push_back(g);
                clone_log_weights_.push_back(static_cast<float>(w));
                if (!outcross_active())
                {
                    continue;
                }
                family_option_block_.push_back(no_block_option);
                if (partial == 0)
                {
                    continue;
                }
                // Joining each block of the family's partial members: a partial
                // member's prior mass (its level, which the outcross does not
                // read, drawn after), the block's size, and the family's
                // founders' mass with c in the block over their mass without c.
                auto const &members = family_members_[g];
                double without = 0.0;
                for (int l = 0; l < num_loci; ++l)
                {
                    without += family_founder_term(g, l);
                }
                const double log_partial = std::log(static_cast<double>(partial_member_rate));
                for (std::size_t i = 0; i < members.size(); ++i)
                {
                    const int d = members[i];
                    const int block = clones_[d].outcross;
                    // An outcross shares one outsider origin, so c, whose own
                    // the step holds, may join only a block of its.
                    if (!clones_[d].is_partial() or
                        (two_origins() and clones_[d].outsider != clones_[c].outsider))
                    {
                        continue;
                    }
                    // Each outcross once, at its first clone here.
                    int size = 1;
                    bool first = true;
                    if (block != no_outcross)
                    {
                        size = 0;
                        for (std::size_t j = 0; j < members.size(); ++j)
                        {
                            if (clones_[members[j]].outcross == block)
                            {
                                first = first and j >= i;
                                ++size;
                            }
                        }
                    }
                    if (!first)
                    {
                        continue;
                    }
                    double with = 0.0;
                    for (int l = 0; l < num_loci; ++l)
                    {
                        with += outcross_join_log_mass(g, members, c, d, l);
                    }
                    family_options_.push_back(g);
                    family_option_block_.push_back(d);
                    clone_log_weights_.push_back(static_cast<float>(
                        log_size + log_partial + outcross_join_log_prior(size, partial) + with -
                        without));
                }
            }
            double w = log_delta;
            if (two_origins())
            {
                // A new family's origin, summed over the sites, and c's level
                // there: alone, a partial member's founders are its share of
                // the origin's table and the rest of its outsider origin's.
                fill_lone_masses(c);
                const int outsider = clones_[c].outsider;
                origin_by_site_.resize(p.size());
                for (int d = 0; d < static_cast<int>(p.size()); ++d)
                {
                    origin_by_site_[d] =
                        outsider_log_prior(outsider, d) +
                        descent_level_log_sum(lone_member_log_[d], lone_masses_[d],
                                              lone_masses_[outsider]);
                }
                w += origin_log_mass(origin_by_site_);
            }
            else if (params.free_origin)
            {
                // A new family's origin, summed over the sites.
                origin_by_site_.assign(p.size(), 0.0);
                for (std::size_t d = 0; d < p.size(); ++d)
                {
                    for (int l = 0; l < num_loci; ++l)
                    {
                        origin_by_site_[d] += log_p[d][l][clone_founders[c][l]];
                    }
                }
                w += origin_log_mass(origin_by_site_);
            }
            else
            {
                for (int l = 0; l < num_loci; ++l)
                {
                    w += log_p[k][l][clone_founders[c][l]];
                }
            }
            family_options_.push_back(new_family_option);
            if (outcross_active())
            {
                family_option_block_.push_back(no_block_option);
            }
            clone_log_weights_.push_back(static_cast<float>(w));

            const int option = sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
            int g1 = family_options_[option];
            const int join = outcross_active() ? family_option_block_[option] : no_block_option;
            if (join != no_block_option)
            {
                // Into `join`'s block, at a partial level from the prior, which
                // the outcross does not read: uniform over the partial levels;
                // at the block's side.
                clones_[c].descent = sampler.sample_random_int(1, descent_levels());
                int block = clones_[join].outcross;
                if (block == no_outcross)
                {
                    block = free_outcross_id();
                    clones_[join].outcross = block;
                }
                clones_[c].outcross = block;
                if (sides_active())
                {
                    clones_[c].side = clones_[join].side;
                }
            }
            int new_origin = no_population;
            if (join == no_block_option and g1 != new_family_option and sides_active())
            {
                // Its side and level given the family, from their weights there.
                family_descent_terms(c, g1);
                const double alone =
                    descent_active() and outcross_active()
                        ? outcross_join_log_prior(0, count_partial(family_members_[g1]))
                        : 0.0;
                side_level_log_sum(side_terms_, descent_fresh_, alone);
                int level = full_member_descent;
                clones_[c].side =
                    parent_side(draw_side_level(side_terms_, descent_fresh_, alone, level));
                if (descent_active())
                {
                    clones_[c].descent = level;
                }
            }
            else if (join == no_block_option and descent_active())
            {
                // Its level given the family: from the levels' weights there;
                // in a family of its own, with two origins from its origin,
                // drawn first, and the levels' weights there; otherwise, where
                // its founders are its origin's table's at any level, from the
                // prior.
                if (g1 != new_family_option)
                {
                    const double member_log = family_descent_terms(c, g1);
                    const double alone =
                        outcross_active()
                            ? outcross_join_log_prior(0, count_partial(family_members_[g1]))
                            : 0.0;
                    descent_level_weights(member_log, descent_part_, descent_fresh_, alone);
                }
                else if (two_origins())
                {
                    new_origin = draw_origin();
                    descent_level_weights(lone_member_log_[new_origin], lone_masses_[new_origin],
                                          lone_masses_[clones_[c].outsider]);
                }
                else
                {
                    descent_level_weights(0.0, {}, {});
                }
                clones_[c].descent = draw_descent_level();
            }
            // Alone in a new family, its side from the prior for its level,
            // which its founders do not read.
            if (g1 == new_family_option)
            {
                draw_lone_side(c);
            }
            if (params.free_origin)
            {
                clones_[c].population = g1 != new_family_option        ? families_[g1].population
                                        : new_origin != no_population ? new_origin
                                                                      : draw_origin();
            }
            if (g1 == new_family_option)
            {
                // A new family's h from its prior, which its founders, c's
                // alone, do not read.
                g1 = free_family_id();
                draw_likeness(g1);
            }
            join_family(c, g1);
            family_members_[g1].push_back(c);
        }
    }

    for (int l = 0; l < num_loci; ++l)
    {
        calculate_founder_prior(l);
        save_founder_prior(l);
    }
    calculate_clone_hyper_prior();
    prior = calc_new_prior();
}

int Chain::origin_count() const
{
    int res = 0;
    for (auto const &fam : families_)
    {
        res += fam.is_live();
    }
    for (int c = 0; c < static_cast<int>(clones_.size()); ++c)
    {
        res += clones_[c].is_live() and !in_family(c);
    }
    return res;
}

double Chain::origin_log_mass(std::vector<double> const &by_site)
{
    const double log_sites = std::log(static_cast<double>(p.size()));
    origin_weights_.resize(by_site.size());
    for (std::size_t d = 0; d < by_site.size(); ++d)
    {
        origin_weights_[d] = by_site[d] - log_sites;
    }
    return UtilFunctions::logSumExp(origin_weights_.begin(), origin_weights_.end());
}

int Chain::draw_origin()
{
    origin_draw_.assign(origin_weights_.begin(), origin_weights_.end());
    return sampler.sample_categorical_log(origin_draw_, origin_probs_);
}

void Chain::update_clone_origins(int iteration)
{
    if (!params.free_origin)
    {
        return;
    }
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int sites = static_cast<int>(p.size());
    if (params.clone_families)
    {
        collect_family_members();
    }
    origin_by_site_.resize(sites);
    // Each family's origin from its founders' mass, the parents summed out,
    // under each site's table: the founder prior is all an origin enters.
    for (int g = 0; g < static_cast<int>(family_members_.size()) and params.clone_families; ++g)
    {
        auto const &members = family_members_[g];
        if (members.empty())
        {
            continue;
        }
        // With two origins its clones' outsider origins stay put: their
        // prior given each origin, once for each clone outside an outcross
        // and once for each outcross.
        outsider_units_.clear();
        for (const int c : members)
        {
            if (!two_origins())
            {
                break;
            }
            const int s = outcross_of(c);
            if (s == no_outcross or std::none_of(outsider_units_.begin(), outsider_units_.end(),
                                                 [&](int u) { return clones_[u].outcross == s; }))
            {
                outsider_units_.push_back(c);
            }
        }
        for (int d = 0; d < sites; ++d)
        {
            double w = 0.0;
            for (int l = 0; l < num_loci; ++l)
            {
                w += family_locus_log_mass(g, p[d][l], members, -1, l, nullptr);
            }
            for (const int u : outsider_units_)
            {
                w += outsider_log_prior(clones_[u].outsider, d);
            }
            origin_by_site_[d] = w;
        }
        origin_log_mass(origin_by_site_);
        const int d = draw_origin();
        for (const int c : members)
        {
            clones_[c].population = d;
        }
        families_[g].population = d;
    }
    // A clone in no family (families held): its founders from the table.
    for (int c = 0; c < static_cast<int>(clones_.size()); ++c)
    {
        if (!clones_[c].is_live() or in_family(c))
        {
            continue;
        }
        for (int d = 0; d < sites; ++d)
        {
            double w = 0.0;
            for (int l = 0; l < num_loci; ++l)
            {
                w += log_p[d][l][clone_founders[c][l]];
            }
            if (two_origins())
            {
                w += outsider_log_prior(clones_[c].outsider, d);
            }
            origin_by_site_[d] = w;
        }
        origin_log_mass(origin_by_site_);
        clones_[c].population = draw_origin();
    }
    for (int l = 0; l < num_loci; ++l)
    {
        calculate_founder_prior(l);
        save_founder_prior(l);
    }
    // The outsider origins' prior reads the origins.
    if (two_origins())
    {
        calculate_clone_hyper_prior();
    }
    prior = calc_new_prior();
}

std::vector<int> Chain::outsider_units(int *local) const
{
    std::vector<int> units;
    std::vector<char> seen;
    int count = 0;
    for (int c = 0; c < static_cast<int>(clones_.size()); ++c)
    {
        if (!clones_[c].is_live())
        {
            continue;
        }
        const int s = outcross_of(c);
        if (s != no_outcross)
        {
            if (static_cast<int>(seen.size()) <= s)
            {
                seen.resize(s + 1, 0);
            }
            if (seen[s])
            {
                continue;
            }
            seen[s] = 1;
        }
        units.push_back(c);
        count += clones_[c].outsider == clones_[c].population;
    }
    if (local != nullptr)
    {
        *local = count;
    }
    return units;
}

double Chain::outsider_log_prior_sum() const
{
    double res = 0.0;
    for (const int u : outsider_units())
    {
        res += outsider_log_prior(clones_[u].outsider, clones_[u].population);
    }
    const double psi = outsider_local_rate;
    const double a = params.outsider_local_alpha;
    const double b = params.outsider_local_beta;
    return res + (a - 1.0) * std::log(psi) + (b - 1.0) * std::log1p(-psi) +
           std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b);
}

double Chain::draw_outsider(int clone)
{
    if (!two_origins())
    {
        return 0.0;
    }
    const int origin = clones_[clone].population;
    const int sites = static_cast<int>(p.size());
    int outsider = origin;
    if (!(sampler.sample_unif() < outsider_local_rate))
    {
        // Uniform over the other sites.
        outsider = sampler.sample_random_int(0, sites - 2);
        outsider += outsider >= origin;
    }
    clones_[clone].outsider = outsider;
    return outsider_log_prior(outsider, origin);
}

void Chain::update_clone_outsiders(int iteration)
{
    if (!two_origins())
    {
        return;
    }
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int sites = static_cast<int>(p.size());
    if (params.clone_families)
    {
        collect_family_members();
    }
    std::vector<int> units = outsider_units();
    sampler.shuffle_vec(units);
    std::vector<int> unit;
    std::vector<double> weights(sites);
    for (const int c : units)
    {
        // The unit's clones: an outcross's, or the clone alone.
        const int s = outcross_of(c);
        unit.assign(1, c);
        if (s != no_outcross)
        {
            unit.clear();
            for (const int d : family_members_[clones_[c].family])
            {
                if (clones_[d].outcross == s)
                {
                    unit.push_back(d);
                }
            }
        }
        const int origin = clones_[c].population;
        // Only a partial member's or an outcross's founders read it.
        const bool read = in_family(c) and clones_[c].is_partial();
        const int g = read ? clones_[c].family : no_family;
        for (int e = 0; e < sites; ++e)
        {
            weights[e] = outsider_log_prior(e, origin);
            if (!read)
            {
                continue;
            }
            for (const int d : unit)
            {
                clones_[d].outsider = e;
            }
            for (int l = 0; l < num_loci; ++l)
            {
                weights[e] += family_locus_log_mass(g, p[origin][l], family_members_[g], -1,
                                                    l, nullptr);
            }
        }
        origin_draw_.assign(weights.begin(), weights.end());
        const int e = sampler.sample_categorical_log(origin_draw_, origin_probs_);
        for (const int d : unit)
        {
            clones_[d].outsider = e;
        }
    }
    for (int l = 0; l < num_loci; ++l)
    {
        calculate_founder_prior(l);
        save_founder_prior(l);
    }
    calculate_clone_hyper_prior();
    prior = calc_new_prior();
}

void Chain::update_outsider_local_rate(int iteration)
{
    if (!two_origins())
    {
        return;
    }
    int local = 0;
    const int units = static_cast<int>(outsider_units(&local).size());
    outsider_local_rate = sampler.sample_beta(params.outsider_local_alpha + local,
                                              params.outsider_local_beta + units - local,
                                              min_sampled, max_fraction);
    calculate_clone_hyper_prior();
    prior = calc_new_prior();
}

double Chain::likeness_log_prior(double h) const
{
    if (!likeness_points_.empty())
    {
        const auto at = std::find(likeness_points_.begin(), likeness_points_.end(), h);
        return at == likeness_points_.end()
                   ? -std::numeric_limits<double>::infinity()
                   : likeness_point_log_prior_[at - likeness_points_.begin()];
    }
    const double a = params.parent_likeness_alpha;
    const double b = params.parent_likeness_beta;
    return (a - 1.0) * std::log(h) + (b - 1.0) * std::log1p(-h) + std::lgamma(a + b) -
           std::lgamma(a) - std::lgamma(b);
}

double Chain::draw_likeness(int family)
{
    if (!likeness_active())
    {
        return 0.0;
    }
    double h;
    if (!likeness_points_.empty())
    {
        clone_log_weights_.assign(likeness_point_log_prior_.begin(),
                                  likeness_point_log_prior_.end());
        h = likeness_points_[sampler.sample_categorical_log(clone_log_weights_,
                                                            clone_probs_)];
    }
    else
    {
        h = sampler.sample_beta(params.parent_likeness_alpha, params.parent_likeness_beta,
                                min_sampled, max_fraction);
    }
    families_[family].likeness = h;
    return likeness_log_prior(h);
}

void Chain::update_parent_likeness(int iteration)
{
    if (!likeness_active() or !families_active() or likeness_points_.size() == 1)
    {
        return;
    }
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    collect_family_members();
    likeness_alike_.resize(num_loci);
    likeness_apart_.resize(num_loci);
    std::vector<double> weights;
    for (int g = 0; g < static_cast<int>(families_.size()); ++g)
    {
        if (!families_[g].is_live())
        {
            continue;
        }
        // Alone, the founders do not read h: its conditional is its prior.
        if (families_[g].clones == 1)
        {
            draw_likeness(g);
            continue;
        }
        auto const &members = family_members_[g];
        const int k = families_[g].population;
        for (int l = 0; l < num_loci; ++l)
        {
            bool partial = false;
            bool crossed = false;
            bool sided = false;
            fill_family_law_inputs(p[k][l], members, -1, l, partial, crossed, sided);
            family_law().readings(p[k][l], family_founders_,
                                  partial ? &family_shares_ : nullptr,
                                  partial ? &family_fresh_ : nullptr,
                                  crossed ? &family_outcross_ : nullptr,
                                  likeness_alike_[l], likeness_apart_[l],
                                  sided ? &family_sides_ : nullptr);
        }
        if (!likeness_points_.empty())
        {
            // The probes' points: h's exact conditional over them.
            weights.resize(likeness_points_.size());
            for (std::size_t j = 0; j < likeness_points_.size(); ++j)
            {
                const double h = likeness_points_[j];
                double w = likeness_point_log_prior_[j];
                for (int l = 0; l < num_loci; ++l)
                {
                    const double with = std::log(h) + likeness_alike_[l];
                    const double without = std::log1p(-h) + likeness_apart_[l];
                    const double high = std::max(with, without);
                    w += high + std::log(std::exp(with - high) + std::exp(without - high));
                }
                weights[j] = w;
            }
            const double high = *std::max_element(weights.begin(), weights.end());
            clone_log_weights_.clear();
            for (const double w : weights)
            {
                clone_log_weights_.push_back(static_cast<float>(w - high));
            }
            families_[g].likeness = likeness_points_[sampler.sample_categorical_log(
                clone_log_weights_, clone_probs_)];
            continue;
        }
        // Data augmentation: whether the parents are one genome at each
        // locus given h, then h given how many loci they are.
        double h = families_[g].likeness;
        for (int round = 0; round < likeness_rounds; ++round)
        {
            int alike = 0;
            const double log_odds = std::log(h) - std::log1p(-h);
            for (int l = 0; l < num_loci; ++l)
            {
                const double x = log_odds + likeness_alike_[l] - likeness_apart_[l];
                const double chance = x > 0.0 ? 1.0 / (1.0 + std::exp(-x))
                                              : std::exp(x) / (1.0 + std::exp(x));
                alike += sampler.sample_unif() < chance;
            }
            h = sampler.sample_beta(params.parent_likeness_alpha + alike,
                                    params.parent_likeness_beta + num_loci - alike,
                                    min_sampled, max_fraction);
        }
        families_[g].likeness = h;
    }
    for (int l = 0; l < num_loci; ++l)
    {
        calculate_founder_prior(l);
        save_founder_prior(l);
    }
    calculate_clone_hyper_prior();
    prior = calc_new_prior();
}

void Chain::update_group_drift(int iteration)
{
    if (!families_active() or params.group_parents > 0)
    {
        return;
    }
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    // A logit random walk on u = (F - F_min) / (F_max - F_min), which has
    // the Beta prior, with F floored as the populations' drifts are.
    constexpr float min_group_drift = 1e-6f;
    const float drift_min = params.group_drift_min;
    const float drift_range = params.group_drift_max - drift_min;
    const float min_u = std::max(min_sampled, (min_group_drift - drift_min) / drift_range);
    const auto prop_adj = sampler.sample_constrained(
        (urn_law.drift - drift_min) / drift_range, group_drift_var, min_u,
        max_fraction);
    const float prev = urn_law.drift;
    urn_law.drift = drift_min + drift_range * std::get<0>(prop_adj);
    // F enters only the founder prior and its own prior.
    for (int l = 0; l < num_loci; ++l)
    {
        calculate_founder_prior(l);
    }
    calculate_clone_hyper_prior();
    const double new_prior = calc_new_prior();
    const bool reject = mh_reject(accepted_tempered_llik() + new_prior - get_posterior() +
                                  std::get<1>(prop_adj));
    if (reject)
    {
        urn_law.drift = prev;
        calculate_clone_hyper_prior();
    }
    else
    {
        prior = new_prior;
        ++group_drift_accept;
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
    adapt_logit_step(group_drift_var, group_drift_accept, iteration,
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
// prior, a few lgamma calls given the number of clones and families,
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
    for (auto const &fam : families_)
    {
        n += fam.clones;
        families += fam.is_live();
    }
    const double xi = family_joining_rate;
    const double x0 = std::log(xi) - std::log1p(-xi);
    family_joining_rate = std::clamp(
        static_cast<float>(slice_logit(x0,
                                       [this, n, families](double x) {
                                           return family_joining_log_target(x, n, families);
                                       })),
        min_sampled, max_fraction);
    calculate_clone_hyper_prior();
    prior = calc_new_prior();
}

FamilyGroupLayout Chain::family_group_layout(CloneGroup const &group) const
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
    std::vector<int> index(families_.size(), -1);
    layout.family_index.assign(layout.parts.size(), {});
    for (int q = 0; q < num_clones; ++q)
    {
        const int c = group.clones[q];
        const int h = part_of[root(q)];
        const int f = clones_[c].family;
        int idx = -1;
        if (f != no_family and families_[f].clones > 1)
        {
            if (index[f] < 0)
            {
                index[f] = static_cast<int>(layout.families.size());
                layout.families.emplace_back();
                layout.family_ids.push_back(f);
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
    out.parts.resize(num_parts);
    out.fits = true;
    for (int h = 0; h < num_parts; ++h)
    {
        group_locus_classes(layout.parts[h], locus, out.parts[h]);
        out.fits = out.fits and
                   out.parts[h].configurations <= max_group_founder_classes;
    }
    family_law().family_group_classes(layout, locus,
                                      genotyping_data.num_alleles[locus], out);
    out.fits = out.fits and out.configurations <= max_group_founder_classes;
}

void Chain::score_family_group(FamilyGroupLayout const &layout, int locus, int k,
                               FamilyGroupClasses const &classes,
                               FamilyGroupScore &out, bool carriers_scored)
{
    if (!carriers_scored)
    {
        score_family_group_carriers(layout, locus, k, classes, out);
    }
    family_law().score_family_group(layout, locus, p[k][locus], classes, out);
}

void Chain::score_family_group_carriers(FamilyGroupLayout const &layout, int locus,
                                        int k, FamilyGroupClasses const &classes,
                                        FamilyGroupScore &out)
{
    const auto &table = p[k][locus];
    const auto &log_table = log_p[k][locus];
    const int num_parts = static_cast<int>(layout.parts.size());
    const auto class_log_mass = [&log_table](std::vector<int> const &alleles,
                                             std::vector<int> const &rest,
                                             std::vector<double> &res) {
        res.clear();
        for (const int a : alleles)
        {
            res.push_back(log_table[a]);
        }
        if (!rest.empty())
        {
            double mx = -std::numeric_limits<double>::infinity();
            for (const int a : rest)
            {
                mx = std::max(mx, log_table[a]);
            }
            double sum = 0.0;
            for (const int a : rest)
            {
                sum += std::exp(log_table[a] - mx);
            }
            res.push_back(mx + std::log(sum));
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
        auto const &held = family_group_held_[h];
        carrier_class_terms(part.samples, held, cl, locus, table);
        out.tx[h].assign(cl.configurations, 0.0);
        auto &clone_class = group_digit_;
        clone_class.assign(num_clones, 0);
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
            out.tx[h][t] = tx_temp() * tx;
        }
    }
}

void Chain::urn_population_log_weights(
    CloneGroup const &group, FamilyGroupLayout const &layout, std::vector<double> &out,
    std::vector<std::vector<int>> const *founders_before)
{
    const int num_populations = params.num_populations;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int num_samples = static_cast<int>(group.samples.size());
    // Each carrier's transmission term at each locus under each population,
    // [(k * carriers + s) * loci + l], kept from the call without
    // `founders_before`; the call with it rescores a term only where one of
    // the carrier's clones has a new founder.
    auto &terms = group_carrier_tx_;
    auto &changed = group_carrier_changed_;
    if (founders_before == nullptr)
    {
        terms.resize(static_cast<std::size_t>(num_populations) * num_samples * num_loci);
    }
    else
    {
        changed.assign(static_cast<std::size_t>(num_samples) * num_loci, 0);
        for (int s = 0; s < num_samples; ++s)
        {
            for (std::size_t q = 0; q < group.clones.size(); ++q)
            {
                if (!carries(group.samples[s], group.clones[q]))
                {
                    continue;
                }
                auto const &now = clone_founders[group.clones[q]];
                auto const &before = (*founders_before)[q];
                for (int l = 0; l < num_loci; ++l)
                {
                    changed[s * num_loci + l] |= now[l] != before[l];
                }
            }
        }
    }
    out.assign(num_populations, 0.0);
    for (int k = 0; k < num_populations; ++k)
    {
        double w = 0.0;
        for (int s = 0; s < num_samples; ++s)
        {
            const int i = group.samples[s];
            float *const kept =
                terms.data() + (static_cast<std::size_t>(k) * num_samples + s) * num_loci;
            // The carrier's transmission_llik under p[k].
            float tx = 0.0f;
            for (int l = 0; l < num_loci; ++l)
            {
                if (genotyping_data.is_missing(l, i))
                {
                    continue;
                }
                if (founders_before == nullptr)
                {
                    kept[l] = sample_transmission(i, l, p[k][l], &log_p[k][l]);
                    tx += kept[l];
                }
                else
                {
                    tx += changed[s * num_loci + l]
                              ? sample_transmission(i, l, p[k][l], &log_p[k][l])
                              : kept[l];
                }
            }
            w += log_pi[k] + label_log_prior(i, k) + sample_temp(i) * tx;
        }
        for (int l = 0; l < num_loci; ++l)
        {
            for (auto const &members : layout.families)
            {
                family_locus_founders(members, l);
                w += urn_law.collapsed_log_mass(p[k][l], family_founders_,
                                                nullptr, &log_p[k][l]);
            }
            for (std::size_t h = 0; h < layout.parts.size(); ++h)
            {
                for (std::size_t r = 0; r < layout.parts[h].clones.size(); ++r)
                {
                    if (layout.family_index[h][r] < 0)
                    {
                        const int c = layout.parts[h].clones[r];
                        w += log_p[k][l][clone_founders[c][l]];
                    }
                }
            }
        }
        out[k] = w;
    }
    const double log_total = UtilFunctions::logSumExp(out.begin(), out.end());
    for (double &w : out)
    {
        w -= log_total;
    }
}

double Chain::urn_group_log_mass(CloneGroup const &group, FamilyGroupLayout const &layout,
                                 std::vector<FamilyGroupClasses> const &classes, int k,
                                 std::vector<FamilyGroupScore> &scores,
                                 bool carriers_scored)
{
    double res = 0.0;
    for (const int i : group.samples)
    {
        res += log_pi[k] + label_log_prior(i, k);
    }
    for (std::size_t l = 0; l < classes.size(); ++l)
    {
        score_family_group(layout, static_cast<int>(l), k, classes[l], scores[l],
                           carriers_scored);
        res += scores[l].total;
    }
    return res;
}

int Chain::move_urn_family_group(CloneGroup const &group, std::vector<float> &probs)
{
    const int num_populations = params.num_populations;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const FamilyGroupLayout layout = family_group_layout(group);
    auto &classes = family_group_classes_;
    classes.resize(num_loci);
    bool fits = true;
    for (int l = 0; l < num_loci; ++l)
    {
        family_group_classes(layout, l, classes[l]);
        if (!classes[l].fits)
        {
            fits = false;
            break;
        }
    }
    if (!fits)
    {
        if (!params.marginalize_latents)
        {
            return -1;
        }
        // Under EGF marginalization every allele forms its own class, so
        // multi-clone groups at polymorphic loci exceed the collapsed-founder
        // cap. Draw the group's population from its exact Gibbs conditional
        // holding current founders fixed (with urn group tables summed out);
        // the cap depends only on clone counts and allele counts.
        ++clone_group_capped;
        std::vector<double> rho;
        urn_population_log_weights(group, layout, rho);
        for (int j = 0; j < num_populations; ++j)
        {
            z_log_weights_[j] = static_cast<float>(rho[j]);
        }
        return sampler.sample_categorical_log(z_log_weights_, probs);
    }
    // Each part's carriers' clones as positions in the part.
    family_group_held_.resize(layout.parts.size());
    for (std::size_t h = 0; h < layout.parts.size(); ++h)
    {
        held_positions(layout.parts[h], family_group_held_[h]);
    }
    const int k = clones_[group.clones[0]].population;
    auto &scores = family_group_scores_;
    scores.resize(num_loci);
    const double log_mass_from =
        urn_group_log_mass(group, layout, classes, k, scores, false);

    // The population, proposed from its conditional given the founders.
    std::vector<double> rho_from;
    urn_population_log_weights(group, layout, rho_from);
    for (int j = 0; j < num_populations; ++j)
    {
        z_log_weights_[j] = static_cast<float>(rho_from[j]);
    }
    const int j = sampler.sample_categorical_log(z_log_weights_, probs);

    // The families' group tables under it, given the founders.
    const int num_families = static_cast<int>(layout.families.size());
    std::vector<std::vector<std::vector<double>>> tables_from(num_families);
    double log_forward = 0.0;
    for (int f = 0; f < num_families; ++f)
    {
        auto &tables = urn_law.log_tables[layout.family_ids[f]];
        tables_from[f] = tables;
        for (int l = 0; l < num_loci; ++l)
        {
            family_locus_founders(layout.families[f], l);
            log_forward +=
                urn_law.draw_table(sampler, p[j][l], family_founders_, tables[l]);
        }
    }

    // The founders under it, given the tables.
    std::vector<std::vector<int>> founders_from;
    for (const int c : group.clones)
    {
        founders_from.push_back(clone_founders[c]);
    }
    // In the same population the carriers' terms stand, and only the new
    // group tables are scored.
    const double log_mass_to =
        urn_group_log_mass(group, layout, classes, j, scores, j == k);
    for (int l = 0; l < num_loci; ++l)
    {
        family_law().draw_family_group(layout, l, p[j][l], classes[l], scores[l],
                                       sampler, clone_founders);
    }

    // The reverse: the population from its conditional given the new
    // founders, the old tables from theirs under it.
    std::vector<double> rho_to;
    urn_population_log_weights(group, layout, rho_to, &founders_from);
    double log_reverse = 0.0;
    for (int f = 0; f < num_families; ++f)
    {
        for (int l = 0; l < num_loci; ++l)
        {
            family_locus_founders(layout.families[f], l);
            log_reverse +=
                urn_law.table_log_density(p[k][l], family_founders_, tables_from[f][l]);
        }
    }

    const double log_ratio = log_mass_to - log_mass_from + log_reverse - log_forward +
                             rho_to[k] - rho_from[j];
    const bool reject = mh_reject(log_ratio);
    if (reject)
    {
        for (int f = 0; f < num_families; ++f)
        {
            urn_law.log_tables[layout.family_ids[f]] = std::move(tables_from[f]);
        }
        for (std::size_t q = 0; q < group.clones.size(); ++q)
        {
            clone_founders[group.clones[q]] = founders_from[q];
        }
    }
    auto const &rho = reject ? rho_from : rho_to;
    probs.resize(num_populations);
    for (int q = 0; q < num_populations; ++q)
    {
        probs[q] = static_cast<float>(std::exp(rho[q]));
    }
    return reject ? k : j;
}
