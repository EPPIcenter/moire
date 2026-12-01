#pragma once

#include "clone_groups.h"
#include "sampler.h"

#include <array>
#include <vector>

/// The predictives of one more founder at sides 1 and 2 (a parent's own
/// allele), beside the predictive at side * (UrnFounderLaw).
using SidePredictives = std::array<std::vector<double>, 2>;

/// A family group's structure for the group-label move: its clone groups
/// (parts), and for each part's clones the index of their family in
/// `families` if it has two or more clones, else -1. A family of one clone
/// gives its founder its table prior, so only the others need a group
/// table. `family_ids` holds each family's id.
struct FamilyGroupLayout
{
    std::vector<CloneGroup> parts;
    std::vector<std::vector<int>> family_index;  // [part][clone in part]
    std::vector<std::vector<int>> families;      // clone ids
    std::vector<int> family_ids;
};

/// A family group's classes at one locus: each part's clone classes, and
/// each family's classes of what the founder law sums over (one per family,
/// the group table being held). `configurations` is the joint family
/// classes (saturating past the cap); `fits` whether the move can sum them.
struct FamilyGroupClasses
{
    std::vector<GroupLocusClasses> parts;
    std::vector<std::vector<int>> alleles;  // [family]
    std::vector<std::vector<int>> rest;     // [family]
    std::vector<int> radix;
    int configurations{1};
    bool fits{true};
};

/// A family group's founders at one locus under one population's table:
/// each part's tempered transmission terms per joint clone class (`tx`)
/// and each clone's class masses (`log_mass`), which the chain fills; then
/// the log weight of each joint family class (`by_family_class`), whose
/// log sum is `total`, which the founder law fills.
struct FamilyGroupScore
{
    std::vector<std::vector<double>> tx;                     // [part][t]
    std::vector<std::vector<std::vector<double>>> log_mass;  // [part][clone][class]
    std::vector<std::vector<double>> family_log_mass;        // [family][class]
    std::vector<double> by_family_class;
    double total{0.0};
};

/// The founder law of related groups (ADR-0016; the code calls a related
/// group a family): a family has a group table q at each locus, a draw from
/// Dirichlet(theta p) over its population's table p with theta = (1 - F) / F
/// at the group drift F, and its clones' founders are draws from q. With q
/// summed out a family's founders at a locus are a Polya urn, the
/// Dirichlet-multinomial
///   Gamma(theta) / Gamma(theta + n) prod_a Gamma(theta p_a + n_a) / Gamma(theta p_a),
/// for n founders of which n_a are allele a, and a further founder has the
/// predictive (theta p_a + n_a) / (theta + n); for a clone alone that is
/// p_(F_c), ADR-0014's founder prior, and a family of one has no group
/// table. Every place the family layer scores founders goes through it: a
/// family's founder prior at a locus and the predictive of one more
/// clone's founder (the founder prior, the family Gibbs step, the founders'
/// Gibbs step, the clone split-merge's placement and the population
/// split-merge's units), the clone split-merge's two pieces taken as one
/// family, and the group-label move's sum over a family group's founders.
///
/// Every move but the group-label move sums the group tables out. That move
/// holds them: the chain draws them from their exact conditional,
/// Dirichlet(theta p + counts), takes its Metropolis-Hastings steps given
/// them, and stops holding them after it. Holding them across the update
/// of p freezes it: where p_a is near zero so is q_a, and log Dirichlet(q |
/// theta p) then pins p_a.
///
/// In the group-label move, given its families' group tables a family
/// group's founders factorise over its parts, with one class per family: a
/// clone's factor is its class's mass under its family's group table.
///
/// With `parents` set to M (2 or 3) the law is instead ADR-0017's kin as a
/// few parents: a family has M parent genomes, drawn from the table, and
/// each clone's founder at a locus is one parent's allele, chosen
/// uniformly, or at rate `mismatch` a fresh draw from the table. The
/// parents are summed out (parents_log_mass); F, the group tables and the
/// group-label move, which holds them, are not used, so the chain allows
/// parents only where that move never runs (K = 1 or known sites). Two
/// founders of a family are then jointly p_x ((1 - r) p_y + r 1(x = y)),
/// r = (1 - mismatch)^2 / M, the urn's pair at theta = 1 / r - 1, which
/// theta() returns.
class UrnFounderLaw
{
   public:
    /// F, which the chain's Metropolis step moves.
    float drift{0.5f};
    /// The number of parents M, or 0 for the urn.
    int parents{0};
    /// The parents' founder mismatch rate.
    double mismatch{0.0};
    /// Whether the group tables are state.
    bool held{false};
    /// log q, [family][locus][allele], for each family of two or more
    /// clones while held; empty otherwise.
    std::vector<std::vector<std::vector<double>>> log_tables{};

    double theta() const
    {
        if (parents > 0)
        {
            const double r = (1.0 - mismatch) * (1.0 - mismatch) / parents;
            return 1.0 / r - 1.0;
        }
        return (1.0 - drift) / drift;
    }
    /// log of the Dirichlet-multinomial of `founders` under `table`, and if
    /// `predictive` is given the urn's predictive of one more founder.
    /// Under the parents, `shares` if given holds each founder's descent
    /// share (ADR-0017, step 6): its chance of being a parent's allele,
    /// 1 - mismatch for every founder otherwise. `fresh`, given with it,
    /// holds the mass of each founder's allele where its other alleles are
    /// drawn from: `table`'s for a member, as without shares, and for a
    /// partial member its outsider origin's table (parent law, second
    /// version). A single founder's mass is share * table + (1 - share) *
    /// fresh, the parents summed out, so a clone's law is the same alone
    /// as summed out of a larger group; a member's is the table's. The
    /// predictive is of one more founder at 1 - mismatch, its other
    /// alleles from `table`, over the founders' mass as the parents' sum
    /// has it; parent_part() and share_predictive() give another's.
    ///
    /// `outcross`, if given, holds each founder's outcross id under the
    /// parents (0 for none): founders of one positive id form an outcross,
    /// partial members that are siblings of one another, the offspring of
    /// a recombinant of the parents and one outsider. At a locus they share
    /// the outsider's allele X, a draw from their background q, and the
    /// parent u on the group's side, one of the parents chosen uniformly,
    /// and each is u's allele or X's, chosen uniformly, or at rate
    /// `mismatch` a draw from the two origins' tables equally, p the
    /// group's and q the outsider's:
    ///   g(x | u, X) = (1 - mismatch) (1(u = x) + 1(X = x)) / 2
    ///                 + mismatch (p(x) + q(x)) / 2,
    /// so that one clone of an outcross weighs the two origins a half
    /// each, and the outcross's factor given the parents is the mean over u
    /// of G(u) = sum_X q(X) prod_(c in outcross) g(x_c | u, X).
    /// A founder's share is not used in an outcross. q enters only as
    /// `fresh` (the table's if not given), so every founder of one
    /// outcross must have its fresh mass from the same q; X other than
    /// the alleles the outcross shows takes the rest of q's mass. With
    /// every id 0 the law is as without.
    ///
    /// `likeness`, with two parents, is the group's parent likeness h: at a
    /// locus its parents are one genome (one_parent_log_mass) with chance
    /// h and separate draws otherwise, so the founders' mass is
    /// h alike + (1 - h) apart, and the predictive of one more founder each
    /// reading's, weighted by its posterior chance given the founders. A
    /// single founder's mass is the same under both, so it does not read h.
    /// At 0, and with three parents or the urn, the parents are separate.
    ///
    /// `sides`, with two parents, holds each founder's side (parent law,
    /// second version, (b)): 0 (*) for a parent chosen afresh at each
    /// locus, as above, or m in {1, 2} for parent m at every locus. A
    /// member at side m is parent m, (1 - mismatch) 1(P_m = x) + mismatch
    /// table(x); a partial member at side m an offspring of parent m and an
    /// outsider, share 1(P_m = x) + (1 - share) fresh(x); an outcross's
    /// founders, which share their block's side, take G(P_m) in place of
    /// the mean over the parents. Where the parents are one genome the
    /// sides do not enter. Not given, every side is *. With
    /// `side_predictives` given beside `predictive`, it holds the
    /// predictives of one more founder at sides 1 and 2; the predictive at
    /// * is their mean.
    double collapsed_log_mass(std::vector<float> const &table,
                              std::vector<int> const &founders,
                              std::vector<double> *predictive,
                              std::vector<double> const *shares = nullptr,
                              std::vector<double> const *fresh = nullptr,
                              std::vector<int> const *outcross = nullptr,
                              double likeness = 0.0,
                              std::vector<int> const *sides = nullptr,
                              SidePredictives *side_predictives = nullptr,
                              std::vector<double> const *log_table = nullptr) const;
    /// Double-precision collapsed_log_mass and reverse-mode gradient with
    /// respect to `table` (accumulated into `grad_table`, sized to
    /// `table.size()`) and optionally `fresh` (accumulated into `*grad_fresh`,
    /// sized to `founders.size()`, when both `fresh` and `grad_fresh` are
    /// non-null).
    double collapsed_log_mass_and_grad(
        std::vector<double> const &table, std::vector<int> const &founders,
        std::vector<double> &grad_table,
        std::vector<double> const *shares = nullptr,
        std::vector<double> const *fresh = nullptr,
        std::vector<double> *grad_fresh = nullptr,
        std::vector<int> const *outcross = nullptr, double likeness = 0.0,
        std::vector<int> const *sides = nullptr) const;
    /// Whether `sides` puts any founder at a side other than *.
    static bool any_side(std::vector<int> const *sides);
    /// Whether `outcross` puts any founder in an outcross.
    static bool any_outcross(std::vector<int> const *outcross);
    /// log of the founders' mass at a locus were the family's two parents
    /// one genome P (identical by descent: one draw from the table), each
    /// founder P's allele at its share or a fresh draw (shares and fresh
    /// masses as collapsed_log_mass takes them, a member's when not given).
    /// An outcross (`outcross` as collapsed_log_mass takes it) has the
    /// factor G(P). If `predictive` is given, the predictive of one more
    /// founder at 1 - mismatch, its other alleles from `table`.
    /// The sides do not enter it: every parent is P.
    double one_parent_log_mass(std::vector<float> const &table,
                               std::vector<int> const &founders,
                               std::vector<double> const *shares,
                               std::vector<double> const *fresh,
                               std::vector<int> const *outcross = nullptr,
                               std::vector<double> *predictive = nullptr,
                               std::vector<double> const *log_table = nullptr) const;
    /// The founders' log mass at a locus under the two readings of two
    /// parents, one genome (`alike`) and separate draws (`apart`, with the
    /// founders' `sides`), each summed over the parents for one founder
    /// too: a group's parent likeness h weighs them as alike h + apart
    /// (1 - h).
    void readings(std::vector<float> const &table, std::vector<int> const &founders,
                  std::vector<double> const *shares, std::vector<double> const *fresh,
                  std::vector<int> const *outcross, double &alike, double &apart,
                  std::vector<int> const *sides = nullptr,
                  std::vector<double> const *log_table = nullptr) const;
    /// The parents' part of the predictive `predictive` (of a founder at
    /// 1 - mismatch) of an allele whose normalised table mass is `pa`: the
    /// chance that a parent's allele, chosen uniformly, is it.
    double parent_part(double predictive, double pa) const
    {
        return std::max(0.0, (predictive - mismatch * pa) / (1.0 - mismatch));
    }
    /// The predictive of that allele for a founder of descent share
    /// `share` whose other alleles have mass `fresh` there.
    double share_predictive(double predictive, double pa, double share,
                            double fresh) const
    {
        return share * parent_part(predictive, pa) + (1.0 - share) * fresh;
    }
    /// Draw a group table, in logs, into `log_table` from Dirichlet(theta
    /// table + counts of `founders`); returns its log density.
    double draw_table(Sampler &sampler, std::vector<float> const &table,
                      std::vector<int> const &founders,
                      std::vector<double> &log_table,
                      std::vector<double> const *log_p_table = nullptr) const;
    /// log density of the group table `log_table` under Dirichlet(theta
    /// table + counts of `founders`).
    double table_log_density(std::vector<float> const &table,
                             std::vector<int> const &founders,
                             std::vector<double> const &log_table,
                             std::vector<double> const *log_p_table = nullptr) const;

    /// log of the joint prior of `founders`, the founders at `locus` of
    /// clones of `family` (all or all but one), under `table`: while held,
    /// log Dirichlet(q | theta table) + sum_c log q(F_c) for a family with a
    /// group table; otherwise collapsed_log_mass. If `predictive` is given,
    /// fills it with the founder distribution of one more clone of the
    /// family.
    double locus_log_mass(int family, int locus, std::vector<float> const &table,
                          std::vector<int> const &founders,
                          std::vector<double> *predictive,
                          std::vector<double> const *shares = nullptr,
                          std::vector<double> const *fresh = nullptr,
                          std::vector<int> const *outcross = nullptr,
                          double likeness = 0.0,
                          std::vector<int> const *sides = nullptr,
                          SidePredictives *side_predictives = nullptr,
                          std::vector<double> const *log_table = nullptr);
    /// log of the founder mass at a locus of two clones whose carriers'
    /// summed tempered rows are `rows_a` and `rows_b`, taken as one new
    /// family under `table`, its founders summed out. The clone
    /// split-merge's carrier allocation: without the family the pieces'
    /// founders would score apart, and a piece of one carrier, whose
    /// founder its several alleles leave uncertain, would lose every
    /// carrier to the other, so a clone would almost never be split into
    /// near-identical pieces and pieces would almost never merge.
    double pieces_locus_log_mass(std::vector<float> const &table,
                                 std::vector<double> const &rows_a,
                                 std::vector<double> const &rows_b,
                                 std::vector<double> const *log_table = nullptr) const;
    /// The families' classes at `locus` of a family group whose parts'
    /// classes are in `out.parts`: one per family.
    void family_group_classes(FamilyGroupLayout const &layout, int locus,
                              int num_alleles,
                              FamilyGroupClasses &out) const;
    /// The log weight of a family group at `locus` under `table`, given the
    /// parts' terms in `out` and the held group tables.
    void score_family_group(FamilyGroupLayout const &layout, int locus,
                            std::vector<float> const &table,
                            FamilyGroupClasses const &classes,
                            FamilyGroupScore &out);
    /// Draw a family group's founders at `locus` into `clone_founders`
    /// from their conditional under `table` and the held group tables.
    void draw_family_group(FamilyGroupLayout const &layout, int locus,
                           std::vector<float> const &table,
                           FamilyGroupClasses const &classes,
                           FamilyGroupScore const &score, Sampler &sampler,
                           std::vector<std::vector<int>> &clone_founders,
                           std::vector<double> const *log_table = nullptr);

   private:
    /// collapsed_log_mass under the parents: the sum over the parents'
    /// alleles, each one of the alleles `founders` show or "other", of the
    /// parents' table mass times each founder's chance given them.
    double parents_log_mass(std::vector<float> const &table,
                            std::vector<int> const &founders,
                            std::vector<double> *predictive,
                            std::vector<double> const *shares,
                            std::vector<double> const *fresh,
                            std::vector<int> const *outcross,
                            std::vector<int> const *sides = nullptr,
                            SidePredictives *side_predictives = nullptr,
                            std::vector<double> const *log_table = nullptr) const;
    /// collapsed_log_mass with two parents at parent likeness `likeness`.
    double mixed_log_mass(std::vector<float> const &table,
                          std::vector<int> const &founders,
                          std::vector<double> *predictive,
                          std::vector<double> const *shares,
                          std::vector<double> const *fresh,
                          std::vector<int> const *outcross, double likeness,
                          std::vector<int> const *sides,
                          SidePredictives *side_predictives,
                          std::vector<double> const *log_table = nullptr) const;
    /// The outcrosses of `outcross` over the founders' classes in shown_of_
    /// (k alleles shown, then "other"): each founder's outcross, or -1,
    /// into outcross_index_, and each outcross's G at a parent's allele of
    /// class j into outcross_given_[s * (k + 1) + j], q(x) being `fresh` or
    /// else shown_p_. Returns the number of outcrosses.
    int outcross_terms(std::vector<int> const &outcross, int k,
                       std::vector<double> const *fresh) const;
    /// Reverse-mode gradient helpers matching parents_log_mass,
    /// one_parent_log_mass and outcross_terms in double precision.
    double parents_log_mass_and_grad(
        std::vector<double> const &table, std::vector<int> const &founders,
        std::vector<double> &grad_table, std::vector<double> const *shares,
        std::vector<double> const *fresh, std::vector<double> *grad_fresh,
        std::vector<int> const *outcross, std::vector<int> const *sides,
        double weight = 1.0) const;
    double one_parent_log_mass_and_grad(
        std::vector<double> const &table, std::vector<int> const &founders,
        std::vector<double> &grad_table, std::vector<double> const *shares,
        std::vector<double> const *fresh, std::vector<double> *grad_fresh,
        std::vector<int> const *outcross, double weight = 1.0) const;
    void outcross_terms_backward(std::vector<int> const &outcross, int k,
                                 int num_crosses,
                                 std::vector<double> const *fresh,
                                 std::vector<double> const &d_outcross_given,
                                 std::vector<double> &d_shown_p,
                                 std::vector<double> *grad_fresh,
                                 double weight) const;
    /// The class of parent m (0-based) in parents_log_mass's tuple t over
    /// k shown alleles and "other".
    static int parent_class(int t, int m, int k)
    {
        for (int q = 0; q < m; ++q)
        {
            t /= k + 1;
        }
        return t % (k + 1);
    }
    /// The Dirichlet shape theta table + counts of `founders`.
    void table_shape(std::vector<float> const &table, std::vector<int> const &founders,
                     std::vector<double> &shape) const;
    /// Log weights into draw_weights_ less their largest, so that a group
    /// table's log masses, which can run to thousands, keep their
    /// differences in float.
    void draw_relative(std::vector<double> const &log_weights);
    mutable std::vector<double> shape_{};
    mutable std::vector<int> shown_{};
    mutable std::vector<int> shown_counts_{};
    mutable std::vector<int> shown_of_{};
    mutable double last_parents_log_mass_{0.0};
    mutable std::vector<int> member_counts_{};
    mutable std::vector<int> partial_{};
    mutable std::vector<double> shown_p_{};
    mutable std::vector<double> log_shown_p_{};
    mutable std::vector<double> log_given_{};
    mutable std::vector<double> tuple_log_{};
    mutable std::vector<int> tuple_{};
    mutable std::vector<int> counts_{};
    mutable std::vector<int> outcross_ids_{};
    mutable std::vector<int> outcross_index_{};
    mutable std::vector<double> outcross_given_{};
    mutable std::vector<int> outcross_shown_{};
    mutable std::vector<double> outcross_shown_q_{};
    mutable std::vector<double> alike_predictive_{};
    mutable std::vector<double> apart_predictive_{};
    mutable SidePredictives apart_side_predictives_{};
    // Per founder outside an outcross whose factor is taken alone: a
    // partial member, or a member at a side; and each outcross's side.
    mutable std::vector<int> outcross_side_{};
    mutable std::vector<double> carry_{};
    std::vector<double> part_weights_{};
    std::vector<float> draw_weights_{};
    std::vector<float> draw_probs_{};
};
