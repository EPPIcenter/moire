#pragma once

#include "clone_groups.h"
#include "sampler.h"

#include <vector>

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
    /// partial member whatever the chain draws them from. A single
    /// founder is the table's draw at any share: a share matters only
    /// among two or more. The predictive is of one more founder at
    /// 1 - mismatch, its other alleles from `table`, over the founders'
    /// mass as the parents' sum has it (for one founder with a share and
    /// another fresh mass, share * table + (1 - share) * fresh, not the
    /// table's: Chain::lone_partial_log_ratio); parent_part() and
    /// share_predictive() give another's.
    ///
    /// `outcross`, if given, holds each founder's outcross id under the
    /// parents (0 for none): founders of one positive id form an outcross,
    /// partial members that are siblings of one another, the offspring of
    /// a recombinant of the parents and one outsider. At a locus they share
    /// the outsider's allele X, a draw from their background q, and the
    /// parent u on the group's side, one of the parents chosen uniformly,
    /// and each is u's allele or X's, chosen uniformly, or at rate
    /// `mismatch` a fresh draw from q:
    ///   g(x | u, X) = (1 - mismatch) (1(u = x) + 1(X = x)) / 2 + mismatch q(x),
    /// so the outcross's factor given the parents is the mean over u of
    ///   G(u) = sum_X q(X) prod_(c in outcross) g(x_c | u, X).
    /// A founder's share is not used in an outcross: with the parents its
    /// share is (1 - mismatch) / 2, and an outcross of one founder is a
    /// partial member at that share. q enters only as `fresh` (the table's
    /// if not given), so every founder of one outcross must have its fresh
    /// mass from the same q; X other than the alleles the outcross shows
    /// takes the rest of q's mass. With every id 0 the law is as without.
    double collapsed_log_mass(std::vector<float> const &table,
                              std::vector<int> const &founders,
                              std::vector<double> *predictive,
                              std::vector<double> const *shares = nullptr,
                              std::vector<double> const *fresh = nullptr,
                              std::vector<int> const *outcross = nullptr) const;
    /// Whether `outcross` puts any founder in an outcross.
    static bool any_outcross(std::vector<int> const *outcross);
    /// collapsed_log_mass under the parents with everything summed but the
    /// fresh masses of the founders marked in `open`: the sum is then
    ///   sum_t weight[t] prod_(i single) (carry[i][t] + rest[i] fresh_i)
    ///                   prod_(s outcross) (1 / M) sum_(r) G_s(P_r(t))
    /// over the parents' tuples t, which open_fresh_log_mass takes for any
    /// fresh masses of the open founders (in their order among the
    /// founders). For a table move that changes only where partial members
    /// draw their other alleles from: the tuples' weights, with their
    /// logs, are taken once. Every founder of an outcross (`outcross` as
    /// collapsed_log_mass takes it) must be open: its G reads q only
    /// through the fresh masses of the alleles the outcross shows and
    /// their rest, so it is refilled from them over its classes (each
    /// allele it shows, and "none" for every other parent's allele)
    /// without a log.
    struct OpenCross
    {
        std::vector<int> founder{};  // open index of each of its founders
        std::vector<int> allele{};   // each founder's class among those shown
        std::vector<int> shown{};    // open index of the first founder of each
        // [tuple * M + m]: the class of parent m's allele, shown.size()
        // for one the outcross doesn't show.
        std::vector<int> parent{};
        // G by class, scratch for open_fresh_log_mass.
        mutable std::vector<double> given{};
    };
    struct OpenFresh
    {
        std::vector<double> weight{};  // [tuple], relative to exp(peak)
        std::vector<double> carry{};   // [single * tuples + tuple]
        std::vector<double> rest{};    // [single], 1 - its share
        std::vector<int> single{};     // [single]: its open index
        std::vector<OpenCross> crosses{};
        int parents{0};
        double mismatch{0.0};
        double peak{0.0};
    };
    void open_fresh(std::vector<float> const &table, std::vector<int> const &founders,
                    std::vector<double> const &shares, std::vector<double> const &fresh,
                    std::vector<char> const &open, OpenFresh &out,
                    std::vector<int> const *outcross = nullptr) const;
    static double open_fresh_log_mass(OpenFresh const &sum,
                                      std::vector<double> const &fresh);
    /// An outcross's G by class into `cross.given`, from the open
    /// founders' fresh masses `fresh`, as outcross_terms takes it.
    static void fill_open_cross(OpenCross const &cross, double mismatch,
                                std::vector<double> const &fresh);
    /// The sum over the parents' tuples the last parents' mass took, in
    /// logs: for one founder too, where the mass returned is the table's.
    double last_parents_log_mass() const { return last_parents_log_mass_; }
    /// log of the founders' mass at a locus were the family's parents one
    /// genome (identical by descent: one draw from the table), each
    /// founder that genome's allele at its share or a fresh draw (shares
    /// and fresh masses as collapsed_log_mass takes them). Against
    /// collapsed_log_mass, whose parents are separate draws, this says
    /// over many loci how alike a family's parents are: an inbred
    /// lineage's are one genome at most loci, a sibship of unrelated
    /// parents' at none. An outcross (`outcross` as collapsed_log_mass
    /// takes it) has the factor G(P) given that genome's allele P.
    double one_parent_log_mass(std::vector<float> const &table,
                               std::vector<int> const &founders,
                               std::vector<double> const &shares,
                               std::vector<double> const &fresh,
                               std::vector<int> const *outcross = nullptr) const;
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
                      std::vector<double> &log_table) const;
    /// log density of the group table `log_table` under Dirichlet(theta
    /// table + counts of `founders`).
    double table_log_density(std::vector<float> const &table,
                             std::vector<int> const &founders,
                             std::vector<double> const &log_table) const;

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
                          std::vector<int> const *outcross = nullptr);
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
                                 std::vector<double> const &rows_b) const;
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
                           std::vector<std::vector<int>> &clone_founders);

   private:
    /// collapsed_log_mass under the parents: the sum over the parents'
    /// alleles, each one of the alleles `founders` show or "other", of the
    /// parents' table mass times each founder's chance given them.
    double parents_log_mass(std::vector<float> const &table,
                            std::vector<int> const &founders,
                            std::vector<double> *predictive,
                            std::vector<double> const *shares,
                            std::vector<double> const *fresh,
                            std::vector<int> const *outcross) const;
    /// The outcrosses of `outcross` over the founders' classes in shown_of_
    /// (k alleles shown, then "other"): each founder's outcross, or -1,
    /// into outcross_index_, and each outcross's G at a parent's allele of
    /// class j into outcross_given_[s * (k + 1) + j], q(x) being `fresh` or
    /// else shown_p_. Returns the number of outcrosses.
    int outcross_terms(std::vector<int> const &outcross, int k,
                       std::vector<double> const *fresh) const;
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
    std::vector<double> part_weights_{};
    std::vector<float> draw_weights_{};
    std::vector<float> draw_probs_{};
};
