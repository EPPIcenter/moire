#pragma once

#include "clone_groups.h"
#include "sampler.h"

#include <vector>

/// A family group's structure for the group-label move: its clone groups
/// (parts), and for each part's clones the index of their family in
/// `families` if it has two or more clones, else -1. A family of one clone
/// gives its founder its table prior, so only the others' family founders
/// need summing. `family_ids` holds each family's id.
struct FamilyGroupLayout
{
    std::vector<CloneGroup> parts;
    std::vector<std::vector<int>> family_index;  // [part][clone in part]
    std::vector<std::vector<int>> families;      // clone ids
    std::vector<int> family_ids;
};

/// A family group's classes at one locus: each part's clone classes, and
/// each family's classes of what the founder law sums over (under the
/// star, its family founder: the alleles some clone of it sees then one
/// class for the rest, which every clone of it sees as absent).
/// `configurations` is the joint family classes (saturating past the cap);
/// `fits` whether the move can sum them.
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

/// The founder law of clone families: how a family's clones' founders are
/// drawn given its population's table (ADR-0015; design/specs/
/// related-groups.tex calls it the founder law). Every place the family
/// layer scores founders goes through it: a family's founder prior at a
/// locus and the predictive of one more clone's founder (the founder
/// prior, the family Gibbs step, the founders' Gibbs step, a clone entering
/// the family process in the slot move, the clone split-merge's placement
/// and the population split-merge's units), the clone split-merge's two
/// pieces taken as one family, and the group-label move's sum over a
/// family group's founders. Families are named by id, so that a law can
/// hold state per family; a clone in no family, or alone in its family's
/// place, has ADR-0014's founder prior, which the chain scores itself.
class FamilyFounderLaw
{
   public:
    virtual ~FamilyFounderLaw() = default;
    /// log of the joint prior of `founders`, the founders at `locus` of
    /// clones of `family` (all or all but one), under `table`; if
    /// `predictive` is given, fills it with the founder distribution of one
    /// more clone of the family. For no founders, 0 and the table; for one,
    /// its table mass.
    virtual double locus_log_mass(int family, int locus,
                                  std::vector<float> const &table,
                                  std::vector<int> const &founders,
                                  std::vector<double> *predictive) = 0;
    /// log of the founder mass at a locus of two clones whose carriers'
    /// summed tempered rows are `rows_a` and `rows_b`, taken as one new
    /// family under `table`, its founders summed out. The clone
    /// split-merge's carrier allocation: without the family the pieces'
    /// founders would score apart, and a piece of one carrier, whose
    /// founder its several alleles leave uncertain, would lose every
    /// carrier to the other, so a clone would almost never be split into
    /// near-identical pieces and pieces would almost never merge.
    virtual double pieces_locus_log_mass(std::vector<float> const &table,
                                         std::vector<double> const &rows_a,
                                         std::vector<double> const &rows_b) const = 0;
    /// The families' classes at `locus` of a family group whose parts'
    /// classes are in `out.parts`: fills `alleles`, `rest`, `radix` and
    /// `configurations`.
    virtual void family_group_classes(FamilyGroupLayout const &layout, int locus,
                                      int num_alleles,
                                      FamilyGroupClasses &out) const = 0;
    /// The log weight of each joint family class of a family group at
    /// `locus` under `table`, given the parts' terms in `out`.
    virtual void score_family_group(FamilyGroupLayout const &layout, int locus,
                                    std::vector<float> const &table,
                                    FamilyGroupClasses const &classes,
                                    FamilyGroupScore &out) = 0;
    /// Draw a family group's founders at `locus` into `clone_founders`
    /// from their conditional under `table`, scored in `score`.
    virtual void draw_family_group(FamilyGroupLayout const &layout, int locus,
                                   std::vector<float> const &table,
                                   FamilyGroupClasses const &classes,
                                   FamilyGroupScore const &score, Sampler &sampler,
                                   std::vector<std::vector<int>> &clone_founders) = 0;
};

/// ADR-0015's star: a family has a family founder at each locus, a draw
/// from its population's table p, and a clone's founder copies it with the
/// family copying rate phi and is otherwise a fresh draw from p. The family
/// founders are summed out: at a locus, a family's clone founders have
/// probability
///   Q = sum_a p_a prod_c [phi 1(F_c = a) + (1 - phi) p_(F_c)],
/// which for a clone alone is p_(F_c), ADR-0014's founder prior. With the
/// family founder posterior w(a) = p_a prod_c [...] / Q, a further clone's
/// founder has the predictive (1 - phi) p_a + phi w(a). The law holds no
/// state per family.
///
/// In the group-label move, given its family founders a family group's
/// founders factorise over its parts, so the move sums each family founder
/// over its classes, and within that each part's clone classes as
/// ADR-0014's move does; a clone's factor is (1 - phi) times its class's
/// table mass, plus phi when the family founder falls in that class.
class StarFounderLaw final : public FamilyFounderLaw
{
   public:
    /// phi, which the chain's Metropolis step moves.
    float copying_rate{0.0f};

    double locus_log_mass(int family, int locus, std::vector<float> const &table,
                          std::vector<int> const &founders,
                          std::vector<double> *predictive) override;
    double pieces_locus_log_mass(std::vector<float> const &table,
                                 std::vector<double> const &rows_a,
                                 std::vector<double> const &rows_b) const override;
    void family_group_classes(FamilyGroupLayout const &layout, int locus,
                              int num_alleles,
                              FamilyGroupClasses &out) const override;
    void score_family_group(FamilyGroupLayout const &layout, int locus,
                            std::vector<float> const &table,
                            FamilyGroupClasses const &classes,
                            FamilyGroupScore &out) override;
    void draw_family_group(FamilyGroupLayout const &layout, int locus,
                           std::vector<float> const &table,
                           FamilyGroupClasses const &classes,
                           FamilyGroupScore const &score, Sampler &sampler,
                           std::vector<std::vector<int>> &clone_founders) override;

   private:
    /// log of the clone's factor at class d given its family's family
    /// founder class b: its class mass, mixed with phi when the family
    /// founder falls in that class.
    double clone_log_factor(FamilyGroupClasses const &classes,
                            FamilyGroupScore const &score, int part, int r,
                            int family, int d, int b) const;
    /// The log weights of part h's joint clone classes given each family's
    /// family founder class (`family_class`), into `out`.
    void part_log_weights(FamilyGroupLayout const &layout,
                          FamilyGroupClasses const &classes,
                          FamilyGroupScore const &score, int part,
                          std::vector<int> const &family_class,
                          std::vector<double> &out) const;
    std::vector<int> allele_counts_{};
    std::vector<int> held_{};
    std::vector<double> log_weights_{};
    std::vector<double> part_weights_{};
    std::vector<float> draw_weights_{};
    std::vector<float> draw_probs_{};
};

/// ADR-0016's urn: a family has a group table q at each locus, a draw from
/// Dirichlet(theta p) over its population's table p with theta = (1 - F) / F
/// at the family drift F, and its clones' founders are draws from q. With q
/// summed out a family's founders at a locus are a Polya urn, the
/// Dirichlet-multinomial
///   Gamma(theta) / Gamma(theta + n) prod_a Gamma(theta p_a + n_a) / Gamma(theta p_a),
/// for n founders of which n_a are allele a, and a further founder has the
/// predictive (theta p_a + n_a) / (theta + n); for a clone alone that is
/// p_(F_c), ADR-0014's founder prior, and a family of one has no group
/// table.
///
/// The group tables are state while `held`: the chain draws them from
/// their exact conditional, Dirichlet(theta p + counts), and the founder
/// prior, the population table update, the population split-merge and the
/// group-label move then condition on them. The moves that change families
/// or founders, and F's, sum them out (the chain stops holding them first),
/// and the chain draws them again before anything conditions on them: a
/// partially collapsed Gibbs sampler (van Dyk and Park 2008).
///
/// In the group-label move, given its families' group tables a family
/// group's founders factorise over its parts as under the star given the
/// family founders, with one class per family: a clone's factor is its
/// class's mass under its family's group table.
class UrnFounderLaw final : public FamilyFounderLaw
{
   public:
    /// F, which the chain's Metropolis step moves.
    float drift{0.5f};
    /// Whether the group tables are state.
    bool held{false};
    /// log q, [family][locus][allele], for each family of two or more
    /// clones while held; empty otherwise.
    std::vector<std::vector<std::vector<double>>> log_tables{};

    double theta() const { return (1.0 - drift) / drift; }
    /// log of the Dirichlet-multinomial of `founders` under `table`, and if
    /// `predictive` is given the urn's predictive of one more founder.
    double collapsed_log_mass(std::vector<float> const &table,
                              std::vector<int> const &founders,
                              std::vector<double> *predictive) const;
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

    /// While held, log Dirichlet(q | theta table) + sum_c log q(F_c) for a
    /// family with a group table; otherwise collapsed_log_mass.
    double locus_log_mass(int family, int locus, std::vector<float> const &table,
                          std::vector<int> const &founders,
                          std::vector<double> *predictive) override;
    double pieces_locus_log_mass(std::vector<float> const &table,
                                 std::vector<double> const &rows_a,
                                 std::vector<double> const &rows_b) const override;
    void family_group_classes(FamilyGroupLayout const &layout, int locus,
                              int num_alleles,
                              FamilyGroupClasses &out) const override;
    void score_family_group(FamilyGroupLayout const &layout, int locus,
                            std::vector<float> const &table,
                            FamilyGroupClasses const &classes,
                            FamilyGroupScore &out) override;
    void draw_family_group(FamilyGroupLayout const &layout, int locus,
                           std::vector<float> const &table,
                           FamilyGroupClasses const &classes,
                           FamilyGroupScore const &score, Sampler &sampler,
                           std::vector<std::vector<int>> &clone_founders) override;

   private:
    /// The Dirichlet shape theta table + counts of `founders`.
    void table_shape(std::vector<float> const &table, std::vector<int> const &founders,
                     std::vector<double> &shape) const;
    /// Log weights into draw_weights_ less their largest, so that a group
    /// table's log masses, which can run to thousands, keep their
    /// differences in float.
    void draw_relative(std::vector<double> const &log_weights);
    mutable std::vector<double> shape_{};
    mutable std::vector<int> counts_{};
    std::vector<double> part_weights_{};
    std::vector<float> draw_weights_{};
    std::vector<float> draw_probs_{};
};
