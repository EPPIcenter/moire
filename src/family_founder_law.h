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
