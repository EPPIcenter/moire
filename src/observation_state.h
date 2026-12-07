#ifndef OBSERVATION_STATE_H_
#define OBSERVATION_STATE_H_

#include "observation_model.h"

#include <memory>
#include <optional>
#include <vector>

class GenotypingData;
class Parameters;
class Sampler;

// The count model's per-sample parameter (ADR-0010): within-host evenness,
// the Dirichlet concentration kappa_i on a host's strain proportions. Small
// is an uneven host, whose minor lineages fall under the reporting floor.
// log kappa_i ~ N(mu, sigma^2), with mu and sigma learned. The MH move on
// kappa_i is Chain::update_kappa, since it rescores the sample's loci.
struct WithinHostEvenness
{
    std::vector<float> kappa{};
    // Adapted per-sample proposal variance on the log scale.
    std::vector<float> proposal_var{};
    std::vector<int> accept{};
    float mu = 0.0f;
    float sigma = 1.0f;

    // kappa starts at the hierarchy's prior mean, jittered.
    void initialize(int num_samples, const Parameters &params, Sampler &sampler);
    // log density of kappa_i, over kappa itself (the log's Jacobian
    // included).
    float log_prior(int sample) const;
    // Conjugate draws of mu and sigma given every kappa_i.
    void update_hyper(const Parameters &params, Sampler &sampler);
};

// Pre-PCR template biomass per sample B_i > 0 with optional per-batch
// parasite-density calibration intercept log_alpha_B (ADR-0030):
//   density-measured sample: log B_i ~ N(log_alpha[batch(i)] + log D_i, sigma_resid^2)
//   unmeasured sample:       log B_i ~ N(biomass_prior_mean, biomass_prior_sd^2)
struct TemplateBiomass
{
    std::vector<float> biomass{};
    std::vector<float> log_alpha{};
    std::vector<float> proposal_var{};
    std::vector<int> accept{};

    void initialize(int num_samples, const Parameters &params, Sampler &sampler);
    // Log prior density over B_i (includes -log(B_i) Jacobian).
    float log_prior(int sample, const Parameters &params) const;
    // Log prior density over v_B = log(B_i) (Jacobian cancelled), plus d/d(v_B).
    double log_prior_log_scale(int sample, double log_b,
                               const Parameters &params,
                               double &d_log_b) const noexcept;
    // Exact conjugate Normal Gibbs update for each batch's log_alpha_B.
    void update_hyper(const Parameters &params, Sampler &sampler);
};

// Density-aware hierarchical logit-normal prior on per-sample false-positive
// rates eps_pos_i in (0, 1) (ADR-0030):
//   logit(eps_pos_i) ~ N(mu[batch(i)] + beta * centered_log_D_i, sigma^2)
struct EpsPosHierarchy
{
    std::vector<float> mu{};
    float beta = 0.0f;
    float sigma = 0.5f;

    void initialize(const Parameters &params, Sampler &sampler);
    double mean_for(int sample, const Parameters &params) const noexcept;
    // Log prior density over eps_pos_i in (0, 1) (includes -log(ep*(1-ep))).
    float log_prior(int sample, float ep, const Parameters &params) const;
    // Log prior density over u_ep = logit(eps_pos_i) (Jacobian cancelled).
    double log_prior_logit_scale(int sample, double u_ep,
                                 const Parameters &params,
                                 double &d_u_ep) const noexcept;
    // Exact Schur-complement conjugate Normal Gibbs for (mu_0..mu_{R-1}, beta)
    // followed by exact conjugate Inverse-Gamma Gibbs for sigma^2.
    void update_hyper(const std::vector<float> &eps_pos,
                      const Parameters &params, Sampler &sampler);
};

// A chain's observation model with its per-sample terms: the live copy the
// moves score against and the copy saved at the last acceptance. A move
// that changes a sample's error parameters calls compute(), then save() if
// it is accepted or restore() if not. Copies of the chain share the model,
// which is stateless, and copy everything else.
class ObservationState
{
   public:
    explicit ObservationState(std::shared_ptr<const ObservationModel> model,
                              bool with_biomass = false,
                              bool with_eps_pos_hier = false)
        : model_(std::move(model))
    {
        if (model_->uses_reads())
        {
            evenness_.emplace();
        }
        if (with_biomass or model_->uses_biomass())
        {
            biomass_.emplace();
        }
        if (with_eps_pos_hier)
        {
            eps_pos_hier_.emplace();
        }
    }

    const ObservationModel &model() const { return *model_; }

    // The count model's parameters; absent under presence/absence.
    bool has_evenness() const { return evenness_.has_value(); }
    WithinHostEvenness &evenness() { return *evenness_; }
    const WithinHostEvenness &evenness() const { return *evenness_; }
    // kappa_i as the models read it: 1 where there is none, which the
    // presence/absence model ignores.
    float kappa(int sample) const
    {
        return evenness_ ? evenness_->kappa[sample] : 1.0f;
    }

    // Pre-PCR template biomass state (ADR-0030); absent when disabled.
    bool has_biomass() const { return biomass_.has_value(); }
    TemplateBiomass &biomass_state() { return *biomass_; }
    const TemplateBiomass &biomass_state() const { return *biomass_; }
    float biomass(int sample) const
    {
        return biomass_ ? biomass_->biomass[sample] : 0.0f;
    }

    // Density-aware eps_pos hierarchy (ADR-0030); absent when disabled.
    bool has_eps_pos_hier() const { return eps_pos_hier_.has_value(); }
    EpsPosHierarchy &eps_pos_hier() { return *eps_pos_hier_; }
    const EpsPosHierarchy &eps_pos_hier() const { return *eps_pos_hier_; }

    // Size for the data and clear every sample's terms; each must then be
    // compute()d and save()d before it is read.
    void reset(int num_samples, int num_loci);

    // Recompute one sample's live terms at these error parameters.
    void compute(int sample, const SampleErrorState &state,
                 const GenotypingData &data);
    // Thread-safe overload using caller-owned scratch for the sample's
    // locus-ordered observation row.
    void compute(int sample, const SampleErrorState &state,
                 const GenotypingData &data,
                 std::vector<Observation> &row_scratch);
    void save(int sample) { saved_[sample] = live_[sample]; }
    void restore(int sample) { live_[sample] = saved_[sample]; }

    // log P(observation | latent) under the sample's live terms. `obs` is
    // the sample's observation at its locus (Observation::locus set).
    float log_likelihood(int sample, const Observation &obs,
                         const std::vector<int> &latent) const
    {
        const SampleObservation &s = live_[sample];
        return model_->log_likelihood(latent, obs, s.terms[obs.locus], s.cache);
    }

    const SampleObservation &live(int sample) const { return live_[sample]; }
    const SampleObservation &saved(int sample) const { return saved_[sample]; }

   private:
    std::shared_ptr<const ObservationModel> model_;
    std::optional<WithinHostEvenness> evenness_{};
    std::optional<TemplateBiomass> biomass_{};
    std::optional<EpsPosHierarchy> eps_pos_hier_{};
    std::vector<SampleObservation> live_{};
    std::vector<SampleObservation> saved_{};
    // The sample's locus-ordered observations, rebuilt in place rather than
    // stored: three words each, and the cache needs the whole row.
    std::vector<Observation> row_{};
};

#endif  // OBSERVATION_STATE_H_
