#pragma once

#ifndef STATE_IO_H_
#define STATE_IO_H_

#include "chain.h"

#include <Rcpp.h>

#include <algorithm>
#include <cstddef>
#include <set>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

// Exact conversion of sampler primary state to R values and back
// (src/checkpoint.cpp). Integers map to integer vectors, and floats, doubles
// and counters widen losslessly to double vectors (a float widens to double
// exactly; counters below 2^53 are exact in double). Nested vectors flatten to
// a single leaf vector plus per-level size vectors.
namespace state_io
{
template <class T>
struct Nesting
{
    static constexpr int depth = 0;
    using leaf = T;
};
template <class T, class A>
struct Nesting<std::vector<T, A>>
{
    static constexpr int depth = Nesting<T>::depth + 1;
    using leaf = typename Nesting<T>::leaf;
};

template <class T>
constexpr bool integer_leaf()
{
    return std::is_same<T, int>::value or std::is_same<T, char>::value;
}
template <class T>
constexpr bool double_leaf()
{
    return std::is_same<T, float>::value or std::is_same<T, double>::value or
           std::is_same<T, long long>::value or std::is_same<T, long>::value or
           std::is_same<T, unsigned long>::value or
           std::is_same<T, unsigned long long>::value;
}

template <class T>
SEXP leaves_to_r(std::vector<T> const &values)
{
    static_assert(integer_leaf<T>() or double_leaf<T>(), "unsupported leaf type");
    if constexpr (integer_leaf<T>())
    {
        Rcpp::IntegerVector out(values.size());
        std::copy(values.begin(), values.end(), out.begin());
        return out;
    }
    else
    {
        Rcpp::NumericVector out(values.size());
        for (std::size_t i = 0; i < values.size(); ++i)
        {
            out[i] = static_cast<double>(values[i]);
        }
        return out;
    }
}

template <class T>
void leaves_from_r(SEXP x, std::vector<T> &values, std::string const &name)
{
    if constexpr (integer_leaf<T>())
    {
        if (TYPEOF(x) != INTSXP)
        {
            throw std::runtime_error("checkpoint field `" + name + "` is not an integer vector");
        }
        Rcpp::IntegerVector in(x);
        values.assign(in.begin(), in.end());
    }
    else
    {
        if (TYPEOF(x) != REALSXP)
        {
            throw std::runtime_error("checkpoint field `" + name + "` is not a double vector");
        }
        Rcpp::NumericVector in(x);
        values.resize(in.size());
        for (R_xlen_t i = 0; i < in.size(); ++i)
        {
            values[i] = static_cast<T>(in[i]);
        }
    }
}

template <class T>
void flatten(T const &x, std::size_t level, std::vector<std::vector<int>> &sizes,
             std::vector<typename Nesting<T>::leaf> &leaves)
{
    if constexpr (Nesting<T>::depth == 1)
    {
        sizes[level].push_back(static_cast<int>(x.size()));
        leaves.insert(leaves.end(), x.begin(), x.end());
    }
    else
    {
        sizes[level].push_back(static_cast<int>(x.size()));
        for (auto const &e : x)
        {
            flatten(e, level + 1, sizes, leaves);
        }
    }
}

template <class T>
void unflatten(T &x, std::size_t level, std::vector<std::vector<int>> const &sizes,
               std::vector<std::size_t> &at,
               std::vector<typename Nesting<T>::leaf> const &leaves,
               std::size_t &leaf_at, std::string const &name)
{
    if (at[level] >= sizes[level].size())
    {
        throw std::runtime_error("checkpoint field `" + name + "` has inconsistent sizes");
    }
    const int raw_n = sizes[level][at[level]++];
    if (raw_n < 0)
    {
        throw std::runtime_error("checkpoint field `" + name + "` has negative size");
    }
    const std::size_t n = static_cast<std::size_t>(raw_n);
    if constexpr (Nesting<T>::depth == 1)
    {
        if (leaf_at + n > leaves.size())
        {
            throw std::runtime_error("checkpoint field `" + name + "` has inconsistent sizes");
        }
        x.assign(leaves.begin() + leaf_at, leaves.begin() + leaf_at + n);
        leaf_at += n;
    }
    else
    {
        x.resize(n);
        for (auto &e : x)
        {
            unflatten(e, level + 1, sizes, at, leaves, leaf_at, name);
        }
    }
}

// Primary codec template; specialized below for small structs and enums.
template <class T>
struct Codec
{
    static SEXP to_r(T const &x)
    {
        if constexpr (std::is_same<T, bool>::value)
        {
            return Rcpp::LogicalVector::create(x);
        }
        else if constexpr (std::is_same<T, std::string>::value)
        {
            return Rcpp::CharacterVector::create(x);
        }
        else if constexpr (Nesting<T>::depth == 0)
        {
            return leaves_to_r(std::vector<T>{x});
        }
        else if constexpr (Nesting<T>::depth == 1)
        {
            return leaves_to_r(x);
        }
        else
        {
            std::vector<std::vector<int>> sizes(Nesting<T>::depth);
            std::vector<typename Nesting<T>::leaf> leaves;
            flatten(x, 0, sizes, leaves);
            Rcpp::List by_level(sizes.size());
            for (std::size_t k = 0; k < sizes.size(); ++k)
            {
                by_level[k] = Rcpp::IntegerVector(sizes[k].begin(), sizes[k].end());
            }
            return Rcpp::List::create(Rcpp::Named("sizes") = by_level,
                                      Rcpp::Named("leaves") = leaves_to_r(leaves));
        }
    }

    static void from_r(SEXP x, T &out, std::string const &name)
    {
        if constexpr (std::is_same<T, bool>::value)
        {
            if (TYPEOF(x) != LGLSXP or Rf_length(x) != 1)
            {
                throw std::runtime_error("checkpoint field `" + name + "` is not one logical");
            }
            out = LOGICAL(x)[0] != 0;
        }
        else if constexpr (std::is_same<T, std::string>::value)
        {
            if (TYPEOF(x) != STRSXP or Rf_length(x) != 1)
            {
                throw std::runtime_error("checkpoint field `" + name + "` is not one string");
            }
            out = Rcpp::as<std::string>(x);
        }
        else if constexpr (Nesting<T>::depth == 0)
        {
            std::vector<T> one;
            leaves_from_r(x, one, name);
            if (one.size() != 1)
            {
                throw std::runtime_error("checkpoint field `" + name + "` is not one value");
            }
            out = one[0];
        }
        else if constexpr (Nesting<T>::depth == 1)
        {
            leaves_from_r(x, out, name);
        }
        else
        {
            if (TYPEOF(x) != VECSXP)
            {
                throw std::runtime_error("checkpoint field `" + name + "` is not a nested vector");
            }
            Rcpp::List in(x);
            if (!in.containsElementNamed("sizes") or !in.containsElementNamed("leaves"))
            {
                throw std::runtime_error("checkpoint field `" + name +
                                         "` is missing `sizes` or `leaves`");
            }
            Rcpp::List by_level = in["sizes"];
            if (by_level.size() != Nesting<T>::depth)
            {
                throw std::runtime_error("checkpoint field `" + name + "` has the wrong depth");
            }
            std::vector<std::vector<int>> sizes(by_level.size());
            for (R_xlen_t k = 0; k < by_level.size(); ++k)
            {
                if (TYPEOF(by_level[k]) != INTSXP)
                {
                    throw std::runtime_error("checkpoint field `" + name +
                                             "` has non-integer sizes");
                }
                Rcpp::IntegerVector level = by_level[k];
                sizes[k].assign(level.begin(), level.end());
            }
            std::vector<typename Nesting<T>::leaf> leaves;
            leaves_from_r(in["leaves"], leaves, name);
            std::vector<std::size_t> at(sizes.size(), 0);
            std::size_t leaf_at = 0;
            unflatten(out, 0, sizes, at, leaves, leaf_at, name);
            for (std::size_t k = 0; k < sizes.size(); ++k)
            {
                if (at[k] != sizes[k].size())
                {
                    throw std::runtime_error("checkpoint field `" + name +
                                             "` has inconsistent sizes");
                }
            }
            if (leaf_at != leaves.size())
            {
                throw std::runtime_error("checkpoint field `" + name +
                                         "` has inconsistent sizes");
            }
        }
    }
};

template <class T>
SEXP to_r(T const &x)
{
    return Codec<T>::to_r(x);
}

template <class T>
void from_r(SEXP x, T &out, std::string const &name)
{
    Codec<T>::from_r(x, out, name);
}

/// Builds a named R list one field at a time.
class Writer
{
   public:
    template <class T>
    void put(const char *name, T const &value)
    {
        values_.push_back(to_r(value));
        names_.push_back(name);
    }
    template <class T, std::size_t N>
    void put_array(const char *name, T const (&value)[N])
    {
        put(name, std::vector<T>(value, value + N));
    }
    void put_list(const char *name, SEXP list)
    {
        values_.push_back(list);
        names_.push_back(name);
    }
    Rcpp::List list()
    {
        Rcpp::List out(values_.size());
        for (std::size_t i = 0; i < values_.size(); ++i)
        {
            out[i] = values_[i];
        }
        out.names() = Rcpp::wrap(names_);
        return out;
    }

   private:
    std::vector<Rcpp::RObject> values_;
    std::vector<std::string> names_;
};

/// Reads a named R list built by Writer. Every requested field must exist, and
/// finish() throws if any field was left unread so extra or renamed fields
/// cannot pass unnoticed.
class Reader
{
   public:
    Reader(Rcpp::List list, std::string what) : list_(list), what_(std::move(what))
    {
        if (list_.size() > 0)
        {
            SEXP raw_names = list_.names();
            if (Rf_isNull(raw_names))
            {
                throw std::runtime_error("the " + what_ + " checkpoint list has no names");
            }
            names_ = Rcpp::as<std::vector<std::string>>(raw_names);
            read_.assign(names_.size(), false);
            std::set<std::string> seen;
            for (auto const &n : names_)
            {
                if (!seen.insert(n).second)
                {
                    throw std::runtime_error("the " + what_ +
                                             " checkpoint has duplicate field `" + n + "`");
                }
            }
        }
    }
    SEXP at(const char *name)
    {
        for (std::size_t i = 0; i < names_.size(); ++i)
        {
            if (names_[i] == name)
            {
                read_[i] = true;
                return list_[i];
            }
        }
        throw std::runtime_error("the " + what_ + " checkpoint has no field `" + name + "`");
    }
    bool has(const char *name) const
    {
        return std::find(names_.begin(), names_.end(), name) != names_.end();
    }
    template <class T>
    void get(const char *name, T &value)
    {
        from_r(at(name), value, name);
    }
    template <class T, std::size_t N>
    void get_array(const char *name, T (&value)[N])
    {
        std::vector<T> v;
        get(name, v);
        if (v.size() != N)
        {
            throw std::runtime_error(std::string("checkpoint field `") + name +
                                     "` has the wrong length");
        }
        std::copy(v.begin(), v.end(), value);
    }
    void finish() const
    {
        for (std::size_t i = 0; i < names_.size(); ++i)
        {
            if (!read_[i])
            {
                throw std::runtime_error("the " + what_ + " checkpoint has a field `" +
                                         names_[i] + "` that nothing reads");
            }
        }
    }

   private:
    Rcpp::List list_;
    std::string what_;
    std::vector<std::string> names_;
    std::vector<bool> read_;
};

// Enum and struct adapters for Chain's nested state types.

template <>
struct Codec<Chain::ParentSide>
{
    static SEXP to_r(Chain::ParentSide const &x)
    {
        return state_io::to_r(Chain::side_index(x));
    }
    static void from_r(SEXP x, Chain::ParentSide &out, std::string const &name)
    {
        int raw = 0;
        state_io::from_r(x, raw, name);
        if (raw < 0 or raw >= Chain::num_parent_sides)
        {
            throw std::runtime_error("checkpoint field `" + name +
                                     "` has an out-of-range ParentSide");
        }
        out = Chain::parent_side(raw);
    }
};

template <>
struct Codec<Chain::LabelSchedule::Stage>
{
    static SEXP to_r(Chain::LabelSchedule::Stage const &x)
    {
        return state_io::to_r(static_cast<int>(x));
    }
    static void from_r(SEXP x, Chain::LabelSchedule::Stage &out, std::string const &name)
    {
        int raw = 0;
        state_io::from_r(x, raw, name);
        if (raw < static_cast<int>(Chain::LabelSchedule::Stage::Uninitialized) or
            raw > static_cast<int>(Chain::LabelSchedule::Stage::Frozen))
        {
            throw std::runtime_error("checkpoint field `" + name +
                                     "` has an out-of-range LabelSchedule::Stage");
        }
        out = static_cast<Chain::LabelSchedule::Stage>(raw);
    }
};

template <>
struct Codec<std::vector<Chain::CloneMeta>>
{
    static SEXP to_r(std::vector<Chain::CloneMeta> const &clones)
    {
        const std::size_t n = clones.size();
        std::vector<int> carriers(n);
        std::vector<int> population(n);
        std::vector<int> family(n);
        std::vector<int> descent(n);
        std::vector<int> outcross(n);
        std::vector<int> side(n);
        std::vector<int> outsider(n);
        for (std::size_t i = 0; i < n; ++i)
        {
            carriers[i] = clones[i].carriers;
            population[i] = clones[i].population;
            family[i] = clones[i].family;
            descent[i] = clones[i].descent;
            outcross[i] = clones[i].outcross;
            side[i] = Chain::side_index(clones[i].side);
            outsider[i] = clones[i].outsider;
        }
        Writer w;
        w.put("carriers", carriers);
        w.put("population", population);
        w.put("family", family);
        w.put("descent", descent);
        w.put("outcross", outcross);
        w.put("side", side);
        w.put("outsider", outsider);
        return w.list();
    }

    static void from_r(SEXP x, std::vector<Chain::CloneMeta> &out, std::string const &name)
    {
        if (TYPEOF(x) != VECSXP)
        {
            throw std::runtime_error("checkpoint field `" + name + "` is not a list");
        }
        Reader r(Rcpp::List(x), name);
        std::vector<int> carriers;
        std::vector<int> population;
        std::vector<int> family;
        std::vector<int> descent;
        std::vector<int> outcross;
        std::vector<int> side;
        std::vector<int> outsider;
        r.get("carriers", carriers);
        r.get("population", population);
        r.get("family", family);
        r.get("descent", descent);
        r.get("outcross", outcross);
        r.get("side", side);
        r.get("outsider", outsider);
        r.finish();

        const std::size_t n = carriers.size();
        if (population.size() != n or family.size() != n or descent.size() != n or
            outcross.size() != n or side.size() != n or outsider.size() != n)
        {
            throw std::runtime_error("checkpoint field `" + name +
                                     "` has mismatched CloneMeta column lengths");
        }
        out.resize(n);
        for (std::size_t i = 0; i < n; ++i)
        {
            if (side[i] < 0 or side[i] >= Chain::num_parent_sides)
            {
                throw std::runtime_error("checkpoint field `" + name +
                                         "` has an out-of-range ParentSide");
            }
            out[i].carriers = carriers[i];
            out[i].population = population[i];
            out[i].family = family[i];
            out[i].descent = descent[i];
            out[i].outcross = outcross[i];
            out[i].side = Chain::parent_side(side[i]);
            out[i].outsider = outsider[i];
        }
    }
};

template <>
struct Codec<std::vector<Chain::FamilyMeta>>
{
    static SEXP to_r(std::vector<Chain::FamilyMeta> const &families)
    {
        const std::size_t n = families.size();
        std::vector<int> clones(n);
        std::vector<int> population(n);
        std::vector<double> likeness(n);
        for (std::size_t i = 0; i < n; ++i)
        {
            clones[i] = families[i].clones;
            population[i] = families[i].population;
            likeness[i] = families[i].likeness;
        }
        Writer w;
        w.put("clones", clones);
        w.put("population", population);
        w.put("likeness", likeness);
        return w.list();
    }

    static void from_r(SEXP x, std::vector<Chain::FamilyMeta> &out, std::string const &name)
    {
        if (TYPEOF(x) != VECSXP)
        {
            throw std::runtime_error("checkpoint field `" + name + "` is not a list");
        }
        Reader r(Rcpp::List(x), name);
        std::vector<int> clones;
        std::vector<int> population;
        std::vector<double> likeness;
        r.get("clones", clones);
        r.get("population", population);
        r.get("likeness", likeness);
        r.finish();

        const std::size_t n = clones.size();
        if (population.size() != n or likeness.size() != n)
        {
            throw std::runtime_error("checkpoint field `" + name +
                                     "` has mismatched FamilyMeta column lengths");
        }
        out.resize(n);
        for (std::size_t i = 0; i < n; ++i)
        {
            out[i].clones = clones[i];
            out[i].population = population[i];
            out[i].likeness = likeness[i];
        }
    }
};

template <>
struct Codec<block_nuts::BlockNutsState>
{
    static SEXP to_r(block_nuts::BlockNutsState const &st)
    {
        Writer w;
        w.put("dim", st.dim);
        w.put("warmup_steps", st.warmup_steps);
        w.put("initialized", st.initialized);
        w.put("frozen", st.frozen);
        w.put("step_size", st.step_size);
        w.put("mu_da", st.mu_da);
        w.put("log_step_bar", st.log_step_bar);
        w.put("h_bar", st.h_bar);
        w.put("da_iter", st.da_iter);
        w.put("init_buffer", st.init_buffer);
        w.put("window_ends", st.window_ends);
        w.put("win_ptr", st.win_ptr);
        w.put("welford_n", st.welford_n);
        w.put("welford_mean", st.welford_mean);
        w.put("welford_m2", st.welford_m2);
        w.put("metric.dim", st.metric.dim);
        w.put("metric.diag_idx", st.metric.diag_idx);
        w.put("metric.inv_mass_diag", st.metric.inv_mass_diag);
        w.put("metric.sqrt_mass_diag", st.metric.sqrt_mass_diag);
        Rcpp::List blks(st.metric.blocks.size());
        for (std::size_t b = 0; b < st.metric.blocks.size(); ++b)
        {
            auto const &blk = st.metric.blocks[b];
            Writer bw;
            bw.put("idx", blk.idx);
            bw.put("inv_m", blk.inv_m);
            bw.put("chol", blk.chol);
            bw.put("w_mean", blk.w_mean);
            bw.put("w_cmat", blk.w_cmat);
            bw.put("is_dense", blk.is_dense);
            blks[b] = bw.list();
        }
        w.put_list("metric.blocks", blks);
        w.put("attempts", st.attempts);
        w.put("accepts", st.accepts);
        w.put("accept_stat_sum", st.accept_stat_sum);
        w.put("divergences", st.divergences);
        w.put("warmup_divergences", st.warmup_divergences);
        w.put("infeasible_starts", st.infeasible_starts);
        w.put("total_leapfrog_steps", st.total_leapfrog_steps);
        w.put("max_depth_hits", st.max_depth_hits);
        return w.list();
    }

    static void from_r(SEXP x, block_nuts::BlockNutsState &st,
                       std::string const &name)
    {
        if (TYPEOF(x) != VECSXP)
        {
            throw std::runtime_error("checkpoint field `" + name + "` is not a list");
        }
        Reader r(Rcpp::List(x), name);
        r.get("dim", st.dim);
        r.get("warmup_steps", st.warmup_steps);
        r.get("initialized", st.initialized);
        r.get("frozen", st.frozen);
        r.get("step_size", st.step_size);
        r.get("mu_da", st.mu_da);
        r.get("log_step_bar", st.log_step_bar);
        r.get("h_bar", st.h_bar);
        r.get("da_iter", st.da_iter);
        r.get("init_buffer", st.init_buffer);
        r.get("window_ends", st.window_ends);
        r.get("win_ptr", st.win_ptr);
        r.get("welford_n", st.welford_n);
        r.get("welford_mean", st.welford_mean);
        r.get("welford_m2", st.welford_m2);
        r.get("metric.dim", st.metric.dim);
        r.get("metric.diag_idx", st.metric.diag_idx);
        r.get("metric.inv_mass_diag", st.metric.inv_mass_diag);
        r.get("metric.sqrt_mass_diag", st.metric.sqrt_mass_diag);
        SEXP raw_blks = r.at("metric.blocks");
        if (TYPEOF(raw_blks) != VECSXP)
        {
            throw std::runtime_error("checkpoint field `" + name +
                                     ".metric.blocks` is not a list");
        }
        Rcpp::List blks(raw_blks);
        st.metric.blocks.resize(blks.size());
        for (R_xlen_t b = 0; b < blks.size(); ++b)
        {
            if (TYPEOF(blks[b]) != VECSXP)
            {
                throw std::runtime_error("checkpoint field `" + name +
                                         ".metric.blocks` entry is not a list");
            }
            Reader br(Rcpp::List(blks[b]), name + ".metric.blocks");
            auto &blk = st.metric.blocks[b];
            br.get("idx", blk.idx);
            br.get("inv_m", blk.inv_m);
            br.get("chol", blk.chol);
            br.get("w_mean", blk.w_mean);
            br.get("w_cmat", blk.w_cmat);
            br.get("is_dense", blk.is_dense);
            br.finish();
        }
        r.get("attempts", st.attempts);
        r.get("accepts", st.accepts);
        r.get("accept_stat_sum", st.accept_stat_sum);
        r.get("divergences", st.divergences);
        r.get("warmup_divergences", st.warmup_divergences);
        r.get("infeasible_starts", st.infeasible_starts);
        r.get("total_leapfrog_steps", st.total_leapfrog_steps);
        r.get("max_depth_hits", st.max_depth_hits);
        r.finish();
    }
};

template <>
struct Codec<std::vector<block_nuts::BlockNutsState>>
{
    static SEXP to_r(std::vector<block_nuts::BlockNutsState> const &vec)
    {
        Rcpp::List out(vec.size());
        for (std::size_t i = 0; i < vec.size(); ++i)
        {
            out[i] = Codec<block_nuts::BlockNutsState>::to_r(vec[i]);
        }
        return out;
    }

    static void from_r(SEXP x, std::vector<block_nuts::BlockNutsState> &out,
                       std::string const &name)
    {
        if (TYPEOF(x) != VECSXP)
        {
            throw std::runtime_error("checkpoint field `" + name + "` is not a list");
        }
        Rcpp::List in(x);
        out.resize(in.size());
        for (R_xlen_t i = 0; i < in.size(); ++i)
        {
            Codec<block_nuts::BlockNutsState>::from_r(
                in[i], out[i], name + "[" + std::to_string(i) + "]");
        }
    }
};

template <>
struct Codec<std::vector<std::vector<block_nuts::BlockNutsState>>>
{
    static SEXP to_r(
        std::vector<std::vector<block_nuts::BlockNutsState>> const &mat)
    {
        Rcpp::List out(mat.size());
        for (std::size_t i = 0; i < mat.size(); ++i)
        {
            out[i] = Codec<std::vector<block_nuts::BlockNutsState>>::to_r(mat[i]);
        }
        return out;
    }

    static void from_r(
        SEXP x, std::vector<std::vector<block_nuts::BlockNutsState>> &out,
        std::string const &name)
    {
        if (TYPEOF(x) != VECSXP)
        {
            throw std::runtime_error("checkpoint field `" + name + "` is not a list");
        }
        Rcpp::List in(x);
        out.resize(in.size());
        for (R_xlen_t i = 0; i < in.size(); ++i)
        {
            Codec<std::vector<block_nuts::BlockNutsState>>::from_r(
                in[i], out[i], name + "[" + std::to_string(i) + "]");
        }
    }
};
}  // namespace state_io

#endif  // STATE_IO_H_
