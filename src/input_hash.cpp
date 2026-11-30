#include "input_hash.h"

#include "mcmc_utils.h"
#include "sha256.h"

#include <cstdint>
#include <vector>

// [[Rcpp::export]]
std::string input_sha256(Rcpp::List args)
{
    if (!args.containsElementNamed("data") || Rf_isNull(args["data"]) ||
        !args.containsElementNamed("is_missing") ||
        Rf_isNull(args["is_missing"]))
    {
        Rcpp::stop("input_sha256: `args` must contain `data` and `is_missing`");
    }

    Rcpp::List data_list(args["data"]);
    Rcpp::LogicalMatrix is_missing(args["is_missing"]);

    const std::uint64_t num_loci =
        static_cast<std::uint64_t>(data_list.size());
    std::uint64_t num_samples = 0;
    if (num_loci > 0)
    {
        Rcpp::List first_locus(data_list[0]);
        num_samples = static_cast<std::uint64_t>(first_locus.size());
    }

    if (static_cast<std::uint64_t>(is_missing.nrow()) != num_loci ||
        static_cast<std::uint64_t>(is_missing.ncol()) != num_samples)
    {
        Rcpp::stop("input_sha256: `is_missing` dimensions do not match `data`");
    }

    Sha256 hasher;
    static constexpr char tag[] = "moire-input-v1";
    hasher.update(tag, sizeof(tag));

    hasher.update_u64_le(num_loci);
    hasher.update_u64_le(num_samples);

    std::vector<std::uint32_t> alleles_per_locus(
        static_cast<std::size_t>(num_loci), 0u);
    for (std::uint64_t l = 0; l < num_loci; ++l)
    {
        Rcpp::List locus_list(data_list[static_cast<R_xlen_t>(l)]);
        if (static_cast<std::uint64_t>(locus_list.size()) != num_samples)
        {
            Rcpp::stop("input_sha256: inconsistent sample count across loci");
        }
        if (num_samples > 0)
        {
            Rcpp::NumericVector first_sample(locus_list[0]);
            alleles_per_locus[static_cast<std::size_t>(l)] =
                static_cast<std::uint32_t>(first_sample.size());
        }
        hasher.update_u32_le(alleles_per_locus[static_cast<std::size_t>(l)]);
    }

    for (std::uint64_t l = 0; l < num_loci; ++l)
    {
        Rcpp::List locus_list(data_list[static_cast<R_xlen_t>(l)]);
        const std::uint32_t n_alleles =
            alleles_per_locus[static_cast<std::size_t>(l)];
        for (std::uint64_t j = 0; j < num_samples; ++j)
        {
            Rcpp::NumericVector obs(locus_list[static_cast<R_xlen_t>(j)]);
            if (static_cast<std::uint32_t>(obs.size()) != n_alleles)
            {
                Rcpp::stop("input_sha256: inconsistent allele count at locus");
            }
            for (std::uint32_t a = 0; a < n_alleles; ++a)
            {
                hasher.update_i32_le(
                    static_cast<std::int32_t>(obs[static_cast<R_xlen_t>(a)]));
            }
        }
    }

    for (std::uint64_t l = 0; l < num_loci; ++l)
    {
        for (std::uint64_t j = 0; j < num_samples; ++j)
        {
            const int flag = is_missing(static_cast<R_xlen_t>(l),
                                        static_cast<R_xlen_t>(j));
            hasher.update_u8(flag != 0 ? 1u : 0u);
        }
    }

    const bool has_reads = args.containsElementNamed("read_counts") &&
                           !Rf_isNull(args["read_counts"]);
    hasher.update_u8(has_reads ? 1u : 0u);
    if (has_reads)
    {
        const float floor_fraction =
            (args.containsElementNamed("floor_fraction") &&
             !Rf_isNull(args["floor_fraction"]))
                ? UtilFunctions::r_to_float(args["floor_fraction"])
                : 0.0f;
        const float floor_reads =
            (args.containsElementNamed("floor_reads") &&
             !Rf_isNull(args["floor_reads"]))
                ? UtilFunctions::r_to_float(args["floor_reads"])
                : 0.0f;
        hasher.update_f32_le(floor_fraction);
        hasher.update_f32_le(floor_reads);

        Rcpp::List rc_list(args["read_counts"]);
        if (static_cast<std::uint64_t>(rc_list.size()) != num_loci)
        {
            Rcpp::stop("input_sha256: `read_counts` locus count mismatch");
        }
        for (std::uint64_t l = 0; l < num_loci; ++l)
        {
            Rcpp::List rc_locus(rc_list[static_cast<R_xlen_t>(l)]);
            if (static_cast<std::uint64_t>(rc_locus.size()) != num_samples)
            {
                Rcpp::stop("input_sha256: `read_counts` sample count mismatch");
            }
            const std::uint32_t n_alleles =
                alleles_per_locus[static_cast<std::size_t>(l)];
            for (std::uint64_t j = 0; j < num_samples; ++j)
            {
                Rcpp::NumericVector rc(rc_locus[static_cast<R_xlen_t>(j)]);
                if (static_cast<std::uint32_t>(rc.size()) != n_alleles)
                {
                    Rcpp::stop(
                        "input_sha256: `read_counts` allele count mismatch");
                }
                for (std::uint32_t a = 0; a < n_alleles; ++a)
                {
                    hasher.update_f32_le(
                        static_cast<float>(rc[static_cast<R_xlen_t>(a)]));
                }
            }
        }
    }

    const bool site_field = args.containsElementNamed("site_field") &&
                            !Rf_isNull(args["site_field"]) &&
                            UtilFunctions::r_to_bool(args["site_field"]);
    hasher.update_u8(site_field ? 1u : 0u);
    if (site_field)
    {
        const std::vector<float> site_x =
            UtilFunctions::r_to_vector_float(args["site_x"]);
        const std::vector<float> site_y =
            UtilFunctions::r_to_vector_float(args["site_y"]);
        if (site_x.size() != site_y.size())
        {
            Rcpp::stop("input_sha256: `site_x` and `site_y` lengths differ");
        }
        hasher.update_u64_le(static_cast<std::uint64_t>(site_x.size()));
        for (std::size_t s = 0; s < site_x.size(); ++s)
        {
            hasher.update_f32_le(site_x[s]);
            hasher.update_f32_le(site_y[s]);
        }
    }

    return hasher.hex_digest();
}
