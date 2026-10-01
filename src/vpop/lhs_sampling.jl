"""
Latin Hypercube Sampling for virtual population generation.
Samples PK parameters, demographics, and genotype from Study 31 distributions.
"""
module LHSSampling

using LatinHypercubeSampling, Distributions, CSV, DataFrames

export generate_vpop, VPopConfig

struct VPopConfig
    n_patients::Int
    n_hiv::Int
    demographics_file::String
end

function generate_vpop(config::VPopConfig)
    demo = CSV.read(config.demographics_file, DataFrame)

    n_dims = nrow(demo)
    plan, _ = LHCoptim(config.n_patients, n_dims, 100)
    scaled = scaleLHC(plan, [(0.0, 1.0) for _ in 1:n_dims])

    vpop = DataFrame()
    for (i, row) in enumerate(eachrow(demo))
        param = row.parameter
        dist_type = row.distribution

        if dist_type == "normal"
            d = truncated(Normal(row.mean_or_p1, row.sd_or_p2),
                          row.min, row.max)
        elseif dist_type == "lognormal"
            mu_log = log(row.mean_or_p1^2 / sqrt(row.sd_or_p2^2 + row.mean_or_p1^2))
            sigma_log = sqrt(log(1 + row.sd_or_p2^2 / row.mean_or_p1^2))
            d = truncated(LogNormal(mu_log, sigma_log), row.min, row.max)
        elseif dist_type == "bernoulli"
            d = Bernoulli(row.mean_or_p1)
        else
            error("Unknown distribution: $dist_type")
        end

        vpop[!, Symbol(param)] = quantile.(d, scaled[:, i])
    end

    return vpop
end

end # module
