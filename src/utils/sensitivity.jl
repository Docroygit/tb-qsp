"""
Global sensitivity analysis using Sobol and Morris methods.
GPU-accelerated via DiffEqGPU ensemble runs.
"""
module SensitivityAnalysis

using GlobalSensitivity

export run_sobol, run_morris, sensitivity_config

function run_sobol(model_fn, param_ranges, n_samples; order=[1, 2])
    method = Sobol(; order=order, nboot=100)
    result = gsa(model_fn, method, param_ranges; samples=n_samples)
    return result
end

function run_morris(model_fn, param_ranges, n_trajectories)
    method = Morris(; num_trajectory=n_trajectories, len_design_mat=10)
    result = gsa(model_fn, method, param_ranges)
    return result
end

end # module
