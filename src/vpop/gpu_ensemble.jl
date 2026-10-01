"""
GPU-parallelized ensemble ODE solver for virtual population simulations.
Uses DiffEqGPU.jl with EnsembleGPUKernel on NVIDIA RTX 5050.
"""
module GPUEnsemble

using DifferentialEquations, DiffEqGPU, CUDA

export run_gpu_ensemble, EnsembleConfig

struct EnsembleConfig
    solver::Any
    trajectories::Int
    saveat::Float64
    abstol::Float64
    reltol::Float64
end

function default_config(n_patients::Int)
    EnsembleConfig(GPUTsit5(), n_patients, 1.0, 1e-6, 1e-3)
end

function run_gpu_ensemble(prob_template, prob_func, config::EnsembleConfig)
    @assert CUDA.functional() "CUDA not available — check GPU setup"
    println("Running $(config.trajectories) trajectories on $(CUDA.name(CUDA.device()))")

    ensemble_prob = EnsembleProblem(prob_template; prob_func=prob_func)

    sol = solve(ensemble_prob, config.solver,
                EnsembleGPUKernel(CUDA.CUDABackend());
                trajectories=config.trajectories,
                saveat=config.saveat,
                abstol=config.abstol,
                reltol=config.reltol)

    return sol
end

end # module
