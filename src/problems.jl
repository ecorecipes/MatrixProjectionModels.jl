"""
MPMProblem — Problem type for matrix population model simulations.

Mirrors IPMProblem from IntegralProjectionModels.jl.
"""

"""
    MPMProblem(matrix, n0, tspan; p = nothing, env_state = nothing, normalize = false)
    MPMProblem(matrices, env::MarkovEnvironment, n0, tspan; kwargs...)

Problem specification for simulating or analysing a matrix population model
(deterministic, density-dependent, stochastic, Markov-switching, or demographic).
"""
struct MPMProblem{S<:AbstractMPMStructure,D<:AbstractDensityDependence,
                  T<:AbstractStochasticity,M,U,P,E}
    structure::S
    density::D
    stochasticity::T
    matrix::M               # MatrixProjectionModel, Vector{MPM}, or function
    n0::U                   # Initial population state
    tspan::Tuple{Int,Int}   # (t0, tf)
    p::P                    # Parameters (for density-dependent or param-resampled)
    env_state::E            # Environmental state function (for param-resampled)
    normalize::Bool          # Normalize population at each step
end

# Master constructor
function MPMProblem(structure::AbstractMPMStructure,
                    density::AbstractDensityDependence,
                    stochasticity::AbstractStochasticity,
                    matrix, n0, tspan;
                    p=nothing, env_state=nothing, normalize=false)
    return MPMProblem(structure, density, stochasticity,
                      matrix, n0, tspan, p, env_state, normalize)
end

# Convenience: bare matrix → LeslieMPM + DI + Det
function MPMProblem(matrix::AbstractMatrix, n0::AbstractVector, tspan::Tuple{Int,Int};
                    kwargs...)
    return MPMProblem(LeslieMPM(), DensityIndependent(), Deterministic(),
                      matrix, n0, tspan; kwargs...)
end

# Convenience: MPM → detect structure
function MPMProblem(mpm::MatrixProjectionModel, n0::AbstractVector, tspan::Tuple{Int,Int};
                    kwargs...)
    structure = is_leslie(mpm.A) ? LeslieMPM() : LefkovitchMPM()
    return MPMProblem(structure, DensityIndependent(), Deterministic(),
                      mpm, n0, tspan; kwargs...)
end

# Convenience: vector of matrices → stochastic kernel resampled
function MPMProblem(matrices::AbstractVector{<:MatrixProjectionModel}, n0::AbstractVector,
                    tspan::Tuple{Int,Int}; kwargs...)
    structure = is_leslie(matrices[1].A) ? LeslieMPM() : LefkovitchMPM()
    return MPMProblem(structure, DensityIndependent(), StochasticKernelResampled(),
                      matrices, n0, tspan; kwargs...)
end

# Convenience: vector of bare matrices → stochastic kernel resampled
function MPMProblem(matrices::AbstractVector{<:AbstractMatrix}, n0::AbstractVector,
                    tspan::Tuple{Int,Int}; kwargs...)
    structure = is_leslie(matrices[1]) ? LeslieMPM() : LefkovitchMPM()
    return MPMProblem(structure, DensityIndependent(), StochasticKernelResampled(),
                      matrices, n0, tspan; kwargs...)
end

# Convenience: vector of MPMs or matrices + MarkovEnvironment
function MPMProblem(matrices::AbstractVector{<:MatrixProjectionModel},
                    env::MarkovEnvironment, n0::AbstractVector,
                    tspan::Tuple{Int,Int}; kwargs...)
    length(matrices) == env.n_environments ||
        throw(ArgumentError("Number of matrices ($(length(matrices))) must match env.n_environments ($(env.n_environments))"))
    structure = is_leslie(matrices[1].A) ? LeslieMPM() : LefkovitchMPM()
    return MPMProblem(structure, DensityIndependent(), StochasticKernelResampled(),
                      matrices, n0, tspan; env_state=env, kwargs...)
end

function MPMProblem(matrices::AbstractVector{<:AbstractMatrix},
                    env::MarkovEnvironment, n0::AbstractVector,
                    tspan::Tuple{Int,Int}; kwargs...)
    length(matrices) == env.n_environments ||
        throw(ArgumentError("Number of matrices ($(length(matrices))) must match env.n_environments ($(env.n_environments))"))
    structure = is_leslie(matrices[1]) ? LeslieMPM() : LefkovitchMPM()
    return MPMProblem(structure, DensityIndependent(), StochasticKernelResampled(),
                      matrices, n0, tspan; env_state=env, kwargs...)
end

# Convenience: explicit stochasticity
function MPMProblem(stoch::AbstractStochasticity, matrix, n0::AbstractVector,
                    tspan::Tuple{Int,Int}; kwargs...)
    return MPMProblem(LeslieMPM(), DensityIndependent(), stoch,
                      matrix, n0, tspan; kwargs...)
end

# Convenience: explicit density dependence
function MPMProblem(density::DensityDependent, matrix, n0::AbstractVector,
                    tspan::Tuple{Int,Int}; kwargs...)
    return MPMProblem(LeslieMPM(), density, Deterministic(),
                      matrix, n0, tspan; kwargs...)
end

"""
    remake(prob::MPMProblem; kwargs...)

Return a copy of `prob` with selected fields replaced.
"""
function remake(prob::MPMProblem;
                structure=prob.structure, density=prob.density,
                stochasticity=prob.stochasticity, matrix=prob.matrix,
                n0=prob.n0, tspan=prob.tspan, p=prob.p,
                env_state=prob.env_state, normalize=prob.normalize)
    return MPMProblem(structure, density, stochasticity,
                      matrix, n0, tspan, p, env_state, normalize)
end

function Base.show(io::IO, prob::MPMProblem)
    return print(io, "MPMProblem(", typeof(prob.structure).name.name, ", ",
                 typeof(prob.density).name.name, ", ",
                 typeof(prob.stochasticity).name.name, ", tspan=", prob.tspan, ")")
end
