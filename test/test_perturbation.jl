@testset "Perturbation" begin
    U = [0.0 0.0 0.0; 0.5 0.3 0.0; 0.0 0.4 0.2]
    F = [0.0 0.5 3.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    A = U .+ F

    @testset "perturb_matrix sensitivity" begin
        S = perturb_matrix(A; type = :sensitivity)
        @test size(S) == (3, 3)
        @test all(isfinite.(S))
        # Should be close to analytical sensitivity
        S_analytical = sensitivity(A)
        @test S ≈ S_analytical atol = 1.0e-3
    end

    @testset "perturb_matrix elasticity" begin
        E = perturb_matrix(A; type = :elasticity)
        @test size(E) == (3, 3)
        # Non-zero elements elasticity should sum ≈ 1
        e_sum = sum(E[i, j] for i in 1:3, j in 1:3 if A[i, j] != 0)
        @test e_sum ≈ 1.0 atol = 0.01
    end

    @testset "perturb_matrix custom stat" begin
        S = perturb_matrix(A; type = :sensitivity, demog_stat = A -> damping_ratio(A))
        @test all(isfinite.(S))
    end

    @testset "perturb_vr" begin
        result = perturb_vr(U, F; type = :sensitivity)
        @test haskey(result, :survival)
        @test haskey(result, :growth)
        @test haskey(result, :fecundity)
        @test all(isfinite(v) for v in values(result))
        # MatrixProjectionModels-006: U has only sub-diagonal progression (no retrogression i < j)
        @test result.shrinkage == 0.0
        @test result.growth != 0.0
        # MatrixProjectionModels-005: elasticities of survival + fecundity + clonality sum to 1
        res_e = perturb_vr(U, F; type = :elasticity)
        @test res_e.survival + res_e.fecundity + res_e.clonality ≈ 1.0 atol = 1.0e-4
        @test res_e.shrinkage == 0.0
    end

    @testset "perturb_trans" begin
        result = perturb_trans(U, F; type = :sensitivity)
        @test size(result.U) == (3, 3)
        @test size(result.F) == (3, 3)
        @test size(result.C) == (3, 3)
    end

    @testset "perturb_stochastic" begin
        # Scale A so that deterministic λ = 1.0 (log λ = 0.0 — previously blew up!)
        λ_A = lambda(A)
        A_unit = A ./ λ_A
        @test lambda(A_unit) ≈ 1.0 atol = 1.0e-12

        # Deterministic limit at λ_s = 1.0: elasticity must match analytical elasticity(A_unit)
        E_unit = perturb_stochastic(
            [A_unit, A_unit]; type = :elasticity, n_sim = 2000,
            rng = MersenneTwister(42)
        )
        E_exact = elasticity(A_unit)
        @test all(isfinite.(E_unit))
        @test E_unit ≈ E_exact atol = 1.0e-4
        @test sum(E_unit) ≈ 1.0 atol = 1.0e-4

        # Deterministic limit sensitivity at λ_s = 1.0: ∂log(λ)/∂a = (1/λ) ∂λ/∂a = S_exact
        S_unit = perturb_stochastic(
            [A_unit, A_unit]; type = :sensitivity, n_sim = 2000,
            rng = MersenneTwister(42)
        )
        S_exact = sensitivity(A_unit) ./ lambda(A_unit)
        @test all(isfinite.(S_unit))
        @test S_unit ≈ S_exact atol = 1.0e-4

        # Genuine stochastic environment with λ_s = 1.0 (log λ_s = 0):
        # For A_good = 1.25 A_unit and A_bad = 0.80 A_unit with equal probability,
        # E^μ = E^S - E^σ has analytical sum c̄ * E[1/c] = 1.025^2 = 1.050625 (Tuljapurkar 2003).
        A_good = 1.25 .* A_unit
        A_bad = 0.8 .* A_unit
        E_stoch = perturb_stochastic(
            [A_good, A_bad]; type = :elasticity, n_sim = 10000,
            rng = MersenneTwister(123)
        )
        @test all(isfinite.(E_stoch))
        @test all(E_stoch .>= -1.0e-6)
        @test sum(E_stoch) ≈ 1.025^2 atol = 0.015
        @test E_stoch ≈ (1.025^2) .* E_exact atol = 0.01

        # Reproducibility with same RNG seed
        E_stoch2 = perturb_stochastic(
            [A_good, A_bad]; type = :elasticity, n_sim = 10000,
            rng = MersenneTwister(123)
        )
        @test E_stoch == E_stoch2

        # Burn-in actually discards transient steps: construct primitive matrix whose
        # dominant eigenvector is concentrated in stage 1, so uniform start [0.5, 0.5]
        # produces a huge transient spike on step 1.
        A_trans = [0.9 10.0; 0.01 0.1]
        true_log_λ = log(lambda(A_trans))
        env_seq = ones(Int, 100)
        log_λ_noburn = MatrixProjectionModels._stochastic_log_lambda(
            [A_trans], env_seq;
            burn = 0
        )
        log_λ_burned = MatrixProjectionModels._stochastic_log_lambda(
            [A_trans], env_seq;
            burn = 20
        )
        @test abs(log_λ_burned - true_log_λ) < 1.0e-5
        @test abs(log_λ_noburn - true_log_λ) > 1.0e-2

        @test_throws ArgumentError perturb_stochastic([A_unit]; type = :invalid)
    end
end
