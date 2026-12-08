@testset "Demographic stochasticity" begin
    rng = Random.Xoshiro(424242)

    # Two-stage model with explicit U (survival/growth) and F (fecundity).
    U = [
        0.0 0.0;
        0.6 0.55
    ]            # juvenile -> adult (0.6); adult persists (0.55)
    F = [
        0.0 2.0;             # adults produce juveniles
        0.0 0.0
    ]
    mpm = MatrixProjectionModel(U, F)
    A = mpm.A                  # == U + F
    n0 = [50, 50]

    @testset "ensemble mean tracks A^t n0 (multitype Galton-Watson)" begin
        prob = MPMProblem(Demographic(), mpm, n0, (0, 6))
        reps = 4000
        acc = [zeros(2) for _ in 1:7]
        for _ in 1:reps
            sol = solve(prob, DirectIteration(); rng = rng)
            for tt in 1:7
                acc[tt] .+= sol.u[tt]
            end
        end
        emp = [a ./ reps for a in acc]

        det = Vector{Vector{Float64}}(undef, 7)
        det[1] = Float64.(n0)
        for tt in 2:7
            det[tt] = A * det[tt - 1]
        end

        for tt in 1:7
            @test isapprox(emp[tt], det[tt]; rtol = 0.07)
        end
    end

    @testset "integer counts and genuine between-realization variance" begin
        prob = MPMProblem(Demographic(), mpm, n0, (0, 5))
        s1 = solve(prob, DirectIteration(); rng = Random.Xoshiro(1))
        s2 = solve(prob, DirectIteration(); rng = Random.Xoshiro(2))
        @test all(x -> x == round(x) && x >= 0, s1.u[end])   # integer-valued counts
        @test s1.u[end] != s2.u[end]                          # realizations differ
        @test length(s1.t) == 6 && length(s1.lambdas) == 5
    end

    @testset "subcritical model goes extinct (ensemble + quasi_extinction)" begin
        Usub = [0.0 0.0; 0.3 0.2]
        Fsub = [0.0 0.4; 0.0 0.0]
        mpm_sub = MatrixProjectionModel(Usub, Fsub)
        @test lambda(mpm_sub.A) < 1                           # subcritical
        prob = MPMProblem(Demographic(), mpm_sub, [20, 20], (0, 80))
        totals, sols = demographic_ensemble(prob; n_reps = 400, rng = rng)
        @test size(totals) == (81, 400)
        qe = quasi_extinction(totals; threshold = 1.0)
        @test qe.prob_extinct > 0.5
    end

    @testset "requires an A = U + F + C decomposition" begin
        # bare matrix (no decomposition) is rejected
        bareprob = MPMProblem(Demographic(), [0.0 2.0; 0.6 0.55], n0, (0, 3))
        @test_throws ErrorException solve(bareprob, DirectIteration())
        # fecundity folded into survival (column sum > 1) is rejected
        badmpm = MatrixProjectionModel([0.0 2.0; 0.6 0.55])   # U = A, col 2 sums to 2.55
        badprob = MPMProblem(Demographic(), badmpm, n0, (0, 3))
        @test_throws ErrorException solve(badprob, DirectIteration())
    end

    @testset "Exact PGF quasi_extinction (method = :pgf)" begin
        # Re-exported exact operators from StructuredPopulationCore
        @test extinction_pgf === StructuredPopulationCore.extinction_pgf
        @test demographic_moments === StructuredPopulationCore.demographic_moments
        @test demographic_step_covariance ===
            StructuredPopulationCore.demographic_step_covariance

        # Stationary 2-stage model with survival U, sexual fecundity F, and clonal C
        U_c = [0.1 0.0; 0.45 0.35]
        F_c = [0.0 0.7; 0.0 0.0]
        C_c = [0.0 0.15; 0.0 0.0]
        mpm_c = MatrixProjectionModel(U_c, F_c, C_c)
        n0_small = [3, 2]
        horizon = 12
        prob_c = MPMProblem(Demographic(), mpm_c, n0_small, (0, horizon))

        qe_pgf = quasi_extinction(prob_c; threshold = 1.0, method = :pgf)
        ref_curve = StructuredPopulationCore.extinction_pgf(
            U_c, F_c .+ C_c, n0_small, horizon
        )
        no_clonal_curve = StructuredPopulationCore.extinction_pgf(
            U_c, F_c, n0_small, horizon
        )
        @test qe_pgf isa QuasiExtinctionResult{Float64}
        @test qe_pgf.threshold == 1.0
        @test qe_pgf.cumulative_risk == ref_curve
        @test qe_pgf.cumulative_risk != no_clonal_curve
        @test qe_pgf.prob_extinct == ref_curve[end]
        @test isempty(qe_pgf.extinction_times)
        @test length(qe_pgf.cumulative_risk) == horizon + 1
        @test qe_pgf.cumulative_risk[1] == 0.0
        @test all(diff(qe_pgf.cumulative_risk) .>= -1.0e-15)

        # Any threshold in (0, 1] coincides with absorbing extinction N == 0 on integer counts
        qe_half = quasi_extinction(prob_c; threshold = 0.5, method = :pgf)
        @test qe_half.threshold == 0.5
        @test qe_half.cumulative_risk == ref_curve
        @test qe_half.prob_extinct == qe_pgf.prob_extinct
        @test qe_half.mean_time_to_extinction == qe_pgf.mean_time_to_extinction

        # Analytical conditional mean time to extinction: single stage U=[0.5], F=[0], n0=[1], H=3
        # P(T=1)=0.5, P(T=2)=0.25, P(T=3)=0.125 => E[T | T<=3] = (1*4 + 2*2 + 3*1)/7 = 11/7
        mpm_1 = MatrixProjectionModel([0.5;;], [0.0;;])
        qe_1 = quasi_extinction(
            MPMProblem(Demographic(), mpm_1, [1], (0, 3));
            threshold = 1.0, method = :pgf
        )
        @test qe_1.cumulative_risk ≈ [0.0, 0.5, 0.75, 0.875] atol = 1.0e-15
        @test qe_1.prob_extinct ≈ 0.875 atol = 1.0e-15
        @test qe_1.mean_time_to_extinction ≈ 11.0 / 7.0 atol = 1.0e-14

        # Edge cases: initially extinct, zero horizon, immortal population
        qe_zero = quasi_extinction(
            MPMProblem(Demographic(), mpm_c, [0, 0], (0, 5));
            threshold = 1.0, method = :pgf
        )
        @test qe_zero.prob_extinct == 1.0
        @test qe_zero.mean_time_to_extinction == 0.0
        @test qe_zero.cumulative_risk == ones(6)

        qe_h0 = quasi_extinction(
            MPMProblem(Demographic(), mpm_c, [2, 1], (5, 5));
            threshold = 1.0, method = :pgf
        )
        @test qe_h0.prob_extinct == 0.0
        @test isnan(qe_h0.mean_time_to_extinction)
        @test qe_h0.cumulative_risk == [0.0]

        qe_imm = quasi_extinction(
            MPMProblem(Demographic(), MatrixProjectionModel([1.0;;], [0.0;;]), [3], (0, 5));
            threshold = 1.0, method = :pgf
        )
        @test qe_imm.prob_extinct == 0.0
        @test isnan(qe_imm.mean_time_to_extinction)
        @test qe_imm.cumulative_risk == zeros(6)

        # Agreement with demographic_ensemble MC in the exact-sampler regime (mean < 30)
        mc_reps = 10_000
        totals_mc, _ = demographic_ensemble(
            prob_c; n_reps = mc_reps, rng = Random.Xoshiro(2026)
        )
        qe_mc = quasi_extinction(totals_mc; threshold = 1.0)
        se_end = sqrt(qe_pgf.prob_extinct * (1.0 - qe_pgf.prob_extinct) / mc_reps)
        @test abs(qe_mc.prob_extinct - qe_pgf.prob_extinct) < 4.0 * se_end
        for τ in 1:horizon
            pτ = qe_pgf.cumulative_risk[τ + 1]
            se_τ = max(sqrt(pτ * (1.0 - pτ) / mc_reps), 1.0 / mc_reps)
            @test abs(qe_mc.cumulative_risk[τ + 1] - pτ) < 4.5 * se_τ
        end
        @test isapprox(
            qe_mc.mean_time_to_extinction, qe_pgf.mean_time_to_extinction; rtol = 0.05
        )

        # Time-varying exact PGF with explicit deterministic kernel_seq (periodic & Markov)
        mpm_good = MatrixProjectionModel([0.0 0.0; 0.6 0.4], [0.0 1.6; 0.0 0.0])
        mpm_bad = MatrixProjectionModel([0.0 0.0; 0.25 0.15], [0.0 0.5; 0.0 0.0])
        seq = [mod1(t, 2) for t in 1:8]
        prob_seq = MPMProblem(
            LeslieMPM(), DensityIndependent(), Demographic(),
            [mpm_good, mpm_bad], [2, 2], (0, 8)
        )
        qe_tv = quasi_extinction(prob_seq; threshold = 1.0, method = :pgf, kernel_seq = seq)
        Us_ref = [idx == 1 ? mpm_good.U : mpm_bad.U for idx in seq]
        Fs_ref = [idx == 1 ? mpm_good.F : mpm_bad.F for idx in seq]
        @test qe_tv.cumulative_risk ==
            StructuredPopulationCore.extinction_pgf(Us_ref, Fs_ref, [2, 2])

        # Strict typed error refusals (never silently fall back to MC)
        dd_prob = MPMProblem(
            LeslieMPM(), DensityDependent(), Demographic(),
            (n, p, t) -> mpm_c.A, [3, 2], (0, 5)
        )
        @test_throws ArgumentError quasi_extinction(dd_prob; threshold = 1.0, method = :pgf)

        det_prob = MPMProblem(mpm_c, [3.0, 2.0], (0, 5))
        @test_throws ArgumentError quasi_extinction(det_prob; threshold = 1.0, method = :pgf)

        env = MarkovEnvironment([0.7 0.3; 0.4 0.6])
        skr_prob = MPMProblem([mpm_good, mpm_bad], env, [3.0, 2.0], (0, 5))
        @test_throws ArgumentError quasi_extinction(skr_prob; threshold = 1.0, method = :pgf)

        # Non-absorbing thresholds refused
        @test_throws ArgumentError quasi_extinction(prob_c; threshold = 5.0, method = :pgf)
        @test_throws ArgumentError quasi_extinction(prob_c; threshold = 1.01, method = :pgf)
        @test_throws ArgumentError quasi_extinction(prob_c; threshold = 0.0, method = :pgf)
        @test_throws ArgumentError quasi_extinction(prob_c; threshold = -1.0, method = :pgf)
        @test_throws ArgumentError quasi_extinction(prob_c; threshold = NaN, method = :pgf)

        # Missing decomposition / non-sub-stochastic U / missing kernel_seq / invalid method
        bareprob = MPMProblem(Demographic(), [0.0 2.0; 0.6 0.55], [3, 2], (0, 3))
        @test_throws ArgumentError quasi_extinction(bareprob; threshold = 1.0, method = :pgf)
        badmpm = MatrixProjectionModel([0.0 2.0; 0.6 0.55])
        badprob = MPMProblem(Demographic(), badmpm, [3, 2], (0, 3))
        @test_throws ArgumentError quasi_extinction(badprob; threshold = 1.0, method = :pgf)
        @test_throws ArgumentError quasi_extinction(prob_seq; threshold = 1.0, method = :pgf)
        @test_throws DimensionMismatch quasi_extinction(
            prob_seq; threshold = 1.0, method = :pgf, kernel_seq = [1, 2]
        )
        @test_throws ArgumentError quasi_extinction(
            prob_seq; threshold = 1.0, method = :pgf, kernel_seq = [1, 3, 1, 2, 1, 2, 1, 2]
        )
        @test_throws ArgumentError quasi_extinction(
            remake(prob_c; normalize = true); threshold = 1.0, method = :pgf
        )
        @test_throws ArgumentError quasi_extinction(
            remake(prob_c; env_state = env); threshold = 1.0, method = :pgf
        )
        @test_throws ArgumentError quasi_extinction(prob_c; method = :bogus)
    end
end
