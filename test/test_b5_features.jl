using EcologicalInterfaces

@testset "Track B.5 MPM features" begin
    @testset "PeriodicMPM (Caswell 2001)" begin
        # 3-season matrix cycle
        A1 = [
            0.2 0.4 3.5;
            0.6 0.1 0.0;
            0.0 0.5 0.2
        ]
        A2 = [
            0.5 0.0 0.0;
            0.3 0.6 0.0;
            0.0 0.3 0.7
        ]
        A3 = [
            0.7 0.2 0.8;
            0.2 0.4 0.0;
            0.0 0.3 0.5
        ]
        pm = PeriodicMPM(
            [A1, A2, A3]; phase_names = [:spring, :summer, :winter],
            stage_names = [:juv, :subadult, :adult]
        )
        @test period(pm) == 3
        @test length(pm) == 3
        @test n_stages(pm) == 3

        # Monodromy matrices B_k = A_{k-1} ... A_1 A_p ... A_k
        B1 = periodic_monodromy(pm, 1)
        B2 = periodic_monodromy(pm, 2)
        B3 = periodic_monodromy(pm, 3)
        @test B1 ≈ A3 * A2 * A1
        @test B2 ≈ A1 * A3 * A2
        @test B3 ≈ A2 * A1 * A3

        λ_ann = lambda(pm)
        λ_step = lambda(pm; per_step = true)
        @test λ_ann ≈ lambda(B1) atol = 1.0e-10
        @test λ_ann ≈ lambda(B2) atol = 1.0e-10
        @test λ_ann ≈ lambda(B3) atol = 1.0e-10
        @test λ_step ≈ λ_ann^(1 / 3) atol = 1.0e-10

        # Periodic stable distributions satisfy w^(k+1) = A_k w^(k) / ‖A_k w^(k)‖_1
        ws = stable_distribution(pm)
        vs = reproductive_value(pm)
        @test length(ws) == 3
        @test length(vs) == 3
        for k in 1:3
            @test sum(ws[k]) ≈ 1.0 atol = 1.0e-10
            @test dot(vs[k], ws[k]) ≈ 1.0 atol = 1.0e-8
            k_next = mod1(k + 1, 3)
            w_pushed = pm.matrices[k] * ws[k]
            @test w_pushed ./ sum(w_pushed) ≈ ws[k_next] atol = 1.0e-8
        end

        # Caswell (2001) seasonal sensitivities ∂λ_annual / ∂A_k vs finite differences
        Ss = sensitivity(pm)
        Es = elasticity(pm)
        eps_fd = 1.0e-6
        for k in 1:3
            @test sum(Es[k]) ≈ 1.0 atol = 1.0e-6
            for j in 1:3, i in 1:3
                mats_p = [copy(M) for M in pm.matrices]
                mats_m = [copy(M) for M in pm.matrices]
                mats_p[k][i, j] += eps_fd
                mats_m[k][i, j] -= eps_fd
                fd = (lambda(PeriodicMPM(mats_p)) - lambda(PeriodicMPM(mats_m))) /
                    (2 * eps_fd)
                @test Ss[k][i, j] ≈ fd atol = 1.0e-6
            end
        end

        # Projection over multiple cycles reproduces annual growth rate
        sol = project(pm, ws[1], 12; start_phase = 1)
        @test sol isa MPMSolution
        @test length(sol.t) == 13
        @test sum(sol.u[4]) / sum(sol.u[1]) ≈ λ_ann atol = 1.0e-8
        @test sum(sol.u[13]) / sum(sol.u[1]) ≈ λ_ann^4 rtol = 1.0e-8

        # Construction from MatrixProjectionModels & ResilienceCore.linearise
        mpms = [
            MatrixProjectionModel(A1), MatrixProjectionModel(A2),
            MatrixProjectionModel(A3),
        ]
        pm_m = PeriodicMPM(mpms)
        @test lambda(pm_m) ≈ λ_ann atol = 1.0e-10
        op = linearise(pm)
        @test op isa ResilienceCore.PeriodicOperator
        @test ResilienceCore.growth_rate(op) ≈ λ_step atol = 1.0e-10
        @test period(op) == 3
    end

    @testset "MarkovEnvironment integration in MPMProblem" begin
        A_good = MatrixProjectionModel([0.0 0.0; 0.6 0.3], [0.0 2.5; 0.0 0.0])
        A_bad = MatrixProjectionModel([0.0 0.0; 0.3 0.1], [0.0 0.8; 0.0 0.0])
        env = MarkovEnvironment([0.75 0.25; 0.45 0.55]; state_names = [:good, :bad])
        @test env.state_names == [:good, :bad]
        n0 = [20.0, 20.0]

        prob = MPMProblem([A_good, A_bad], env, n0, (0, 30))
        sol1 = project(prob; rng = Xoshiro(123))
        sol2 = solve(prob, DirectIteration(); rng = Xoshiro(123))
        @test sol1.u == sol2.u
        @test sol1.lambdas == sol2.lambdas
        sol_sym = solve(prob, DirectIteration(); initial_state = :bad, rng = Xoshiro(123))
        sol_int = solve(prob, DirectIteration(); initial_state = 2, rng = Xoshiro(123))
        @test sol_sym.u == sol_int.u

        λs1 = stoch_lambda(prob; n_steps = 3000, burn_in = 300, rng = Xoshiro(77))
        λs2 = stoch_lambda([A_good, A_bad], env; n_steps = 3000, burn_in = 300, rng = Xoshiro(77))
        @test λs1 == λs2
        @test lambda(A_bad) < λs1 < lambda(A_good)
        @test stoch_lambda(
            prob; n_steps = 500, burn_in = 50, initial_state = :good,
            rng = Xoshiro(77)
        ) ==
            stoch_lambda(
            prob; n_steps = 500, burn_in = 50, initial_state = 1,
            rng = Xoshiro(77)
        )

        qe1 = quasi_extinction(prob; threshold = 5.0, n_reps = 50, rng = Xoshiro(55))
        qe2 = quasi_extinction(
            [A_good, A_bad], env, n0, 30;
            threshold = 5.0, n_reps = 50, rng = Xoshiro(55)
        )
        @test qe1.prob_extinct == qe2.prob_extinct
        @test qe1.cumulative_risk == qe2.cumulative_risk
        qe_sym = quasi_extinction(
            prob; threshold = 5.0, n_reps = 20, initial_state = :bad,
            rng = Xoshiro(55)
        )
        qe_int = quasi_extinction(
            prob; threshold = 5.0, n_reps = 20, initial_state = 2,
            rng = Xoshiro(55)
        )
        @test qe_sym.prob_extinct == qe_int.prob_extinct
    end

    @testset "Transient attenuation & inertia (Stott et al. 2011)" begin
        U = [0.1 0.0 0.0; 0.6 0.2 0.0; 0.0 0.5 0.3]
        F = [0.0 0.5 4.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
        mpm = MatrixProjectionModel(U, F)
        prob = MPMProblem(mpm, [10.0, 5.0, 2.0], (0, 20))

        rho1_up = first_step_amplification(mpm)
        rho1_lo = first_step_attenuation(mpm)
        rmax_lo = max_attenuation(mpm)
        up_in = upper_inertia(mpm)
        lo_in = lower_inertia(mpm)
        ts = transient_summary(mpm)

        @test 0.0 <= rmax_lo <= rho1_lo <= 1.0 <= rho1_up <= ts.max_amplification
        @test 0.0 <= rmax_lo <= lo_in <= 1.0 <= up_in <= ts.max_amplification
        @test first_step_attenuation(prob) ≈ rho1_lo
        @test upper_inertia(prob) ≈ up_in
        @test lower_inertia(prob) ≈ lo_in

        for n0 in ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], prob.n0)
            ci = case_inertia(mpm, n0)
            ca = case_attenuation(mpm, n0)
            @test lo_in - 1.0e-12 <= ci <= up_in + 1.0e-12
            @test rmax_lo - 1.0e-12 <= ca <= 1.0 + 1.0e-12
        end
        @test case_inertia(prob) ≈ case_inertia(mpm, prob.n0)
        @test case_attenuation(prob) ≈ case_attenuation(mpm, prob.n0)
    end

    @testset "EcologicalInterfaces resilience & demographic effective_size" begin
        U = [0.1 0.0 0.0; 0.6 0.2 0.0; 0.0 0.5 0.3]
        F = [0.0 0.5 4.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
        mpm = MatrixProjectionModel(U, F)
        prob = MPMProblem(mpm, [50.0, 30.0, 20.0], (0, 20))

        @test evaluate_resilience(AsymptoticResilience(), mpm).value ≈
            log(damping_ratio(mpm))
        @test evaluate_resilience(TransientReactivity(), mpm).value ≈
            log(first_step_amplification(mpm))
        @test evaluate_resilience(TransientAttenuation(), mpm).value ≈
            first_step_attenuation(mpm)
        @test evaluate_resilience(TransientInertia(; mode = :upper), prob).value ≈
            upper_inertia(mpm)
        @test evaluate_resilience(TransientInertia(; mode = :lower), prob).value ≈
            lower_inertia(mpm)
        @test evaluate_resilience(TransientInertia(; mode = :case), prob).value ≈
            case_inertia(mpm, prob.n0)

        # PersistenceResilience on stochastic Markov MPMProblem
        A_bad = MatrixProjectionModel([0.0 0.0; 0.3 0.1], [0.0 0.8; 0.0 0.0])
        A_good = MatrixProjectionModel([0.0 0.0; 0.6 0.3], [0.0 2.5; 0.0 0.0])
        env = MarkovEnvironment([0.7 0.3; 0.4 0.6])
        sprob = MPMProblem([A_good, A_bad], env, [10.0, 10.0], (0, 20))
        rp = evaluate_resilience(
            PersistenceResilience(; horizon = 15, threshold = 2.0), sprob;
            n_reps = 40, rng = Xoshiro(12)
        )
        @test rp isa ResilienceEstimate
        @test rp.endpoint == :persistence_probability
        @test 0.0 <= rp.value <= 1.0
        @test rp.horizon == 15.0
        @test haskey(rp.metadata, :se)
        @test rp.metadata[:se] ≈
            sqrt(rp.metadata.prob_extinct * (1.0 - rp.metadata.prob_extinct) / 40)
        @test rp.metadata[:method] == :mc

        # Seeded default reproducibility (no explicit rng required)
        rp_def1 = evaluate_resilience(
            PersistenceResilience(; horizon = 15, threshold = 2.0), sprob;
            n_reps = 40
        )
        rp_def2 = evaluate_resilience(
            PersistenceResilience(; horizon = 15, threshold = 2.0), sprob;
            n_reps = 40
        )
        @test rp_def1.value == rp_def2.value
        @test rp_def1.metadata[:se] == rp_def2.metadata[:se]
        @test rp_def1.metadata[:prob_extinct] == rp_def2.metadata[:prob_extinct]

        # PersistenceResilience with exact PGF on Demographic MPMProblem (threshold = 1.0)
        dprob = MPMProblem(Demographic(), A_bad, [3, 2], (0, 20))
        rp_auto = evaluate_resilience(
            PersistenceResilience(; horizon = 10, threshold = 1.0), dprob
        )
        rp_pgf = evaluate_resilience(
            PersistenceResilience(; horizon = 10, threshold = 1.0), dprob;
            method = :pgf
        )
        qe_ref = quasi_extinction(
            remake(dprob; tspan = (0, 10)); threshold = 1.0, method = :pgf
        )
        @test rp_auto.value == 1.0 - qe_ref.prob_extinct
        @test rp_auto.metadata[:se] == 0.0
        @test rp_auto.metadata[:method] == :pgf
        @test rp_auto.metadata[:n_reps] == 0
        @test rp_pgf.value == rp_auto.value
        @test rp_pgf.metadata[:se] == 0.0

        # Explicit method = :mc on the same problem records nonzero SE when 0 < p < 1
        rp_mc = evaluate_resilience(
            PersistenceResilience(; horizon = 10, threshold = 1.0), dprob;
            method = :mc, n_reps = 200, rng = Xoshiro(77)
        )
        @test rp_mc.metadata[:method] == :mc
        @test rp_mc.metadata[:n_reps] == 200
        @test rp_mc.metadata[:se] ≈
            sqrt(rp_mc.metadata.prob_extinct * (1.0 - rp_mc.metadata.prob_extinct) / 200)

        # Non-absorbing threshold uses MC under :auto, throws under explicit :pgf
        rp_na = evaluate_resilience(
            PersistenceResilience(; horizon = 10, threshold = 5.0), dprob;
            n_reps = 50
        )
        @test rp_na.metadata[:method] == :mc
        @test haskey(rp_na.metadata, :se)
        @test_throws ArgumentError evaluate_resilience(
            PersistenceResilience(; horizon = 10, threshold = 5.0), dprob;
            method = :pgf
        )
        @test_throws ArgumentError evaluate_resilience(
            PersistenceResilience(; horizon = 10, threshold = 1.0), sprob;
            method = :pgf
        )
        @test_throws ArgumentError evaluate_resilience(
            PersistenceResilience(; horizon = 10, threshold = 1.0), dprob;
            method = :invalid
        )

        # Demographic effective_size calibration:
        # 1) Stationary Wright-Fisher (U = [0], R = [1]) => Ne,V = Ne,I = Ne,lambda = N
        wf = MatrixProjectionModel(fill(0.0, 1, 1), fill(1.0, 1, 1))
        @test effective_size(VarianceEffectiveSize(), wf; N = 500.0).value ≈ 500.0
        @test effective_size(InbreedingEffectiveSize(), wf; N = 500.0).value ≈ 500.0
        @test effective_size(EigenvalueEffectiveSize(), wf; N = 500.0).value ≈ 500.0
        est_prop = effective_size(ProportionalEffectiveSize(0.2), prob)
        @test est_prop.value ≈ 20.0
        @test est_prop.source == :imposed

        # 2) Stationary Moran-like overlapping generations (U = [s], R = [1-s]) => Ne = N / (1 + s)
        s = 0.8
        moran = MatrixProjectionModel(fill(s, 1, 1), fill(1.0 - s, 1, 1))
        @test effective_size(VarianceEffectiveSize(), moran; N = 180.0).value ≈
            180.0 / (1.0 + s) atol = 1.0e-10
        @test effective_size(InbreedingEffectiveSize(), moran; N = 180.0).value ≈
            180.0 / (1.0 + s) atol = 1.0e-10

        # 3) Growing population (λ > 1): Ne,V > Ne,I (Crow & Denniston 1988)
        ne_v = effective_size(VarianceEffectiveSize(), prob)
        ne_i = effective_size(InbreedingEffectiveSize(), prob)
        ne_l = effective_size(EigenvalueEffectiveSize(), prob)
        @test ne_v isa EffectiveSizeEstimate
        @test ne_v.source == :analytical
        @test ne_l.timescale == :multi_generation
        @test lambda(mpm) > 1.0
        @test ne_v.value > ne_i.value > 0.0
    end
end
