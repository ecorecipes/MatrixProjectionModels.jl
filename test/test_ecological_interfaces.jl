using EcologicalInterfaces

@testset "EcologicalInterfaces Adapter" begin
    U = [0.2 0.0 0.0;
         0.5 0.4 0.0;
         0.0 0.4 0.7]
    F = [0.0 0.3 2.5;
         0.0 0.0 0.0;
         0.0 0.0 0.0]
    C = zeros(3, 3)
    mpm = MatrixProjectionModel(U, F, C; stage_names=[:juvenile, :subadult, :adult])
    n0 = [40.0, 20.0, 10.0]
    prob = MPMProblem(mpm, n0, (0, 10))

    @testset "with_parameters (non-mutating)" begin
        orig_U = copy(mpm.U)
        orig_F = copy(mpm.F)

        p_scaled = EcologicalInterfaces.with_parameters(prob,
                                                        (; survival_scale=0.8,
                                                         fecundity_scale=1.2))
        @test mpm.U == orig_U
        @test mpm.F == orig_F
        @test p_scaled.matrix.U ≈ 0.8 .* U
        @test p_scaled.matrix.F ≈ 1.2 .* F
        @test p_scaled.matrix.A ≈ 0.8 .* U .+ 1.2 .* F

        # Direct matrix / nothing / empty NamedTuple
        @test EcologicalInterfaces.with_parameters(prob, nothing) === prob
        @test EcologicalInterfaces.with_parameters(prob, (;)) === prob
        mpm2 = MatrixProjectionModel(0.5 .* U, 1.5 .* F)
        p_rep = EcologicalInterfaces.with_parameters(prob, mpm2)
        @test p_rep.matrix.A ≈ mpm2.A
    end

    @testset "apply_action" begin
        # Nothing and NoIntervention leave problem unchanged
        @test EcologicalInterfaces.apply_action(prob, nothing) === prob
        @test EcologicalInterfaces.apply_action(prob, no_intervention) === prob

        # Harvest fraction reduces transition columns by (1 - h)
        p_harv = EcologicalInterfaces.apply_action(prob, (; harvest=0.25))
        @test p_harv.matrix.A ≈ 0.75 .* mpm.A
        @test p_harv.matrix.U ≈ 0.75 .* mpm.U
        @test prob.matrix.A == mpm.A  # non-mutating

        # Stage-specific harvest vector
        p_harv_vec = EcologicalInterfaces.apply_action(prob,
                                                       (; harvest_fraction=[0.0, 0.1, 0.5]))
        @test p_harv_vec.matrix.A[:, 1] ≈ mpm.A[:, 1]
        @test p_harv_vec.matrix.A[:, 2] ≈ 0.9 .* mpm.A[:, 2]
        @test p_harv_vec.matrix.A[:, 3] ≈ 0.5 .* mpm.A[:, 3]
        @test_throws ArgumentError EcologicalInterfaces.apply_action(prob, (; harvest=1.2))

        # Supplementation: scalar, vector, and stage Pair
        p_supp_s = EcologicalInterfaces.apply_action(prob, (; supplementation=15.0))
        @test p_supp_s.n0 ≈ [55.0, 20.0, 10.0]
        p_supp_v = EcologicalInterfaces.apply_action(prob,
                                                     (; supplementation=[5.0, 10.0, 0.0]))
        @test p_supp_v.n0 ≈ [45.0, 30.0, 10.0]
        p_supp_p = EcologicalInterfaces.apply_action(prob, (; release=3 => 7.0))
        @test p_supp_p.n0 ≈ [40.0, 20.0, 17.0]
        @test prob.n0 == n0  # non-mutating

        # Function action
        p_fn = EcologicalInterfaces.apply_action(prob, pr -> remake(pr; n0=pr.n0 .* 2))
        @test p_fn.n0 ≈ 2.0 .* n0
    end

    @testset "simulate and outcome (deterministic & demographic CRN)" begin
        sol = EcologicalInterfaces.simulate(prob; rng=MersenneTwister(1))
        @test sol isa MPMSolution
        o = EcologicalInterfaces.outcome(prob, sol)
        @test o isa NamedTuple
        @test all(v -> v isa Real && isfinite(v), values(o))
        @test o.final_abundance ≈ sum(sol.u[end])
        @test o.total_abundance ≈ sum(sum(u) for u in sol.u)
        @test o.lambda ≈ lambda(mpm) atol=1e-6
        @test o.juvenile ≈ sol.u[end][1]
        @test o.subadult ≈ sol.u[end][2]
        @test o.adult ≈ sol.u[end][3]
        @test o.quasi_extinct == 0.0

        # 1-arg outcome fallback works too
        o1 = EcologicalInterfaces.outcome(sol)
        @test o1.final_abundance == o.final_abundance
        @test o1.stage_1 == o.juvenile

        # Quasi-extinction triggered under severe harvest
        p_crash = EcologicalInterfaces.apply_action(prob, (; harvest=0.95))
        sol_crash = EcologicalInterfaces.simulate(p_crash; rng=MersenneTwister(1))
        o_crash = EcologicalInterfaces.outcome(p_crash, sol_crash)
        @test o_crash.quasi_extinct == 1.0
        @test all(v -> v isa Real && isfinite(v), values(o_crash))

        # Demographic stochasticity: CRN reproducibility with identical RNG seeds
        dprob = remake(prob; stochasticity=Demographic())
        dsol1 = EcologicalInterfaces.simulate(dprob; rng=MersenneTwister(99))
        dsol2 = EcologicalInterfaces.simulate(dprob; rng=MersenneTwister(99))
        dsol3 = EcologicalInterfaces.simulate(dprob; rng=MersenneTwister(100))
        @test dsol1.u == dsol2.u
        @test dsol1.u != dsol3.u
        do1 = EcologicalInterfaces.outcome(dprob, dsol1)
        @test all(v -> v isa Real && isfinite(v), values(do1))
        @test do1.final_abundance ≈ sum(dsol1.u[end])

        # Full 4-verb decision-analysis pipeline: with_parameters -> apply_action -> simulate -> outcome
        p_draw = EcologicalInterfaces.with_parameters(dprob,
                                                      (; survival_scale=0.95,
                                                       fecundity_scale=1.1))
        p_act = EcologicalInterfaces.apply_action(p_draw,
                                                  (; harvest=0.1,
                                                   supplementation=[5.0, 0.0, 0.0]))
        o_pipe = EcologicalInterfaces.outcome(p_act,
                                              EcologicalInterfaces.simulate(p_act;
                                                                            rng=MersenneTwister(7)))
        @test all(v -> v isa Real && isfinite(v), values(o_pipe))
        @test o_pipe.final_abundance >= 0.0
    end

    @testset "DensityDependent function problem adapter" begin
        dd_fn(n, p, t) = begin
            N = sum(n)
            K = p.K
            s = 1.0 / (1.0 + N / K)
            return [0.0 2.0 * s; 0.5 * s 0.4]
        end
        dd_prob = MPMProblem(DensityDependent(), dd_fn, [10.0, 10.0], (0, 15);
                             p=(; K=100.0))
        dd_p2 = EcologicalInterfaces.with_parameters(dd_prob, (; K=200.0))
        dd_a = EcologicalInterfaces.apply_action(dd_p2, (; harvest=0.1))
        sol_dd = EcologicalInterfaces.simulate(dd_a; rng=MersenneTwister(1))
        o_dd = EcologicalInterfaces.outcome(dd_a, sol_dd)
        @test all(v -> v isa Real && isfinite(v), values(o_dd))
        @test o_dd.final_abundance > 0.0
    end
end
