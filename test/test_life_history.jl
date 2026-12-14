@testset "Life History" begin
    U = [0.0 0.0 0.0; 0.5 0.3 0.0; 0.0 0.4 0.2]
    F = [0.0 0.5 3.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    A = U .+ F

    @testset "life_expect_mean" begin
        le = life_expect_mean(U)
        @test le > 0
        @test isfinite(le)
        # Different starting stages
        le2 = life_expect_mean(U; start = 2)
        @test le2 > 0
    end

    @testset "life_expect_var" begin
        v = life_expect_var(U)
        @test v > 0 || v ≈ 0  # Variance is non-negative
        @test isfinite(v)
    end

    @testset "mature_prob" begin
        prob = mature_prob(U, F)
        @test 0 <= prob <= 1
    end

    @testset "mature_age" begin
        age = mature_age(U, F)
        @test age >= 0
        @test isfinite(age)
    end

    @testset "net_repro_rate life-table truncation" begin
        # seedling -> adult (0.3), adult survival 0.5, fecundity 3.6: R0 = 0.3 * 3.6 / (1 - 0.5)
        U2 = [0.0 0.0; 0.3 0.5]
        F2 = [0.0 3.6; 0.0 0.0]
        # default method is now exact :fundamental
        @test net_repro_rate(U2, F2) ≈ 2.16
        @test net_repro_rate(U2, F2; method = :fundamental) ≈ 2.16
        # explicit :generation life-table approximation stops once lx < 0.01 (seven ages here)
        @test net_repro_rate(U2, F2; method = :generation, lx_crit = 0.01) ≈ 2.16 * (1 - 0.5^6)
        @test net_repro_rate(U2, F2; method = :generation, lx_crit = 1.0e-14) ≈ 2.16 atol = 1.0e-12
        @test net_repro_rate(U2, F2; method = :generation, lx_crit = 0.0, xmax = 3) ≈
            3.6 * (0.3 + 0.15 + 0.075)
        @test net_repro_rate(U2, F2; method = :fundamental, lx_crit = 0.5) ≈ 2.16
    end

    @testset "net_repro_rate" begin
        R0 = net_repro_rate(U, F; method = :generation)
        @test R0 >= 0
        @test isfinite(R0)

        R0_fund = net_repro_rate(U, F; method = :fundamental)
        @test R0_fund >= 0
        # Both methods should give similar results
        @test R0 ≈ R0_fund atol = 0.5

        # Multi-stage recruitment (offspring enter both stage 1 via sexual reproduction
        # and stage 2 via clonal/direct recruitment): R0 = ρ(R * N), NOT (R * N)[1, 1]
        U_ms = [
            0.1 0.0 0.0;
            0.5 0.2 0.0;
            0.0 0.4 0.3
        ]
        R_ms = [
            0.0 0.4 2.0;
            0.0 0.3 0.8;
            0.0 0.0 0.0
        ]
        N_ms = inv(I - U_ms)
        RN = R_ms * N_ms
        R0_ms = net_repro_rate(U_ms, R_ms; method = :fundamental)
        @test R0_ms ≈ maximum(abs, eigvals(RN)) atol = 1.0e-12
        @test R0_ms > RN[1, 1] + 0.1  # Strictly larger than single-entry (R*N)[1,1]
        # Fundamental theorem of demography: λ(U + R / R0) == 1.0
        @test lambda(U_ms .+ R_ms ./ R0_ms) ≈ 1.0 atol = 1.0e-10
    end

    @testset "gen_time" begin
        T_R0 = gen_time(U, F; method = :R0)
        @test T_R0 > 0
        @test isfinite(T_R0)

        T_cohort = gen_time(U, F; method = :cohort)
        @test T_cohort > 0
        @test isfinite(T_cohort)

        T_age_diff = gen_time(U, F; method = :age_diff)
        @test T_age_diff > 0
        @test isfinite(T_age_diff)
    end

    @testset "longevity" begin
        l = longevity(U)
        @test l > 0
        @test l <= 1001  # Bounded by xmax
    end

    @testset "entropy_k" begin
        lx = mpm_to_lx(U)
        H = entropy_k(lx)
        @test H >= 0
        @test isfinite(H)

        H_age = entropy_k_age(U)
        @test H_age >= 0
    end

    @testset "entropy_d" begin
        lx = mpm_to_lx(U)
        mx = mpm_to_mx(U, F)
        s = entropy_d(lx, mx)
        @test s >= 0
        @test isfinite(s)
    end

    @testset "shape_surv" begin
        lx = mpm_to_lx(U)
        s = shape_surv(lx)
        @test -0.5 <= s <= 0.5

        # MatrixProjectionModels-004: constant mortality (Type II) gives shape_surv == 0
        lx_const = [0.8^k for k in 0:20]
        @test shape_surv(lx_const) ≈ 0.0 atol = 1.0e-12
        # Type I (senescence) > 0, Type III (early mortality) < 0
        lx_type1 = [1.0, 0.99, 0.97, 0.9, 0.7, 0.3, 0.05]
        lx_type3 = [1.0, 0.2, 0.1, 0.07, 0.055, 0.045, 0.04]
        @test shape_surv(lx_type1) > 0.0
        @test shape_surv(lx_type3) < 0.0
    end

    @testset "shape_rep" begin
        s = shape_rep(U, F)
        @test -0.5 <= s <= 0.5

        # MatrixProjectionModels-003: late reproduction positive, early reproduction negative
        U_10 = zeros(10, 10)
        for i in 1:9
            U_10[i + 1, i] = 0.9
        end
        F_late = zeros(10, 10); F_late[1, 9] = 5.0; F_late[1, 10] = 5.0
        F_early = zeros(10, 10); F_early[1, 1] = 5.0; F_early[1, 2] = 5.0
        @test shape_rep(U_10, F_late) > 0.2
        @test shape_rep(U_10, F_early) < -0.2
    end

    @testset "mature_distrib" begin
        r_stages = repro_stages(F)
        dist = mature_distrib(U; repro_stages = r_stages)
        @test length(dist) == 3
        @test sum(dist) ≈ 1.0 atol = 1.0e-6
    end

    @testset "Closed-form regression: asymmetric 2-stage and 3-stage matrices" begin
        # Asymmetric 2-stage Lefkovitch: N = [1 0; 2.5 5]
        U_a2 = [0.0 0.0; 0.5 0.8]
        F_a2 = [0.0 3.6; 0.0 0.0]
        # Column sums: start=1 -> 1 + 2.5 = 3.5 (NOT row sum 1.0!); start=2 -> 5.0 (NOT 7.5!)
        @test life_expect_mean(U_a2; start = 1) ≈ 3.5 atol = 1.0e-12
        @test life_expect_mean(U_a2; start = 2) ≈ 5.0 atol = 1.0e-12
        # Variance: start=1 -> 16.25; start=2 -> 0.8 / 0.2^2 = 20.0
        @test life_expect_var(U_a2; start = 1) ≈ 16.25 atol = 1.0e-12
        @test life_expect_var(U_a2; start = 2) ≈ 20.0 atol = 1.0e-12
        # Maturity age: start=1 -> 1.0; start=2 (already reproductive) -> 0.0
        @test mature_age(U_a2, F_a2; start = 1) ≈ 1.0 atol = 1.0e-12
        @test mature_age(U_a2, F_a2; start = 2) == 0.0
        # Exact R0 = 0.5 * 3.6 / (1 - 0.8) = 9.0; λ = 1.8
        @test net_repro_rate(U_a2, F_a2) ≈ 9.0 atol = 1.0e-12
        @test gen_time(U_a2, F_a2; method = :R0) ≈ log(9.0) / log(1.8) atol = 1.0e-12
        @test gen_time(U_a2, F_a2; method = :cohort) ≈ 5.0 atol = 1.0e-12
        # MatrixProjectionModels-002: Bienvenu & Legendre (2015) / Rage age_diff = λ v'w / v'Fw = 2.8
        @test gen_time(U_a2, F_a2; method = :age_diff) ≈ 2.8 atol = 1.0e-12

        # Asymmetric 3-stage Lefkovitch (2 non-reproductive stages + 1 reproductive adult)
        # U_nr = [0 0; 0.4 0.5] => N_nr = [1.0 0.0; 0.8 2.0]
        # N = [1.0 0.0 0.0; 0.8 2.0 0.0; 1.2 3.0 5.0]
        U_a3 = [
            0.0 0.0 0.0;
            0.4 0.5 0.0;
            0.0 0.3 0.8
        ]
        F_a3 = [
            0.0 0.0 5.0;
            0.0 0.0 0.0;
            0.0 0.0 0.0
        ]
        @test life_expect_mean(U_a3; start = 1) ≈ 3.0 atol = 1.0e-12
        @test life_expect_mean(U_a3; start = 2) ≈ 5.0 atol = 1.0e-12
        @test life_expect_mean(U_a3; start = 3) ≈ 5.0 atol = 1.0e-12
        # N_nr column sums: start=1 -> 1.0 + 0.8 = 1.8 (NOT 1.0!); start=2 -> 2.0 (NOT 2.8!)
        @test mature_age(U_a3, F_a3; start = 1) ≈ 1.8 atol = 1.0e-12
        @test mature_age(U_a3, F_a3; start = 2) ≈ 2.0 atol = 1.0e-12
        @test mature_age(U_a3, F_a3; start = 3) == 0.0

        # Exact 3-stage Leslie matrix (no stasis):
        # lx = [1.0, 0.5, 0.2, 0.0], mx = [0.0, 1.0, 4.0, 0.0]
        U_les = [
            0.0 0.0 0.0;
            0.5 0.0 0.0;
            0.0 0.4 0.0
        ]
        F_les = [
            0.0 1.0 4.0;
            0.0 0.0 0.0;
            0.0 0.0 0.0
        ]
        # Lifetime η_1: P(η=1)=0.5, P(η=2)=0.3, P(η=3)=0.2
        # E[η_1] = 1.7, E[η_1^2] = 0.5 + 1.2 + 1.8 = 3.5, Var(η_1) = 3.5 - 1.7^2 = 0.61
        @test life_expect_mean(U_les; start = 1) ≈ 1.7 atol = 1.0e-12
        @test life_expect_var(U_les; start = 1) ≈ 0.61 atol = 1.0e-12
        @test life_expect_mean(U_les; start = 2) ≈ 1.4 atol = 1.0e-12
        @test life_expect_var(U_les; start = 2) ≈ 0.24 atol = 1.0e-12
        @test life_expect_mean(U_les; start = 3) ≈ 1.0 atol = 1.0e-12
        @test life_expect_var(U_les; start = 3) ≈ 0.0 atol = 1.0e-12
        # R0 = 0.5 * 1.0 + 0.2 * 4.0 = 1.3; T_cohort = (1*0.5 + 2*0.8) / 1.3 = 2.1 / 1.3
        λ_les = lambda(U_les .+ F_les)
        @test net_repro_rate(U_les, F_les) ≈ 1.3 atol = 1.0e-12
        @test gen_time(U_les, F_les; method = :R0) ≈ log(1.3) / log(λ_les) atol = 1.0e-12
        @test gen_time(U_les, F_les; method = :cohort) ≈ 2.1 / 1.3 atol = 1.0e-12
        @test gen_time(U_les, F_les; method = :age_diff) ≈
            1.0 + (1 * 0.5 * λ_les^(-1) + 2 * 0.8 * λ_les^(-2)) /
            (0.5 * λ_les^(-1) + 0.8 * λ_les^(-2)) atol = 1.0e-12

        # Cross-check exact fundamental-matrix gen_time (:cohort and :age_diff) against
        # explicit xmax=5000, lx_crit=0.0 series for all starting stages
        λ_a3 = lambda(U_a3 .+ F_a3)
        for s in 1:3
            v = zeros(3)
            v[s] = 1.0
            r0_sum = 0.0
            num_c = 0.0
            num_a = 0.0
            den_a = 0.0
            for x in 0:5000
                lxmx = sum(F_a3 * v)
                r0_sum += lxmx
                num_c += x * lxmx
                w = lxmx * λ_a3^(-x)
                num_a += (x + 1) * w
                den_a += w
                v = U_a3 * v
            end
            @test gen_time(U_a3, F_a3; start = s, method = :cohort) ≈ num_c / r0_sum atol = 1.0e-12
            @test gen_time(U_a3, F_a3; start = s, method = :age_diff) ≈ num_a / den_a atol = 1.0e-12
        end
    end

    @testset "Long-lived canopy tree regression (Quercus robur)" begin
        U_oak = [
            0.0 0.0 0.0 0.0;
            0.18 0.3 0.0 0.0;
            0.0 0.048 0.86 0.0;
            0.0 0.0 0.06 0.985
        ]
        F_oak = zeros(4, 4)
        F_oak[1, 4] = 4.5

        λ_oak = lambda(U_oak .+ F_oak)
        R0_oak = net_repro_rate(U_oak, F_oak)
        T_R0 = gen_time(U_oak, F_oak; method = :R0)
        T_cohort = gen_time(U_oak, F_oak; method = :cohort)
        T_age_diff = gen_time(U_oak, F_oak; method = :age_diff)

        @test λ_oak > 1.0
        @test R0_oak > 1.0
        @test R0_oak ≈ 1.586938775510204 atol = 1.0e-12
        @test isfinite(T_R0) && T_R0 > 0
        @test isfinite(T_cohort) && T_cohort > 0
        @test isfinite(T_age_diff) && T_age_diff > 0
        @test T_R0 ≈ log(R0_oak) / log(λ_oak) atol = 1.0e-12
        @test T_cohort ≈ 1580 / 21 atol = 1.0e-11
        @test T_age_diff < T_R0 < T_cohort

        # Verify :age_diff against explicit (x+1) * λ^(-x) * lx * mx series (Bienvenu-Legendre) to < 1e-12
        v = [1.0, 0.0, 0.0, 0.0]
        num_a = 0.0
        den_a = 0.0
        for x in 0:5000
            lxmx = sum(F_oak * v)
            w = lxmx * λ_oak^(-x)
            num_a += (x + 1) * w
            den_a += w
            v = U_oak * v
        end
        @test T_age_diff ≈ num_a / den_a atol = 1.0e-12

        # Adult canopy life expectancy is 1 / (1 - 0.985) = 200 / 3 years
        @test life_expect_mean(U_oak; start = 4) ≈ 200 / 3 atol = 1.0e-11
        @test life_expect_mean(U_oak; start = 1) ≈
            1.0 + 9 / 35 + (0.048 * 9 / 35) / 0.14 +
            (0.06 * 0.048 * 9 / 35) / (0.14 * 0.015) atol = 1.0e-11
        @test mature_age(U_oak, F_oak; start = 1) ≈
            1.0 + 9 / 35 + (0.048 * 9 / 35) / 0.14 atol = 1.0e-11
    end
end
