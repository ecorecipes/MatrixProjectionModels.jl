using CSV
using DataFrames
using Downloads
using RData

@testset "CompadreExt" begin
    ext = Base.get_extension(MatrixProjectionModels, :MatrixProjectionModelsCompadreExt)
    @test ext !== nothing

    # Realistic synthetic COMPADRE fixture covering multiple plant life histories:
    # 1. Tree (3 stages: propagule seed bank, active sapling, active adult; clonal C = 0)
    U1 = [
        0.2 0.0 0.0;
        0.3 0.4 0.0;
        0.0 0.4 0.8
    ]
    F1 = [
        0.0 0.0 5.0;
        0.0 0.0 0.0;
        0.0 0.0 0.0
    ]
    C1 = zeros(3, 3)
    A1 = U1 .+ F1 .+ C1
    sc1 = [
        StageClass(PropaguleStage, "seed", 1),
        StageClass(ActiveStage, "sapling", 2),
        StageClass(ActiveStage, "adult", 3),
    ]

    # 2. Tree replicate 2 (same species/pop, slightly higher survival)
    U2 = [
        0.25 0.0 0.0;
        0.35 0.45 0.0;
        0.0 0.45 0.82
    ]
    F2 = [
        0.0 0.0 6.0;
        0.0 0.0 0.0;
        0.0 0.0 0.0
    ]
    C2 = zeros(3, 3)
    A2 = U2 .+ F2 .+ C2
    sc2 = copy(sc1)

    # 3. Dormant orchid (3 stages: dormant rhizome, vegetative active, flowering active; clonal C > 0)
    U3 = [
        0.4 0.1 0.05;
        0.3 0.4 0.15;
        0.0 0.3 0.5
    ]
    F3 = [
        0.0 0.0 2.0;
        0.0 0.0 0.0;
        0.0 0.0 0.0
    ]
    C3 = [
        0.0 0.0 0.0;
        0.0 0.1 0.2;
        0.0 0.0 0.0
    ]
    A3 = U3 .+ F3 .+ C3
    sc3 = [
        StageClass(DormantStage, "dormant", 1),
        StageClass(ActiveStage, "vegetative", 2),
        StageClass(ActiveStage, "flowering", 3),
    ]

    # 4. Problematic entry (NaN in F, survival >= 1 in col 2, A != U+F+C)
    U4 = [
        0.5 0.6 0.0;
        0.3 0.5 0.0;
        0.0 0.0 0.4
    ]
    F4 = [
        0.0 NaN 1.0;
        0.0 0.0 0.0;
        0.0 0.0 0.0
    ]
    C4 = zeros(3, 3)
    A4 = [
        0.5 0.6 1.5;
        0.3 0.5 0.0;
        0.0 0.0 0.4
    ]
    sc4 = [
        StageClass(ActiveStage, "small", 1),
        StageClass(ActiveStage, "medium", 2),
        StageClass(ActiveStage, "large", 3),
    ]

    meta = DataFrame(
        MatrixID = ["C001", "C002", "C003", "C004"],
        SpeciesAuthor = [
            "Quercus_robur", "Quercus_robur", "Orchis_purpurea",
            "Bad_species",
        ],
        OrganismType = ["Tree", "Tree", "Herbaceous perennial", "Shrub"],
        MatrixPopulation = ["PopA", "PopA", "PopB", "PopC"],
        MatrixStartYear = [2018, 2019, 2020, 2021]
    )

    cdb = cdb_build_cdb(
        [A1, A2, A3, A4], [U1, U2, U3, U4],
        [F1, F2, F3, F4], [C1, C2, C3, C4];
        metadata = meta,
        stage_classes = [sc1, sc2, sc3, sc4],
        version = "6.25.0", db_type = :compadre
    )

    @test cdb isa AbstractCompadreDB
    @test nrow(cdb) == 4
    @test length(cdb) == 4
    @test cdb.version == "6.25.0"
    @test cdb.db_type == :compadre
    @test occursin("COMPADRE", sprint(show, cdb))

    @testset "Build overloads" begin
        mpms = [
            MatrixProjectionModel(U1, F1, C1; stages = sc1),
            MatrixProjectionModel(U3, F3, C3; stages = sc3),
        ]
        cdb_mpm = cdb_build_cdb(meta[[1, 3], :], mpms)
        @test nrow(cdb_mpm) == 2
        @test cdb_matA(cdb_mpm)[1] ≈ A1
        @test cdb_matC(cdb_mpm)[2] ≈ C3

        cdb_nometa = cdb_build_cdb(mpms)
        @test nrow(cdb_nometa) == 2
        @test cdb_id(cdb_nometa) == ["MPM_1", "MPM_2"]
    end

    @testset "Accessors" begin
        @test length(cdb_matA(cdb)) == 4
        @test cdb_matA(cdb)[1] ≈ A1
        @test cdb_matU(cdb)[2] ≈ U2
        @test cdb_matF(cdb)[3] ≈ F3
        @test cdb_matC(cdb)[3] ≈ C3

        md = cdb_metadata(cdb)
        @test md isa DataFrame
        @test !("mat" in names(md))
        @test nrow(md) == 4
        @test md.SpeciesAuthor == meta.SpeciesAuthor

        @test cdb_id(cdb) == ["C001", "C002", "C003", "C004"]
        group_ids = cdb_id(cdb, [:SpeciesAuthor, :MatrixPopulation])
        @test group_ids == [1, 1, 2, 3]
        @test cdb_id(cdb, :OrganismType) == [1, 1, 2, 3]

        # Property forwarding to metadata columns
        @test cdb.OrganismType == ["Tree", "Tree", "Herbaceous perennial", "Shrub"]
    end

    @testset "Quality flags" begin
        flagged = cdb_flag(cdb)
        @test flagged isa AbstractCompadreDB
        @test flagged.check_NA_A == [false, false, false, false]
        @test flagged.check_NA_F == [false, false, false, true]
        @test flagged.check_zero_U == [false, false, false, false]
        @test flagged.check_singular_U == [false, false, false, false]
        @test flagged.check_component_sum == [true, true, true, false]
        @test flagged.check_surv_gte_1 == [false, false, false, true]
        @test flagged.check_ergodic[1:3] == [true, true, true]
        @test flagged.check_irreducible[1:3] == [true, true, true]
        @test flagged.check_primitive[1:3] == [true, true, true]

        flag_df = cdb_flag(cdb; return_db = false)
        @test flag_df isa DataFrame
        @test nrow(flag_df) == 4
        @test "check_NA_F" in names(flag_df)

        # Singular U (absorbing stage with survival = 1.0 -> det(I - U) == 0)
        U_sing = [1.0 0.0; 0.0 0.5]
        F_sing = [0.0 1.0; 0.0 0.0]
        cdb_sing = cdb_build_cdb([MatrixProjectionModel(U_sing, F_sing)])
        f_sing = cdb_flag(cdb_sing)
        @test f_sing.check_singular_U == [true]
        @test f_sing.check_surv_gte_1 == [true]
    end

    @testset "Stage queries" begin
        @test mpm_has_prop(cdb) == BitVector([true, true, false, false])
        @test mpm_has_active(cdb) == BitVector([true, true, true, true])
        @test mpm_has_dorm(cdb) == BitVector([false, false, true, false])
        @test mpm_first_active(cdb) == [2, 2, 2, 1]

        # Single MPM queries (explicit stages and fallback inference)
        m1 = MatrixProjectionModel(U1, F1, C1; stages = sc1)
        @test mpm_has_prop(m1) == true
        @test mpm_has_dorm(m1) == false
        @test mpm_has_active(m1) == true
        @test mpm_first_active(m1) == 2

        m_inferred = MatrixProjectionModel(U1, F1, C1)
        @test mpm_has_prop(m_inferred) == true
        @test mpm_first_active(m_inferred) == 2
    end

    @testset "Subsetting, rbind, flatten, collapse" begin
        # Table-level predicate (matching vignette syntax)
        trees = cdb_subset(cdb, d -> d.OrganismType .== "Tree")
        @test nrow(trees) == 2
        @test cdb_id(trees) == ["C001", "C002"]

        # Row-wise predicate
        orchid = cdb_subset(cdb, r -> r.SpeciesAuthor == "Orchis_purpurea")
        @test nrow(orchid) == 1
        @test cdb_id(orchid) == ["C003"]

        # Pair predicate & index subset
        clean = cdb_subset(
            cdb_flag(cdb), :check_NA_F => ==(false),
            :check_component_sum => ==(true)
        )
        @test nrow(clean) == 3
        @test nrow(cdb_subset(cdb, [1, 3])) == 2

        # rbind
        rejoined = cdb_rbind(trees, orchid)
        @test nrow(rejoined) == 3
        @test cdb_id(rejoined) == ["C001", "C002", "C003"]

        # flatten
        flat = cdb_flatten(clean)
        @test flat isa DataFrame
        @test !("mat" in names(flat))
        @test all(
            c in names(flat)
                for c in (
                    "matA", "matU", "matF", "matC",
                    "matrixClassOrganized", "matrixClassAuthor", "matrixClassNumber",
                )
        )
        @test flat.matrixClassOrganized[1] == "prop|active|active"

        # Stage collapse across database preserves lambda to < 1e-10
        coll_stages = cdb_collapse(clean, [[1, 2], [3]])
        @test nrow(coll_stages) == 3
        @test all(coll_stages.MatrixDimension .== 2)
        for i in 1:3
            @test lambda(cdb_matA(coll_stages)[i]) ≈ lambda(cdb_matA(clean)[i]) atol = 1.0e-10
        end

        # Row collapse by metadata column (Rcompadre::cdb_collapse)
        coll_rows = cdb_collapse(clean, [:SpeciesAuthor, :MatrixPopulation])
        @test nrow(coll_rows) == 2
        q_idx = findfirst(==("Quercus_robur"), coll_rows.SpeciesAuthor)
        @test cdb_matA(coll_rows)[q_idx] ≈ 0.5 .* (A1 .+ A2) atol = 1.0e-12
    end

    @testset "Summary statistics" begin
        trees = cdb_subset(cdb, [1, 2])
        As = cdb_matA(trees)
        @test mpm_mean(As) ≈ 0.5 .* (A1 .+ A2) atol = 1.0e-12
        @test mpm_median(As) ≈ 0.5 .* (A1 .+ A2) atol = 1.0e-12
        @test mpm_sd(As) ≈ abs.(A2 .- A1) ./ sqrt(2) atol = 1.0e-12

        cm_mean = mpm_mean(trees)
        @test cm_mean.matA ≈ 0.5 .* (A1 .+ A2) atol = 1.0e-12
        @test cm_mean.matU ≈ 0.5 .* (U1 .+ U2) atol = 1.0e-12

        mpms = [MatrixProjectionModel(U1, F1, C1), MatrixProjectionModel(U2, F2, C2)]
        @test mpm_mean(mpms).A ≈ 0.5 .* (A1 .+ A2) atol = 1.0e-12
        @test mpm_median(mpms).F ≈ 0.5 .* (F1 .+ F2) atol = 1.0e-12
        @test mpm_sd(mpms).U ≈ abs.(U2 .- U1) ./ sqrt(2) atol = 1.0e-12

        # na_rm handling
        @test isnan(mpm_mean([F1, F4])[1, 2])
        @test mpm_mean([F1, F4]; na_rm = true)[1, 2] ≈ F1[1, 2]
    end

    @testset "I/O round-trips (JSON, TOML, CSV, directory, JLD2) and cdb_fetch" begin
        clean = cdb_subset(cdb, [1, 2, 3])
        mktempdir() do tmp
            # JSON (including NaN entry test on full cdb)
            json_path = joinpath(tmp, "compadre.json")
            cdb_save(cdb, json_path)
            loaded_json = cdb_load(json_path)
            @test nrow(loaded_json) == 4
            @test loaded_json.version == "6.25.0"
            @test loaded_json.db_type == :compadre
            @test cdb_matA(loaded_json)[1] ≈ A1 atol = 1.0e-12
            @test isnan(cdb_matF(loaded_json)[4][1, 2])
            @test mpm_has_dorm(loaded_json) == mpm_has_dorm(cdb)

            # TOML
            toml_path = joinpath(tmp, "compadre.toml")
            cdb_save(clean, toml_path)
            loaded_toml = cdb_load(toml_path)
            @test nrow(loaded_toml) == 3
            @test cdb_matA(loaded_toml)[3] ≈ A3 atol = 1.0e-12
            @test cdb_matC(loaded_toml)[3] ≈ C3 atol = 1.0e-12
            @test mpm_first_active(loaded_toml) == [2, 2, 2]

            # Flattened CSV
            csv_path = joinpath(tmp, "compadre.csv")
            cdb_save(clean, csv_path)
            loaded_csv = cdb_load(csv_path)
            @test nrow(loaded_csv) == 3
            @test cdb_matA(loaded_csv)[2] ≈ A2 atol = 1.0e-12
            @test cdb_matU(loaded_csv)[1] ≈ U1 atol = 1.0e-12
            @test mpm_has_prop(loaded_csv) == BitVector([true, true, false])

            # Directory bundle (metadata.csv + matrices.json + info.toml)
            dir_path = joinpath(tmp, "compadre_bundle")
            cdb_save(clean, dir_path)
            @test isfile(joinpath(dir_path, "metadata.csv"))
            @test isfile(joinpath(dir_path, "matrices.json"))
            @test isfile(joinpath(dir_path, "info.toml"))
            loaded_dir = cdb_load(dir_path)
            @test nrow(loaded_dir) == 3
            @test loaded_dir.version == "6.25.0"
            @test cdb_matA(loaded_dir)[3] ≈ A3 atol = 1.0e-12

            # JLD2
            jld2_path = joinpath(tmp, "compadre.jld2")
            cdb_save(clean, jld2_path)
            loaded_jld2 = cdb_load(jld2_path)
            @test nrow(loaded_jld2) == 3
            @test cdb_matA(loaded_jld2)[1] ≈ A1 atol = 1.0e-12
            @test mpm_has_dorm(loaded_jld2) == BitVector([false, false, true])

            # cdb_fetch offline local path & file:// URL & destination cache
            fetched_local = cdb_fetch(json_path)
            @test nrow(fetched_local) == 4
            fetched_file_url = cdb_fetch("file://" * toml_path)
            @test nrow(fetched_file_url) == 3
            fetched_cached = cdb_fetch(:compadre; destination = json_path, force = false)
            @test nrow(fetched_cached) == 4
            @test_throws ArgumentError cdb_fetch(:invalid_db)
            @test_throws ArgumentError cdb_fetch(joinpath(tmp, "nonexistent.json"))
        end
    end
end
