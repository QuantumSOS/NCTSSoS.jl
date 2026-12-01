using Test, NCTSSoS, JuMP
using LinearAlgebra: Hermitian, eigmin
using LazyArtifacts: Artifacts, artifact_hash

@testset "Hermiferro backend and native Hermitian SOS" begin
    @testset "MOI attributes and zero-time-limit dry run without dlopen" begin
        opt = Hermiferro.Optimizer()
        @test MOI.get(opt, MOI.SolverName()) == "hermiferro (native IPM)"
        @test MOI.get(opt, MOI.RawOptimizerAttribute("engine")) == "ipm"
        @test MOI.get(opt, MOI.RawOptimizerAttribute("block_schur")) === true
        @test MOI.get(opt, MOI.RawOptimizerAttribute("tolerance")) == 1e-9
        @test MOI.get(opt, MOI.RawOptimizerAttribute("max_iterations")) == 200
        @test MOI.get(opt, MOI.Silent()) === false
        MOI.set(opt, MOI.Silent(), true)
        @test MOI.get(opt, MOI.Silent()) === true
        @test MOI.get(opt, MOI.NumberOfThreads()) == 1
        MOI.set(opt, MOI.NumberOfThreads(), 2)
        @test MOI.get(opt, MOI.NumberOfThreads()) == 2
        MOI.set(opt, MOI.NumberOfThreads(), nothing)
        @test MOI.get(opt, MOI.NumberOfThreads()) == 1

        # Native Hermitian and SOC support are advertised statically for default artifacts.
        @test MOI.supports_constraint(opt, MOI.VectorOfVariables, MOI.HermitianPositiveSemidefiniteConeTriangle)
        @test MOI.supports_constraint(opt, MOI.VectorOfVariables, MOI.SecondOrderCone)
        @test NCTSSoS._supports_native_hermitian(Hermiferro.Optimizer)
        @test NCTSSoS._supports_native_hermitian(Hermiferro.SOSOptimizer)
        @test !NCTSSoS._supports_native_hermitian(SOLVER)

        sos_opt = Hermiferro.SOSOptimizer()
        @test MOI.get(sos_opt, MOI.RawOptimizerAttribute("tolerance")) == 1e-9
        @test MOI.get(sos_opt, MOI.RawOptimizerAttribute("block_schur")) === true
        @test MOI.get(sos_opt, MOI.NumberOfThreads()) == max(1, div(Sys.CPU_THREADS, 2))

        # Zero time limit returns TIME_LIMIT without touching a missing library path.
        m = Model(() -> Hermiferro.Optimizer(; library_path="/nonexistent/libhermiferro.so"))
        set_time_limit_sec(m, 0.0)
        @variable(m, x >= 0)
        @objective(m, Min, x)
        optimize!(m)
        @test termination_status(m) == MOI.TIME_LIMIT
        @test result_count(m) == 0
    end

    @testset "Direct JuMP solves (real PSD, native Hermitian PSD, native SOC)" begin
        # 1. Analytic 2x2 real PSD trace minimization: min X11 + X22 s.t. X12 = 1, X ⪰ 0 -> 2.0
        m = Model(Hermiferro.Optimizer)
        set_silent(m)
        @variable(m, X[1:2, 1:2] in PSDCone())
        @constraint(m, X[1, 2] == 1.0)
        @objective(m, Min, X[1, 1] + X[2, 2])
        optimize!(m)
        @test termination_status(m) == MOI.OPTIMAL
        @test objective_value(m) ≈ 2.0 atol = 1e-8
        @test dual_objective_value(m) ≈ 2.0 atol = 1e-8

        # 2. Native complex Hermitian PSD: min H11 + H22 s.t. Im(H12) = 1, H ⪰ 0 -> 2.0
        mh = Model(Hermiferro.Optimizer)
        set_silent(mh)
        @variable(mh, H[1:2, 1:2] in HermitianPSDCone())
        @constraint(mh, imag(H[1, 2]) == 1.0)
        @objective(mh, Min, real(H[1, 1] + H[2, 2]))
        optimize!(mh)
        @test termination_status(mh) == MOI.OPTIMAL
        @test objective_value(mh) ≈ 2.0 atol = 1e-8
        @test eigmin(Hermitian(value.(H))) >= -1e-8

        # 3. Native SecondOrderCone: min t s.t. (t, 3, 4) in SOC -> 5.0
        ms = Model(Hermiferro.Optimizer)
        set_silent(ms)
        @variable(ms, t)
        @constraint(ms, [t, 3.0, 4.0] in SecondOrderCone())
        @objective(ms, Min, t)
        optimize!(ms)
        @test termination_status(ms) == MOI.OPTIMAL
        @test objective_value(ms) ≈ 5.0 atol = 1e-8
    end

    @testset "Auto-detected native Hermitian SOS on complex chiral Pauli chain" begin
        # 4-site open chiral Pauli chain with complex couplings (nonzero imaginary terms).
        reg, (x, y, z) = create_pauli_variables(1:4)
        h = sum(0.4 * x[i] + 0.3 * y[i] - 0.2 * z[i] for i in 1:4) +
            sum(0.5 * (x[i] * y[i + 1] - y[i] * x[i + 1]) + 0.3 * z[i] * z[i + 1] for i in 1:3)
        pop = polyopt(h, reg)

        cfg_hermi = SolverConfig(optimizer=Hermiferro.SOSOptimizer, order=1)
        cfg_cosmo = SolverConfig(optimizer=SOLVER, order=1)

        res_auto = cs_nctssos(pop, cfg_hermi)
        res_complex = cs_nctssos(pop, cfg_hermi; representation=:complex)
        res_real = cs_nctssos(pop, cfg_hermi; representation=:real)
        res_cosmo = cs_nctssos(pop, cfg_cosmo)

        @test res_auto.objective ≈ res_complex.objective atol = 1e-8
        @test res_auto.objective ≈ res_real.objective atol = 1e-8
        @test res_auto.objective ≈ res_cosmo.objective atol = 1e-4

        # Auto-detection uses native HermitianPSDCone (and records sos_moments extractor).
        @test haskey(res_auto.model.ext, :NCTSSoS_sos_moments)
        @test !haskey(res_real.model.ext, :NCTSSoS_sos_moments)
        @test !haskey(res_cosmo.model.ext, :NCTSSoS_sos_moments)
        @test sos_moments(res_real) === nothing

        moments = sos_moments(res_auto)
        @test moments !== nothing
        @test !isempty(moments)
        K = keytype(moments)
        @test abs(moments[NCTSSoS._moment_key(K, one(x[1]))] - 1.0) <= 1e-8

        # Check reconstructed energy matches objective.
        energy = sum(coef * moments[NCTSSoS._moment_key(K, mono)] for (coef, mono) in terms(pop.objective))
        @test real(energy) ≈ res_auto.objective atol = 1e-8
        @test abs(imag(energy)) <= 1e-8
    end

    @testset "Fermionic flux ring with native Hermitian SOS" begin
        # 3-site free-fermion ring with Peierls flux 2pi/3 (complex hopping).
        reg, (a, a_dag) = create_fermionic_variables(1:3)
        phi = 2π / 3
        phase = cis(phi)
        h = sum(-(phase * a_dag[i] * a[mod1(i + 1, 3)] + conj(phase) * a_dag[mod1(i + 1, 3)] * a[i]) for i in 1:3)
        pop = polyopt(h, reg)

        res = cs_nctssos(pop, SolverConfig(optimizer=Hermiferro.SOSOptimizer, order=1))
        @test haskey(res.model.ext, :NCTSSoS_sos_moments)
        # Exact ground-state energy of 3-site free-fermion ring with flux 2pi/3:
        # single-particle energies -2*cos(2pi*k/3 + 2pi/3) = {-2, 1, 1} -> wait:
        # k=0: -2*cos(2pi/3)=+1, k=1: -2*cos(4pi/3)=+1, k=2: -2*cos(2pi)=-2 -> wait, check with real path!
        res_real = cs_nctssos(pop, SolverConfig(optimizer=Hermiferro.SOSOptimizer, order=1); representation=:real)
        @test res.objective ≈ res_real.objective atol = 1e-8
    end

    @testset "Pauli invariant SOC tightening with Hermiferro" begin
        reg, (x, y, z) = create_pauli_variables(1:3)
        h = -(x[1] * y[2] + x[1] * y[3] + x[2] * x[3] + y[2] * y[3] + z[2] * z[3])
        pop = polyopt(h, reg)
        cfg = SolverConfig(optimizer=Hermiferro.SOSOptimizer, order=1)

        strengthened = pauli_invariant_soc_nctssos(pop, cfg; max_rounds=1, batch_size=1)
        @test strengthened.objective ≈ -sqrt(15) atol = 1e-8
        @test strengthened.bound ≈ -sqrt(15) atol = 1e-8

        theta = PauliAntiunitary([1, 0, 0], [1, 0, 0])
        combined = pauli_invariant_soc_nctssos(pop, cfg; theta, max_rounds=1, batch_size=1)
        @test combined.objective ≈ -sqrt(15) atol = 1e-8
    end

    @testset "Order-3 I_3322 Bell inequality with Hermiferro.SOSOptimizer" begin
        reg, (x, y) = create_projector_variables([("x", 1:3), ("y", 1:3)])
        f = 1.0 * x[1] * (y[1] + y[2] + y[3]) +
            x[2] * (y[1] + y[2] - y[3]) +
            x[3] * (y[1] - y[2]) -
            x[1] - 2.0 * y[1] - y[2]
        pop = polyopt(-f, reg)
        cfg = SolverConfig(
            optimizer=Hermiferro.SOSOptimizer,
            order=3,
            cs_algo=NoElimination(),
            ts_algo=NoElimination(),
        )
        res = cs_nctssos(pop, cfg)
        @test termination_status(res.model) == MOI.OPTIMAL
        @test res.objective ≈ -0.25087575215587177 atol = 1e-6
    end
end

@testset "Native SOS with real PSD and equality constraints" begin
    _, (b, bdag) = create_bosonic_variables(1:1)
    a, ad = b[1], bdag[1]
    unit = 1.0 * one(a)
    objective = -(1.0 * a + 1.0 * ad)
    # The real block forces Im⟨a⟩ = 0. The equality fixes 2Re⟨a⟩ = 1.
    block = [unit 1.0*a; 1.0*ad unit]
    equality = reshape([-objective - unit], 1, 1)
    mp = NCTSSoS.MomentProblem(objective, [(:PSD, block), (:Zero, equality)], [one(a), a, ad], 3)
    sos = NCTSSoS.sos_dualize(mp; representation=:complex)
    set_optimizer(sos.model, Hermiferro.SOSOptimizer)
    set_silent(sos.model)
    optimize!(sos.model)
    @test termination_status(sos.model) == MOI.OPTIMAL
    @test objective_value(sos.model) ≈ -1 atol=1e-8
    moments = sos_moments(sos)
    for m in (a, ad)
        @test moments[NCTSSoS._moment_key(keytype(moments), m)] ≈ 0.5 atol=1e-8
    end
    @test_throws ArgumentError sos_moments(sos; result_index=2)
    @test_throws ArgumentError NCTSSoS.sos_dualize(mp; representation=:auto)
    @test_throws ArgumentError NCTSSoS.solve_sdp(mp, SOLVER; representation=:unknown)
    for options in ((; formulation=:psd_blocks), (; orphan_policy=:free))
        @test_throws ArgumentError NCTSSoS.solve_sdp(mp, SOLVER; options...)
    end
    @test !NCTSSoS._supports_native_hermitian(() -> error("optimizer unavailable"))

    reg, (u,) = create_unipotent_variables([("u", 1:1)])
    pop = polyopt(1.0 * ς(u[1]) * one(typeof(u[1])), reg)
    cfg = SolverConfig(optimizer=SOLVER, order=1)
    for dualize in (true, false)
        @test_throws ArgumentError cs_nctssos(pop, cfg; dualize, representation=:complex)
        @test cs_nctssos(pop, cfg; dualize).objective ≈ -1 atol=1e-6
    end
end

# A finite Real can pass MOI's time-limit checks without implementing Float64 conversion.
struct HermiferroCustomSeconds <: Real
    seconds::Int
end
Base.isfinite(::HermiferroCustomSeconds) = true
Base.:>=(t::HermiferroCustomSeconds, bound::Int) = t.seconds >= bound

@testset "Hermiferro optimizer settings and library discovery" begin
    opt = Hermiferro.Optimizer()
    raw = MOI.RawOptimizerAttribute
    @test MOI.is_empty(opt)
    @test !MOI.supports_incremental_interface(opt)
    @test occursin("Binary ABI v2", MOI.get(opt, MOI.SolverVersion()))
    for attr in (MOI.ObjectiveSense(), MOI.Name(), MOI.Silent(), MOI.TimeLimitSec(),
                 MOI.NumberOfThreads(), raw("block_schur"))
        @test MOI.supports(opt, attr)
    end
    @test MOI.supports(opt, MOI.VariableName(), MOI.VariableIndex)
    @test MOI.supports(opt, MOI.ConstraintName(), MOI.ConstraintIndex{MOI.VectorOfVariables,MOI.Zeros})
    @test !MOI.supports(opt, MOI.ConstraintName(), MOI.ConstraintIndex{MOI.VariableIndex,MOI.EqualTo{Float64}})
    @test !MOI.supports(opt, raw("unknown"))
    @test_throws MOI.UnsupportedAttribute MOI.get(opt, raw("unknown"))
    @test_throws MOI.UnsupportedAttribute MOI.set(opt, raw("unknown"), 1)
    @test_throws ArgumentError Hermiferro.Optimizer(; engine="projection")
    for (name, value) in (
        ("engine", "projection"), ("chordal_decomposition", true), ("block_schur", 1),
        ("library_path", 1), ("num_threads", true), ("num_threads", -1),
        ("block_schur_bytes", false), ("block_schur_bytes", 0),
        ("max_iterations", big(typemax(Int)) + 1), ("tolerance", 0), ("tolerance", 1),
        ("tolerance", big"0.999999999999999999999999"), ("seconds", NaN), ("seconds", true),
        ("seconds", big"1e1000"), ("seconds", big"1e-1000"),
    )
        @test_throws ArgumentError MOI.set(opt, raw(name), value)
    end
    @test_throws "seconds must be representable as Float64" MOI.set(opt, MOI.TimeLimitSec(), HermiferroCustomSeconds(2))
    MOI.Test.test_attribute_TimeLimitSec(opt, MOI.Test.Config())
    @test MOI.get(opt, MOI.TimeLimitSec()) === nothing
    MOI.set(opt, raw("max_iterations"), big(17))
    MOI.set(opt, raw("block_schur_bytes"), big(4096))
    @test MOI.get(opt, raw("block_schur_bytes")) === 4096
    @test_throws ArgumentError MOI.set(opt, raw("block_schur"), false)
    MOI.set(opt, raw("block_schur_bytes"), nothing)
    MOI.set(opt, raw("block_schur"), false)
    @test_throws ArgumentError MOI.set(opt, raw("block_schur_bytes"), 4096)
    MOI.set(opt, raw("engine"), "ipm")
    @test MOI.get(opt, raw("max_iterations")) === 17
    @test MOI.get(opt, raw("block_schur")) === false
    @test Hermiferro.check_lengths(0, Hermiferro.MAX_INPUT_BYTES) === nothing
    @test_throws ArgumentError Hermiferro.check_lengths(Hermiferro.MAX_INPUT_BYTES + 1, 0)
    @test_throws ArgumentError Hermiferro.check_lengths(0, -1)

    bad_path = Hermiferro.Optimizer(; library_path="bad\0path")
    @test Hermiferro.library_capabilities(bad_path) == Hermiferro.NO_CAPABILITIES
    mktempdir() do dir
        missing = joinpath(dir, "missing")
        invalid = touch(joinpath(dir, "empty"))
        withenv("HERMIFERRO_LIBRARY" => missing) do
            @test Hermiferro.library_path(opt) == missing
            MOI.set(opt, raw("library_path"), invalid)
            @test Hermiferro.library_path(opt) == invalid
            @test !MOI.supports_constraint(opt, MOI.VectorOfVariables, MOI.SecondOrderCone)
            MOI.set(opt, raw("library_path"), "")
            @test !MOI.supports_constraint(opt, MOI.VectorOfVariables, MOI.HermitianPositiveSemidefiniteConeTriangle)
        end
        withenv("HERMIFERRO_LIBRARY" => nothing) do
            bundled = Hermiferro.library_path(opt)
            @test isfile(bundled)
            hash = artifact_hash("hermiferro", joinpath(pkgdir(NCTSSoS), "Artifacts.toml"))
            root = mkdir(joinpath(dir, string(hash)))
            nested = mkdir(joinpath(root, "bin"))
            Artifacts.with_artifacts_directory(dir) do
                @test isempty(Hermiferro.library_path(opt))
                @test Hermiferro.library_capabilities(opt) == Hermiferro.NO_CAPABILITIES
                @test_throws "No hermiferro shared library" Hermiferro.open_library(opt)
                lib = touch(joinpath(nested, basename(bundled)))
                @test Hermiferro.library_path(opt) == lib
                flat = touch(joinpath(root, basename(bundled)))
                @test Hermiferro.library_path(opt) == flat
            end
        end
    end
end

@testset "Hermiferro MOI metadata and permuted PSD solution" begin
    src = MOI.Utilities.Model{Float64}()
    b, d, a = vars = MOI.add_variables(src, 3)
    cone = MOI.add_constraint(src, MOI.VectorOfVariables([a, b, d]), MOI.PositiveSemidefiniteConeTriangle(2))
    eq = MOI.add_constraint(src, b, MOI.EqualTo(1.0))
    MOI.set(src, MOI.Name(), "permuted PSD")
    MOI.set(src, MOI.VariableName(), b, "off-diagonal")
    MOI.set(src, MOI.ConstraintName(), cone, "PSD block")
    obj = MOI.ScalarAffineFunction([MOI.ScalarAffineTerm(-4.0, a), MOI.ScalarAffineTerm(-1.0, d)], 3.0)
    MOI.set(src, MOI.ObjectiveSense(), MOI.MAX_SENSE)
    MOI.set(src, MOI.ObjectiveFunction{typeof(obj)}(), obj)
    opt = Hermiferro.Optimizer()
    @test MOI.get(opt, MOI.ObjectiveSense()) == MOI.FEASIBILITY_SENSE
    index_map = MOI.copy_to(opt, src)
    @test [index_map[v] for v in vars] == vars
    @test MOI.get(opt, MOI.Name()) == "permuted PSD"
    @test MOI.get(opt, MOI.ObjectiveSense()) == MOI.MAX_SENSE
    @test MOI.get(opt, MOI.NumberOfVariables()) == 3
    @test MOI.get(opt, MOI.ListOfVariableIndices()) == vars
    @test MOI.get(opt, MOI.VariableName(), vars) == ["off-diagonal", "", ""]
    @test MOI.get(opt, MOI.ConstraintName(), [cone]) == ["PSD block"]
    @test Set(MOI.get(opt, MOI.ListOfConstraintTypesPresent())) == Set(MOI.get(src, MOI.ListOfConstraintTypesPresent()))
    for (F, S, expected) in (
        (MOI.VectorOfVariables, MOI.PositiveSemidefiniteConeTriangle, [cone]),
        (MOI.VariableIndex, MOI.EqualTo{Float64}, [eq]),
        (MOI.VectorOfVariables, MOI.SecondOrderCone, []),
    )
        @test MOI.get(opt, MOI.ListOfConstraintIndices{F,S}()) == expected
        @test MOI.get(opt, MOI.NumberOfConstraints{F,S}()) == length(expected)
    end
    MOI.set(opt, MOI.Silent(), true)
    MOI.set(opt, MOI.NumberOfThreads(), 2)
    MOI.set(opt, MOI.RawOptimizerAttribute("block_schur_bytes"), 2^20)
    MOI.optimize!(opt)
    @test MOI.get(opt, MOI.TerminationStatus()) == MOI.OPTIMAL
    @test MOI.get(opt, MOI.ObjectiveValue()) ≈ -1 atol=1e-8
    @test MOI.get(opt, MOI.DualObjectiveValue()) ≈ -1 atol=1e-8
    @test MOI.get(opt, MOI.VariablePrimal(), vars) ≈ [1, 2, 0.5] atol=1e-4
    @test only(MOI.get(opt, MOI.ConstraintPrimal(), [cone])) ≈ [0.5, 1, 2] atol=1e-4
    @test only(MOI.get(opt, MOI.ConstraintDual(), [cone])) ≈ [4, -2, 1] atol=1e-6
    @test MOI.get(opt, MOI.ConstraintPrimal(), eq) ≈ 1 atol=1e-8
    @test MOI.get(opt, MOI.SolveTimeSec()) >= 0
    for attr in (MOI.VariableName(), MOI.VariablePrimal())
        @test_throws MOI.InvalidIndex MOI.get(opt, attr, MOI.VariableIndex(99))
    end
    for attr in (MOI.ConstraintName(), MOI.ConstraintPrimal(), MOI.ConstraintDual())
        @test_throws MOI.InvalidIndex MOI.get(opt, attr, typeof(eq)(99))
    end

    # A failed re-solve must discard the prior point and the cached matrix product.
    MOI.set(opt, MOI.RawOptimizerAttribute("library_path"), joinpath(@__DIR__, "nonexistent-library"))
    MOI.optimize!(opt)
    @test MOI.get(opt, MOI.TerminationStatus()) == MOI.OTHER_ERROR
    @test MOI.get(opt, MOI.ResultCount()) == 0
    @test occursin("nonexistent-library", MOI.get(opt, MOI.RawStatusString()))
    @test_throws MOI.ResultIndexBoundsError MOI.get(opt, MOI.ConstraintPrimal(), cone)
    MOI.empty!(opt)
    @test MOI.is_empty(opt)
    @test !MOI.is_valid(opt, a)
    @test !MOI.is_valid(opt, cone)
end

@testset "Hermiferro affine rows and cone ordering" begin
    src = MOI.Utilities.Model{Float64}()
    x, y = MOI.add_variables(src, 2)
    # The second component cancels exactly. The first combines duplicate x terms.
    terms = [MOI.ScalarAffineTerm(1.0, x), MOI.ScalarAffineTerm(2.0, x), MOI.ScalarAffineTerm(4.0, y)]
    scalar = MOI.ScalarAffineFunction(terms, 5.0)
    vector = MOI.VectorAffineFunction(
        [MOI.VectorAffineTerm.(1, terms); MOI.VectorAffineTerm(2, MOI.ScalarAffineTerm(1.0, y));
         MOI.VectorAffineTerm(2, MOI.ScalarAffineTerm(-1.0, y))], [5.0, 1.0],
    )
    # Utilities.Model normalizes on insertion. Other MOI clients may supply the raw terms.
    ri, cj, av, rhs = Int[], Int[], Float64[], Float64[]
    scratch, columns = Tuple{Int,Float64}[], Dict(x => 1, y => 2)
    Hermiferro.emit_row!(ri, cj, av, rhs, scratch, columns, scalar, 1.0, 9.0)
    Hermiferro.emit_vector_affine_rows!(ri, cj, av, rhs, scratch, columns, vector, [(1, 1.0), (2, 1.0)])
    @test (ri, cj, av, rhs) == ([0, 0, 1, 1], [0, 1, 0, 1], [3, 4, 3, 4], [4, -5, -1])

    upper = MOI.add_constraint(src, scalar, MOI.LessThan(9.0))
    lower = MOI.add_constraint(src, scalar, MOI.GreaterThan(4.0))
    vars = MOI.VectorOfVariables([y, x])
    zeros_v = MOI.add_constraint(src, vars, MOI.Zeros(2))
    zeros_a = MOI.add_constraint(src, vector, MOI.Zeros(2))
    orthant_v = MOI.add_constraint(src, vars, MOI.Nonnegatives(2))
    orthant_a = MOI.add_constraint(src, vector, MOI.Nonnegatives(2))
    opt = Hermiferro.Optimizer()
    MOI.copy_to(opt, src)
    cm = opt.canonical
    A = zeros(cm.nrows, cm.ncols)
    @test allunique(zip(cm.ri, cm.cj))
    for (i, j, val) in zip(cm.ri, cm.cj, cm.av)
        A[i+1, j+1] = val
    end
    for (ci, coeffs, rhs) in (
        (upper, [3.0 4.0], [4.0]), (lower, [-3.0 -4.0], [1.0]),
        (zeros_v, [0 1; 1 0], [0, 0]), (orthant_v, [0 -1; -1 0], [0, 0]),
        (zeros_a, [3 4; 0 0], [-5, -1]), (orthant_a, [-3 -4; 0 0], [5, 1]),
    )
        rows = cm.dual_maps[ci].rows
        @test A[rows, :] == coeffs
        @test cm.b[rows] == rhs
    end
    @test cm.zero_rows == 4
    @test cm.blocks == [-6]

    # PSD blocks precede SOC blocks, even when the SOC variables were created first.
    mixed = MOI.Utilities.Model{Float64}()
    t, u, h = MOI.add_variables(mixed, 3)
    MOI.add_constraint(mixed, MOI.VectorOfVariables([t, u]), MOI.SecondOrderCone(2))
    MOI.add_constraint(mixed, MOI.VectorOfVariables([h]), MOI.HermitianPositiveSemidefiniteConeTriangle(1))
    MOI.copy_to(opt, mixed)
    @test opt.canonical.variables == [h, t, u]
    data = Hermiferro.canonical_to_dict(opt.canonical)
    @test data["blocks"] == [1, 2]
    @test data["hermitian_blocks"] == [0]
    @test data["soc_blocks"] == [1]

    # Repeated variables invalidate the permutation, but remain valid cone constraints.
    for set in (MOI.SecondOrderCone(3), MOI.PositiveSemidefiniteConeTriangle(2))
        overlap = MOI.Utilities.Model{Float64}()
        a, b = MOI.add_variables(overlap, 2)
        ci = MOI.add_constraint(overlap, MOI.VectorOfVariables([b, a, b]), set)
        MOI.copy_to(opt, overlap)
        @test opt.canonical.variables == [a, b]
        @test opt.canonical.cj == [1, 0, 1]
        @test MOI.is_valid(opt, ci)
    end
    unsupported = MOI.Utilities.Model{Float64}()
    z = MOI.add_variable(unsupported)
    MOI.add_constraint(unsupported, z, MOI.Integer())
    @test_throws MOI.UnsupportedConstraint MOI.copy_to(opt, unsupported)
    @test MOI.is_empty(opt)
end

@testset "Hermiferro infeasibility certificates" begin
    infeasible = Model(Hermiferro.Optimizer)
    set_silent(infeasible)
    @variable(infeasible, x)
    lower = @constraint(infeasible, x + 3 >= 4)
    upper = @constraint(infeasible, x + 7 <= 7)
    @objective(infeasible, Min, x + 100)
    optimize!(infeasible)
    @test termination_status(infeasible) == MOI.INFEASIBLE
    @test primal_status(infeasible) == MOI.NO_SOLUTION
    @test dual_status(infeasible) == MOI.INFEASIBILITY_CERTIFICATE
    @test dual(lower) > 0
    @test dual(lower) ≈ -dual(upper) atol=1e-7
    @test dual_objective_value(infeasible) ≈ dual(lower) atol=1e-7
    @test_throws MOI.GetAttributeNotAllowed objective_value(infeasible)

    unbounded = Model(Hermiferro.Optimizer)
    set_silent(unbounded)
    @variable(unbounded, y)
    bound = @constraint(unbounded, y + 3 >= 4)
    vector_bound = @constraint(unbounded, [2y + 5] in MOI.Nonnegatives(1))
    @objective(unbounded, Max, y + 100)
    optimize!(unbounded)
    @test termination_status(unbounded) == MOI.DUAL_INFEASIBLE
    @test primal_status(unbounded) == MOI.INFEASIBILITY_CERTIFICATE
    @test dual_status(unbounded) == MOI.NO_SOLUTION
    @test value(y) > 0
    # Affine constants do not contribute along an unbounded ray.
    @test value(bound) ≈ value(y) atol=1e-7
    opt = unsafe_backend(unbounded)
    @test MOI.get(opt, MOI.ConstraintPrimal(), optimizer_index(vector_bound)) ≈ [2 * value(y)] atol=1e-7
    @test objective_value(unbounded) ≈ value(y) atol=1e-7
    @test_throws MOI.GetAttributeNotAllowed dual_objective_value(unbounded)
end

@testset "Hermiferro JSON and binary ABI compatibility" begin
    src = MOI.Utilities.Model{Float64}()
    x = MOI.add_variable(src)
    eq = MOI.add_constraint(src, x, MOI.EqualTo(2.0))
    obj = MOI.ScalarAffineFunction([MOI.ScalarAffineTerm(1.0, x)], 3.0)
    MOI.set(src, MOI.ObjectiveSense(), MOI.MIN_SENSE)
    MOI.set(src, MOI.ObjectiveFunction{typeof(obj)}(), obj)
    opt = Hermiferro.Optimizer()
    MOI.copy_to(opt, src)
    problem = Hermiferro.JSON.json(Hermiferro.canonical_to_dict(opt.canonical))
    settings = Hermiferro.JSON.json(Dict("engine" => "ipm", "verbose" => false))
    # Exercise both entry points of the released library on identical input.
    json = Hermiferro.call_library(problem, settings, opt)
    binary = Hermiferro.call_library_binary(opt.canonical, settings, opt)
    @test json["status"] == binary["status"] == "solved"
    @test json["x"] ≈ binary["x"] ≈ [2.0]
    @test json["z"] ≈ binary["z"] ≈ [-1.0]

    # A loadable library with no Hermiferro ABI must fail before any solve symbol is used.
    other = Hermiferro.Optimizer(; library_path=Hermiferro.Libdl.dlpath("libjulia"))
    @test Hermiferro.library_capabilities(other) == Hermiferro.NO_CAPABILITIES
    @test_throws "unsupported hermiferro ABI" Hermiferro.call_library(problem, settings, other)
    @test_throws "unsupported hermiferro ABI" Hermiferro.call_library_binary(opt.canonical, settings, other)

    # The released library always chooses v2 and returns well-formed replies.
    # Build older ABI variants in a temporary directory to exercise MOI.optimize! end to end.
    cc = Sys.which("cc")
    if isnothing(cc)
        @test_skip !isnothing(cc)
    else
        mktempdir() do dir
            fixture = joinpath(@__DIR__, "hermiferro_abi_fixture.c")
            for binary_v1 in (false, true)
                library = joinpath(dir, "hermiferro_$(binary_v1)." * Hermiferro.Libdl.dlext)
                flags = binary_v1 ? ["-DBINARY_V1"] : String[]
                run(`$cc -shared -fPIC $flags -o $library $fixture`)
                MOI.set(opt, MOI.RawOptimizerAttribute("library_path"), library)
                @test Hermiferro.library_capabilities(opt) ==
                    (abi=true, hermitian=false, binary_abi=binary_v1, soc=false)
                for cone in ((; hermitian_psd=true), (; soc=true))
                    message = haskey(cone, :soc) ? "SecondOrderCone" : "Hermitian PSD"
                    @test_throws message Hermiferro.call_library(problem, settings, opt; cone...)
                    @test_throws message Hermiferro.call_library_binary(opt.canonical, settings, opt; cone...)
                end
                point = Dict("status" => "solved", "x" => [2.0], "z" => [-1.0])
                function solve_reply(reply)
                    encoded = isnothing(reply) ? nothing : Hermiferro.JSON.json(reply)
                    withenv("HERMIFERRO_TEST_REPLY" => encoded) do
                        MOI.optimize!(opt)
                    end
                    return MOI.get(opt, MOI.TerminationStatus())
                end
                @test solve_reply(point) == MOI.OPTIMAL
                @test MOI.get(opt, MOI.ObjectiveValue()) == 5
                @test MOI.get(opt, MOI.ConstraintDual(), eq) == 1
                @test solve_reply(nothing) == MOI.OTHER_ERROR
                @test occursin(binary_v1 ? "null metadata" : "null output", MOI.get(opt, MOI.RawStatusString()))
                @test MOI.get(opt, MOI.ResultCount()) == 0
                @test solve_reply(Dict("status" => "error", "error" => "fixture failed")) == MOI.OTHER_ERROR
                @test MOI.get(opt, MOI.RawStatusString()) == "fixture failed"
                if binary_v1
                    continue
                end
                for (status, expected) in (("almost_solved", MOI.ALMOST_OPTIMAL), ("iteration_limit", MOI.ITERATION_LIMIT))
                    @test solve_reply(merge(point, Dict("status" => status))) == expected
                    @test MOI.get(opt, MOI.PrimalStatus()) ==
                        (expected == MOI.ALMOST_OPTIMAL ? MOI.NEARLY_FEASIBLE_POINT : MOI.OTHER_RESULT_STATUS)
                end
                for (side, status, kind, expected) in (
                    (MOI.PrimalStatus(), "almost_dual_infeasible", "dual_infeasibility_certificate", MOI.ALMOST_DUAL_INFEASIBLE),
                    (MOI.DualStatus(), "almost_primal_infeasible", "primal_infeasibility_certificate", MOI.ALMOST_INFEASIBLE),
                )
                    @test solve_reply(merge(point, Dict("status" => status, "solution_kind" => kind))) == expected
                    @test MOI.get(opt, side) == MOI.NEARLY_INFEASIBILITY_CERTIFICATE
                end
                @test solve_reply(Dict("status" => "time_limit", "solution_kind" => "none",
                                      "diagnostics" => ["expired", "no point"])) == MOI.TIME_LIMIT
                @test MOI.get(opt, MOI.RawStatusString()) == "time_limit: expired; no point"
                @test MOI.get(opt, MOI.ResultCount()) == 0
                for (changes, message) in (
                    (Dict("status" => "unknown"), "unknown hermiferro status"),
                    (Dict("x" => []), "primal result vector dimensions"),
                    (Dict("z" => []), "dual result vector dimensions"),
                    (Dict("solution_kind" => "bad"), "unknown solution kind"),
                    (Dict("solution_kind" => "primal_infeasibility_certificate"), "inconsistent primal certificate"),
                    (Dict("solution_kind" => "dual_infeasibility_certificate"), "inconsistent dual certificate"),
                    (Dict("status" => "primal_infeasible"), "infeasibility status requires a certificate"),
                )
                    @test solve_reply(merge(point, changes)) == MOI.OTHER_ERROR
                    @test occursin(message, MOI.get(opt, MOI.RawStatusString()))
                    @test MOI.get(opt, MOI.ResultCount()) == 0
                end
            end
        end
    end
end
