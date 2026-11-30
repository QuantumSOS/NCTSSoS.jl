using Test, NCTSSoS, JuMP
using LinearAlgebra: Hermitian, eigmin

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
        @test MOI.get(sos_opt, MOI.RawOptimizerAttribute("tolerance")) == 5e-11
        @test MOI.get(sos_opt, MOI.RawOptimizerAttribute("block_schur")) === true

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
end
