# ExplicitImports.jl checks for clean imports
using Test

@testset "ExplicitImports" begin
    using NCTSSoS, ExplicitImports
    check_no_stale_explicit_imports(NCTSSoS)
    check_all_qualified_accesses_via_owners(NCTSSoS)
    check_no_self_qualified_accesses(NCTSSoS)
    check_all_qualified_accesses_are_public(NCTSSoS, ignore=(
        # NCTSSoS.Hermiferro is a MathOptInterface optimizer implementation whose
        # qualified API (`MOI.*`, `MOI.Utilities.*`) is intentionally not exported by MOI.
        NCTSSoS.Hermiferro,

        # MathOptInterface enum values and capability probes - correct API but not in names(MOI)
        :OPTIMAL,
        :ALMOST_OPTIMAL,
        :LOCALLY_SOLVED,
        :ALMOST_LOCALLY_SOLVED,
        :ITERATION_LIMIT,
        :SLOW_PROGRESS,
        :FEASIBLE_POINT,
        :NEARLY_FEASIBLE_POINT,
        :INFEASIBLE,
        :INFEASIBLE_OR_UNBOUNDED,
        :instantiate,
        :supports_constraint,
        :VectorOfVariables,
        :HermitianPositiveSemidefiniteConeTriangle,

        # Clarabel exposes the optimizer constructor as `Clarabel.Optimizer`,
        # but ExplicitImports does not currently treat it as a public name.
        :Optimizer,

        # The SymbolicWedderburn symmetry adapter currently has to hook into
        # non-public extension points (`BySignedPermutations`, `action`) and
        # small finite-group decomposition helpers. It also uses Base's
        # iterator-size trait singleton directly.
        :BySignedPermutations,
        :action,
        :CharacterTable,
        :CachedExtensionHomomorphism,
        :induce,
        :check_group_action,
        :HasLength,
    ))
end
