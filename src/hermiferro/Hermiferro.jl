module Hermiferro
import JSON
using LazyArtifacts: LazyArtifacts, @artifact_str
import Libdl
using LinearAlgebra: dot
import MathOptInterface as MOI

export Optimizer, SOSOptimizer

const U = MOI.Utilities
const MAX_INPUT_BYTES = 256 * 1024 * 1024
const ENGINES = ("ipm",)
const DEFAULTS = Dict{String,Any}(
    "engine" => "ipm",
    "chordal_decomposition" => false,
    "block_schur" => true,
    "library_path" => "",
    "tolerance" => 1e-9,
    "max_iterations" => 200,
    "seconds" => nothing,
    "num_threads" => 1,
    "block_schur_bytes" => nothing,
)

const LibraryCapabilities = NamedTuple{
    (:abi, :hermitian, :binary_abi, :soc),
    Tuple{Bool,Bool,Bool,Bool},
}
const NO_CAPABILITIES = (abi=false, hermitian=false, binary_abi=false, soc=false)
const CAPABILITY_CACHE = Dict{Tuple{String,Float64,Int64},LibraryCapabilities}()

struct HermiferroBinaryProblem
    nrows::Csize_t
    ncols::Csize_t
    nnz::Csize_t
    a_row::Ptr{Csize_t}
    a_col::Ptr{Csize_t}
    a_val::Ptr{Float64}
    b::Ptr{Float64}
    c::Ptr{Float64}
    blocks::Ptr{Int64}
    num_blocks::Csize_t
    hermitian_blocks::Ptr{Csize_t}
    num_hermitian_blocks::Csize_t
    zero_rows::Csize_t
    objective_offset::Float64
    source_objective_sign::Int8
end

struct HermiferroBinaryProblemV2
    nrows::Csize_t
    ncols::Csize_t
    nnz::Csize_t
    a_row::Ptr{Csize_t}
    a_col::Ptr{Csize_t}
    a_val::Ptr{Float64}
    b::Ptr{Float64}
    c::Ptr{Float64}
    blocks::Ptr{Int64}
    num_blocks::Csize_t
    hermitian_blocks::Ptr{Csize_t}
    num_hermitian_blocks::Csize_t
    soc_blocks::Ptr{Csize_t}
    num_soc_blocks::Csize_t
    zero_rows::Csize_t
    objective_offset::Float64
    source_objective_sign::Int8
end

struct HermiferroBinaryResult
    meta_json::Ptr{UInt8}
    x_ptr::Ptr{Float64}
    x_len::Csize_t
    s_ptr::Ptr{Float64}
    s_len::Csize_t
    z_ptr::Ptr{Float64}
    z_len::Csize_t
end

struct ConstraintMap
    rows::Vector{Int}
    factors::Vector{Float64}
    offset::Float64
    is_scalar::Bool
end

struct CanonicalModel
    nrows::Int
    ncols::Int
    ri::Vector{Int}
    cj::Vector{Int}
    av::Vector{Float64}
    b::Vector{Float64}
    c::Vector{Float64}
    blocks::Vector{Int}
    hermitian_blocks::Vector{Int}
    soc_blocks::Vector{Int}
    zero_rows::Int
    objective_offset::Float64
    source_objective_sign::Int8
    sense::MOI.OptimizationSense
    variables::Vector{MOI.VariableIndex}
    dual_maps::Dict{Any,ConstraintMap}
end

struct ModelMetadata
    name::String
    var_list::Vector{MOI.VariableIndex}
    var_names::Dict{MOI.VariableIndex,String}
    con_names::Dict{Any,String}
    constraint_types::Vector{Tuple{DataType,DataType}}
    constraint_indices::Dict{Tuple{DataType,DataType},Vector{Any}}
end

function empty_metadata()
    return ModelMetadata(
        "",
        MOI.VariableIndex[],
        Dict{MOI.VariableIndex,String}(),
        Dict{Any,String}(),
        Tuple{DataType,DataType}[],
        Dict{Tuple{DataType,DataType},Vector{Any}}(),
    )
end

mutable struct Optimizer <: MOI.AbstractOptimizer
    canonical::Union{Nothing,CanonicalModel}
    meta::ModelMetadata
    options::Dict{String,Any}
    silent::Bool
    result::Union{Nothing,Dict{String,Any}}
    cached_ax::Union{Nothing,Tuple{Any,Vector{Float64}}}
    termination::MOI.TerminationStatusCode
    raw_status::String
    variables::Vector{MOI.VariableIndex}
    var_index::Dict{MOI.VariableIndex,Int}
    dual_maps::Dict{Any,ConstraintMap}
    rhs::Vector{Float64}
    elapsed::Float64
end

default_max_iterations(_) = DEFAULTS["max_iterations"]
default_block_schur(_) = true

"""
    Optimizer(; library_path="", engine="ipm")

MathOptInterface optimizer backed by the `hermiferro` pure-Rust semidefinite
solver C ABI (`libhermiferro`). Supports real symmetric PSD, native complex
Hermitian PSD (`MOI.HermitianPositiveSemidefiniteConeTriangle`), nonnegative,
and second-order (`MOI.SecondOrderCone`) cones in a single pass without
realification.

By default (`library_path=""` and `ENV["HERMIFERRO_LIBRARY"]` unset), the first
solve downloads the prebuilt platform binary lazily via `Artifacts.toml`.
"""
function Optimizer(; library_path::AbstractString="", engine::AbstractString="ipm")
    options = copy(DEFAULTS)
    options["library_path"] = String(library_path)
    engine in ENGINES || throw(ArgumentError("invalid engine: $engine"))
    options["engine"] = String(engine)
    options["block_schur"] = default_block_schur(engine)
    options["max_iterations"] = default_max_iterations(engine)
    options["_explicit_max_iterations"] = false
    options["_explicit_block_schur"] = false
    return Optimizer(
        nothing,
        empty_metadata(),
        options,
        false,
        nothing,
        nothing,
        MOI.OPTIMIZE_NOT_CALLED,
        "Optimize not called",
        MOI.VariableIndex[],
        Dict{MOI.VariableIndex,Int}(),
        Dict{Any,ConstraintMap}(),
        Float64[],
        0.0,
    )
end

"""
    SOSOptimizer(; library_path="")

Create an optimizer for NCTSSoS moment relaxations. Uses hermiferro's native
HSD-IPM with block-Schur enabled, tolerance `5e-11`, and a limit of 200
iterations. Pass `SOSOptimizer` directly as the optimizer factory.
"""
function SOSOptimizer(; library_path::AbstractString="")
    optimizer = Optimizer(; library_path, engine="ipm")
    MOI.set(optimizer, MOI.RawOptimizerAttribute("block_schur"), true)
    MOI.set(optimizer, MOI.RawOptimizerAttribute("tolerance"), 5e-11)
    MOI.set(optimizer, MOI.RawOptimizerAttribute("max_iterations"), 200)
    return optimizer
end

function clear_result!(o::Optimizer)
    o.result = nothing
    o.cached_ax = nothing
    o.termination = MOI.OPTIMIZE_NOT_CALLED
    o.raw_status = "Optimize not called"
    o.elapsed = 0.0
    return
end

MOI.supports_incremental_interface(::Optimizer) = false
MOI.is_empty(o::Optimizer) =
    isnothing(o.canonical) && isempty(o.meta.var_list) && isempty(o.meta.constraint_types)

function MOI.empty!(o::Optimizer)
    o.canonical = nothing
    o.meta = empty_metadata()
    empty!(o.variables)
    empty!(o.var_index)
    empty!(o.dual_maps)
    empty!(o.rhs)
    clear_result!(o)
    return
end

const SF = Union{MOI.VariableIndex,MOI.ScalarAffineFunction{Float64}}
const SS = Union{MOI.EqualTo{Float64},MOI.LessThan{Float64},MOI.GreaterThan{Float64}}
const VF = Union{MOI.VectorOfVariables,MOI.VectorAffineFunction{Float64}}
const VS = Union{MOI.Zeros,MOI.Nonnegatives,MOI.PositiveSemidefiniteConeTriangle}
const HermitianPSD = MOI.HermitianPositiveSemidefiniteConeTriangle
const SOC = MOI.SecondOrderCone

function MOI.supports_constraint(
    o::Optimizer,
    ::Type{F},
    ::Type{S},
) where {F<:MOI.AbstractFunction,S<:MOI.AbstractSet}
    return (F <: SF && S <: SS) || (
        F <: VF && (
            S <: VS ||
            (S == HermitianPSD && supports_hermitian_psd(o)) ||
            (S == SOC && supports_soc(o))
        )
    )
end

MOI.supports(::Optimizer, ::MOI.ObjectiveSense) = true
MOI.supports(::Optimizer, ::MOI.ObjectiveFunction{F}) where {F<:MOI.AbstractFunction} = F <: SF
MOI.supports(::Optimizer, ::MOI.Name) = true
MOI.supports(::Optimizer, ::MOI.VariableName, ::Type{MOI.VariableIndex}) = true
MOI.supports(
    ::Optimizer,
    ::MOI.ConstraintName,
    ::Type{MOI.ConstraintIndex{F,S}},
) where {F<:MOI.AbstractFunction,S<:MOI.AbstractSet} = F != MOI.VariableIndex
MOI.supports(::Optimizer, ::MOI.Silent) = true
MOI.supports(::Optimizer, ::MOI.TimeLimitSec) = true
MOI.supports(::Optimizer, ::MOI.NumberOfThreads) = true
MOI.supports(::Optimizer, a::MOI.RawOptimizerAttribute) = haskey(DEFAULTS, a.name)

MOI.get(::Optimizer, ::MOI.SolverName) = "hermiferro (native IPM)"
MOI.get(::Optimizer, ::MOI.SolverVersion) = "0.1.1 (Binary ABI v2 / JSON ABI 1)"
MOI.get(o::Optimizer, ::MOI.Silent) = o.silent
MOI.set(o::Optimizer, ::MOI.Silent, v::Bool) = (o.silent = v; nothing)
MOI.get(o::Optimizer, ::MOI.TimeLimitSec) = o.options["seconds"]
MOI.set(o::Optimizer, ::MOI.TimeLimitSec, v) =
    MOI.set(o, MOI.RawOptimizerAttribute("seconds"), v)
MOI.get(o::Optimizer, ::MOI.NumberOfThreads) = o.options["num_threads"]
function MOI.set(o::Optimizer, ::MOI.NumberOfThreads, v)
    target = isnothing(v) ? 1 : v
    return MOI.set(o, MOI.RawOptimizerAttribute("num_threads"), target)
end

function MOI.get(o::Optimizer, a::MOI.RawOptimizerAttribute)
    haskey(DEFAULTS, a.name) || throw(MOI.UnsupportedAttribute(a))
    return o.options[a.name]
end

function MOI.set(o::Optimizer, a::MOI.RawOptimizerAttribute, v)
    haskey(DEFAULTS, a.name) || throw(MOI.UnsupportedAttribute(a))
    name = a.name
    valid = if name == "engine"
        v isa AbstractString && v in ENGINES
    elseif name in ("chordal_decomposition", "block_schur")
        v isa Bool
    elseif name == "library_path"
        v isa AbstractString
    elseif name == "num_threads"
        v isa Integer && !(v isa Bool) && 0 < v <= typemax(Int) &&
            (o.options["engine"] == "ipm" || v == 1)
    elseif name == "block_schur_bytes"
        isnothing(v) || (v isa Integer && !(v isa Bool) && 0 < v <= typemax(Int))
    elseif name == "max_iterations"
        v isa Integer && !(v isa Bool) && 0 < v <= typemax(Int)
    elseif name == "seconds"
        isnothing(v) || (v isa Real && !(v isa Bool) && isfinite(v) && v >= 0)
    else
        v isa Real && !(v isa Bool) && isfinite(v) && v > 0 && (name != "tolerance" || v < 1)
    end
    valid || throw(ArgumentError("invalid $name: $v"))
    if (name == "chordal_decomposition" && v) ||
       (name == "engine" && o.options["chordal_decomposition"])
        throw(ArgumentError("chordal_decomposition is not supported by hermiferro's native IPM engine"))
    end
    if name == "block_schur" && v && o.options["engine"] != "ipm"
        throw(ArgumentError("block_schur requires the ipm engine"))
    end
    if name == "engine" && v != "ipm" && o.options["_explicit_block_schur"] && o.options["block_schur"]
        throw(ArgumentError("block_schur requires the ipm engine"))
    end
    if name == "engine" && v != "ipm" && o.options["num_threads"] != 1
        throw(ArgumentError("num_threads > 1 requires the ipm engine"))
    end
    if (name == "block_schur_bytes" && !isnothing(v) &&
        (o.options["engine"] != "ipm" || !o.options["block_schur"])) ||
       (name == "engine" && v != "ipm" && !isnothing(o.options["block_schur_bytes"])) ||
       (name == "block_schur" && !v && !isnothing(o.options["block_schur_bytes"]))
        throw(ArgumentError("block_schur_bytes requires the ipm engine with block_schur"))
    end
    normalized = if name in ("library_path", "engine")
        String(v)
    elseif name in ("chordal_decomposition", "block_schur")
        v
    elseif name == "block_schur_bytes"
        isnothing(v) ? nothing : Int(v)
    elseif name in ("max_iterations", "num_threads")
        Int(v)
    elseif name == "seconds" && isnothing(v)
        nothing
    else
        converted = try
            Float64(v)
        catch
            throw(ArgumentError("$name must be representable as Float64"))
        end
        valid_seconds = name == "seconds" && converted >= 0 && (v == 0 || converted > 0)
        isfinite(converted) && (valid_seconds || (name != "seconds" && converted > 0)) &&
            (name != "tolerance" || converted < 1) ||
            throw(ArgumentError("$name must be representable as a valid Float64 limit"))
        converted
    end
    if name == "engine" && normalized != o.options[name]
        clear_result!(o)
        if !o.options["_explicit_max_iterations"]
            o.options["max_iterations"] = default_max_iterations(normalized)
        end
        if !o.options["_explicit_block_schur"]
            o.options["block_schur"] = default_block_schur(normalized)
        end
    end
    o.options[name] = normalized
    name == "max_iterations" && (o.options["_explicit_max_iterations"] = true)
    name == "block_schur" && (o.options["_explicit_block_schur"] = true)
    return
end

# Stored model metadata accessors (populated directly in copy_to without a U.Model double copy).
MOI.get(o::Optimizer, ::MOI.Name) = o.meta.name
MOI.get(o::Optimizer, ::MOI.ObjectiveSense) =
    isnothing(o.canonical) ? MOI.FEASIBILITY_SENSE : o.canonical.sense
MOI.get(o::Optimizer, ::MOI.NumberOfVariables) = length(o.meta.var_list)
MOI.get(o::Optimizer, ::MOI.ListOfVariableIndices) = copy(o.meta.var_list)
MOI.get(o::Optimizer, ::MOI.ListOfConstraintTypesPresent) = copy(o.meta.constraint_types)
function MOI.get(o::Optimizer, ::MOI.ListOfConstraintIndices{F,S}) where {F,S}
    raw = get(o.meta.constraint_indices, (F, S), nothing)
    isnothing(raw) && return MOI.ConstraintIndex{F,S}[]
    return MOI.ConstraintIndex{F,S}[ci for ci in raw]
end
function MOI.get(o::Optimizer, ::MOI.NumberOfConstraints{F,S}) where {F,S}
    raw = get(o.meta.constraint_indices, (F, S), nothing)
    return isnothing(raw) ? 0 : length(raw)
end
function ensure_var_index!(o::Optimizer)
    if length(o.var_index) != length(o.variables)
        empty!(o.var_index)
        sizehint!(o.var_index, length(o.variables))
        for (i, var) in enumerate(o.variables)
            o.var_index[var] = i
        end
    end
    return o.var_index
end
MOI.is_valid(o::Optimizer, v::MOI.VariableIndex) = haskey(ensure_var_index!(o), v)
MOI.is_valid(o::Optimizer, ci::MOI.ConstraintIndex) = haskey(o.dual_maps, ci)
function MOI.get(o::Optimizer, ::MOI.VariableName, v::MOI.VariableIndex)
    MOI.is_valid(o, v) || throw(MOI.InvalidIndex(v))
    return get(o.meta.var_names, v, "")
end
MOI.get(o::Optimizer, a::MOI.VariableName, vs::Vector{MOI.VariableIndex}) =
    [MOI.get(o, a, v) for v in vs]
function MOI.get(o::Optimizer, ::MOI.ConstraintName, ci::MOI.ConstraintIndex)
    MOI.is_valid(o, ci) || throw(MOI.InvalidIndex(ci))
    return get(o.meta.con_names, ci, "")
end
MOI.get(o::Optimizer, a::MOI.ConstraintName, cs::Vector{<:MOI.ConstraintIndex}) =
    [MOI.get(o, a, c) for c in cs]

function scalar_data(f::MOI.VariableIndex)
    return 0.0, [(f, 1.0)]
end
scalar_data(f::MOI.ScalarAffineFunction{Float64}) =
    (f.constant, [(t.variable, t.coefficient) for t in f.terms])

function psd_coordinates(s)
    n = s.side_dimension
    n >= 0 || throw(ArgumentError("PSD cone side dimension must be nonnegative"))
    coordinates = Tuple{Int,Float64}[]
    sizehint!(coordinates, MOI.dimension(s))
    # MOI puts every imaginary part after the real triangle. The canonical
    # format interleaves real and imaginary parts before each diagonal.
    hermitian = s isa HermitianPSD
    real_index = 0
    imag_index = n * (n + 1) ÷ 2
    offdiag_scale = sqrt(2.0)
    for j in 1:n
        for _ in 1:(j - 1)
            real_index += 1
            push!(coordinates, (real_index, offdiag_scale))
            if hermitian
                imag_index += 1
                push!(coordinates, (imag_index, offdiag_scale))
            end
        end
        real_index += 1
        push!(coordinates, (real_index, 1.0))
    end
    return coordinates
end

function emit_row!(
    ri::Vector{Int},
    cj::Vector{Int},
    av::Vector{Float64},
    rhs::Vector{Float64},
    scratch::Vector{Tuple{Int,Float64}},
    columns::Dict{MOI.VariableIndex,Int},
    f::MOI.VariableIndex,
    scale::Float64,
    bound::Float64,
)
    push!(rhs, bound)
    r = length(rhs)
    if scale != 0.0
        push!(ri, r - 1)
        push!(cj, columns[f] - 1)
        push!(av, scale)
    end
    return r
end

function emit_row!(
    ri::Vector{Int},
    cj::Vector{Int},
    av::Vector{Float64},
    rhs::Vector{Float64},
    scratch::Vector{Tuple{Int,Float64}},
    columns::Dict{MOI.VariableIndex,Int},
    f::MOI.ScalarAffineFunction{Float64},
    scale::Float64,
    bound::Float64,
)
    push!(rhs, bound - scale * f.constant)
    r = length(rhs)
    terms = f.terms
    nterms = length(terms)
    if nterms == 0
        return r
    elseif nterms == 1
        t = terms[1]
        v = scale * t.coefficient
        if v != 0.0
            push!(ri, r - 1)
            push!(cj, columns[t.variable] - 1)
            push!(av, v)
        end
        return r
    end
    empty!(scratch)
    for t in terms
        push!(scratch, (columns[t.variable], scale * t.coefficient))
    end
    sort!(scratch; by=first)
    cur_col, cur_val = scratch[1]
    @inbounds for k in 2:nterms
        col, val = scratch[k]
        if col == cur_col
            cur_val += val
        else
            if cur_val != 0.0
                push!(ri, r - 1)
                push!(cj, cur_col - 1)
                push!(av, cur_val)
            end
            cur_col, cur_val = col, val
        end
    end
    if cur_val != 0.0
        push!(ri, r - 1)
        push!(cj, cur_col - 1)
        push!(av, cur_val)
    end
    return r
end

function emit_vector_affine_rows!(
    ri::Vector{Int},
    cj::Vector{Int},
    av::Vector{Float64},
    rhs::Vector{Float64},
    scratch::Vector{Tuple{Int,Float64}},
    columns::Dict{MOI.VariableIndex,Int},
    f::MOI.VectorAffineFunction{Float64},
    order_and_scales,
)
    m = length(f.constants)
    grouped = [Tuple{Int,Float64}[] for _ in 1:m]
    for t in f.terms
        push!(grouped[t.output_index], (columns[t.scalar_term.variable], t.scalar_term.coefficient))
    end
    rows = Vector{Int}(undef, m)
    for (idx, scale) in order_and_scales
        push!(rhs, -scale * f.constants[idx])
        r = length(rhs)
        rows[idx] = r
        terms = grouped[idx]
        nterms = length(terms)
        if nterms == 0
            continue
        elseif nterms == 1
            col, coef = terms[1]
            v = scale * coef
            if v != 0.0
                push!(ri, r - 1)
                push!(cj, col - 1)
                push!(av, v)
            end
            continue
        end
        empty!(scratch)
        for (col, coef) in terms
            push!(scratch, (col, scale * coef))
        end
        sort!(scratch; by=first)
        cur_col, cur_val = scratch[1]
        @inbounds for k in 2:nterms
            col, val = scratch[k]
            if col == cur_col
                cur_val += val
            else
                if cur_val != 0.0
                    push!(ri, r - 1)
                    push!(cj, cur_col - 1)
                    push!(av, cur_val)
                end
                cur_col, cur_val = col, val
            end
        end
        if cur_val != 0.0
            push!(ri, r - 1)
            push!(cj, cur_col - 1)
            push!(av, cur_val)
        end
    end
    return rows
end

function emit_eq_group!(
    model::MOI.ModelLike,
    ::Type{F},
    ::Type{S},
    indices,
    ri::Vector{Int},
    cj::Vector{Int},
    av::Vector{Float64},
    rhs::Vector{Float64},
    scratch::Vector{Tuple{Int,Float64}},
    columns::Dict{MOI.VariableIndex,Int},
    maps::Dict{Any,ConstraintMap},
) where {F,S}
    for ci in indices
        f = MOI.get(model, MOI.ConstraintFunction(), ci)
        s = MOI.get(model, MOI.ConstraintSet(), ci)
        if S <: MOI.EqualTo
            r = emit_row!(ri, cj, av, rhs, scratch, columns, f, 1.0, s.value)
            maps[ci] = ConstraintMap([r], [-1.0], Float64(s.value), true)
        elseif F <: MOI.VectorOfVariables
            vars = f.variables
            rows = Vector{Int}(undef, length(vars))
            for (k, v) in enumerate(vars)
                rows[k] = emit_row!(ri, cj, av, rhs, scratch, columns, v, 1.0, 0.0)
            end
            maps[ci] = ConstraintMap(rows, fill(-1.0, length(rows)), 0.0, false)
        else
            m = length(f.constants)
            rows = emit_vector_affine_rows!(ri, cj, av, rhs, scratch, columns, f, ((i, 1.0) for i in 1:m))
            maps[ci] = ConstraintMap(rows, fill(-1.0, length(rows)), 0.0, false)
        end
    end
    return
end

function emit_orthant_group!(
    model::MOI.ModelLike,
    ::Type{F},
    ::Type{S},
    indices,
    ri::Vector{Int},
    cj::Vector{Int},
    av::Vector{Float64},
    rhs::Vector{Float64},
    scratch::Vector{Tuple{Int,Float64}},
    columns::Dict{MOI.VariableIndex,Int},
    maps::Dict{Any,ConstraintMap},
) where {F,S}
    for ci in indices
        f = MOI.get(model, MOI.ConstraintFunction(), ci)
        s = MOI.get(model, MOI.ConstraintSet(), ci)
        if S <: MOI.LessThan
            r = emit_row!(ri, cj, av, rhs, scratch, columns, f, 1.0, s.upper)
            maps[ci] = ConstraintMap([r], [-1.0], Float64(s.upper), true)
        elseif S <: MOI.GreaterThan
            r = emit_row!(ri, cj, av, rhs, scratch, columns, f, -1.0, -s.lower)
            maps[ci] = ConstraintMap([r], [1.0], Float64(s.lower), true)
        elseif F <: MOI.VectorOfVariables
            vars = f.variables
            rows = Vector{Int}(undef, length(vars))
            for (k, v) in enumerate(vars)
                rows[k] = emit_row!(ri, cj, av, rhs, scratch, columns, v, -1.0, 0.0)
            end
            maps[ci] = ConstraintMap(rows, fill(1.0, length(rows)), 0.0, false)
        else
            m = length(f.constants)
            rows = emit_vector_affine_rows!(ri, cj, av, rhs, scratch, columns, f, ((i, -1.0) for i in 1:m))
            maps[ci] = ConstraintMap(rows, fill(1.0, length(rows)), 0.0, false)
        end
    end
    return
end

function emit_soc_group!(
    model::MOI.ModelLike,
    ::Type{F},
    ::Type{S},
    indices,
    ri::Vector{Int},
    cj::Vector{Int},
    av::Vector{Float64},
    rhs::Vector{Float64},
    blocks::Vector{Int},
    soc_blocks::Vector{Int},
    scratch::Vector{Tuple{Int,Float64}},
    columns::Dict{MOI.VariableIndex,Int},
    maps::Dict{Any,ConstraintMap},
) where {F,S}
    for ci in indices
        f = MOI.get(model, MOI.ConstraintFunction(), ci)
        s = MOI.get(model, MOI.ConstraintSet(), ci)
        dim = s.dimension
        dim > 0 || throw(ArgumentError("SecondOrderCone dimension must be positive"))
        push!(soc_blocks, length(blocks))
        push!(blocks, dim)
        if F <: MOI.VectorOfVariables
            vars = f.variables
            length(vars) == dim || throw(DimensionMismatch("SOC function and cone dimensions differ"))
            rows = Vector{Int}(undef, dim)
            for (k, v) in enumerate(vars)
                rows[k] = emit_row!(ri, cj, av, rhs, scratch, columns, v, -1.0, 0.0)
            end
        else
            length(f.constants) == dim || throw(DimensionMismatch("SOC function and cone dimensions differ"))
            rows = emit_vector_affine_rows!(ri, cj, av, rhs, scratch, columns, f, ((i, -1.0) for i in 1:dim))
        end
        maps[ci] = ConstraintMap(rows, fill(1.0, dim), 0.0, false)
    end
    return
end

function emit_psd_group!(
    model::MOI.ModelLike,
    ::Type{F},
    ::Type{S},
    indices,
    ri::Vector{Int},
    cj::Vector{Int},
    av::Vector{Float64},
    rhs::Vector{Float64},
    blocks::Vector{Int},
    hermitian_blocks::Vector{Int},
    scratch::Vector{Tuple{Int,Float64}},
    columns::Dict{MOI.VariableIndex,Int},
    maps::Dict{Any,ConstraintMap},
) where {F,S}
    for ci in indices
        f = MOI.get(model, MOI.ConstraintFunction(), ci)
        s = MOI.get(model, MOI.ConstraintSet(), ci)
        coordinates = psd_coordinates(s)
        dim = length(coordinates)
        if !isempty(coordinates)
            S == HermitianPSD && push!(hermitian_blocks, length(blocks))
            push!(blocks, s.side_dimension)
        end
        factors = Vector{Float64}(undef, dim)
        for (index, scale) in coordinates
            # MOI's matrix dot product weights off-diagonals twice.
            factors[index] = inv(scale)
        end
        if F <: MOI.VectorOfVariables
            vars = f.variables
            length(vars) == dim || throw(DimensionMismatch("PSD function and cone dimensions differ"))
            rows = Vector{Int}(undef, dim)
            for (index, scale) in coordinates
                rows[index] = emit_row!(ri, cj, av, rhs, scratch, columns, vars[index], -scale, 0.0)
            end
        else
            length(f.constants) == dim || throw(DimensionMismatch("PSD function and cone dimensions differ"))
            rows = emit_vector_affine_rows!(
                ri, cj, av, rhs, scratch, columns, f, ((index, -scale) for (index, scale) in coordinates),
            )
        end
        maps[ci] = ConstraintMap(rows, factors, 0.0, false)
    end
    return
end

function canonicalize_model(model::MOI.ModelLike)
    raw_vars = MOI.get(model, MOI.ListOfVariableIndices())
    nvars = length(raw_vars)
    constraint_types = Tuple{DataType,DataType}[
        (F, S) for (F, S) in MOI.get(model, MOI.ListOfConstraintTypesPresent())
    ]
    con_indices = Dict{Tuple{DataType,DataType},Vector{Any}}()
    for (F, S) in constraint_types
        con_indices[(F, S)] = collect(Any, MOI.get(model, MOI.ListOfConstraintIndices{F,S}()))
    end

    # Exact selector route: reorder raw variables by PSD/SOC block traversal only
    # when direct-variable cone blocks partition all variables. Every result is unpermuted.
    raw_columns = Dict{MOI.VariableIndex,Int}()
    sizehint!(raw_columns, nvars)
    for (i, v) in enumerate(raw_vars)
        raw_columns[v] = i
    end
    ordered = MOI.VariableIndex[]
    sizehint!(ordered, nvars)
    seen = falses(nvars)
    partition_ok = true
    for (F, S) in constraint_types
        S <: Union{MOI.PositiveSemidefiniteConeTriangle,HermitianPSD,SOC} || continue
        if !(F <: MOI.VectorOfVariables)
            partition_ok = false
            break
        end
        for ci in con_indices[(F, S)]
            f = MOI.get(model, MOI.ConstraintFunction(), ci)
            s = MOI.get(model, MOI.ConstraintSet(), ci)
            if S == SOC
                length(f.variables) == s.dimension ||
                    throw(DimensionMismatch("SOC function and cone dimensions differ"))
                for v in f.variables
                    idx = raw_columns[v]
                    if seen[idx]
                        partition_ok = false
                        break
                    end
                    seen[idx] = true
                    push!(ordered, v)
                end
            else
                coordinates = psd_coordinates(s)
                length(f.variables) == length(coordinates) ||
                    throw(DimensionMismatch("PSD function and cone dimensions differ"))
                for (index, _) in coordinates
                    v = f.variables[index]
                    idx = raw_columns[v]
                    if seen[idx]
                        partition_ok = false
                        break
                    end
                    seen[idx] = true
                    push!(ordered, v)
                end
            end
            partition_ok || break
        end
        partition_ok || break
    end
    # Ensure exact block emission order matches variable order: SOC blocks are emitted
    # after PSD blocks below, so match that exact ordering when partitioning.
    variables = raw_vars
    columns = raw_columns
    if partition_ok && length(ordered) == nvars
        # Re-collect in the exact cone emission order: PSD/Hermitian then SOC.
        empty!(ordered)
        for (F, S) in constraint_types
            S <: Union{MOI.PositiveSemidefiniteConeTriangle,HermitianPSD} || continue
            for ci in con_indices[(F, S)]
                f = MOI.get(model, MOI.ConstraintFunction(), ci)
                s = MOI.get(model, MOI.ConstraintSet(), ci)
                for (index, _) in psd_coordinates(s)
                    push!(ordered, f.variables[index])
                end
            end
        end
        for (F, S) in constraint_types
            S == SOC || continue
            for ci in con_indices[(F, S)]
                f = MOI.get(model, MOI.ConstraintFunction(), ci)
                append!(ordered, f.variables)
            end
        end
        variables = ordered
        reordered = Dict{MOI.VariableIndex,Int}()
        sizehint!(reordered, nvars)
        for (i, v) in enumerate(variables)
            reordered[v] = i
        end
        columns = reordered
    end

    ri, cj, av, rhs, blocks = Int[], Int[], Float64[], Float64[], Int[]
    hermitian_blocks = Int[]
    soc_blocks = Int[]
    scratch = Tuple{Int,Float64}[]
    maps = Dict{Any,ConstraintMap}()
    for (F, S) in constraint_types
        S <: Union{MOI.EqualTo,MOI.Zeros} || continue
        emit_eq_group!(model, F, S, con_indices[(F, S)], ri, cj, av, rhs, scratch, columns, maps)
    end
    zero_rows = length(rhs)
    for (F, S) in constraint_types
        (S <: Union{MOI.EqualTo,MOI.Zeros} ||
         S <: Union{MOI.PositiveSemidefiniteConeTriangle,HermitianPSD,SOC}) && continue
        emit_orthant_group!(model, F, S, con_indices[(F, S)], ri, cj, av, rhs, scratch, columns, maps)
    end
    nonnegative_count = length(rhs) - zero_rows
    nonnegative_count > 0 && push!(blocks, -nonnegative_count)
    for (F, S) in constraint_types
        S <: Union{MOI.PositiveSemidefiniteConeTriangle,HermitianPSD} || continue
        emit_psd_group!(
            model, F, S, con_indices[(F, S)], ri, cj, av, rhs, blocks, hermitian_blocks, scratch, columns, maps,
        )
    end
    for (F, S) in constraint_types
        S == SOC || continue
        emit_soc_group!(
            model, F, S, con_indices[(F, S)], ri, cj, av, rhs, blocks, soc_blocks, scratch, columns, maps,
        )
    end

    sense = MOI.get(model, MOI.ObjectiveSense())
    sign = sense == MOI.MAX_SENSE ? -1.0 : 1.0
    c = zeros(nvars)
    offset = 0.0
    if sense != MOI.FEASIBILITY_SENSE
        F = MOI.get(model, MOI.ObjectiveFunctionType())
        offset, terms = scalar_data(MOI.get(model, MOI.ObjectiveFunction{F}()))
        for (v, coefficient) in terms
            c[columns[v]] += sign * coefficient
        end
    end
    all(isfinite, av) && all(isfinite, rhs) && all(isfinite, c) && isfinite(offset) ||
        throw(ArgumentError("nonfinite model data"))

    canonical = CanonicalModel(
        length(rhs),
        nvars,
        ri,
        cj,
        av,
        rhs,
        c,
        blocks,
        hermitian_blocks,
        soc_blocks,
        zero_rows,
        sign * offset,
        Int8(sign),
        sense,
        variables,
        maps,
    )
    return canonical, columns, raw_vars, constraint_types, con_indices
end

function canonical_to_dict(cm::CanonicalModel)
    data = Dict{String,Any}(
        "schema_version" => 1,
        "format" => "nctssos-conic-v1",
        "A" => Dict("shape" => [cm.nrows, cm.ncols], "row" => cm.ri, "col" => cm.cj, "value" => cm.av),
        "b" => cm.b,
        "c" => cm.c,
        "blocks" => cm.blocks,
        "zero_rows" => cm.zero_rows,
        "objective_offset" => cm.objective_offset,
        "source_objective_sign" => Float64(cm.source_objective_sign),
        "source" => Dict(
            "revision" => "MOI",
            "case_id" => "MOI-model",
            "family" => "MOI",
            "n" => cm.ncols,
            "mode" => "MOI",
            "formulation" => "affine-conic",
        ),
    )
    isempty(cm.hermitian_blocks) || (data["hermitian_blocks"] = cm.hermitian_blocks)
    isempty(cm.soc_blocks) || (data["soc_blocks"] = cm.soc_blocks)
    return data
end

function canonicalize(o::Optimizer)
    isnothing(o.canonical) && throw(ArgumentError("optimizer model is empty"))
    cm = o.canonical
    legacy_maps = Dict{Any,Tuple{Vector{Int},Vector{Float64}}}(
        ci => (m.rows, m.factors) for (ci, m) in cm.dual_maps
    )
    return canonical_to_dict(cm), cm.variables, legacy_maps
end

function canonicalize(source::MOI.ModelLike)
    cm, _, _, _, _ = canonicalize_model(source)
    legacy_maps = Dict{Any,Tuple{Vector{Int},Vector{Float64}}}(
        ci => (m.rows, m.factors) for (ci, m) in cm.dual_maps
    )
    return canonical_to_dict(cm), cm.variables, legacy_maps
end

function MOI.copy_to(o::Optimizer, source::MOI.ModelLike)
    MOI.empty!(o)
    for (F, S) in MOI.get(source, MOI.ListOfConstraintTypesPresent())
        MOI.supports_constraint(o, F, S) || throw(MOI.UnsupportedConstraint{F,S}())
    end
    F = MOI.get(source, MOI.ObjectiveFunctionType())
    MOI.supports(o, MOI.ObjectiveFunction{F}()) ||
        throw(MOI.UnsupportedAttribute(MOI.ObjectiveFunction{F}()))

    cm, columns, raw_vars, constraint_types, con_indices = canonicalize_model(source)

    model_attrs = MOI.get(source, MOI.ListOfModelAttributesSet())
    name = MOI.Name() in model_attrs ? String(MOI.get(source, MOI.Name())) : ""

    var_names = Dict{MOI.VariableIndex,String}()
    if MOI.VariableName() in MOI.get(source, MOI.ListOfVariableAttributesSet())
        for v in raw_vars
            vn = MOI.get(source, MOI.VariableName(), v)
            isempty(vn) || (var_names[v] = String(vn))
        end
    end

    con_names = Dict{Any,String}()
    for (Fc, Sc) in constraint_types
        if MOI.ConstraintName() in MOI.get(source, MOI.ListOfConstraintAttributesSet{Fc,Sc}())
            for ci in con_indices[(Fc, Sc)]
                cn = MOI.get(source, MOI.ConstraintName(), ci)
                isempty(cn) || (con_names[ci] = String(cn))
            end
        end
    end

    o.canonical = cm
    o.meta = ModelMetadata(name, raw_vars, var_names, con_names, constraint_types, con_indices)
    o.variables = cm.variables
    o.var_index = columns
    o.dual_maps = cm.dual_maps
    o.rhs = cm.b

    index_map = U.IndexMap()
    for v in raw_vars
        index_map[v] = v
    end
    for (_, cis) in con_indices
        for ci in cis
            index_map[ci] = ci
        end
    end
    return index_map
end

function check_lengths(problem_bytes::Integer, settings_bytes::Integer)
    0 <= problem_bytes <= MAX_INPUT_BYTES && 0 <= settings_bytes <= MAX_INPUT_BYTES ||
        throw(ArgumentError("JSON input exceeds 256 MiB byte limit"))
    return
end

function artifact_library_path()
    root = artifact"hermiferro"
    libname = Sys.iswindows() ? "hermiferro.dll" : "libhermiferro." * Libdl.dlext
    direct = joinpath(root, libname)
    isfile(direct) && return normpath(direct)
    for entry in readdir(root; join=true)
        isdir(entry) || continue
        candidate = joinpath(entry, libname)
        isfile(candidate) && return normpath(candidate)
    end
    return ""
end

function explicit_library_path(o::Optimizer)
    configured_path = o.options["library_path"]
    isempty(configured_path) || return configured_path
    return get(ENV, "HERMIFERRO_LIBRARY", "")
end

function library_path(o::Optimizer)
    explicit = explicit_library_path(o)
    return isempty(explicit) ? artifact_library_path() : explicit
end

function open_library(o::Optimizer)
    path = library_path(o)
    isempty(path) && throw(ArgumentError(
        "No hermiferro shared library available for $(Sys.MACHINE). Set library_path or ENV[\"HERMIFERRO_LIBRARY\"] to a compatible shared library."))
    return Libdl.dlopen(path)
end

function supported_abi(handle)
    version = Libdl.dlsym_e(handle, :hermiferro_abi_version)
    return version != C_NULL && ccall(version, UInt32, ()) == 1
end

function has_hermitian_psd(handle)
    capability = Libdl.dlsym_e(handle, :hermiferro_supports_hermitian_psd)
    return capability != C_NULL && ccall(capability, UInt32, ()) == 1
end

function has_binary_abi(handle)
    capability = Libdl.dlsym_e(handle, :hermiferro_supports_binary_abi)
    return capability != C_NULL && ccall(capability, UInt32, ()) == 1
end

function has_soc(handle)
    capability = Libdl.dlsym_e(handle, :hermiferro_supports_soc)
    return capability != C_NULL && ccall(capability, UInt32, ()) == 1
end

function library_capabilities(o::Optimizer)
    path = library_path(o)
    isempty(path) && return NO_CAPABILITIES
    resolved = abspath(path)
    st = try
        stat(resolved)
    catch err
        err isa InterruptException && rethrow()
        return NO_CAPABILITIES
    end
    isfile(resolved) || return NO_CAPABILITIES
    key = (resolved, Float64(st.mtime), Int64(st.size))
    cached = get(CAPABILITY_CACHE, key, nothing)
    cached === nothing || return cached
    handle = try
        open_library(o)
    catch err
        err isa InterruptException && rethrow()
        return NO_CAPABILITIES
    end
    caps = try
        abi = supported_abi(handle)
        (
            abi=abi,
            hermitian=abi && has_hermitian_psd(handle),
            binary_abi=abi && has_binary_abi(handle),
            soc=abi && has_soc(handle),
        )
    finally
        Libdl.dlclose(handle)
    end
    CAPABILITY_CACHE[key] = caps
    return caps
end

function supports_hermitian_psd(o::Optimizer)
    isempty(explicit_library_path(o)) && return true
    return library_capabilities(o).hermitian
end

function supports_soc(o::Optimizer)
    isempty(explicit_library_path(o)) && return true
    return library_capabilities(o).soc
end

function to_csize_vec(v::Vector{Int})
    return sizeof(Int) == sizeof(Csize_t) ? v : Csize_t.(v)
end

function copy_raw_f64(ptr::Ptr{Float64}, len::Csize_t)
    n = Int(len)
    n == 0 && return Float64[]
    out = Vector{Float64}(undef, n)
    unsafe_copyto!(pointer(out), ptr, n)
    return out
end

function call_library_binary(
    cm::CanonicalModel,
    settings::String,
    o::Optimizer;
    hermitian_psd::Bool=false,
    soc::Bool=false,
)
    check_lengths(0, ncodeunits(settings))
    ri = to_csize_vec(cm.ri)
    cj = to_csize_vec(cm.cj)
    av = cm.av
    b = cm.b
    c = cm.c
    blocks = sizeof(Int) == sizeof(Int64) ? cm.blocks : Int64.(cm.blocks)
    herm = to_csize_vec(cm.hermitian_blocks)
    soc_v = to_csize_vec(cm.soc_blocks)

    handle = open_library(o)
    try
        supported_abi(handle) || error("unsupported hermiferro ABI version")
        if hermitian_psd && !has_hermitian_psd(handle)
            error("the configured hermiferro library does not support native Hermitian PSD cones")
        end
        use_v2 = has_soc(handle)
        if soc && !use_v2
            error("the configured hermiferro library does not support native SecondOrderCone")
        end
        release = Libdl.dlsym(handle, :hermiferro_binary_result_free)
        out_ref = Ref(HermiferroBinaryResult(C_NULL, C_NULL, 0, C_NULL, 0, C_NULL, 0))
        rc = if use_v2
            solve = Libdl.dlsym(handle, :hermiferro_solve_binary_v2)
            GC.@preserve ri cj av b c blocks herm soc_v settings begin
                problem_ref = Ref(HermiferroBinaryProblemV2(
                    Csize_t(cm.nrows),
                    Csize_t(cm.ncols),
                    Csize_t(length(av)),
                    isempty(av) ? C_NULL : Ptr{Csize_t}(pointer(ri)),
                    isempty(av) ? C_NULL : Ptr{Csize_t}(pointer(cj)),
                    isempty(av) ? C_NULL : pointer(av),
                    isempty(b) ? C_NULL : pointer(b),
                    isempty(c) ? C_NULL : pointer(c),
                    isempty(blocks) ? C_NULL : Ptr{Int64}(pointer(blocks)),
                    Csize_t(length(blocks)),
                    isempty(herm) ? C_NULL : Ptr{Csize_t}(pointer(herm)),
                    Csize_t(length(herm)),
                    isempty(soc_v) ? C_NULL : Ptr{Csize_t}(pointer(soc_v)),
                    Csize_t(length(soc_v)),
                    Csize_t(cm.zero_rows),
                    Float64(cm.objective_offset),
                    cm.source_objective_sign,
                ))
                ccall(
                    solve,
                    Cint,
                    (Ptr{HermiferroBinaryProblemV2}, Ptr{UInt8}, Csize_t, Ptr{HermiferroBinaryResult}),
                    problem_ref,
                    pointer(settings),
                    ncodeunits(settings),
                    out_ref,
                )
            end
        else
            solve = Libdl.dlsym(handle, :hermiferro_solve_binary)
            GC.@preserve ri cj av b c blocks herm settings begin
                problem_ref = Ref(HermiferroBinaryProblem(
                    Csize_t(cm.nrows),
                    Csize_t(cm.ncols),
                    Csize_t(length(av)),
                    isempty(av) ? C_NULL : Ptr{Csize_t}(pointer(ri)),
                    isempty(av) ? C_NULL : Ptr{Csize_t}(pointer(cj)),
                    isempty(av) ? C_NULL : pointer(av),
                    isempty(b) ? C_NULL : pointer(b),
                    isempty(c) ? C_NULL : pointer(c),
                    isempty(blocks) ? C_NULL : Ptr{Int64}(pointer(blocks)),
                    Csize_t(length(blocks)),
                    isempty(herm) ? C_NULL : Ptr{Csize_t}(pointer(herm)),
                    Csize_t(length(herm)),
                    Csize_t(cm.zero_rows),
                    Float64(cm.objective_offset),
                    cm.source_objective_sign,
                ))
                ccall(
                    solve,
                    Cint,
                    (Ptr{HermiferroBinaryProblem}, Ptr{UInt8}, Csize_t, Ptr{HermiferroBinaryResult}),
                    problem_ref,
                    pointer(settings),
                    ncodeunits(settings),
                    out_ref,
                )
            end
        end
        rc == 0 || error("hermiferro binary ABI rejected output buffer")
        try
            res = out_ref[]
            res.meta_json == C_NULL && error("hermiferro binary ABI returned null metadata")
            parsed = JSON.parse(unsafe_string(res.meta_json); dicttype=Dict{String,Any})
            if get(parsed, "status", "error") != "error"
                parsed["x"] = copy_raw_f64(res.x_ptr, res.x_len)
                parsed["s"] = copy_raw_f64(res.s_ptr, res.s_len)
                parsed["z"] = copy_raw_f64(res.z_ptr, res.z_len)
            end
            return parsed
        finally
            ccall(release, Cvoid, (Ptr{HermiferroBinaryResult},), out_ref)
        end
    finally
        Libdl.dlclose(handle)
    end
end

function call_library_binary(
    data::Dict,
    settings::String,
    o::Optimizer;
    hermitian_psd::Bool=false,
    soc::Bool=false,
)
    a_dict = data["A"]
    shape = a_dict["shape"]::Vector{Int}
    cm = CanonicalModel(
        shape[1],
        shape[2],
        a_dict["row"]::Vector{Int},
        a_dict["col"]::Vector{Int},
        a_dict["value"]::Vector{Float64},
        data["b"]::Vector{Float64},
        data["c"]::Vector{Float64},
        data["blocks"]::Vector{Int},
        get(data, "hermitian_blocks", Int[])::Vector{Int},
        get(data, "soc_blocks", Int[])::Vector{Int},
        data["zero_rows"]::Int,
        Float64(data["objective_offset"]),
        Int8(data["source_objective_sign"]),
        MOI.MIN_SENSE,
        MOI.VariableIndex[],
        Dict{Any,ConstraintMap}(),
    )
    return call_library_binary(cm, settings, o; hermitian_psd, soc)
end

function call_library(
    problem::String,
    settings::String,
    o::Optimizer;
    hermitian_psd::Bool=false,
    soc::Bool=false,
)
    check_lengths(ncodeunits(problem), ncodeunits(settings))
    handle = open_library(o)
    try
        supported_abi(handle) || error("unsupported hermiferro ABI version")
        if hermitian_psd && !has_hermitian_psd(handle)
            error("the configured hermiferro library does not support native Hermitian PSD cones")
        end
        if soc && !has_soc(handle)
            error("the configured hermiferro library does not support native SecondOrderCone")
        end
        solve = Libdl.dlsym(handle, :hermiferro_solve_json)
        release = Libdl.dlsym(handle, :hermiferro_string_free)
        output = GC.@preserve problem settings begin
            ccall(
                solve,
                Ptr{UInt8},
                (Ptr{UInt8}, Csize_t, Ptr{UInt8}, Csize_t),
                pointer(problem),
                ncodeunits(problem),
                pointer(settings),
                ncodeunits(settings),
            )
        end
        output == C_NULL && error("hermiferro returned a null output pointer")
        try
            return JSON.parse(unsafe_string(output); dicttype=Dict{String,Any})
        finally
            ccall(release, Cvoid, (Ptr{UInt8},), output)
        end
    finally
        Libdl.dlclose(handle)
    end
end

function MOI.optimize!(o::Optimizer)
    clear_result!(o)
    started = time_ns()
    try
        if o.options["seconds"] == 0
            o.termination = MOI.TIME_LIMIT
            o.raw_status = "Zero time limit; optimization was not started"
            return
        end
        isnothing(o.canonical) && throw(ArgumentError("cannot optimize an empty model"))
        cm = o.canonical
        settings = Dict{String,Any}(
            k => o.options[k] for k in ("engine", "tolerance", "max_iterations", "seconds")
        )
        if o.options["engine"] == "ipm"
            settings["chordal_decomposition"] = o.options["chordal_decomposition"]
            settings["block_schur"] = o.options["block_schur"]
            settings["verbose"] = !o.silent
            o.options["num_threads"] > 1 && (settings["num_threads"] = o.options["num_threads"])
            !isnothing(o.options["block_schur_bytes"]) &&
                (settings["block_schur_bytes"] = o.options["block_schur_bytes"])
        end
        # MOI's nothing disables the limit. The Rust settings schema requires
        # a positive finite number, so use its largest Float64 value.
        isnothing(settings["seconds"]) && (settings["seconds"] = floatmax(Float64))
        hermitian_psd = !isempty(cm.hermitian_blocks)
        soc = !isempty(cm.soc_blocks)
        settings_json = JSON.json(settings)
        result = if library_capabilities(o).binary_abi
            call_library_binary(cm, settings_json, o; hermitian_psd, soc)
        else
            call_library(JSON.json(canonical_to_dict(cm)), settings_json, o; hermitian_psd, soc)
        end
        status = get(result, "status", "error")
        if status == "error"
            o.termination = MOI.OTHER_ERROR
            o.raw_status = String(get(result, "error", "hermiferro error"))
            return
        end
        termination = get(
            Dict(
                "solved" => MOI.OPTIMAL,
                "iteration_limit" => MOI.ITERATION_LIMIT,
                "time_limit" => MOI.TIME_LIMIT,
                "almost_solved" => MOI.ALMOST_OPTIMAL,
                "primal_infeasible" => MOI.INFEASIBLE,
                "dual_infeasible" => MOI.DUAL_INFEASIBLE,
                "almost_primal_infeasible" => MOI.ALMOST_INFEASIBLE,
                "almost_dual_infeasible" => MOI.ALMOST_DUAL_INFEASIBLE,
                "numerical_error" => MOI.NUMERICAL_ERROR,
                "insufficient_progress" => MOI.SLOW_PROGRESS,
                "max_iterations" => MOI.ITERATION_LIMIT,
                "max_time" => MOI.TIME_LIMIT,
                "callback_terminated" => MOI.INTERRUPTED,
                "unsolved" => MOI.OTHER_ERROR,
                "certificate_check_failed" => MOI.NUMERICAL_ERROR,
                "validation_failed" => MOI.NUMERICAL_ERROR,
            ),
            status,
            MOI.OTHER_ERROR,
        )
        termination == MOI.OTHER_ERROR && status != "unsolved" && error("unknown hermiferro status: $status")
        kind = get(result, "solution_kind", "point")
        diagnostics = get(result, "diagnostics", String[])
        raw_status = isempty(diagnostics) ? String(status) : String(status) * ": " * join(string.(diagnostics), "; ")
        if kind == "none"
            o.termination, o.raw_status = termination, raw_status
            return
        end
        x, z = result["x"], result["z"]
        if kind in ("point", "dual_infeasibility_certificate")
            length(x) == length(cm.variables) || error("invalid primal result vector dimensions")
            all(isfinite, x) || error("nonfinite primal result vector")
        end
        if kind in ("point", "primal_infeasibility_certificate")
            length(z) == length(cm.b) || error("invalid dual result vector dimensions")
            all(isfinite, z) || error("nonfinite dual result vector")
        end
        kind in ("point", "primal_infeasibility_certificate", "dual_infeasibility_certificate") ||
            error("unknown solution kind: $kind")
        if kind == "primal_infeasibility_certificate"
            termination in (MOI.INFEASIBLE, MOI.ALMOST_INFEASIBLE) || error("inconsistent primal certificate status")
        elseif kind == "dual_infeasibility_certificate"
            termination in (MOI.DUAL_INFEASIBLE, MOI.ALMOST_DUAL_INFEASIBLE) || error("inconsistent dual certificate status")
        elseif termination in (MOI.INFEASIBLE, MOI.DUAL_INFEASIBLE, MOI.ALMOST_INFEASIBLE, MOI.ALMOST_DUAL_INFEASIBLE)
            error("infeasibility status requires a certificate")
        end
        o.result = result
        o.cached_ax = nothing
        o.termination, o.raw_status = termination, raw_status
    catch exception
        o.result = nothing
        o.cached_ax = nothing
        o.termination = MOI.OTHER_ERROR
        o.raw_status = sprint(showerror, exception)
    finally
        o.elapsed = (time_ns() - started) / 1e9
    end
    return
end

MOI.get(o::Optimizer, ::MOI.TerminationStatus) = o.termination
MOI.get(o::Optimizer, ::MOI.RawStatusString) = o.raw_status
MOI.get(o::Optimizer, ::MOI.ResultCount) = isnothing(o.result) ? 0 : 1
MOI.get(o::Optimizer, ::MOI.SolveTimeSec) = o.elapsed

function result_status(o, a)
    a.result_index == 1 && !isnothing(o.result) || return MOI.NO_SOLUTION
    kind = get(o.result, "solution_kind", "point")
    if kind == "primal_infeasibility_certificate"
        certificate = o.termination == MOI.ALMOST_INFEASIBLE ? MOI.NEARLY_INFEASIBILITY_CERTIFICATE : MOI.INFEASIBILITY_CERTIFICATE
        return a isa MOI.DualStatus ? certificate : MOI.NO_SOLUTION
    elseif kind == "dual_infeasibility_certificate"
        certificate = o.termination == MOI.ALMOST_DUAL_INFEASIBLE ? MOI.NEARLY_INFEASIBILITY_CERTIFICATE : MOI.INFEASIBILITY_CERTIFICATE
        return a isa MOI.PrimalStatus ? certificate : MOI.NO_SOLUTION
    end
    return o.termination == MOI.OPTIMAL ? MOI.FEASIBLE_POINT :
        o.termination == MOI.ALMOST_OPTIMAL ? MOI.NEARLY_FEASIBLE_POINT : MOI.OTHER_RESULT_STATUS
end

MOI.get(o::Optimizer, a::MOI.PrimalStatus) = result_status(o, a)
MOI.get(o::Optimizer, a::MOI.DualStatus) = result_status(o, a)

function require_solution_side(o, a, side)
    MOI.check_result_index_bounds(o, a)
    status = side == :primal ? MOI.get(o, MOI.PrimalStatus(a.result_index)) : MOI.get(o, MOI.DualStatus(a.result_index))
    status == MOI.NO_SOLUTION && throw(MOI.GetAttributeNotAllowed(a, "No $side solution is available for this result"))
    return
end

function variable_column(o::Optimizer, v::MOI.VariableIndex)
    return ensure_var_index!(o)[v]
end

function MOI.get(o::Optimizer, a::MOI.VariablePrimal, v::MOI.VariableIndex)
    require_solution_side(o, a, :primal)
    MOI.is_valid(o, v) || throw(MOI.InvalidIndex(v))
    return o.result["x"][variable_column(o, v)]
end

function evaluated_ax(o::Optimizer)
    x = o.result["x"]
    if !isnothing(o.cached_ax) && o.cached_ax[1] === x
        return o.cached_ax[2]
    end
    cm = o.canonical
    isnothing(cm) && error("canonical model missing")
    ax = zeros(Float64, cm.nrows)
    @inbounds for k in eachindex(cm.ri, cm.cj, cm.av)
        ax[cm.ri[k] + 1] += cm.av[k] * x[cm.cj[k] + 1]
    end
    o.cached_ax = (x, ax)
    return ax
end

function MOI.get(o::Optimizer, a::MOI.ConstraintPrimal, ci::MOI.ConstraintIndex)
    require_solution_side(o, a, :primal)
    MOI.is_valid(o, ci) || throw(MOI.InvalidIndex(ci))
    cm = o.canonical
    m = o.dual_maps[ci]
    ax = evaluated_ax(o)
    dual_cert = get(o.result, "solution_kind", "point") == "dual_infeasibility_certificate"
    if m.is_scalar
        r = only(m.rows)
        f = only(m.factors)
        return dual_cert ? (-f * ax[r]) : (m.offset + f * (cm.b[r] - ax[r]))
    end
    values = Vector{Float64}(undef, length(m.rows))
    if dual_cert
        @inbounds for k in eachindex(m.rows, m.factors)
            values[k] = -m.factors[k] * ax[m.rows[k]]
        end
    else
        @inbounds for k in eachindex(m.rows, m.factors)
            r = m.rows[k]
            values[k] = m.factors[k] * (cm.b[r] - ax[r])
        end
    end
    return values
end

function MOI.get(o::Optimizer, a::MOI.ConstraintDual, ci::MOI.ConstraintIndex)
    require_solution_side(o, a, :dual)
    MOI.is_valid(o, ci) || throw(MOI.InvalidIndex(ci))
    m = o.dual_maps[ci]
    z = o.result["z"]
    if m.is_scalar
        return z[only(m.rows)] * only(m.factors)
    end
    values = Vector{Float64}(undef, length(m.rows))
    @inbounds for k in eachindex(m.rows, m.factors)
        values[k] = z[m.rows[k]] * m.factors[k]
    end
    return values
end

function MOI.get(o::Optimizer, a::MOI.ObjectiveValue)
    require_solution_side(o, a, :primal)
    cm = o.canonical
    isnothing(cm) && return 0.0
    cm.sense == MOI.FEASIBILITY_SENSE && return 0.0
    sign = Float64(cm.source_objective_sign)
    lin = dot(cm.c, o.result["x"])
    if get(o.result, "solution_kind", "point") == "dual_infeasibility_certificate"
        return sign * lin
    end
    return sign * (lin + cm.objective_offset)
end

function MOI.get(o::Optimizer, a::MOI.DualObjectiveValue)
    require_solution_side(o, a, :dual)
    cm = o.canonical
    sign = (!isnothing(cm) && cm.sense == MOI.MAX_SENSE) ? -1.0 : 1.0
    if get(o.result, "solution_kind", "point") == "primal_infeasibility_certificate"
        rhs = (!isnothing(cm) && length(cm.b) == length(o.result["z"])) ? cm.b : o.rhs
        return sign * -dot(rhs, o.result["z"])
    end
    return sign * o.result["internal_errors"]["dual_objective"]
end

MOI.get(o::Optimizer, a::MOI.VariablePrimal, vs::Vector{MOI.VariableIndex}) =
    [MOI.get(o, a, v) for v in vs]
MOI.get(o::Optimizer, a::MOI.ConstraintPrimal, cs::Vector{<:MOI.ConstraintIndex}) =
    [MOI.get(o, a, c) for c in cs]
MOI.get(o::Optimizer, a::MOI.ConstraintDual, cs::Vector{<:MOI.ConstraintIndex}) =
    [MOI.get(o, a, c) for c in cs]
end
