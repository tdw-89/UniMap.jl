"""
    parse_int_list("50,100,150") -> sorted unique Vector{Int}
"""
function parse_int_list(s::AbstractString)
    vals = [parse(Int, strip(x)) for x in split(s, ',') if !isempty(strip(x))]
    return sort!(unique!(vals))
end

const ORIENTATIONS = Dict("both" => ['+', '-'], "plus" => ['+'], "minus" => ['-'])

"""
    parse_orientation("both" | "plus" | "minus") -> Vector{Char}

`plus`: R1 from the forward strand at the fragment start; `minus`: R1 = reverse complement
of the fragment end.
"""
function parse_orientation(s::AbstractString)
    o = get(ORIENTATIONS, s, nothing)
    o === nothing && throw(ArgumentError("orientation must be one of: both, plus, minus (got '$s')"))
    return copy(o)
end

function check_lengths(name::AbstractString, v::AbstractVector{<:Integer})
    isempty(v) && throw(ArgumentError("no $name given"))
    all(>(0), v) || throw(ArgumentError("$name must be positive"))
    allunique(v) || throw(ArgumentError("$name must be unique"))
    return sort!(collect(Int, v))
end

"""
    canonical_read_length(Ls, L, F) -> Int

Simulated reads for `(L, F)` have mate length `m = min(L, F)`, independent of `L` once
`F <= L`. When `Ls` is sorted ascending, every `(L, F)` with `F <= L` is identical to
`(L0, F)` where `L0` is the smallest simulated read length `>= F`.
"""
function canonical_read_length(Ls::AbstractVector{<:Integer}, L::Integer, F::Integer)
    F > L && return Int(L)
    idx = findfirst(>=(F), Ls)
    return idx === nothing ? Int(L) : Int(Ls[idx])
end

"""
    owned_fragment_lengths(Ls, L, Fs) -> Vector{Int}

Subset of `Fs` whose canonical read length in `Ls` is `L` (i.e. not already simulated and
aligned identically by a shorter read length in `Ls`).
"""
owned_fragment_lengths(Ls::AbstractVector{<:Integer}, L::Integer, Fs::AbstractVector{<:Integer}) =
    Int[Int(F) for F in Fs if canonical_read_length(Ls, L, F) == L]
