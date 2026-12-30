"""
    minimum_weight_perfect_matching(g, w::Dict{Edge,Real}; tmaxscale)
    minimum_weight_perfect_matching(g, w::Dict{Edge,Real}, cutoff; tmaxscale)
    minimum_weight_perfect_matching(g, w::Dict{Edge,Real}, algorithm::AbstractMinimumWeightPerfectMatchingAlgorithm; tmaxscale)
    minimum_weight_perfect_matching(g, w::Dict{Edge,Real}, cutoff, algorithm::AbstractMinimumWeightPerfectMatchingAlgorithm; tmaxscale)

Given a graph `g` and an edgemap `w` containing weights associated to edges,
returns a matching with the minimum total weight among the ones containing
exactly `nv(g)/2` edges.

Only edges with a weight in `w` are eligible. An optional `cutoff` excludes edges
with weights above it. The default [`LEMONMWPMAlgorithm`](@ref) throws an
`ArgumentError` if the eligible edges admit no perfect matching.

When the weights are non-integer types, the keyword argument `tmaxscale` can be used to
scale the weights to integer values.
The scaling is as follows:
```
tmax = floor(typemax(Int32) / tmaxscale)
weight = round(Int32, (weight-minimum_weight) / max(maximum_weight-minimum_weight, 1) * tmax)
```
The default is [`default_tmaxscale(g)`](@ref GraphsMatching.default_tmaxscale).
LEMON uses 32-bit integer arithmetic. A smaller `tmaxscale` gives finer rounding
but can cause overflow and silently return a non-optimal matching.

The returned object is of type [`MatchingResult`](@ref).

See also: [`BlossomVAlgorithm`](@ref)
"""
function minimum_weight_perfect_matching end

"""
    AbstractMinimumWeightPerfectMatchingAlgorithm

Abstract type that allows users to pass in their preferred algorithm

See also: [`minimum_weight_perfect_matching`](@ref), [`BlossomVAlgorithm`](@ref)
"""
abstract type AbstractMinimumWeightPerfectMatchingAlgorithm end

# LEMON computes reduced costs as p[u] + p[v] - 4w. Allow 4n weight units
# per node potential, including deferred updates, and 4 for the edge.
"""
    default_tmaxscale(g)

Return `8 * nv(g) + 4`. This limits the scaled weights in
[`minimum_weight_perfect_matching`](@ref) to leave room for LEMON's intermediate
values, which grow with the number of vertices.
"""
default_tmaxscale(g) = 8.0 * nv(g) + 4

"""
    BlossomVAlgorithm()

Use the BlossomV algorithm to find the minimum weight perfect matching.
Depends on the BlossomV.jl package. You have to call `using BlossomV`
before using this algorithm.

This algorithm dispatches to the BlossomV library, a C library for finding
minimum weight perfect matchings in general graphs.
The BlossomV library is not open source, and thus we can not distribute a
a precompiled binary with GraphsMatching.jl. We attempt to build it on
installation, but unlike typical Julia packages, the build process is prone
to failure if you do not have all the dependencies installed.
If BlossomV.jl does not work on your system,
consider using the LEMONGraphs.jl algorithm instead (the default algorithm),
which we distribute precompiled on all platforms.

See also: [`minimum_weight_perfect_matching`](@ref), [`LEMONMWPMAlgorithm`](@ref)
"""
struct BlossomVAlgorithm <: AbstractMinimumWeightPerfectMatchingAlgorithm end

"""
    LEMONMWPMAlgorithm()

Use the LEMON C++ implementation of minimum weight perfect matching.

See also: [`minimum_weight_perfect_matching`](@ref), [`BlossomVAlgorithm`](@ref)
"""
struct LEMONMWPMAlgorithm <: AbstractMinimumWeightPerfectMatchingAlgorithm end

function minimum_weight_perfect_matching(
    g::Graph, w::Dict{E,U}
) where {U<:Integer,E<:Edge}
    return minimum_weight_perfect_matching(g, w, LEMONMWPMAlgorithm())
end

function minimum_weight_perfect_matching(
    g::Graph, w::Dict{E,U}, cutoff::Real, algorithm::AbstractMinimumWeightPerfectMatchingAlgorithm=LEMONMWPMAlgorithm(); kws...
) where {U<:Real,E<:Edge}
    wnew = Dict{E,U}()
    for (e, c) in w
        if c <= cutoff
            wnew[e] = c
        end
    end
    return minimum_weight_perfect_matching(g, wnew, algorithm; kws...)
end

function minimum_weight_perfect_matching(
    g::Graph, w::Dict{E,U}, algorithm::AbstractMinimumWeightPerfectMatchingAlgorithm=LEMONMWPMAlgorithm(); tmaxscale=default_tmaxscale(g)
) where {U<:AbstractFloat,E<:Edge}
    isempty(w) && throw(ArgumentError("No eligible edges for a perfect matching"))
    wnew = Dict{E,Int32}()
    cmax = maximum(values(w))
    cmin = minimum(values(w))

    tmax = floor(typemax(Int32) / tmaxscale)
    for (e, c) in w
        wnew[e] = round(Int32, (c - cmin) / max(cmax - cmin, 1) * tmax)
    end
    match = minimum_weight_perfect_matching(g, wnew, algorithm)
    weight = zero(U)
    for i in 1:nv(g)
        j = match.mate[i]
        if j > i
            weight += w[E(i, j)]
        end
    end
    return MatchingResult(weight, match.mate)
end

function minimum_weight_perfect_matching(g::Graph, w::Dict{E,U}, ::LEMONMWPMAlgorithm) where {U<:Integer,E<:Edge}
    Lib = LEMONGraphs.Lib
    graph = Lib.ListGraph()
    nodes = [Lib.addNode(graph) for _ in vertices(g)]
    weights = Lib.ListGraphEdgeMap{Cint}(graph)
    for e in edges(g)
        haskey(w, e) || continue
        edge = Lib.addEdge(graph, nodes[src(e)], nodes[dst(e)])
        Lib.set(weights, edge, -w[e])
    end

    # The solver borrows the graph and weights. Only read mates after a successful run.
    GC.@preserve graph weights begin
        solver = Lib.MaxWeightedPerfectMatchingListGraphInt(graph, weights)
        Lib.run(solver) || throw(ArgumentError("No perfect matching exists for the eligible edges"))
        mate = [Lib.id(Lib.mate(solver, node)) + 1 for node in nodes]
        return MatchingResult(-Lib.matchingWeight(solver), mate)
    end
end
