using Aqua
using Graphs
using GraphsMatching
using Test
using HiGHS
using JuMP
using LinearAlgebra: I

if isempty(VERSION.prerelease)
    using JET
end

if !Sys.iswindows() && Sys.ARCH == :x86_64
    using Pkg
    Pkg.add("BlossomV")
    import BlossomV # to test the extension
end

@testset "GraphsMatching" begin
    @testset "Code quality" begin
        Aqua.test_all(GraphsMatching)
        if isempty(VERSION.prerelease)
            # Basic mode also considers vector objectives for our scalar JuMP models.
            if pkgversion(JET) < v"0.12"
                JET.test_package(GraphsMatching; target_defined_modules = true, mode = :typo)
            else
                JET.test_package(GraphsMatching; target_modules = (GraphsMatching,), mode = :typo)
            end
        end
    end

    @testset "maximum_weight_matching_reduction" begin
        # Vertex 3 must be paired with its copy in the doubled graph.
        w = [0.0 3 0; 3 0 1; 0 1 0]
        @test maximum_weight_matching_reduction(path_graph(3), w) == [Edge(1, 2), Edge(2, 1)]

        N = Int(1e2)
        g = complete_graph(N)
        for i = 1:10
            w = randn(N, N)
            w = transpose(w) * w
            match_sol = maximum_weight_matching(
                g,
                HiGHS.Optimizer,
                w,
            )
            match_red = maximum_weight_matching_reduction(g, w)
            sol = Edge[]
            for i = 1:N
                if (match_sol.mate[i] > 0)
                    push!(sol, Edge(i, match_sol.mate[i]))
                end
            end
            @test sol == match_red
        end
    end

    @testset "maximum_weight_matching" begin
        g = complete_graph(3)
        w = [
            1 2 1
            1 1 1
            3 1 1
        ]
        match = maximum_weight_matching(
            g,
            HiGHS.Optimizer,
            w,
        )
        @test match.mate[1] == 3
        @test match.weight ≈ 3

        g = complete_graph(3)
        w = zeros(3, 3)
        w[1, 2] = 1
        w[3, 2] = 1
        w[1, 3] = 1
        match = maximum_weight_matching(
            g,
            HiGHS.Optimizer,
            w,
        )
        @test match.weight ≈ 1


        g = Graph(4)
        add_edge!(g, 1, 3)
        add_edge!(g, 1, 4)
        add_edge!(g, 2, 4)

        w = zeros(4, 4)
        w[1, 3] = 1
        w[1, 4] = 3
        w[2, 4] = 1

        match = maximum_weight_matching(
            g,
            HiGHS.Optimizer,
            w,
        )
        @test match.weight ≈ 3
        @test match.mate[1] == 4
        @test match.mate[2] == -1
        @test match.mate[3] == -1
        @test match.mate[4] == 1

        g = Graph(4)
        add_edge!(g, 1, 2)
        add_edge!(g, 2, 3)
        add_edge!(g, 3, 1)
        add_edge!(g, 3, 4)
        match = maximum_weight_matching(
            g,
            HiGHS.Optimizer,
        )
        @test match.weight ≈ 2
        @test match.mate[1] == 2
        @test match.mate[2] == 1
        @test match.mate[3] == 4
        @test match.mate[4] == 3

        w = zeros(4, 4)
        w[1, 2] = 1
        w[2, 3] = 1
        w[1, 3] = 1
        w[3, 4] = 1

        match = maximum_weight_matching(
            g,
            HiGHS.Optimizer,
            w,
        )
        @test match.weight ≈ 2
        @test match.mate[1] == 2
        @test match.mate[2] == 1
        @test match.mate[3] == 4
        @test match.mate[4] == 3

        w = zeros(4, 4)
        w[1, 2] = 1
        w[2, 3] = 1
        w[1, 3] = 5
        w[3, 4] = 1

        match = maximum_weight_matching(
            g,
            HiGHS.Optimizer,
            w,
        )
        @test match.weight ≈ 5
        @test match.mate[1] == 3
        @test match.mate[2] == -1
        @test match.mate[3] == 1
        @test match.mate[4] == -1
    end


    @testset "maximum_weight_maximal_matching" begin

        g = complete_bipartite_graph(2, 2)
        w = zeros(4, 4)
        w[1, 3] = 10.0
        w[1, 4] = 1.0
        w[2, 3] = 2.0
        w[2, 4] = 11.0
        match = maximum_weight_maximal_matching(
            g,
            w,
            algorithm = LPAlgorithm(),
            optimizer = HiGHS.Optimizer,
        )
        @test match.weight ≈ 21
        @test match.mate[1] == 3
        @test match.mate[3] == 1
        @test match.mate[2] == 4
        @test match.mate[4] == 2

        g = complete_bipartite_graph(2, 4)
        w = zeros(6, 6)
        w[1, 3] = 10
        w[1, 4] = 0.5
        w[2, 3] = 11
        w[2, 4] = 1
        match = maximum_weight_maximal_matching(
            g,
            w,
            algorithm = LPAlgorithm(),
            optimizer = HiGHS.Optimizer,
        )
        @test match.weight ≈ 11.5
        @test match.mate[1] == 4
        @test match.mate[4] == 1
        @test match.mate[2] == 3
        @test match.mate[3] == 2

        g = complete_bipartite_graph(2, 6)
        w = zeros(8, 8)
        w[1, 3] = 10
        w[1, 4] = 0.5
        w[2, 3] = 11
        w[2, 4] = 1
        w[2, 5] = -1
        w[2, 6] = -1
        match = maximum_weight_maximal_matching(
            g,
            w,
            algorithm = LPAlgorithm(),
            optimizer = HiGHS.Optimizer,
            cutoff = 0,
        )
        @test match.weight ≈ 11.5
        @test match.mate[1] == 4
        @test match.mate[4] == 1
        @test match.mate[2] == 3
        @test match.mate[3] == 2

        g = complete_bipartite_graph(4, 2)
        w = zeros(6, 6)
        w[3, 5] = 10
        w[3, 6] = 0.5
        w[2, 5] = 11
        w[1, 6] = 1
        w[1, 5] = -1

        match = maximum_weight_maximal_matching(
            g,
            w,
            algorithm = LPAlgorithm(),
            optimizer = HiGHS.Optimizer,
            cutoff = 0,
        )
        @test match.weight ≈ 12
        @test match.mate[1] == 6
        @test match.mate[2] == 5
        @test match.mate[3] == -1
        @test match.mate[4] == -1
        @test match.mate[5] == 2
        @test match.mate[6] == 1


        g = complete_bipartite_graph(2, 2)
        w = zeros(4, 4)
        w[1, 3] = 10.0
        w[1, 4] = 1.0
        w[2, 3] = 2.0
        w[2, 4] = 11.0
        match = maximum_weight_maximal_matching(g, w, algorithm = HungarianAlgorithm())
        @test match.weight ≈ 21
        @test match.mate[1] == 3
        @test match.mate[3] == 1
        @test match.mate[2] == 4
        @test match.mate[4] == 2

        g = complete_graph(3)
        w = zeros(3, 3)
        @test !is_bipartite(g)
        @test_throws ErrorException maximum_weight_maximal_matching(
            g,
            w,
            algorithm = HungarianAlgorithm(),
        )

        g = complete_bipartite_graph(2, 4)
        w = zeros(6, 6)
        w[1, 3] = 10
        w[1, 4] = 0.5
        w[2, 3] = 11
        w[2, 4] = 1
        match = maximum_weight_maximal_matching(g, w, algorithm = HungarianAlgorithm())
        @test match.weight ≈ 11.5

        g = Graph(4)
        add_edge!(g, 1, 3)
        add_edge!(g, 1, 4)
        add_edge!(g, 2, 4)
        w = zeros(4, 4)
        w[1, 3] = 1
        w[1, 4] = 3
        w[2, 4] = 1
        match = maximum_weight_maximal_matching(g, w, algorithm = HungarianAlgorithm())
        @test match.weight ≈ 2

    end



    @testset "minimum_weight_perfect_matching" begin
        algos = Any[LEMONMWPMAlgorithm()]
        if !Sys.iswindows() && Sys.ARCH == :x86_64
            push!(algos, BlossomVAlgorithm())
        end
        for algorithm in algos

            w = Dict(Edge(1, 2) => 500)
            g = Graph(2)
            add_edge!(g, 1, 2)
            match = minimum_weight_perfect_matching(g, w, algorithm)
            @test match.mate[1] == 2


            w = Dict(
                Edge(1, 2) => 500,
                Edge(1, 3) => 600,
                Edge(2, 3) => 700,
                Edge(3, 4) => 100,
                Edge(2, 4) => 1000,
            )

            g = complete_graph(4)
            match = minimum_weight_perfect_matching(g, w, algorithm)
            @test match.mate[1] == 2
            @test match.mate[2] == 1
            @test match.mate[3] == 4
            @test match.mate[4] == 3
            @test match.weight ≈ 600

            w = Dict(
                Edge(1, 2) => 500,
                Edge(1, 3) => 400,
                Edge(2, 3) => 300,
                Edge(3, 4) => 1000,
                Edge(2, 4) => 1000,
            )
            g = complete_graph(4)
            match = minimum_weight_perfect_matching(g, w, algorithm)
            @test match.mate[1] == 3
            @test match.mate[2] == 4
            @test match.mate[3] == 1
            @test match.mate[4] == 2
            @test match.weight ≈ 1400

            g = complete_bipartite_graph(2, 2)
            w = Dict{Edge,Float64}()
            w[Edge(1, 3)] = -10
            w[Edge(1, 4)] = -0.5
            w[Edge(2, 3)] = -11
            w[Edge(2, 4)] = -1

            match = minimum_weight_perfect_matching(g, w, algorithm)
            @test match.mate[1] == 4
            @test match.mate[4] == 1
            @test match.mate[2] == 3
            @test match.mate[3] == 2
            @test match.weight ≈ -11.5


            g = complete_graph(4)
            w = Dict{Edge,Float64}()
            w[Edge(1, 3)] = 10
            w[Edge(1, 4)] = 0.5
            w[Edge(2, 3)] = 11
            w[Edge(2, 4)] = 2
            w[Edge(1, 2)] = 100

            match = minimum_weight_perfect_matching(g, w, 50, algorithm)
            @test match.mate[1] == 4
            @test match.mate[4] == 1
            @test match.mate[2] == 3
            @test match.mate[3] == 2
            @test match.weight ≈ 11.5

            # Issue #5
            g = Graph(Graph([Edge(1, 2), Edge(2, 3), Edge(4, 1)]))
            w = Dict(Edge(1, 2) => 2.0, Edge(2, 3) => 2.0, Edge(1, 4) => 2.0)
            match = minimum_weight_perfect_matching(g, w)
            @test match.mate == [4, 3, 2, 1]
            @test match.weight == 4.0

            g = Graph([Edge(1, 2)])
            wFloat = Dict(Edge(1, 2) => 2.0)
            wInt = Dict(Edge(1, 2) => 2)
            matchFloat = minimum_weight_perfect_matching(g, wFloat, algorithm)
            matchInt = minimum_weight_perfect_matching(g, wInt, algorithm)
            @test matchFloat.mate == matchInt.mate
            @test matchFloat.weight == matchInt.weight

        end
    end

    @testset "minimum_weight_perfect_matching: excluded edges" begin
        # Omitting (1, 6) leaves a path with exactly one perfect matching.
        g = cycle_graph(6)
        w = Dict(Edge(i, i + 1) => c for (i, c) in enumerate([0.1, 0.0, 0.9, 0.0, 1.0]))
        match = minimum_weight_perfect_matching(g, w)
        @test match.mate == [2, 1, 4, 3, 6, 5]
        @test match.weight == 2.0

        # A cutoff can exclude the same edge or leave vertex 6 isolated.
        w[Edge(1, 6)] = 2.0
        @test minimum_weight_perfect_matching(g, w, 1.0).mate == match.mate
        @test_throws ArgumentError minimum_weight_perfect_matching(g, w, 0.9)
        @test_throws ArgumentError minimum_weight_perfect_matching(g, w, -1.0)
    end

    @testset "minimum_weight_perfect_matching: binary weights" begin
        w = Dict(Edge(i, j) => 1.0 for (i, j) in [(1, 2), (3, 4), (3, 9), (5, 6), (7, 8), (11, 12)])
        for (i, j) in [(1, 3), (2, 5), (4, 9), (6, 11), (7, 9), (7, 10), (8, 10), (9, 10)]
            w[Edge(i, j)] = 0.0
        end
        g = Graph(collect(keys(w)))

        # Both perfect matchings share four unit edges. Matching 7 with 9
        # and 8 with 10 costs zero for the remaining vertices.
        @test minimum_weight_perfect_matching(g, w).weight == 4.0
    end

    @testset "minimum_weight_perfect_matching: no Int32 overflow with float weights" begin
        # This objective on the doubled graph triggered overflow with tmaxscale = 10.
        grad = [
            -0.81586526870523812, 0.59868243871824234, -2.1064414364373079, -140.47263518106593,
            13.847646337584592, -7.288208313285395, 6.5515409124104735, 5.7996105505571904,
            0.0007487503007723717, -149.0390666228468, 5.284543680936622, -12.05918420184662,
            -13.327728001141622, 0.81173045870491478, -136.82154174036805, 14.775898588674863,
            1.2042912972901831, -1.1924123360013255, -140.55128885668273, 13.780365435408385,
            -6.6242613848257861, -4.8471616188244298, -134.66177006775433, -144.92326444235005,
            -142.26613841802828, 2.8422496065900305, 9.0107773912752691, -4.1624910284026555,
        ]
        # maximum weight matching of K_8 as a perfect matching of two copies of K_8,
        # each vertex i linked to its copy i + 8 with weight 0
        n = 8
        k8 = complete_graph(n)
        g = Graph(2n)
        w = Dict{Edge{Int},Float64}()
        for (i, e) in enumerate(edges(k8))
            add_edge!(g, src(e), dst(e))
            add_edge!(g, src(e) + n, dst(e) + n)
            w[Edge(src(e), dst(e))] = grad[i]
            w[Edge(src(e) + n, dst(e) + n)] = grad[i]
        end
        for i = 1:n
            add_edge!(g, i, i + n)
            w[Edge(i, i + n)] = 0.0
        end
        match = minimum_weight_perfect_matching(g, w)
        @test match.weight ≈ 2 * -161.17443655495663
        @test all(match.mate[match.mate[i]] == i for i = 1:2n)
    end
end
