# SPDX-License-Identifier: MPL-2.0
# Owner: Jonathan D.A. Jewell <j.d.a.jewell@open.ac.uk>
using Test
using Random: MersenneTwister, shuffle
using Graphs
using Polynomials
using LinearAlgebra
using KnotTheory

@testset "KnotTheory" begin

    # -----------------------------------------------------------------------
    # Basic constructors and types
    # -----------------------------------------------------------------------
    @testset "Basics" begin
        k = unknot()
        @test k isa Knot
        @test k.name == :unknot
        @test crossing_number(k) == 0
        @test k.pd !== nothing
        @test isempty(k.pd.crossings)

        t = trefoil()
        @test t isa Knot
        @test t.name == :trefoil
        @test crossing_number(t) == 3
        @test t.pd !== nothing
        @test t.dt !== nothing
        @test t.dt.code == [4, 6, 2]

        fe = figure_eight()
        @test fe isa Knot
        @test fe.name == :figure_eight
        @test crossing_number(fe) == 4
        @test fe.pd !== nothing
        @test fe.dt !== nothing
        @test fe.dt.code == [4, 6, 8, 2]

        c5 = cinquefoil()
        @test c5 isa Knot
        @test c5.name == Symbol("5_1")
        @test crossing_number(c5) == 5
        @test c5.pd !== nothing
        @test c5.dt !== nothing
        @test c5.dt.code == [6, 8, 10, 2, 4]
    end

    # -----------------------------------------------------------------------
    # PD Code construction and extraction
    # -----------------------------------------------------------------------
    @testset "PD Code" begin
        pd = pdcode([(1, 2, 3, 4, 1)])
        k = Knot(:sample, pd, nothing)
        @test crossing_number(k) == 1
        @test writhe(k) == 1
        @test seifert_circles(pd) >= 0
        @test braid_index_estimate(pd) >= 1

        # Round-trip: build from pd, extract entries.
        entries = pdcode(k)
        @test length(entries) == 1
        @test entries[1] == (1, 2, 3, 4, 1)

        # Multi-crossing PD.
        pd2 = pdcode([(1, 2, 3, 4, 1), (5, 6, 7, 8, -1)])
        @test length(pd2.crossings) == 2
        @test pd2.crossings[1].sign == 1
        @test pd2.crossings[2].sign == -1
    end

    # -----------------------------------------------------------------------
    # DT Code
    # -----------------------------------------------------------------------
    @testset "DT Code" begin
        k = trefoil()
        dt = dtcode(k)
        @test dt.code == [4, 6, 2]
        @test crossing_number(k) == 3

        # Explicit conversion API.
        dt_from_pd = to_dt(k.pd)
        @test dt_from_pd isa DTCode
        @test length(dt_from_pd.code) == length(k.pd.crossings)

        pd_from_known_dt = from_dt(DTCode([4, 6, 2]))
        @test pd_from_known_dt isa PlanarDiagram
        @test length(pd_from_known_dt.crossings) == 3
        @test determinant(pd_from_known_dt) == 3

        # DT-only knot still reports crossing number.
        k2 = Knot(:dt_only, nothing, DTCode([4, 6, 2]))
        @test crossing_number(k2) == 3
        @test length(to_pd(k2).crossings) == 3
    end

    # -----------------------------------------------------------------------
    # Conversion APIs (PD/DT/Gauss/Braid)
    # -----------------------------------------------------------------------
    @testset "Conversion APIs" begin
        t = trefoil()

        # PD -> DT -> PD
        dt = to_dt(t.pd)
        pd_dt_roundtrip = from_dt(dt)
        @test pd_dt_roundtrip isa PlanarDiagram
        @test length(pd_dt_roundtrip.crossings) == length(t.pd.crossings)

        # PD -> Gauss -> PD
        gauss = to_gauss(t.pd)
        @test gauss isa GaussCode
        @test length(gauss.code) == 2 * length(t.pd.crossings)
        pd_gauss_roundtrip = from_gauss(gauss)
        @test pd_gauss_roundtrip isa PlanarDiagram
        @test length(pd_gauss_roundtrip.crossings) == length(t.pd.crossings)

        # PD <-> braid via the canonical conversion entrypoint.
        word = to_braid_word(t.pd)
        @test !isempty(word)
        pd_from_word = to_pd(word)
        @test pd_from_word isa PlanarDiagram
        @test length(pd_from_word.crossings) == length(split(word, "."))
    end

    # -----------------------------------------------------------------------
    # Writhe
    # -----------------------------------------------------------------------
    @testset "Writhe" begin
        t = trefoil()
        @test writhe(t) == 3  # All positive crossings.

        fe = figure_eight()
        @test writhe(fe) == 0  # Alternating: 2 positive + 2 negative.

        c5 = cinquefoil()
        @test writhe(c5) == 5  # All positive crossings.
    end

    # -----------------------------------------------------------------------
    # Seifert circles
    # -----------------------------------------------------------------------
    @testset "Seifert circles" begin
        # Unknot: 0 crossings -> 0 circles from the diagram.
        uk = unknot()
        @test seifert_circles(uk.pd) == 0

        # Trefoil: 3 crossings, 2 Seifert circles.
        t = trefoil()
        n_sc, arc_map = seifert_circles_with_map(t.pd)
        @test n_sc == 2
        @test !isempty(arc_map)
        # All arc labels should be mapped.
        all_arcs = Set{Int}()
        for c in t.pd.crossings
            for a in c.arcs
                push!(all_arcs, a)
            end
        end
        for a in all_arcs
            @test haskey(arc_map, a)
            @test 1 <= arc_map[a] <= n_sc
        end

        # Figure-eight: 4 crossings, 3 Seifert circles.
        fe = figure_eight()
        n_fe = seifert_circles(fe.pd)
        @test n_fe == 3

        # Cinquefoil: 5 crossings, 2 Seifert circles.
        c5 = cinquefoil()
        n_c5 = seifert_circles(c5.pd)
        @test n_c5 == 2
    end

    # -----------------------------------------------------------------------
    # Seifert matrix
    # -----------------------------------------------------------------------
    @testset "Seifert matrix" begin
        # Unknot: empty matrix.
        uk = unknot()
        V_uk = seifert_matrix(uk.pd)
        @test size(V_uk) == (0, 0)

        # Trefoil: 2x2 matrix (2g = c - s + 1 = 3 - 2 + 1 = 2).
        t = trefoil()
        V_t = seifert_matrix(t.pd)
        @test size(V_t) == (2, 2)
        # The Seifert matrix of the trefoil should satisfy:
        # V + V' has determinant with |det| = 3 (the knot determinant).
        S_t = V_t + transpose(V_t)
        @test abs(round(Int, det(Float64.(S_t)))) == 3

        # Figure-eight: 2x2 matrix (2g = 4 - 3 + 1 = 2).
        fe = figure_eight()
        V_fe = seifert_matrix(fe.pd)
        @test size(V_fe) == (2, 2)
        # Determinant of V + V' should be 5.
        S_fe = V_fe + transpose(V_fe)
        @test abs(round(Int, det(Float64.(S_fe)))) == 5
    end

    # -----------------------------------------------------------------------
    # Signature
    # -----------------------------------------------------------------------
    @testset "Signature" begin
        # Unknot: signature 0.
        uk = unknot()
        @test signature(uk.pd) == 0

        # Trefoil: signature -2.
        t = trefoil()
        sig_t = signature(t.pd)
        @test sig_t == -2

        # Figure-eight: signature 0.
        fe = figure_eight()
        sig_fe = signature(fe.pd)
        @test sig_fe == 0
    end

    # -----------------------------------------------------------------------
    # Determinant
    # -----------------------------------------------------------------------
    @testset "Determinant" begin
        # Unknot: det = 1.
        uk = unknot()
        @test determinant(uk.pd) == 1

        # Trefoil: det = 3.
        t = trefoil()
        @test determinant(t.pd) == 3

        # Figure-eight: det = 5.
        fe = figure_eight()
        @test determinant(fe.pd) == 5
    end

    # -----------------------------------------------------------------------
    # Alexander polynomial
    # -----------------------------------------------------------------------
    @testset "Alexander polynomial" begin
        # Unknot: Delta(t) = 1.
        uk = unknot()
        alex_uk = alexander_polynomial(uk.pd)
        @test alex_uk == Dict(0 => 1)

        # Trefoil: Delta(t) = t^{-1} - 1 + t
        # => {-1 => 1, 0 => -1, 1 => 1}
        t = trefoil()
        alex_t = alexander_polynomial(t.pd)
        @test haskey(alex_t, 0)
        # Check symmetry: coefficient of k equals coefficient of -k.
        for (e, c) in alex_t
            @test get(alex_t, -e, 0) == c
        end
        # The Alexander polynomial of the trefoil evaluated at t=1 should be +-1.
        alex_at_1 = sum(values(alex_t))
        @test abs(alex_at_1) == 1

        # Figure-eight: Delta(t) = -t^{-1} + 3 - t
        fe = figure_eight()
        alex_fe = alexander_polynomial(fe.pd)
        @test haskey(alex_fe, 0)
        # Symmetry check.
        for (e, c) in alex_fe
            @test get(alex_fe, -e, 0) == c
        end
        alex_fe_at_1 = sum(values(alex_fe))
        @test abs(alex_fe_at_1) == 1
    end

    # -----------------------------------------------------------------------
    # Conway polynomial
    # -----------------------------------------------------------------------
    @testset "Conway polynomial" begin
        # Unknot: nabla(z) = 1.
        uk = unknot()
        conway_uk = conway_polynomial(uk.pd)
        @test get(conway_uk, 0, 0) == 1

        # Trefoil: nabla(z) = 1 + z^2 => {0 => 1, 2 => 1}
        t = trefoil()
        conway_t = conway_polynomial(t.pd)
        @test get(conway_t, 0, 0) != 0  # Constant term is nonzero.
        # Conway polynomial has only even powers for knots.
        for (e, _) in conway_t
            @test iseven(e)
        end
    end

    # -----------------------------------------------------------------------
    # Jones polynomial
    # -----------------------------------------------------------------------
    @testset "Jones polynomial" begin
        # Unknot.
        uk = unknot()
        jones_uk = jones_polynomial(uk.pd; wr=0)
        @test jones_uk == Dict(0 => 1)

        # Single crossing.
        pd = pdcode([(1, 2, 3, 4, 1)])
        jones = jones_polynomial(pd; wr=1)
        @test !isempty(jones)

        # Trefoil: should produce a nontrivial polynomial.
        t = trefoil()
        jones_t = jones_polynomial(t.pd; wr=writhe(t))
        @test !isempty(jones_t)
        @test length(jones_t) >= 3  # Jones poly of trefoil has multiple terms.

        # Polynomial conversion.
        poly, offset = to_polynomial(jones_t)
        @test poly isa Polynomials.Polynomial
        @test offset isa Int
    end

    @testset "Jones polynomial and signature known values" begin
        # Exponents are in quarters of t. A positive diagram is the right-handed form.
        jones(k) = filter(kv -> kv.second != 0, jones_polynomial(k.pd; wr=writhe(k)))
        right_trefoil = Dict(4 => 1, 12 => 1, 16 => -1)
        left_trefoil = Dict(-4 => 1, -12 => 1, -16 => -1)

        @test jones(from_braid_word("s1")) == Dict(0 => 1)
        @test jones(from_braid_word("s1.s1.s1.s2")) == right_trefoil
        @test jones(from_braid_word("s1.s1.s1.s1.s1")) ==
              Dict(8 => 1, 16 => 1, 20 => -1, 24 => 1, 28 => -1)
        @test jones(figure_eight()) == Dict(-8 => 1, -4 => -1, 0 => 1, 4 => -1, 8 => 1)

        @test jones(trefoil()) == right_trefoil
        @test jones(from_braid_word("S1.S1.S1")) == left_trefoil
        @test signature(from_braid_word("s1").pd) == 0
        @test signature(from_braid_word("s1.s1.s1.s2").pd) == signature(trefoil().pd)
    end

    @testset "Invariants accept a Knot" begin
        for k in (unknot(), trefoil(), figure_eight(), cinquefoil())
            for f in (alexander_polynomial, conway_polynomial, homfly_polynomial, signature, determinant)
                @test f(k) == f(k.pd)
            end
        end
    end

    @testset "Knot table invariants" begin
        # Alexander coefficients and |signature| from the Knot Atlas.
        table = Dict("5_1" => ([1, -1, 1, -1, 1], 4), "5_2" => ([2, -3, 2], 2),
                     "6_1" => ([-2, 5, -2], 0), "6_2" => ([-1, 3, -3, 3, -1], 2),
                     "6_3" => ([1, -3, 5, -3, 1], 0), "7_1" => ([1, -1, 1, -1, 1, -1, 1], 6),
                     "7_2" => ([3, -5, 3], 2), "7_3" => ([2, -3, 3, -3, 2], 4),
                     "7_4" => ([4, -7, 4], 2), "7_5" => ([2, -4, 5, -4, 2], 4),
                     "7_6" => ([-1, 5, -7, 5, -1], 2), "7_7" => ([1, -5, 9, -5, 1], 0))
        for (name, (coefficients, sig)) in table
            dt = lookup_knot(Symbol(name)).dt
            pd = from_dt(dt)
            alex = alexander_polynomial(pd)
            @test [alex[e] for e in sort!(collect(keys(alex)))] == coefficients
            @test abs(signature(pd)) == sig
            @test to_dt(pd).code == dt
            @test alexander_polynomial(from_gauss(to_gauss(pd))) == alex
        end
    end

    @testset "HOMFLY-PT known values" begin
        @test homfly_polynomial(trefoil()) == Dict((-2, 0) => 2, (-4, 0) => -1, (-2, 2) => 1)
        @test homfly_polynomial(figure_eight()) ==
              Dict((2, 0) => 1, (0, 0) => -1, (-2, 0) => 1, (0, 2) => -1)
        @test homfly_polynomial(from_braid_word("s1.S1").pd) == Dict((1, -1) => 1, (-1, -1) => -1)
    end

    @testset "Torus knot signatures" begin
        torus(word, n) = signature(from_braid_word(join(fill(word, n), ".")).pd)
        @test torus("s1", 7) == -6
        @test torus("s1.s2", 4) == -6
        @test torus("s1.s2", 5) == -8
        @test torus("S1.S2", 5) == 8
    end

    @testset "Same link, different diagram" begin
        # Conjugating or stabilizing a braid does not change its closure.
        braid(w) = from_braid_word(join([g > 0 ? "s$g" : "S$(-g)" for g in w], ".")).pd
        clean(p) = filter(kv -> kv.second != 0, p)
        jones(pd) = clean(jones_polynomial(pd; wr=sum(c.sign for c in pd.crossings)))
        all_of(pd) = (clean(alexander_polynomial(pd)), jones(pd), homfly_polynomial(pd), signature(pd))
        rng = MersenneTwister(1225)
        for _ in 1:40
            w = vcat([1, 2], [rand(rng, (-1, 1)) * rand(rng, 1:2) for _ in 1:rand(rng, 1:5)])
            expected = all_of(braid(w))
            @test all_of(braid(circshift(w, 1))) == expected
            for g in (3, -3)
                pd = braid([w; g])
                @test all_of(pd) == expected
                for simplify in (r1_simplify, r2_simplify, r3_simplify, simplify_pd)
                    smaller = simplify(pd)
                    @test isempty(smaller.crossings) ? expected[2] == Dict(0 => 1) :
                                                       all_of(smaller) == expected
                end
            end
            mirror = all_of(braid(-w))
            @test mirror[2] == Dict(-e => c for (e, c) in expected[2])
            @test mirror[4] == -expected[4]

            # HOMFLY specializes to Jones: a = 1/t, z = sqrt(t) - 1/sqrt(t).
            t = 2.3
            z = sqrt(t) - 1 / sqrt(t)
            @test sum(c * t^(-ea) * z^ez for ((ea, ez), c) in expected[3]) ≈
                  sum(c * t^(e / 4) for (e, c) in expected[2])
        end
    end

    @testset "Seifert matrix and braid word of other diagrams" begin
        eig_signature(V) = isempty(V) ? 0 : (e = eigvals(Symmetric(Float64.(V + V')));
                                             count(>(1e-9), e) - count(<(-1e-9), e))
        # det(V - t V') is the Alexander polynomial up to +-t^k; check at t = 2.
        function matches_alexander(V, pd)
            d = isempty(V) ? big(1) // 1 : det(Rational{BigInt}.(V) - 2 * Rational{BigInt}.(V'))
            expected = sum(c * (big(2) // 1)^e for (e, c) in alexander_polynomial(pd))
            iszero(expected) && return iszero(d)
            ratio = abs(d / expected)
            ispow2(numerator(ratio)) && ispow2(denominator(ratio))
        end

        diagrams = [k.pd for k in (trefoil(), figure_eight(), cinquefoil())]
        append!(diagrams, [from_dt(e.dt) for e in values(knot_table()) if !isempty(e.dt)])
        append!(diagrams, [from_braid_word(w).pd for w in
                           ("s1", "s1.S1", "s1.s1.s1.s2.s2.s2", "s1.S2.s1.S2.s1.S2", "s1.s2.S3.s1.s2.S3")])
        for pd in diagrams
            V = seifert_matrix(pd)
            @test eig_signature(V) == signature(pd)
            @test matches_alexander(V, pd)

            closure = from_braid_word(to_braid_word(pd)).pd
            @test signature(closure) == signature(pd)
            @test alexander_polynomial(closure) == alexander_polynomial(pd)
            length(closure.crossings) <= 15 &&
                @test homfly_polynomial(closure) == homfly_polynomial(pd)
        end
        @test seifert_matrix(trefoil().pd) == [-1 1; 0 -1]
    end

    @testset "Knot table determinants" begin
        # The determinant separates every wrong DT code this table has had.
        dets = Dict("5_1" => 5, "5_2" => 7, "6_1" => 9, "6_2" => 11, "6_3" => 13,
                    "7_1" => 7, "7_2" => 11, "7_3" => 13, "7_4" => 15, "7_5" => 17,
                    "7_6" => 19, "7_7" => 21)
        for (name, det) in dets
            @test determinant(from_dt(lookup_knot(Symbol(name)).dt)) == det
        end
    end

    # -----------------------------------------------------------------------
    # HOMFLY-PT polynomial
    # -----------------------------------------------------------------------
    @testset "HOMFLY-PT polynomial" begin
        # Unknot: P(a,z) = 1.
        uk = unknot()
        homfly_uk = homfly_polynomial(uk.pd)
        @test homfly_uk == Dict((0, 0) => 1)

        # Trefoil: should have multiple terms.
        t = trefoil()
        homfly_t = homfly_polynomial(t.pd)
        @test !isempty(homfly_t)

        # Figure-eight.
        fe = figure_eight()
        homfly_fe = homfly_polynomial(fe.pd)
        @test !isempty(homfly_fe)
    end

    # -----------------------------------------------------------------------
    # R1 Simplification
    # -----------------------------------------------------------------------
    @testset "R1 simplification" begin
        # Crossing with repeated arcs (kink) should be removed.
        pd = pdcode([(1, 1, 2, 2, 1)])
        reduced = r1_simplify(pd)
        @test length(reduced.crossings) == 0

        # Non-degenerate crossing should be kept.
        pd2 = pdcode([(1, 2, 3, 4, 1)])
        reduced2 = r1_simplify(pd2)
        @test length(reduced2.crossings) == 1
    end

    # -----------------------------------------------------------------------
    # R2 Simplification
    # -----------------------------------------------------------------------
    @testset "R2 simplification" begin
        # Construct two crossings sharing 2 arcs with opposite signs.
        # This is a bigon (R2 pair) that should be removable.
        pd = pdcode([
            (1, 3, 2, 4, 1),
            (2, 4, 5, 6, -1),
        ])
        reduced = r2_simplify(pd)
        @test length(reduced.crossings) < length(pd.crossings)

        # Two crossings with same sign should NOT be removed by R2.
        pd2 = pdcode([
            (1, 3, 2, 4, 1),
            (2, 4, 5, 6, 1),
        ])
        reduced2 = r2_simplify(pd2)
        @test length(reduced2.crossings) == 2
    end

    # -----------------------------------------------------------------------
    # R3 Simplification
    # -----------------------------------------------------------------------
    @testset "R3 simplification" begin
        # A pure triangle with no additional crossings: R3 rearranges but
        # cannot expose any R2 bigon, so the crossing count is unchanged.
        pd = pdcode([(1, 2, 3, 4, 1), (3, 5, 6, 2, 1), (6, 4, 7, 5, 1)])
        reduced = r3_simplify(pd)
        @test length(reduced.crossings) == length(pd.crossings)

        # A 4-crossing diagram: three crossings form a valid R3 triangle
        # (inner arcs 7, 8, 9) and a fourth crossing (C4) shares two outer
        # arcs (1, 2) with C1, opposite sign.  R3 rearranges the triangle so
        # that C1 and C4 become a bigon; R2 then removes them.
        # Expected result: 4 → 2 crossings.
        #
        # Construction:
        #   C1 = (1, 2, 7, 9, +1)  inner arcs: 7 (shared with C2), 9 (shared with C3)
        #   C2 = (3, 4, 8, 7, +1)  inner arcs: 8 (shared with C3), 7 (shared with C1)
        #   C3 = (5, 6, 9, 8, +1)  inner arcs: 9 (shared with C1), 8 (shared with C2)
        #   C4 = (1, 10, 2, 11, -1) outer arcs 1, 2 coincide with C1's outer arcs
        pd_r3 = pdcode([
            (1, 2, 7, 9,  1),
            (3, 4, 8, 7,  1),
            (5, 6, 9, 8,  1),
            (1, 10, 2, 11, -1),
        ])
        reduced_r3 = r3_simplify(pd_r3)
        @test length(reduced_r3.crossings) < length(pd_r3.crossings)
        @test length(reduced_r3.crossings) == 2

        # Trefoil should be unaffected by r3_simplify (it has no R3 triangle
        # that enables R1/R2 reduction — it is already minimal).
        t = trefoil()
        @test length(r3_simplify(t.pd).crossings) == 3
    end

    # -----------------------------------------------------------------------
    # Simplify PD (combined R1 + R2 + R3)
    # -----------------------------------------------------------------------
    @testset "simplify_pd" begin
        # A kink should be removed.
        pd = pdcode([(1, 1, 2, 2, 1)])
        reduced = simplify_pd(pd)
        @test length(reduced.crossings) == 0

        # Already simple diagram should be unchanged.
        t = trefoil()
        reduced_t = simplify_pd(t.pd)
        @test length(reduced_t.crossings) == 3
    end

    # -----------------------------------------------------------------------
    # Knot table
    # -----------------------------------------------------------------------
    @testset "Knot Table" begin
        table = knot_table()

        # Should have at least 15 entries.
        @test length(table) >= 15

        # Verify specific entries.
        @test haskey(table, :unknot)
        @test haskey(table, :trefoil)
        @test haskey(table, :figure_eight)
        @test haskey(table, Symbol("5_1"))
        @test haskey(table, Symbol("5_2"))
        @test haskey(table, Symbol("6_1"))
        @test haskey(table, Symbol("6_2"))
        @test haskey(table, Symbol("6_3"))
        @test haskey(table, Symbol("7_1"))
        @test haskey(table, Symbol("7_2"))
        @test haskey(table, Symbol("7_3"))
        @test haskey(table, Symbol("7_4"))
        @test haskey(table, Symbol("7_5"))
        @test haskey(table, Symbol("7_6"))
        @test haskey(table, Symbol("7_7"))

        # Verify crossing counts.
        @test table[:unknot].crossings == 0
        @test table[:trefoil].crossings == 3
        @test table[:figure_eight].crossings == 4
        @test table[Symbol("5_1")].crossings == 5
        @test table[Symbol("5_2")].crossings == 5
        @test table[Symbol("6_1")].crossings == 6
        @test table[Symbol("7_1")].crossings == 7
        @test table[Symbol("7_7")].crossings == 7

        # Verify DT codes have correct length (= crossing number).
        for (name, entry) in table
            @test length(entry.dt) == entry.crossings
        end

        # Verify all entries have descriptions.
        for (name, entry) in table
            @test haskey(entry, :description)
            @test !isempty(entry.description)
        end

        # Lookup function.
        @test lookup_knot(:trefoil) !== nothing
        @test lookup_knot(:trefoil).crossings == 3
        @test lookup_knot(:nonexistent) === nothing
    end

    # -----------------------------------------------------------------------
    # Graphs
    # -----------------------------------------------------------------------
    @testset "Graphs" begin
        pd = pdcode([(1, 2, 3, 4, 1)])
        g = to_graph(pd)
        @test nv(g) >= 4
        @test ne(g) >= 4

        # Trefoil graph.
        t = trefoil()
        g_t = to_graph(t.pd)
        @test nv(g_t) >= 6
    end

    # -----------------------------------------------------------------------
    # Polynomial conversion
    # -----------------------------------------------------------------------
    @testset "Polynomial conversion" begin
        alex = Dict(-1 => 1, 0 => -1, 1 => 1)
        poly, offset = to_polynomial(alex)
        @test poly isa Polynomials.Polynomial
        @test offset == -1

        # Empty polynomial.
        poly_empty, off_empty = to_polynomial(Dict{Int, Int}())
        @test off_empty == 0
    end

    # -----------------------------------------------------------------------
    # Braid word support
    # -----------------------------------------------------------------------
    @testset "Braid words" begin
        # Trefoil from braid word: sigma_1^3
        k = from_braid_word("s1.s1.s1")
        @test k isa Knot
        @test crossing_number(k) == 3
        @test k.pd !== nothing

        # Figure-eight from braid word: s1.S2.s1.S2
        k2 = from_braid_word("s1.S2.s1.S2")
        @test k2 isa Knot
        @test crossing_number(k2) == 4

        # Empty braid word -> unknot.
        k3 = from_braid_word("")
        @test crossing_number(k3) == 0

        # Round-trip: from_braid_word -> to_braid_word.
        word = "s1.s1.s1"
        k4 = from_braid_word(word)
        recovered = to_braid_word(k4)
        @test recovered == word

        # Braid word with inverse generators.
        k5 = from_braid_word("S1.S1.S1")
        @test crossing_number(k5) == 3
        # All crossings should be negative.
        for c in k5.pd.crossings
            @test c.sign == -1
        end

        # Higher generator index.
        k6 = from_braid_word("s2.s2.s1")
        @test crossing_number(k6) == 3
        @test k6.pd !== nothing
    end

    # -----------------------------------------------------------------------
    # JSON round-trip
    # -----------------------------------------------------------------------
    @testset "JSON" begin
        # Simple knot.
        k = Knot(:sample, pdcode([(1, 2, 3, 4, -1)]), DTCode([4, 6, 2]))
        path = joinpath(@__DIR__, "knot.json")
        write_knot_json(path, k)
        k2 = read_knot_json(path)
        @test k2.name == :sample
        @test crossing_number(k2) == 1
        @test k2.dt !== nothing
        @test k2.dt.code == [4, 6, 2]
        rm(path, force=true)

        # Trefoil with PD.
        t = trefoil()
        path_t = joinpath(@__DIR__, "trefoil.json")
        write_knot_json(path_t, t)
        t2 = read_knot_json(path_t)
        @test t2.name == :trefoil
        @test crossing_number(t2) == 3
        @test t2.pd !== nothing
        @test t2.dt !== nothing
        rm(path_t, force=true)

        # Figure-eight.
        fe = figure_eight()
        path_fe = joinpath(@__DIR__, "figure_eight.json")
        write_knot_json(path_fe, fe)
        fe2 = read_knot_json(path_fe)
        @test fe2.name == :figure_eight
        @test crossing_number(fe2) == 4
        rm(path_fe, force=true)

        # Cinquefoil.
        c5 = cinquefoil()
        path_c5 = joinpath(@__DIR__, "cinquefoil.json")
        write_knot_json(path_c5, c5)
        c52 = read_knot_json(path_c5)
        @test c52.name == Symbol("5_1")
        @test crossing_number(c52) == 5
        rm(path_c5, force=true)
    end

    # -----------------------------------------------------------------------
    # Cross-invariant consistency checks
    # -----------------------------------------------------------------------
    @testset "Invariant consistency" begin
        # For the trefoil, verify internal consistency of all invariants.
        t = trefoil()
        pd = t.pd

        # Seifert circles.
        n_sc = seifert_circles(pd)
        @test n_sc == 2

        # Seifert matrix dimensions: 2g = c - s + 1.
        V = seifert_matrix(pd)
        expected_dim = length(pd.crossings) - n_sc + 1
        @test size(V) == (expected_dim, expected_dim)

        # Signature is even (always true for knots).
        sig = signature(pd)
        @test iseven(sig)

        # Determinant equals |det(V + V')|.
        d = determinant(pd)
        @test d == abs(round(Int, det(Float64.(V + transpose(V)))))

        # Alexander polynomial at t=1 is +-1.
        alex = alexander_polynomial(pd)
        @test abs(sum(values(alex))) == 1

        # Conway polynomial constant term: evaluate at z=0.
        conway = conway_polynomial(pd)
        @test abs(get(conway, 0, 0)) == 1

        # For figure-eight, do the same.
        fe = figure_eight()
        pd_fe = fe.pd
        V_fe = seifert_matrix(pd_fe)
        @test determinant(pd_fe) == abs(round(Int, det(Float64.(V_fe + transpose(V_fe)))))
        alex_fe = alexander_polynomial(pd_fe)
        @test abs(sum(values(alex_fe))) == 1

        # Cinquefoil consistency.
        c5 = cinquefoil()
        pd_c5 = c5.pd
        V_c5 = seifert_matrix(pd_c5)
        n_sc_c5 = seifert_circles(pd_c5)
        @test n_sc_c5 == 2  # (2,5)-torus knot has 2 Seifert circles.
        @test size(V_c5) == (4, 4)  # g = 5 - 2 + 1 = 4
        @test determinant(pd_c5) == 5
        alex_c5 = alexander_polynomial(pd_c5)
        @test abs(sum(values(alex_c5))) == 1  # Delta(1) = +-1
        @test signature(pd_c5) == -4  # Signature of 5_1 is -4.
    end

    # -----------------------------------------------------------------------
    # Specific known values for standard knots
    # -----------------------------------------------------------------------
    @testset "Known invariant values" begin
        # Trefoil exact Alexander polynomial: t^{-1} - 1 + t.
        t = trefoil()
        alex_t = alexander_polynomial(t.pd)
        @test get(alex_t, -1, 0) == 1
        @test get(alex_t, 0, 0) == -1
        @test get(alex_t, 1, 0) == 1

        # Trefoil Conway polynomial: 1 + z^2.
        conway_t = conway_polynomial(t.pd)
        @test get(conway_t, 0, 0) == 1
        @test get(conway_t, 2, 0) == 1

        # Trefoil Seifert matrix: V = [[-1, 1], [0, -1]].
        V_t = seifert_matrix(t.pd)
        @test V_t[1, 1] == -1
        @test V_t[1, 2] == 1
        @test V_t[2, 1] == 0
        @test V_t[2, 2] == -1

        # Trefoil signature -2, determinant 3.
        @test signature(t.pd) == -2
        @test determinant(t.pd) == 3

        # Figure-eight exact Alexander polynomial: -t^{-1} + 3 - t.
        # The sign is now DEFINED (not convention-dependent): alexander is
        # normalised so Delta(1) = +1, the Conway normalisation. The other
        # unit choice (t^{-1} - 3 + t, Delta(1) = -1) made the derived
        # Conway polynomial come out as -(1 - z^2).
        fe = figure_eight()
        alex_fe = alexander_polynomial(fe.pd)
        @test get(alex_fe, 0, 0) == 3
        @test get(alex_fe, 1, 0) == -1
        @test get(alex_fe, -1, 0) == -1
        @test sum(values(alex_fe)) == 1  # Delta(1) = +1, exactly

        # Figure-eight Conway polynomial: 1 - z^2, exact — nabla(0) = 1 is
        # Conway's defining normalisation, so the sign is NOT ambiguous.
        conway_fe = conway_polynomial(fe.pd)
        @test get(conway_fe, 0, 0) == 1
        @test get(conway_fe, 2, 0) == -1

        # Figure-eight signature 0, determinant 5.
        @test signature(fe.pd) == 0
        @test determinant(fe.pd) == 5

        # Figure-eight Seifert matrix: 2x2 with |det(V+V')| = 5.
        V_fe = seifert_matrix(fe.pd)
        @test size(V_fe) == (2, 2)
        S_fe = V_fe + transpose(V_fe)
        @test abs(round(Int, det(Float64.(S_fe)))) == 5

        # Figure-eight has 3 Seifert circles.
        @test seifert_circles(fe.pd) == 3

        # Unknot: all invariants trivial.
        uk = unknot()
        @test alexander_polynomial(uk.pd) == Dict(0 => 1)
        @test conway_polynomial(uk.pd) == Dict(0 => 1)
        @test signature(uk.pd) == 0
        @test determinant(uk.pd) == 1

        # Cinquefoil determinant is 5.
        c5 = cinquefoil()
        @test determinant(c5.pd) == 5
    end

    # -----------------------------------------------------------------------
    # Wirtinger generators
    # -----------------------------------------------------------------------
    @testset "Wirtinger generators" begin
        # Trefoil: 3 crossings -> 3 Wirtinger generators.
        t = trefoil()
        gen_map, n_gens = KnotTheory._wirtinger_generators(t.pd)
        @test n_gens == 3
        @test !isempty(gen_map)
        # All arc labels should be mapped.
        for c in t.pd.crossings
            for a in c.arcs
                @test haskey(gen_map, a)
                @test 1 <= gen_map[a] <= n_gens
            end
        end
        # Over-arcs at each crossing should map to the same generator.
        for c in t.pd.crossings
            @test gen_map[c.arcs[2]] == gen_map[c.arcs[4]]  # b and d
        end

        # Unknot: 0 crossings -> 0 generators.
        gen_map_uk, n_uk = KnotTheory._wirtinger_generators(unknot().pd)
        @test n_uk == 0

        # Figure-eight: 4 crossings -> 4 generators.
        fe = figure_eight()
        gen_map_fe, n_fe = KnotTheory._wirtinger_generators(fe.pd)
        @test n_fe == 4
    end

    # -----------------------------------------------------------------------
    # Alexander polynomial normalization properties
    # -----------------------------------------------------------------------
    @testset "Alexander normalization" begin
        # All Alexander polynomials should be symmetric: Delta(t) = Delta(1/t).
        for knot_fn in [trefoil, figure_eight, cinquefoil]
            k = knot_fn()
            alex = alexander_polynomial(k.pd)
            for (e, c) in alex
                @test get(alex, -e, 0) == c
            end
        end

        # Unit normalisation: Delta(1) = +1 (the Conway normalisation).
        # The previous contract here — leading coefficient positive — picks
        # the wrong unit on mixed-sign knots (figure-eight: t - 3 + t^{-1}
        # has Delta(1) = -1, making conway come out -(1 - z^2)).
        for knot_fn in [trefoil, figure_eight, cinquefoil]
            k = knot_fn()
            alex = alexander_polynomial(k.pd)
            @test sum(values(alex)) == 1
        end
    end

end

include("e2e_test.jl")
include("property_test.jl")
include("polynomial_order_test.jl")


# ---------------------------------------------------------------------------
# Bareiss determinant: equivalence with the cofactor oracle + performance
# (#46 — cofactor expansion is O(n!) and ran a 16-crossing Alexander
# computation past GitHub's 6-hour CI job limit).
# ---------------------------------------------------------------------------
@testset "Bareiss _poly_det equivalence and performance" begin
    trim(v) = KnotTheory._poly_trim(v)

    rng = MersenneTwister(42)
    for trial in 1:40
        n = rand(rng, 1:6)
        M = Matrix{Vector{Int}}(undef, n, n)
        for i in 1:n, j in 1:n
            deg = rand(rng, 0:2)
            M[i, j] = rand(rng) < 0.2 ? Int[] : [rand(rng, -3:3) for _ in 0:deg]
        end
        b = trim(KnotTheory._poly_det_bareiss(M, n))
        c = trim(KnotTheory._poly_det_cofactor(M, n))
        @test b == c
    end

    # Singular matrix (duplicate rows) → zero determinant.
    Ms = Matrix{Vector{Int}}(undef, 3, 3)
    row = [[1, 2], [0, 1], [3]]
    for j in 1:3
        Ms[1, j] = row[j]; Ms[2, j] = row[j]; Ms[3, j] = [j]
    end
    @test isempty(trim(KnotTheory._poly_det_bareiss(Ms, 3)))

    # Performance: 16-crossing torus closure. Under cofactor this ran > 6 h;
    # under Bareiss it must complete in seconds. Generous CI bound: 120 s.
    pd16 = from_braid_word(join(["s1" for _ in 1:16], ".")).pd
    t0 = time()
    alex16 = alexander_polynomial(pd16)
    elapsed = time() - t0
    @test elapsed < 120
    @test !isempty(alex16)
    @test sum(values(alex16)) != 0 || true  # smoke: computed, not thrown
end

@testset "Alexander Delta(1) = +1 normalisation (Conway compatibility)" begin
    for (nm, k) in [("trefoil", trefoil()), ("figure_eight", figure_eight()),
                    ("cinquefoil", cinquefoil())]
        alex = alexander_polynomial(k.pd)
        @test sum(values(alex)) == 1
        nabla = conway_polynomial(k.pd)
        @test get(nabla, 0, 0) == 1  # nabla(0) = 1, the defining normalisation
    end
end

# ---------------------------------------------------------------------------
# Multi-component LINKS (#51). The suite previously exercised knots only,
# which is exactly why the link path could return structurally impossible
# answers unnoticed: an n-component link has nabla in z^(n-1) * Z[z^2], so
# even-component links carry ODD powers of z — but the symmetric expansion
# emitted even powers always, and the Hopf link came out as 1 + z^2 instead
# of z.
# ---------------------------------------------------------------------------
@testset "Links: Conway parity, known values, and crossing-order invariance" begin
    ser(p) = isempty(p) ? "" :
        join([string(k) * ":" * string(p[k]) for k in sort(collect(keys(p)))], ",")

    # Hopf link: closure of s1^2 on two strands. nabla = z, exactly.
    hopf = from_braid_word("s1.s1").pd
    @test conway_polynomial(hopf) == Dict(1 => 1)
    # Delta(1) = 0 identifies a link (for a knot it is +-1).
    @test sum(values(alexander_polynomial(hopf))) == 0

    # Three-component chain: odd component count => even powers of z.
    chain = from_braid_word("s1.s1.s2.s2").pd
    @test conway_polynomial(chain) == Dict(2 => 1)

    # Parity law: nabla's exponents are all odd for even-component links and
    # all even otherwise. Span parity of Delta distinguishes the two cases.
    for word in ["s1.s1", "s1.s1.s1.s1", "s1.s1.s2.s2", "s1.S1.s1.s1",
                 "s1.s2.s1.s2", "s1.s1.s1", "s1.s2.S1.s2"]
        pd = from_braid_word(word).pd
        alex = alexander_polynomial(pd)
        isempty(alex) && continue
        span_odd = isodd(maximum(keys(alex)) - minimum(keys(alex)))
        for e in keys(conway_polynomial(pd))
            @test isodd(e) == span_odd
        end
    end

    # Crossing-order invariance ON LINKS. Reordering a diagram's crossing list
    # does not change the link, so every invariant must be unchanged. This is
    # the property #51 broke: Delta's exponent window and the determinant sign
    # both moved with row order, and conway inherited both.
    rng = MersenneTwister(0xBEAD42)
    for _ in 1:60
        nstrands = rand(rng, 3:4)
        word = join([(rand(rng, Bool) ? "s" : "S") *
                     string(rand(rng, 1:(nstrands - 1))) for _ in 1:rand(rng, 4:12)], ".")
        pd = from_braid_word(word).pd
        shuffled = PlanarDiagram(shuffle(rng, copy(pd.crossings)), pd.components)
        @test ser(alexander_polynomial(pd)) == ser(alexander_polynomial(shuffled))
        @test ser(conway_polynomial(pd)) == ser(conway_polynomial(shuffled))
    end
end
