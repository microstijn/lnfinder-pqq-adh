#=
    Offline self-test for scripts/lineage_glmm.jl -- the Mantel-Haenszel ladder, the per-phylum
    heterogeneity and the bookkeeping around the decomposed GLMM. No MixedModels and no
    Distributions: the script keeps both behind its PROGRAM_FILE guards and every function
    tested here takes its quantiles as arguments, so the suite runs in the package
    environment. The fits themselves are not run here; a fitter is passed in, and the tests
    that need one pass a stand-in.

    THE FIXTURE IS ABSTRACT. dat/fixtures/glmm/ is a data root of 262 pool taxa, 256 of them
    usable, in six phyla named phy-a to phy-e and arc-a. The ranks below the phylum are named
    c1, o1, f1 and g1 under every parent, so only the full path label tells two genera apart.
    Habitat types, chemistry flags and carrier calls were drawn with a fixed seed; nothing in it
    is a quantity measured on the data the script analyses. Its model/ tables were written by
    this script in its own pinned environment (scripts/lineage_glmm/), with the quantiles of
    Distributions; ZQ below is the normal quantile that environment gives. No setting there has
    two phyla that qualify for a per-phylum odds ratio, so no t or chi-squared quantile enters
    those tables, and the stand-ins below refuse to be called. The GLMM parts are numbers chosen
    for the merge, with the counts of each setting's frame.

    THE FAILURES THIS SUITE EXISTS TO PREVENT.
      1. A script that runs, or loads its heavy environment, when it is only included.
      2. A tie counted as exposed or as unexposed instead of dropped; a chemistry flag that
         drops anybody.
      3. A continuity correction applied when no cell is zero, or not applied when one is.
      4. An uninformative stratum counted in the Mantel-Haenszel ladder.
      5. A phylum let into the heterogeneity pool below the 20/20/5 threshold.
      6. A q-value that is not Benjamini-Hochberg's step-up, or that counts a failed fit.
      7. A failed fit that leaves a setting missing instead of a row that says so.
      8. Cheap-mode tables or a merged glmm.csv that differ by a byte from the pinned run's.
      9. A merge on a root without fitted parts that fails inside the read instead of naming them.

    Run:  julia --project=. test/test_lineage_glmm.jl
=#

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using Test, CSV, DataFrames, Statistics

const MIXEDMODELS_ID = Base.PkgId(Base.UUID("ff71e718-51f3-5ec2-a782-8ffcbfa3c316"), "MixedModels")
const DISTRIBUTIONS_ID = Base.PkgId(Base.UUID("31c24e10-a181-5473-b8eb-7969acd0382f"), "Distributions")
# Another suite may have loaded Distributions already (it is a dependency of HypothesisTests),
# so what is checked is that the include did not load either package.
const GLMM_LOADED_BEFORE = (haskey(Base.loaded_modules, MIXEDMODELS_ID),
                            haskey(Base.loaded_modules, DISTRIBUTIONS_ID))

module LineageGLMM end
Base.include(LineageGLMM, joinpath(@__DIR__, "..", "scripts", "lineage_glmm.jl"))
const LG = LineageGLMM

const GLMM_FIX = joinpath(@__DIR__, "..", "dat", "fixtures", "glmm")
const ZQ = 1.9599639845400576     # quantile(Normal(), 0.975) in scripts/lineage_glmm/
const GLMM_RULES = ["uniform_family_TC", "uniform_family_NC", "uniform_any", "published"]
no_quantile(args...) = error("a t or chi-squared quantile was asked for; the fixture is built so that none is")

"0/1 vectors (y, x) holding the 2x2 cells a, b, c, d, in that order."
function cells_to_vectors(a, b, c, d)
    y = Float64[fill(1, a); fill(0, b); fill(1, c); fill(0, d)]
    x = Float64[fill(1, a + b); fill(0, c + d)]
    return y, x
end

fixture_taxa() = LG.load_taxa(joinpath(GLMM_FIX, "habitat", "habitat_taxon_calls.csv"),
                              joinpath(GLMM_FIX, "scan", "uniform_scan_taxa.csv"),
                              joinpath(GLMM_FIX, "lineage", "pool_lineage.csv"); expect = nothing)

@testset "lineage_glmm.jl" begin

    @testset "including the script runs nothing and loads neither MixedModels nor Distributions" begin
        @test haskey(Base.loaded_modules, MIXEDMODELS_ID) == GLMM_LOADED_BEFORE[1]
        @test haskey(Base.loaded_modules, DISTRIBUTIONS_ID) == GLMM_LOADED_BEFORE[2]
        for f in (:load_taxa, :exposure, :crude, :mh, :per_phylum, :re_meta, :decompose, :wald_rows, :bh,
                  :run_cheap, :run_glmm, :run_merge, :main)
            @test isdefined(LG, f)
        end
        @test LG.SETTINGS == ["Host-plant", "Terrestrial", "Aquatic", "Anthropogenic", "Host-animal",
                              "Hypersaline", "Anoxic", "Thermal", "Cold", "Alkaline"]
    end

    @testset "a habitat tie that names the setting is dropped; a chemistry flag drops nobody" begin
        df = DataFrame(ht = ["Host-plant", "Terrestrial", "Host-plant|Terrestrial", "Aquatic|Host-animal", "Other"],
                       chem = ["Hypersaline", "", "Hypersaline+Thermal", "Thermal", "Cold"])
        keep, x = LG.exposure(df, "Host-plant")
        @test keep == [true, true, false, true, true]
        @test x == [1.0, 0.0, 0.0, 0.0]
        keep, x = LG.exposure(df, "Aquatic")          # the tie that does not name Aquatic stays, unexposed
        @test keep == [true, true, true, false, true]
        @test x == [0.0, 0.0, 0.0, 0.0]
        keep, x = LG.exposure(df, "Thermal")
        @test all(keep)
        @test x == [0.0, 0.0, 1.0, 1.0, 0.0]
    end

    @testset "crude odds ratio: Woolf, with 0.5 added only when a cell is zero" begin
        y, x = cells_to_vectors(10, 20, 30, 40)
        o, l, h = LG.crude(y, x, ZQ)
        se = sqrt(1 / 10 + 1 / 20 + 1 / 30 + 1 / 40)
        @test o ≈ 10 * 40 / (20 * 30)
        @test l ≈ o * exp(-ZQ * se) && h ≈ o * exp(ZQ * se)
        y, x = cells_to_vectors(0, 5, 5, 5)
        o, l, h = LG.crude(y, x, ZQ)
        @test o ≈ (0.5 * 5.5) / (5.5 * 5.5)
        @test h ≈ o * exp(ZQ * sqrt(1 / 0.5 + 3 / 5.5))
    end

    @testset "Mantel-Haenszel: uninformative strata are not counted; RBG interval" begin
        # s1: a=2 b=1 c=1 d=2; s2: a=3 b=2 c=1 d=4; s3: one exposed carrier only (ad + bc = 0)
        y1, x1 = cells_to_vectors(2, 1, 1, 2); y2, x2 = cells_to_vectors(3, 2, 1, 4); y3, x3 = cells_to_vectors(1, 0, 0, 0)
        y, x = vcat(y1, y2, y3), vcat(x1, x2, x3)
        g = vcat(fill("p/s1", 6), fill("p/s2", 10), fill("p/s3", 1))
        o, l, h, ns, nt = LG.mh(y, x, g, ZQ)
        cells = [(2, 1, 1, 2), (3, 2, 1, 4)]
        n = [sum(c) for c in cells]
        R = [a * d / m for ((a, b, c, d), m) in zip(cells, n)]; S = [b * c / m for ((a, b, c, d), m) in zip(cells, n)]
        P = [(a + d) / m for ((a, b, c, d), m) in zip(cells, n)]; Q = [(b + c) / m for ((a, b, c, d), m) in zip(cells, n)]
        v = sum(P .* R) / (2 * sum(R)^2) + sum(P .* S .+ Q .* R) / (2 * sum(R) * sum(S)) + sum(Q .* S) / (2 * sum(S)^2)
        @test (ns, nt) == (2, 16)
        @test o ≈ sum(R) / sum(S)
        @test l ≈ o * exp(-ZQ * sqrt(v)) && h ≈ o * exp(ZQ * sqrt(v))
        # no discordant stratum on one side: undefined, but the strata are still counted
        yb, xb = cells_to_vectors(2, 0, 0, 2)
        r = LG.mh(yb, xb, fill("p/s", 4), ZQ)
        @test isnan(r[1]) && r[4] == 1 && r[5] == 4
    end

    @testset "per-phylum odds ratios: at least 20 taxa at each exposure level and 5 carriers" begin
        y, x, P = Float64[], Float64[], String[]
        for (p, (a, b, c, d)) in (("phy-q", (5, 15, 0, 20)), ("phy-r", (5, 14, 5, 20)), ("phy-p", (2, 18, 2, 18)))
            yy, xx = cells_to_vectors(a, b, c, d)
            append!(y, yy); append!(x, xx); append!(P, fill(p, a + b + c + d))
        end
        pp = LG.per_phylum(y, x, P, ZQ)
        # phy-r has 19 exposed taxa and phy-p 4 carriers: only phy-q qualifies
        @test [r.phylum for r in pp] == ["phy-q"]
        r = only(pp)
        @test r.haldane && r.n_exposed == 20 && r.n_unexposed == 20 && r.carriers == 5
        @test r.or ≈ (5.5 * 20.5) / (15.5 * 0.5)
    end

    @testset "DerSimonian-Laird with a Hartung-Knapp interval; NaN below two phyla" begin
        one = [(lor = 0.3, var = 0.1)]
        m = LG.re_meta(one, no_quantile, no_quantile)
        @test m.k == 1 && isnan(m.re) && isnan(m.pQ)
        asked = Any[]
        t975(df) = (push!(asked, (:t, df)); 12.5)
        chisq_ccdf(df, q) = (push!(asked, (:chisq, df, q)); 0.25)
        pp = [(lor = log(2.0), var = 0.1), (lor = log(0.5), var = 0.2), (lor = 0.1, var = 0.4)]
        m = LG.re_meta(pp, t975, chisq_ccdf)
        y = [r.lor for r in pp]; v = [r.var for r in pp]; w = 1 ./ v
        fe = sum(w .* y) / sum(w); Q = sum(w .* (y .- fe) .^ 2)
        tau2 = max(0.0, (Q - 2) / (sum(w) - sum(w .^ 2) / sum(w)))
        ws = 1 ./ (v .+ tau2); mu = sum(ws .* y) / sum(ws)
        hk = sum(ws .* (y .- mu) .^ 2) / (2 * sum(ws))
        @test m.k == 3 && m.re ≈ exp(mu) && m.Q ≈ Q && m.tau ≈ sqrt(tau2)
        @test m.lo ≈ exp(mu - 12.5 * sqrt(hk)) && m.hi ≈ exp(mu + 12.5 * sqrt(hk))
        @test m.I2 ≈ max(0.0, (Q - 2) / Q) && m.pQ == 0.25
        @test asked[1] == (:t, 2) && asked[2][1:2] == (:chisq, 2) && asked[2][3] ≈ Q
    end

    @testset "Benjamini-Hochberg: step-up, in the order of the p-values given" begin
        @test LG.bh([0.01, 0.04, 0.03, 0.20]) ≈ [0.04, 0.04 * 4 / 3, 0.04 * 4 / 3, 0.20]
        @test LG.bh([0.5]) == [0.5]
        q = LG.bh([0.02, 0.02, 0.9])
        @test q ≈ [0.03, 0.03, 0.9]
    end

    @testset "the three components add up to the exposure" begin
        df = DataFrame(id = 1:7, F = ["f1", "f1", "f1", "f1", "f2", "f2", "f2"],
                       G = ["f1/g1", "f1/g1", "f1/g2", "f1/g2", "f2/g3", "f2/g3", "f2/g3"],
                       x = [1.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0])
        out = sort(LG.decompose(df), :id)
        @test out.w .+ out.bg .+ out.bf ≈ out.x
        @test out.bf ≈ [0.75, 0.75, 0.75, 0.75, 1 / 3, 1 / 3, 1 / 3]
        @test out.bg ≈ [0.5 - 0.75, 0.5 - 0.75, 0.25, 0.25, 0.0, 0.0, 0.0]
    end

    @testset "Wald rows: odds ratio, interval, z and two-sided p; a term the fit lacks is NaN" begin
        rows = LG.wald_rows(["w", "bg", "bf", "nope"], ["(Intercept)", "w", "bg", "bf"],
                            [0.1, log(2.0), 0.0, -1.0], [0.1, 0.5, 0.2, 0.25], ZQ, t -> 0.125)
        @test [r.term for r in rows] == ["w", "bg", "bf", "nope"]
        @test rows[1].or ≈ 2.0 && rows[1].lo ≈ exp(log(2.0) - ZQ * 0.5) && rows[1].hi ≈ exp(log(2.0) + ZQ * 0.5)
        @test rows[3].z ≈ -4.0 && rows[3].p == 0.25
        @test all(isnan, (rows[4].or, rows[4].lo, rows[4].hi, rows[4].z, rows[4].p))
    end

    @testset "the usable taxa of the fixture, and the count check" begin
        d = fixture_taxa()
        calls = CSV.read(joinpath(GLMM_FIX, "habitat", "habitat_taxon_calls.csv"), DataFrame;
                         types = String, missingstring = nothing)
        want = Set(parse(Int, r.taxid) for r in eachrow(calls)
                   if r.config == "primary" && r.in_pool == "true" && r.phylum != "" && r.habitat_type != "" &&
                      !(r.habitat_type in ("Food/substance", "Lab-medium")))
        @test nrow(d) == length(want) == 256
        @test Set(d.taxid) == want
        @test all(d.G .== d.P .* "/" .* d.class .* "/" .* d.order .* "/" .* d.family .* "/" .* d.genus)
        # one genus name under many parents: only the path label is unique
        @test length(unique(d.genus)) < length(unique(d.G))
        err = try
            LG.load_taxa(joinpath(GLMM_FIX, "habitat", "habitat_taxon_calls.csv"),
                         joinpath(GLMM_FIX, "scan", "uniform_scan_taxa.csv"),
                         joinpath(GLMM_FIX, "lineage", "pool_lineage.csv"))
        catch e
            e
        end
        @test err isa ErrorException && occursin("expected 5381", err.msg)
    end

    @testset "cheap mode reproduces the pinned run's tables" begin
        d = fixture_taxa()
        # The pinned environment's CSV.jl writes an empty string as "" and the package
        # environment's writes nothing at all, so analysis_rows.csv, whose chem column is often
        # empty, is compared cell by cell. The other three tables hold no empty string and are
        # compared byte for byte.
        cells(path) = CSV.read(path, DataFrame; types = String, missingstring = nothing)
        mktempdir() do out
            redirect_stdout(devnull) do
                LG.run_cheap(d, GLMM_RULES, out; z = ZQ, t975 = no_quantile, chisq_ccdf = no_quantile)
            end
            for rule in GLMM_RULES
                @test cells(joinpath(out, rule, "analysis_rows.csv")) ==
                      cells(joinpath(GLMM_FIX, "model", rule, "analysis_rows.csv"))
            end
            for f in ("ladder.csv", "per_phylum.csv", "heterogeneity.csv")
                @test read(joinpath(out, "uniform_family_TC", f)) ==
                      read(joinpath(GLMM_FIX, "model", "uniform_family_TC", f))
            end
            lad = CSV.read(joinpath(out, "uniform_family_TC", "ladder.csv"), DataFrame)
            @test nrow(lad) == 60 && all(isfinite, lad.or)
        end
    end

    @testset "glmm mode: one part per job, a failed fit is a row, a finished job is skipped" begin
        d = fixture_taxa()
        seen = DataFrame[]
        function stand_in(df)
            push!(seen, df)
            return (coefnames = ["(Intercept)", "w", "bg", "bf"], coef = [0.0, 0.1, -0.2, -1.5],
                    stderror = [0.1, 0.2, 0.3, 0.4], sigmas = Dict("P" => 1.0, "C" => 0.0, "O" => 0.5, "F" => 0.25, "G" => 0.125),
                    singular = true, loglik = -42.0)
        end
        mktempdir() do out
            redirect_stdout(devnull) do
                LG.run_glmm(d, ["uniform_family_TC:Cold"], out; fitter = stand_in, z = ZQ, normal_ccdf = t -> 0.01)
            end
            part = joinpath(out, "uniform_family_TC", "parts", "Cold__decomposed.csv")
            got = CSV.read(part, DataFrame)
            ref = CSV.read(joinpath(GLMM_FIX, "model", "uniform_family_NC", "parts", "Host-plant__decomposed.csv"), DataFrame)
            @test names(got) == names(ref)
            fr = LG.setting_frame(d, "uniform_family_TC", "Cold")
            @test got.term == ["w", "bg", "bf"] && all(got.status .== "ok")
            @test all(got.n .== nrow(fr)) && all(got.carriers .== sum(fr.y)) && all(got.exposed .== sum(fr.x))
            @test got.or ≈ exp.([0.1, -0.2, -1.5]) && got.p ≈ [0.02, 0.02, 0.02] && all(got.sd_F .== 0.25)
            df = only(seen)
            @test df.w .+ df.bg .+ df.bf ≈ df.x
            before = read(part)
            redirect_stdout(devnull) do
                LG.run_glmm(d, ["uniform_family_TC:Cold"], out; fitter = stand_in, z = ZQ, normal_ccdf = t -> 0.01)
            end
            @test length(seen) == 1 && read(part) == before
            # a fit that throws leaves three rows that say so
            Base.with_logger(Base.NullLogger()) do
                redirect_stdout(devnull) do
                    LG.run_glmm(d, ["uniform_family_TC:Thermal"], out; fitter = df -> error("no convergence"),
                                z = ZQ, normal_ccdf = t -> 0.01)
                end
            end
            bad = CSV.read(joinpath(out, "uniform_family_TC", "parts", "Thermal__decomposed.csv"), DataFrame)
            @test nrow(bad) == 3 && all(startswith.(bad.status, "failed: ")) && all(isnan, bad.p)
            @test occursin("no convergence", bad.status[1])
            @test_throws ErrorException LG.run_glmm(d, ["uniform_family_TC:Nowhere"], out; fitter = stand_in,
                                                    z = ZQ, normal_ccdf = t -> 0.01)
        end
    end

    @testset "merge reproduces the pinned run's glmm.csv; a failed fit takes no part in q" begin
        mktempdir() do out
            src = joinpath(GLMM_FIX, "model", "uniform_family_NC", "parts")
            dst = joinpath(out, "uniform_family_NC", "parts"); mkpath(dst)
            for f in readdir(src)
                cp(joinpath(src, f), joinpath(dst, f))
            end
            redirect_stdout(devnull) do
                LG.run_merge(["uniform_family_NC"], out)
            end
            @test read(joinpath(out, "uniform_family_NC", "glmm.csv")) ==
                  read(joinpath(GLMM_FIX, "model", "uniform_family_NC", "glmm.csv"))
            g = CSV.read(joinpath(out, "uniform_family_NC", "glmm.csv"), DataFrame)
            @test issorted(collect(zip(g.setting, g.term)))
            for t in ("w", "bg", "bf")
                sub = g[g.term .== t, :]
                @test sub.q ≈ LG.bh(sub.p) && all(sub.q_over .== 3)
            end
            # a fourth setting whose fit failed: its p is NaN, and the q of the others is unchanged
            fail = CSV.read(joinpath(dst, "Host-plant__decomposed.csv"), DataFrame)
            fail.setting .= "Cold"; fail.p .= NaN; fail.status .= "failed: stand-in"
            CSV.write(joinpath(dst, "Cold__decomposed.csv"), fail)
            redirect_stdout(devnull) do
                LG.run_merge(["uniform_family_NC"], out)
            end
            g2 = CSV.read(joinpath(out, "uniform_family_NC", "glmm.csv"), DataFrame)
            @test nrow(g2) == 12
            @test all(isnan, g2.q[g2.setting .== "Cold"]) && all(g2.q_over .== 3)
            @test g2.q[g2.setting .!= "Cold"] ≈ g.q
        end
    end

    @testset "merge names a rule with no fitted parts and writes nothing for it" begin
        mktempdir() do out
            @test LG.rules_without_parts(["uniform_family_NC"], out) == ["uniform_family_NC"]   # no parts/
            dst = joinpath(out, "uniform_family_NC", "parts"); mkpath(dst)
            @test LG.rules_without_parts(["uniform_family_NC"], out) == ["uniform_family_NC"]   # an empty one
            cp(joinpath(GLMM_FIX, "model", "uniform_family_NC", "parts", "Host-plant__decomposed.csv"),
               joinpath(dst, "Host-plant__decomposed.csv"))
            @test isempty(LG.rules_without_parts(["uniform_family_NC"], out))
            @test LG.rules_without_parts(["uniform_family_NC", "uniform_any"], out) == ["uniform_any"]
            err = try
                LG.run_merge(["uniform_family_NC", "uniform_any"], out)
            catch e
                e
            end
            @test err isa ErrorException && occursin("uniform_any", err.msg)
            @test !isfile(joinpath(out, "uniform_family_NC", "glmm.csv"))   # refused before any write
        end
    end

    @testset "the published environment is the one the fits were made in" begin
        # The environment is pinned beside the script; a manifest that is not there, or that
        # names no MixedModels, would let a reader fit with whatever version they have.
        env = joinpath(@__DIR__, "..", "scripts", "lineage_glmm")
        @test isfile(joinpath(env, "Project.toml")) && isfile(joinpath(env, "Manifest.toml"))
        manifest = read(joinpath(env, "Manifest.toml"), String)
        @test occursin("[[deps.MixedModels]]", manifest) && occursin("[[deps.Distributions]]", manifest)
        project = read(joinpath(env, "Project.toml"), String)
        @test occursin("MixedModels", project)
        # ...and the package environment does not carry it
        @test !occursin("MixedModels", read(joinpath(@__DIR__, "..", "Project.toml"), String))
    end
end
