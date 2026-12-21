#=
    test_share_figure.jl — offline self-test for scripts/share_figure.jl, the share-by-setting
    panel: the checks between its one table and the drawing, the values it exports, and the
    rule that it writes only where LNFINDER_FIGDIR points.

    No network, no renderer and no data file of the analysis: every table is built here in a
    temporary directory, and the drawing step is replaced by a stub that writes placeholder
    bytes. The script is included behind its own PROGRAM_FILE guard, so including it defines
    its functions and runs nothing; the suite checks that the include did not load the
    renderer, which takes about a minute to load on its own.

    EVERY NUMBER IN THE FIXTURE IS INVENTED. The rows carry the panel's real titles and
    settings, because the script draws exactly those, but every count, share, interval and odds
    ratio is chosen so that one branch is decided. None is a quantity measured on the data the
    panel shows. The one exception is the last testset, which reads the table the repository
    ships and asks only that it pass the same checks.

    THE FAILURES THIS SUITE EXISTS TO PREVENT.
      1. A MARK THE TABLE DOES NOT SUPPORT. A mark must be the one its row's crude status and
         decision give; "**" needs a crude interval that excludes 1; the reference row and the
         two Aquatic rows carry no decision.
      2. A TABLE THAT IS NOT THIS PANEL'S TABLE: other columns, rows, order, sections, titles
         or settings.
      3. NUMBERS THAT DISAGREE WITH EACH OTHER: a share that is not 100 k / n, or lies outside
         its interval or the axis; a crude status its own interval contradicts.
      4. A DRAWN NUMBER WITHOUT ITS SOURCE, OR REWRITTEN ON THE WAY. Every value names the
         results-table id it was copied from, and the values table copies the table's text.
      5. A PANEL WRITTEN WHERE IT MUST NOT BE: with LNFINDER_FIGDIR unset, naming a missing
         directory, or naming one under dat/.
      6. A HALF-PUBLISHED RUN. A failed check leaves the figure directory as it was; a passing
         run publishes exactly the declared outputs and changes nothing else there.

    Each check is driven to failure by one change to the fixture and must be the only problem
    reported, so a later edit cannot widen or narrow a check and keep its name.

    Run:  julia --project=. test/test_share_figure.jl
=#

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using Test, CSV, SHA, Logging

const SF_CAIROMAKIE_ID = Base.PkgId(Base.UUID("13f3f980-e62b-5c42-98c6-ff1f3baf88f0"), "CairoMakie")
const SF_RENDERER_BEFORE = haskey(Base.loaded_modules, SF_CAIROMAKIE_ID)

module ShareFigure end
Base.include(ShareFigure, joinpath(@__DIR__, "..", "scripts", "share_figure.jl"))
const SF = ShareFigure

# ---------------------------------------------------------------------------
# The fixture: the panel's twelve rows with invented numbers.
# ---------------------------------------------------------------------------

"Six significant digits, as the results table writes its numbers."
sf_g(x) = string(round(x; sigdigits = 6))

"""
    sf_row(i) -> Dict{Symbol,String}

Row `i` of the fixture. n, k and the shares follow from `i`; the crude odds ratio includes 1
except on three rows chosen to decide each branch of the marks: Plant-associated excludes 1
("*"), Animal-associated excludes 1 with decision 1 ("**"), and Anoxic is at 1 within Monte
Carlo error (no mark).
"""
function sf_row(i::Int)
    sec, title, setting, decided = SF.LAYOUT[i]
    s = sec == SF.ALL_SECTION ? "all usable taxa" : setting
    n, lk, ck = 300 + 20i, 30 + i, 20 + i
    ls, cs = 100 * lk / n, 100 * ck / n
    d = Dict{Symbol,String}(
        :order => string(i), :section => sec, :row_label => title, :setting_key => s,
        :n => string(n), :ln_k => string(lk), :ln_share => sf_g(ls), :ln_lo => sf_g(ls - 2.5),
        :ln_hi => sf_g(ls + 3.5), :ca_k => string(ck), :ca_share => sf_g(cs),
        :ca_lo => sf_g(cs - 2.0), :ca_hi => sf_g(cs + 3.0),
        :crude_or => "", :crude_lo => "", :crude_hi => "", :crude_status => "",
        :decision => "", :mark => "")
    ids = ["E1.TC.$s.n", "E1.TC.$s.k", "E1.TC.$s.share.fboot", "E1.CA.$s.k", "E1.CA.$s.share.fboot"]
    if sec != SF.ALL_SECTION
        crude = title == "Plant-associated"  ? ("2.05", "1.31", "3.12", SF.EXCLUDES) :
                title == "Animal-associated" ? ("0.41", "0.22", "0.68", SF.EXCLUDES) :
                title == "Anoxic"            ? ("1.52", "1.004", "2.21", SF.AT1) :
                                               ("1.18", "0.81", "1.66", SF.INCLUDES)
        d[:crude_or], d[:crude_lo], d[:crude_hi], d[:crude_status] = crude
        push!(ids, "B1.TC.$s.crude.fboot")
        d[:mark] = title == "Plant-associated" ? "*" : title == "Animal-associated" ? "**" : ""
    end
    if decided
        d[:decision] = title == "Animal-associated" ? "1" : "0"
        push!(ids, "F1.$s.decision")
    end
    d[:source_ids] = join(ids, ";")
    return d
end

"The fixture's rows as `read_table` returns them, with `edits` (row => column => text) applied."
function sf_rows(edits = Dict{Int,Dict{Symbol,String}}())
    rows = [sf_row(i) for i in eachindex(SF.LAYOUT)]
    for (i, e) in edits, (c, v) in e
        rows[i][c] = v
    end
    return [NamedTuple{SF.TABLE_COLUMNS}(Tuple(d[c] for c in SF.TABLE_COLUMNS)) for d in rows]
end
sf_rows(i::Int, edits::Pair...) = sf_rows(Dict(i => Dict{Symbol,String}(edits...)))

"Write `rows` (NamedTuples or Dicts) as a table file; `eol` and `bom` vary the bytes, not the cells."
function sf_write(path, rows; columns = SF.TABLE_COLUMNS, eol = "\n", bom = false)
    open(path, "w") do io
        bom && write(io, "\ufeff")
        print(io, join(string.(columns), ","), eol)
        for r in rows
            print(io, join((r[c] for c in columns), ","), eol)
        end
    end
    return path
end

"The problems `table_problems` reports for the fixture with one row's cells changed."
sf_problems(i::Int, edits::Pair...) = SF.table_problems(sf_rows(i, edits...))

"Checks that exactly one problem was reported, from the named check."
sf_only(probs, check) = length(probs) == 1 && startswith(only(probs), check * ":")

"A stub for the renderer: placeholder bytes under every figure name, and what the note records."
function sf_stub(rows, stage)
    for f in SF.FIGURE_FILES
        write(joinpath(stage, f), "placeholder for $f\n")
    end
    return (font = "stub", size_pt = (283.0, 286.0), pitch = 15.98, renderer = "stub renderer")
end

"File names and digests in `dir`: what a failed run must leave unchanged."
sf_snapshot(dir) = Dict(f => bytes2hex(open(sha256, joinpath(dir, f))) for f in readdir(dir))

# A drive letter, a UNC root or a home directory: what a published file must never carry.
const SF_ABSOLUTE_PATH_RE = r"([A-Za-z]:[\\/])|(\\\\[A-Za-z0-9])|(/(home|Users|mnt)/)"

@testset "share_figure.jl" begin

    @testset "including the script loads no renderer" begin
        @test SF_RENDERER_BEFORE || !haskey(Base.loaded_modules, SF_CAIROMAKIE_ID)
    end

    @testset "the look is pinned" begin
        # These values fix the panel's look; a change here is a change to the panel, so it has
        # to be made on purpose.
        @test SF.W_FIG_PT == 283
        @test SF.W_FIG_PT <= SF.W_MM * SF.PT_PER_MM < SF.W_FIG_PT + 1    # the widest whole pt in 100 mm
        @test SF.INK == (0.0, 0.0, 0.0)                                   # every text is black
        @test SF.GREY == (0x7F / 255, 0x7F / 255, 0x7F / 255)
        @test SF.BLUE == (0x00 / 255, 0x72 / 255, 0xB2 / 255)
        @test SF.RULE == (0xBF / 255, 0xBE / 255, 0xB6 / 255)
        @test SF.BAND_ALPHA == 0.10
        @test (SF.FS_ROW, SF.FS_SECTION, SF.FS_N, SF.FS_TICK, SF.FS_AXIS, SF.FS_KEY, SF.FS_MARK) ==
              (9.0, 8.5, 7.5, 8.0, 8.5, 8.0, 9.0)
        @test all(fs -> 6.0 <= fs <= 9.0,
                  (SF.FS_ROW, SF.FS_SECTION, SF.FS_N, SF.FS_TICK, SF.FS_AXIS, SF.FS_KEY, SF.FS_MARK))
        @test (SF.PITCH, SF.DODGE, SF.CAP, SF.MS, SF.LW) == (16.0, 0.21, 0.12, 5.4, 0.8)
        @test SF.XLIM == (0.0, 28.0) && all(t -> SF.XLIM[1] <= t <= SF.XLIM[2], SF.XTICKS)
        @test SF.LN_KEY == "lanthanide-type (Asp-x-Asp)"
        @test SF.CA_KEY == "calcium-type (Asp-x-Ala/Thr/Ser)"
        @test SF.SECTION_LABELS == ("HABITAT", "CHEMISTRY")
        # one panel, four renderings of it, and two companions, all named distinctly
        @test length(SF.OUTPUT_NAMES) == 6 == length(unique(SF.OUTPUT_NAMES))
        @test SF.FIGURE_FILES == ("share_figure.pdf", "share_figure.svg",
                                  "share_figure.300dpi.png", "share_figure.600dpi.png")
    end

    @testset "the fixture passes every check" begin
        rows = sf_rows()
        @test isempty(SF.table_problems(rows))
        @test [r.mark for r in rows if !isempty(r.mark)] == ["*", "**"]
        @test count(r -> !isempty(r.decision), rows) == 9     # every setting but the split and the reference
    end

    @testset "the marks follow from the crude status and the decision" begin
        @test SF.expected_mark(SF.EXCLUDES, "0") == "*"
        @test SF.expected_mark(SF.EXCLUDES, "1") == "**"
        @test SF.expected_mark(SF.EXCLUDES, "") == "*"         # a split row: at most "*"
        @test SF.expected_mark(SF.INCLUDES, "0") == ""
        @test SF.expected_mark(SF.INCLUDES, "") == ""
        @test SF.expected_mark(SF.AT1, "0") == ""              # at 1 within MC error earns nothing
        @test SF.expected_mark(SF.EXCLUDES, "1.0") == "**"     # a decision written as a float
    end

    @testset "reading the table" begin
        mktempdir() do dir
            rows = sf_rows()
            plain = SF.read_table(sf_write(joinpath(dir, "plain.csv"), rows))
            @test plain == rows
            # the bytes of the file may vary; the cells may not
            @test SF.read_table(sf_write(joinpath(dir, "crlf.csv"), rows; eol = "\r\n")) == rows
            @test SF.read_table(sf_write(joinpath(dir, "bom.csv"), rows; bom = true)) == rows
            # cells stay text: a trailing zero survives into the values table
            alt = sf_rows(1, :ln_share => sf_row(1)[:ln_share] * "0")
            back = SF.read_table(sf_write(joinpath(dir, "zero.csv"), alt))
            @test back[1].ln_share == sf_row(1)[:ln_share] * "0"
            @test isempty(SF.table_problems(back))
            v = only(x for x in SF.values_rows(back)
                     if x.row_order == "1" && x.role == "drawn: estimate and 95% interval" &&
                        x.series == SF.LN_KEY)
            @test v.value == sf_row(1)[:ln_share] * "0"

            # the columns must be the panel's, in its order
            swapped = collect(SF.TABLE_COLUMNS)
            swapped[5], swapped[6] = swapped[6], swapped[5]
            err = try SF.read_table(sf_write(joinpath(dir, "order.csv"), rows; columns = Tuple(swapped)))
                  catch e; e end
            @test err isa ErrorException && occursin("columns", err.msg)
            short = SF.TABLE_COLUMNS[1:end-1]
            err = try SF.read_table(sf_write(joinpath(dir, "fewer.csv"), rows; columns = short))
                  catch e; e end
            @test err isa ErrorException && occursin("columns", err.msg)

            # a row with a field too many widens the table: refused by the column check
            lines = readlines(sf_write(joinpath(dir, "long.csv"), rows))
            lines[3] *= ",extra"
            write(joinpath(dir, "long.csv"), join(lines, "\n") * "\n")
            err = with_logger(NullLogger()) do
                try SF.read_table(joinpath(dir, "long.csv")) catch e; e end
            end
            @test err isa ErrorException && occursin("columns", err.msg)
            # a row a field short is padded by the reader: refused because its ids are gone
            lines = readlines(sf_write(joinpath(dir, "short.csv"), rows))
            lines[3] = join(split(lines[3], ",")[1:end-1], ",")
            write(joinpath(dir, "short.csv"), join(lines, "\n") * "\n")
            padded = with_logger(NullLogger()) do
                SF.read_table(joinpath(dir, "short.csv"))
            end
            @test padded[2].source_ids == ""
            @test any(p -> startswith(p, "ids: row 2"), SF.table_problems(padded))

            err = try SF.read_table(joinpath(dir, "absent.csv")) catch e; e end
            @test err isa ErrorException && occursin("no table at", err.msg)
        end
        @test SF.DEFAULT_TABLE == joinpath(SF.REPO, "dat", "figure", "share_by_setting.csv")
        # a missing default names the layout path, not a location on this machine
        @test SF.shown_path(SF.DEFAULT_TABLE) == "dat/figure/share_by_setting.csv"
    end

    @testset "each check fires alone" begin
        r1, r6, r7 = sf_row(1), sf_row(6), sf_row(7)
        # layout: the row at each position is the panel's row
        @test sf_only(sf_problems(1, :order => "2"), "layout")
        @test sf_only(sf_problems(7, :section => "HABITAT"), "layout")
        @test sf_only(sf_problems(7, :row_label => "Hypersaline"), "layout")
        @test sf_only(sf_problems(7, :setting_key => "Saline",
                                  :source_ids => replace(r7[:source_ids], "Hypersaline" => "Saline")),
                      "layout")
        @test sf_only(sf_problems(12, :mark => "*"), "layout")          # the reference carries no mark
        @test sf_only(sf_problems(12, :decision => "0"), "layout")
        @test sf_only(SF.table_problems(sf_rows()[1:11]), "layout")     # a row missing
        # counts
        @test sf_only(sf_problems(2, :n => "360.5"), "count")
        @test sf_only(sf_problems(2, :ln_k => "-1"), "count")
        @test any(p -> occursin("n is 0", p), sf_problems(2, :n => "0"))
        @test any(p -> occursin("exceeds n", p), sf_problems(2, :ca_k => "400"))
        # shares
        @test sf_only(sf_problems(2, :ln_share => sf_g(parse(Float64, sf_row(2)[:ln_share]) + 0.5)),
                      "share")                                           # not 100 k / n
        @test sf_only(sf_problems(2, :ln_lo => "11.5"), "share")         # above the estimate
        @test sf_only(sf_problems(2, :ca_hi => "NA"), "share")
        @test sf_only(sf_problems(2, :ca_hi => "28.5"), "axis")          # past the axis
        @test sf_only(sf_problems(2, :ln_lo => "-0.5"), "axis")
        # the crude odds ratio and its status
        @test sf_only(sf_problems(2, :crude_status => SF.EXCLUDES, :mark => "*"), "odds ratio")
        @test sf_only(sf_problems(1, :crude_status => SF.INCLUDES, :mark => ""), "odds ratio")
        @test sf_only(sf_problems(2, :crude_status => "excluded"), "odds ratio")
        @test sf_only(sf_problems(2, :crude_lo => "0"), "odds ratio")
        @test sf_only(sf_problems(2, :crude_or => ""), "odds ratio")
        # the decision
        @test sf_only(sf_problems(2, :decision => "2"), "decision")
        @test sf_only(sf_problems(2, :decision => ""), "decision")
        @test sf_only(sf_problems(3, :decision => "0"), "decision")       # Freshwater has none
        @test sf_only(sf_problems(6, :crude_or => "0.95", :crude_lo => "0.71", :crude_hi => "1.32",
                                  :crude_status => SF.INCLUDES), "decision")   # "**" without "*"
        # the mark the table carries
        @test sf_only(sf_problems(1, :mark => ""), "mark")
        @test sf_only(sf_problems(2, :mark => "*"), "mark")
        @test sf_only(sf_problems(6, :mark => "*"), "mark")
        @test sf_only(sf_problems(8, :mark => "*"), "mark")                # at 1 within MC error
        probs = sf_problems(2, :decision => "1")           # "**" unearned, and the mark disagrees
        @test length(probs) == 2 && any(startswith("decision:"), probs) && any(startswith("mark:"), probs)
        probs = sf_problems(2, :mark => "***")
        @test length(probs) == 2 && all(startswith("mark:"), probs)
        # ids: every value names the id it was copied from, and only its own setting's
        drop(i, id) = join(filter(!=(id), split(sf_row(i)[:source_ids], ';')), ";")
        @test sf_only(sf_problems(4, :source_ids => drop(4, "E1.TC.Marine.k")), "ids")
        @test sf_only(sf_problems(4, :source_ids => drop(4, "B1.TC.Marine.crude.fboot")), "ids")
        @test sf_only(sf_problems(2, :source_ids => drop(2, "F1.Terrestrial.decision")), "ids")
        @test sf_only(sf_problems(3, :source_ids => replace(sf_row(3)[:source_ids],
                                                            "E1.TC.Freshwater.n" => "E1.TC.Marine.n")),
                      "ids")
        @test sf_only(sf_problems(1, :source_ids => r1[:source_ids] * ";E1.TC.Terrestrial.share.fboot"),
                      "ids")
        @test sf_only(sf_problems(12, :source_ids => replace(sf_row(12)[:source_ids],
                                                             "E1.CA.all usable taxa.k" => "E1.CA.all.k")),
                      "ids")                                              # the reference: one setting
        probs = sf_problems(6, :source_ids => "")                       # every kind, each named
        @test length(probs) == 7 && all(startswith("ids: row 6"), probs)
        # the reference row's setting_key is not held to a name; its ids are held to each other
        @test isempty(sf_problems(12, :setting_key => "ALL"))
    end

    @testset "numbers at full float precision, or written as floats, pass" begin
        # results_tables.py writes the figure table at full float precision, where the results
        # table rounds to six significant digits; both spellings must be drawable.
        full = sf_rows(2, :ln_share => repr(100 * 32 / 340))
        @test full[2].ln_share == "9.411764705882353"
        @test isempty(SF.table_problems(full))
        v = only(x for x in SF.values_rows(full)
                 if x.row_order == "2" && x.role == "drawn: estimate and 95% interval" &&
                    x.series == SF.LN_KEY)
        @test v.value == "9.411764705882353"                  # copied, not rounded
        @test isempty(sf_problems(2, :n => "340.0", :decision => "0.0"))
        @test isempty(sf_problems(6, :decision => "1.0"))
        @test SF.fmt_int(SF.num("340.0")) == "340"
    end

    @testset "every problem is reported, not only the first" begin
        probs = SF.table_problems(sf_rows(Dict(2 => Dict(:mark => "*"), 9 => Dict(:ln_lo => "11.5"))))
        @test length(probs) == 2
        @test any(startswith("mark: row 2"), probs) && any(startswith("share: row 9"), probs)
    end

    @testset "the values table" begin
        rows = sf_rows()
        v = SF.values_rows(rows)
        roles = [x.role for x in v]
        @test count(==("drawn: reference line"), roles) == 2
        @test count(==("drawn: n label"), roles) == 12
        @test count(==("drawn: estimate and 95% interval"), roles) == 24
        @test count(==("not drawn: taxa with the site (k)"), roles) == 24
        @test count(==("mark basis: crude odds ratio (not drawn)"), roles) == 11
        @test count(==("mark basis: decision (not drawn)"), roles) == 11
        @test length(v) == 84
        @test all(x -> keys(x) == SF.VALUE_COLUMNS, v)

        # every drawn number is the table's own text, under the id it was copied from
        for (i, r) in enumerate(rows)
            s = r.setting_key
            sel(role, series = "") = only(x for x in v
                                          if x.row_order == string(i) && x.role == role && x.series == series)
            n = sel("drawn: n label")
            @test (n.value, n.source_id) == (r.n, "E1.TC.$s.n")
            ln = sel("drawn: estimate and 95% interval", SF.LN_KEY)
            @test (ln.value, ln.lo, ln.hi, ln.source_id) == (r.ln_share, r.ln_lo, r.ln_hi, "E1.TC.$s.share.fboot")
            ca = sel("drawn: estimate and 95% interval", SF.CA_KEY)
            @test (ca.value, ca.lo, ca.hi, ca.source_id) == (r.ca_share, r.ca_lo, r.ca_hi, "E1.CA.$s.share.fboot")
            @test sel("not drawn: taxa with the site (k)", SF.CA_KEY).value == r.ca_k
            @test all(x -> x.row_mark_drawn == r.mark, (n, ln, ca))
            r.section == SF.ALL_SECTION && continue
            crude = sel("mark basis: crude odds ratio (not drawn)", SF.LN_KEY)
            @test (crude.value, crude.lo, crude.hi, crude.status) ==
                  (r.crude_or, r.crude_lo, r.crude_hi, r.crude_status)
            @test crude.criterion_met == (r.crude_status == SF.EXCLUDES ? "yes" : "no")
            dec = sel("mark basis: decision (not drawn)", SF.LN_KEY)
            @test dec.value == r.decision
            @test dec.source_id == (isempty(r.decision) ? "" : "F1.$s.decision")
            @test dec.criterion_met == (r.decision == "1" ? "yes" : "no")
        end
        # the reference lines are the all-usable-taxa shares, the point estimate only
        refs = [x for x in v if x.role == "drawn: reference line"]
        @test [x.value for x in refs] == [rows[12].ln_share, rows[12].ca_share]
        @test all(x -> isempty(x.lo) && isempty(x.hi), refs)
        @test occursin("solid", refs[1].drawn_as) && occursin("dashed", refs[2].drawn_as)
        # the "**" row says it is shaded; a split row says why it has no decision
        @test occursin("shaded", only(x.drawn_as for x in v
                                      if x.row_order == "6" && x.role == "mark basis: decision (not drawn)"))
        @test occursin("split", only(x.note for x in v
                                     if x.row_order == "3" && x.role == "mark basis: decision (not drawn)"))

        # written and read back, every cell survives, commas and all
        mktempdir() do dir
            p = joinpath(dir, "values.csv")
            CSV.write(p, v)
            back = CSV.File(p; types = String)
            @test [Tuple(coalesce(x[c], "") for c in SF.VALUE_COLUMNS) for x in back] ==
                  [Tuple(x[c] for c in SF.VALUE_COLUMNS) for x in v]
        end

        # as a legend would quote them
        @test SF.fmt_int(1057) == "1,057" && SF.fmt_int(5381.0) == "5,381" && SF.fmt_int(125) == "125"
        @test SF.fmt_int(1234567) == "1,234,567"
        @test SF.fmt_share(10.7415) == "10.7"
        @test SF.fmt_or(2.17186) == "2.17"
        @test SF.fmt_or(1.00339) == "1.003"                  # not "1.00", which would read as 1
        @test SF.shown_interval(SF.fmt_share, "18.38", "11.17", "26.74") == "18.4 [11.2, 26.7]"
    end

    @testset "the plan of rows" begin
        plan = SF.row_plan(sf_rows())
        kinds = [p.kind for p in plan.items]
        @test kinds == vcat([:section], fill(:row, 6), [:section], fill(:row, 5), [:row])
        @test [p.label for p in plan.items if p.kind == :section] == ["HABITAT", "CHEMISTRY"]
        @test [p.index for p in plan.items if p.kind == :row] == collect(1:12)
        y(i) = only(p.y for p in plan.items if p.kind == :row && p.index == i)
        @test y(1) ≈ -0.95 && y(6) ≈ -5.95                   # one pitch apart under HABITAT
        @test plan.items[8].y ≈ -7.25                         # the gap before CHEMISTRY
        @test y(7) ≈ -8.2 && y(11) ≈ -12.2
        @test y(12) ≈ -13.5                                   # below the rule
        @test y(12) < plan.y_rule < y(11) && plan.y_rule ≈ -12.85
        @test all(collect(plan.ylims) .≈ [-14.12, 0.45])
    end

    @testset "the figure directory" begin
        unset = try SF.figure_dir(Dict{String,String}()) catch e; e end
        @test unset isa ErrorException && occursin("LNFINDER_FIGDIR is not set", unset.msg)
        blank = try SF.figure_dir(Dict("LNFINDER_FIGDIR" => "  ")) catch e; e end
        @test blank isa ErrorException && occursin("LNFINDER_FIGDIR is not set", blank.msg)
        mktempdir() do dir
            gone = joinpath(dir, "not-there")
            err = try SF.figure_dir(Dict("LNFINDER_FIGDIR" => gone)) catch e; e end
            @test err isa ErrorException && occursin("not an existing directory", err.msg)
            @test !ispath(gone)                                       # and it was not created
            @test SF.figure_dir(Dict("LNFINDER_FIGDIR" => dir)) == abspath(dir)

            # under dat/, however it is spelled, is refused
            for d in (joinpath(SF.REPO, "dat"), joinpath(SF.REPO, "dat", "models"),
                      joinpath(SF.REPO, "dat", "models", ".."),
                      joinpath(SF.REPO, "scripts", "..", "dat", "models"))
                err = try SF.figure_dir(Dict("LNFINDER_FIGDIR" => d)) catch e; e end
                @test err isa ErrorException && occursin("under dat/", err.msg)
            end

            mkpath(joinpath(dir, "a", "b")); mkpath(joinpath(dir, "ab"))
            @test SF.within(joinpath(dir, "a", "b"), joinpath(dir, "a"))
            @test SF.within(joinpath(dir, "a"), joinpath(dir, "a"))
            @test !SF.within(joinpath(dir, "ab"), joinpath(dir, "a"))      # a shared prefix is not a parent
            @test !SF.within(joinpath(dir, "a"), joinpath(dir, "a", "b"))
        end
    end

    @testset "a run publishes exactly its outputs" begin
        mktempdir() do dir
            fig = mkpath(joinpath(dir, "fig"))
            write(joinpath(fig, "keep.txt"), "not ours\n")
            table = sf_write(joinpath(dir, "share_by_setting.csv"), sf_rows())
            env = Dict("LNFINDER_FIGDIR" => fig)
            stages = String[]
            stub(rows, stage) = (push!(stages, stage); sf_stub(rows, stage))
            out, err = IOBuffer(), IOBuffer()
            @test SF.main(["--table", table]; env = env, render = stub, io = out, err = err) == 0
            @test sort(readdir(fig)) == sort(vcat(collect(SF.OUTPUT_NAMES), ["keep.txt"]))
            @test read(joinpath(fig, "keep.txt"), String) == "not ours\n"
            @test !isdir(only(stages))                                      # the staging is gone

            # the values file is the values table, cell for cell
            back = CSV.File(joinpath(fig, SF.VALUES_FILE); types = String)
            v = SF.values_rows(SF.read_table(table))
            @test [Tuple(coalesce(x[c], "") for c in SF.VALUE_COLUMNS) for x in back] ==
                  [Tuple(x[c] for c in SF.VALUE_COLUMNS) for x in v]

            # the note names the input and every output by digest, and no location
            note = read(joinpath(fig, SF.NOTE_FILE), String)
            @test occursin("table: share_by_setting.csv  sha256 " * bytes2hex(open(sha256, table)), note)
            @test occursin("(given with --table)", note)
            @test occursin("marks: Plant-associated *; Animal-associated ** (shaded)", note)
            for f in (SF.FIGURE_FILES..., SF.VALUES_FILE)
                @test occursin(bytes2hex(open(sha256, joinpath(fig, f))) * "  " * f, note)
            end
            @test !occursin(SF_ABSOLUTE_PATH_RE, note)
            @test occursin("wrote", String(take!(out)))

            # a second run overwrites its own outputs and nothing else
            sf_write(table, sf_rows(2, :ln_k => "33", :ln_share => sf_g(100 * 33 / 340)))
            @test SF.main(["--table", table]; env = env, render = stub, io = devnull, err = devnull) == 0
            @test occursin(sf_g(100 * 33 / 340), read(joinpath(fig, SF.VALUES_FILE), String))
            @test read(joinpath(fig, "keep.txt"), String) == "not ours\n"
        end
    end

    @testset "a failed run leaves the figure directory as it was" begin
        mktempdir() do dir
            fig = mkpath(joinpath(dir, "fig"))
            write(joinpath(fig, "keep.txt"), "not ours\n")
            good = sf_write(joinpath(dir, "good.csv"), sf_rows())
            bad = sf_write(joinpath(dir, "bad.csv"), sf_rows(2, :mark => "*"))
            env = Dict("LNFINDER_FIGDIR" => fig)
            before = sf_snapshot(fig)

            # a table that fails a check: nothing is staged, nothing is drawn
            drawn = Ref(false)
            stub(rows, stage) = (drawn[] = true; sf_stub(rows, stage))
            err = IOBuffer()
            @test SF.main(["--table", bad]; env = env, render = stub, io = devnull, err = err) == 1
            msg = String(take!(err))
            @test occursin("mark: row 2", msg) && occursin("nothing was written", msg)
            @test !drawn[]
            @test sf_snapshot(fig) == before

            # no figure directory: refused by name before the table is read
            err = IOBuffer()
            @test SF.main(["--table", good]; env = Dict{String,String}(), render = stub,
                          io = devnull, err = err) == 1
            @test occursin("LNFINDER_FIGDIR", String(take!(err)))
            @test !drawn[]

            # a render that leaves out a declared output, or adds one: nothing is published
            stages = String[]
            partial(rows, stage) = (push!(stages, stage); info = sf_stub(rows, stage);
                                    rm(joinpath(stage, SF.FIGURE_FILES[end])); info)
            extra(rows, stage) = (push!(stages, stage); info = sf_stub(rows, stage);
                                  write(joinpath(stage, "stray.png"), "x"); info)
            for render in (partial, extra)
                err = IOBuffer()
                @test SF.main(["--table", good]; env = env, render = render, io = devnull, err = err) == 1
                @test occursin("nothing was written", String(take!(err)))
                @test sf_snapshot(fig) == before
            end
            @test !any(isdir, stages)                                       # no staging left behind
        end
    end

    @testset "the command line" begin
        @test SF.parse_args(String[]) == (table = SF.DEFAULT_TABLE, help = false)
        @test SF.parse_args(["--table", "x.csv"]) == (table = "x.csv", help = false)
        @test SF.parse_args(["-h"]).help && SF.parse_args(["--help"]).help
        for bad in (["--table"], ["--bogus"], ["x.csv"])
            @test (try SF.parse_args(bad); false catch e; e isa ErrorException end)
        end
        out, err = IOBuffer(), IOBuffer()
        @test SF.main(["--help"]; env = Dict{String,String}(), io = out, err = err) == 0
        @test String(take!(out)) == SF.USAGE
        @test SF.main(["--bogus"]; env = Dict{String,String}(), io = out, err = err) == 1
        @test occursin("unknown argument", String(take!(err)))
    end

    @testset "the PNG resolution tag" begin
        chunk(typ, data) = vcat(SF.be32(UInt32(length(data))), Vector{UInt8}(typ), data,
                                SF.be32(SF.crc32_png(vcat(Vector{UInt8}(typ), data))))
        # the CRC that ends every PNG file pins the polynomial and the bit order
        @test SF.crc32_png(Vector{UInt8}("IEND")) == 0xae426082
        ihdr = chunk("IHDR", UInt8[0, 0, 0, 1, 0, 0, 0, 1, 8, 2, 0, 0, 0])
        phys = chunk("pHYs", vcat(SF.be32(UInt32(2835)), SF.be32(UInt32(2835)), UInt8[1]))
        idat = chunk("IDAT", UInt8[0x78, 0x9c, 0x63, 0x60, 0x60, 0x60, 0x00, 0x00, 0x00, 0x04, 0x00, 0x01])
        iend = chunk("IEND", UInt8[])
        mktempdir() do dir
            p = joinpath(dir, "tagged.png")
            write(p, vcat(SF.PNG_SIGNATURE, ihdr, phys, idat, iend))
            @test SF.png_tag(p) == (2835, 2835, 1)
            @test SF.set_png_dpi!(p, 300) == 11811 == round(Int, 300 / 0.0254)
            @test SF.png_tag(p) == (11811, 11811, 1)
            b = read(p)
            pos = SF.phys_position(b)
            @test SF.u32(b, pos + 17) == SF.crc32_png(b[pos + 4:pos + 16])   # the chunk's CRC was rewritten
            @test b[1:pos - 1] == vcat(SF.PNG_SIGNATURE, ihdr)              # nothing before it moved
            @test b[pos + 21:end] == vcat(idat, iend)                       # nothing after it either
            @test SF.set_png_dpi!(p, 600) == 23622
            @test SF.png_tag(p) == (23622, 23622, 1)

            late = joinpath(dir, "late.png")                                # pHYs after the image data
            write(late, vcat(SF.PNG_SIGNATURE, ihdr, idat, phys, iend))
            @test SF.png_tag(late) === nothing
            err = try SF.set_png_dpi!(late, 300) catch e; e end
            @test err isa ErrorException && occursin("no pHYs chunk", err.msg)
            notpng = joinpath(dir, "not.png")
            write(notpng, "GIF89a and some bytes")
            err = try SF.set_png_dpi!(notpng, 300) catch e; e end
            @test err isa ErrorException && occursin("not a PNG", err.msg)
        end
    end

    @testset "the fonts" begin
        mktempdir() do dir
            fonts, name = SF.house_fonts(dir)
            @test startswith(name, "TeX Gyre Heros") && fonts.regular == "TeX Gyre Heros Makie"
            for f in ("arial.ttf", "arialbd.ttf")
                write(joinpath(dir, f), "")
            end
            @test startswith(last(SF.house_fonts(dir)), "TeX Gyre Heros")  # all three faces or none
            write(joinpath(dir, "ariali.ttf"), "")
            fonts, name = SF.house_fonts(dir)
            @test name == "Arial"
            @test (fonts.regular, fonts.bold, fonts.italic) ==
                  Tuple(joinpath(dir, f) for f in ("arial.ttf", "arialbd.ttf", "ariali.ttf"))
        end
    end

    @testset "the shipped table passes every check" begin
        # dat/figure/share_by_setting.csv is tracked and written by scripts/results_tables.py.
        # It must be there, and the panel must be able to draw it.
        @test isfile(SF.DEFAULT_TABLE)
        if isfile(SF.DEFAULT_TABLE)
            rows = SF.read_table(SF.DEFAULT_TABLE)
            probs = SF.table_problems(rows)
            isempty(probs) || @error "the shipped table fails a check" probs
            @test isempty(probs)
            isempty(probs) && @test length(SF.values_rows(rows)) == 84
        end
    end
end
