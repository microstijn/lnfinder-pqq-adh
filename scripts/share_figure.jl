#=
    share_figure.jl — how common a predicted methanol/ethanol-family PQQ-dependent
    dehydrogenase is in each habitat type and chemistry flag: one panel, drawn from one table.

    WHAT IS DRAWN. One row per setting, top to bottom as the table orders them: the five
    habitat types in six rows, Aquatic drawn as Freshwater and Marine; the five chemistry
    flags; and, below a rule, all usable taxa. Each row carries two shares of taxa, each a
    point on its family-cluster bootstrap 95% interval: a lanthanide-type site (Asp-x-Asp;
    filled, black) and the calcium-type comparator (Asp-x-Ala/Thr/Ser; open, grey). The
    number of taxa, n, stands between the row titles and the plot. Two vertical lines mark
    the two shares among all usable taxa (the calcium-type one dashed), so every row is read
    against them.

    WHY SHARES, AND WHY MARKS. A share can be checked against its count, k of n taxa. It is
    unadjusted, and so is the "*" beside it; only "**" says that a difference survives
    adjustment for taxonomy. The marks refer to the lanthanide-type outcome only:
      *   the crude (unadjusted) odds ratio against all other usable taxa of the setting's
          frame has a family-bootstrap 95% interval that excludes 1 beyond Monte Carlo error
          (crude_status "excludes 1"). It says nothing about adjustment for taxonomy;
      **  the difference also holds after adjusting for taxonomy, phylum to genus: the
          decision that scripts/results_tables.py records for the setting is 1. The row is
          shaded.
    A "**" row also meets the "*" criterion. Freshwater and Marine, a descriptive split of
    Aquatic, have no decision of their own and carry at most "*". The panel does not explain
    the marks; the caption does.

    The row titled Saline is the Hypersaline flag. src/ModuleEnvironmentTools.jl sets that
    flag for a term on a path through one of four OBT nodes, "saline water" (OBT:002592),
    "salt contaminated soil" (OBT:003115), "saline sediment" (OBT:001751) and "saltern"
    (OBT:003164), and otherwise for a term whose text holds one of the flag's keywords or
    word-boundary patterns. "Marine water" (OBT:003105) sits under "saline water"
    (habitat/obt_path_cache.csv in the data set), so seawater carries the flag and
    "hypersaline" would misdescribe the row; split/hypersaline_flag_terms.csv lists every
    term that sets it, and how.

    ONE INPUT, AND NOTHING ESTIMATED HERE. dat/figure/share_by_setting.csv, written by
    scripts/results_tables.py: one row per drawn row, in drawing order, every value the
    estimate of the results-table row its id names, at full float precision (the results
    table rounds the same estimates to six significant digits). Before anything is drawn
    the table must be this panel's table (its columns, sections, rows, titles and settings,
    in order) and must agree with itself: each share is 100 k / n and lies inside its
    interval and the axis; each crude status agrees with its interval; each mark is the one
    its crude status and decision give; and every value names the results-table id it was
    copied from. Every problem is reported, and any one of them stops the run.

    OUTPUTS. Into $LNFINDER_FIGDIR, which must be set and must exist; the run refuses
    otherwise, and it never writes under dat/. The panel is 100 mm wide and drawn at final
    size (PDF and SVG: 1 unit = 1 pt; PNG at 300 and 600 pixels per inch, tagged as such),
    its height set by a fixed row pitch. Beside it, share_figure_values.csv lists every drawn
    number as the table's own text with its results-table id, and share_figure_note.txt
    records the font, the size and the digests of the input and the outputs. All of it is
    rendered into a temporary directory and copied over only once every check has passed,
    so a failed run leaves the figure directory as it was.

    Run:  julia --project=. scripts/share_figure.jl [--table <path>]
          (--help prints the options and exits before any package is loaded)
=#

const REPO = normpath(joinpath(@__DIR__, ".."))
const DEFAULT_TABLE = joinpath(REPO, "dat", "figure", "share_by_setting.csv")

const USAGE = """
Usage: julia --project=. scripts/share_figure.jl [options]

Draws the share-by-setting panel from dat/figure/share_by_setting.csv into the directory
\$LNFINDER_FIGDIR names. That variable must be set and the directory must exist; nothing is
written anywhere else.

Options:
  --table <path>   draw this copy of the table instead (the same columns and rows)
  -h, --help       print this text and exit

Exit status: 0 when the panel was written; 1 on a command-line error, an unset or missing
figure directory, or a table that fails a check.
"""

# --help costs nothing: the packages below take seconds to load.
if abspath(PROGRAM_FILE) == (@__FILE__) && any(a -> a in ("-h", "--help"), ARGS)
    print(USAGE)
    exit(0)
end

using CSV, Dates, Printf, SHA

# ---------------------------------------------------------------------------
# The look. Sizes are in pt at final size.
# ---------------------------------------------------------------------------

# Colours as RGB fractions: the renderer is loaded only to draw, so it makes its own colour
# values from these when it does.
const INK  = (0.0, 0.0, 0.0)                              # all text; the lanthanide-type series
const GREY = (0x7F / 255, 0x7F / 255, 0x7F / 255)         # #7F7F7F the calcium-type series
const BLUE = (0x00 / 255, 0x72 / 255, 0xB2 / 255)         # #0072B2, only as the wash of a "**" row
const RULE = (0xBF / 255, 0xBE / 255, 0xB6 / 255)         # #BFBEB6 the rule above all usable taxa
const BAND_ALPHA = 0.10                                   # opacity of that wash
const REF_LN_ALPHA = 0.45                                 # the lanthanide-type reference line
const REF_CA_ALPHA = 0.65                                 # the calcium-type reference line (dashed)
const REF_LW = 0.5

const PT_PER_MM = 72 / 25.4
const W_MM = 100.0
# Makie sizes a figure in whole units, here pt: the largest whole width within 100 mm.
const W_FIG_PT = floor(Int, W_MM * PT_PER_MM)
const PAD = 2.0                       # figure padding on every side
const FS_ROW = 9.0                    # row titles
const FS_SECTION = 8.5                # HABITAT, CHEMISTRY (bold)
const FS_N = 7.5                      # the n column
const FS_TICK = 8.0                   # tick labels
const FS_AXIS = 8.5                   # axis title
const FS_KEY = 8.0                    # the key of the two series
const FS_MARK = 9.0                   # "*" and "**" beside the rows; bold, as the asterisk is small
const MARK_FONT = :bold
const T_INSET = 1.5                   # row titles start this far inside their column
const T_GAP = 3.0                     # at least this much space after the longest title
const N_GAP = 3.0                     # at least this much space before the widest n
const N_PAD = 2.5                     # n values end this far left of the plot's left spine
const M_PAD = 2.0                     # marks start this far right of the plot
const LW = 0.8                        # interval lines
const MS = 5.4                        # markersize of the points; Makie draws its circle smaller
                                      # than its markersize, about 3.8 pt across here
const OPEN_STROKE = 0.75              # stroke of the open (calcium-type) circle
const XLIM = (0.0, 28.0)              # every drawn value must lie inside (checked)
const XTICKS = 0:5:25
const PNG_DPIS = (300, 600)

# The row axis counts in rows: 1 unit is one row pitch, and y falls downwards.
const PITCH = 16.0                    # pt per row
const DODGE = 0.21                    # half the distance between a row's two series
const CAP = 0.12                      # half the length of an interval's end-cap
const HEADER_STEP = 0.95              # a section label to its first row
const SECTION_GAP = 0.30              # extra space before CHEMISTRY
const RULE_GAP = 0.30                 # extra space around the rule above all usable taxa
const MARK_DY = -1.8                  # pt; lowers the raised asterisk glyph onto the row's centre

const SECTION_LABELS = ("HABITAT", "CHEMISTRY")
const XLABEL = "Taxa with a predicted methanol/ethanol-family\nPQQ-dependent dehydrogenase (%)"
const LN_KEY = "lanthanide-type (Asp-x-Asp)"
const CA_KEY = "calcium-type (Asp-x-Ala/Thr/Ser)"

const ARIAL_DIR = "C:/Windows/Fonts"

"""
    house_fonts(dir = ARIAL_DIR) -> (fonts, name)

Arial when `dir` holds its regular, bold and italic faces, which is the face the panel was
designed in. Otherwise TeX Gyre Heros, the Helvetica-like face that ships with Makie, so the
panel still draws, with slightly different glyph widths; the note records which was used.
"""
function house_fonts(dir::AbstractString = ARIAL_DIR)
    reg, bold, ital = (joinpath(dir, f) for f in ("arial.ttf", "arialbd.ttf", "ariali.ttf"))
    all(isfile, (reg, bold, ital)) && return (; regular = reg, bold = bold, italic = ital), "Arial"
    return (; regular = "TeX Gyre Heros Makie", bold = "TeX Gyre Heros Makie Bold",
            italic = "TeX Gyre Heros Makie Italic"),
           "TeX Gyre Heros (the face Makie ships; Arial was not found)"
end

# ---------------------------------------------------------------------------
# The table.
# ---------------------------------------------------------------------------

const TABLE_COLUMNS = (:order, :section, :row_label, :setting_key, :n, :ln_k, :ln_share,
                       :ln_lo, :ln_hi, :ca_k, :ca_share, :ca_lo, :ca_hi, :crude_or,
                       :crude_lo, :crude_hi, :crude_status, :decision, :mark, :source_ids)

const ALL_SECTION = "ALL"

"""
The rows this panel draws, in drawing order: (section, row title, setting, has a decision).
Freshwater and Marine split Aquatic descriptively and have no decision; the all-usable-taxa
row is the reference, so it has neither a decision nor a setting of its own, and its
setting_key is not checked.
"""
const LAYOUT = (("HABITAT",   "Plant-associated",  "Host-plant",    true),
                ("HABITAT",   "Terrestrial",       "Terrestrial",   true),
                ("HABITAT",   "Freshwater",        "Freshwater",    false),
                ("HABITAT",   "Marine",            "Marine",        false),
                ("HABITAT",   "Anthropogenic",     "Anthropogenic", true),
                ("HABITAT",   "Animal-associated", "Host-animal",   true),
                ("CHEMISTRY", "Saline",            "Hypersaline",   true),
                ("CHEMISTRY", "Anoxic",            "Anoxic",        true),
                ("CHEMISTRY", "Thermal",           "Thermal",       true),
                ("CHEMISTRY", "Cold",              "Cold",          true),
                ("CHEMISTRY", "Alkaline",          "Alkaline",      true),
                (ALL_SECTION, "All usable taxa",   "",              false))

# The three statuses an odds-ratio interval can have against 1, as the results table writes
# them. "at 1 within MC error" is a bound whose Monte Carlo interval contains 1: the
# bootstrap cannot tell which side of 1 it is on, so it earns no mark.
const EXCLUDES = "excludes 1"
const INCLUDES = "includes 1"
const AT1 = "at 1 within MC error"

"""
Where each value of a row was copied from: the results-table id is prefix * setting * suffix,
the setting as the results table names it. The values table names these ids, so every drawn
number can be found in the results table.
"""
const ID_FORMS = (n        = ("E1.TC.", ".n"),
                  ln_k     = ("E1.TC.", ".k"),
                  ln_share = ("E1.TC.", ".share.fboot"),
                  ca_k     = ("E1.CA.", ".k"),
                  ca_share = ("E1.CA.", ".share.fboot"),
                  crude    = ("B1.TC.", ".crude.fboot"),
                  decision = ("F1.", ".decision"))

cell(x) = x === missing ? "" : String(x)

"""
    read_table(path) -> Vector{NamedTuple}

Every cell as the text the file holds, "" when empty. Nothing is converted here: the values
table copies this text, so no number is reformatted on its way to it. The columns must be
TABLE_COLUMNS in that order. CSV.jl only warns about a row with a field too many (it widens
the table, which the column check refuses) or too few (it pads the row with empty cells;
source_ids is the last column and the id check refuses a row without it).
"""
function read_table(path::AbstractString)
    isfile(path) || error("no table at $(shown_path(path))")
    f = CSV.File(path; types = String, strict = true)
    cols = Tuple(propertynames(f))
    cols == TABLE_COLUMNS ||
        error("the columns of $(shown_path(path)) are $(join(cols, ",")), where this panel " *
              "needs $(join(TABLE_COLUMNS, ","))")
    return [NamedTuple{TABLE_COLUMNS}(Tuple(cell(r[c]) for c in TABLE_COLUMNS)) for r in f]
end

"`path` relative to the clone when it lies inside it, so a message names no home directory."
shown_path(path::AbstractString) =
    within(path, REPO) ? replace(relpath(abspath(path), REPO), '\\' => '/') : String(path)

"The number a cell holds, or `nothing` when it holds no finite number."
number(s::AbstractString) = (v = tryparse(Float64, s); v !== nothing && isfinite(v) ? v : nothing)

"The number a cell holds; for use after `table_problems` has found none."
num(s::AbstractString) = something(number(s))

"""
    find_id(r, kind) -> (id, setting, problem)

The one id in the row's source_ids of the form ID_FORMS[kind] and the setting it names, with
`problem` set (and `id` empty) when there is none, more than one, or one that names another
setting than the row's.
"""
function find_id(r, kind::Symbol)
    pre, suf = getfield(ID_FORMS, kind)
    ids = filter(!isempty, strip.(split(r.source_ids, ';')))
    hits = [String(i) for i in ids
            if startswith(i, pre) && endswith(i, suf) && length(i) > length(pre) + length(suf)]
    form = pre * "<setting>" * suf
    isempty(hits) && return "", "", "source_ids names no id of the form $form"
    length(hits) == 1 ||
        return "", "", "source_ids names $(length(hits)) ids of the form $form: $(join(hits, ", "))"
    id = only(hits)
    named = String(chop(id; head = length(pre), tail = length(suf)))
    r.section == ALL_SECTION || named == r.setting_key ||
        return "", "", "$id names the setting '$named', not '$(r.setting_key)'"
    return id, named, nothing
end

"""
The id kinds a row must name: every row its counts and shares, a setting its crude odds
ratio, and a setting with a decision that decision.
"""
function id_kinds(r, decided::Bool)
    kinds = [:n, :ln_k, :ln_share, :ca_k, :ca_share]
    r.section == ALL_SECTION || push!(kinds, :crude)
    decided && push!(kinds, :decision)
    return kinds
end

"""
    expected_mark(crude_status, decision) -> String

"**" when the decision is 1, "*" when the crude interval excludes 1, "" otherwise. A
decision without an excluding crude interval is reported by `table_problems`, not marked.
"""
expected_mark(crude_status::AbstractString, decision::AbstractString) =
    number(decision) == 1.0 ? "**" : crude_status == EXCLUDES ? "*" : ""

"""
    table_problems(rows) -> Vector{String}

Every way the table fails to be this panel's table or fails to agree with itself, one line
each, prefixed with the check that found it (layout, count, share, axis, odds ratio,
decision, mark, ids). Empty when the table can be drawn. Every row is checked even after a
problem is found, so one run reports everything that needs fixing.
"""
function table_problems(rows)
    out = String[]
    length(rows) == length(LAYOUT) ||
        push!(out, "layout: the table has $(length(rows)) rows; this panel draws $(length(LAYOUT))")
    for (i, (r, (sec, title, setting, decided))) in enumerate(zip(rows, LAYOUT))
        bad(check, msg) = push!(out, "$check: row $i ('$(r.row_label)'): $msg")

        # layout: the row is the one this panel draws at this position
        tryparse(Int, r.order) == i || bad("layout", "order is '$(r.order)', not $i")
        r.section == sec || bad("layout", "section is '$(r.section)', not '$sec'")
        r.row_label == title || bad("layout", "the title is '$(r.row_label)', not '$title'")
        sec == ALL_SECTION || r.setting_key == setting ||
            bad("layout", "setting_key is '$(r.setting_key)', not '$setting'")

        # counts: whole numbers, with k at most n
        counts = Dict{Symbol,Float64}()
        for c in (:n, :ln_k, :ca_k)
            v = number(getfield(r, c))
            if v === nothing || v < 0 || !isinteger(v)
                bad("count", "$c is '$(getfield(r, c))', not a whole number")
            else
                counts[c] = v
            end
        end
        get(counts, :n, 1.0) > 0 || bad("count", "n is 0")

        # shares: 100 k / n, inside the interval and inside the axis
        for (k, share, lo, hi) in ((:ln_k, :ln_share, :ln_lo, :ln_hi),
                                   (:ca_k, :ca_share, :ca_lo, :ca_hi))
            vals = [number(getfield(r, c)) for c in (share, lo, hi)]
            if any(isnothing, vals)
                bad("share", "$share, $lo and $hi must be numbers: '$(getfield(r, share))', " *
                             "'$(getfield(r, lo))', '$(getfield(r, hi))'")
                continue
            end
            s, l, h = vals
            l <= s <= h || bad("share", "$share $s lies outside its interval [$l, $h]")
            if haskey(counts, k) && haskey(counts, :n)
                counts[k] <= counts[:n] ||
                    bad("count", "$k $(Int(counts[k])) exceeds n $(Int(counts[:n]))")
                counts[:n] > 0 && !isapprox(s, 100 * counts[k] / counts[:n]; rtol = 1e-4) &&
                    bad("share", "$share $s is not 100 $k / n = $(100 * counts[k] / counts[:n])")
            end
            all(v -> XLIM[1] <= v <= XLIM[2], vals) ||
                bad("axis", "$share, $lo or $hi lies outside the axis limits $XLIM")
        end

        # the crude odds ratio and its status, which decide "*"
        if sec == ALL_SECTION
            for c in (:crude_or, :crude_lo, :crude_hi, :crude_status, :decision, :mark)
                isempty(getfield(r, c)) ||
                    bad("layout", "$c is '$(getfield(r, c))'; all usable taxa are the " *
                                  "reference and carry none")
            end
        else
            o, l, h = (number(getfield(r, c)) for c in (:crude_or, :crude_lo, :crude_hi))
            st = r.crude_status
            if any(isnothing, (o, l, h)) || !(0 < l <= o <= h)
                bad("odds ratio", "the crude odds ratio '$(r.crude_or)' [$(r.crude_lo), " *
                                  "$(r.crude_hi)] is not a positive estimate inside its interval")
            elseif st == EXCLUDES
                (l > 1 || h < 1) ||
                    bad("odds ratio", "status '$st', but the interval [$l, $h] contains 1")
            elseif st == INCLUDES
                l <= 1 <= h ||
                    bad("odds ratio", "status '$st', but the interval [$l, $h] does not contain 1")
            end
            st in (EXCLUDES, INCLUDES, AT1) ||
                bad("odds ratio", "crude_status '$st' is none of '$EXCLUDES', '$INCLUDES', '$AT1'")
        end

        # the decision, which decides "**"
        if decided
            r.decision in ("0", "1") || number(r.decision) in (0.0, 1.0) ||
                bad("decision", "decision is '$(r.decision)', not 0 or 1")
            number(r.decision) == 1.0 && r.crude_status != EXCLUDES &&
                bad("decision", "the decision is 1 but the crude interval does not exclude 1: " *
                                "'**' without '*'")
        elseif sec != ALL_SECTION
            isempty(r.decision) ||
                bad("decision", "decision is '$(r.decision)'; this row has no decision of its own")
        end

        # the mark the table carries is the one its own status and decision give
        if sec != ALL_SECTION
            want = expected_mark(r.crude_status, r.decision)
            r.mark in ("", "*", "**") || bad("mark", "mark '$(r.mark)' is none of '', '*', '**'")
            r.mark == want ||
                bad("mark", "the table marks '$(r.mark)', where crude_status '$(r.crude_status)' " *
                            "and decision '$(r.decision)' give '$want'")
        end

        # every value names the results-table id it was copied from, all of one setting
        named = String[]
        for kind in id_kinds(r, decided)
            _, setting_named, problem = find_id(r, kind)
            problem === nothing ? push!(named, setting_named) : bad("ids", problem)
        end
        length(unique(named)) <= 1 ||
            bad("ids", "the ids name more than one setting: $(join(unique(named), ", "))")
    end
    return out
end

"""
    row_ids(r, decided) -> NamedTuple

The results-table id of each value of a row that has passed `table_problems`; "" for a
value the row does not have.
"""
function row_ids(r, decided::Bool)
    kinds = id_kinds(r, decided)
    get_id(kind) = kind in kinds ? first(find_id(r, kind)) : ""
    return NamedTuple{keys(ID_FORMS)}(Tuple(get_id(k) for k in keys(ID_FORMS)))
end

# ---------------------------------------------------------------------------
# The values table: every drawn number as the table's own text, with its id.
# ---------------------------------------------------------------------------

fmt_share(v) = @sprintf("%.1f", v)
"Odds ratios to two decimals; a bound that would print as 1.00 gets three, so it reads as not 1."
fmt_or(v) = (s = @sprintf("%.2f", v); s == "1.00" ? @sprintf("%.3f", v) : s)
fmt_int(n) = replace(string(round(Int, n)), r"(?<=\d)(?=(\d{3})+$)" => ",")
shown_interval(f, v, lo, hi) = string(f(num(v)), " [", f(num(lo)), ", ", f(num(hi)), "]")

const VALUE_COLUMNS = (:row_order, :row_label, :section, :setting_key, :series, :role, :drawn_as,
                       :source_id, :value, :lo, :hi, :status, :mark_criterion, :criterion_met,
                       :row_mark_drawn, :shown_text, :note)
const CRIT_STAR = "'*': crude family-bootstrap interval excludes 1"
const CRIT_DSTAR = "'**': the difference holds after adjusting for taxonomy (decision = 1)"

"""
    values_rows(rows) -> Vector{NamedTuple}

One line per drawn element, and per value that decides a mark: the two reference lines, then
row by row the n label, each series' estimate and interval and its count k, the crude odds
ratio behind "*" and the decision behind "**". value, lo and hi are the table's text,
unchanged; shown_text is the number as a legend would quote it. `rows` must have passed
`table_problems`.
"""
function values_rows(rows)
    out = NamedTuple{VALUE_COLUMNS, NTuple{length(VALUE_COLUMNS), String}}[]
    function add!(i, r; series = "", role, drawn_as = "", source_id = "", value = "", lo = "",
                  hi = "", status = "", criterion = "", met = "", shown = "", note = "")
        push!(out, NamedTuple{VALUE_COLUMNS}((string(i), r.row_label, r.section, r.setting_key,
                                              series, role, drawn_as, source_id, value, lo, hi,
                                              status, criterion, met, r.mark, shown, note)))
    end
    decided = Dict(i => LAYOUT[i][4] for i in eachindex(rows))
    ia = only(i for (i, r) in enumerate(rows) if r.section == ALL_SECTION)
    a, aid = rows[ia], row_ids(rows[ia], false)
    for (key, share, id, line) in ((LN_KEY, a.ln_share, aid.ln_share, "solid"),
                                   (CA_KEY, a.ca_share, aid.ca_share, "dashed"))
        add!(ia, a; series = key, role = "drawn: reference line",
             drawn_as = "vertical $line line at value, from the first habitat row to " *
                        "All usable taxa",
             source_id = id, value = share, shown = fmt_share(num(share)),
             note = "the point estimate only; its interval is drawn in the bottom row")
    end
    for (i, r) in enumerate(rows)
        ids = row_ids(r, decided[i])
        add!(i, r; role = "drawn: n label",
             drawn_as = "text '$(fmt_int(num(r.n)))' in the n column",
             source_id = ids.n, value = r.n, shown = fmt_int(num(r.n)))
        for (key, k, share, lo, hi, kid, sid, circle) in
                ((LN_KEY, r.ln_k, r.ln_share, r.ln_lo, r.ln_hi, ids.ln_k, ids.ln_share, "filled"),
                 (CA_KEY, r.ca_k, r.ca_share, r.ca_lo, r.ca_hi, ids.ca_k, ids.ca_share, "open"))
            add!(i, r; series = key, role = "drawn: estimate and 95% interval",
                 drawn_as = "$circle circle at value; line with end-caps from lo to hi",
                 source_id = sid, value = share, lo = lo, hi = hi,
                 shown = shown_interval(fmt_share, share, lo, hi))
            add!(i, r; series = key, role = "not drawn: taxa with the site (k)", source_id = kid,
                 value = k, shown = fmt_int(num(k)), note = "the numerator of the share")
        end
        r.section == ALL_SECTION && continue
        drawn = isempty(r.mark) ? "no mark" :
                "'$(r.mark)' in the right-margin column, level with the lanthanide-type point"
        add!(i, r; series = LN_KEY, role = "mark basis: crude odds ratio (not drawn)",
             drawn_as = drawn, source_id = ids.crude, value = r.crude_or, lo = r.crude_lo,
             hi = r.crude_hi, status = r.crude_status, criterion = CRIT_STAR,
             met = r.crude_status == EXCLUDES ? "yes" : "no",
             shown = shown_interval(fmt_or, r.crude_or, r.crude_lo, r.crude_hi),
             note = r.crude_status == AT1 ? "a bound is at 1 within Monte Carlo error: no '*'" : "")
        add!(i, r; series = LN_KEY, role = "mark basis: decision (not drawn)",
             drawn_as = r.mark == "**" ? drawn * "; the row is shaded" : drawn,
             source_id = ids.decision, value = r.decision, criterion = CRIT_DSTAR,
             met = number(r.decision) == 1.0 ? "yes" : "no", shown = r.decision,
             note = decided[i] ? "" :
                    "a descriptive split of Aquatic: no decision of its own, so at most '*'")
    end
    return out
end

# ---------------------------------------------------------------------------
# The plan of rows: positions only, no renderer.
# ---------------------------------------------------------------------------

"""
    row_plan(rows) -> NamedTuple

Positions on the row axis. `items` holds, top to bottom, each section label and its rows as
(kind, label, y, index), `index` pointing into `rows` (0 for a section label); then the
all-usable-taxa row below the rule at `y_rule`. `ylims` is the visible range of the row axis.
"""
function row_plan(rows)
    items = NamedTuple{(:kind, :label, :y, :index), Tuple{Symbol, String, Float64, Int}}[]
    y = 0.0
    for sec in SECTION_LABELS
        sec == SECTION_LABELS[2] && (y -= SECTION_GAP)
        push!(items, (kind = :section, label = sec, y = y, index = 0))
        y -= HEADER_STEP
        for (i, r) in enumerate(rows)
            r.section == sec || continue
            push!(items, (kind = :row, label = r.row_label, y = y, index = i))
            y -= 1.0
        end
    end
    y_rule = y + 0.5 - RULE_GAP / 2
    y -= RULE_GAP
    ia = only(i for (i, r) in enumerate(rows) if r.section == ALL_SECTION)
    push!(items, (kind = :row, label = rows[ia].row_label, y = y, index = ia))
    return (items = items, y_rule = y_rule, ylims = (y - 0.62, 0.45))
end

# ---------------------------------------------------------------------------
# Drawing. Everything here takes the renderer as `mk`, which is loaded only when a panel is
# drawn, so including this file for its checks never pays for it.
# ---------------------------------------------------------------------------

"""
    cairomakie() -> Module

The renderer, loaded at the moment it is needed.
"""
cairomakie() = Core.eval(@__MODULE__, :(import CairoMakie; CairoMakie))

"Width in pt of one line of text at its final size (the font's advance widths)."
text_width(mk, fonts, s, face::Symbol, fs) =
    Float64(mk.Makie.text_bb(s, mk.Makie.to_font(getfield(fonts, face)), Float32(fs)).widths[1])

"Column widths (pt) from the widest text each column holds; the plot takes the rest of the width."
function column_widths(tw, plan, nlabels)
    titles = [p.label for p in plan.items if p.kind == :row]
    wt = max(maximum(tw(t, :regular, FS_ROW) for t in titles),
             maximum(tw(s, :bold, FS_SECTION) for s in SECTION_LABELS)) + T_INSET + T_GAP
    wn = maximum(tw(s, :regular, FS_N) for s in nlabels) + N_GAP + N_PAD
    wm = tw("**", MARK_FONT, FS_MARK) + M_PAD + 1.0
    return (title = wt, n = wn, mark = wm)
end

"An estimate with its 95% interval along x at row position y."
function interval!(mk, ax, est, lo, hi, y; color, filled)
    segs = [mk.Point2f(lo, y), mk.Point2f(hi, y),
            mk.Point2f(lo, y - CAP), mk.Point2f(lo, y + CAP),
            mk.Point2f(hi, y - CAP), mk.Point2f(hi, y + CAP)]
    mk.linesegments!(ax, segs; color = color, linewidth = LW)
    mk.scatter!(ax, [mk.Point2f(est, y)]; marker = :circle, markersize = MS,
                color = filled ? color : mk.RGBf(1, 1, 1), strokecolor = color,
                strokewidth = filled ? 0.0 : OPEN_STROKE)
    return nothing
end

"""
    draw_panel(mk, fonts, rows; final_size = nothing) -> (fig, info)

With `final_size = nothing` the plot row is fixed at the row pitch, every column is fixed and
the figure is fitted to the layout: the measuring pass. With `final_size = (w, h)` in whole pt
the figure has that size, and the plot column and row take the space the others leave: the
final pass. `render_panel` runs both, so the height follows from the pitch while the width
is exactly W_FIG_PT.
"""
function draw_panel(mk, fonts, rows; final_size = nothing)
    ink, grey, blue, rule = (mk.RGBf(c...) for c in (INK, GREY, BLUE, RULE))
    plan = row_plan(rows)
    ylo, yhi = plan.ylims
    prow = [p for p in plan.items if p.kind == :row]
    yof(p, series) = series == :ln ? p.y + DODGE : p.y - DODGE
    tw(s, face, fs) = text_width(mk, fonts, s, face, fs)

    # n labels first: they set the width of the n column
    nl = [fmt_int(num(r.n)) for r in rows]
    cw = column_widths(tw, plan, vcat(nl, ["n"]))
    pw0 = W_FIG_PT - 2PAD - cw.title - cw.n - cw.mark

    fig = mk.Figure(size = final_size === nothing ? (W_FIG_PT, 200) : final_size, fontsize = FS_ROW,
                    fonts = fonts, figure_padding = PAD, backgroundcolor = :white)
    axT = mk.Axis(fig[1, 1]; limits = (0, 1, ylo, yhi))
    axN = mk.Axis(fig[1, 2]; limits = (0, 1, ylo, yhi))
    axM = mk.Axis(fig[1, 4]; limits = (0, 1, ylo, yhi))
    for ax in (axT, axN, axM)
        mk.hidedecorations!(ax); mk.hidespines!(ax)
    end
    axP = mk.Axis(fig[1, 3]; limits = (XLIM..., ylo, yhi), xticks = XTICKS,
                  xlabel = XLABEL, xlabelsize = FS_AXIS, xlabelpadding = 3, xlabelcolor = ink,
                  xticklabelsize = FS_TICK, xticklabelpad = 1.5, xticklabelcolor = ink,
                  xticksize = 2.5, xtickwidth = 0.5, xtickcolor = ink,
                  xgridvisible = false, ygridvisible = false, yticksvisible = false,
                  yticklabelsvisible = false, ylabelvisible = false,
                  rightspinevisible = false, topspinevisible = false, spinewidth = 0.5,
                  leftspinecolor = ink, bottomspinecolor = ink)
    axes = (axT, axN, axP, axM)

    # under everything else: the wash behind a "**" row and the rule above all usable taxa
    for p in prow
        rows[p.index].mark == "**" || continue
        for ax in axes
            mk.hspan!(ax, p.y - 0.5, p.y + 0.5; color = (blue, BAND_ALPHA))
        end
    end
    for ax in axes
        mk.hlines!(ax, [plan.y_rule]; color = rule, linewidth = 0.5)
    end

    # the reference lines: the two shares among all usable taxa, from the first row down
    allp = only(p for p in prow if rows[p.index].section == ALL_SECTION)
    a = rows[allp.index]
    ytop, ybot = prow[1].y + 0.5, allp.y - 0.5
    mk.linesegments!(axP, [mk.Point2f(num(a.ln_share), ytop), mk.Point2f(num(a.ln_share), ybot)];
                     color = (ink, REF_LN_ALPHA), linewidth = REF_LW)
    mk.linesegments!(axP, [mk.Point2f(num(a.ca_share), ytop), mk.Point2f(num(a.ca_share), ybot)];
                     color = (grey, REF_CA_ALPHA), linewidth = REF_LW, linestyle = :dash)

    # rows: title, n, the two intervals, the mark
    tx = T_INSET / cw.title
    for p in prow
        r = rows[p.index]
        mk.text!(axT, tx, p.y; text = p.label, align = (:left, :center), fontsize = FS_ROW,
                 color = ink)
        mk.text!(axN, 1.0, p.y; text = nl[p.index], align = (:right, :center), fontsize = FS_N,
                 color = ink, offset = (-N_PAD, 0))
        interval!(mk, axP, num(r.ln_share), num(r.ln_lo), num(r.ln_hi), yof(p, :ln);
                  color = ink, filled = true)
        interval!(mk, axP, num(r.ca_share), num(r.ca_lo), num(r.ca_hi), yof(p, :ca);
                  color = grey, filled = false)
        isempty(r.mark) && continue
        mk.text!(axM, 0.0, yof(p, :ln); text = r.mark, align = (:left, :center), fontsize = FS_MARK,
                 font = MARK_FONT, color = ink, offset = (M_PAD, MARK_DY))
    end

    # section labels, left-aligned with the row titles; the n column's header
    for p in plan.items
        p.kind == :section || continue
        mk.text!(axT, tx, p.y; text = p.label, align = (:left, :center), fontsize = FS_SECTION,
                 font = :bold, color = ink)
    end
    mk.text!(axN, 1.0, plan.items[1].y; text = "n", align = (:right, :center), fontsize = FS_N,
             font = :italic, color = ink, offset = (-N_PAD, 0))

    # the key of the two series, one line, left-aligned with the row titles; the reference
    # lines and the intervals are defined in the caption, not here
    els = Any[mk.MarkerElement(marker = :circle, color = ink, markersize = MS),
              mk.MarkerElement(marker = :circle, color = :white, strokecolor = grey,
                               strokewidth = OPEN_STROKE, markersize = MS)]
    mk.Legend(fig[2, 1:4], els, [LN_KEY, CA_KEY];
              orientation = :horizontal, nbanks = 1, framevisible = false, labelsize = FS_KEY,
              labelcolor = ink, patchsize = (6.0f0, 6.5f0), patchlabelgap = 2.5, colgap = 10,
              padding = (0.0f0, 0.0f0, 0.0f0, 0.0f0), margin = (0.0f0, 0.0f0, 0.0f0, 0.0f0),
              alignmode = mk.Outside(T_INSET - 0.5, 0, 0, 0), halign = :left, valign = :top,
              tellwidth = false)

    # layout: fixed side columns; the measuring pass fixes the plot column and row and fits
    # the figure to them, the final pass gives the plot what the final size leaves
    mk.colsize!(fig.layout, 1, mk.Fixed(cw.title))
    mk.colsize!(fig.layout, 2, mk.Fixed(cw.n))
    mk.colsize!(fig.layout, 4, mk.Fixed(cw.mark))
    for c in 1:3
        mk.colgap!(fig.layout, c, 0)
    end
    mk.rowgap!(fig.layout, 1, 5)
    if final_size === nothing
        mk.colsize!(fig.layout, 3, mk.Fixed(pw0))
        mk.rowsize!(fig.layout, 1, mk.Fixed((yhi - ylo) * PITCH))
        mk.resize_to_layout!(fig)
    else
        mk.colsize!(fig.layout, 3, mk.Auto())
        mk.rowsize!(fig.layout, 1, mk.Auto())
    end
    isdefined(mk.Makie, :update_state_before_display!) && mk.Makie.update_state_before_display!(fig)
    bb = axP.layoutobservables.computedbbox[]
    pw = Float64(bb.widths[1])
    pitch = Float64(bb.widths[2]) / (yhi - ylo)

    # text that must fit its column: nothing may be clipped
    for p in plan.items
        w = p.kind == :section ? tw(p.label, :bold, FS_SECTION) : tw(p.label, :regular, FS_ROW)
        w + T_INSET <= cw.title - 1.0 || error("'$(p.label)' does not fit the title column")
    end
    for s in nl
        tw(s, :regular, FS_N) + N_PAD <= cw.n - 1.0 || error("n '$s' does not fit the n column")
    end
    tw("**", MARK_FONT, FS_MARK) + M_PAD <= cw.mark || error("'**' does not fit the mark column")
    xcentre = PAD + cw.title + cw.n + pw / 2
    for line in split(XLABEL, '\n')
        half = tw(line, :regular, FS_AXIS) / 2
        (xcentre - half >= PAD && xcentre + half <= PAD + cw.title + cw.n + pw + cw.mark) ||
            error("axis-title line '$line' would run past the panel")
    end

    size_pt = fig.scene.viewport[].widths
    return fig, (size_pt = (Float64(size_pt[1]), Float64(size_pt[2])), pitch = pitch, columns = cw)
end

"""
    render_panel(mk, rows, stage) -> NamedTuple

Measure, draw at W_FIG_PT by the measured height, check the size and the pitch, and save the
panel into `stage`. Returns what the note records.
"""
function render_panel(mk, rows, stage::AbstractString)
    fonts, fontname = house_fonts()
    _, measured = draw_panel(mk, fonts, rows)
    h = round(Int, measured.size_pt[2])
    fig, info = draw_panel(mk, fonts, rows; final_size = (W_FIG_PT, h))
    info.size_pt == (Float64(W_FIG_PT), Float64(h)) ||
        error("the panel measures $(info.size_pt) pt, not ($W_FIG_PT, $h)")
    abs(info.pitch / PITCH - 1) <= 0.02 ||
        error("the row pitch is $(info.pitch) pt, more than 2% from its target of $PITCH pt")
    for ext in ("pdf", "svg")
        mk.save(joinpath(stage, "$FIGURE_BASE.$ext"), fig; pt_per_unit = 1)
    end
    for dpi in PNG_DPIS
        f = joinpath(stage, "$FIGURE_BASE.$(dpi)dpi.png")
        mk.save(f, fig; px_per_unit = dpi / 72)
        set_png_dpi!(f, dpi)
    end
    return (font = fontname, size_pt = info.size_pt, pitch = info.pitch,
            renderer = "CairoMakie $(pkgversion(mk)); Makie $(pkgversion(mk.Makie))")
end

# ---------------------------------------------------------------------------
# PNG resolution tag. A PNG carries its pixels per metre in a pHYs chunk; tagged with the
# resolution it was rendered at, it opens at its true 100 mm width rather than at whatever
# the reader assumes.
# ---------------------------------------------------------------------------

const CRC_TABLE = let t = Vector{UInt32}(undef, 256)
    for n in 0:255
        c = UInt32(n)
        for _ in 1:8
            c = (c & 0x00000001) != 0 ? (0xEDB88320 ⊻ (c >> 1)) : (c >> 1)
        end
        t[n + 1] = c
    end
    t
end

"The CRC-32 a PNG chunk carries over its type and data."
function crc32_png(data::AbstractVector{UInt8})
    c = 0xFFFFFFFF
    for x in data
        c = CRC_TABLE[((c ⊻ x) & 0xFF) + 1] ⊻ (c >> 8)
    end
    return c ⊻ 0xFFFFFFFF
end

be32(x::UInt32) = UInt8[(x >> 24) & 0xFF, (x >> 16) & 0xFF, (x >> 8) & 0xFF, x & 0xFF]
u32(b, i) = (UInt32(b[i]) << 24) | (UInt32(b[i + 1]) << 16) |
            (UInt32(b[i + 2]) << 8) | UInt32(b[i + 3])
const PNG_SIGNATURE = UInt8[0x89, 0x50, 0x4E, 0x47, 0x0D, 0x0A, 0x1A, 0x0A]

"Position of the pHYs chunk before the image data of the PNG bytes `b`, or nothing."
function phys_position(b::AbstractVector{UInt8})
    b[1:min(8, end)] == PNG_SIGNATURE || error("not a PNG file")
    pos = 9
    while pos + 7 <= length(b)
        typ = String(b[pos + 4:pos + 7])
        typ == "pHYs" && return pos
        typ == "IDAT" && break
        pos += 12 + Int(u32(b, pos))
    end
    return nothing
end

"""
    set_png_dpi!(path, dpi) -> Int

Rewrite the pHYs chunk of the PNG at `path` to `dpi`, in pixels per metre (unit 1), with its
CRC, and return the pixels per metre written. Stops when the file has no pHYs chunk before
its image data rather than writing an untagged figure.
"""
function set_png_dpi!(path::AbstractString, dpi)
    b = read(path)
    pos = phys_position(b)
    pos === nothing && error("$(basename(path)): no pHYs chunk before the image data")
    u32(b, pos) == 9 || error("$(basename(path)): a pHYs chunk of length $(u32(b, pos))")
    ppm = round(UInt32, dpi / 0.0254)
    b[pos + 8:pos + 16] = vcat(be32(ppm), be32(ppm), UInt8[0x01])
    b[pos + 17:pos + 20] = be32(crc32_png(b[pos + 4:pos + 16]))
    write(path, b)
    return Int(ppm)
end

"The (x, y) pixels per metre and unit a PNG's pHYs chunk records, or nothing without one."
function png_tag(path::AbstractString)
    b = read(path)
    pos = phys_position(b)
    pos === nothing && return nothing
    return (Int(u32(b, pos + 8)), Int(u32(b, pos + 12)), Int(b[pos + 16]))
end

# ---------------------------------------------------------------------------
# Where the outputs go.
# ---------------------------------------------------------------------------

const FIGURE_BASE = "share_figure"
const VALUES_FILE = "share_figure_values.csv"
const NOTE_FILE = "share_figure_note.txt"
const FIGURE_FILES = Tuple(vcat(["$FIGURE_BASE.pdf", "$FIGURE_BASE.svg"],
                                ["$FIGURE_BASE.$(d)dpi.png" for d in PNG_DPIS]))
const OUTPUT_NAMES = (FIGURE_FILES..., VALUES_FILE, NOTE_FILE)

"""
    canonical(path) -> String

`path` absolute, with `.` and `..` resolved and links resolved through its nearest existing
ancestor, so a path that does not exist yet is spelled the way its existing parent is. On
Windows it is lowercased, as the filesystem ignores case.
"""
function canonical(path::AbstractString)
    p = normpath(abspath(path))
    rest = String[]
    while !ispath(p) && dirname(p) != p
        pushfirst!(rest, basename(p))
        p = dirname(p)
    end
    q = rstrip(normpath(joinpath(ispath(p) ? realpath(p) : p, rest...)), ['/', '\\'])
    return Sys.iswindows() ? lowercase(q) : q
end

"""
    within(path, dir) -> Bool

Whether `path` is `dir` or lies under it, both made `canonical`, so that no spelling of a
directory under dat/ passes for another.
"""
function within(path::AbstractString, dir::AbstractString)
    a, b = canonical(path), canonical(dir)
    return a == b || startswith(a, b * Base.Filesystem.path_separator)
end

"""
    figure_dir(env = ENV) -> String

The directory LNFINDER_FIGDIR names. There is no default: a figure written to a guessed
place is a figure nobody finds, or one that lands among the inputs. So an unset variable, a
directory that does not exist (this script never creates one) and a directory under dat/,
which holds inputs, are each refused by name.
"""
function figure_dir(env = ENV)
    d = strip(get(env, "LNFINDER_FIGDIR", ""))
    isempty(d) &&
        error("LNFINDER_FIGDIR is not set. Set it to the directory the panel should be " *
              "written to; this script writes nowhere else and has no default.")
    isdir(d) ||
        error("LNFINDER_FIGDIR names '$d', which is not an existing directory; " *
              "this script never creates one")
    within(d, joinpath(REPO, "dat")) &&
        error("LNFINDER_FIGDIR names a directory under dat/, which holds inputs; " *
              "figure files are never written there")
    return abspath(d)
end

sha(path) = bytes2hex(open(sha256, path))

"""
    check_staged(stage, names)

Stops unless the staging directory holds exactly `names`, none of them empty: a render that
left an output out, or wrote one nobody declared, publishes nothing.
"""
function check_staged(stage::AbstractString, names)
    staged, want = sort(readdir(stage)), sort(collect(names))
    staged == want ||
        error("the run staged $(join(staged, ", ")) where it should have staged " *
              "$(join(want, ", ")); nothing was written")
    for f in staged
        filesize(joinpath(stage, f)) > 0 || error("$f was staged empty; nothing was written")
    end
    return nothing
end

"""
    publish!(stage, figdir) -> Vector{String}

Copy the staged outputs into `figdir`, overwriting earlier outputs of the same names and
touching nothing else there. Nothing is copied unless the staged set is exactly
OUTPUT_NAMES; each copy must be byte-identical to its render.
"""
function publish!(stage::AbstractString, figdir::AbstractString)
    check_staged(stage, OUTPUT_NAMES)
    written = String[]
    for f in sort(readdir(stage))
        src, dst = joinpath(stage, f), joinpath(figdir, f)
        cp(src, dst; force = true)
        sha(dst) == sha(src) || error("$f differs from its render after copying")
        push!(written, dst)
    end
    return written
end

"""
    write_note(path, table, rows, info, stage)

The run's record: when, with what, in which font and at which size, and the digests of the
table it read and of every output beside the note. It names files, never locations.
"""
function write_note(path::AbstractString, table::AbstractString, rows, info,
                    stage::AbstractString)
    w, h = info.size_pt
    marked = [r.row_label * " " * r.mark * (r.mark == "**" ? " (shaded)" : "")
              for r in rows if !isempty(r.mark)]
    open(path, "w") do io
        println(io, "share_figure.jl, ", Dates.format(now(), "yyyy-mm-ddTHH:MM:SS"),
                " (local clock)")
        println(io, "julia ", VERSION, "; ", info.renderer, "; CSV ", pkgversion(CSV))
        println(io, "font: ", info.font)
        println(io, "table: ", basename(table), "  sha256 ", sha(table),
                within(table, DEFAULT_TABLE) ? "" : "  (given with --table)")
        println(io, @sprintf("size: %.1f x %.1f mm (%d x %d pt); ", w / PT_PER_MM, h / PT_PER_MM,
                             round(Int, w), round(Int, h)),
                @sprintf("row pitch %.2f pt (target %.1f pt); %d rows", info.pitch, PITCH,
                         length(rows)))
        println(io, "marks: ", isempty(marked) ? "none" : join(marked, "; "))
        println(io, "outputs (sha256):")
        for f in (FIGURE_FILES..., VALUES_FILE)
            println(io, "  ", sha(joinpath(stage, f)), "  ", f)
        end
    end
    return path
end

# ---------------------------------------------------------------------------
# The run.
# ---------------------------------------------------------------------------

"""
    parse_args(args) -> NamedTuple

`--table <path>` and `--help`; anything else is an error.
"""
function parse_args(args)
    table, help, i = DEFAULT_TABLE, false, 1
    while i <= length(args)
        a = args[i]
        if a in ("-h", "--help")
            help = true
        elseif a == "--table"
            i < length(args) || error("--table needs a path")
            table = args[i + 1]
            i += 1
        else
            error("unknown argument '$a'")
        end
        i += 1
    end
    return (table = table, help = help)
end

"""
    run_figure(opt; env, render, io) -> Int

Resolve the figure directory, read and check the table, then render into a temporary
directory, write the values and the note beside the panel, and publish. `render(rows, stage)`
replaces the renderer when given; otherwise the renderer is loaded here and called in the
latest world.
"""
function run_figure(opt; env = ENV, render = nothing, io::IO = stdout)
    figdir = figure_dir(env)
    rows = read_table(opt.table)
    problems = table_problems(rows)
    isempty(problems) ||
        error("$(shown_path(opt.table)) fails $(length(problems)) check(s); nothing was written:\n  " *
              join(problems, "\n  "))
    println(io, "share_figure.jl")
    println(io, "  table   ", shown_path(opt.table), "  sha256 ", sha(opt.table))
    println(io, "  figdir  ", figdir)
    stage = mktempdir()
    try
        CSV.write(joinpath(stage, VALUES_FILE), values_rows(rows))
        info = render === nothing ? Base.invokelatest(render_panel, cairomakie(), rows, stage) :
                                    render(rows, stage)
        check_staged(stage, (FIGURE_FILES..., VALUES_FILE))   # the note digests exactly these
        write_note(joinpath(stage, NOTE_FILE), opt.table, rows, info, stage)
        println(io, @sprintf("  panel   %.1f x %.1f mm, font %s", info.size_pt[1] / PT_PER_MM,
                             info.size_pt[2] / PT_PER_MM, info.font))
        for r in rows
            isempty(r.mark) || println(io, "  mark    ", r.mark, "  ", r.row_label)
        end
        for f in publish!(stage, figdir)
            println(io, "wrote ", f)
        end
    finally
        rm(stage; recursive = true, force = true)
    end
    return 0
end

"""
    main(args; env, render, io, err) -> Int

The command line: strict options, then one run. A command-line error or a failed check
prints its message and returns 1.
"""
function main(args; env = ENV, render = nothing, io::IO = stdout, err::IO = stderr)
    opt = try
        parse_args(args)
    catch e
        e isa ErrorException || rethrow()
        println(err, "share_figure.jl: ", e.msg, "\n")
        print(err, USAGE)
        return 1
    end
    if opt.help
        print(io, USAGE)
        return 0
    end
    try
        return run_figure(opt; env = env, render = render, io = io)
    catch e
        e isa ErrorException || rethrow()
        println(err, "share_figure.jl: ", e.msg)
        return 1
    end
end

# Everything above is definitions: including this file runs nothing.
if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
