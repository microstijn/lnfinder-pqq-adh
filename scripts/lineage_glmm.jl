#=
    lineage_glmm.jl -- how a setting relates to carrying a lanthanide-type enzyme once the
    taxonomy is held fixed: the Mantel-Haenszel ladder, the per-phylum odds ratios and
    their between-phylum heterogeneity, and the decomposed taxonomic GLMM.

    WHAT A SETTING IS. One of five habitat types or one of five chemistry flags. A habitat
    setting compares the usable taxa whose single habitat type it is with every other usable
    taxon. A taxon whose habitat call is a tie that names the setting is dropped from that
    setting's frame: it is neither clearly exposed nor clearly not. A chemistry flag is
    non-exclusive and drops nobody. A usable taxon is a pool taxon of the primary
    configuration that has a phylum and a habitat type other than Food/substance or
    Lab-medium; the deposit holds 5,381 of them, and a load that finds another number
    stops, because it is not reading the data set the analysis was run on.

    THE TAXONOMY. Every taxon carries a label at five ranks: the deposit's phylum, then the
    NCBI class, order, family and genus beneath it. Each label is the full path from the
    phylum down, so two genera with one name in different families never share a stratum.

    THREE MODES.
      cheap  <rule>[,<rule>...]       for every setting, the crude odds ratio (Woolf) and the
                                      Mantel-Haenszel odds ratio within phylum, class, order,
                                      family and genus (Robins-Breslow-Greenland interval);
                                      the per-phylum odds ratios, pooled DerSimonian-Laird
                                      with a Hartung-Knapp interval. Seconds.
      glmm   <rule>:<setting>[,...]   one decomposed GLMM per job, written as one part. A fit
                                      takes ten minutes to an hour. A job whose part already
                                      exists is skipped, so several processes can share one
                                      job list.
      merge  <rule>[,<rule>...]       a rule's parts as one table, with Benjamini-Hochberg q
                                      within each term over the settings present.

    THE DECOMPOSED GLMM. The exposure x of a taxon is split into
        w  = x - genus mean of x          within genus
        bg = genus mean - family mean     between the genera of one family
        bf = family mean                  between lineages, family level and above
    and  carrier ~ 1 + w + bg + bf + (1|phylum) + (1|class) + (1|order) + (1|family) + (1|genus)
    is fitted as a Bernoulli GLMM by MixedModels.jl with fast = true. Intervals are Wald
    intervals on that fit, per unit of each component; scripts/results_tables.py converts
    them to per standard deviation.

    INPUTS, under the data root ($LNFINDER_DATA, else dat/ in the clone):
      habitat/habitat_taxon_calls.csv   the deposit's habitat calls
      scan/uniform_scan_taxa.csv        carrier calls per rule, from scripts/uniform_scan.py;
                                        each carrier_<rule> column is a rule this script runs
      lineage/pool_lineage.csv          class to genus of every pool taxon, from
                                        scripts/lineage.py
    OUTPUTS, under <data root>/model/<rule>/:
      analysis_rows.csv, ladder.csv, per_phylum.csv, heterogeneity.csv      cheap
      parts/<setting>__decomposed.csv                                      glmm
      glmm.csv                                                             merge

    ITS OWN ENVIRONMENT. MixedModels and Distributions are not dependencies of the package,
    so this script runs in the pinned environment in scripts/lineage_glmm/, the one the
    published fits were made with. Including the file runs nothing and loads neither: what
    needs them sits behind the PROGRAM_FILE guards, and every function above those guards
    takes its quantiles as arguments. That is how the offline suite
    (test/test_lineage_glmm.jl) drives them in the package environment.

    Run, from the repository root:
      julia --project=scripts/lineage_glmm -e 'using Pkg; Pkg.instantiate()'
      julia --project=scripts/lineage_glmm scripts/lineage_glmm.jl cheap uniform_family_TC,uniform_family_NC,uniform_any,published
      julia --project=scripts/lineage_glmm scripts/lineage_glmm.jl glmm uniform_family_TC:Host-animal,uniform_family_TC:Cold
      julia --project=scripts/lineage_glmm scripts/lineage_glmm.jl merge uniform_family_TC
    The published table fitted all ten settings under uniform_family_TC, and Host-plant,
    Terrestrial and Host-animal under uniform_family_NC, uniform_any and published.
=#

using CSV, DataFrames, Statistics, Printf, Dates
using LinearAlgebra

const REPO = normpath(joinpath(@__DIR__, ".."))
include(joinpath(REPO, "src", "ModuleDataInputs.jl"))

const ISO = Set(["Food/substance", "Lab-medium"])
const HABITATS = ["Host-plant", "Terrestrial", "Aquatic", "Anthropogenic", "Host-animal"]
const CHEMS = ["Hypersaline", "Anoxic", "Thermal", "Cold", "Alkaline"]
const SETTINGS = vcat(HABITATS, CHEMS)
const LEVELS = [:P, :C, :O, :F, :G]
const LEVEL_NAME = Dict(:P => "phylum", :C => "class", :O => "order", :F => "family", :G => "genus")
const TERMS = ["w", "bg", "bf"]
const RE = "(1|P) + (1|C) + (1|O) + (1|F) + (1|G)"
"The number of usable taxa in the deposit the analysis was run on."
const EXPECTED_USABLE = 5381

s(x) = ismissing(x) ? "" : strip(string(x))

stamp(msg) = (println(Dates.format(now(), "HH:MM:SS"), "  ", msg); flush(stdout))

# ---- the usable taxa, with their carrier calls and their lineage ---------------------------

"""
    load_taxa(calls_path, carriers_path, lineage_path; expect = EXPECTED_USABLE) -> DataFrame

One row per usable taxon: its phylum, habitat type and chemistry flags from the habitat
calls, every `carrier_<rule>` column of the carrier table, and the nested labels `P` to
`G`. `expect = nothing` skips the count check, for a table that is not the deposit's.
"""
function load_taxa(calls_path, carriers_path, lineage_path; expect = EXPECTED_USABLE)
    calls = CSV.read(calls_path, DataFrame; stringtype = String, pool = false)
    calls = calls[(s.(calls.config) .== "primary") .& (s.(calls.in_pool) .== "true"), :]
    calls.ph = s.(calls.phylum); calls.ht = s.(calls.habitat_type); calls.chem = s.(calls.chemistry_flags)
    usable = calls[(calls.ph .!= "") .& (calls.ht .!= "") .& .!(in.(calls.ht, Ref(ISO))), :]
    expect === nothing || nrow(usable) == expect ||
        error("usable taxa: $(nrow(usable)), expected $(expect)")

    car = CSV.read(carriers_path, DataFrame)
    lin = CSV.read(lineage_path, DataFrame; stringtype = String, pool = false)
    d = innerjoin(select(usable, :taxid, :ph, :ht, :chem, :organism),
                  select(car, :taxid, r"^carrier_"), on = :taxid)
    d = innerjoin(d, select(lin, :taxid, :phylum => :dump_phylum, :class, :order, :family, :genus), on = :taxid)
    expect === nothing || nrow(d) == expect ||
        error("usable taxa with a carrier call and a lineage: $(nrow(d)), expected $(expect)")
    # The top rank is the deposit's phylum, the label every other table of the analysis uses;
    # the dump's own phylum is read but not used.
    d.P = d.ph
    d.C = d.P .* "/" .* d.class
    d.O = d.C .* "/" .* d.order
    d.F = d.O .* "/" .* d.family
    d.G = d.F .* "/" .* d.genus
    return d
end

# ---- exposure --------------------------------------------------------------------------------

"""
    exposure(df, setting) -> (keep, x)

Which rows of `df` are in the setting's frame, and the exposure of each kept row (1.0 or
0.0). Habitat ties that name the setting are dropped; a chemistry flag keeps every row.
"""
function exposure(df, setting)
    if setting in HABITATS
        tie_with = [occursin("|", h) && setting in split(h, "|") for h in df.ht]
        keep = .!tie_with
        x = Float64.(df.ht[keep] .== setting)
        return keep, x
    else
        keep = trues(nrow(df))
        x = Float64.([setting in split(c, "+") for c in df.chem])
        return keep, x
    end
end

"The setting's frame under one carrier rule, with `x` the exposure and `y` the carrier call."
function setting_frame(d, rule, setting)
    col = Symbol("carrier_" * rule)
    keep, x = exposure(d, setting)
    df = d[keep, :]; df.x = x; df.y = Float64.(df[!, col])
    return df
end

# ---- crude odds ratio (Woolf) and Mantel-Haenszel ladder (Robins-Breslow-Greenland) --------
# `z` is the 97.5% quantile of the standard normal.

"Crude odds ratio with a Woolf interval; 0.5 is added to every cell only when one is zero."
function crude(y, x, z)
    a = sum((x .== 1) .& (y .== 1)); b = sum((x .== 1) .& (y .== 0))
    c = sum((x .== 0) .& (y .== 1)); dd = sum((x .== 0) .& (y .== 0))
    if min(a, b, c, dd) == 0
        a, b, c, dd = a + 0.5, b + 0.5, c + 0.5, dd + 0.5
    end
    lor = log(a * dd / (b * c)); se = sqrt(1 / a + 1 / b + 1 / c + 1 / dd)
    return exp(lor), exp(lor - z * se), exp(lor + z * se)
end

"""
    mh(y, x, g, z) -> (or, lo, hi, strata, taxa_in_strata)

Mantel-Haenszel odds ratio over the strata `g`, with the Robins-Breslow-Greenland interval.
A stratum with ad + bc = 0 carries no information and is not counted. NaN when either sum
is zero.
"""
function mh(y, x, g, z)
    cells = Dict{String,Vector{Float64}}()
    for i in eachindex(y)
        v = get!(cells, g[i], zeros(4))
        v[1 + 2 * (1 - Int(x[i])) + (1 - Int(y[i]))] += 1      # a b c d
    end
    R = S = PR = PSQR = QS = 0.0; nstrata = 0; ntaxa = 0
    for (_, v) in cells
        a, b, c, dd = v; n = a + b + c + dd
        r = a * dd / n; sv = b * c / n
        r + sv == 0 && continue
        nstrata += 1; ntaxa += Int(n)
        P = (a + dd) / n; Q = (b + c) / n
        R += r; S += sv; PR += P * r; PSQR += P * sv + Q * r; QS += Q * sv
    end
    (R == 0 || S == 0) && return (NaN, NaN, NaN, nstrata, ntaxa)
    or = R / S
    se = sqrt(PR / (2R^2) + PSQR / (2R * S) + QS / (2S^2))
    return (or, or * exp(-z * se), or * exp(z * se), nstrata, ntaxa)
end

# ---- between-phylum heterogeneity: DerSimonian-Laird + Hartung-Knapp -----------------------

"""
    per_phylum(y, x, P, z)

A Woolf odds ratio for every phylum with at least 20 taxa at each exposure level and at
least 5 carriers, in phylum order.
"""
function per_phylum(y, x, P, z)
    out = NamedTuple[]
    for p in sort(unique(P))
        i = P .== p
        n1 = sum(x[i] .== 1); n0 = sum(x[i] .== 0); k = sum(y[i])
        (n1 >= 20 && n0 >= 20 && k >= 5) || continue
        a = sum((x[i] .== 1) .& (y[i] .== 1)); b = n1 - a
        c = sum((x[i] .== 0) .& (y[i] .== 1)); dd = n0 - c
        hal = min(a, b, c, dd) == 0
        a, b, c, dd = hal ? (a + 0.5, b + 0.5, c + 0.5, dd + 0.5) : (a, b, c, dd)
        lor = log(a * dd / (b * c)); v = 1 / a + 1 / b + 1 / c + 1 / dd
        push!(out, (phylum = p, n_exposed = n1, n_unexposed = n0, carriers = k, a = a, c = c,
                    or = exp(lor), lo = exp(lor - z * sqrt(v)), hi = exp(lor + z * sqrt(v)),
                    lor = lor, var = v, haldane = hal))
    end
    return out
end

"""
    re_meta(pp, t975, chisq_ccdf)

DerSimonian-Laird pool of the per-phylum log odds ratios, with a Hartung-Knapp interval.
`t975(df)` is the 97.5% quantile of Student's t and `chisq_ccdf(df, x)` the upper tail of
chi-squared. Fewer than two phyla give NaN throughout.
"""
function re_meta(pp, t975, chisq_ccdf)
    k = length(pp)
    k < 2 && return (k = k, re = NaN, lo = NaN, hi = NaN, Q = NaN, pQ = NaN, I2 = NaN, tau = NaN)
    y = [r.lor for r in pp]; v = [r.var for r in pp]; w = 1 ./ v
    fe = sum(w .* y) / sum(w); Q = sum(w .* (y .- fe) .^ 2)
    tau2 = max(0.0, (Q - (k - 1)) / (sum(w) - sum(w .^ 2) / sum(w)))
    ws = 1 ./ (v .+ tau2); mu = sum(ws .* y) / sum(ws)
    hk = sum(ws .* (y .- mu) .^ 2) / ((k - 1) * sum(ws)); t = t975(k - 1)
    return (k = k, re = exp(mu), lo = exp(mu - t * sqrt(hk)), hi = exp(mu + t * sqrt(hk)),
            Q = Q, pQ = chisq_ccdf(k - 1, Q), I2 = Q > 0 ? max(0.0, (Q - (k - 1)) / Q) : 0.0,
            tau = sqrt(tau2))
end

# ---- the GLMM's covariates, its Wald rows and the q of the merge ---------------------------

"""
    decompose(df) -> DataFrame

`df` with the genus and family means of `x` joined on (`xg`, `xf`) and the three
components `w`, `bg` and `bf`, which add up to `x`.
"""
function decompose(df)
    gm = combine(groupby(df, :G), :x => mean => :xg); fm = combine(groupby(df, :F), :x => mean => :xf)
    df = leftjoin(leftjoin(df, gm, on = :G), fm, on = :F)
    df.w = df.x .- df.xg; df.bg = df.xg .- df.xf; df.bf = df.xf
    return df
end

"""
    wald_rows(names, coefnames, b, se, z, normal_ccdf)

The odds ratio, Wald interval, z and two-sided p of each named coefficient; a name the fit
does not carry gives NaN.
"""
function wald_rows(names, coefnames, b, se, z, normal_ccdf)
    rows = NamedTuple[]
    for t in names
        j = findfirst(==(t), coefnames)
        j === nothing && (push!(rows, (term = t, or = NaN, lo = NaN, hi = NaN, z = NaN, p = NaN)); continue)
        zt = b[j] / se[j]
        push!(rows, (term = t, or = exp(b[j]), lo = exp(b[j] - z * se[j]), hi = exp(b[j] + z * se[j]),
                     z = zt, p = 2 * normal_ccdf(abs(zt))))
    end
    return rows
end

"Benjamini-Hochberg q-values, in the order of `p`."
function bh(p)
    n = length(p); o = sortperm(p); q = similar(p)
    prev = 1.0
    for (rank, i) in Iterators.reverse(enumerate(o))
        prev = min(prev, p[i] * n / rank); q[i] = prev
    end
    return q
end

# ---- the three modes -------------------------------------------------------------------------

"""
    run_cheap(d, rules, outroot; z, t975, chisq_ccdf)

Writes `analysis_rows.csv`, `ladder.csv`, `per_phylum.csv` and `heterogeneity.csv` under
`outroot/<rule>/` for every rule, over all ten settings.
"""
function run_cheap(d, rules, outroot; z, t975, chisq_ccdf)
    for rule in rules
        col = Symbol("carrier_" * rule)
        out = joinpath(outroot, rule); mkpath(out)
        CSV.write(joinpath(out, "analysis_rows.csv"),
                  select(d, :taxid, :P, :C, :O, :F, :G, :ht, :chem, col => :carrier))
        ladder = DataFrame(); pph = DataFrame(); het = DataFrame()
        for setting in SETTINGS
            df = setting_frame(d, rule, setting)
            n, ncar, nexp = nrow(df), Int(sum(df.y)), Int(sum(df.x))
            o, l, h = crude(df.y, df.x, z)
            push!(ladder, (rule = rule, setting = setting, level = "crude", or = o, lo = l, hi = h,
                           strata = 1, taxa_in_strata = n, n = n, carriers = ncar, exposed = nexp))
            for lv in LEVELS
                o, l, h, ns, nt = mh(df.y, df.x, df[!, lv], z)
                push!(ladder, (rule = rule, setting = setting, level = LEVEL_NAME[lv], or = o, lo = l, hi = h,
                               strata = ns, taxa_in_strata = nt, n = n, carriers = ncar, exposed = nexp))
            end
            pp = per_phylum(df.y, df.x, df.P, z)
            for r in pp
                push!(pph, (rule = rule, setting = setting, phylum = r.phylum, n_exposed = r.n_exposed,
                            n_unexposed = r.n_unexposed, carriers = r.carriers, or = r.or, lo = r.lo, hi = r.hi,
                            haldane = r.haldane))
            end
            mm = re_meta(pp, t975, chisq_ccdf)
            push!(het, (rule = rule, setting = setting, k = mm.k, re_or = mm.re, lo = mm.lo, hi = mm.hi,
                        Q = mm.Q, pQ = mm.pQ, I2 = mm.I2, tau = mm.tau))
        end
        CSV.write(joinpath(out, "ladder.csv"), ladder)
        CSV.write(joinpath(out, "per_phylum.csv"), pph)
        CSV.write(joinpath(out, "heterogeneity.csv"), het)
        stamp("cheap parts written for $rule")
    end
end

"""
    run_glmm(d, jobs, outroot; fitter, z, normal_ccdf)

Fits one decomposed GLMM per `<rule>:<setting>` job and writes its three term rows to
`outroot/<rule>/parts/<setting>__decomposed.csv`. `fitter(df)` fits the model and returns
`(coefnames, coef, stderror, sigmas, singular, loglik)`, `sigmas` keyed by "P" to "G". A
fit that throws is recorded as three NaN rows with the error in `status`, so a failure is
a row in the table and not a missing setting.
"""
function run_glmm(d, jobs, outroot; fitter, z, normal_ccdf)
    for job in jobs
        rule, setting = split(job, ":")
        rule, setting = String(rule), String(setting)
        setting in SETTINGS || error("unknown setting $setting")
        out = joinpath(outroot, rule, "parts"); mkpath(out)
        dest = joinpath(out, "$(setting)__decomposed.csv")
        isfile(dest) && (stamp("skip $job: already done"); continue)
        df = setting_frame(d, rule, setting)
        n, ncar, nexp = nrow(df), Int(sum(df.y)), Int(sum(df.x))
        df = decompose(df)
        stamp("start $job  n=$n carriers=$ncar exposed=$nexp")
        res = DataFrame()
        t = @elapsed begin
            try
                m = fitter(df)
                sg = m.sigmas
                for r in wald_rows(TERMS, m.coefnames, m.coef, m.stderror, z, normal_ccdf)
                    push!(res, (rule = rule, setting = setting, model = "decomposed", term = r.term, or = r.or,
                                lo = r.lo, hi = r.hi, z = r.z, p = r.p, n = n, carriers = ncar, exposed = nexp,
                                singular = m.singular, sd_P = get(sg, "P", NaN), sd_C = get(sg, "C", NaN),
                                sd_O = get(sg, "O", NaN), sd_F = get(sg, "F", NaN), sd_G = get(sg, "G", NaN),
                                loglik = m.loglik, fast = true, status = "ok"))
                end
            catch e
                @warn "fit failed" job exception = e
                for tm in TERMS
                    push!(res, (rule = rule, setting = setting, model = "decomposed", term = tm, or = NaN,
                                lo = NaN, hi = NaN, z = NaN, p = NaN, n = n, carriers = ncar, exposed = nexp,
                                singular = missing, sd_P = NaN, sd_C = NaN, sd_O = NaN, sd_F = NaN, sd_G = NaN,
                                loglik = NaN, fast = true, status = "failed: " * sprint(showerror, e)[1:min(end, 200)]))
                end
            end
        end
        res.seconds = fill(round(t, digits = 1), nrow(res))
        CSV.write(dest * ".part", res); mv(dest * ".part", dest; force = true)
        stamp("done  $job in $(round(t, digits = 1)) s")
    end
end

"""
    rules_without_parts(rules, outroot) -> Vector{String}

The rules among `rules` that have nothing to merge: no `outroot/<rule>/parts/` directory, or
one holding no `*__decomposed.csv`. The merge mode refuses on any of them before it writes.
"""
function rules_without_parts(rules, outroot)
    has_parts(dir) = isdir(dir) && any(f -> endswith(f, "__decomposed.csv"), readdir(dir))
    return [String(rule) for rule in rules if !has_parts(joinpath(outroot, rule, "parts"))]
end

"""
    run_merge(rules, outroot)

Concatenates `outroot/<rule>/parts/*__decomposed.csv` into `outroot/<rule>/glmm.csv`, with
the Benjamini-Hochberg q of each term over the settings whose fit gave a p (`q_over` says
how many), sorted by setting and term. The q is over the parts present, so a merge of fewer
parts than the archived table holds gives other q values.
"""
function run_merge(rules, outroot)
    lacking = rules_without_parts(rules, outroot)
    isempty(lacking) || error("no fitted parts to merge for $(join(lacking, ", ")) under $outroot")
    for rule in rules
        dir = joinpath(outroot, rule, "parts")
        files = filter(f -> endswith(f, "__decomposed.csv"), readdir(dir; join = true))
        g = reduce(vcat, [CSV.read(f, DataFrame) for f in files]; cols = :union)
        g.q = fill(NaN, nrow(g))
        g.q_over = fill(0, nrow(g))
        for grp in groupby(g, :term)
            ok = .!isnan.(grp.p)
            grp.q[ok] = bh(grp.p[ok]); grp.q_over .= count(ok)
        end
        sort!(g, [:setting, :term])
        CSV.write(joinpath(outroot, rule, "glmm.csv"), g)
        stamp("merged $(length(files)) settings for $rule")
    end
end

const USAGE = """
usage: julia --project=scripts/lineage_glmm scripts/lineage_glmm.jl <mode> <jobs>
  cheap <rule>[,<rule>...]
  glmm  <rule>:<setting>[,<rule>:<setting>...]
  merge <rule>[,<rule>...]
Reads and writes under the data root (\$LNFINDER_DATA, else dat/ in the clone)."""

"The three inputs of the cheap and glmm modes, under the data root."
function input_paths(root)
    return (calls = joinpath(root, "habitat", "habitat_taxon_calls.csv"),
            carriers = joinpath(root, "scan", "uniform_scan_taxa.csv"),
            lineage = joinpath(root, "lineage", "pool_lineage.csv"))
end

"""
    main(args; quantiles, fitter)

`quantiles` carries `z`, `t975`, `chisq_ccdf` and `normal_ccdf`, and `fitter` fits one
model; the program supplies both from Distributions and MixedModels.
"""
function main(args; quantiles, fitter)
    if length(args) != 2 || !(args[1] in ("cheap", "glmm", "merge"))
        println(stderr, USAGE)
        exit(2)
    end
    mode, jobs = args[1], String.(split(args[2], ","))
    root = DataInputs.data_root()
    outroot = joinpath(root, "model")
    if mode == "merge"
        # The merge reads only the fitted parts, so a root without them is refused by name here,
        # not left to fail inside the read.
        lacking = rules_without_parts(jobs, outroot)
        if !isempty(lacking)
            println(stderr, "missing input (the fitted parts): no model/<rule>/parts/<setting>__decomposed.csv ",
                    "for ", join(lacking, ", "), "\n  looked under: ", outroot,
                    "\n  the glmm mode writes them, and the archived data set carries them; set ",
                    "\$LNFINDER_DATA to the data root that holds them")
            exit(1)
        end
        run_merge(jobs, outroot)
        return
    end
    paths = input_paths(root)
    for (what, p) in pairs(paths)
        isfile(p) || (println(stderr, "missing input ($what): $p\n  set \$LNFINDER_DATA to the data root that holds it"); exit(1))
    end
    d = load_taxa(paths.calls, paths.carriers, paths.lineage)
    rules = mode == "cheap" ? jobs : unique(String(first(split(j, ":"))) for j in jobs)
    for rule in rules
        "carrier_" * rule in names(d) || error("no column carrier_$rule in $(paths.carriers)")
    end
    if mode == "cheap"
        run_cheap(d, jobs, outroot; z = quantiles.z, t975 = quantiles.t975, chisq_ccdf = quantiles.chisq_ccdf)
    else
        # One BLAS thread per process: the fits are run several processes at a time, and the
        # published parts were fitted this way.
        BLAS.set_num_threads(1)
        run_glmm(d, jobs, outroot; fitter = fitter, z = quantiles.z, normal_ccdf = quantiles.normal_ccdf)
    end
end

# ---- the program: MixedModels and Distributions are loaded only here -----------------------

if abspath(PROGRAM_FILE) == @__FILE__
    using MixedModels, StatsModels, Distributions
end

"The quantiles and tail probabilities the modes take, from Distributions."
program_quantiles() = (z = quantile(Normal(), 0.975),
                       t975 = df -> quantile(TDist(df), 0.975),
                       chisq_ccdf = (df, x) -> ccdf(Chisq(df), x),
                       normal_ccdf = x -> ccdf(Normal(), x))

"""
    fit_decomposed(df)

The decomposed GLMM of one setting frame, fast = true, every rank a random intercept
with the Grouping pseudo-contrast. The formula is built from text at run time, so that
StatsModels' macro is only needed once the program has loaded it.
"""
function fit_decomposed(df)
    f = eval(Meta.parse("@formula(y ~ 1 + w + bg + bf + $RE)"))
    m = fit(MixedModel, f, df, Bernoulli(); contrasts = Dict(l => Grouping() for l in LEVELS),
            fast = true, progress = false)
    return (coefnames = coefnames(m), coef = coef(m), stderror = stderror(m),
            sigmas = Dict(string(k) => only(v) for (k, v) in pairs(m.σs)),
            singular = issingular(m), loglik = loglikelihood(m))
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS; quantiles = program_quantiles(), fitter = fit_decomposed)
end
