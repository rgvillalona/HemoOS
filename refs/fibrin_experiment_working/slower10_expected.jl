# The report that `scripts/fibrin_experiment.jl slower=10` is expected to write, put together
# before that run. It runs no simulation.
#
#   julia --project=. refs/fibrin_experiment_working/slower10_expected.jl
#
# Why it can be written beforehand is in refs/fibrin_slower_prediction.md, section 3. In short:
#   - at the two higher releases the slower model is the same computation as the model of the
#     first run at a tenth of the release, so those eight rows are the first run's rows at the
#     two lower releases, figure for figure;
#   - at the lowest release, where the first run had no gel at 25, 50 and 100 1/s, a slower
#     model has none either;
#   - at 10 1/s and the lowest release no gel is expected (an estimate, the one open row).
#
# Two things are done. First the saved report of the first run is rebuilt from its own twelve
# rows with the script's own functions and compared with the file, line for line: that shows
# the rows are read rightly here and that the script still prints what it printed then. Then
# the expected report is written to slower10_expected.txt beside this file.
const FIBRIN_EXPERIMENT_NO_RUN = true
include(joinpath(@__DIR__, "..", "..", "scripts", "fibrin_experiment.jl"))

const HERE = @__DIR__
const FIRST = joinpath(HERE, "runs", "fibrin_experiment.txt")
num(s) = s == "-" ? NaN : parse(Float64, s)

"The twelve rows, the grid, the thrombin figures and the end-of-channel list of a saved report."
function read_report(path)
    lines = readlines(path)
    g = match(r"^grid (\d+) by (\d+) cells of ([\d.]+) by ([\d.]+) um$", lines[findfirst(startswith("grid "), lines)])
    nx, ny, dx, dy = parse(Int, g[1]), parse(Int, g[2]), parse(Float64, g[3]), parse(Float64, g[4])
    i = findfirst(startswith("Table. "), lines) + 3
    rows = Dict{Tuple{Float64,Float64},Any}()
    while !startswith(lines[i], "  (\"at\"")
        f = split(strip(lines[i]), r"\s{2,}")
        length(f) == 11 || error("a row of the table does not have eleven fields: " * lines[i])
        open_at = split(f[10], " at ")
        rows[(parse(Float64, f[1]), parse(Float64, f[2]))] =
            (seen = String(f[3]), t_gel = num(f[4]), g_stretch = num(f[5]), g_near = num(f[6]), top_near = num(f[7]),
             t_close = num(f[8]), flow = num(f[9]), narrow_um = num(open_at[1]),
             narrow_at = length(open_at) == 2 ? parse(Float64, open_at[2]) : NaN, reads = String(f[11]))
        i += 1
    end
    t = lines[findfirst(startswith("Thrombin alone"), lines) + 1]
    thr = Dict(parse(Float64, m[1]) => parse(Float64, m[2]) for m in eachmatch(r"shear ([\d.]+): ([\d.]+)", t))
    e = findfirst(startswith("Runs in which gel"), lines)
    ends = Set((parse(Float64, m[1]), parse(Float64, m[2])) for m in eachmatch(r"shear ([\d.]+), (1e-\d+)", lines[e + 1]))
    (lines = lines, rows = rows, thr = thr, ends = ends, nx = nx, ny = ny, dx = dx, dy = dy)
end

"One entry of what `report` takes, from a row as printed."
entry(c, rep, s, f, row, ends) =
    (shear = s, flux = f, thr = rep.thr[s] * f / minimum(c.fluxes), t = isnan(row.t_close) ? c.t_end : row.t_close, t_gel = row.t_gel,
     t_close = row.t_close, flow = row.flow, g_stretch = row.g_stretch, g_near = row.g_near, g_all = row.g_near,
     top_near = row.top_near, top_all = row.top_near, narrow_um = row.narrow_um, narrow_at = row.narrow_at, ends = ends,
     wall_share = NaN, nx = rep.nx, ny = rep.ny, dx_um = rep.dx, dy_um = rep.dy, secs = 0.0)

"The lines of a report file, as `main` puts them together."
function text(c, res)
    out = String[]
    put(s...) = push!(out, string(s...))
    head(put, c, false)
    put("")
    report(put, c, res)
    tail(put)
    out
end

function main_expected()
    c = EXPERIMENT
    rep = read_report(FIRST)
    length(rep.rows) == 12 || error("the saved report does not have twelve rows")
    all(rep.rows[k].seen == c.seen[k] for k in keys(rep.rows)) || error("the saved report's experiment column is not the script's table")

    # 1. the first run's report from its own rows
    SLOWER[] = 1.0
    again = text(c, Dict(k => entry(c, rep, k[1], k[2], row, k in rep.ends) for (k, row) in rep.rows))
    differ = [i for i in 1:max(length(again), length(rep.lines)) if get(again, i, nothing) != get(rep.lines, i, nothing)]
    println("the first run's report, rebuilt from its own twelve rows by the script's functions: ",
            isempty(differ) ? string("the same as the saved file, all ", length(rep.lines), " lines") :
                              string("DIFFERS from the saved file at lines ", join(differ, ", ")))
    isempty(differ) || exit(1)

    # 2. the report expected with slower=10
    SLOWER[] = 10.0
    no_gel = (seen = "", t_gel = NaN, g_stretch = 0.0, g_near = 0.0, top_near = 0.0, t_close = NaN, flow = 100.0,
              narrow_um = c.H_um, narrow_at = NaN, reads = "no gel")
    res = Dict{Tuple{Float64,Float64},Any}()
    for s in c.shears
        # lowest release: no gel, and fibrin at the wall still rising at the end of the channel, as in the first run's runs without gel
        res[(s, c.fluxes[1])] = entry(c, rep, s, c.fluxes[1], no_gel, true)
        for j in 2:length(c.fluxes)       # the first run's row one release lower
            below = (s, c.fluxes[j - 1])
            res[(s, c.fluxes[j])] = entry(c, rep, s, c.fluxes[j], rep.rows[below], below in rep.ends)
        end
    end
    expect = text(c, res)
    path = joinpath(HERE, "slower10_expected.txt")
    open(path, "w") do io
        foreach(l -> println(io, l), expect)
    end
    println("wrote the report expected with slower=10: refs/fibrin_experiment_working/slower10_expected.txt (", length(expect), " lines)")
    println("  rows taken from the first run, one release lower: ", 4 * (length(c.fluxes) - 1), "; rows with no gel by argument: 3 (25, 50, 100 1/s); row that is an estimate: 1 (10 1/s, 1e-13)")
end

main_expected()
