# APS 2027: every number the abstract quotes, computed again from the result files, and the
# criteria, each marked as met or not and each labelled by when it was written: before the
# comparisons it judges, after a pilot, or after the design (a check added later).
#
#   julia --project=. scripts/aps_summary.jl          (seconds; reads results/aps_*.csv, writes results/aps_summary.txt)
#   julia --project=. scripts/aps_summary.jl quick    (from the quick versions of the result files, where they exist)
#
# The unit of replication is one draw: one set of vessel widths for a network, one set of shear
# rates for the vessel arrays. Where one draw gives several cases (the arrays: 4 spacings x 3 TF
# lengths of the same 16 shear draws; the networks: 3 TF lengths x 2 ways of counting of the same
# 64 width draws), the cases of a draw are not independent: the confidence intervals here resample
# whole draws (a cluster bootstrap), and the limits of agreement describe single cases.
using HemoOS

const RES = joinpath(@__DIR__, "..", "results")
quick = "quick" in ARGS
pick(name) = (q = joinpath(RES, replace(name, ".csv" => "_quick.csv")); quick && isfile(q) ? q : joinpath(RES, name))
function read_csv(path)
    lines = readlines(path)
    hdr = split(lines[1], ",")
    split_line(l) = (m = match(r"^\"([^\"]*)\",(.*)$", l); m === nothing ? split(l, ",") : vcat([m.captures[1]], split(m.captures[2], ",")))
    [Dict(zip(hdr, split_line(l))) for l in lines[2:end] if !isempty(strip(l))]
end
num(r, k) = parse(Float64, r[k])
const LINES = String[]
const VERDICTS = Tuple{String,Bool,Symbol}[]
say(s...) = (line = string(s...); println(line); push!(LINES, line))
# when each criterion was written: :before (before the comparisons it judges), :pilot (after a pilot of
# 200 draws that had shown the effect), :after (a check added after the design)
const WHEN = Dict(:before => "set before the comparisons", :pilot => "written after a pilot", :after => "added after the design")
verdict(label, ok, when) = (push!(VERDICTS, (label, ok, when)); say("  ", ok ? "MET      " : "NOT MET  ", "[", WHEN[when], "] ", label))
ptext(p) = p < 1e-4 ? "< 0.0001" : string("= ", round(p, sigdigits = 2))
f1(x) = fmt_fixed(x, 1)
f2(x) = fmt_fixed(x, 2)
f3(x) = fmt_fixed(x, 3)
msd(v) = (d = describe(v); string(f1(d.mean), " +/- ", f1(d.sd)))
ci1(ci) = string("[", f1(ci[1]), ", ", f1(ci[2]), "]")
ci2(ci) = string("[", f2(ci[1]), ", ", f2(ci[2]), "]")

# a generator of our own, as in the scripts, so that every interval reproduces on any machine
mutable struct Lcg; state::UInt64; end
function uniform!(g::Lcg)
    g.state = g.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    ((g.state >> 11) + 0.5) / 9007199254740992.0
end
function lcg(seed)
    g = Lcg(UInt64(seed))
    for _ in 1:20
        uniform!(g)
    end
    g
end

# Agreement of a fast rule with the full model over cases grouped in draws. Returns the bias (mean
# difference), its 95% cluster-bootstrap CI (whole draws resampled), the 95% limits of agreement
# (bias +/- 1.96 SD of the single differences) with cluster-bootstrap CIs, the share of cases
# within 5 points, and how many draws and cases there are.
function agreement(diff::Vector{Float64}, draw::Vector{Int}; reps = 10_000, seed = 1)
    ids = sort(unique(draw))
    groups = [diff[draw .== k] for k in ids]
    nd = length(ids)
    stats(v) = (m = sum(v) / length(v); s = sqrt(sum(abs2, v .- m) / (length(v) - 1)); (m, m - 1.96s, m + 1.96s))
    bias, lo, hi = stats(diff)
    g = lcg(seed)
    B = zeros(reps); LO = zeros(reps); HI = zeros(reps)
    for r in 1:reps
        v = Float64[]
        for _ in 1:nd
            append!(v, groups[min(nd, 1 + floor(Int, uniform!(g) * nd))])
        end
        B[r], LO[r], HI[r] = stats(v)
    end
    q(x) = (sample_quantile(x, 0.025), sample_quantile(x, 0.975))
    k5 = count(x -> abs(x) <= 5, diff)
    kd = count(g -> abs(sum(g) / length(g)) <= 5, groups)          # the design's wording: draws whose mean difference is within 5 points
    (bias = bias, bias_ci = q(B), lo = lo, lo_ci = q(LO), hi = hi, hi_ci = q(HI),
     within5 = 100 * k5 / length(diff), within5_ci = 100 .* wilson_ci(k5, length(diff)), draws = nd, cases = length(diff),
     within5_draws = 100 * kd / nd, within5_draws_ci = 100 .* wilson_ci(kd, nd))
end
agree_text(a) = string("bias ", f2(a.bias), " points ", ci2(a.bias_ci), "; limits of agreement ", f2(a.lo), " ", ci2(a.lo_ci), " to ", f2(a.hi), " ", ci2(a.hi_ci),
                       "; ", f1(a.within5), "% of ", a.cases, " cases within 5 points (", f1(a.within5_draws), "% of ", a.draws, " draws by their mean ",
                       ci1(a.within5_draws_ci), ", Wilson)")

say("HemoOS, APS 2027: the numbers of the abstract, from the result files, and the criteria (each labelled by when it was written)")
say("(", quick ? "quick result files where they exist" : "full result files", ")")
say("")

# ---------------------------------------------------------------------------------------------
say("A. Clot spread in the 2-D honeycomb of step 7 (results/aps_cascade.csv; 600 draws of the vessel widths, 3 sets of 200)")
c = read_csv(pick("aps_cascade.csv"))
key(r) = (parse(Int, r["set"]), parse(Int, r["draw"]))
function series(rows, mode, L)
    rs = sort([r for r in rows if r["mode"] == mode && num(r, "tf_length_um") == L]; by = key)
    [num(r, "blocked_pct") for r in rs]
end
names_c = Dict("alone" => "each vessel alone (January count)", "pressure" => "network, fixed pressure, clots together",
               "flow1" => "network, fixed flow, clots one by one", "flow" => "network, fixed flow, clots together",
               "pressure1" => "network, fixed pressure, clots one by one", "half" => "network, half the drop upstream, clots together")
# the paired comparisons network minus each vessel alone, with the seed and the 100,000 resamples of
# aps_cascade.jl part 3 (so the intervals are the ones printed there); the sign-flip p values quoted
# here (fixed flow, one by one, at 100 and 150 um) are one family for Holm's adjustment
pcA = Dict((mode, L) => paired_comparison(series(c, mode, L), series(c, "alone", L); reps = 100_000, seed = round(Int, L))
           for mode in ("pressure", "flow1") for L in (100.0, 150.0))
holmA = Dict(zip((100.0, 150.0), holm_adjust([pcA[("flow1", L)].p for L in (100.0, 150.0)])))
for L in (100.0, 150.0)
    say("  TF ", round(Int, L), " um, segments lost (% of the scored segments): mean +/- SD [95% bootstrap CI of the mean], n draws")
    for mode in ("alone", "pressure", "flow1")
        v = series(c, mode, L)
        say("    ", rpad(names_c[mode], 44), msd(v), " ", ci1(bootstrap_ci(v; seed = round(Int, L))), ", n = ", length(v))
    end
    for mode in ("pressure", "flow1")
        pc = pcA[(mode, L)]
        say("    paired, ", names_c[mode], " minus each vessel alone: ", f1(pc.mean_diff), " points ", ci1(pc.ci), "; higher in ", pc.higher, ", lower in ", pc.lower,
            ", equal in ", pc.equal, " of ", pc.n, mode == "flow1" ? string("; sign-flip p ", ptext(pc.p), " (Holm over the 2 quoted ", ptext(holmA[L]), ")") :
            " (cannot be negative: the first clots are in every final set)")
    end
end
say("  what the lost segments are, mean % of the scored segments: clotted (lost minus left without flow) / left without flow; paired, clotted minus each vessel alone")
function col(rows, mode, L, k)
    rs = sort([r for r in rows if r["mode"] == mode && num(r, "tf_length_um") == L]; by = key)
    [num(r, k) for r in rs]
end
# Shares of the 79 scored segments are whole numbers of segments. Differences of two shares are taken on
# the counts (a difference of two rounded percentages is not exactly zero when the counts are equal).
const NSCORED = 79
function segments(v)
    k = round.(Int, v .* NSCORED ./ 100)
    maximum(abs.(k .- v .* NSCORED ./ 100)) < 1e-6 || error("not a share of 79 segments")
    k
end
pct(k) = 100 .* k ./ NSCORED
clotted(mode, L) = pct(segments(col(c, mode, L, "blocked_pct")) .- segments(col(c, mode, L, "no_flow_pct")))
const LS_A = sort(unique(num.(c, "tf_length_um")))         # the TF lengths in the result file (the quick mode has fewer)
for L in filter(in(LS_A), [100.0, 150.0, 250.0]), mode in ("pressure", "flow1")
    cl = clotted(mode, L); nf = col(c, mode, L, "no_flow_pct")
    pc = paired_comparison(cl, pct(segments(col(c, "alone", L, "blocked_pct"))); seed = 9)
    say("    TF ", rpad(round(Int, L), 4), "um, ", rpad(names_c[mode], 44), f1(sum(cl) / length(cl)), " / ", f1(sum(nf) / length(nf)), "; clotted minus alone ",
        f1(pc.mean_diff), " ", ci1(pc.ci), " (", pc.higher, " higher, ", pc.lower, " lower, ", pc.equal, " equal)")
end
for L in filter(in(LS_A), [100.0, 150.0, 250.0])
    lostx = sum(series(c, "flow1", L) .- series(c, "alone", L)) / length(series(c, "alone", L))
    nfx = sum(col(c, "flow1", L, "no_flow_pct")) / length(col(c, "flow1", L, "no_flow_pct"))
    clx = sum(clotted("flow1", L) .- pct(segments(col(c, "alone", L, "blocked_pct")))) / length(clotted("flow1", L))
    say("    fixed flow, one by one, TF ", round(Int, L), " um: of the excess over each vessel alone (", f1(lostx), " points), ", f1(nfx), " are segments left without flow", clx >= 0 ? " and " : "; ",
        clx >= 0 ? string(f1(clx), " are clots beyond the January count") : string("there are ", f1(-clx), " points fewer clots than in the January count (segments that would clot are left without flow first)"))
end
say("    (so 'lost' is the measure: at a fixed total flow most of the excess is segments left without flow, but at 100 and 150 um there are also more clots)")
say("  criterion (H1; written after a pilot of 200 draws had shown the effect, so a confirmation, not a blind test): counting each vessel alone is an adequate shortcut for the twin only if the paired difference is within 5 points")
for L in (100.0, 150.0), mode in ("pressure", "flow1")
    pc = pcA[(mode, L)]
    verdict(string("H1 (shortcut not adequate), TF ", round(Int, L), " um, ", names_c[mode], ": network minus each vessel alone above 5 points (lower CI end ",
                   f2(pc.ci[1]), ")"), pc.ci[1] > 5, :pilot)
end
if any(r -> endswith(r["mode"], "_half"), c)
    say("  the lower bracket of step 4 (a segment is lost only below half its threshold; aps_cascade.jl part 7), paired on the same draws, % of the scored segments:")
    for L in (100.0, 150.0)
        a = series(c, "alone_half", L)
        for mode in ("pressure", "flow1")
            b = series(c, mode * "_half", L)
            pc = paired_comparison(b, a; seed = round(Int, L) + 3)
            say("    TF ", round(Int, L), " um, ", rpad(names_c[mode], 44), msd(b), " vs alone ", msd(a), "; difference ", f1(pc.mean_diff), " ", ci1(pc.ci),
                " (", pc.higher, " higher, ", pc.lower, " lower, ", pc.equal, " equal)")
        end
    end
end
say("")

# ---------------------------------------------------------------------------------------------
say("B. Two and three dimensions, 3 or 4 vessels per junction (results/aps_net3d.csv; 200 draws per network), TF 100 um, fixed pressure, clots together")
n3 = read_csv(pick("aps_net3d.csv"))
nets3 = unique([r["network"] for r in n3])
s3(net, mode, L) = [num(r, "blocked_pct") for r in sort([r for r in n3 if r["network"] == net && r["mode"] == mode && num(r, "tf_length_um") == L]; by = r -> parse(Int, r["draw"]))]
for (k, net) in enumerate(nets3)                     # the seeds of aps_net3d.jl, so the intervals are the ones printed there
    a = s3(net, "alone", 100.0); b = s3(net, "pressure", 100.0)
    pc = paired_comparison(b, a; seed = 100 + 10k)
    say("    ", rpad(net, 48), "alone ", msd(a), ", network ", msd(b), " ", ci1(bootstrap_ci(b; seed = 100 + k)), "; difference ", f1(pc.mean_diff), " ", ci1(pc.ci),
        "; ratio x", f2(sum(b) / sum(a)), "; n = ", length(b))
end
say("  fixed flow, clots one by one, network minus vessels alone at 100 um (paired; H1's criterion is a lower CI end above 5 points):")
for net in nets3
    a = s3(net, "alone", 100.0); b = s3(net, "flow1", 100.0)
    isempty(b) && continue
    pc = paired_comparison(b, a; seed = 14)
    say("    ", rpad(net, 48), f1(pc.mean_diff), " ", ci1(pc.ci), pc.ci[1] > 5 ? "" : "   <- not above 5 points")
end
function between(n1, n2)
    d = bootstrap_diff_ci(s3(n1, "pressure", 100.0), s3(n2, "pressure", 100.0); seed = 13)
    string(f1(d[1]), " points ", ci1((d[2], d[3])), d[2] <= 0 <= d[3] ? " (no detectable difference)" : "")
end
deg3_2d = "2-D, degree 3: honeycomb periodic across"; deg3_3d = "3-D, degree 3"; deg4 = "3-D, degree 4: diamond"; deg4m = "3-D, degree 4: diamond, matched shear spread"
if all(in(nets3), (deg3_2d, deg3_3d, deg4, deg4m))
    # The 2-D and the 3-D lattice have the same number of segments and aps_net3d.jl draws every network's widths
    # from the same seed, so draw p gives both networks the same multipliers: the pair is compared draw by draw.
    pc = paired_comparison(s3(deg3_3d, "pressure", 100.0), s3(deg3_2d, "pressure", 100.0); seed = 13)
    say("  3-D minus 2-D, both 3 vessels per junction, the same number of segments and the same width draws (paired): ", f1(pc.mean_diff), " points ", ci1(pc.ci), "; higher in ",
        pc.higher, ", lower in ", pc.lower, ", equal in ", pc.equal, " of ", pc.n, pc.ci[1] <= 0 <= pc.ci[2] ? " (no detectable difference)" : " (a difference)")
    Ls3 = sort(unique(num.(n3, "tf_length_um")))
    fam = [(L, m) for L in Ls3 for m in ("alone", "pressure", "flow1")]
    pcs3 = [paired_comparison(s3(deg3_3d, m, L), s3(deg3_2d, m, L); seed = round(Int, L)) for (L, m) in fam]
    adj3 = holm_adjust([x.p for x in pcs3])
    k3 = argmin(adj3)
    say("    at every TF length and drive (", length(fam), " paired comparisons, Holm-adjusted): the smallest adjusted p ", ptext(adj3[k3]), " (TF ", round(Int, fam[k3][1]), " um, ",
        names_c[fam[k3][2]], ", ", f1(pcs3[k3].mean_diff), " points); differences from ", f1(minimum(x.mean_diff for x in pcs3)), " to ", f1(maximum(x.mean_diff for x in pcs3)), " points")
    say("  unpaired differences of the network's losses (bootstrap CI of the difference of means; the diamond's draws are not matched to the lattice's):")
    say("    4 minus 3 vessels per junction (3-D; the diamond's shear rates as uneven as the lattice's): ", between(deg4m, deg3_3d))
    say("    4 minus 3 vessels per junction (3-D; the same width spread, so less uneven shear rates): ", between(deg4, deg3_3d))
end
say("")

# ---------------------------------------------------------------------------------------------
say("C. The twin's calculation at tumour scale (results/aps_scale.csv; 3-D lattice with 3 vessels per junction, segments 100 um long, TF 100 um)")
sc = read_csv(pick("aps_scale.csv"))
has_flow = haskey(sc[1], "lost_fixed_flow_pct")
for n in sort(unique(parse.(Int, [r["n"] for r in sc])))
    rs = [r for r in sc if parse(Int, r["n"]) == n]
    m(k) = sum(num(r, k) for r in rs) / length(rs)
    side_mm = n * 0.1
    seg = num(rs[1], "segments")
    say("    ", lpad(n, 3), "^3: ", lpad(round(Int, seg), 9), " segments, a cube about ", f1(side_mm), " mm (", f1(seg * 0.1 / side_mm^3), " mm of vessel per mm^3); ",
        length(rs), " draw(s), means")
    has_fmap = haskey(rs[1], "anoxic_default_fixed_flow_pct")
    say("          lost % (clots together at both drives): fixed pressure ", f1(m("lost_network_pct")), has_flow ? string(", fixed flow ", f1(m("lost_fixed_flow_pct"))) : "",
        ", each vessel alone ", f1(m("lost_january_pct")),
        "; anoxic % by distance (default / measured oxygen): all open ", f1(m("anoxic_default_open_pct")), " / ", f1(m("anoxic_measured_open_pct")),
        ", after the cascade at fixed pressure ", f1(m("anoxic_default_network_pct")), " / ", f1(m("anoxic_measured_network_pct")),
        has_fmap ? string(", at fixed flow ", f1(m("anoxic_default_fixed_flow_pct")), " / ", f1(m("anoxic_measured_fixed_flow_pct"))) : "",
        ", January ", f1(m("anoxic_default_january_pct")), " / ", f1(m("anoxic_measured_january_pct")))
    say("          seconds on one thread: flow solve ", f2(m("t_flow_s")), " (", round(Int, m("iterations")), " iterations), cascade at fixed pressure ", f1(m("t_cascade_s")),
        " (", round(Int, m("rounds")), " rounds)", has_flow ? string(", at fixed flow ", f1(m("t_fixed_flow_s"))) : "", ", January count ", f2(m("t_january_s")),
        ", one anoxic map ", f2(m("t_map_s")), "; the three stages (flow, cascade, one map): fixed pressure ", f1(m("t_flow_s") + m("t_cascade_s") + m("t_map_s")), " s",
        has_flow ? string(", fixed flow ", f1(m("t_flow_s") + m("t_fixed_flow_s") + m("t_map_s")), " s") : "")
end
if has_flow
    lf = num.(sc, "lost_fixed_flow_pct"); l0 = num.(sc, "lost_january_pct")
    say("  fixed flow, clots together, every network of every size (", length(sc), " networks): lost ", f1(minimum(lf)), "-", f1(maximum(lf)), "% against ", f1(minimum(l0)), "-", f1(maximum(l0)),
        "% each vessel alone (in the 2-D honeycomb of part A at 100 um: fixed flow, clots together ", f1(sum(series(c, "flow", 100.0)) / length(series(c, "flow", 100.0))),
        "%; one by one ", f1(sum(series(c, "flow1", 100.0)) / length(series(c, "flow1", 100.0))), "%)")
end
cpath = pick("aps_scale_coarse.csv")
isfile(cpath) || say("  (results/aps_scale_coarse.csv is missing: run scripts/aps_scale.jl again for the coarse grid in three dimensions)")
if isfile(cpath)
    say("  the coarse grid in three dimensions (cubic cells of 20 um), first draw, anoxic % of the scored box: coarse grid (distance rule)")
    for r in read_csv(cpath)
        fl = haskey(r, "anoxic_fixed_flow_pct") ? string(", after the cascade at fixed flow ", f1(num(r, "anoxic_fixed_flow_pct")), " (", f1(num(r, "distance_fixed_flow_pct")), ")") : ""
        say("    ", r["n"], "^3 (", r["segments"], " segments, ", r["cells"], " cells), ", rpad(r["parameters"], 9), ": all open ", f1(num(r, "anoxic_open_pct")), " (", f1(num(r, "distance_open_pct")),
            "), after the cascade at fixed pressure ", f1(num(r, "anoxic_network_pct")), " (", f1(num(r, "distance_network_pct")), ")", fl, ", January ", f1(num(r, "anoxic_january_pct")),
            " (", f1(num(r, "distance_january_pct")), ")", isempty(r["seconds_per_map"]) ? "" : string("; ", f1(num(r, "seconds_per_map")), " s per map"))
    end
    say("    (one draw per size and no interval: a description, not a test; the coarse grid is the form that agreed with the full model in two dimensions, section D;",
        " '_top': the same grid at the top of its calibration's ring of cells)")
end
say("")

# ---------------------------------------------------------------------------------------------
say("D. Does necrosis follow? The fast rules against the full model (results/aps_necrosis.csv; % of the scored tissue below 0.7 mmHg)")
nec = isfile(pick("aps_necrosis.csv")) ? read_csv(pick("aps_necrosis.csv")) : []
crit_text = "|bias| <= 2 points, both limits of agreement within +/-5 points, >= 90% of cases within 5 points, mean Dice >= 0.8 over the cases where the full model has >= 5%"
# one agreement report and verdict for a set of cases; the Dice criterion is applied to the mean over the cases with >= 5%
# The design wrote "Dice >= 0.8 in draws whose detailed share is >= 5%". The verdict reads it over the cases (their mean);
# dice_by_draw gives the reading by draw beside it: each draw's mean over its cases with >= 5%, the lowest of these, and
# how many single cases fall below 0.8.
function dice_by_draw(big, dcol)
    isempty(big) && return (low = NaN, draw = "", below = 0, lowcase = NaN)
    ds = unique([r["draw"] for r in big])
    m = [sum(num(r, dcol) for r in big if r["draw"] == d) / count(r -> r["draw"] == d, big) for d in ds]
    k = argmin(m)
    (low = m[k], draw = ds[k], below = count(r -> num(r, dcol) < 0.8, big), lowcase = minimum(num(r, dcol) for r in big))
end
dice_draw_text(db) = string(db.below, " below 0.8; lowest mean of a draw ", f3(db.low), isempty(db.draw) ? "" : string(" (draw ", db.draw, ")"))
function rule_report(rows, label; seeds = (21, 22), verdict_label = nothing, when = :before)
    full = num.(rows, "full_pct"); draw = parse.(Int, [r["draw"] for r in rows])
    for (k, (col, dcol, name)) in enumerate((("distance_rule_pct", "dice_distance", "distance rule"), ("coarse_grid_pct", "dice_coarse", "20 um grid")))
        a = agreement(num.(rows, col) .- full, draw; seed = seeds[k])
        big = [r for r in rows if num(r, "full_pct") >= 5]
        dice = isempty(big) ? NaN : sum(num(r, dcol) for r in big) / length(big)
        dmin = isempty(big) ? NaN : minimum(num(r, dcol) for r in big)
        db = dice_by_draw(big, dcol)
        say("    ", rpad(name, 14), agree_text(a), "; mean Dice ", f3(dice), " (lowest ", f3(dmin), "; ", length(big), " cases with >= 5%, ", dice_draw_text(db), ")")
        ok = abs(a.bias) <= 2 && a.lo >= -5 && a.hi <= 5 && a.within5 >= 90 && (isnan(dice) || dice >= 0.8)
        # the design wrote ">= 90% of draws within 5 points" with a draw meaning one case of the comparison; read with draws as the
        # random draws (the mean over their cases), the same criterion gives:
        okd = abs(a.bias) <= 2 && a.lo >= -5 && a.hi <= 5 && a.within5_draws >= 90 && (isnan(dice) || dice >= 0.8)
        okd == ok || say("      (with the share within 5 points taken over draws, by their means, instead of cases, the verdict below would be ", okd ? "met" : "not met", ")")
        if col == "coarse_grid_pct" && haskey(rows[1], "coarse_grid_top_pct") && !isempty(rows[1]["coarse_grid_top_pct"])
            # The calibration on one vessel fixes a ring of coarse cells, not a pressure: every pressure from the bottom of the ring
            # (the one used above) to its top gives one vessel the same map. The grid is judged at both ends.
            at = agreement(num.(rows, "coarse_grid_top_pct") .- full, draw; seed = seeds[k])
            has_dt = haskey(rows[1], "dice_coarse_top") && !isempty(rows[1]["dice_coarse_top"])     # result files written before the Dice at the top had no such column
            dicet = (isempty(big) || !has_dt) ? NaN : sum(num(r, "dice_coarse_top") for r in big) / length(big)
            dbt = has_dt ? dice_by_draw(big, "dice_coarse_top") : (low = NaN, draw = "", below = 0, lowcase = NaN)
            okt = abs(at.bias) <= 2 && at.lo >= -5 && at.hi <= 5 && at.within5 >= 90 && (isnan(dicet) || dicet >= 0.8)
            say("      at the top of its calibration's ring of cells: ", agree_text(at), "; mean Dice ", f3(dicet),
                has_dt ? string(" (lowest ", f3(dbt.lowcase), "; ", dice_draw_text(dbt), ")") : "", "; the tolerances ", okt ? "met" : "not met", " there")
            # the reading by draw: every draw's mean Dice at least 0.8, at both ends
            okdd = ok && okt && !(db.low < 0.8) && !(dbt.low < 0.8)
            lowest = minimum(filter(!isnan, [db.low, dbt.low, Inf]))
            verdict_label === nothing || okdd == (ok && okt) ||
                say("      (with Dice read by draw, every draw's mean at least 0.8, instead of over the cases, the verdict below would be not met: lowest mean of a draw ",
                    f3(lowest), " at the ", db.low == lowest ? "bottom" : "top", " of the ring)")
            verdict_label === nothing || verdict(string(verdict_label, ", ", name, " adequate at both ends of its calibration's ring of cells (", crit_text, ")"), ok && okt, when)
        else
            okdd = ok && !(db.low < 0.8)
            verdict_label === nothing || okdd == ok ||
                say("      (with Dice read by draw, every draw's mean at least 0.8, instead of over the cases, the verdict below would be not met: lowest mean of a draw ", f3(db.low), ")")
            verdict_label === nothing || verdict(string(verdict_label, ", ", name, " adequate (", crit_text, ")"), ok, when)
        end
    end
end
drive_of(r) = get(r, "drive", "pressure")             # result files written before the drive column held fixed-pressure cases only
drive_text(d) = d == "flow1" ? "fixed flow, clots one by one" : "fixed pressure, clots together"
# the networks of part D, from the default run or the measured one
function network_report(nrows, when, label)
    rows = [r for r in nrows if r["part"] == "networks" && r["case"] == "network"]
    isempty(rows) && (say("  networks: no result rows"); return)
    conds = sort(unique([(num(r, "tf_length_um"), drive_of(r)) for r in rows]); by = x -> (x[2] == "flow1", x[1]))
    say("  ", label, ": networks after the cascade (4 um cells; ", length(unique([r["draw"] for r in rows])), " width draws; ",
        join([string("TF ", round(Int, L), " um ", drive_text(d)) for (L, d) in conds], ", "), "; ", length(rows), " cases):")
    rule_report(rows, label; seeds = (43, 44), verdict_label = string(when == :before ? "H2" : "H2 extended", ", networks", label == "default oxygen values" ? "" : string(" with ", label)), when = when)
    for d in unique(last.(conds))
        sub = [r for r in rows if drive_of(r) == d]
        length(sub) < length(rows) && (say("    ", drive_text(d), " only (", length(sub), " cases):"); rule_report(sub, d; seeds = (43, 44)))
    end
    pooled = [r for r in nrows if r["part"] == "networks" && r["case"] in ("network", "january")]
    say("  the same networks with the January count's cases added (secondary; not in the design: ", length(pooled), " cases):")
    rule_report(pooled, "pooled"; seeds = (41, 42))
    jan = [r for r in pooled if r["case"] == "january"]
    say("    the January count's cases alone: full model 0.0% in ", count(r -> num(r, "full_pct") == 0, jan), " of ", length(jan), ", 20 um grid 0.0% in ",
        count(r -> num(r, "coarse_grid_pct") == 0, jan), "; distance rule above 0 in ", count(r -> num(r, "distance_rule_pct") > 0, jan), " (largest ", f2(maximum(num.(jan, "distance_rule_pct"))), "%)")
    for (L, d) in conds
        bydraw(rs) = sort(rs; by = r -> parse(Int, r["draw"]))
        net = bydraw([r for r in pooled if r["case"] == "network" && num(r, "tf_length_um") == L && drive_of(r) == d])
        jn = bydraw([r for r in pooled if r["case"] == "january" && num(r, "tf_length_um") == L && drive_of(r) == d])
        pc = paired_comparison(num.(net, "full_pct"), num.(jn, "full_pct"); seed = round(Int, L))   # the seed of aps_necrosis.jl
        fn = num.(net, "full_pct")
        say("    TF ", round(Int, L), " um, ", drive_text(d), ": segments lost ", msd(num.(net, "segments_lost_pct")), "% after the cascade vs ", msd(num.(jn, "segments_lost_pct")),
            "% counted alone; anoxic tissue (full model) ", msd(fn), "% (median ", f1(sample_quantile(fn, 0.5)), " [IQR ", f1(sample_quantile(fn, 0.25)), "-", f1(sample_quantile(fn, 0.75)),
            "]; above 0 in ", count(>(0), fn), " of ", length(fn), ") vs ", msd(num.(jn, "full_pct")),
            "%; paired difference ", f1(pc.mean_diff), " ", ci1(pc.ci), " (", pc.higher, " higher, ", pc.lower, " lower, ", pc.equal, " equal of ", pc.n, ")")
    end
    op = [r for r in nrows if r["part"] == "networks" && r["case"] == "open"]
    isempty(op) || say("    control, every segment open: full model ", f2(sum(num.(op, "full_pct")) / length(op)), "% anoxic on average, ", f2(maximum(num.(op, "full_pct"))), "% at most (", length(op), " draws)")
    g2 = sort([r for r in nrows if r["part"] == "grid_2um"]; by = r -> parse(Int, r["draw"]))
    g4 = sort([r for r in nrows if r["part"] == "grid_4um"]; by = r -> parse(Int, r["draw"]))
    if !isempty(g2) && length(g2) == length(g4)
        dd = num.(g4, "full_pct") .- num.(g2, "full_pct")
        say("    the full model's grid: cells of 4 um minus cells of 2 um on the same ", length(g2), " networks (TF ", round(Int, num(g2[1], "tf_length_um")), " um, ", drive_text(drive_of(g2[1])), "): ",
            f2(sum(dd) / length(dd)), " points on average, largest ", f2(maximum(abs.(dd))), " (2-um share ", f1(sum(num.(g2, "full_pct")) / length(g2)), "% on average; mean Dice of the two maps ",
            f3(sum(num.(g2, "dice_distance")) / length(g2)), ")")
    end
end
arr = [r for r in nec if r["part"] == "arrays" && r["case"] == "array"]
if isempty(arr)
    say("  arrays: no result file yet")
else
    say("  vessel arrays of the January abstract (2 um cells; 16 shear draws x 4 spacings x 3 TF lengths):")
    rule_report(arr, "arrays"; seeds = (21, 22), verdict_label = "H2, arrays", when = :before)
end
isempty(nec) || network_report(nec, :before, "default oxygen values")
mpath = pick("aps_necrosis_measured.csv")
if isfile(mpath)                                  # the oxygen values measured in a tumour (a test set added after the design)
    mrows = read_csv(mpath)
    rows = [r for r in mrows if r["part"] == "arrays"]
    say("  with the oxygen values measured in a tumour (26 mmHg, 10.7 mmHg/s; aps_necrosis.jl measured; test sets added after the design, the same tolerances):")
    full = num.(rows, "full_pct")
    say("    arrays: detailed model ", f1(sum(full) / length(full)), "% of the scored tissue below 0.7 mmHg on average (", length(rows), " cases)")
    rule_report(rows, "measured"; seeds = (21, 22), verdict_label = "H2 extended, arrays with measured oxygen values", when = :after)
    any(r -> r["part"] == "networks", mrows) && network_report(mrows, :after, "measured oxygen values")
end
for (part, ref, sd) in (("cells_full_use", "cells of step 5, full oxygen use", 32), ("cells_fivefold_cut", "cells of step 5, fivefold cut", 33), ("cells_label", "oxygen label, 4 um", 31))
    local rows = [r for r in nec if r["part"] == part]
    isempty(rows) && continue
    a = agreement(num.(rows, "distance_rule_pct") .- num.(rows, "full_pct"), parse.(Int, [r["draw"] for r in rows]); seed = sd)   # both spacings share the 16 shear draws; the seeds of aps_necrosis.jl
    say("  distance rule against the ", ref, " (arrays 140 and 240 um, TF 350 um, 10 days): ", agree_text(a))
end
say("")

# ---------------------------------------------------------------------------------------------
say("E. Against tumour histology, no fitting (one-dimensional solvers of step 3; the oxygen label, 0.7 mmHg)")
um = 1e-6
p_default = OxygenTissue()
p_measured = OxygenTissue(P_blood = 26.0, M0 = 10.7 * 1.06e-3)
say("  parameters: default ", f1(p_default.P_blood), " mmHg in the vessel, consumption ", f2(p_default.M0 / p_default.alpha), " mmHg/s; measured in tumours (Dewhirst): 26 mmHg, 10.7 mmHg/s")
label_r(pp) = (rr = radial_profile(pp; Rc = 9.5um, Rt = 600um, n = 6000); rr[1][findfirst(<(pp.P_necrosis), rr[2])])
rd = label_r(p_default); rm = label_r(p_measured)
say("  one vessel of radius 9.5 um: oxygenated to ", f1(rm / um), " um from its axis with the measured parameters (", f1(rd / um), " um with the defaults);",
    " histology (Tannock 1968, mouse mammary carcinoma): 85-90 um, most cords 60-120 um")
verdict("Tannock, with the parameters measured in tumours: the edge of the oxygenated cord within 60-120 um (the design's own Tannock test used the cell models of step 5 at 40 and 60 mmHg, which were not run here)",
        60um <= rm <= 120um, :after)
corner(P, M) = label_r(OxygenTissue(P_blood = P, M0 = M * 1.06e-3))
rr = [corner(P, M) for P in (9.0, 31.0) for M in (5.8, 15.6)]
say("  over the measured ranges (wall pO2 9-31 mmHg, the centre and periphery values +/- their spread; consumption 5.8-15.6 mmHg/s): ", f1(minimum(rr) / um), "-", f1(maximum(rr) / um),
    " um; so this comparison has little power to reject")
say("  with the U251 rate measured in culture (Griguer 2008; 28.6 mmHg/s at the model's assumed cell density): ", f1(corner(26.0, 28.6) / um), " um at 26 mmHg, ", f1(corner(60.0, 28.6) / um), " um at 60 mmHg")
say("  the oxygen label at the design's four Tannock cases (vessel 40 or 60 mmHg; consumption 7.0 or 28.6 mmHg/s), against 60-120 um: ",
    join([string(round(Int, P), " mmHg and ", M, " mmHg/s ", f1(corner(P, M) / um), " um", 60um <= corner(P, M) <= 120um ? "" : " (outside)") for P in (40.0, 60.0) for M in (7.0, 28.6)], "; "))
for P0 in (20.0, 26.0, 40.0)
    cm = cord_rim(p_measured; P0 = P0)
    say("  cord fed from its surface, measured consumption, P0 ", round(Int, P0), " mmHg: critical radius ", f1(cm.Rcrit / um), " um, rim ", f1(cm.rim / um), " um, ratio ", f3(cm.ratio))
end
ratios = [cord_rim(pp; P0 = P0).ratio for pp in (p_default, p_measured) for P0 in (26.0, 40.0, 60.0)]
say("  rim / critical radius over both parameter sets and P0 = 26, 40, 60 mmHg: ", f3(minimum(ratios)), " to ", f3(maximum(ratios)), "; distance rule 1 by its form;",
    " Thomlinson and Gray 1955: critical radii 140-190 um, rim about 100 um (ratio about 0.6)")
zero = [cord_rim(OxygenTissue(Pm = 0.0); P0 = P0).ratio for P0 in (20.0, 26.0, 40.0, 60.0)]
say("  zero-order consumption (Pm = 0, the default rate) with the same 0.7-mmHg label: ratio ", join(f3.(zero), ", "), " at P0 = 20, 26, 40, 60 mmHg",
    " (1/sqrt(2) = 0.707 only for a zero threshold and a cord much wider than its rim; 1 in a slab)")
verdict("Thomlinson and Gray form test (band set after a design-time estimate of 0.67-0.70; any diffusion-consumption model passes it): rim / critical radius within 0.40-0.80 at every P0", all(0.4 .<= ratios .<= 0.8), :before)
verdict("Thomlinson and Gray form test: the distance rule's ratio (1.0 by its form) within 0.40-0.80", false, :before)
say("")

# ---------------------------------------------------------------------------------------------
say("F. A calibration from glioblastoma histology (not a validation): the TF length at which the mean share of vessels thrombosed equals 10.7%")
say("  (Prayson NF et al., Ann Diagn Pathol 2009;13:291-296: in 66 of 96 resected glioblastomas with thrombi, 1.1-42.9% of the vessels carried a thrombus, mean 10.7%, counted in non-necrotic areas)")
# The TF lengths of part A with, where results/aps_cascade_fine.csv exists, the lengths 1 um apart from
# 50 to 100 um of aps_cascade.jl part 8: between the 25-um steps the mean shares are curved, and a
# straight line between them misplaces the crossing (at fixed pressure by about 2 um).
fine_path = pick("aps_cascade_fine.csv")
fine = isfile(fine_path) ? read_csv(fine_path) : []
Ls = sort(unique(vcat(num.(c, "tf_length_um"), isempty(fine) ? Float64[] : num.(fine, "tf_length_um"))))
say(isempty(fine) ? "  (results/aps_cascade_fine.csv is missing: the crossings are read between the TF lengths of part A, 25 um apart, by straight lines)" :
    string("  (TF lengths: those of part A with ", length(unique(num.(fine, "tf_length_um"))), " more from results/aps_cascade_fine.csv, 1 um apart from 50 to 100 um; straight lines between them)"))
const FINE_BY = Dict{Tuple{String,Float64},Vector{Any}}()
for r in fine
    push!(get!(FINE_BY, (String(r["mode"]), num(r, "tf_length_um")), Any[]), r)
end
# a column of shares over the draws at TF length L: from the fine file where it has L, else from part A (the same cascades at 50, 75, 100 um)
function colL(mode, L, k)
    if haskey(FINE_BY, (mode, L))
        rs = sort(FINE_BY[(mode, L)]; by = r -> parse(Int, r["draw"]))
        return [num(r, k) for r in rs]
    end
    col(c, mode, L, k)
end
clottedL(mode, L) = pct(segments(colL(mode, L, "blocked_pct")) .- segments(colL(mode, L, "no_flow_pct")))
function crossing(xs, ys, target)
    for k in 1:length(xs) - 1
        if (ys[k] - target) * (ys[k + 1] - target) <= 0 && ys[k] != ys[k + 1]
            return xs[k] + (target - ys[k]) * (xs[k + 1] - xs[k]) / (ys[k + 1] - ys[k])
        end
    end
    NaN
end
for (mode, measure, name) in (("alone", "lost", "each vessel alone"), ("flow1", "clotted", "network, fixed flow, one by one, clotted while blood flowed"),
                              ("flow1", "lost", "network, fixed flow, one by one, lost"), ("pressure", "clotted", "network, fixed pressure, together, clotted while blood flowed"))
    V = hcat([measure == "lost" ? colL(mode, L, "blocked_pct") : clottedL(mode, L) for L in Ls]...)
    nd = size(V, 1)
    est = crossing(Ls, vec(sum(V; dims = 1)) ./ nd, 10.7)
    g = lcg(51); boot = Float64[]
    for _ in 1:2000
        idx = [min(nd, 1 + floor(Int, uniform!(g) * nd)) for _ in 1:nd]
        push!(boot, crossing(Ls, vec(sum(V[idx, :]; dims = 1)) ./ nd, 10.7))
    end
    say("    ", rpad(name, 64), f1(est), " um [", f1(sample_quantile(boot, 0.025)), ", ", f1(sample_quantile(boot, 0.975)), "] (", nd, " draws; linear between the TF lengths run)")
end
interp(xs, ys, x) = (k = clamp(searchsortedlast(xs, x), 1, length(xs) - 1); ys[k] + (ys[k + 1] - ys[k]) * (x - xs[k]) / (xs[k + 1] - xs[k]))
say("  at the TF length where the network's clotted share is 10.7%: segments lost in the network and counted alone at that length (means; 95% CI over draws, 2,000 resamples):")
for mode in ("flow1", "pressure")
    Cl = hcat([clottedL(mode, L) for L in Ls]...); Lo = hcat([colL(mode, L, "blocked_pct") for L in Ls]...); Al = hcat([colL("alone", L, "blocked_pct") for L in Ls]...)
    nd = size(Cl, 1)
    function at_match(idx)
        m(X) = vec(sum(X[idx, :]; dims = 1)) ./ length(idx)
        Ls_ = crossing(Ls, m(Cl), 10.7)
        (Ls_, interp(Ls, m(Lo), Ls_), interp(Ls, m(Al), Ls_))
    end
    L0, lost0, alone0 = at_match(1:nd)
    g = lcg(61); R = Float64[]; Dd = Float64[]; LL = Float64[]
    for _ in 1:2000
        idx = [min(nd, 1 + floor(Int, uniform!(g) * nd)) for _ in 1:nd]
        l, lo_, al = at_match(idx)
        push!(LL, lost0 > 0 ? lo_ : NaN); push!(R, lo_ / al); push!(Dd, lo_ - al)
    end
    q(x) = string("[", f2(sample_quantile(x, 0.025)), ", ", f2(sample_quantile(x, 0.975)), "]")
    say("    ", rpad(names_c[mode], 44), "TF ", f1(L0), " um: lost ", f1(lost0), "% (", f1(10.7), "% clotted, the rest left without flow) against ", f1(alone0),
        "% alone; ratio ", f2(lost0 / alone0), " ", q(R), ", difference ", f1(lost0 - alone0), " points ", q(Dd))
end
say("  (biases: the histology counts non-necrotic areas of tumours with thrombi, in two-dimensional sections; the model counts the onset of clotting as a thrombus)")
say("  the design's criterion as written: a TF length is admissible if the mean share is within a factor of 2 of 10.7% and at least 80% of the draws lie in 1.1-42.9%")
say("  (applied here to all scored segments: the design restricted it to tissue the necrosis rule calls non-necrotic, which part A does not compute); admissible TF lengths among those run:")
for (mode, measure, name) in (("alone", "lost", "each vessel alone"), ("flow1", "clotted", "network, fixed flow, one by one, clotted while blood flowed"),
                              ("pressure", "clotted", "network, fixed pressure, together, clotted while blood flowed"), ("flow1", "lost", "network, fixed flow, one by one, lost"))
    ok = Float64[]
    for L in Ls
        v = measure == "lost" ? colL(mode, L, "blocked_pct") : clottedL(mode, L)
        m = sum(v) / length(v)
        (10.7 / 2 <= m <= 2 * 10.7 && count(x -> 1.1 <= x <= 42.9, v) >= 0.8 * length(v)) && push!(ok, L)
    end
    contiguous = !isempty(ok) && all(L -> L in ok, [x for x in Ls if ok[1] <= x <= ok[end]])
    say("    ", rpad(name, 64), isempty(ok) ? "none" : string(round(Int, ok[1]), "-", round(Int, ok[end]), " um", contiguous ? "" : " (not every length between)"))
end
say("")

for w in (:before, :pilot, :after)
    vs = [v for v in VERDICTS if v[3] == w]
    isempty(vs) || say("Criteria ", WHEN[w], ": ", count(v -> v[2], vs), " of ", length(vs), " met")
end
open(io -> foreach(l -> println(io, l), LINES), joinpath(RES, quick ? "aps_summary_quick.txt" : "aps_summary.txt"), "w")
