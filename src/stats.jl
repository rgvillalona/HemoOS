# Statistics for replicate runs of the model, with the standard library only.
#
# A model run repeated over n independent random draws (for example n networks whose vessel
# widths are drawn at random) gives n values of an outcome. The functions here summarise such
# values (mean, standard deviation, standard error, median, quartiles, range), give a percentile
# bootstrap confidence interval for the mean, and compare two conditions that were computed on
# the same draws (a paired design): the mean of the differences, its bootstrap confidence
# interval, how many draws went each way, and the p value of a sign-flip permutation test.
#
# The random numbers come from a small generator of our own (a 64-bit linear congruential
# generator, the one the scripts use for their draws), so that every interval and p value can be
# reproduced exactly on any machine and with any version of Julia.

mutable struct _StatGen
    state::UInt64
end
function _uniform!(g::_StatGen)
    g.state = g.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    ((g.state >> 11) + 0.5) / 9007199254740992.0
end
function _stat_gen(seed::Integer)
    g = _StatGen(UInt64(seed))
    for _ in 1:20
        _uniform!(g)
    end
    g
end
_pick!(g::_StatGen, n::Int) = min(n, 1 + floor(Int, _uniform!(g) * n))

"""
    sample_quantile(x, p) -> Float64

The `p`-quantile of the values `x` (0 <= p <= 1), linear between the order statistics: the
definition most statistics programs use by default (type 7 of Hyndman and Fan, 1996).
"""
function sample_quantile(x::AbstractVector{<:Real}, p::Real)
    isempty(x) && throw(ArgumentError("sample_quantile: no values"))
    0 <= p <= 1 || throw(ArgumentError("sample_quantile: p must lie between 0 and 1"))
    s = sort(Float64.(collect(x)))
    n = length(s)
    n == 1 && return s[1]
    h = (n - 1) * p + 1
    lo = clamp(floor(Int, h), 1, n)
    hi = min(lo + 1, n)
    s[lo] + (h - lo) * (s[hi] - s[lo])
end

"""
    describe(x) -> NamedTuple

`n`, `mean`, `sd` (sample standard deviation, n - 1 in the denominator; NaN for one value),
`sem` (sd / sqrt(n)), `median`, `q1` and `q3` (quartiles, as `sample_quantile`), `min`, `max`.
"""
function describe(x::AbstractVector{<:Real})
    n = length(x)
    n >= 1 || throw(ArgumentError("describe: no values"))
    v = Float64.(collect(x))
    m = sum(v) / n
    sd = n > 1 ? sqrt(sum(abs2, v .- m) / (n - 1)) : NaN
    (n = n, mean = m, sd = sd, sem = sd / sqrt(n), median = sample_quantile(v, 0.5), q1 = sample_quantile(v, 0.25),
     q3 = sample_quantile(v, 0.75), min = minimum(v), max = maximum(v))
end

"""
    bootstrap_ci(x; level = 0.95, reps = 10_000, seed = 1) -> (lo, hi)

Percentile bootstrap confidence interval for the mean of `x`: the values are resampled with
replacement `reps` times, and the interval holds the middle `level` of the resampled means.
The same `seed` gives the same interval.
"""
function bootstrap_ci(x::AbstractVector{<:Real}; level::Real = 0.95, reps::Integer = 10_000, seed::Integer = 1)
    n = length(x)
    n >= 2 || throw(ArgumentError("bootstrap_ci: at least two values are needed"))
    0 < level < 1 || throw(ArgumentError("bootstrap_ci: level must lie between 0 and 1"))
    reps >= 100 || throw(ArgumentError("bootstrap_ci: at least 100 resamples are needed"))
    v = Float64.(collect(x))
    g = _stat_gen(seed)
    means = Vector{Float64}(undef, reps)
    for r in 1:reps
        s = 0.0
        for _ in 1:n
            s += v[_pick!(g, n)]
        end
        means[r] = s / n
    end
    a = (1 - level) / 2
    (sample_quantile(means, a), sample_quantile(means, 1 - a))
end

"""
    bootstrap_diff_ci(a, b; level = 0.95, reps = 10_000, seed = 1) -> (diff, lo, hi)

Two conditions computed on different, independent draws (for example two kinds of network,
each with its own draws of the vessel widths): the difference of the means, mean(a) - mean(b),
and its percentile bootstrap confidence interval, each sample resampled with replacement on its
own `reps` times. For conditions computed on the same draws use `paired_comparison`.
"""
function bootstrap_diff_ci(a::AbstractVector{<:Real}, b::AbstractVector{<:Real}; level::Real = 0.95, reps::Integer = 10_000, seed::Integer = 1)
    na, nb = length(a), length(b)
    (na >= 2 && nb >= 2) || throw(ArgumentError("bootstrap_diff_ci: at least two values are needed in each sample"))
    0 < level < 1 || throw(ArgumentError("bootstrap_diff_ci: level must lie between 0 and 1"))
    reps >= 100 || throw(ArgumentError("bootstrap_diff_ci: at least 100 resamples are needed"))
    va = Float64.(collect(a)); vb = Float64.(collect(b))
    g = _stat_gen(seed)
    diffs = Vector{Float64}(undef, reps)
    for r in 1:reps
        sa = 0.0
        for _ in 1:na
            sa += va[_pick!(g, na)]
        end
        sb = 0.0
        for _ in 1:nb
            sb += vb[_pick!(g, nb)]
        end
        diffs[r] = sa / na - sb / nb
    end
    q = (1 - level) / 2
    (sum(va) / na - sum(vb) / nb, sample_quantile(diffs, q), sample_quantile(diffs, 1 - q))
end

"""
    wilson_ci(k, n; level = 0.95) -> (lo, hi)

Wilson score confidence interval for a proportion: `k` successes out of `n` (as fractions,
0 to 1). Unlike the plain normal interval it stays inside [0, 1] and is sensible when `k` is 0
or `n`. Only the levels 0.90, 0.95 and 0.99 are offered (their normal quantiles are written in).
"""
function wilson_ci(k::Integer, n::Integer; level::Real = 0.95)
    (n >= 1 && 0 <= k <= n) || throw(ArgumentError("wilson_ci: need 0 <= k <= n and n >= 1"))
    z = level == 0.95 ? 1.959963984540054 : level == 0.90 ? 1.6448536269514722 : level == 0.99 ? 2.5758293035489004 :
        throw(ArgumentError("wilson_ci: level must be 0.90, 0.95 or 0.99"))
    p = k / n
    centre = (p + z^2 / (2n)) / (1 + z^2 / n)
    half = z * sqrt(p * (1 - p) / n + z^2 / (4n^2)) / (1 + z^2 / n)
    (k == 0 ? 0.0 : max(0.0, centre - half), k == n ? 1.0 : min(1.0, centre + half))   # the ends are exact at k = 0 and k = n
end

"""
    holm_adjust(p) -> Vector{Float64}

Holm's step-down adjustment of a family of p values: sorted from the smallest, the k-th of m is
multiplied by m - k + 1, then each is raised to the largest adjusted value before it and capped at
1. Returns the adjusted values in the order given. A family is rejected at level a where its
adjusted p is below a; this controls the chance of any false rejection in the family at a.
"""
function holm_adjust(p::AbstractVector{<:Real})
    all(x -> 0 <= x <= 1, p) || throw(ArgumentError("holm_adjust: p values must lie in [0, 1]"))
    m = length(p)
    adj = zeros(Float64, m)
    running = 0.0
    for (k, i) in enumerate(sortperm(collect(p)))
        running = max(running, min(1.0, (m - k + 1) * p[i]))
        adj[i] = running
    end
    adj
end

"""
    paired_comparison(a, b; level = 0.95, reps = 10_000, seed = 1) -> NamedTuple

Two conditions computed on the same `n` draws: `a[i]` and `b[i]` come from draw `i`. Returns
`n`, `mean_diff` (the mean of a - b) and `sd_diff`, `ci` (bootstrap confidence interval of the
mean difference; a single point when all differences are equal), `higher`, `lower` and `equal`
(the number of draws with a > b, a < b and a == b), and `p`, the two-sided p value of a
sign-flip permutation test of the mean difference: under the null hypothesis that the two
conditions do not differ, each difference is as likely to have either sign. The p value is
exact (all 2^n sign patterns) when n <= 16; otherwise `reps` random patterns are drawn and the
observed one is counted in, p = (k + 1) / (reps + 1).
"""
function paired_comparison(a::AbstractVector{<:Real}, b::AbstractVector{<:Real}; level::Real = 0.95, reps::Integer = 10_000, seed::Integer = 1)
    length(a) == length(b) || throw(ArgumentError("paired_comparison: a and b must hold one value per draw each"))
    n = length(a)
    n >= 2 || throw(ArgumentError("paired_comparison: at least two draws are needed"))
    d = Float64.(collect(a)) .- Float64.(collect(b))
    ds = describe(d)
    ci = all(==(d[1]), d) ? (d[1], d[1]) : bootstrap_ci(d; level = level, reps = reps, seed = seed)
    obs = abs(sum(d))
    tol = 1e-12 * max(1.0, sum(abs, d))                       # ties with the observed sum count as at least as extreme
    if n <= 16
        k = 0
        for mask in 0:(2^n - 1)
            s = 0.0
            for i in 1:n
                s += ((mask >> (i - 1)) & 1) == 1 ? -d[i] : d[i]
            end
            abs(s) >= obs - tol && (k += 1)
        end
        p = k / 2^n
    else
        g = _stat_gen(UInt64(seed) + 0x9e3779b97f4a7c15)
        k = 0
        for _ in 1:reps
            s = 0.0
            for i in 1:n
                s += _uniform!(g) < 0.5 ? -d[i] : d[i]
            end
            abs(s) >= obs - tol && (k += 1)
        end
        p = (k + 1) / (reps + 1)
    end
    (n = n, mean_diff = ds.mean, sd_diff = ds.sd, ci = ci, higher = count(>(0), d), lower = count(<(0), d), equal = count(==(0), d), p = p)
end
