# HemoOS regression check: does the code still give its saved outputs and its published numbers?
#
#   julia --project=. test/regress.jl run quick           run the quick tier and check it      (minutes)
#   julia --project=. test/regress.jl run record          run every saved output again         (hours)
#   julia --project=. test/regress.jl run pin             run the scripts pinned at stage 0
#   julia --project=. test/regress.jl run cmbe            run the saved outputs that hold the CMBE record's numbers
#   julia --project=. test/regress.jl run aps             the same for the APS record
#   julia --project=. test/regress.jl run NAME [NAME ..]  run the named entries and check them
#   julia --project=. test/regress.jl check               compare what is in results/ now (scripts run by
#                                                         hand) with the saved outputs; runs nothing
#   julia --project=. test/regress.jl status              what the last `run` of each entry left; runs nothing
#   julia --project=. test/regress.jl list                the entries, their tier and run time
#   julia --project=. test/regress.jl published           only the published numbers
#   julia --project=. test/regress.jl compare NEW OLD     compare two text files number by number
#   julia --project=. test/regress.jl hidden [NAME ..]    show what is left out of a comparison (run times)
#   julia --project=. test/regress.jl pin NAME [NAME ..]  save fresh results as the new reference
#                                                         (never for the record: see below)
#
# Options: --jobs N (run N single-threaded entries at a time; default 1), --threads N (threads for
# the entries that use them; default auto), --results DIR (the folder `check` reads; default
# results/), --work DIR (where `run` keeps its folders; default results/regress/).
#
# The exit status is 0 only if something was checked, every output that was checked is the same
# as its saved copy (apart from run times) and every published number still stands. Otherwise 1.
#
# Three kinds of reference, kept apart on purpose:
#   record  expected/*.txt        the outputs behind the abstracts, the step notes, the corrected
#                                 numbers of the records and the runs added to them since. They are
#                                 the record of what was computed; this tool never rewrites them.
#   quick   expected/quick/*.txt  quick modes of the same scripts, pinned at stage 0 of the
#                                 restructure from code that had just reproduced the record.
#                                 They are a fast alarm, not published numbers.
#   pin     expected/pins/*.txt   scripts that had no saved output before stage 0.
#
# A comparison reads both files number by number, so it can say which numbers moved and by how
# much, and it leaves out what depends on the machine (run times). test/published.jl lists the
# published numbers and where each one is printed; test/regress_table.jl lists what to run.
#
# `run` gives every entry a folder of its own (results/regress/NAME/) holding a copy of its
# script and copies of the files its table row says it needs, and nothing else. The scripts look
# for results/ beside their own folder, so a run started here never reads or writes the
# repository's results/: a file left there by an earlier run can neither change an output nor
# hide a change. What an entry needs from another entry is run first when it is missing or older
# than the code.
# Base only, like the rest of the package.

module Regress

const ROOT = normpath(joinpath(@__DIR__, ".."))

# ---------------------------------------------------------------------------------------------
# Numbers in a line of text
# ---------------------------------------------------------------------------------------------

# A number as the scripts print them: 12, 12.3, .5, 1e-12, 3.5E+4, 1,001,275. A sign belongs to
# the number only when what stands before it is not a digit, a letter, a dot or a closing bracket:
# in "9.8-11.0" and "2-D" the dash is text, in "bias -2.46" and "(-1.2" it is a sign.
const NUMBER = r"(?:(?<![0-9A-Za-z_.\)\]])[-+])?(?:\d{1,3}(?:,\d{3})+(?:\.\d+)?|\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"

"The value of a number token, or `nothing` if it does not parse."
number_value(tok::AbstractString) = tryparse(Float64, replace(tok, "," => "", '\u2212' => '-'))   # U+2212: the minus sign of the records

"One unit in the last printed digit of a number token: 0.1 for \"12.3\", 1 for \"600\", 1e-13 for \"9.7e-13\"."
function last_place(tok::AbstractString)
    s = lstrip(replace(tok, "," => ""), ['+', '-'])
    parts = split(s, r"[eE]")
    mant = parts[1]
    ex = length(parts) > 1 ? parse(Int, parts[2]) : 0
    i = findfirst('.', mant)
    dec = i === nothing ? 0 : length(mant) - i
    k = ex - dec
    k >= 0 ? 10.0^k : 1 / 10.0^(-k)          # 1 / 100.0 is 0.01 to the last bit; 10.0^-2 is not
end

"""
    rounds_to(file_value, published) -> Bool

Does the number a file prints agree with the number as published, at the digits published?
\"3.7\" rounds to \"4\", \"99.363871\" to \"99.4\", \"6.55\" to \"6.5\" (a half counts either way).
"""
function rounds_to(file_value::AbstractString, published::AbstractString)
    f = number_value(file_value); p = number_value(published)
    (f === nothing || p === nothing) && return false
    (isfinite(f) && isfinite(p)) || return false          # Inf or NaN agrees with nothing
    half = 0.5 * last_place(published)
    abs(f - p) <= half * (1 + 1e-9) + 1e-12 * max(abs(f), abs(p))
end

# ---------------------------------------------------------------------------------------------
# Comparing two texts
# ---------------------------------------------------------------------------------------------

"One number that differs between two lines."
struct Moved
    line::Int            # line number in the reference
    old::String          # as the reference prints it
    new::String          # as the fresh output prints it
    rel::Float64         # |new - old| / max(|new|, |old|)
    steps::Float64       # the change in units of the last printed digit of the reference
    text::String         # the reference line
end

"The outcome of comparing a fresh output with its reference."
struct Comparison
    verdict::Symbol                 # :same, :moved or :broken
    identical::Bool                 # the same characters (line endings apart)
    machine_lines::Int              # lines that differ only in what depends on the machine
    format_lines::Int               # lines whose numbers are equal but printed differently
    moved::Vector{Moved}
    broken::Vector{String}          # what differs other than a number
    lines::Int                      # lines in the reference
end

const MACHINE = "{machine}"

"Lines of a text, with Windows line endings and the last empty line removed."
function text_lines(s::AbstractString)
    ls = split(replace(s, "\r\n" => "\n"), '\n')
    !isempty(ls) && isempty(ls[end]) && pop!(ls)
    String.(ls)
end

"""
A line with what depends on the machine replaced by `{machine}`. A mask is a pattern, whose every
match is replaced, or `pattern => substitution` for a row with several run times in it (the
substitution keeps the captured text between them). A line matching a `skip` pattern is replaced whole.
"""
function mask_line(line::AbstractString, masks, skip)
    any(r -> occursin(r, line), skip) && return MACHINE
    for m in masks
        line = m isa Pair ? replace(line, m) : replace(line, m => MACHINE)
    end
    line
end

"""
    hidden_spans(line, masks, skip) -> the character ranges of the line that the patterns replace

A plain pattern hides everything it matches; `pattern => substitution` keeps what it captures, so what
it hides is the match minus its captures. A `skip` pattern hides the whole line.
"""
function hidden_spans(line::AbstractString, masks, skip)
    any(r -> occursin(r, line), skip) && return [1:ncodeunits(line)]
    spans = UnitRange{Int}[]
    for m in masks
        for mt in eachmatch(m isa Pair ? first(m) : m, line)
            lo = mt.offset; hi = lo + ncodeunits(mt.match) - 1
            if m isa Pair
                kept = sort([mt.offsets[k]:(mt.offsets[k] + ncodeunits(mt.captures[k]) - 1)
                             for k in eachindex(mt.captures) if mt.offsets[k] != 0]; by = first)
                at = lo
                for k in kept
                    at <= first(k) - 1 && push!(spans, at:(first(k) - 1))
                    at = max(at, last(k) + 1)
                end
                at <= hi && push!(spans, at:hi)
            else
                push!(spans, lo:hi)
            end
        end
    end
    spans
end

"Is every character of this range of the line one the patterns hide?"
inside_hidden(line::AbstractString, masks, skip, span) =
    any(s -> first(s) <= first(span) && last(span) <= last(s), hidden_spans(line, masks, skip))

"The number tokens of a line that the patterns hide, in the order they appear."
function hidden_numbers(line::AbstractString, masks, skip)
    spans = hidden_spans(line, masks, skip)
    [String(mt.match) for mt in eachmatch(NUMBER, line)
     if any(s -> first(s) <= mt.offset && mt.offset + ncodeunits(mt.match) - 1 <= last(s), spans)]
end

"""
    hidden(text, masks, skip) -> Vector of (line number, the numbers hidden, the line, the line as compared)

The lines of a text in which the patterns hide something, and which of the line's numbers they hide.
"""
function hidden(text::AbstractString, masks, skip)
    out = Tuple{Int,Vector{String},String,String}[]
    for (i, l) in enumerate(text_lines(text))
        m = mask_line(l, masks, skip)
        m == l && continue
        push!(out, (i, hidden_numbers(l, masks, skip), l, m))
    end
    out
end

"The text of a line with every number replaced by # and every run of blanks by one blank, and the number tokens."
function skeleton(line::AbstractString)
    toks = String[]
    io = IOBuffer()
    pos = firstindex(line)
    for m in eachmatch(NUMBER, line)
        print(io, SubString(line, pos, prevind(line, m.offset)), '#')
        push!(toks, m.match)
        pos = m.offset + ncodeunits(m.match)
    end
    print(io, SubString(line, pos))
    # the columns of a table are padded, so the blanks after a number change with its digits: one blank for any run of them
    replace(String(take!(io)), r"[ \t]+" => " "), toks
end

"""
    compare_text(new, ref; masks = Regex[], skip = Regex[]) -> Comparison

Compare a fresh output `new` with its reference `ref`, line by line and number by number.
`masks` are patterns for the parts of a line that depend on the machine (a run time); `skip`
are patterns for whole lines that do. The verdict is

- `:same`   the same text, or differences only in what depends on the machine;
- `:moved`  the same words and the same count of numbers on every line, but some numbers differ;
- `:broken` anything else: different words, a different number of lines or of numbers.
"""
function compare_text(new::AbstractString, ref::AbstractString; masks = Regex[], skip = Regex[])
    a = text_lines(new); b = text_lines(ref)
    identical = a == b
    moved = Moved[]; broken = String[]
    machine_lines = 0; format_lines = 0
    if length(a) != length(b)
        push!(broken, "the fresh output has $(length(a)) lines, the reference $(length(b))")
    end
    for i in 1:min(length(a), length(b))
        a[i] == b[i] && continue
        x = mask_line(a[i], masks, skip); y = mask_line(b[i], masks, skip)
        if x == y
            machine_lines += 1
            continue
        end
        sx, tx = skeleton(x); sy, ty = skeleton(y)
        if sx != sy || length(tx) != length(ty)
            length(broken) < 20 && push!(broken, "line $i reads differently:\n      saved: $(b[i])\n      fresh: $(a[i])")
            length(broken) == 20 && push!(broken, "(more lines differ; only the first 20 are listed)")
            continue
        end
        any_value = false
        for (p, q) in zip(tx, ty)
            p == q && continue
            vp = number_value(p); vq = number_value(q)
            if vp === nothing || vq === nothing
                push!(broken, "line $i: cannot read \"$p\" or \"$q\" as a number")
                continue
            end
            vp == vq && continue                       # printed differently, the same value
            any_value = true
            scale = max(abs(vp), abs(vq))
            push!(moved, Moved(i, q, p, abs(vp - vq) / scale, abs(vp - vq) / last_place(q), b[i]))
        end
        any_value || (format_lines += 1)
    end
    verdict = !isempty(broken) ? :broken : (!isempty(moved) || format_lines > 0) ? :moved : :same
    Comparison(verdict, identical, machine_lines, format_lines, moved, broken, length(b))
end

"A line or two saying what a comparison found."
function describe(c::Comparison)
    if c.verdict == :same
        c.identical && return "identical"
        return "the same but for what is left out of the comparison ($(c.machine_lines) line$(c.machine_lines == 1 ? "" : "s"))"
    end
    parts = String[]
    if !isempty(c.moved)
        big = argmax([m.rel for m in c.moved])
        m = c.moved[big]
        last_digit = count(x -> x.steps <= 1.0 + 1e-6, c.moved)
        nl = length(unique(x.line for x in c.moved))
        push!(parts, "$(length(c.moved)) number$(length(c.moved) == 1 ? "" : "s") on $nl line$(nl == 1 ? "" : "s") moved" *
                     " ($last_digit only in the last printed digit); largest: line $(m.line), $(m.old) -> $(m.new)" *
                     " ($(percent(m.rel)))")
    end
    c.format_lines > 0 && push!(parts, "$(c.format_lines) line$(c.format_lines == 1 ? "" : "s") print the same values differently")
    !isempty(c.broken) && push!(parts, "$(length(c.broken)) difference$(length(c.broken) == 1 ? "" : "s") that are not a number")
    join(parts, "; ")
end

function percent(rel::Real)
    p = 100 * rel
    p >= 10 ? string(round(Int, p), "%") : p >= 0.1 ? string(round(p, digits = 2), "%") : string(round(p, sigdigits = 2), "%")
end

"""
    bisection_bracket(g; lo, hi, tol) -> (lo, hi)

The bracket a geometric bisection from (`lo`, `hi`) to a relative width `tol` ended in, given
the threshold `g` it returned (the geometric mean of that bracket). `switch_shear` bisects this
way, so a saved threshold gives back the two shear rates between which the switch was found:
if coagulation still starts at the lower one and not at the upper one, `switch_shear` would
return the same threshold again, digit for digit.
"""
function bisection_bracket(g::Real; lo::Real, hi::Real, tol::Real)
    lo < g < hi || error("bisection_bracket: $g is not between $lo and $hi")
    while hi / lo > 1 + tol
        mid = sqrt(lo * hi)
        mid < g ? (lo = mid) : (hi = mid)
    end
    (lo, hi)
end


# ---------------------------------------------------------------------------------------------
# The published numbers (test/published.jl)
# ---------------------------------------------------------------------------------------------

include(joinpath(@__DIR__, "published.jl"))
const NUMBERS = Ref{Vector{Any}}(Any[PUBLISHED...])        # the published numbers in use (the tests put some of their own here)

"Text with every run of white space made one space, so a quote may run over a line break."
squash(s::AbstractString) = replace(s, r"\s+" => " ")

"Does the text state this number as a number of its own (\"4\" is not found inside \"44.4\" or \"4.5\")?"
function states_number(text::AbstractString, number::AbstractString)
    for r in findall(number, text)
        before = first(r) > firstindex(text) ? text[prevind(text, first(r))] : ' '
        rest = SubString(text, nextind(text, last(r)))
        (isdigit(before) || before == '.' || (before == ',' && first(r) > 2 && isdigit(text[prevind(text, first(r), 2)]))) && continue
        occursin(r"^(?:\d|[.,]\d)", rest) && continue
        return true
    end
    false
end

"""
    find_published(lines, entry) -> (line_number, value) or an error message

Find the one line the entry's pattern selects (after its context line, if it has one) and read
the number from it. Without a context line the pattern must match one line only; with one, the
number is on the first matching line after it.
"""
function find_published(lines::Vector{String}, e)
    start = 0
    if !isempty(e.context)
        start = findfirst(l -> occursin(e.context, l), lines)
        start === nothing && return "the context line \"$(e.context)\" is not in the file"
    end
    hits = [i for i in (start + 1):length(lines) if occursin(e.anchor, lines[i])]
    isempty(hits) && return "no line matches the pattern"
    if isempty(e.context) && length(hits) > 1
        return "the pattern matches $(length(hits)) lines ($(join(hits[1:min(end, 4)], ", "))); it must select one"
    end
    m = match(e.anchor, lines[hits[1]])
    (m === nothing || length(m.captures) != 1 || m.captures[1] === nothing) && return "the pattern must capture one number"
    val = String(m.captures[1])
    # a number, or the word itself for a row whose published form is a word; never a piece of a number
    # (a dropped sign or exponent would make a changed number look unchanged)
    if number_value(val) !== nothing && !(val in skeleton(lines[hits[1]])[2])
        return "the pattern captured \"$val\", which is only a piece of a number of that line"
    end
    (hits[1], val)
end

saved_output(file) = joinpath(EXPECTED[], file)

"""
Is the number a row reads from this line one of the run times that the patterns of its output hide?
True only when the patterns replace the characters of that very number, so a result of the model on a
line that also holds a run time is still compared.
"""
function is_run_time(e, line::AbstractString)
    i = findfirst(x -> saved_name(x) == e.file, TABLE[])
    i === nothing && return false
    m = match(e.anchor, line)
    (m === nothing || length(m.captures) != 1 || m.offsets[1] == 0) && return false
    span = m.offsets[1]:(m.offsets[1] + ncodeunits(m.captures[1]) - 1)
    inside_hidden(line, TABLE[][i].masks, TABLE[][i].skip, span)
end

"""
    check_published(; locate = saved_output, records = true) -> Vector of (id, ok, message)

One result for every published number in test/published.jl. With `records` it checks that the
record still quotes the number, that the unit-test section named for it still exists, and, for
a number that a saved output prints, that the pattern still finds its line and the number there
agrees with the published one at the digits published. `locate` maps the name of an output to
the file to read (the saved copy in expected/ by default). With `records = false` only the
numbers whose output `locate` can find are checked, and only the number: this is how a fresh
run is checked against what was published.
"""
function check_published(; locate = saved_output, records::Bool = true)
    out = Tuple{String,Bool,String,Bool}[]   # id, stands, what was found or is wrong, was it compared at all
    cache = Dict{String,Vector{String}}()
    lines_of(path) = get!(() -> text_lines(read(path, String)), cache, path)
    tests = records && any(e -> !isempty(e.test), NUMBERS[]) ? read(joinpath(@__DIR__, "runtests.jl"), String) : ""
    for e in NUMBERS[]
        problems = String[]; found = String[]; left_out = ""
        if records
            rec = joinpath(ROOT, e.record)
            if !isfile(rec)
                push!(problems, "the record $(e.record) is missing")
            else
                occursin(squash(e.says), squash(read(rec, String))) ||
                    push!(problems, "$(e.record) no longer contains the quote \"$(e.says)\"")
                (number_value(e.published) === nothing ? occursin(e.published, e.says) : states_number(e.says, e.published)) ||
                    push!(problems, "the quote does not state \"$(e.published)\"")
                isempty(problems) && push!(found, "quoted in $(e.record)")
            end
            if !isempty(e.test)
                occursin("section(\"" * e.test * "\")", tests) ? push!(found, "enforced by the unit tests in \"$(e.test)\"") :
                    push!(problems, "test/runtests.jl has no section \"$(e.test)\"")
            end
        end
        if !isempty(e.file)
            path = locate(e.file)
            if path === nothing || !isfile(path)
                records || continue
                push!(problems, "the output $(e.file) is missing")
            else
                r = find_published(lines_of(path), e)
                if r isa String
                    push!(problems, "$(e.file): $r")
                else
                    ln, val = r
                    # a run time differs on every machine: it is checked in the saved copy, not in a fresh output
                    if !records && is_run_time(e, lines_of(path)[ln])
                        left_out = "left out of the fresh check: on this machine that number is a run time"
                    else
                    v = number_value(val)
                    if v === nothing                            # the pattern caught a word, not a number
                        e.range !== nothing ? push!(problems, "$(e.file):$ln: the pattern captured \"$val\", which is not a number, and the row gives a range") :
                        number_value(e.published) !== nothing ? push!(problems, "$(e.file):$ln: the pattern captured \"$val\", not the published number $(e.published)") :
                        strip(val) == strip(e.published) ? push!(found, "$(e.file):$ln still says \"$val\"") :
                            push!(problems, "$(e.file):$ln says \"$val\" where the record says \"$(e.published)\"")
                    elseif e.range !== nothing                  # a word ("half") or a rounded statement: the values that agree with it
                        e.range[1] <= v <= e.range[2] ? push!(found, "$(e.file):$ln prints $val (accepted: $(e.range[1]) to $(e.range[2]))") :
                            push!(problems, "$(e.file):$ln prints $val, outside $(e.range[1]) to $(e.range[2])")
                    elseif number_value(e.published) === nothing
                        # the record states it as "half", "10^6", "about 400": the number read from the output
                        # would be held against nothing, so the row must say what counts as agreeing
                        push!(problems, "the record states it as \"$(e.published)\", which is not a number, and $(e.file):$ln " *
                                        "prints $val: give a `range` the number must fall in, or the number itself")
                    else
                        rounds_to(val, e.published) ? push!(found, "$(e.file):$ln prints $val") :
                            push!(problems, "$(e.file):$ln prints $val, not the published $(e.published)")
                    end
                    end
                end
            end
        elseif !records
            continue
        end
        # compared: this pass really did hold the number against something. A row left out of a pass
        # (a run time on this machine, a record that states it in words) does not count as standing.
        push!(out, (e.id, isempty(problems), !isempty(problems) ? join(problems, "; ") * "   [" * e.meaning * "]" :
                                                isempty(found) && !isempty(left_out) ? left_out :
                                                "$(e.published) $(e.unit): " * join(found, "; ") * (isempty(left_out) ? "" : "; " * left_out),
                    isempty(left_out) || !isempty(found)))
    end
    out
end

"How many published numbers each record has, by what holds them."
function published_summary()
    rows = Dict{Tuple{String,Symbol},Int}()
    for e in NUMBERS[]
        k = (e.record, e.backing); rows[k] = get(rows, k, 0) + 1
    end
    rows
end

const BACKING_WORDS = [:output => "printed by a saved output", :pin => "printed by an output pinned at stage 0",
                       :test => "enforced by a unit test", :script => "printed by a script with no saved output",
                       :notes => "in the notes only", :none => "nothing in the repository holds it"]

# ---------------------------------------------------------------------------------------------
# What to run (test/regress_table.jl)
# ---------------------------------------------------------------------------------------------

include(joinpath(@__DIR__, "regress_table.jl"))

# The tests of this file run it on rows, scripts and folders of their own, so these four can be pointed elsewhere.
const TABLE = Ref{Vector{Any}}(Any[ENTRIES...])            # the rows in use
const EXPECTED = Ref(joinpath(ROOT, "expected"))           # where the saved copies are

const WORK = Ref(joinpath(ROOT, "results", "regress"))     # where the runs are made, one folder per entry
const SCRIPTS = Ref(joinpath(ROOT, "scripts"))             # where the scripts are (the tests point this at scripts of their own)

reference_dir(tier::Symbol) = tier == :record ? EXPECTED[] :
                              tier == :quick  ? joinpath(EXPECTED[], "quick") :
                                                joinpath(EXPECTED[], "pins")

entry_named(name) = (i = findfirst(e -> e.name == name, TABLE[]); i === nothing ? nothing : TABLE[][i])

"The file an entry is judged by: the text file its script writes, or what it printed when it writes none."
output_name(e) = e.output == :stdout ? e.name * ".txt" : e.output
reference_path(e) = joinpath(reference_dir(e.tier), output_name(e))
"The saved copy as test/published.jl names it: its path under expected/ (\"step7.txt\", \"quick/step7_quick.txt\")."
saved_name(e) = replace(relpath(reference_path(e), EXPECTED[]), "\\" => "/")
box(e) = joinpath(WORK[], e.name)
fresh_path(e) = e.output == :stdout ? joinpath(box(e), "stdout.txt") : joinpath(box(e), "results", e.output)
done_path(e) = joinpath(box(e), "done")

# What an entry needs is a file another entry writes. Written `"a.csv" => "b.csv"` it is copied under another
# name: the file a.csv of the entry that writes it stands in this entry's folder as b.csv.
need_from(n) = n isa Pair ? first(n) : n
need_as(n) = n isa Pair ? last(n) : n

"The entry that writes a results file another entry needs: one of the same tier if there is one."
producer(e, need::Pair) = producer(e, first(need))
function producer(e, file::AbstractString)
    cands = [x for x in TABLE[] if x.name != e.name && (file in x.makes || x.output == file)]
    isempty(cands) && error("the table has no entry that writes $file, which $(e.name) needs")
    i = findfirst(x -> x.tier == e.tier, cands)
    cands[i === nothing ? 1 : i]
end

function source_files()
    files = [joinpath(ROOT, "Project.toml")]
    for (dir, _, names) in walkdir(joinpath(ROOT, "src")), n in names
        endswith(n, ".jl") && push!(files, joinpath(dir, n))
    end
    files
end

"When the code an entry runs was last changed: the package, the project file, its script, its inputs."
code_time(e) = maximum(mtime, vcat(source_files(), joinpath(SCRIPTS[], e.script), [joinpath(ROOT, f) for f in e.inputs]))

"""
What a run of an entry consists of, in words: its script and arguments, what it is given and what it is
judged by. Kept in the entry's `done` marker, so that an entry whose row of the table has changed since it
ran is not taken for up to date.
"""
recipe(e) = string("scripts/", e.script, isempty(e.args) ? "" : " " * join(e.args, " "), e.threads ? " (threads)" : "",
                   isempty(e.needs) ? "" : "; needs " * join((n isa Pair ? "$(first(n)) as $(last(n))" : n for n in e.needs), ", "),
                   isempty(e.inputs) ? "" : "; reads " * join(e.inputs, ", "),
                   "; judged by ", e.output == :stdout ? "what it prints" : e.output)

"The recipe the entry's last finished run was made with, or nothing."
function ran_as(e)
    isfile(done_path(e)) || return nothing
    for l in eachline(done_path(e))
        startswith(l, "recipe=") && return String(chopprefix(l, "recipe="))
    end
    nothing
end

"Has the entry been run as its row now says, since its code last changed and since everything it needs was last run?"
function up_to_date(e)
    isfile(done_path(e)) && isfile(fresh_path(e)) || return false
    ran_as(e) == recipe(e) || return false
    t = mtime(done_path(e))
    t >= code_time(e) || return false
    all(n -> (p = producer(e, n); up_to_date(p) && mtime(done_path(p)) <= t && isfile(joinpath(box(p), "results", need_from(n)))), e.needs)
end

"""
    plan(selected) -> entries to run, in an order in which everything needed comes first

The selected entries, and whatever they need (and that needs, and so on) that is missing, older
than the code, or older than something else that will be run.
"""
function plan(selected)
    will = Dict{String,Any}(e.name => e for e in selected)
    closure = Dict{String,Any}()
    grow(e) = for n in e.needs
        p = producer(e, n)
        haskey(closure, p.name) || (closure[p.name] = p; grow(p))
    end
    foreach(grow, selected)
    changed = true
    while changed
        changed = false
        for p in values(closure)
            haskey(will, p.name) && continue
            if !up_to_date(p) || any(n -> haskey(will, producer(p, n).name), p.needs)
                will[p.name] = p; changed = true
            end
        end
    end
    ordered = Any[]; seen = Set{String}()
    visit(e) = begin
        e.name in seen && return
        push!(seen, e.name)
        for n in e.needs
            p = producer(e, n)
            haskey(will, p.name) && visit(p)
        end
        push!(ordered, e)
    end
    foreach(e -> haskey(will, e.name) && visit(e), TABLE[])      # the table's own order where nothing forces another
    ordered
end

"Check one entry's fresh output (a file, by default the one its own run wrote) against its reference."
function check_entry(e, new::AbstractString = fresh_path(e))
    ref = reference_path(e)
    isfile(new) || return (:notrun, "not run", nothing)
    isfile(ref) || return (:noref, "no saved copy yet ($(relpath(ref, ROOT)))", nothing)
    c = compare_text(read(new, String), read(ref, String); masks = e.masks, skip = e.skip)
    (c.verdict, describe(c), c)
end

"""
Run one entry in its own folder, from nothing: a copy of its script, copies of what it is
declared to need, and an empty results folder. Returns (ok, seconds, message).
"""
function run_entry(e; threads::AbstractString = "auto")
    b = box(e)
    rm(b; recursive = true, force = true)
    foreach(d -> mkpath(joinpath(b, d)), ("scripts", "results", "figures"))
    cp(joinpath(SCRIPTS[], e.script), joinpath(b, "scripts", e.script))
    for f in e.inputs
        mkpath(dirname(joinpath(b, f))); cp(joinpath(ROOT, f), joinpath(b, f))
    end
    for n in e.needs
        p = producer(e, n)
        from = joinpath(box(p), "results", need_from(n))
        isfile(from) || return (false, 0.0, "needs $(need_from(n)), which $(p.name) did not write")
        cp(from, joinpath(b, "results", need_as(n)))
    end
    nt = e.threads ? threads : "1"
    cmd = `$(Base.julia_cmd()) --project=$ROOT --threads=$nt $(joinpath(b, "scripts", e.script)) $(e.args)`
    t0 = time()
    p = run(pipeline(ignorestatus(Cmd(cmd; dir = b)); stdout = joinpath(b, "stdout.txt"), stderr = joinpath(b, "stderr.txt")))
    dt = time() - t0
    # the script's own checks first: not every script ends with a failing status when one of them fails
    fails = isfile(fresh_path(e)) ? failed_checks(read(fresh_path(e), String)) : String[]
    if !isempty(fails)
        return (false, dt, "$(length(fails)) of the script's own checks failed: " * join(first.(fails[1:min(end, 3)], 160), " | "))
    end
    if p.exitcode != 0
        # say why: the line of the error itself if there is one, otherwise the last lines it wrote
        err = isfile(joinpath(b, "stderr.txt")) ? text_lines(read(joinpath(b, "stderr.txt"), String)) : String[]
        i = findfirst(l -> startswith(l, "ERROR:"), err)
        why = i === nothing ? join(last(err, 3), " | ") : err[i]
        return (false, dt, "the script stopped with status $(p.exitcode)" * (isempty(strip(why)) ? "" : ": " * first(why, 300)))
    end
    isfile(fresh_path(e)) || return (false, dt, "the script finished but did not write $(output_name(e))")
    write(done_path(e), "seconds=$(round(dt, digits = 1)) threads=$(nt == "auto" ? Sys.CPU_THREADS : nt)\nrecipe=$(recipe(e))\n")
    (true, dt, "")
end

"The lines of an output that report one of the script's own checks as failed."
failed_checks(text::AbstractString) = [l for l in text_lines(text) if startswith(l, "FAIL")]

function select(names)
    chosen = Any[]
    for n in names
        if n in ("quick", "record", "pin")
            append!(chosen, [e for e in TABLE[] if e.tier == Symbol(n)])
        elseif n == "all"
            append!(chosen, TABLE[])
        elseif n in ("cmbe", "aps")            # the record outputs that hold a number of that submission's record
            files = Set(p.file for p in NUMBERS[] if occursin(n * "_record", p.record) && !isempty(p.file))
            found = [e for e in TABLE[] if e.tier == :record && saved_name(e) in files]
            isempty(found) && error("no saved output holds a number of refs/$(n)_record.md")
            append!(chosen, found)
        else
            e = entry_named(n)
            e === nothing && error("no entry named \"$n\" (try `list`)")
            push!(chosen, e)
        end
    end
    order = Dict(e.name => i for (i, e) in enumerate(TABLE[]))
    unique(sort(chosen; by = e -> order[e.name]))
end

clock(s::Real) = s < 90 ? string(round(Int, s), " s") : s < 5400 ? string(round(s / 60, digits = 1), " min") : string(round(s / 3600, digits = 1), " h")

const TAGS = Dict(:same => "same   ", :moved => "MOVED  ", :broken => "BROKEN ", :failed => "FAILED ",
                  :notrun => "not run", :noref => "no copy", :stale => "STALE  ")

"""
Print one line per entry and the numbers that moved. `path_of(e)` gives the fresh file to read.
Returns the counts by outcome.
"""
function report(entries, path_of; ran = Dict{String,Any}(), stale = e -> false)
    counts = Dict{Symbol,Int}()
    println()
    for e in entries
        status, msg, c = check_entry(e, path_of(e))
        if haskey(ran, e.name) && !ran[e.name][1]
            status, msg, c = :failed, ran[e.name][3], nothing
        elseif status in (:same, :moved, :broken) && stale(e)
            status, msg = :stale, "written before the code was last changed, so it says nothing about the code as it is now (it reads: $msg)"
        end
        counts[status] = get(counts, status, 0) + 1
        time_note = haskey(ran, e.name) ? "  [" * clock(ran[e.name][2]) * "]" : ""
        println(rpad(e.name, 36), " ", TAGS[status], "  ", msg, time_note)
        if c !== nothing && c.verdict != :same && status != :stale
            for m in first(sort(c.moved; by = m -> -m.rel), 8)
                println("      line ", m.line, ": ", m.old, " -> ", m.new, "  (", percent(m.rel), ")   | ", strip(first(m.text, 110)))
            end
            length(c.moved) > 8 && println("      ... and ", length(c.moved) - 8, " more")
            foreach(b -> println("      ", b), c.broken)
        end
    end
    counts
end

"How a pass over the published numbers went: `N of M stand`, and what was left out of it."
function published_line(what, rows, tag)
    compared = [r for r in rows if r[4]]
    out = count(r -> r[2], compared) == length(compared) ? 0 : 1
    println("published numbers, ", what, ": ", count(r -> r[2], compared), " of ", length(compared), " stand",
            length(rows) > length(compared) ? ", " * string(length(rows) - length(compared)) * " not compared" : "")
    for r in rows
        r[2] || println("   ", tag, "  ", r[1], ": ", r[3])
    end
    for r in rows
        (r[2] && !r[4]) && println("   LEFT OUT  ", r[1], ": ", r[3])
    end
    out
end

"The published numbers: in the records and the saved outputs, and in the fresh outputs `fresh(file)` can find."
function report_published(fresh)
    println()
    worst = published_line("in the records and the saved outputs", check_published(), "FAIL")
    now = check_published(; locate = fresh, records = false)
    isempty(now) || (worst = max(worst, published_line("in the fresh outputs", now, "CHANGED")))
    worst
end

function verdict(counts, worst_published)
    checked = get(counts, :same, 0) + get(counts, :moved, 0) + get(counts, :broken, 0)
    bad = get(counts, :moved, 0) + get(counts, :broken, 0) + get(counts, :failed, 0) + get(counts, :stale, 0) + get(counts, :noref, 0)
    parts = [string(get(counts, k, 0), " ", strip(lowercase(TAGS[k]))) for k in (:same, :moved, :broken, :failed, :stale, :noref, :notrun) if get(counts, k, 0) > 0]
    println("\n", isempty(parts) ? "nothing to check" : join(parts, ", "))
    (checked > 0 && bad == 0 && worst_published == 0) ? 0 : 1
end

function take_option!(args, name, default)
    value = default
    while (i = findfirst(==(name), args)) !== nothing
        i < length(args) || error("$name needs a value")
        value = args[i + 1]; deleteat!(args, i:(i + 1))
    end
    value
end

function main(args)
    args = collect(String, args)
    results = abspath(take_option!(args, "--results", joinpath(ROOT, "results")))
    WORK[] = abspath(take_option!(args, "--work", WORK[]))
    jobs = parse(Int, take_option!(args, "--jobs", "1"))
    threads = take_option!(args, "--threads", "auto")
    cmd = isempty(args) ? "check" : popfirst!(args)
    if cmd == "list"
        println(rpad("name", 36), " tier    about     run as")
        for e in TABLE[]
            println(rpad(e.name, 36), " ", rpad(e.tier, 7), " ", rpad(clock(60 * e.minutes), 9), " ", recipe(e))
        end
        for t in (:quick, :record, :pin)
            println(rpad(t, 7), " ", count(e -> e.tier == t, TABLE[]), " entries, about ", clock(60 * sum((e.minutes for e in TABLE[] if e.tier == t); init = 0.0)), " one after another")
        end
        return 0
    elseif cmd == "compare"
        length(args) == 2 || error("compare needs two files: the fresh one, then the saved one")
        # the saved copy names the row it belongs to, so the same run times are left out here as in `check`
        i = findfirst(x -> basename(reference_path(x)) == basename(args[2]), TABLE[])
        e = i === nothing ? nothing : TABLE[][i]
        println(e === nothing ? "no row of the table is judged by a file of that name: nothing is left out of this comparison" :
                isempty(e.masks) && isempty(e.skip) ? "the row $(e.name) has nothing left out of its comparison" :
                "as for the row $(e.name): its run times are left out")
        c = e === nothing ? compare_text(read(args[1], String), read(args[2], String)) :
            compare_text(read(args[1], String), read(args[2], String); masks = e.masks, skip = e.skip)
        println(c.verdict == :same ? "same: " : c.verdict == :moved ? "MOVED: " : "BROKEN: ", describe(c))
        for m in sort(c.moved; by = m -> -m.rel)
            println("  line ", m.line, ": ", m.old, " -> ", m.new, "  (", percent(m.rel), ")")
        end
        foreach(b -> println("  ", b), c.broken)
        return c.verdict == :same ? 0 : 1
    elseif cmd == "published"
        w = report_published(f -> nothing)
        println()
        for (k, words) in BACKING_WORDS
            n = count(e -> e.backing == k, NUMBERS[])
            n > 0 && println(lpad(n, 5), "  ", words)
        end
        return w
    elseif cmd == "check"
        # scripts run by hand write into results/: compare what is there. An entry that only prints
        # (no text file) can be checked by `run` alone.
        # With no names: whatever outputs of the record are there. The quick and pinned outputs were made in folders
        # holding only what their table rows name; run by hand beside other results some of them read more and differ.
        entries = [e for e in (isempty(args) ? [e for e in TABLE[] if e.tier == :record] : select(args)) if e.output != :stdout]
        path_of = e -> joinpath(results, e.output)
        stale = e -> isfile(path_of(e)) && mtime(path_of(e)) < code_time(e)
        isempty(args) && (entries = [e for e in entries if isfile(path_of(e))])
        counts = report(entries, path_of; stale = stale)
        by_file = Dict(saved_name(e) => path_of(e) for e in entries)
        w = report_published(f -> get(by_file, f, nothing))
        return verdict(counts, w)
    elseif cmd == "run"
        isempty(args) && error("run what? a tier (quick, record, pin), `all`, or entry names")
        selected = select(args)
        todo = plan(selected)
        extra = [e.name for e in todo if !(e in selected)]
        println("to run: ", length(todo), " entr", length(todo) == 1 ? "y" : "ies", ", about ", clock(60 * sum(e.minutes for e in todo)), " one after another",
                isempty(extra) ? "" : " (with " * join(extra, ", ") * ", needed first)")
        ran = Dict{String,Any}()
        run_all(todo, ran, jobs, threads)
        counts = report(selected, fresh_path; ran = ran)
        by_file = Dict(saved_name(e) => fresh_path(e) for e in selected)
        w = report_published(f -> get(by_file, f, nothing))
        return verdict(counts, w)
    elseif cmd == "status"
        # what the last `run` of each entry left in its folder; runs nothing
        selected = isempty(args) ? [e for e in TABLE[] if isdir(box(e))] : select(args)
        counts = report(selected, fresh_path; stale = e -> isfile(fresh_path(e)) && !up_to_date(e))
        by_file = Dict(saved_name(e) => fresh_path(e) for e in selected)
        w = report_published(f -> get(by_file, f, nothing))
        return verdict(counts, w)
    elseif cmd == "hidden"
        # what is not compared: the run times the patterns of the table hide, shown on each saved copy
        for e in (isempty(args) ? [e for e in TABLE[] if !isempty(e.masks) || !isempty(e.skip)] : select(args))
            isfile(reference_path(e)) || (println(e.name, ": no saved copy yet"); continue)
            h = hidden(read(reference_path(e), String), e.masks, e.skip)
            println(e.name, ": ", sum((x[2] for x in h); init = 0), " run times hidden on ", length(h), " of the lines of ", relpath(reference_path(e), ROOT))
            for (i, n, l, m) in h
                println("  line ", i, ": ", first(strip(m), 230))
            end
        end
        return 0
    elseif cmd == "pin"
        isempty(args) && error("pin what? entry names, or the tier `quick` or `pin`")
        for e in select(args)
            e.tier == :record && error("$(e.name) belongs to the record (expected/): this tool never rewrites it. If the record must change, change it by hand and say why in the commit.")
            up_to_date(e) || error("$(e.name): no run of the code as it is now to pin; `run $(e.name)` first")
            isempty(failed_checks(read(fresh_path(e), String))) || error("$(e.name): its output reports a failed check; a failing output is not saved as a reference")
            mkpath(dirname(reference_path(e)))
            write(reference_path(e), replace(read(fresh_path(e), String), "\r\n" => "\n"))
            println("pinned ", relpath(reference_path(e), ROOT))
        end
        return 0
    else
        error("unknown command \"$cmd\"; see the top of test/regress.jl")
    end
end

"""
    has_room(e, running, wide_waits, jobs) -> may entry `e` start now?

`running` are the entries running now; `wide_waits` says whether an entry that uses every core is ready
and waiting its turn. One at a time when `jobs` is 1. Otherwise an entry that uses every core runs with at
most one single-threaded entry beside it and never with another of its own kind; while one of them is
running or waiting, the single-threaded entries keep to that one place, and once none is left they run
`jobs` at a time. The machine is neither idle nor badly overbooked.
"""
function has_room(e, running, wide_waits::Bool, jobs::Int)
    jobs == 1 && return isempty(running)
    a_wide_one = any(x -> x.threads, running)
    singles = count(x -> !x.threads, running)
    e.threads ? (!a_wide_one && singles <= 1) : singles + 1 <= (a_wide_one || wide_waits ? 1 : jobs)
end

"""
Run the planned entries: one at a time by default, with `--jobs N` as `has_room` allows. An entry starts
only when everything it needs from this run has finished, and is skipped when something it needs failed.
"""
function run_all(todo, ran, jobs::Int, threads::AbstractString)
    pending = collect(todo)
    running = Dict{String,Task}()
    named = Dict(e.name => e for e in todo)
    planned = Set(e.name for e in todo)
    note = ReentrantLock()
    blocked(e) = any(n -> (p = producer(e, n).name; p in planned && !(haskey(ran, p) && ran[p][1])), e.needs)
    failed_need(e) = any(n -> (p = producer(e, n).name; haskey(ran, p) && !ran[p][1]), e.needs)
    while !isempty(pending) || !isempty(running)
        for (n, t) in collect(running)
            istaskdone(t) && delete!(running, n)
        end
        i = 1
        while i <= length(pending)
            e = pending[i]
            if failed_need(e)
                ran[e.name] = (false, 0.0, "not run: something it needs failed"); deleteat!(pending, i)
                println("  skip   ", e.name); continue
            end
            wide_waits = any(x -> x.threads && !blocked(x) && !failed_need(x), pending)
            if !blocked(e) && has_room(e, [named[n] for n in keys(running)], wide_waits, jobs)
                deleteat!(pending, i)
                println("  start  ", e.name, "  (about ", clock(60 * e.minutes), ")"); flush(stdout)
                running[e.name] = @async begin
                    r = try
                        run_entry(e; threads = threads)
                    catch err
                        (false, 0.0, "could not be run: " * sprint(showerror, err))
                    end
                    lock(note) do
                        ran[e.name] = r
                        println("  ", r[1] ? "done   " : "FAILED ", e.name, "  [", clock(r[2]), "]", r[1] ? "" : "  " * r[3]); flush(stdout)
                    end
                end
            else
                i += 1
            end
        end
        sleep(0.2)
    end
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    exit(Regress.main(ARGS))
end
