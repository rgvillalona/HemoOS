# Pictures of a Step 4 run: a still map of the channel (SVG) and a page that plays the run back
# (one HTML file with a canvas; it needs no package and no network, only a browser).
#
# A channel is far longer than it is tall, so both stretch the vertical scale.

const CLOT_GEL_GREY = "#a3a29c"
const CLOT_PATCH = "#eb6834"
const CLOT_ALPHABET = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"

"""
    clot_snapshot(st, ch, m)

The present state of a run in the form the picture writers take: `(t, Q, kb, kt, A, C)` with `Q`
the flow as a share of its starting value and `C` the share of the fibrinogen converted.
"""
clot_snapshot(st::ClotState, ch::ClotChannel, m::FibrinModel) =
    (t = st.t, Q = st.Q / ch.Q0, kb = copy(st.kb), kt = copy(st.kt), A = Float32.(st.A), C = Float32.(st.P ./ m.F0))

"Smallest opening of a snapshot (m): over the columns and the passages between neighbouring columns, as `min_gap`."
function _snap_gap(s, ch::ClotChannel)
    g = minimum(ch.ny - s.kb[i] - s.kt[i] for i in 1:ch.nx)
    for i in 1:(ch.nx - 1)
        g = min(g, ch.ny - max(s.kb[i], s.kb[i + 1]) - max(s.kt[i], s.kt[i + 1]))
    end
    max(g, 0) * ch.dy
end

"Colour band (1 to the number of colours of FIELD_RAMP) of a value on a scale from 0 to `zmax`."
_clot_band(z::Real, zmax::Real) = clamp(floor(Int, z / zmax * length(FIELD_RAMP)) + 1, 1, length(FIELD_RAMP))

"A length for a label: no decimal when it is a whole number."
_flen(v::Real) = abs(v - round(v)) < 0.05 ? string(round(Int, v)) : _fnum(v)

"A tick step (in the units of `span`) giving 4 to 9 ticks."
function _nice_step(span::Real)
    raw = span / 6
    mag = 10.0^floor(log10(raw))
    for f in (1.0, 2.0, 2.5, 5.0, 10.0)
        f * mag >= raw && return f * mag
    end
    10 * mag
end

"""
    svg_clot(path, snap, ch, m; title = "", amax = 30.0, width = 900)

Still picture of one snapshot: thrombin above, fibrin below, gel in grey, the tissue-factor patch
marked under the lower wall. Distances along the channel are measured from the start of the
patch. `amax` is the thrombin concentration (nM) at the dark end of the scale.
"""
function svg_clot(path::AbstractString, snap, ch::ClotChannel, m::FibrinModel; title::AbstractString = "",
                  amax::Real = 30.0, width::Integer = 900)
    nx, ny = ch.nx, ch.ny
    ml, mr = 64, 176
    pw = width - ml - mr
    sh = 100
    y1 = 78
    y2 = y1 + sh + 62
    height = y2 + sh + 64
    cw = pw / nx
    rh = sh / ny
    nb = length(FIELD_RAMP)
    band(z, zmax) = _clot_band(z, zmax)
    gelcell(i, j) = j <= snap.kb[i] || j > ny - snap.kt[i]
    um = 1e6
    X(xm) = ml + xm / ch.L * pw
    stretch = (sh / ch.H) / (pw / ch.L)
    open(path, "w") do io
        println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"$width\" height=\"$height\" viewBox=\"0 0 $width $height\" font-family=\"Helvetica, Arial, sans-serif\" font-size=\"13\">")
        println(io, "<rect width=\"$width\" height=\"$height\" fill=\"white\"/>")
        isempty(title) || println(io, "<text x=\"$ml\" y=\"24\" font-size=\"15\" font-weight=\"bold\" fill=\"#0b0b0b\">", _fesc(title), "</text>")
        println(io, "<text x=\"$ml\" y=\"44\" fill=\"#52514e\">", _fesc(string("at ", _fnum(snap.t), " s: flow ", round(Int, 100 * snap.Q),
                "% of its starting value, smallest opening ", _flen(_snap_gap(snap, ch) * um), " µm")), "</text>")
        for (ytop, Z, zmax, label, lo, hi) in ((y1, snap.A, Float64(amax), "Thrombin (nM)", "0", string(_flen(amax), " or more")),
                                                (y2, snap.C, 1.0, "Fibrin (share of the plasma fibrinogen converted)", "0%", "100%"))
            println(io, "<text x=\"$ml\" y=\"$(ytop - 8)\" font-weight=\"bold\" fill=\"#0b0b0b\">", _fesc(label), "</text>")
            println(io, "<g shape-rendering=\"crispEdges\">")
            key(i, j) = gelcell(i, j) ? 0 : band(Z[i, j], zmax)
            for j in 1:ny
                i = 1
                while i <= nx
                    k = key(i, j)
                    i2 = i
                    while i2 < nx && key(i2 + 1, j) == k
                        i2 += 1
                    end
                    col = k == 0 ? CLOT_GEL_GREY : FIELD_RAMP[k]
                    println(io, "<rect x=\"", _fnum(ml + (i - 1) * cw), "\" y=\"", _fnum(ytop + sh - j * rh), "\" width=\"", _fnum((i2 - i + 1) * cw + 0.6),
                            "\" height=\"", _fnum(rh + 0.6), "\" fill=\"", col, "\"/>")
                    i = i2 + 1
                end
            end
            println(io, "</g>")
            println(io, "<rect x=\"$ml\" y=\"$ytop\" width=\"$pw\" height=\"$sh\" fill=\"none\" stroke=\"#0b0b0b\" stroke-width=\"1\"/>")
            println(io, "<rect x=\"", _fnum(X(ch.x0)), "\" y=\"$(ytop + sh + 3)\" width=\"", _fnum(X(ch.x1) - X(ch.x0)), "\" height=\"5\" fill=\"$CLOT_PATCH\"/>")
            println(io, "<text x=\"$(ml - 8)\" y=\"$(ytop + sh)\" text-anchor=\"end\" fill=\"#52514e\">0</text>")
            println(io, "<text x=\"$(ml - 8)\" y=\"$(ytop + 10)\" text-anchor=\"end\" fill=\"#52514e\">", _flen(ch.H * um), " µm</text>")
            # key in the right margin
            kx = ml + pw + 22
            for b in 1:nb
                println(io, "<rect x=\"$kx\" y=\"", _fnum(ytop + sh - b * sh / nb), "\" width=\"14\" height=\"", _fnum(sh / nb + 0.5), "\" fill=\"", FIELD_RAMP[b], "\"/>")
            end
            println(io, "<rect x=\"$kx\" y=\"$ytop\" width=\"14\" height=\"$sh\" fill=\"none\" stroke=\"#0b0b0b\" stroke-width=\"0.5\"/>")
            println(io, "<text x=\"$kx\" y=\"$(ytop + sh + 15)\" fill=\"#52514e\">", _fesc(lo), "</text>")
            println(io, "<text x=\"$(kx + 20)\" y=\"$(ytop + 10)\" fill=\"#52514e\">", _fesc(hi), "</text>")
            if zmax == 1.0
                yg = ytop + sh - m.theta * sh
                println(io, "<line x1=\"$(kx - 4)\" y1=\"", _fnum(yg), "\" x2=\"$(kx + 18)\" y2=\"", _fnum(yg), "\" stroke=\"#0b0b0b\" stroke-width=\"1\"/>")
                println(io, "<text x=\"$(kx + 20)\" y=\"", _fnum(yg + 4), "\" fill=\"#52514e\">gel point ", round(Int, 100 * m.theta), "%</text>")
            end
        end
        println(io, "<text x=\"", _fnum((X(ch.x0) + X(ch.x1)) / 2), "\" y=\"$(y1 + sh + 24)\" text-anchor=\"middle\" fill=\"#9a3d12\">tissue-factor patch</text>")
        # flow arrow, gel key
        ya = y1 - 28
        println(io, "<line x1=\"$(ml + pw - 96)\" y1=\"$ya\" x2=\"$(ml + pw - 46)\" y2=\"$ya\" stroke=\"#52514e\" stroke-width=\"1.5\"/>")
        println(io, "<path d=\"M $(ml + pw - 46) $(ya - 4) L $(ml + pw - 38) $ya L $(ml + pw - 46) $(ya + 4) Z\" fill=\"#52514e\"/>")
        println(io, "<text x=\"$(ml + pw - 32)\" y=\"$(ya + 4)\" fill=\"#52514e\">flow</text>")
        kx = ml + pw + 22
        println(io, "<rect x=\"$kx\" y=\"$(y2 + sh + 20)\" width=\"14\" height=\"14\" fill=\"$CLOT_GEL_GREY\"/>")
        println(io, "<text x=\"$(kx + 20)\" y=\"$(y2 + sh + 32)\" fill=\"#52514e\">fibrin gel</text>")
        # axis along the channel, measured from the start of the patch
        step = _nice_step(ch.L * um)
        ya2 = y2 + sh + 12
        v = ceil(-ch.x0 * um / step) * step
        while v <= (ch.L - ch.x0) * um + 1e-9
            xp = X(ch.x0 + v / um)
            println(io, "<line x1=\"", _fnum(xp), "\" y1=\"$(y2 + sh)\" x2=\"", _fnum(xp), "\" y2=\"$(y2 + sh + 4)\" stroke=\"#0b0b0b\" stroke-width=\"1\"/>")
            println(io, "<text x=\"", _fnum(xp), "\" y=\"$(ya2 + 14)\" text-anchor=\"middle\" fill=\"#52514e\">", _flen(abs(v) < 1e-9 * step ? 0.0 : v), "</text>")
            v += step
        end
        println(io, "<text x=\"", _fnum(ml + pw / 2), "\" y=\"$(ya2 + 36)\" text-anchor=\"middle\" fill=\"#0b0b0b\">distance from the start of the patch (µm); height stretched ",
                round(Int, stretch), " times</text>")
        println(io, "</svg>")
    end
    path
end

# One character per (averaged) cell: the index of its colour band, the same bands as in `svg_clot`.
function _encode_field(Z::AbstractMatrix, zmax::Real, block::Integer, nxd::Integer, ny::Integer)
    length(FIELD_RAMP) <= length(CLOT_ALPHABET) || error("_encode_field: more colour bands than characters")
    buf = Vector{UInt8}(undef, nxd * ny)
    nx = size(Z, 1)
    @inbounds for j in 1:ny, id in 1:nxd
        a = (id - 1) * block + 1
        b = min(id * block, nx)
        s = 0.0
        for i in a:b
            s += Z[i, j]
        end
        buf[(j - 1) * nxd + id] = codeunit(CLOT_ALPHABET, _clot_band(s / (b - a + 1), zmax))
    end
    String(buf)
end

# Gel thickness per block of `block` columns, for the playback page. A block shows as closed if
# one of its columns is filled with gel or, when columns are averaged, if the openings of two
# neighbouring columns (inside the block, or its last column and the next one) do not overlap:
# the flow model stops the flow in both cases. Otherwise it shows the mean thickness, with at
# least one cell open, and a layer thinner than half a cell is still drawn as one cell.
function _down_gel(kb::AbstractVector{<:Integer}, kt::AbstractVector{<:Integer}, block::Integer, nxd::Integer, ny::Integer)
    nx = length(kb)
    b = Vector{Int}(undef, nxd)
    t = Vector{Int}(undef, nxd)
    for id in 1:nxd
        r = ((id - 1) * block + 1):min(id * block, nx)
        closed = any(i -> kb[i] + kt[i] >= ny, r) ||
                 (block > 1 && any(i -> i < nx && ny - max(kb[i], kb[i + 1]) - max(kt[i], kt[i + 1]) <= 0, r))
        if closed
            bb = min(maximum(view(kb, r)), ny)
            b[id] = bb
            t[id] = ny - bb
        else
            bb = round(Int, sum(view(kb, r)) / length(r))
            tt = round(Int, sum(view(kt, r)) / length(r))
            bb == 0 && any(>(0), view(kb, r)) && (bb = 1)
            tt == 0 && any(>(0), view(kt, r)) && (tt = 1)
            bb = min(bb, ny - 1)
            b[id] = bb
            t[id] = min(tt, ny - 1 - bb)
        end
    end
    (b, t)
end

const _CLOT_PAGE = raw"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>@TITLE@</title>
<style>
:root { --bg:#ffffff; --fg:#0b0b0b; --muted:#52514e; --line:#d9d8d2; }
@media (prefers-color-scheme: dark) { :root { --bg:#161615; --fg:#f2f1ec; --muted:#b5b4ad; --line:#3a3a37; } }
body { background:var(--bg); color:var(--fg); font:15px/1.45 system-ui, "Segoe UI", Helvetica, Arial, sans-serif; margin:0; }
main { max-width:960px; margin:0 auto; padding:20px 16px 40px; }
h1 { font-size:20px; margin:0 0 4px; } p { margin:6px 0; } .muted { color:var(--muted); }
.panel { margin-top:18px; } .panel h2 { font-size:14px; margin:0 0 6px; font-weight:600; }
canvas { width:100%; height:auto; display:block; background:#fff; border:1px solid var(--line); }
.controls { display:flex; gap:12px; align-items:center; margin-top:16px; flex-wrap:wrap; }
button, select { font:inherit; padding:6px 14px; border:1px solid var(--line); background:transparent; color:var(--fg); border-radius:6px; }
button { cursor:pointer; min-width:84px; }
input[type=range] { flex:1; min-width:200px; }
.read { display:grid; grid-template-columns:repeat(auto-fit,minmax(170px,1fr)); gap:10px; margin-top:14px; }
.read div { border:1px solid var(--line); border-radius:6px; padding:8px 10px; }
.read b { display:block; font-size:20px; font-variant-numeric:tabular-nums; }
.key { display:flex; align-items:center; gap:6px; font-size:13px; color:var(--muted); margin-top:5px; flex-wrap:wrap; }
.sw { display:inline-block; width:14px; height:14px; }
</style></head><body><main>
<h1>@TITLE@</h1>
<p class="muted">@SUBTITLE@</p>
<div class="read">
<div><span class="muted">time</span><b id="rt"></b></div>
<div><span class="muted">flow (share of the starting flow)</span><b id="rq"></b></div>
<div><span class="muted">smallest opening</span><b id="rg"></b></div>
<div><span class="muted">state</span><b id="rs" style="font-size:16px"></b></div>
</div>
<div class="controls"><button id="play" type="button">Play</button>
<input id="sl" type="range" min="0" value="0" step="1" aria-label="time">
<label class="muted">playback <select id="sp"><option value="1">slow</option><option value="3" selected>normal</option><option value="10">fast</option></select></label></div>
<div class="panel"><h2>Thrombin (nM)</h2><canvas id="ca" width="900" height="170"></canvas><div class="key" id="ka"></div></div>
<div class="panel"><h2>Fibrin (share of the plasma fibrinogen converted)</h2><canvas id="cc" width="900" height="170"></canvas><div class="key" id="kc"></div></div>
<div class="panel"><h2>Flow through the vessel against time</h2><canvas id="cq" width="900" height="210"></canvas></div>
<p class="muted">@NOTES@</p>
</main>
<script>
const D = @DATA@;
const RAMP = @RAMP@;
const ALPH = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
const LUT = new Uint8Array(128); for (let i = 0; i < 64; i++) LUT[ALPH.charCodeAt(i)] = i;
const hex = c => [parseInt(c.slice(1, 3), 16), parseInt(c.slice(3, 5), 16), parseInt(c.slice(5, 7), 16)];
const RGB = RAMP.map(hex), GEL = hex("#a3a29c");
const N = D.t.length;
const off = document.createElement('canvas'); off.width = D.nx; off.height = D.ny;
const ML = 52, MR = 12, MT = 10, MB = 46;
function niceStep(span) { const raw = span / 6, mag = Math.pow(10, Math.floor(Math.log10(raw))); for (const f of [1, 2, 2.5, 5, 10]) if (f * mag >= raw) return f * mag; return 10 * mag; }
function tick(v, step) { let d = 0; while (d < 4 && Math.abs(step * Math.pow(10, d) - Math.round(step * Math.pow(10, d))) > 1e-9) d++; return (Math.abs(v) < step * 1e-6 ? 0 : v).toFixed(d); }
function drawField(id, str, k) {
  const cv = document.getElementById(id), ctx = cv.getContext('2d'), W = cv.width, H = cv.height, pw = W - ML - MR, ph = H - MT - MB;
  ctx.fillStyle = '#fff'; ctx.fillRect(0, 0, W, H);
  const octx = off.getContext('2d'), img = octx.createImageData(D.nx, D.ny), kb = D.kb[k], kt = D.kt[k];
  for (let j = 0; j < D.ny; j++) for (let i = 0; i < D.nx; i++) {
    const gel = j < kb[i] || j >= D.ny - kt[i];
    const c = gel ? GEL : RGB[Math.min(RGB.length - 1, LUT[str.charCodeAt(j * D.nx + i)])];
    const o = ((D.ny - 1 - j) * D.nx + i) * 4;
    img.data[o] = c[0]; img.data[o + 1] = c[1]; img.data[o + 2] = c[2]; img.data[o + 3] = 255;
  }
  octx.putImageData(img, 0, 0);
  ctx.imageSmoothingEnabled = false; ctx.drawImage(off, ML, MT, pw, ph);
  ctx.strokeStyle = '#0b0b0b'; ctx.lineWidth = 1; ctx.strokeRect(ML + 0.5, MT + 0.5, pw - 1, ph - 1);
  const X = um => ML + (um + D.x0) / D.L * pw;
  ctx.fillStyle = '#eb6834'; ctx.fillRect(X(0), MT + ph + 3, X(D.patch) - X(0), 5);
  ctx.fillStyle = '#52514e'; ctx.font = '12px Helvetica, Arial, sans-serif'; ctx.textAlign = 'right';
  ctx.fillText('0', ML - 6, MT + ph); ctx.fillText(D.H + ' µm', ML - 6, MT + 11);
  ctx.textAlign = 'center';
  const step = niceStep(D.L);
  for (let v = Math.ceil(-D.x0 / step) * step; v <= D.L - D.x0 + 1e-9; v += step) {
    ctx.strokeStyle = '#0b0b0b'; ctx.beginPath(); ctx.moveTo(X(v), MT + ph); ctx.lineTo(X(v), MT + ph + 4); ctx.stroke();
    ctx.fillText(tick(v, step), X(v), MT + ph + 24);
  }
  ctx.fillStyle = '#0b0b0b'; ctx.fillText('distance from the start of the patch (µm)', ML + pw / 2, MT + ph + 41);
}
function drawFlow(k) {
  const cv = document.getElementById('cq'), ctx = cv.getContext('2d'), W = cv.width, H = cv.height, mt = 12, mb = 40, pw = W - ML - MR, ph = H - mt - mb;
  ctx.fillStyle = '#fff'; ctx.fillRect(0, 0, W, H);
  const tmax = D.t[N - 1] || 1, X = t => ML + t / tmax * pw, Y = q => mt + ph - q * ph;
  ctx.strokeStyle = '#d9d8d2'; ctx.lineWidth = 1; ctx.fillStyle = '#52514e'; ctx.font = '12px Helvetica, Arial, sans-serif'; ctx.textAlign = 'right';
  for (const q of [0, 0.25, 0.5, 0.75, 1]) { ctx.beginPath(); ctx.moveTo(ML, Y(q) + 0.5); ctx.lineTo(ML + pw, Y(q) + 0.5); ctx.stroke(); ctx.fillText(Math.round(q * 100) + '%', ML - 6, Y(q) + 4); }
  ctx.textAlign = 'center';
  const ts = niceStep(tmax);
  for (let v = 0; v <= tmax + 1e-9; v += ts) ctx.fillText(tick(v, ts), X(v), mt + ph + 18);
  ctx.fillStyle = '#0b0b0b'; ctx.fillText('time (s)', ML + pw / 2, mt + ph + 35);
  ctx.strokeStyle = '#1c5cab'; ctx.lineWidth = 2; ctx.beginPath();
  for (let i = 0; i < N; i++) { if (i === 0) ctx.moveTo(X(D.t[i]), Y(D.q[i])); else ctx.lineTo(X(D.t[i]), Y(D.q[i])); }
  ctx.stroke();
  ctx.strokeStyle = '#0b0b0b'; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(X(D.t[k]) + 0.5, mt); ctx.lineTo(X(D.t[k]) + 0.5, mt + ph); ctx.stroke();
  ctx.fillStyle = '#1c5cab'; ctx.beginPath(); ctx.arc(X(D.t[k]), Y(D.q[k]), 4, 0, 6.2832); ctx.fill();
}
function stateText(k) {
  const anyGel = D.kb[k].some(v => v > 0) || D.kt[k].some(v => v > 0);
  if (D.q[k] < 0.01) return 'flow stopped';
  if (D.g[k] < D.rbc) return 'too narrow for red cells';
  if (anyGel) return 'gel forming';
  if (D.ton >= 0 && D.t[k] >= D.ton) return 'clotting started';
  return 'clean plasma';
}
let k = 0, timer = null;
function show(i) {
  k = Math.max(0, Math.min(N - 1, i));
  drawField('ca', D.A[k], k); drawField('cc', D.C[k], k); drawFlow(k);
  document.getElementById('rt').textContent = D.t[k].toFixed(1) + ' s';
  document.getElementById('rq').textContent = Math.round(D.q[k] * 100) + '%';
  document.getElementById('rg').textContent = D.g[k].toFixed(1) + ' µm';
  document.getElementById('rs').textContent = stateText(k);
  document.getElementById('sl').value = k;
}
function stop() { if (timer) { clearInterval(timer); timer = null; } document.getElementById('play').textContent = 'Play'; }
function play() {
  if (k >= N - 1) show(0);
  document.getElementById('play').textContent = 'Pause';
  timer = setInterval(() => { if (k >= N - 1) { stop(); return; } show(k + 1); }, 300 / Number(document.getElementById('sp').value));
}
document.getElementById('play').addEventListener('click', () => { if (timer) stop(); else play(); });
document.getElementById('sp').addEventListener('change', () => { if (timer) { stop(); play(); } });
const sl = document.getElementById('sl'); sl.max = N - 1; sl.addEventListener('input', () => { stop(); show(Number(sl.value)); });
function key(id, lo, hi, extra) {
  const el = document.getElementById(id); let h = '<span>' + lo + '</span>';
  for (const c of RAMP) h += '<span class="sw" style="background:' + c + '"></span>';
  h += '<span>' + hi + '</span><span class="sw" style="background:#a3a29c;margin-left:14px"></span><span>fibrin gel</span>';
  h += '<span class="sw" style="background:#eb6834;margin-left:14px;height:6px"></span><span>tissue-factor patch</span>' + (extra || '');
  el.innerHTML = h;
}
key('ka', '0', D.amax + ' nM or more', '');
key('kc', '0%', '100%', '<span style="margin-left:14px">gel point: ' + Math.round(D.theta * 100) + '% converted</span>');
show(0);
</script></body></html>
"""

"""
    clot_movie(path, snaps, ch, m; title, subtitle = "", notes = "", amax = 30.0, t_on = NaN,
               rbc_gap = 3e-6, max_frames = 200)

Write one HTML page that plays the snapshots of a run back: thrombin, fibrin and gel in the
channel, the flow against time, a play button and a time slider. Open it in a browser. Long
channels are averaged along their length to at most about 400 columns (a block of columns shows
as closed if the flow model finds the vessel closed inside it), and long runs are thinned evenly to at most
`max_frames` frames (the first and the last are always kept). The frames are played one after
another at a fixed pace, whatever the time between them.
"""
function clot_movie(path::AbstractString, snaps, ch::ClotChannel, m::FibrinModel; title::AbstractString,
                    subtitle::AbstractString = "", notes::AbstractString = "", amax::Real = 30.0,
                    t_on::Real = NaN, rbc_gap::Real = 3e-6, max_frames::Integer = 200)
    isempty(snaps) && throw(ArgumentError("clot_movie: no snapshots (run with snapshot_every > 0)"))
    max_frames >= 2 || throw(ArgumentError("clot_movie: max_frames must be at least 2"))
    if length(snaps) > max_frames
        keep = unique(round.(Int, range(1, length(snaps); length = max_frames)))
        snaps = snaps[keep]
    end
    nx, ny = ch.nx, ch.ny
    block = cld(nx, 400)
    nxd = cld(nx, block)
    um = 1e6
    ints(v) = string("[", join(v, ","), "]")
    r3(x) = string(round(x, digits = 3))
    io = IOBuffer()
    print(io, "{\"nx\":", nxd, ",\"ny\":", ny, ",\"L\":", r3(ch.L * um), ",\"H\":", r3(ch.H * um), ",\"x0\":", r3(ch.x0 * um),
          ",\"patch\":", r3((ch.x1 - ch.x0) * um), ",\"amax\":", r3(amax), ",\"theta\":", r3(m.theta), ",\"rbc\":", r3(rbc_gap * um),
          ",\"ton\":", isnan(t_on) ? "-1" : r3(t_on))
    print(io, ",\"t\":", ints([r3(s.t) for s in snaps]))
    print(io, ",\"q\":", ints([r3(s.Q) for s in snaps]))
    print(io, ",\"g\":", ints([r3(_snap_gap(s, ch) * um) for s in snaps]))
    gels = [_down_gel(s.kb, s.kt, block, nxd, ny) for s in snaps]
    print(io, ",\"kb\":[", join((ints(g[1]) for g in gels), ","), "]")
    print(io, ",\"kt\":[", join((ints(g[2]) for g in gels), ","), "]")
    print(io, ",\"A\":[", join(("\"" * _encode_field(s.A, amax, block, nxd, ny) * "\"" for s in snaps), ","), "]")
    print(io, ",\"C\":[", join(("\"" * _encode_field(s.C, 1.0, block, nxd, ny) * "\"" for s in snaps), ","), "]}")
    page = _CLOT_PAGE
    page = replace(page, "@TITLE@" => _fesc(title), "@SUBTITLE@" => _fesc(subtitle), "@NOTES@" => _fesc(notes),
                   "@DATA@" => String(take!(io)), "@RAMP@" => string("[", join(("\"" * c * "\"" for c in FIELD_RAMP), ","), "]"))
    open(path, "w") do f
        print(f, page)
    end
    path
end
