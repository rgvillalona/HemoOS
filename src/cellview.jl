# Pictures of a Step 5 run: a map of the cells at one moment (SVG), and one HTML page that
# plays a whole run back (cells, oxygen and the shares of the tissue against time).

"""
    cell_snapshot(st) -> NamedTuple

A copy of the present state in the form the picture writers take: `(t, n, g, d, P)`.
"""
cell_snapshot(st::TissueCells) = (t = st.t, n = copy(st.n), g = copy(st.g), d = copy(st.d), P = copy(st.P))

"""
    svg_cells(path, G, snap, p; vessels = MicroVessel[], title = "", what = :living, mask = nothing)

Write a map of one snapshot (`cell_snapshot`, or an entry of the snapshots of `advance!`) to
`path`: the living cells (`what = :living`, n + g) or the cells in the low-oxygen state
(`what = :hypoxic`, g), as a share of the largest density, light to dark. Tissue where more than
half of what is there is dead is drawn grey. `vessels` are drawn as open or blocked. With `mask`
only the tissue it marks is shown.
"""
function svg_cells(path::AbstractString, G::CellGrid, snap, p::OxygenTissue;
                   vessels::AbstractVector{MicroVessel} = MicroVessel[], title::AbstractString = "",
                   what::Symbol = :living, mask::Union{AbstractMatrix{Bool},Nothing} = nothing)
    what in (:living, :hypoxic) || throw(ArgumentError("svg_cells: what must be :living or :hypoxic"))
    um = 1e6
    s = G.slice
    shown = mask === nothing ? G.tissue : (G.tissue .& mask)
    Z = [shown[i, j] ? (what === :living ? snap.n[i, j] + snap.g[i, j] : snap.g[i, j]) : NaN for i in 1:s.nx, j in 1:s.ny]
    dead = [shown[i, j] && snap.d[i, j] > snap.n[i, j] + snap.g[i, j] for i in 1:s.nx, j in 1:s.ny]
    svg_field(path, xcenters(s) .* um, ycenters(s) .* um, min.(Z, 1.0); zmax = 1.0, title = title,
              xlabel = "µm", ylabel = "µm",
              zlabel = what === :living ? "living cells" : "low-oxygen cells",
              grey = dead, grey_label = "mostly dead",
              open_vessels = [(v.x * um, v.y * um, v.radius * um) for v in vessels if v.open],
              closed_vessels = [(v.x * um, v.y * um, v.radius * um) for v in vessels if !v.open])
end

# One character per (averaged) cell: '.' outside the tissue, the last letter of the alphabet for
# mostly dead tissue (only when `dead` is given), otherwise the colour band of the value.
function _encode_cells(Z::AbstractMatrix, zmax::Real, shown::AbstractMatrix{Bool}, dead, block::Integer)
    nx, ny = size(Z)
    nxd, nyd = cld(nx, block), cld(ny, block)
    buf = Vector{UInt8}(undef, nxd * nyd)
    for jd in 1:nyd, id in 1:nxd
        acc = 0.0; cnt = 0; nd = 0
        for j in ((jd - 1) * block + 1):min(jd * block, ny), i in ((id - 1) * block + 1):min(id * block, nx)
            shown[i, j] || continue
            cnt += 1
            acc += Z[i, j]
            dead !== nothing && dead[i, j] && (nd += 1)
        end
        buf[(jd - 1) * nxd + id] = cnt == 0 ? UInt8('.') :
                                   (dead !== nothing && 2 * nd > cnt) ? UInt8('/') :
                                   codeunit(CLOT_ALPHABET, _clot_band(min(acc / cnt, zmax), zmax))
    end
    String(buf)
end

const _CELL_PAGE = raw"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>@TITLE@</title>
<style>
:root { --bg:#ffffff; --fg:#0b0b0b; --muted:#52514e; --line:#d9d8d2; }
@media (prefers-color-scheme: dark) { :root { --bg:#161615; --fg:#f2f1ec; --muted:#b5b4ad; --line:#3a3a37; } }
body { background:var(--bg); color:var(--fg); font:15px/1.45 system-ui, "Segoe UI", Helvetica, Arial, sans-serif; margin:0; }
main { max-width:980px; margin:0 auto; padding:20px 16px 40px; }
h1 { font-size:20px; margin:0 0 4px; } p { margin:6px 0; } .muted { color:var(--muted); }
.maps { display:grid; grid-template-columns:repeat(auto-fit,minmax(300px,1fr)); gap:16px; margin-top:16px; }
.panel h2 { font-size:14px; margin:0 0 6px; font-weight:600; }
canvas { width:100%; height:auto; display:block; background:#fff; border:1px solid var(--line); }
.controls { display:flex; gap:12px; align-items:center; margin-top:16px; flex-wrap:wrap; }
button, select { font:inherit; padding:6px 14px; border:1px solid var(--line); background:transparent; color:var(--fg); border-radius:6px; }
button { cursor:pointer; min-width:84px; }
input[type=range] { flex:1; min-width:200px; }
.read { display:grid; grid-template-columns:repeat(auto-fit,minmax(150px,1fr)); gap:10px; margin-top:14px; }
.read div { border:1px solid var(--line); border-radius:6px; padding:8px 10px; }
.read b { display:block; font-size:20px; font-variant-numeric:tabular-nums; }
.key { display:flex; align-items:center; gap:6px; font-size:13px; color:var(--muted); margin-top:5px; flex-wrap:wrap; }
.sw { display:inline-block; width:14px; height:14px; }
</style></head><body><main>
<h1>@TITLE@</h1>
<p class="muted">@SUBTITLE@</p>
<div class="read">
<div><span class="muted">time since the vessels blocked</span><b id="rt"></b></div>
<div><span class="muted">living cells</span><b id="rl"></b></div>
<div><span class="muted">cells in the low-oxygen state</span><b id="rh"></b></div>
<div><span class="muted">dead</span><b id="rd"></b></div>
<div><span class="muted">tissue below @PDEATH@ mmHg</span><b id="ra"></b></div>
</div>
<div class="controls"><button id="play" type="button">Play</button>
<input id="sl" type="range" min="0" value="0" step="1" aria-label="time">
<label class="muted">playback <select id="sp"><option value="1">slow</option><option value="3" selected>normal</option><option value="10">fast</option></select></label></div>
<div class="maps">
<div class="panel"><h2>Cells</h2><canvas id="cc" width="560" height="560"></canvas><div class="key" id="kc"></div></div>
<div class="panel"><h2>Oxygen (mmHg)</h2><canvas id="co" width="560" height="560"></canvas><div class="key" id="ko"></div></div>
</div>
<div class="panel" style="margin-top:18px"><h2>Shares of the tissue against time</h2><canvas id="cq" width="960" height="240"></canvas>
<div class="key"><span class="sw" style="background:#0b0b0b;height:3px"></span><span>dead</span><span class="sw" style="background:#1c5cab;height:3px;margin-left:14px"></span><span>cells in the low-oxygen state</span><span class="sw" style="background:#eb6834;height:3px;margin-left:14px"></span><span>tissue below @PDEATH@ mmHg</span></div></div>
<p class="muted">@NOTES@</p>
</main>
<script>
const D = @DATA@;
const RAMP = @RAMP@;
const ALPH = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
const LUT = new Uint8Array(128); for (let i = 0; i < 64; i++) LUT[ALPH.charCodeAt(i)] = i;
const hex = c => [parseInt(c.slice(1, 3), 16), parseInt(c.slice(3, 5), 16), parseInt(c.slice(5, 7), 16)];
const RGB = RAMP.map(hex), DEAD = hex("#a3a29c");
const N = D.t.length;
const off = document.createElement('canvas'); off.width = D.nx; off.height = D.ny;
function drawMap(id, str) {
  const cv = document.getElementById(id), ctx = cv.getContext('2d'), W = cv.width, H = cv.height;
  ctx.fillStyle = '#fff'; ctx.fillRect(0, 0, W, H);
  const octx = off.getContext('2d'), img = octx.createImageData(D.nx, D.ny);
  for (let j = 0; j < D.ny; j++) for (let i = 0; i < D.nx; i++) {
    const ch = str.charCodeAt(j * D.nx + i), o = ((D.ny - 1 - j) * D.nx + i) * 4;
    const c = ch === 46 ? [255, 255, 255] : ch === 47 ? DEAD : RGB[Math.min(RGB.length - 1, LUT[ch])];
    img.data[o] = c[0]; img.data[o + 1] = c[1]; img.data[o + 2] = c[2]; img.data[o + 3] = 255;
  }
  octx.putImageData(img, 0, 0);
  const sc = Math.min(W / D.nx, H / D.ny), pw = D.nx * sc, ph = D.ny * sc, x0 = (W - pw) / 2, y0 = (H - ph) / 2;
  ctx.imageSmoothingEnabled = false; ctx.drawImage(off, x0, y0, pw, ph);
  const X = um => x0 + um / D.Lx * pw, Y = um => y0 + ph - um / D.Ly * ph;
  for (const v of D.vessels) {
    const r = Math.max(v[2] / D.Lx * pw, 4), cx = X(v[0]), cy = Y(v[1]);
    ctx.beginPath(); ctx.arc(cx, cy, r, 0, 6.2832);
    if (v[3]) { ctx.fillStyle = '#eb6834'; ctx.fill(); ctx.strokeStyle = '#fff'; ctx.lineWidth = 1.5; ctx.stroke(); }
    else { ctx.fillStyle = '#fff'; ctx.fill(); ctx.strokeStyle = '#0b0b0b'; ctx.lineWidth = 1.5; ctx.stroke();
           ctx.beginPath(); ctx.moveTo(cx - r, cy - r); ctx.lineTo(cx + r, cy + r); ctx.moveTo(cx - r, cy + r); ctx.lineTo(cx + r, cy - r); ctx.stroke(); }
  }
  ctx.fillStyle = '#0b0b0b'; ctx.fillRect(x0 + 10, y0 + ph - 14, D.bar / D.Lx * pw, 3);
  ctx.font = '12px Helvetica, Arial, sans-serif'; ctx.textAlign = 'left'; ctx.fillText(D.bar + ' µm', x0 + 10, y0 + ph - 20);
}
function drawCurves(k) {
  const cv = document.getElementById('cq'), ctx = cv.getContext('2d'), W = cv.width, H = cv.height, ML = 52, MR = 12, mt = 12, mb = 40, pw = W - ML - MR, ph = H - mt - mb;
  ctx.fillStyle = '#fff'; ctx.fillRect(0, 0, W, H);
  const tmax = D.ht[D.ht.length - 1] || 1, ymax = D.ymax, X = t => ML + t / tmax * pw, Y = q => mt + ph - q / ymax * ph;
  ctx.strokeStyle = '#d9d8d2'; ctx.lineWidth = 1; ctx.fillStyle = '#52514e'; ctx.font = '12px Helvetica, Arial, sans-serif'; ctx.textAlign = 'right';
  for (let q = 0; q <= ymax + 1e-9; q += ymax / 4) { ctx.beginPath(); ctx.moveTo(ML, Y(q) + 0.5); ctx.lineTo(ML + pw, Y(q) + 0.5); ctx.stroke(); ctx.fillText(Math.round(q) + '%', ML - 6, Y(q) + 4); }
  ctx.textAlign = 'center';
  const ts = tmax <= 4 ? 0.5 : tmax <= 12 ? 1 : tmax <= 30 ? 2 : 5;
  for (let v = 0; v <= tmax + 1e-9; v += ts) ctx.fillText(String(v), X(v), mt + ph + 18);
  ctx.fillStyle = '#0b0b0b'; ctx.fillText('days', ML + pw / 2, mt + ph + 35);
  const line = (ys, col) => { ctx.strokeStyle = col; ctx.lineWidth = 2; ctx.beginPath(); for (let i = 0; i < ys.length; i++) { if (i === 0) ctx.moveTo(X(D.ht[i]), Y(ys[i])); else ctx.lineTo(X(D.ht[i]), Y(ys[i])); } ctx.stroke(); };
  line(D.ha, '#eb6834'); line(D.hh, '#1c5cab'); line(D.hd, '#0b0b0b');
  ctx.strokeStyle = '#0b0b0b'; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(X(D.t[k]) + 0.5, mt); ctx.lineTo(X(D.t[k]) + 0.5, mt + ph); ctx.stroke();
}
let k = 0, timer = null;
const pct = v => v.toFixed(1) + '%';
function show(i) {
  k = Math.max(0, Math.min(N - 1, i));
  drawMap('cc', D.C[k]); drawMap('co', D.O[k]); drawCurves(k);
  const d = D.t[k];
  document.getElementById('rt').textContent = d < 1 ? Math.round(d * 24) + ' h' : d.toFixed(1) + ' days';
  document.getElementById('rl').textContent = pct(D.sl[k]); document.getElementById('rh').textContent = pct(D.sh[k]);
  document.getElementById('rd').textContent = pct(D.sd[k]); document.getElementById('ra').textContent = pct(D.sa[k]);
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
  let h = '<span>' + lo + '</span>';
  for (const c of RAMP) h += '<span class="sw" style="background:' + c + '"></span>';
  h += '<span>' + hi + '</span>' + extra;
  h += '<span class="sw" style="background:#eb6834;border-radius:7px;margin-left:14px"></span><span>open vessel</span>';
  h += '<span class="sw" style="background:#fff;border:1.5px solid #0b0b0b;border-radius:7px;margin-left:14px"></span><span>blocked vessel</span>';
  document.getElementById(id).innerHTML = h;
}
key('kc', 'few living cells', 'full', '<span class="sw" style="background:#a3a29c;margin-left:14px"></span><span>mostly dead</span>');
key('ko', '0', D.pmax + ' mmHg', '');
show(0);
</script></body></html>
"""

"""
    cells_movie(path, snaps, G, p; vessels = MicroVessel[], title, subtitle = "", notes = "",
                history = nothing, mask = nothing, max_frames = 80, max_cells = 180)

Write one HTML page that plays the snapshots of a run back: a map of the cells (living cells
light to dark, mostly dead tissue grey), a map of the oxygen pressure, the shares of the tissue
against time, a play button and a time slider. Open it in a browser. Large grids are averaged
down to at most `max_cells` cells a side, and long runs are thinned evenly to at most
`max_frames` frames (the first and the last are kept). `history` (from `advance!`) draws the
curves; without it they are drawn from the snapshots. With `mask` the page shows and counts
only the tissue it marks.
"""
function cells_movie(path::AbstractString, snaps, G::CellGrid, p::OxygenTissue;
                     vessels::AbstractVector{MicroVessel} = MicroVessel[], title::AbstractString,
                     subtitle::AbstractString = "", notes::AbstractString = "", history = nothing,
                     mask::Union{AbstractMatrix{Bool},Nothing} = nothing, max_frames::Integer = 80, max_cells::Integer = 180)
    isempty(snaps) && throw(ArgumentError("cells_movie: no snapshots (run advance! with snapshot_every > 0)"))
    max_frames >= 2 || throw(ArgumentError("cells_movie: max_frames must be at least 2"))
    if length(snaps) > max_frames
        keep = unique(round.(Int, range(1, length(snaps); length = max_frames)))
        snaps = snaps[keep]
    end
    s = G.slice
    um = 1e6
    day = 86400.0
    shown = mask === nothing ? G.tissue : (G.tissue .& mask)
    block = cld(max(s.nx, s.ny), max_cells)
    nxd, nyd = cld(s.nx, block), cld(s.ny, block)
    r3(x) = string(round(x, digits = 3))
    nums(v) = string("[", join(v, ","), "]")
    function shares(sn)
        tmp = TissueCells(sn.n, sn.g, sn.d, sn.P, sn.t)
        cell_summary(tmp, p, G; mask = mask)
    end
    sums = [shares(sn) for sn in snaps]
    if history === nothing
        ht = [sn.t / day for sn in snaps]
        hd = [100 * q.dead for q in sums]; hh = [100 * q.hypoxic_cells for q in sums]; ha = [100 * q.anoxic for q in sums]
    else
        ht = [r[1] / day for r in history]
        hd = [100 * r[4] for r in history]; hh = [100 * r[3] for r in history]; ha = [100 * r[7] for r in history]
    end
    top = max(maximum(hd), maximum(hh), maximum(ha), 1.0)
    ymax = top <= 20 ? 20 : top <= 40 ? 40 : top <= 60 ? 60 : 100
    span_um = s.Lx * um
    bar = span_um >= 1500 ? 500 : span_um >= 600 ? 200 : span_um >= 300 ? 100 : 50
    io = IOBuffer()
    print(io, "{\"nx\":", nxd, ",\"ny\":", nyd, ",\"Lx\":", r3(s.Lx * um), ",\"Ly\":", r3(s.Ly * um), ",\"bar\":", bar,
          ",\"pmax\":", r3(p.P_blood), ",\"ymax\":", ymax)
    print(io, ",\"vessels\":[", join((string("[", r3(v.x * um), ",", r3(v.y * um), ",", r3(v.radius * um), ",", v.open ? 1 : 0, "]") for v in vessels), ","), "]")
    print(io, ",\"t\":", nums([r3(sn.t / day) for sn in snaps]))
    print(io, ",\"sl\":", nums([r3(100 * q.living) for q in sums]), ",\"sh\":", nums([r3(100 * q.hypoxic_cells) for q in sums]),
          ",\"sd\":", nums([r3(100 * q.dead) for q in sums]), ",\"sa\":", nums([r3(100 * q.anoxic) for q in sums]))
    print(io, ",\"ht\":", nums([r3(v) for v in ht]), ",\"hd\":", nums([r3(v) for v in hd]), ",\"hh\":", nums([r3(v) for v in hh]), ",\"ha\":", nums([r3(v) for v in ha]))
    print(io, ",\"C\":[", join(("\"" * _encode_cells(sn.n .+ sn.g, 1.0, shown, sn.d .> sn.n .+ sn.g, block) * "\"" for sn in snaps), ","), "]")
    print(io, ",\"O\":[", join(("\"" * _encode_cells(sn.P, p.P_blood, G.indomain, nothing, block) * "\"" for sn in snaps), ","), "]}")
    page = replace(_CELL_PAGE, "@TITLE@" => _fesc(title), "@SUBTITLE@" => _fesc(subtitle), "@NOTES@" => _fesc(notes),
                   "@PDEATH@" => string(p.P_necrosis), "@DATA@" => String(take!(io)),
                   "@RAMP@" => string("[", join(("\"" * c * "\"" for c in FIELD_RAMP), ","), "]"))
    open(path, "w") do f
        print(f, page)
    end
    path
end
