// Why Planets Spin Anticlockwise
// Step 2 follows dust near a young planet with Hill's equations: a small frame that rides along with
// the planet's orbit, in units where the orbital rate Ω = 1, the Hill radius = 1 and the planet's GM = 3.
// x points away from the star and y along the orbit, so the star is to the left and the planet moves up the screen.

const $ = id => document.getElementById(id);
const TAU = Math.PI * 2, DEG = 180 / Math.PI;
const reduce = matchMedia('(prefers-reduced-motion: reduce)').matches;
const PRO = '#42a3ee', RET = '#f0624d', INK = '#eef0f3', MUTE = '#9aa4b0', SOFT = '#c9d0d8', GOLD = '#f2b705';
const PANEL = '#06090e', EDGE = '#1d2733', GRID = 'rgba(255,255,255,.12)';
const rgba = (h, a) => { const n = parseInt(h.slice(1), 16); return `rgba(${n >> 16},${n >> 8 & 255},${n & 255},${a})`; };
const clamp = (v, a, b) => Math.max(a, Math.min(b, v));
const F = n => new Float64Array(n);
const NSTEP = 3, SIM = s => s === 1;
const BASE = .3;                     // orbital time (1/Ω) that passes per second at 1×
const ZOOMHINT = matchMedia('(any-hover: hover)').matches ? 'scroll to zoom' : 'pinch to zoom';

const st = { step: 0, run: !reduce, speed: 1, zoom: 1, controls: true };
let T = 0, clock = 0, spinVis = 0;

/* ---------- simulation ---------- */
const RP = 0.1;                      // planet radius ÷ Hill radius
const STOP = 0.3;                    // the dust's stopping time in the disk's gas, × Ω
const SEED = 100;                    // the planet starts still, with the mass of this many impacts
const XW = 7, Y0 = 16;               // dust enters at y = ±Y0 from |x| < XW
const NMAX = 6000, TL = 48, TLIVE = 14, NTRACK = 120, TRACK_S = 6;
const RATE = 6, FLUX = 1.5 * XW * XW; // dust per unit area; flux through y = ±Y0 per unit density
const WC = Math.sqrt(3 / RP ** 3);   // fastest spin before the planet flies apart (break-up)
const BREAKUP_H = 1.406;             // hours per turn at break-up for Earth's mean density, 5.51 g/cm³
const STILL = 0.002;                 // below this share of break-up the planet counts as still

const P = { n: 0, x: F(NMAX), y: F(NMAX), vx: F(NMAX), vy: F(NMAX), age: F(NMAX), lt: F(NMAX),
  tr: new Float32Array(NMAX * TL * 2), th: new Int32Array(NMAX), tc: new Int32Array(NMAX) };
const sim = { gas: true, stop: STOP, debt: 0, M: 1, J: 0, hits: 0, pro: 0, sumP: 0, sumR: 0 };
// the angle of each hit: hits per 5° from -90° to 90°, and for each side the number and the summed angle
const NB = 36, BW = 180 / NB;
const A = { n: F(NB), np: 0, nr: 0, sp: 0, sr: 0 };
let hist = [0, 0], histStep = 1;     // the spin after every histStep-th hit, as [hits, share of break-up, ...]
let tracks = [], invSt = 0;
const AX = F(2), O = F(4);

// trails: a ring buffer of the last TL positions of each particle
function trPush(i, x, y, t) {
  const k = (i * TL + P.th[i]) * 2;
  P.tr[k] = x; P.tr[k + 1] = y; P.lt[i] = t;
  P.th[i] = (P.th[i] + 1) % TL; if (P.tc[i] < TL) P.tc[i]++;
}
const trIdx = (i, c, k) => (i * TL + (P.th[i] - c + k + 2 * TL) % TL) * 2;   // k-th of the last c points, oldest first
function trCopy(i) {
  const c = P.tc[i], o = new Float32Array(c * 2);
  for (let k = 0; k < c; k++) { const s = trIdx(i, c, k); o[2 * k] = P.tr[s]; o[2 * k + 1] = P.tr[s + 1]; }
  return o;
}
function mv(j, i) {
  for (const a of [P.x, P.y, P.vx, P.vy, P.age, P.lt]) a[i] = a[j];
  const b = TL * 2; P.tr.copyWithin(i * b, j * b, (j + 1) * b);
  P.th[i] = P.th[j]; P.tc[i] = P.tc[j];
}

// star's tide + Coriolis + planet's gravity, and drag towards the local gas flow (vx = 0, vy = -1.5x)
function accA(x, y, vx, vy) {
  const r2 = x * x + y * y, q = 3 / (r2 * Math.sqrt(r2));
  AX[0] = 2 * vy + 3 * x - q * x - vx * invSt;
  AX[1] = -2 * vx - q * y - (vy + 1.5 * x) * invSt;
}
function rk4(x, y, vx, vy, h) {
  accA(x, y, vx, vy); const a1 = AX[0], b1 = AX[1];
  const u2 = vx + .5 * h * a1, w2 = vy + .5 * h * b1;
  accA(x + .5 * h * vx, y + .5 * h * vy, u2, w2); const a2 = AX[0], b2 = AX[1];
  const u3 = vx + .5 * h * a2, w3 = vy + .5 * h * b2;
  accA(x + .5 * h * u2, y + .5 * h * w2, u3, w3); const a3 = AX[0], b3 = AX[1];
  const u4 = vx + h * a3, w4 = vy + h * b3;
  accA(x + h * u3, y + h * w3, u4, w4); const a4 = AX[0], b4 = AX[1];
  O[0] = x + h / 6 * (vx + 2 * u2 + 2 * u3 + u4); O[1] = y + h / 6 * (vy + 2 * w2 + 2 * w3 + w4);
  O[2] = vx + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4); O[3] = vy + h / 6 * (b1 + 2 * b2 + 2 * b3 + b4);
}
// new dust on a circular orbit, weighted by how fast its stream flows past (inner dust enters at the bottom, outer at the top)
function spawn(dt) {
  if (P.n >= NMAX) return;
  let x; do { x = XW * (2 * Math.random() - 1); } while (Math.random() * XW > Math.abs(x));
  const i = P.n++, vy = -1.5 * x;
  P.x[i] = x; P.vx[i] = 0; P.vy[i] = vy; P.y[i] = (x > 0 ? Y0 : -Y0) + vy * Math.random() * dt;
  P.age[i] = 0; P.th[i] = 0; P.tc[i] = 0;
  trPush(i, P.x[i], P.y[i], T);
}
function hit(i, x, y, vx, vy, t) {
  const h = x * vy - y * vx + x * x + y * y;   // angular momentum about the planet, against the stars
  sim.hits++; if (h > 0) { sim.pro++; sim.sumP += h; } else sim.sumR -= h;
  // the planet grows at fixed density: an impact at mass M brings h·M^(2/3) (seed units)
  sim.J += h * sim.M ** (2 / 3) / SEED; sim.M += 1 / SEED;
  // its angle: 0° straight down onto the surface, 90° skimming it; positive when it pushes the surface anticlockwise
  // (measured against the stars, so its sign is always that of h)
  const r = Math.hypot(x, y), vn = -(x * vx + y * vy) / r, th = Math.atan2(h / r, Math.max(vn, 1e-6)) * DEG;
  A.n[clamp(Math.floor((th + 90) / BW), 0, NB - 1)]++;
  if (th > 0) { A.np++; A.sp += th; } else { A.nr++; A.sr -= th; }
  if (sim.hits % histStep === 0) {
    hist.push(sim.hits, spinF());
    if (hist.length > 1600) { const o = []; for (let k = 0; k < hist.length; k += 4) o.push(hist[k], hist[k + 1]); hist = o; histStep *= 2; }
  }
  trPush(i, x, y, t);
  // keep the track from where it comes within 2.6 Hill radii; tw: its twist as a share of the most one hit can bring (R × escape speed)
  const pts = trCopy(i); let k0 = 0; while (k0 < pts.length / 2 - 2 && pts[2 * k0] ** 2 + pts[2 * k0 + 1] ** 2 > 6.76) k0++;
  tracks.push({ pts: pts.subarray(2 * k0), pro: h > 0, tw: Math.min(1, Math.abs(h) / Math.sqrt(6 * RP)), c: clock, ang: Math.atan2(y, x) });
  if (tracks.length > NTRACK) tracks.shift();
}
function stepSim(dt, ds) {
  sim.debt += RATE * FLUX * dt;
  while (sim.debt >= 1) { spawn(dt); sim.debt--; }
  const R2 = RP * RP, hcap = sim.gas ? Math.min(.02, .4 * sim.stop) : .02, ds2 = ds * ds;
  for (let i = 0; i < P.n; i++) {
    let x = P.x[i], y = P.y[i], vx = P.vx[i], vy = P.vy[i], tt = 0, dead = false;
    while (tt < dt) {
      const r = Math.sqrt(x * x + y * y), h = Math.min(hcap, dt - tt, .03 * r * Math.sqrt(r));
      rk4(x, y, vx, vy, h);
      if (O[0] * O[0] + O[1] * O[1] < R2) { hit(i, x, y, vx, vy, T + tt); dead = true; break; }
      x = O[0]; y = O[1]; vx = O[2]; vy = O[3]; tt += h;
      const k = (i * TL + (P.th[i] + TL - 1) % TL) * 2, dx = x - P.tr[k], dy = y - P.tr[k + 1];
      if (dx * dx + dy * dy > ds2 || T + tt - P.lt[i] > .08) trPush(i, x, y, T + tt);
    }
    if (!dead) {
      P.x[i] = x; P.y[i] = y; P.vx[i] = vx; P.vy[i] = vy; P.age[i] += dt;
      dead = Math.abs(y) > Y0 + 11 || Math.abs(x) > XW + 9 || P.age[i] > 400;
    }
    if (dead) { P.n--; if (i !== P.n) mv(P.n, i); i--; }
  }
}
// spin as a share of break-up; positive is anticlockwise (prograde)
const spinF = () => sim.J / (.4 * sim.M ** (5 / 3) * RP * RP) / WC;
function resetSim() {
  P.n = 0; sim.debt = 0; invSt = sim.gas ? 1 / sim.stop : 0;
  // fill the undisturbed streams between where dust enters and leaves, except near the planet
  const n = Math.round(RATE * 2 * XW * (2 * Y0 + 11));
  for (let k = 0; k < n && P.n < NMAX; k++) {
    const x = XW * (2 * Math.random() - 1), s = x > 0 ? 1 : -1, y = s * (Y0 - Math.random() * (2 * Y0 + 11));
    if (x * x + y * y < 16) continue;
    const i = P.n++; P.x[i] = x; P.y[i] = y; P.vx[i] = 0; P.vy[i] = -1.5 * x; P.age[i] = 0; P.th[i] = 0; P.tc[i] = 0;
    trPush(i, x, y, T);
  }
  for (let k = 0; k < 160; k++) { stepSim(.05, .05); T += .05; }   // let the planet's neighbourhood fill in
  // then the planet starts still
  Object.assign(sim, { M: 1, J: 0, hits: 0, pro: 0, sumP: 0, sumR: 0 }); tracks = []; spinVis = 0;
  A.n.fill(0); A.np = A.nr = A.sp = A.sr = 0; hist = [0, 0]; histStep = 1;
}
function advanceSim(dt) {
  const t0 = performance.now(), ds = .012 * L.Z;
  let rem = dt;
  while (rem > 1e-9 && performance.now() - t0 < 25) { const s = Math.min(rem, .05); stepSim(s, ds); T += s; rem -= s; }
}

/* ---------- steps ---------- */
const STEPS = [
  { t: 'The disk', key: 'The disk',
    text: 'Planets grow in a disk of dust that turns anticlockwise round a young star (seen from above its north pole), so they all orbit that way. Inner parts go round faster than outer parts: watch the line of dust wind into a spiral.',
    short: 'Planets grow in a disk of dust that turns anticlockwise round a young star (seen from above). Inner parts go round faster, so the line of dust winds into a spiral.',
    note: 'Seen from above the north pole<span class="wide-only"> · not to scale</span>', noteC: '',
    aria: 'A disk of dust turning anticlockwise round a young star, with a young planet on its orbit' },
  { t: 'A planet grows', key: 'A planet grows',
    text: 'Now ride along with a young planet; the star is off to the left. Dust inside its orbit overtakes it and dust outside falls behind. Close in, the dust swirls round and hits at an angle: a head-on hit only adds weight, but a slanting hit also gives a twist. More hits slant anticlockwise (blue) than clockwise (red), and they slant further, so the twists add up: the planet, which started still, spins up anticlockwise.',
    short: 'Ride along with a young planet. Dust swirls in and hits it at a slant, giving it a twist. More hits twist it anticlockwise (blue) than clockwise (red), so it spins up anticlockwise.',
    note: `<span class="wide-only">Riding along with the planet · </span>${ZOOMHINT}`, noteC: ZOOMHINT,
    aria: 'Dust swirling onto a young planet at an angle, which spins it up anticlockwise' },
  { t: 'The planets today', key: 'Planets today',
    text: 'Six of the eight planets spin anticlockwise, the way they formed. Later giant collisions could tip a spin any way: the one that made the Moon set Earth’s spin, and big hits may be why Venus spins backwards and Uranus lies on its side.',
    short: 'Six of the eight planets spin anticlockwise, the way they formed. Later giant impacts may be why Venus spins backwards and Uranus lies on its side.',
    note: 'Arrows along the spin axes<span class="wide-only"> · tilts to scale</span>', noteC: '',
    aria: 'The eight planets with their axial tilts and spin directions: all anticlockwise except Venus, and Uranus on its side' }
];
function setStep(i) {
  st.step = i;
  document.querySelectorAll('[data-step]').forEach(b => b.setAttribute('aria-pressed', +b.dataset.step === i));
  const s = STEPS[i];
  document.body.dataset.step = i;
  $('stepTitle').textContent = `Step ${i + 1} of ${NSTEP} · ${s.t}`;
  applyText();
  $('next').textContent = i < NSTEP - 1 ? `Next: ${STEPS[i + 1].t} ›` : 'Back to the start';
  $('spinBox').hidden = !SIM(i);
  cv.setAttribute('aria-label', s.aria);
  if (SIM(i)) { st.zoom = 1; resetSim(); }
  updReadout();
  layoutDirty = true;
}
// phones, either way round, get the short caption and fewer labels
const isCompact = () => innerWidth <= 700 || innerHeight <= 520;
let compact = isCompact();
function applyText() {
  const s = STEPS[st.step];
  document.body.classList.toggle('compact', compact);
  $('stepText').textContent = compact ? s.short : s.text;
  $('note').innerHTML = compact ? s.noteC : s.note;
}
function restartStep() {
  if (SIM(st.step)) resetSim(); else T = 0;
}
const fmtDay = a => { const hrs = BREAKUP_H / a; return hrs < 48 ? `${hrs < 10 ? hrs.toFixed(1) : Math.round(hrs)} hours` : `${(hrs / 24).toFixed(hrs < 240 ? 1 : 0)} Earth days`; };
function updReadout() {
  if (!SIM(st.step)) { $('chartText').textContent = ''; return; }
  const f = spinF(), a = Math.abs(f), el = $('spinNow');
  if (a < STILL) { el.textContent = 'Not spinning yet'; el.className = 'spin-now still'; }
  else { el.textContent = f > 0 ? '↺ Spinning anticlockwise' : '↻ Spinning clockwise'; el.className = 'spin-now ' + (f > 0 ? 'pro' : 'ret'); }
  const n = sim.hits, day = a < STILL ? '' : compact ? `Day: ${fmtDay(a)} · ` : `A day lasts ${fmtDay(a)} (at Earth’s density) · `;
  $('spinSub').textContent = `${day}${n.toLocaleString()} impact${n === 1 ? '' : 's'}`;
  const m = clamp(f / .4, -1, 1), fill = $('meterFill');
  $('meterMark').style.left = `${50 + 50 * m}%`;
  fill.style.background = f > 0 ? PRO : RET; fill.style.left = `${m > 0 ? 50 : 50 + 50 * m}%`; fill.style.width = `${50 * Math.abs(m)}%`;
  // the charts in words
  const N = A.np + A.nr;
  $('chartText').textContent = N < 1 ? 'No hits yet.' :
    `Of ${N} hits, ${Math.round(100 * A.np / N)}% pushed the planet anticlockwise` + (A.np ? `, at ${Math.round(A.sp / A.np)}° from head-on on average` : '') +
    `, and ${Math.round(100 * A.nr / N)}% clockwise` + (A.nr ? `, at ${Math.round(A.sr / A.nr)}°` : '') + `. ${el.textContent}${a < STILL ? '' : `, a day of ${fmtDay(a)}`}.`;
}

/* ---------- layout ---------- */
const cv = $('scene'), g = cv.getContext('2d');
let L = { W: 1, H: 1, d: 1, Z: 3, sc: 1, cx: 0, cy: 0, R: { x0: 0, x1: 1, y0: 0, y1: 1 }, inset: { x: 0, y: 0, s: 0 }, pan: null };
let layoutDirty = true;
const FANH = w => Math.round(w * (w < 240 ? .72 : w < 300 ? .7 : .64)), SPINH = w => Math.round(clamp(w * .4, 86, 136));
// where the two charts go in step 2: under the caption in the wide layout, else over the bottom corners of the view
function panels(wide, cr, R, y1) {
  if (!SIM(st.step)) return null;
  if (wide) {
    const x = Math.round(cr.left), y = Math.round(cr.bottom + 14), av = y1 - y - 2, w0 = Math.min(Math.round(cr.width), 360);
    for (let w = w0; w >= 230; w -= 10) if (FANH(w) + 10 + SPINH(w) <= av) return { over: false, fan: { x, y, w, h: FANH(w) }, spin: { x, y: y + FANH(w) + 10, w, h: SPINH(w) } };
    for (let w = w0; w >= 220; w -= 10) if (FANH(w) <= av) return { over: false, fan: { x, y, w, h: FANH(w) }, spin: null };
  }
  // both charts if there is room for two side by side, else just the angles, a little larger
  const rw = R.x1 - R.x0, rh = R.y1 - R.y0, both = rw >= 420 && rh >= 360;
  const w = Math.round(both ? clamp(Math.min(rw * .46, rh * .5), 168, 260) : clamp(Math.min(rw * .56, rh * .62), 168, 260));
  const fan = { x: R.x0 + 4, y: R.y1 - FANH(w) - 2, w, h: FANH(w) };
  const spin = both ? { x: R.x1 - w - 4, y: R.y1 - SPINH(w) - 2, w, h: SPINH(w) } : null;
  return { over: true, fan, spin };
}
function layout() {
  layoutDirty = false;
  const W = innerWidth, H = innerHeight, wide = W > H * 1.15 && W >= 720;
  document.body.classList.toggle('wide', wide);
  if (isCompact() !== compact) { compact = !compact; applyText(); }
  const ctl = $('controls'), more = $('more'), cap = $('caption');
  more.hidden = !st.controls;
  ctl.style.top = '8px';
  if (st.controls && ctl.getBoundingClientRect().left < more.getBoundingClientRect().right + 12) ctl.style.top = `${more.getBoundingClientRect().bottom + 6}px`;
  const top = st.controls ? ctl.getBoundingClientRect().bottom + 10 : 42;
  cap.style.top = `${top}px`;
  const cr = cap.getBoundingClientRect(), y1 = Math.min($('credit').getBoundingClientRect().top, $('note').getBoundingClientRect().top) - 6;
  const R = wide ? { x0: cr.right + 12, x1: W - 8, y0: top, y1 } : { x0: 6, x1: W - 6, y0: cr.bottom + 8, y1 };
  if (R.y1 - R.y0 < 160) R.y0 = R.y1 - 160;
  const pan = panels(wide, cr, R, y1);
  // with the charts over the view, centre the planet in the space above them
  const lift = pan && pan.over ? Math.min(pan.fan.h * .5, (R.y1 - R.y0) * .14) : 0;
  const rw = R.x1 - R.x0, rh = R.y1 - R.y0 - lift, Zauto = clamp(Math.min(rw, rh) / 200, 2, 3), Z = Zauto / st.zoom;
  const s = Math.round(clamp(Math.min(W, H) * .27, 104, 230));
  L = { W, H, wide, R, Z, sc: Math.min(rw, rh) / (2 * Z), cx: (R.x0 + R.x1) / 2, cy: R.y0 + rh / 2,
    inset: { x: R.x1 - s - 2, y: R.y0 + 2, s }, pan };
}
function fitCanvas() {
  const d = Math.min(devicePixelRatio || 1, 2), w = Math.round(innerWidth * d), h = Math.round(innerHeight * d);
  if (cv.width !== w || cv.height !== h) { cv.width = w; cv.height = h; layoutDirty = true; }
  return d;
}

/* ---------- drawing helpers ---------- */
function arrowHead(x, y, tx, ty, s) {
  const m = Math.hypot(tx, ty) || 1; tx /= m; ty /= m;
  g.beginPath(); g.moveTo(x + tx * s, y + ty * s); g.lineTo(x - ty * s * .6, y + tx * s * .6); g.lineTo(x + ty * s * .6, y - tx * s * .6); g.closePath(); g.fill();
}
function arcArrow(cx, cy, r, a0, a1, col, lw) {   // maths angles (anticlockwise on screen); head at a1
  g.strokeStyle = col; g.fillStyle = col; g.lineWidth = lw || 1.5; g.beginPath();
  for (let k = 0; k <= 30; k++) { const a = a0 + (a1 - a0) * k / 30, x = cx + r * Math.cos(a), y = cy - r * Math.sin(a); k ? g.lineTo(x, y) : g.moveTo(x, y); }
  g.stroke();
  const e = a1 - (a1 - a0) * .04;
  arrowHead(cx + r * Math.cos(a1), cy - r * Math.sin(a1), r * (Math.cos(a1) - Math.cos(e)), -r * (Math.sin(a1) - Math.sin(e)), 4 + 2 * (lw || 1.5));
}
function label(s, x, y, al, col, sz, wt) {
  g.font = `${wt || 400} ${sz || 13}px "Segoe UI", system-ui, sans-serif`; g.textAlign = al || 'left'; g.textBaseline = 'middle';
  g.lineWidth = 3; g.strokeStyle = 'rgba(0,0,0,.75)'; g.strokeText(s, x, y);
  g.fillStyle = col || MUTE; g.fillText(s, x, y);
}
function text(s, x, y, al, col, sz, wt) {   // plain text on a chart panel
  g.font = `${wt || 400} ${sz || 12}px "Segoe UI", system-ui, sans-serif`; g.textAlign = al || 'left'; g.textBaseline = 'middle';
  g.fillStyle = col || MUTE; g.fillText(s, x, y);
  return g.measureText(s).width;
}
function roundRect(x, y, w, h, r) {
  g.beginPath(); g.moveTo(x + r, y); g.arcTo(x + w, y, x + w, y + h, r); g.arcTo(x + w, y + h, x, y + h, r);
  g.arcTo(x, y + h, x, y, r); g.arcTo(x, y, x + w, y, r); g.closePath();
}
function shade(hex, k) {   // k > 0 towards white, k < 0 towards black
  const n = parseInt(hex.slice(1), 16), c = [n >> 16, n >> 8 & 255, n & 255].map(v => Math.round(k > 0 ? v + (255 - v) * k : v * (1 + k)));
  return `rgb(${c[0]},${c[1]},${c[2]})`;
}
const STARS = (() => {
  let s = 7; const r = () => (s = (s * 16807) % 2147483647) / 2147483647;
  return Array.from({ length: 460 }, () => [r(), r(), .12 + .55 * r() ** 2, r() < .07 ? 1.6 : 1]);
})();
function drawStars() {
  for (const [u, v, a, z] of STARS) { g.fillStyle = `rgba(255,255,255,${a})`; g.fillRect(u * L.W, v * L.H, z, z); }
}

/* ---------- the whole disk (step 1, and the small view in step 2) ---------- */
const DUST = Array.from({ length: 1500 }, () => { const r = Math.sqrt(.12 + Math.random() * (3.7 - .12)); return [r, Math.random() * TAU, r ** -1.5, .25 + .5 * Math.random()]; });
const SPOKE = Array.from({ length: 180 }, (_, k) => .55 + 1.35 * k / 179);
function drawDisk(cx, cy, R, small) {
  const sc = R / 1.95, X = (r, a) => cx + r * Math.cos(a) * sc, Y = (r, a) => cy - r * Math.sin(a) * sc;
  const gr = g.createRadialGradient(cx, cy, .2 * sc, cx, cy, 1.98 * sc);   // a faint glow of fine dust
  gr.addColorStop(0, 'rgba(150,128,100,.20)'); gr.addColorStop(.75, 'rgba(120,102,82,.10)'); gr.addColorStop(1, 'rgba(100,86,70,0)');
  g.fillStyle = gr; g.beginPath(); g.arc(cx, cy, 1.98 * sc, 0, TAU); g.fill();
  const s = small ? 1.1 : 1.6;
  for (let k = 0; k < DUST.length; k += small ? 2 : 1) {
    const [r, a0, om, al] = DUST[k], a = a0 + om * T;
    g.fillStyle = `rgba(214,202,182,${al})`; g.fillRect(X(r, a) - s / 2, Y(r, a) - s / 2, s, s);
  }
  if (!small) {   // a line of dust laid out from the star each orbit, wound into a spiral by the faster inner orbits
    const ts = Math.floor(T / TAU) * TAU, age = (T - ts) / TAU;
    g.strokeStyle = `rgba(255,226,174,${.85 - .5 * age})`; g.lineWidth = 2; g.beginPath();
    SPOKE.forEach((r, k) => { const a = ts + (T - ts) * r ** -1.5; k ? g.lineTo(X(r, a), Y(r, a)) : g.moveTo(X(r, a), Y(r, a)); });
    g.stroke();
  }
  const sr = (small ? .4 : .45) * sc, sg = g.createRadialGradient(cx, cy, 0, cx, cy, sr);
  sg.addColorStop(0, 'rgba(255,240,210,1)'); sg.addColorStop(.18, 'rgba(255,214,160,.55)'); sg.addColorStop(1, 'rgba(255,190,130,0)');
  g.fillStyle = sg; g.beginPath(); g.arc(cx, cy, sr, 0, TAU); g.fill();
  g.setLineDash([2, 4]); g.strokeStyle = 'rgba(255,255,255,.22)'; g.lineWidth = 1;
  g.beginPath(); g.arc(cx, cy, sc, 0, TAU); g.stroke(); g.setLineDash([]);
  // the planet, and the patch the zoomed view shows (turning with the planet: x away from the star)
  const px = X(1, T), py = Y(1, T), hw = Math.min(.36, L.Z * .12), c = Math.cos(T), sn = Math.sin(T);
  g.strokeStyle = rgba(GOLD, small ? .8 : .6); g.lineWidth = small ? 1.2 : 1.5; g.beginPath();
  [[-1, -1], [1, -1], [1, 1], [-1, 1]].forEach(([a, b], k) => { const ex = (a * c - b * sn) * hw * sc, ey = (a * sn + b * c) * hw * sc; k ? g.lineTo(px + ex, py - ey) : g.moveTo(px + ex, py - ey); });
  g.closePath(); g.stroke();
  g.fillStyle = '#cdbfa6'; g.beginPath(); g.arc(px, py, small ? 3.5 : 6, 0, TAU); g.fill();
  if (SIM(st.step)) {
    const f = spinF();
    if (Math.abs(f) > STILL) arcArrow(px, py, small ? 8 : 12, f > 0 ? .7 : -.7, f > 0 ? 5.1 : -5.1, f > 0 ? PRO : RET, 1.3);
  }
  if (small) { label('whole disk', cx, cy + R - 12, 'center', MUTE, 11); return; }
  label('young star', cx, cy + .3 * sc, 'center', INK, 14);
  const lx = X(1.32, T), ly = Y(1.32, T);
  label('young planet', lx, ly, 'center', INK, 14);
  arcArrow(cx, cy, 2.03 * sc, 2.2, 3.3, MUTE, 1.6);
  label('the disk turns anticlockwise', X(1.93, 2.62) + 6, Y(1.93, 2.62) - 14, 'left', MUTE, 13);
}

/* ---------- riding along with the planet (step 2) ---------- */
function drawSim() {
  const { W, H, R, sc, cx, cy } = L, X = x => cx + x * sc, Y = y => cy - y * sc;
  g.fillStyle = '#020305'; g.fillRect(0, 0, W, H);
  // where the planet's gravity beats the star's tide (the Hill sphere)
  g.setLineDash([4, 5]); g.strokeStyle = 'rgba(255,255,255,.22)'; g.lineWidth = 1;
  g.beginPath(); g.arc(cx, cy, sc, 0, TAU); g.stroke(); g.setLineDash([]);
  if (sc > 70 && !compact) {
    const s = 'the planet’s gravity wins inside this circle'; g.font = '400 12px "Segoe UI", system-ui, sans-serif';
    const hw = g.measureText(s).width / 2 + 4, ins = L.inset, clear = y => cx + hw < ins.x || y - 8 > ins.y + ins.s || y + 8 < ins.y;
    if (clear(cy - sc - 11)) label(s, cx, cy - sc - 11, 'center', MUTE, 12);
    else if (!(L.pan && L.pan.over)) label(s, cx, cy + sc + 13, 'center', MUTE, 12);
  }
  const m = 40, vis = i => { const px = X(P.x[i]), py = Y(P.y[i]); return px > -m && px < W + m && py > -m && py < H + m; };
  g.strokeStyle = 'rgba(214,202,182,.17)'; g.lineWidth = 1; g.beginPath();
  for (let i = 0; i < P.n; i++) {
    if (!vis(i)) continue;
    const c = Math.min(P.tc[i], TLIVE);
    for (let k = 0; k < c; k++) { const s = trIdx(i, c, k), px = X(P.tr[s]), py = Y(P.tr[s + 1]); k ? g.lineTo(px, py) : g.moveTo(px, py); }
    g.lineTo(X(P.x[i]), Y(P.y[i]));
  }
  g.stroke();
  g.fillStyle = 'rgba(226,216,198,.88)';
  for (let i = 0; i < P.n; i++) { const px = X(P.x[i]), py = Y(P.y[i]); if (px > -2 && px < W + 2 && py > -2 && py < H + 2) g.fillRect(px - .9, py - .9, 1.8, 1.8); }
  // tracks of dust that hit the planet: blue if it pushes the planet anticlockwise, red if clockwise
  // (thicker and brighter for a bigger twist, drawn thinnest first)
  g.lineCap = 'butt'; g.lineJoin = 'round';
  for (const t of [...tracks].sort((a, b) => a.tw - b.tw)) {
    const a = 1 - (clock - t.c) / TRACK_S; if (a <= 0) continue;
    const p = t.pts, n = p.length / 2, base = a * (.45 + .55 * Math.min(1, t.tw / .35));
    g.lineWidth = .7 + 6 * t.tw;
    for (let c = 0; c < 5; c++) {   // five pieces, fading in towards the planet
      const k0 = Math.floor(c * (n - 1) / 5), k1 = Math.floor((c + 1) * (n - 1) / 5); if (k1 <= k0) continue;
      g.strokeStyle = rgba(t.pro ? PRO : RET, base * (c + 1) / 5); g.beginPath();
      for (let k = k0; k <= k1; k++) { const px = X(p[2 * k]), py = Y(p[2 * k + 1]); k > k0 ? g.lineTo(px, py) : g.moveTo(px, py); }
      g.stroke();
    }
  }
  g.lineJoin = 'miter';
  // the planet
  const pr = Math.max(RP * sc, 4), f = spinF(), turning = Math.abs(f) > STILL, col = turning ? (f > 0 ? PRO : RET) : MUTE;
  for (const t of tracks) {
    const a = 1 - (clock - t.c) / 1.2; if (a <= 0) continue;
    g.fillStyle = rgba(t.pro ? PRO : RET, a); g.beginPath(); g.arc(cx + pr * Math.cos(t.ang), cy - pr * Math.sin(t.ang), 2.6, 0, TAU); g.fill();
  }
  const gr = g.createRadialGradient(cx - pr * .35, cy - pr * .35, pr * .1, cx, cy, pr);
  gr.addColorStop(0, '#dccfb8'); gr.addColorStop(1, '#6d604f');
  g.fillStyle = gr; g.beginPath(); g.arc(cx, cy, pr, 0, TAU); g.fill();
  if (pr > 6) {   // surface markings that turn with the planet
    g.fillStyle = 'rgba(40,32,24,.45)';
    for (const [rr, a0, sz] of [[.5, 0, .22], [.62, 2.3, .16], [.3, 4.2, .18]]) {
      const a = a0 + spinVis; g.beginPath(); g.arc(cx + rr * pr * Math.cos(a), cy - rr * pr * Math.sin(a), sz * pr, 0, TAU); g.fill();
    }
  }
  g.strokeStyle = col; g.lineWidth = 1.5; g.beginPath(); g.arc(cx, cy, pr, 0, TAU); g.stroke();
  if (turning) arcArrow(cx, cy, pr + 8, f > 0 ? .7 : -.7, f > 0 ? 5.1 : -5.1, col, 2);
  label('planet', cx + pr + 14, cy + pr + 12, 'left', INK, 12);
  // which way is which (moved off the bottom corners when the charts sit there)
  const pan = L.pan, low = !(pan && pan.over);
  label('◀ to the star', R.x0 + 6, cy, 'left', MUTE, 12);
  if (compact) return;
  label('↑ inner dust overtakes', R.x0 + 6, low ? R.y1 - 10 : cy + 20, 'left', MUTE, 12);
  label('outer dust falls behind ↓', R.x1 - 6, low || !pan.spin ? R.y1 - 10 : cy, 'right', MUTE, 12);
}
function drawInset() {
  const { x, y, s } = L.inset, cx = x + s / 2, cy = y + s / 2;
  g.save(); g.beginPath(); g.arc(cx, cy, s / 2, 0, TAU); g.fillStyle = 'rgba(0,0,0,.85)'; g.fill(); g.clip();
  drawDisk(cx, cy, s / 2 * .93, true);
  g.restore();
  g.strokeStyle = '#2c3846'; g.lineWidth = 1; g.beginPath(); g.arc(cx, cy, s / 2, 0, TAU); g.stroke();
}

/* ---------- the two charts of step 2 ---------- */
function panelBox(p) {
  g.fillStyle = PANEL; roundRect(p.x + .5, p.y + .5, p.w - 1, p.h - 1, 8); g.fill();
  g.strokeStyle = EDGE; g.lineWidth = 1; g.stroke();
}
// geometry of the angle chart: a fan of the directions hits arrive from, over a close-up of the planet's surface
function fanGeom(p) {
  const small = p.w < 240, fs = small ? 10.5 : 12, pad = small ? 7 : 10;
  const leg = small ? p.y + p.h - pad - fs * .55 : p.y + p.h - pad - fs * .55 - (fs + 4);   // first legend row
  const fy = leg - fs * .55 - 9, top = p.y + pad + 16 + (small ? 4 : fs + 6);
  const Rf = Math.max(16, Math.min(fy - top, p.w / 2 - (small ? pad + 4 : 46)));
  return { small, fs, pad, leg, fx: p.x + p.w / 2, fy, Rf };
}
// a direction θ from straight up (+ to the right) as a canvas angle
const cang = th => th / DEG - Math.PI / 2;
function drawFan(p) {
  panelBox(p);
  const { small, fs, pad, leg, fx, fy, Rf } = fanGeom(p), N = A.np + A.nr;
  text('How the dust hits', p.x + pad, p.y + pad + 7, 'left', INK, fs + 1, 600);
  if (!small) {   // key for the dashed lines
    const w = text('average', p.x + p.w - pad, p.y + pad + 7, 'right', MUTE, fs - 1);
    g.setLineDash([5, 3]); g.strokeStyle = SOFT; g.lineWidth = 1.5; g.beginPath();
    g.moveTo(p.x + p.w - pad - w - 24, p.y + pad + 7); g.lineTo(p.x + p.w - pad - w - 5, p.y + pad + 7); g.stroke(); g.setLineDash([]);
  }
  // guides: the reach of the fullest wedge, and lines every 30°
  g.strokeStyle = GRID; g.lineWidth = 1;
  g.beginPath(); g.arc(fx, fy, Rf, Math.PI, TAU); g.stroke();
  g.beginPath();
  for (const a of [-60, -30, 0, 30, 60]) { g.moveTo(fx, fy); g.lineTo(fx + Rf * Math.cos(cang(a)), fy + Rf * Math.sin(cang(a))); }
  g.stroke();
  if (!small) {
    text('head-on', fx, fy - Rf - 9, 'center', MUTE, fs - 1);
    for (const a of [-60, -30, 30, 60]) text(`${Math.abs(a)}°`, fx + (Rf + 11) * Math.cos(cang(a)), fy + (Rf + 9) * Math.sin(cang(a)), 'center', MUTE, fs - 2);
    text('glancing', p.x + pad, fy - 8, 'left', MUTE, fs - 2); text('glancing', p.x + p.w - pad, fy - 8, 'right', MUTE, fs - 2);
  } else {   // smaller labels inside the fan
    text('head-on', fx + 3, fy - Rf + 9, 'left', MUTE, fs - 1.5);
    text('glancing', p.x + pad + 2, fy - 8, 'left', MUTE, fs - 1.5); text('glancing', p.x + p.w - pad - 2, fy - 8, 'right', MUTE, fs - 1.5);
  }
  // wedges: the share of hits from each 5° of direction (area in proportion), with a 1 px gap between them
  let mx = 0; for (let k = 0; k < NB; k++) mx = Math.max(mx, A.n[k]);
  for (let k = 0; k < NB && mx; k++) {
    if (!A.n[k]) continue;
    const r = Rf * Math.sqrt(A.n[k] / mx);
    g.fillStyle = k >= NB / 2 ? PRO : RET; g.beginPath(); g.moveTo(fx, fy); g.arc(fx, fy, r, cang(-90 + BW * k), cang(-90 + BW * (k + 1))); g.closePath(); g.fill();
    g.strokeStyle = PANEL; g.lineWidth = 1; g.stroke();
  }
  // the average direction of each kind of hit, as a dashed arrow onto the surface
  for (const [n, s, sg] of [[A.np, A.sp, 1], [A.nr, A.sr, -1]]) {
    if (n < 5 || small) continue;
    const a = cang(sg * s / n), ux = Math.cos(a), uy = Math.sin(a), L0 = Rf + 4;
    g.setLineDash([5, 3]); g.strokeStyle = SOFT; g.lineWidth = 1.5; g.beginPath();
    g.moveTo(fx + ux * L0, fy + uy * L0); g.lineTo(fx + ux * 8, fy + uy * 8); g.stroke(); g.setLineDash([]);
    g.fillStyle = SOFT; arrowHead(fx + ux * 2, fy + uy * 2, -ux, -uy, 6);
  }
  // the planet's surface, close up
  g.fillStyle = '#3d342b'; g.fillRect(p.x + 1, fy + 1, p.w - 2, 5);
  g.fillStyle = 'rgba(214,202,182,.8)'; g.fillRect(p.x + 1, fy, p.w - 2, 1.5);
  if (!N) text('no hits yet', fx, fy - Rf * .45, 'center', MUTE, fs);
  // legend: swatch, name and share; averages on the second row
  const pc = n => N ? `${Math.round(100 * n / N)}%` : '–', sw = (x, col) => { g.fillStyle = col; roundRect(x, leg - 5, 10, 10, 2); g.fill(); };
  sw(p.x + pad, RET); sw(p.x + p.w - pad - 10, PRO);
  if (small) {
    text(`↻ ${pc(A.nr)}`, p.x + pad + 15, leg, 'left', INK, fs);
    text(`${pc(A.np)} ↺`, p.x + p.w - pad - 15, leg, 'right', INK, fs);
  } else {
    text(`clockwise ${pc(A.nr)}`, p.x + pad + 15, leg, 'left', INK, fs);
    text(`anticlockwise ${pc(A.np)}`, p.x + p.w - pad - 15, leg, 'right', INK, fs);
    const av = (n, s) => n >= 5 ? `average ${Math.round(s / n)}°` : '';
    text(av(A.nr, A.sr), p.x + pad + 15, leg + fs + 4, 'left', MUTE, fs - 1);
    text(av(A.np, A.sp), p.x + p.w - pad - 15, leg + fs + 4, 'right', MUTE, fs - 1);
  }
}
function spinGeom(p) {
  const small = p.w < 240, fs = small ? 10.5 : 12, pad = small ? 7 : 10;
  return { small, fs, pad, l: p.x + pad + 14, r: p.x + p.w - pad - 6, t: p.y + pad + 24, b: p.y + p.h - pad - fs - 4 };
}
function spinScale(p) {
  const G = spinGeom(p), N = Math.max(50, sim.hits);
  let fm = .2; for (let k = 1; k < hist.length; k += 2) fm = Math.max(fm, Math.abs(hist[k]) * 1.15);
  fm = Math.max(fm, Math.abs(spinF()) * 1.15);
  return { ...G, N, X: v => G.l + (G.r - G.l) * v / N, Y: f => (G.t + G.b) / 2 - (G.b - G.t) / 2 * f / fm };
}
function drawSpin(p) {
  panelBox(p);
  const S = spinScale(p), { small, fs, pad, l, r, t, b, N, X, Y } = S, y0 = Y(0);
  const f = spinF();
  text('How fast it spins', p.x + pad, p.y + pad + 7, 'left', INK, fs + 1, 600);
  if (Math.abs(f) > STILL) { const d = fmtDay(Math.abs(f)); text(d.endsWith(' hours') ? `${d.replace(' hours', '-hour')} day` : `day: ${d}`, p.x + p.w - pad, p.y + pad + 7, 'right', INK, fs); }
  g.fillStyle = 'rgba(255,255,255,.26)'; g.fillRect(l, Math.round(y0), r - l, 1);
  text('↺', p.x + pad, (t + y0) / 2, 'left', MUTE, fs + 1);
  text('↻', p.x + pad, (y0 + b) / 2, 'left', MUTE, fs + 1);
  text('0', l, b + fs * .5 + 5, 'left', MUTE, fs - 1);
  text(`${N.toLocaleString()} impacts`, r, b + fs * .5 + 5, 'right', MUTE, fs - 1);
  // the spin after each hit: a wash down to zero and a 2 px line, blue above zero and red below
  const pts = hist.slice(); if (pts[pts.length - 2] !== sim.hits) pts.push(sim.hits, spinF());
  const path = () => { g.beginPath(); for (let k = 0; k < pts.length; k += 2) { const x = X(pts[k]), y = Y(pts[k + 1]); k ? g.lineTo(x, y) : g.moveTo(x, y); } };
  for (const [col, ya, yb] of [[PRO, t - 6, y0], [RET, y0, b + 6]]) {
    g.save(); g.beginPath(); g.rect(l - 2, ya, r - l + 8, yb - ya); g.clip();
    path(); g.lineTo(X(pts[pts.length - 2]), y0); g.lineTo(X(pts[0]), y0); g.closePath(); g.fillStyle = rgba(col, .12); g.fill();
    path(); g.strokeStyle = col; g.lineWidth = 2; g.lineJoin = 'round'; g.lineCap = 'round'; g.stroke();
    g.restore();
  }
  g.lineCap = 'butt'; g.lineJoin = 'miter';
  // the latest value: a dot with a ring
  const ex = X(sim.hits), ey = Y(f);
  g.fillStyle = PANEL; g.beginPath(); g.arc(ex, ey, 6, 0, TAU); g.fill();
  g.fillStyle = f > 0 ? PRO : f < 0 ? RET : MUTE; g.beginPath(); g.arc(ex, ey, 4, 0, TAU); g.fill();
}

/* ---------- hover and tap read-outs for the charts ---------- */
const hov = { x: -1, y: -1, until: 0 };
const inBox = (p, x, y) => p && x >= p.x && x <= p.x + p.w && y >= p.y && y <= p.y + p.h;
function tip(lines, px, py) {
  g.font = '12px "Segoe UI", system-ui, sans-serif';
  const w = Math.max(...lines.map(s => g.measureText(s).width)) + 18, h = lines.length * 17 + 9;
  let x = px + 14, y = py - h - 10;
  if (x + w > L.W - 4) x = px - w - 14;
  x = clamp(x, 4, Math.max(4, L.W - w - 4));
  if (y < 4) y = py + 16;
  g.fillStyle = 'rgba(18,25,34,.97)'; roundRect(x, y, w, h, 6); g.fill(); g.strokeStyle = '#33414f'; g.lineWidth = 1; g.stroke();
  lines.forEach((s, k) => text(s, x + 9, y + 13 + 17 * k, 'left', k ? SOFT : INK, 12, k ? 400 : 600));
}
function drawHover() {
  const pan = L.pan; if (!pan || performance.now() > hov.until) return;
  const { x, y } = hov, N = A.np + A.nr;
  if (inBox(pan.fan, x, y)) {
    const { fx, fy, Rf } = fanGeom(pan.fan), dx = x - fx, dy = fy - y, d = Math.hypot(dx, dy);
    if (dy < -2 || d > Rf + 14) return;
    const th = Math.atan2(dx, dy) * DEG, k = clamp(Math.floor((th + 90) / BW), 0, NB - 1), n = A.n[k], lo = Math.abs(-90 + BW * k), hi = Math.abs(-90 + BW * (k + 1));
    g.fillStyle = 'rgba(255,255,255,.18)'; g.beginPath(); g.moveTo(fx, fy); g.arc(fx, fy, Rf, cang(-90 + BW * k), cang(-90 + BW * (k + 1))); g.closePath(); g.fill();
    tip([`${Math.min(lo, hi)}–${Math.max(lo, hi)}° from head-on, pushing it ${k >= NB / 2 ? 'anticlockwise' : 'clockwise'}`,
      N ? `${n.toLocaleString()} hit${n === 1 ? '' : 's'}, ${(100 * n / N).toFixed(n && 100 * n / N < 10 ? 1 : 0)}% of all` : 'no hits yet'], x, y);
  } else if (inBox(pan.spin, x, y)) {
    const S = spinScale(pan.spin); if (x < S.l || x > S.r || sim.hits < 1) return;
    const want = (x - S.l) / (S.r - S.l) * S.N, pts = hist.slice(); pts.push(sim.hits, spinF());
    let best = 0; for (let k = 0; k < pts.length; k += 2) if (Math.abs(pts[k] - want) < Math.abs(pts[best] - want)) best = k;
    const n = pts[best], f = pts[best + 1], px = S.X(n), py = S.Y(f);
    g.fillStyle = 'rgba(255,255,255,.35)'; g.fillRect(Math.round(px), S.t - 4, 1, S.b - S.t + 8);
    g.fillStyle = PANEL; g.beginPath(); g.arc(px, py, 6, 0, TAU); g.fill();
    g.fillStyle = f > 0 ? PRO : RET; g.beginPath(); g.arc(px, py, 4, 0, TAU); g.fill();
    tip([`After ${n.toLocaleString()} impact${n === 1 ? '' : 's'}`,
      Math.abs(f) < STILL ? 'not spinning yet' : `spinning ${f > 0 ? 'anticlockwise' : 'clockwise'}, a day of ${fmtDay(Math.abs(f))}`], x, y);
  }
}

/* ---------- the planets today (step 3) ---------- */
const PLANETS = [
  { n: 'Mercury', t: .03, c: '#a39e98' }, { n: 'Venus', t: 177.4, c: '#e3c98f', note: 'spins backwards' },
  { n: 'Earth', t: 23.4, c: '#3f7fc4' }, { n: 'Mars', t: 25.2, c: '#c1603a' },
  { n: 'Jupiter', t: 3.1, c: '#d4b08a', bands: true }, { n: 'Saturn', t: 26.7, c: '#dcc690', ring: true },
  { n: 'Uranus', t: 97.8, c: '#9dd6dc', note: 'on its side' }, { n: 'Neptune', t: 28.3, c: '#4a6bd6' }
];
function ring(r, front) {   // Saturn's rings, seen from a little above, drawn in the planet's tilted frame
  g.strokeStyle = 'rgba(222,204,160,.62)'; g.lineWidth = r * .3;
  g.beginPath(); g.ellipse(0, 0, r * 1.85, r * .34, 0, front ? 0 : Math.PI, front ? Math.PI : TAU); g.stroke();
}
function drawPlanet(p, x, y, r, ph) {
  const tilt = p.t * Math.PI / 180, col = p.t > 90 ? RET : PRO;
  if (p.ring) { g.save(); g.translate(x, y); g.rotate(tilt); ring(r, false); g.restore(); }
  const gr = g.createRadialGradient(x - r * .35, y - r * .35, r * .1, x, y, r);
  gr.addColorStop(0, shade(p.c, .35)); gr.addColorStop(.6, p.c); gr.addColorStop(1, shade(p.c, -.55));
  g.fillStyle = gr; g.beginPath(); g.arc(x, y, r, 0, TAU); g.fill();
  g.save(); g.beginPath(); g.arc(x, y, r, 0, TAU); g.clip(); g.translate(x, y); g.rotate(tilt);
  if (p.bands) { g.fillStyle = 'rgba(120,80,50,.28)'; for (const b of [-.55, -.22, .18, .5]) g.fillRect(-r, b * r - r * .07, 2 * r, r * .14); }
  // lines of longitude: the side facing us moves left to right in the planet's own frame (anticlockwise seen from its north)
  g.strokeStyle = 'rgba(0,0,0,.3)'; g.lineWidth = Math.max(1, r * .045);
  for (let k = 0; k < 6; k++) {
    const lam = ph + k * TAU / 6; if (Math.cos(lam) <= 0) continue;
    const ax = r * Math.sin(lam); g.beginPath(); g.ellipse(0, 0, Math.abs(ax), r, 0, -Math.PI / 2, Math.PI / 2, ax < 0); g.stroke();
  }
  g.strokeStyle = 'rgba(255,255,255,.28)'; g.lineWidth = 1; g.beginPath(); g.moveTo(-r, 0); g.lineTo(r, 0); g.stroke();
  g.restore();
  g.save(); g.translate(x, y); g.rotate(tilt);
  if (p.ring) ring(r, true);
  // spin axis, arrow along the spin (angular momentum), and a ring arrow showing the turning
  g.strokeStyle = col; g.fillStyle = col; g.lineWidth = 2;
  g.beginPath(); g.moveTo(0, -r); g.lineTo(0, -r * 1.55); g.moveTo(0, r); g.lineTo(0, r * 1.3); g.stroke();
  arrowHead(0, -r * 1.55 - 4, 0, -1, 7);
  const ey = -r * 1.32, rx = Math.max(8, r * .38), ry = Math.max(3, r * .12), th = .35;
  g.lineWidth = 1.6; g.beginPath(); g.ellipse(0, ey, rx, ry, 0, Math.PI - .15, th, true); g.stroke();
  arrowHead(rx * Math.cos(th), ey + ry * Math.sin(th), rx * Math.sin(th), -ry * Math.cos(th), 6);
  g.restore();
}
function drawPlanets() {
  const { W, H, R } = L, rw = R.x1 - R.x0, rh = R.y1 - R.y0;
  g.fillStyle = '#000'; g.fillRect(0, 0, W, H); drawStars();
  let best = null;
  for (const cols of [8, 4, 2]) {
    const rows = 8 / cols, cw = rw / cols, ch = rh / rows, r = Math.min(cw * .28, (ch - 46) * .3);
    if (!best || r > best.r) best = { cols, rows, cw, ch, r };
  }
  const { cols, rows, cw } = best, r = Math.max(10, Math.min(best.r, 90)), ph = 1.8 * T;
  const ch = Math.min(best.ch, r * 3.4 + 56), y0 = (R.y0 + R.y1) / 2 - rows * ch / 2;
  PLANETS.forEach((p, i) => {
    const x = R.x0 + (i % cols + .5) * cw, y = y0 + (Math.floor(i / cols) + .5) * ch - 12;
    drawPlanet(p, x, y, r, ph);
    const fs = clamp(r * .42, 12, 20);
    label(p.n, x, y + r * 1.72 + fs * .8, 'center', INK, fs, 600);
    const tl = `${p.t < 1 ? '0' : p.t.toFixed(p.t < 10 ? 1 : 0)}° tilt${p.note ? ' · ' + p.note : ''}`;
    label(tl, x, y + r * 1.72 + fs * 2, 'center', p.note ? SOFT : MUTE, clamp(fs * .7, 11, 14));
  });
}

/* ---------- frame ---------- */
function draw() {
  const d = fitCanvas(); if (layoutDirty) layout();
  g.setTransform(d, 0, 0, d, 0, 0);
  if (st.step === 0) {
    g.fillStyle = '#000'; g.fillRect(0, 0, L.W, L.H); drawStars();
    const { R } = L; drawDisk((R.x0 + R.x1) / 2, (R.y0 + R.y1) / 2, Math.min(R.x1 - R.x0, R.y1 - R.y0) / 2 * .9, false);
  } else if (SIM(st.step)) {
    drawSim(); drawInset();
    if (L.pan) { drawFan(L.pan.fan); if (L.pan.spin) drawSpin(L.pan.spin); drawHover(); }
  } else drawPlanets();
}
function advance(rdt) {   // one frame of rdt real seconds
  clock += rdt;
  const dt = rdt * st.speed * BASE;
  if (SIM(st.step)) { advanceSim(dt); spinVis += clamp(7 * spinF(), -5, 5) * rdt; }
  else T += dt;
}
let last = performance.now(), lastRead = 0;
function frame(now) {
  const rdt = Math.min(.05, (now - last) / 1000); last = now;
  if (st.run) advance(rdt);
  draw();
  if (now - lastRead > 150) { updReadout(); lastRead = now; }
  requestAnimationFrame(frame);
}

/* ---------- controls ---------- */
function setRun(on) {
  st.run = on;
  $('pause').textContent = on ? '❚❚' : '▶';
  $('pause').setAttribute('aria-label', on ? 'Pause' : 'Play');
}
function setControls(on) {
  st.controls = on;
  $('controls').hidden = !on;
  $('show').hidden = on;
  layoutDirty = true;
}
document.querySelectorAll('[data-step]').forEach(b => b.addEventListener('click', () => setStep(+b.dataset.step)));
$('next').addEventListener('click', () => setStep((st.step + 1) % NSTEP));
$('speed').addEventListener('change', e => { st.speed = +e.target.value; });
$('pause').addEventListener('click', () => setRun(!st.run));
$('restart').addEventListener('click', restartStep);
$('hide').addEventListener('click', () => setControls(false));
$('show').addEventListener('click', () => setControls(true));
$('sourcesBtn').addEventListener('click', () => $('sources').showModal());
document.addEventListener('keydown', e => {
  if (e.ctrlKey || e.metaKey || e.altKey || e.target.closest('input, select, dialog')) return;
  const k = e.key;
  if (k === 'h' || k === 'H') setControls(!st.controls);
  else if (k === ' ' && e.target.tagName !== 'BUTTON') { e.preventDefault(); setRun(!st.run); }
  else if (k === 'r' || k === 'R') restartStep();
  else if (k === 'ArrowRight') setStep(Math.min(NSTEP - 1, st.step + 1));
  else if (k === 'ArrowLeft') setStep(Math.max(0, st.step - 1));
  else if (k >= '1' && k <= String(NSTEP)) setStep(+k - 1);
});
// zoom the riding-along view: scroll, pinch, double-click to reset
const setZoom = z => { st.zoom = clamp(z, .5, 4); layoutDirty = true; };
cv.addEventListener('wheel', e => { if (!SIM(st.step)) return; e.preventDefault(); setZoom(st.zoom * Math.exp(-e.deltaY * .0015)); }, { passive: false });
cv.addEventListener('dblclick', () => { if (SIM(st.step)) setZoom(1); });
const touches = new Map(); let pinch = null;
cv.addEventListener('pointerdown', e => {
  touches.set(e.pointerId, [e.clientX, e.clientY]);
  if (touches.size === 2) { const [a, b] = [...touches.values()]; pinch = { d: Math.hypot(a[0] - b[0], a[1] - b[1]), z: st.zoom }; }
  if (e.pointerType !== 'mouse') Object.assign(hov, { x: e.clientX, y: e.clientY, until: performance.now() + 2500 });   // a tap shows a chart's read-out
});
cv.addEventListener('pointermove', e => {
  if (e.pointerType === 'mouse') Object.assign(hov, { x: e.clientX, y: e.clientY, until: Infinity });
  if (!touches.has(e.pointerId)) return;
  touches.set(e.pointerId, [e.clientX, e.clientY]);
  if (pinch && touches.size === 2 && SIM(st.step)) { const [a, b] = [...touches.values()]; setZoom(pinch.z * Math.hypot(a[0] - b[0], a[1] - b[1]) / pinch.d); }
});
cv.addEventListener('pointerleave', e => { if (e.pointerType === 'mouse') hov.until = 0; });
const lift = e => { touches.delete(e.pointerId); if (touches.size < 2) pinch = null; };
cv.addEventListener('pointerup', lift); cv.addEventListener('pointercancel', lift);
addEventListener('resize', () => { layoutDirty = true; });
const ro = new ResizeObserver(() => { layoutDirty = true; });
ro.observe($('caption')); ro.observe($('controls'));

setRun(st.run);
setStep(0);
requestAnimationFrame(frame);
window.__app = { st, sim, P, A, BASE, L: () => L, hist: () => hist, hov, setStep, setRun, setZoom, resetSim, spinF, advance, draw, updReadout, get T() { return T; } };
