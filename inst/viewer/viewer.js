/* antibodyome, the printed array.
 *
 * THE RULE THIS FILE KEEPS. R decides, the page draws. What arrives is the
 * measurement, the reference and spread of each probe, the level removed
 * from each serum, and the calls. This file rescales for colour and for the
 * numbers it reports under the cursor, using the reference R estimated; it
 * never estimates one, and it NEVER evaluates the threshold. A threshold
 * comparison is where a last-bit difference between two implementations
 * becomes a different answer, so that comparison is made once, in R, and
 * read here. If you are tempted to write `z > threshold` below, don't: read
 * `calls` instead.
 */
(function () {
"use strict";

var D = window.PLATE;
var P = D.probes.length, N = D.sera.length, L = D.layout;

var STAGES = [
  {key: "measured", label: "1 &middot; Measured value",
   hint: "the value as deposited, at the spot it was printed on"},
  {key: "scaled",   label: "2 &middot; Against the reference",
   hint: "distance from the probe's reference, in units of its spread"},
  {key: "centred",  label: "3 &middot; After centring the serum",
   hint: "the serum's own level removed, so breadth is not level"},
  {key: "call",     label: "4 &middot; Called reactive",
   hint: "read from the package, not recomputed here"}
];

var state = {ref: 0, serum: 0, stage: 0, zoom: null, mark: -1};

/* ---- cell index: a grid position back to the probe that sits on it ---- */

var cellProbe = new Int32Array(L.width * L.height).fill(-1);
for (var p = 0; p < P; p++)
  for (var k = 0; k < L.replicate; k++)
    cellProbe[(L.y[p] - 1) * L.width + (L.x[p] - 1 + k)] = p;

/* ---- the values of one stage, for the serum on screen ------------------ */

function ref() { return D.references[state.ref]; }

function valueAt(p) {                       /* the current stage, one probe */
  var r = ref(), base = state.serum * P;
  var m = D.measured[base + p];
  switch (STAGES[state.stage].key) {
    case "measured": return m;
    case "scaled":   return (m - r.location[p]) / r.scale[p];
    case "centred":  return (m - r.location[p]) / r.scale[p] - r.shift[state.serum];
    default:         return r.calls[base + p];   /* read, not recomputed */
  }
}

function serumValues() {
  var v = new Float64Array(P);
  for (var p = 0; p < P; p++) v[p] = valueAt(p);
  return v;
}

/* ---- colour, matching plot.antibodyome_plate() ------------------------- */

function clamp01(u) { return u < 0 ? 0 : u > 1 ? 1 : u; }
function b(u) { return Math.round(255 * clamp01(u)); }

function fluorescence(v, lo, hi) {
  var u = clamp01((v - lo) / (hi - lo));
  return [b(1.45 * u - 0.55), b(1.25 * u), b(1.60 * u - 0.75)];
}

function diverging(v, lim) {
  var u = Math.max(-1, Math.min(1, v / lim));
  var n = Math.max(-u, 0), q = Math.max(u, 0);
  return [b(0.64 + 0.34 * q - 0.36 * n), b(0.64 - 0.32 * q - 0.20 * n),
          b(0.64 - 0.40 * q + 0.28 * n)];
}

var CALLED = [11, 11, 11], QUIET = [230, 230, 224];
var GLASS = [248, 248, 245], SAND = [251, 243, 231];
var Z_LIMIT = 6;

function limits(v) {                        /* as the figure trims it */
  var s = Float64Array.from(v).sort();
  var q = function (f) { return s[Math.min(s.length - 1,
      Math.max(0, Math.round(f * (s.length - 1))))]; };
  return [q(0.02), q(0.995)];
}

function painter(v) {
  var stage = STAGES[state.stage].key;
  if (stage === "call") return function (x) { return x > 0 ? CALLED : QUIET; };
  if (stage === "measured") {
    var lim = limits(v);
    return function (x) { return fluorescence(x, lim[0], lim[1]); };
  }
  return function (x) { return diverging(x, Z_LIMIT); };
}

/* ---- the window on the slide ------------------------------------------- */

function windowRect() {
  if (state.zoom === null)
    return {x0: 0, y0: 0, w: L.width, h: L.height};
  var i = state.zoom - 1;
  return {x0: (i % L.across) * (L.block_width + L.gap),
          y0: Math.floor(i / L.across) * (L.block_height + L.gap),
          w: L.block_width, h: L.block_height};
}

var canvas = document.getElementById("plate");
var ctx = canvas.getContext("2d", {alpha: false});
var scale = 1, rect = null;

/* The room the plate actually has. The head is the full width of the plate
 * column and does not grow with the canvas, so measuring it cannot feed the
 * canvas's own size back into the next one. A constant here would have made
 * the slide wider than a phone. */
function budget() {
  var head = document.querySelector(".plate-head");
  var plate = document.querySelector(".plate");
  var side = document.querySelector(".readout");
  var tall = window.innerHeight || 900;
  // Side by side, the plate shares the screen with the controls and the
  // readout, so it takes a screen less their height. Stacked, on a narrow
  // screen, it has the width to itself and the page scrolls: capping the
  // height there only shrank the slide to nothing. The stylesheet pins the
  // readout to the top in that arrangement, so a finger low on a tall slide
  // still sees what it is pointing at.
  var stacked = plate && side && side.offsetTop < plate.offsetTop - 8;
  return {w: Math.max(200, head && head.clientWidth ? head.clientWidth : 560),
          h: Math.max(240, stacked ? tall : tall - 210)};
}

function draw() {
  var v = serumValues(), paint = painter(v);
  rect = windowRect();
  // The budget is what should decide the size. The cap only stops a very
  // small window, a one-block array say, from filling the screen with
  // a dozen spots.
  var room = budget();
  scale = Math.max(1, Math.min(26, Math.floor(room.h / rect.h),
                               Math.floor(room.w / rect.w)));
  canvas.width = rect.w * scale;
  canvas.height = rect.h * scale;
  canvas.classList.toggle("illustrative", !L.measured);

  var img = ctx.createImageData(rect.w, rect.h);
  var ground = L.measured ? GLASS : SAND;
  var d = img.data;
  for (var yy = 0; yy < rect.h; yy++) {
    for (var xx = 0; xx < rect.w; xx++) {
      var probe = cellProbe[(rect.y0 + yy) * L.width + (rect.x0 + xx)];
      var c = probe < 0 ? ground : paint(v[probe]);
      var o = 4 * (yy * rect.w + xx);
      d[o] = c[0]; d[o + 1] = c[1]; d[o + 2] = c[2]; d[o + 3] = 255;
    }
  }
  var off = document.createElement("canvas");
  off.width = rect.w; off.height = rect.h;
  off.getContext("2d").putImageData(img, 0, 0);
  ctx.imageSmoothingEnabled = false;
  ctx.drawImage(off, 0, 0, canvas.width, canvas.height);

  if (state.mark >= 0) ringMark();
  drawKey(v);
  labels();
}

function ringMark() {
  var gx = L.x[state.mark] - 1 - rect.x0, gy = L.y[state.mark] - 1 - rect.y0;
  if (gx < 0 || gy < 0 || gx >= rect.w || gy >= rect.h) return;
  ctx.strokeStyle = "#d4312e";
  ctx.lineWidth = Math.max(1.5, scale / 3);
  ctx.strokeRect(gx * scale - 1, gy * scale - 1,
                 L.replicate * scale + 2, scale + 2);
}

/* ---- the key, drawn from the same ramps -------------------------------- */

function drawKey(v) {
  var kc = document.getElementById("key"), k = kc.getContext("2d");
  var stage = STAGES[state.stage].key, W = kc.width;
  k.clearRect(0, 0, W, kc.height);
  // The context survives between draws, alignment included. Every branch
  // below sets its own, so the state one stage left behind cannot decide
  // where the next stage's labels land.
  k.textAlign = "left";
  if (stage === "call") {
    k.fillStyle = "rgb(11,11,11)"; k.fillRect(2, 8, 16, 16);
    k.fillStyle = "rgb(230,230,224)"; k.fillRect(112, 8, 16, 16);
    k.fillStyle = "#6a6a63"; k.font = "11px sans-serif";
    k.fillText("called", 24, 20); k.fillText("not called", 134, 20);
    text("");
    return;
  }
  var lim = stage === "measured" ? limits(v) : [-Z_LIMIT, Z_LIMIT];
  for (var i = 0; i < W; i++) {
    var x = lim[0] + (i / (W - 1)) * (lim[1] - lim[0]);
    var c = stage === "measured" ? fluorescence(x, lim[0], lim[1])
                                 : diverging(x, Z_LIMIT);
    k.fillStyle = "rgb(" + c[0] + "," + c[1] + "," + c[2] + ")";
    k.fillRect(i, 6, 1, 18);
  }
  k.strokeStyle = "#ddddd6"; k.strokeRect(0.5, 6.5, W - 1, 18);
  k.fillStyle = "#6a6a63"; k.font = "11px sans-serif";
  k.fillText(lim[0].toFixed(1), 0, 38);
  k.textAlign = "right"; k.fillText(lim[1].toFixed(1), W, 38);
  if (stage !== "measured") {
    var t = ref().threshold, px = W * (t - lim[0]) / (lim[1] - lim[0]);
    if (px > 10 && px < W - 10) {
      k.strokeStyle = "#1b1b19"; k.beginPath();
      k.moveTo(px, 4); k.lineTo(px, 26); k.stroke();
      k.textAlign = "center"; k.fillStyle = "#1b1b19";
      k.fillText("call at " + t, px, 38);
    }
  }
  text(stage === "measured" ? "trimmed to the 2nd and 99.5th percentile of this serum"
                            : "deviations from the reference, clipped at \u00b1" + Z_LIMIT);
  function text(s) { document.getElementById("key-hint").textContent = s; }
}

/* ---- the arithmetic of one spot ---------------------------------------- */

function num(x, dp) {
  return (x === null || x === undefined || !isFinite(x)) ? "\u2014"
         : x.toFixed(dp === undefined ? 3 : dp);
}

/* A phone has no cursor to be under and nothing to hover, so the words for
 * what to do with the plate follow the device rather than assume a mouse. */
var TOUCH = typeof window.matchMedia === "function" &&
            window.matchMedia("(hover: none)").matches;
var IDLE = TOUCH ? "Touch a spot." : "Move over a spot.";

function nameTheGesture() {
  var set = function (id, s) {
    var e = document.getElementById(id);
    if (e) e.textContent = s;
  };
  if (!TOUCH) return;
  set("readout-title", "Under your finger");
  set("plate-hint", "Tap a block to enlarge it. Drag across the spots to " +
                    "read their arithmetic.");
  readout(-1);
}

function readout(p) {
  var box = document.getElementById("readout");
  var r = ref(), empty = p < 0, base = state.serum * P;
  var m, loc, scl, z, shift, cz, called;
  if (!empty) {
    m = D.measured[base + p]; loc = r.location[p]; scl = r.scale[p];
    z = (m - loc) / scl; shift = r.shift[state.serum];
    cz = r.centred ? z - shift : z; called = r.calls[base + p] > 0;
  }
  // Empty, the same table is drawn with its values blank rather than a line
  // of prose. Stacked above the plate on a phone, prose and then a table are
  // different heights, and the plate would jump away from the finger that
  // just touched it. It also shows what is about to be answered.
  var dash = "\u2014";
  var rows = [
    ["measured", empty ? dash : num(m)],
    ["reference", empty ? dash : num(loc) + " <span class=\"muted\">median of " +
       r.n_controls + "</span>"],
    ["spread", empty ? dash
       : num(scl) + (r.floored[p] ? " <span class=\"muted\">floored</span>" : "")],
    ["against it", empty ? dash : "<b>" + num(z) + "</b>"]
  ];
  if (r.centred) rows.push(["serum level", empty ? dash : num(shift)],
                           ["centred", empty ? dash : "<b>" + num(cz) + "</b>"]);
  box.innerHTML =
    '<p class="probe' + (empty ? " muted" : "") + '">' +
      (empty ? IDLE : esc(D.probes[p])) + "</p>" +
    '<p class="where">' + (empty ? "&nbsp;"
      : "block " + L.block[p] + ", row " + L.row[p] +
        ", column " + L.column[p] +
        (L.replicate > 1 ? " \u00b7 printed in " + L.replicate : "")) + "</p>" +
    "<table>" + rows.map(function (kv, i) {
      return '<tr class="' + (i === 3 ? "step" : "") + '"><td>' + kv[0] +
             '</td><td class="num">' + kv[1] + "</td></tr>";
    }).join("") +
    '<tr class="step result"><td>call</td><td class="num' +
      (empty ? '">' + dash : called ? ' yes">yes' : '">no') + "</td></tr></table>" +
    '<p class="hint">The call comes from the package. This page does not ' +
    "apply the threshold.</p>";
}

function esc(s) {
  return String(s).replace(/[&<>"]/g, function (c) {
    return {"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;"}[c];
  });
}

/* ---- pointer ------------------------------------------------------------ */

function cellUnder(ev) {
  var r = canvas.getBoundingClientRect();
  var gx = Math.floor((ev.clientX - r.left) / (r.width / rect.w));
  var gy = Math.floor((ev.clientY - r.top) / (r.height / rect.h));
  if (gx < 0 || gy < 0 || gx >= rect.w || gy >= rect.h) return -1;
  return cellProbe[(rect.y0 + gy) * L.width + (rect.x0 + gx)];
}

var tip = document.getElementById("tooltip");

function inspect(ev) {
  var p = cellUnder(ev);
  readout(p);
  if (p < 0) { tip.hidden = true; return; }
  var v = valueAt(p);
  tip.hidden = false;
  tip.textContent = D.probes[p] + "  " +
    (STAGES[state.stage].key === "call" ? (v > 0 ? "called" : "not called")
                                        : num(v, 2));
  var r = canvas.getBoundingClientRect();
  tip.style.left = (ev.clientX - r.left + 12) + "px";
  tip.style.top = (ev.clientY - r.top + 12) + "px";
}

canvas.addEventListener("mousemove", inspect);

canvas.addEventListener("mouseleave", function () {
  tip.hidden = true; readout(-1);
});

/* A finger cannot hover, so a touch that lands on the plate, or slides over
 * it, reads the spot instead. The slide must not scroll the page under it;
 * a tap still reaches the click handler below and enters the block. */
["touchstart", "touchmove"].forEach(function (name) {
  canvas.addEventListener(name, function (ev) {
    if (!ev.touches.length) return;
    if (name === "touchmove") ev.preventDefault();
    inspect(ev.touches[0]);
  }, {passive: name === "touchstart"});
});

/* Room changes when the window does, and on a phone when it is turned. */
var pending = false;
window.addEventListener("resize", function () {
  if (pending) return;
  pending = true;
  window.requestAnimationFrame(function () { pending = false; draw(); });
});

canvas.addEventListener("click", function (ev) {
  if (state.zoom !== null) return;
  var r = canvas.getBoundingClientRect();
  var gx = Math.floor((ev.clientX - r.left) / (r.width / rect.w));
  var gy = Math.floor((ev.clientY - r.top) / (r.height / rect.h));
  var bx = Math.floor(gx / (L.block_width + L.gap));
  var by = Math.floor(gy / (L.block_height + L.gap));
  var n = by * L.across + bx + 1;
  if (bx < L.across && n >= 1 && n <= L.n_blocks) { state.zoom = n; draw(); }
});

/* ---- controls ----------------------------------------------------------- */

function labels() {
  var r = ref(), s = STAGES[state.stage];
  document.getElementById("view-label").textContent =
    state.zoom === null ? "whole slide, " + P + " probes"
                        : "block " + state.zoom + " of " + L.n_blocks;
  document.getElementById("unzoom").hidden = state.zoom === null;
  document.getElementById("stage-hint").innerHTML = s.hint;
  var w = document.getElementById("stage-warning");
  if (s.key === "scaled" || s.key === "centred") {
    w.hidden = false;
    w.textContent = "The reference of a probe is estimated down its own " +
      "column, over the " + r.n_controls + " sera that set it. This step is " +
      "not a rescaling of each spot on its own.";
  } else { w.hidden = true; }

  var calls = 0, base = state.serum * P;
  for (var p = 0; p < P; p++) calls += r.calls[base + p] > 0 ? 1 : 0;
  document.getElementById("serum-hint").textContent =
    (D.groups ? D.groups[state.serum] + " \u00b7 " : "") +
    calls + " of " + P + " placed probes called";
  document.getElementById("reference-hint").textContent =
    r.n_controls + " sera set the reference \u00b7 call at z > " + r.threshold +
    (r.centred ? "" : " \u00b7 not centred");
}

function setStage(i) {
  state.stage = i;
  var bs = document.querySelectorAll("#stages button");
  for (var k = 0; k < bs.length; k++)
    bs[k].setAttribute("aria-pressed", k === i ? "true" : "false");
  draw();
}

function setSerum(i) {
  state.serum = Math.max(0, Math.min(N - 1, i));
  document.getElementById("serum").selectedIndex = state.serum;
  document.getElementById("scrub").value = state.serum;
  draw();
}

function build() {
  document.getElementById("title").textContent = D.title;
  document.title = "antibodyome \u00b7 " + D.title;

  var sel = document.getElementById("reference");
  D.references.forEach(function (r, i) {
    sel.add(new Option(r.name, i));
  });
  sel.disabled = D.references.length < 2;
  sel.onchange = function () { state.ref = +this.value; draw(); };

  var ss = document.getElementById("serum");
  var last = null, grp = ss;
  D.sera.forEach(function (name, i) {
    if (D.groups && D.groups[i] !== last) {
      last = D.groups[i];
      grp = document.createElement("optgroup");
      grp.label = last;
      ss.appendChild(grp);
    }
    grp.appendChild(new Option(name, i));
  });
  ss.onchange = function () { setSerum(+this.value); };
  var scrub = document.getElementById("scrub");
  scrub.max = N - 1;
  scrub.oninput = function () { setSerum(+this.value); };
  document.getElementById("prev").onclick = function () { setSerum(state.serum - 1); };
  document.getElementById("next").onclick = function () { setSerum(state.serum + 1); };

  var holder = document.getElementById("stages");
  STAGES.forEach(function (s, i) {
    var b = document.createElement("button");
    b.type = "button"; b.innerHTML = s.label;
    b.onclick = function () { setStage(i); };
    holder.appendChild(b);
  });

  var dl = document.getElementById("probe-list");
  D.probes.forEach(function (name) { dl.appendChild(new Option(name)); });
  document.getElementById("find").onchange = function () {
    var p = D.probes.indexOf(this.value.trim());
    var hint = document.getElementById("find-hint");
    if (p < 0) {
      state.mark = -1;
      hint.textContent = this.value ? "not placed on this array" :
        "Marks it and opens its block.";
    } else {
      state.mark = p;
      state.zoom = L.block[p];
      hint.textContent = "block " + L.block[p];
    }
    draw();
  };

  document.getElementById("unzoom").onclick = function () {
    state.zoom = null; draw();
  };

  document.getElementById("provenance").innerHTML =
    esc(N + " sera \u00d7 " + P + " placed probes") +
    " &middot; antibodyome " + esc(D.package) +
    " &middot; " + (L.measured
      ? "positions from " + esc(L.source || "a platform description")
      : '<span class="flag">illustrative arrangement, NOT printed positions</span>');

  document.getElementById("honesty").textContent =
    "Brightness is the measured value rendered, not a scanner image: public " +
    "deposits carry processed matrices, not the scan. This page rescales for " +
    "colour and for the numbers it reports, using the reference the package " +
    "estimated. It never estimates a reference and never applies the " +
    "threshold \u2014 calls are read from the package. Nothing is uploaded; " +
    "the data sit beside this file.";

  nameTheGesture();
  setStage(0);
  setSerum(0);
}

build();
})();
