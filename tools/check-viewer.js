/* Exercise inst/viewer in node, against a directory view_plate() wrote.
 *
 *   Rscript -e 'library(antibodyome); Y <- ...; view_plate(r, l, Y,
 *                dir = "vw", browse = FALSE)'
 *   node antibodyome/tools/check-viewer.js vw
 *
 * WHY THIS EXISTS, AND WHAT IT DOES NOT DO. R CMD check never runs the
 * page, so the JavaScript has no cover in the package's own suite and none
 * in CI. This stub supplies enough DOM to build the page and work every
 * control, which catches reference errors, typos and broken control flow.
 * It draws nothing and asserts nothing about appearance: a figure that
 * comes out wrong but does not throw will pass here. Run it after touching
 * inst/viewer, and look at the page in a browser before believing it.
 *
 * It also cross-checks the one derivation the page is allowed to make. The
 * page recomputes a rescaled value for colour and for the readout, but must
 * read every call from R. The last check below applies the threshold the
 * way the page is forbidden to, and reports where that would disagree.
 */
"use strict";
const fs = require("fs");
const path = require("path");

const dir = process.argv[2];
if (!dir) {
    console.error("usage: node check-viewer.js <directory view_plate() wrote>");
    process.exit(2);
}

/* ---- just enough DOM ---------------------------------------------------- */

function mkCtx() {
    const calls = [];
    const rec = n => (...a) => calls.push([n, ...a]);
    return {
        calls,
        createImageData: (w, h) => ({width: w, height: h,
                                     data: new Uint8ClampedArray(w * h * 4)}),
        putImageData: rec("putImageData"), drawImage: rec("drawImage"),
        fillRect: rec("fillRect"), strokeRect: rec("strokeRect"),
        clearRect: rec("clearRect"), fillText: rec("fillText"),
        beginPath: rec("beginPath"), moveTo: rec("moveTo"),
        lineTo: rec("lineTo"), stroke: rec("stroke"),
        set fillStyle(v) {}, set strokeStyle(v) {}, set lineWidth(v) {},
        set font(v) {}, set textAlign(v) {}, set imageSmoothingEnabled(v) {}
    };
}

class El {
    constructor(tag) {
        this.tagName = (tag || "div").toUpperCase();
        this.children = []; this.attrs = {}; this.style = {};
        this._text = ""; this._html = ""; this.options = [];
        this.selectedIndex = 0;
        this.classList = {toggle: () => {}, add: () => {}, remove: () => {}};
        if (this.tagName === "CANVAS") {
            this.width = 300; this.height = 150;
            this._ctx = mkCtx();
            this.getContext = () => this._ctx;
            this.getBoundingClientRect = () =>
                ({left: 0, top: 0, width: this.width, height: this.height});
        }
    }
    get textContent() { return this._text; }
    set textContent(v) { this._text = String(v); }
    get innerHTML() { return this._html; }
    set innerHTML(v) { this._html = String(v); }
    appendChild(c) { this.children.push(c); return c; }
    add(o) { this.options.push(o); this.children.push(o); return o; }
    setAttribute(k, v) { this.attrs[k] = v; }
    getAttribute(k) { return this.attrs[k]; }
    addEventListener(t, f) { (this._on = this._on || {})[t] = f; }
    fire(t, ev) { if (this._on && this._on[t]) this._on[t](ev || {}); }
}

const registry = new Map();
const byId = id => {
    if (!registry.has(id))
        registry.set(id, new El(id === "plate" || id === "key" ? "canvas" : "div"));
    return registry.get(id);
};

/* The three boxes the page measures to decide how much room the plate has.
 * `screen` below moves them between the two arrangements the stylesheet
 * produces: columns side by side, and stacked on a narrow screen. */
const boxes = new Map();
const byClass = sel => {
    if (!boxes.has(sel)) {
        const e = new El("div");
        e.clientWidth = 560; e.offsetTop = 0;
        boxes.set(sel, e);
    }
    return boxes.get(sel);
};
const screen = (what) => {
    const wide = what === "wide";
    byClass(".plate-head").clientWidth = wide ? 560 : 330;
    byClass(".plate").offsetTop = 0;
    byClass(".readout").offsetTop = wide ? 0 : -900;
    global.window.innerHeight = wide ? 1000 : 740;
};

global.document = {
    getElementById: byId,
    createElement: t => new El(t),
    querySelectorAll: () => byId("stages").children,
    querySelector: byClass,
    title: ""
};
global.Option = function (text, value) {
    const o = new El("option"); o.textContent = text; o.value = value; return o;
};
global.window = {
    addEventListener: () => {},
    requestAnimationFrame: f => f()
};
screen("wide");

/* ---- run it ------------------------------------------------------------- */

let failures = 0;
const ok = (name, cond, detail) => {
    console.log((cond ? "  ok   " : "  FAIL ") + name +
                (detail === undefined ? "" : "  " + detail));
    if (!cond) failures++;
};

require(path.resolve(dir, "plate-data.js"));
const D = window.PLATE, P = D.probes.length, N = D.sera.length, L = D.layout;
eval(fs.readFileSync(path.resolve(dir, "viewer.js"), "utf8"));

const plate = byId("plate"), stages = byId("stages");
const drawn = () => plate._ctx.calls.filter(c => c[0] === "drawImage").length;

console.log(`\n${D.title}  (${N} sera x ${P} probes, ` +
            `${D.references.length} reference(s))\n`);

ok("the page builds", byId("title").textContent === D.title);
ok("every stage has a button", stages.children.length === 4,
   `${stages.children.length}`);
ok("the slide is drawn", drawn() > 0);

let before = drawn();
for (const b of stages.children) b.onclick();
ok("every stage redraws", drawn() === before + stages.children.length);

before = drawn();
byId("next").onclick(); byId("prev").onclick();
const scrub = byId("scrub");
scrub.value = Math.min(3, N - 1); scrub.oninput.call(scrub);
ok("serum navigation redraws", drawn() === before + 3);

/* hover a spot that really carries a probe */
stages.children[0].onclick();
const sc = plate.width / L.width;
plate.fire("mousemove", {clientX: (L.x[0] - 1) * sc + 1,
                         clientY: (L.y[0] - 1) * sc + 1});
const html = byId("readout").innerHTML;
ok("the readout names the probe", html.includes(D.probes[0]));
ok("the readout shows the arithmetic",
   ["measured", "reference", "spread", "against it", "call"]
     .every(k => html.includes(k)));
ok("the readout says who decided",
   html.includes("does not apply the threshold"));
plate.fire("mouseleave");
ok("leaving clears the readout", byId("readout").innerHTML.includes("Move over"));

/* a finger cannot hover, so a touch has to read the spot instead */
plate.fire("touchstart", {touches: [{clientX: (L.x[0] - 1) * sc + 1,
                                     clientY: (L.y[0] - 1) * sc + 1}]});
ok("a touch reads the spot under it",
   byId("readout").innerHTML.includes(D.probes[0]));
plate.fire("mouseleave");

/* the plate is drawn to the room it has, not to a constant */
const wide = plate.width;
screen("narrow");
stages.children[0].onclick();
const narrow = plate.width;
screen("wide");
stages.children[0].onclick();
ok("the plate fits the room it is given", narrow < wide && plate.width === wide,
   `${wide}px wide, ${narrow}px stacked`);

/* zoom */
plate.fire("click", {clientX: 1, clientY: 1});
ok("clicking enters a block", byId("view-label").textContent.startsWith("block"),
   byId("view-label").textContent);
byId("unzoom").onclick();
ok("leaving a block shows the slide",
   byId("view-label").textContent.startsWith("whole slide"));

/* find */
const find = byId("find");
find.value = D.probes[Math.min(5, P - 1)]; find.onchange.call(find);
ok("a probe can be found", byId("find-hint").textContent.startsWith("block"));
find.value = "definitely-not-a-probe"; find.onchange.call(find);
ok("a probe that is absent says so",
   byId("find-hint").textContent.includes("not placed"));

/* the warning that the step is not per spot */
stages.children[1].onclick();
ok("the rescaling step warns it is not per spot",
   byId("stage-warning").textContent.includes("not a rescaling"));
stages.children[0].onclick();
ok("the measured stage does not warn", byId("stage-warning").hidden === true);

/* references */
if (D.references.length > 1) {
    const sel = byId("reference");
    sel.value = 1; sel.onchange.call(sel);
    ok("the reference selector switches",
       byId("reference-hint").textContent
         .startsWith(String(D.references[1].n_controls)));
    sel.value = 0; sel.onchange.call(sel);
}

/* provenance never disappears */
ok("provenance names the layout's standing",
   /positions from|illustrative/.test(byId("provenance").innerHTML));

/* ---- the derivation the page is allowed, and the one it is not ---------- */

let flips = 0, nearest = Infinity;
for (let k = 0; k < D.references.length; k++) {
    const r = D.references[k];
    for (let s = 0; s < N; s++) {
        for (let p = 0; p < P; p++) {
            const i = s * P + p;
            let z = (D.measured[i] - r.location[p]) / r.scale[p];
            if (r.centred) z -= r.shift[s];
            const would = z > r.threshold ? 1 : 0;
            if (would !== r.calls[i]) flips++;
            const gap = Math.abs(z - r.threshold);
            if (gap < nearest) nearest = gap;
        }
    }
}
console.log("");
ok("the page's own threshold would not disagree with R here", flips === 0,
   flips ? `${flips} spots differ` : "");
console.log(`  note  closest any value comes to the threshold: ` +
            `${nearest.toExponential(2)}. The payload is rounded, so a gap ` +
            `near that\n        size is exactly why the page reads calls ` +
            `instead of computing them.`);

console.log(failures ? `\n${failures} check(s) failed\n` : "\nall checks passed\n");
process.exit(failures ? 1 : 0);
