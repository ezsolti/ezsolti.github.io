/**
 * Start here page: renders intro.md, then fills its data-table placeholders
 * from the same JSON files the Python package reads, so the page cannot
 * drift from the data.
 */
(async () => {
  const [md, cell, ev, flow, index] = await Promise.all([
    Advent.text("days/intro.md"),
    Advent.json("py/advent/cell.json"),
    Advent.json("py/advent/evaluation.json"),
    Advent.json("days/flow.json"),
    Advent.days(),
  ]);
  const root = document.getElementById("intro");
  root.innerHTML = Advent.renderMd(md);

  // The calculation chain, every step neutral (day 0: nothing done yet).
  // AdventFlow draws the nodes in flow.json order, so the i-th <g> is the
  // i-th node; a click opens the step's first day. Steps whose days are not
  // ready yet (or held back by days/release.json) keep the dashed look and no link.
  const flowEl = root.querySelector("[data-flow]");
  if (flowEl) {
    AdventFlow.draw(flowEl, flow, 0);
    flowEl.classList.add("flow-all");
    const nodes = flow.columns.flatMap(c => c.nodes);
    flowEl.querySelectorAll(".fl-node").forEach((g, i) => {
      const first = nodes[i].days[0];
      if (!first) return;
      if (!index.some(d => d.day === first && d.ready)) { g.classList.add("parked"); return; }
      g.classList.add("link");
      g.addEventListener("click", () => { location.href = Advent.href("day", first); });
    });
  }

  /** Build a <table> from a header row and body rows of HTML strings. */
  const table = (head, rows) =>
    `<table><thead><tr>${head.map(h => `<th>${h}</th>`).join("")}</tr></thead><tbody>` +
    rows.map(r => `<tr>${r.map(c => `<td>${c}</td>`).join("")}</tr>`).join("") +
    "</tbody></table>";
  const num = v => typeof v === "number" ? +v.toPrecision(6) : JSON.stringify(v);
  const code = s => `<code>${s}</code>`;

  const fill = {
    cell: () => table(["Key", "Default", "Unit", "Meaning"],
      Object.entries(cell).map(([k, v]) => [code(`cell["${k}"]`), num(v.value), v.unit, v.what])),
    global: () => table(["Key", "Value", "Meaning"], [
      [code('data["e_thermal"]'), num(ev.e_thermal) + " eV", "thermal reference energy (2200 m/s)"],
      [code('data["e_fast"]'), num(ev.e_fast / 1e6) + " MeV", "lower bound of the fast group"],
      [code('data["fast_fraction"]'), num(ev.fast_fraction), "fraction of fission neutrons born above it"],
      [code('data["watt"]'), `a = ${num(ev.watt.a / 1e6)} MeV, b = ${num(ev.watt.b * 1e6)} /MeV`, "Watt fission spectrum (Day 6)"],
      [code('data["groups"]'), `${ev.groups.length - 1} groups, ${num(ev.groups[0] / 1e6)} MeV … ${num(ev.groups.at(-1))} eV`, "group boundaries, descending (Day 4)"],
      [code('data["nuclides"]'), Object.keys(ev.nuclides).map(code).join(" "), "one entry per nuclide"],
    ]),
    nuclides: () => table(
      ["", "mass (u)", "spin", "a (10⁻¹² cm)", "resonances", "σ<sub>c</sub> 2200", "σ<sub>f</sub> 2200", "σ<sub>s</sub> 2200", "ν 2200", "σ<sub>f</sub> fast", "σ<sub>t</sub> fast"],
      Object.entries(ev.nuclides).map(([n, v]) => [
        code(n), num(v.mass), num(v.spin), num(v.ap),
        v.resonances.length ? `${v.resonances.length}, ${num(v.resonances[0][0])}–${num(v.resonances.at(-1)[0])} eV` : "—",
        num(v.thermal.capture), num(v.thermal.fission), num(v.thermal.scatter), num(v.thermal.nu),
        num(v.fast.fission), num(v.fast.total)])),
  };
  fill.groups = () => table(["g", "upper (eV)", "lower (eV)", "Δu"],
    ev.groups.slice(0, -1).map((hi, g) => [g, num(hi), num(ev.groups[g + 1]),
      (Math.log(hi / ev.groups[g + 1])).toFixed(3)]));
  for (const el of root.querySelectorAll("[data-table]")) el.innerHTML = fill[el.dataset.table]();
  const st = root.querySelector("[data-status]");
  if (st && /PROVISIONAL/.test(ev.status)) st.textContent = "Status of this data set: " + ev.status + ".";
  Advent.renderKmeter(document.getElementById("kmeter"), null);
  playground(root);
})();

/**
 * "Try it": a code box on the Start here page for exploring the package,
 * with a few examples to pick from. Python (Pyodide and numpy) loads on the
 * first Run only, so the page itself stays light. The box sits before
 * "Yesterday's results" (or at the end), or wherever intro.md puts a
 * <div data-playground></div>.
 */
function playground(root) {
  const EXAMPLES = {
    "What is in the package": `# Everything in advent.helpers, with the first line of its docstring.
import inspect
from advent import helpers

for name, f in inspect.getmembers(helpers, inspect.isfunction):
    if not name.startswith("_") and f.__module__ == helpers.__name__:
        doc = (f.__doc__ or "").strip().splitlines()
        print(f"{name}{inspect.signature(f)}")
        print("    " + (doc[0] if doc else ""))

# data and cell are ready in every code box:
print("\\nnuclides:", list(data["nuclides"]))
print("U238 keys:", list(data["nuclides"]["U238"]))
print("cell:", cell)
`,
    "Bickley function Ki3": `# Ki3(x): exponential attenuation averaged over the polar angle in a
# cylinder (helpers.ki3, used from Day 14 on). Compare it with a plain
# exponential that starts at the same value.
import numpy as np
from advent.helpers import ki3

x = np.linspace(0, 5, 201)
plot(x, {"Ki3(x)": ki3(x), "(π/4)·exp(−x)": np.pi / 4 * np.exp(-x)},
     logy=True, xlabel="x (optical length)", title="Bickley–Naylor Ki3")
print("Ki3(0) =", ki3(np.array([0.0]))[0], " π/4 =", np.pi / 4)
`,
    "Linearization of a sine": `# Adaptive linearization (the idea of NJOY's RECONR, Day 2): start from
# three points and bisect every interval until straight lines reproduce
# the function to 0.1 %. Here on a sine instead of a cross section.
import numpy as np
from advent.reference.day02 import linearize

f = lambda x: np.sin(x) + 1.5
start = np.linspace(0, 2 * np.pi, 3)
for tol in (1e-1, 1e-2, 1e-3):
    print(f"tol {tol:g}: {len(linearize(f, start, tol=tol, atol=0))} points")

grid = linearize(f, start, tol=1e-2, atol=0)
print("points at tol 1e-2:", np.round(grid, 2))
fine = np.linspace(0, 2 * np.pi, 400)
plot(fine, {"sin x + 1.5": f(fine), "linearized, tol 1e-2": (grid, f(grid))},
     title="Points crowd where the curvature is large")
`,
    "A U-238 resonance": `# U-238's cross sections around its 6.67 eV resonance, at 0 K (Day 2) and
# Doppler broadened to the fuel temperature (Day 3).
import numpy as np
from advent.helpers import resonance_grid
from advent.reference.day02 import slbw
from advent.reference.day03 import slbw_doppler

u8 = data["nuclides"]["U238"]
E = resonance_grid(u8, 5.0, 9.0)
plot(E, {"capture, 0 K": slbw(E, u8)["capture"],
         "capture, 900 K": slbw_doppler(E, u8, 900.0)["capture"]},
     logy=True, xlabel="E (eV)", ylabel="σ (b)")
`,
  };

  const sec = document.createElement("section");
  sec.className = "playground";
  sec.innerHTML = `<h2>Try it: explore the package</h2>
    <p>The same Python as in every day's code box, with <code>data</code>, <code>cell</code> and
    <code>plot</code> ready. Pick an example or write your own; nothing here is checked.</p>
    <div class="bar"><select id="pg-ex"></select>
      <button id="pg-run" class="primary" title="Ctrl+Enter">Run</button>
      <span class="status" id="pg-status">Python loads on the first run</span></div>
    <div class="editor" id="pg-editor"></div><div class="out" id="pg-out"></div>`;
  const spot = root.querySelector("[data-playground]") ||
    [...root.querySelectorAll("h2")].find(h => /^Yesterday/.test(h.textContent));
  if (spot && spot.matches("[data-playground]")) spot.replaceWith(sec);
  else if (spot) spot.before(sec);
  else root.appendChild(sec);

  const $ = id => sec.querySelector("#" + id);
  const sel = $("pg-ex");
  for (const k of Object.keys(EXAMPLES)) sel.add(new Option(k, k));
  const editor = CodeMirror($("pg-editor"), {
    value: EXAMPLES[sel.value], mode: "python", theme: "advent", lineNumbers: true,
    indentUnit: 4, viewportMargin: Infinity,
    extraKeys: { Tab: cm => cm.replaceSelection("    "),
                 "Ctrl-Enter": () => run(), "Cmd-Enter": () => run() },
  });
  sel.onchange = () => { editor.setValue(EXAMPLES[sel.value]); out.innerHTML = ""; };
  const out = $("pg-out");
  const print = (s, cls) => {
    const pre = document.createElement("pre");
    if (cls) pre.className = cls;
    pre.textContent = s;
    out.appendChild(pre);
  };
  const status = s => { $("pg-status").textContent = s; };

  let py = null;
  async function boot() {
    status("Loading Python…");
    const p = await loadPyodide({ stdout: s => print(s), stderr: s => print(s, "err") });
    status("Loading numpy…");
    await p.loadPackage(["numpy"]);
    for (const f of JSON.parse(await Advent.text("py/manifest.json"))) {
      const path = `/home/pyodide/${f}`;
      p.FS.mkdirTree(path.slice(0, path.lastIndexOf("/")));
      p.FS.writeFile(path, await Advent.text(`py/${f}`));
    }
    p.globals.set("advent_plot_js", spec => AdventPlot.draw(out, JSON.parse(spec)));
    p.runPython(`
import sys, json
sys.path.insert(0, "/home/pyodide")
from advent import figs as _figs
from advent.data import load_evaluation, default_cell

def _plot(x, curves, logx=False, logy=False, title=None, xlabel=None,
          ylabel=None, xlim=None, ylim=None):
    """Draw curves {name: y} against x; a value may be an (x, y) pair."""
    advent_plot_js(json.dumps(_figs.reader_plot(
        x, curves, logx, logy, title, xlabel, ylabel, xlim, ylim)))
`);
    return p;
  }

  async function run() {
    $("pg-run").disabled = true;
    out.innerHTML = "";
    try {
      py = py || await boot();
      status("Running…");
      py.globals.set("_code", editor.getValue());
      py.runPython(`
_ns = {"__name__": "__reader__", "data": load_evaluation(),
       "cell": default_cell(), "plot": _plot}
try:
    exec(compile(_code, "your code", "exec"), _ns)
except BaseException:
    import traceback as _tb
    _e = _tb.format_exc()
    _i = _e.find('File "your code"')
    print("Traceback, your code:\\n  " + _e[_i:] if _i >= 0 else _e, file=sys.stderr)
`);
      status("Done");
    } catch (e) {
      print(String(e.message || e), "err");
      status("Error");
    } finally {
      $("pg-run").disabled = false;
    }
  }
  $("pg-run").onclick = run;
}
