/**
 * Day page: loads the task, theory and starter code, boots Pyodide, runs the
 * reader's code and the day's checks, and records the k-meter value.
 */
(async () => {
  const PY_ROOT = "/home/pyodide";
  const day = Advent.dayParam();
  const dir = `days/${String(day).padStart(2, "0")}`;
  const $ = id => document.getElementById(id);
  const out = $("out");

  const text = Advent.text;

  const renderMd = Advent.renderMd;

  function setStatus(s) { $("status").textContent = s; }

  // Output pane: check results, then whatever the reader's own code prints
  // or plots, then the day's figures.
  const resPane = document.createElement("div");
  const figPane = document.createElement("div");
  figPane.className = "figs";
  const logPane = document.createElement("div");
  logPane.className = "log";
  out.append(resPane, logPane, figPane);
  function clearOut() { resPane.innerHTML = figPane.innerHTML = logPane.innerHTML = ""; }
  function print(s, cls) {
    const pre = document.createElement("pre");
    if (cls) pre.className = cls;
    pre.textContent = s;
    logPane.appendChild(pre);
  }

  // ---- page content --------------------------------------------------
  // A calendar day that is not released yet (days/release.json) shows only
  // the "to be uploaded later" page, days/later.md, with {day} filled in.
  if (await Advent.later(day)) {
    document.title = `Day ${day}: to be uploaded later`;
    $("title").textContent = `Day ${day}`;
    document.querySelector("main.day").classList.add("nocode", "later");
    document.querySelector(".right").hidden = true;
    document.querySelector(".scope").hidden = true;
    document.querySelector(".tabs").style.display = "none";
    const md = await text("days/later.md");
    $("task").innerHTML = renderMd(md.replace(/\{day\}/g, day));
    Advent.renderKmeter($("kmeter"), null);
    return;
  }
  const meta = JSON.parse(await text(`${dir}/meta.json`));
  // A bonus day carries a label ("Bonus") in place of "Day N": its number
  // only orders it after the calendar's days.
  const name = meta.label || `Day ${day}`;
  document.title = `${name}: ${meta.title}`;
  $("title").textContent = `${name} · ${meta.title}`;
  // A no-code day (meta "nocode", e.g. Day 24) has only text: no starter,
  // solution, checks or Python.
  const [task, theory, starter, solution] = await Promise.all(
    [`${dir}/task.md`, `${dir}/theory.md`,
     ...(meta.nocode ? [] : [`${dir}/starter.py`, `${dir}/solution.py`])].map(text));
  $("task").innerHTML = renderMd(task);
  $("theory").innerHTML = renderMd(theory);
  // The day's entry of the References page ("## Day N ..." up to the next
  // "## "), under the theory, so the formulae can be checked at the source.
  text("days/references.md").then(refs => {
    const m = refs.match(new RegExp(`^## ${name}\\b[^\\n]*\\n([\\s\\S]*?)(?=^## |(?![\\s\\S]))`, "m"));
    if (!m) return;
    const sec = document.createElement("section");
    sec.className = "sources";
    sec.innerHTML = `<h2>Where to check the formulae</h2>` + renderMd(m[1]) +
      `<p><a href="${Advent.href("references")}">All references</a></p>`;
    for (const a of sec.querySelectorAll("a[href^='http']")) { a.target = "_blank"; a.rel = "noopener"; }
    $("theory").appendChild(sec);
  }).catch(() => {});
  const PANES = ["task", "theory", "recap"];
  for (const pane of PANES) {
    $(`tab-${pane}`).onclick = () => {
      for (const p of PANES) {
        $(p).hidden = p !== pane;
        $(`tab-${p}`).classList.toggle("on", p === pane);
      }
    };
  }
  renderRecap();

  /**
   * Recap tab: the calculation chain with today's step marked, then each
   * ready day's recap.md up to this one, newest first, so the reader sees
   * where they are and what functions, data and numbers they have.
   */
  async function renderRecap() {
    const days = (await Advent.days()).filter(d => d.ready && d.day <= day).reverse();
    const parts = await Promise.all(days.map(d =>
      text(`days/${String(d.day).padStart(2, "0")}/recap.md`).catch(() => "")));
    const flow = await Advent.json("days/flow.json");
    $("recap").innerHTML = `<div id="flow"></div>` + days.map((d, i) =>
      `<section class="${d.day === day ? "now" : ""}"><h3>${d.label || "Day " + d.day} · ${d.title}</h3>` +
      renderMd(parts[i]) + "</section>").join("");
    AdventFlow.draw($("flow"), flow, day);
  }
  Advent.renderKmeter($("kmeter"), day);
  if (!theory.trim()) $("tab-theory").hidden = true;
  if (meta.nocode) {
    document.querySelector("main.day").classList.add("nocode");
    document.querySelector(".right").hidden = true;
    document.querySelector(".scope").hidden = true;
    return;
  }

  const state = Advent.load();
  const editor = CodeMirror($("editor"), {
    value: state.code[day] || starter, mode: "python", theme: "advent",
    lineNumbers: true, indentUnit: 4,
    // The editor grows with its code; the right column scrolls instead.
    viewportMargin: Infinity,
    extraKeys: { Tab: cm => cm.replaceSelection("    "),
                 "Ctrl-Enter": () => run(), "Cmd-Enter": () => run() },
  });
  editor.on("change", () => {
    const st = Advent.load();
    st.code[day] = editor.getValue();
    Advent.save(st);
  });
  $("reset").onclick = () => {
    editor.setValue(starter);
    clearOut();
  };

  // Solution toggles between the reference solution and the reader's own
  // code, which is stashed (also in storage) before it is replaced.
  let showingSolution = false;
  $("solution").onclick = () => {
    const st = Advent.load();
    st.mine = st.mine || {};
    if (!showingSolution) {
      st.mine[day] = editor.getValue();
      Advent.save(st);
      editor.setValue(solution);
      $("solution").textContent = "My code";
    } else {
      editor.setValue(st.mine[day] ?? starter);
      $("solution").textContent = "Solution";
    }
    showingSolution = !showingSolution;
    clearOut();
  };

  // ---- Python ----------------------------------------------------------
  let py;
  try {
    py = await loadPyodide({ stdout: s => print(s), stderr: s => print(s, "err") });
    if (meta.packages !== undefined ? meta.packages.length : day > 1) {
      setStatus("Loading numpy…");
      await py.loadPackage(meta.packages || ["numpy"]);
    }
    const files = JSON.parse(await text("py/manifest.json"));
    for (const f of files) {
      const path = `${PY_ROOT}/${f}`;
      py.FS.mkdirTree(path.slice(0, path.lastIndexOf("/")));
      py.FS.writeFile(path, await text(`py/${f}`));
    }
    py.globals.set("advent_plot_js", (spec) => {
      AdventPlot.draw(logPane, JSON.parse(spec));
    });
    py.runPython(`
import sys, json
sys.path.insert(0, "${PY_ROOT}")
from advent import figs as _figs

def _plot(x, curves, logx=False, logy=False, title=None, xlabel=None,
          ylabel=None, xlim=None, ylim=None):
    """Draw curves {name: y} against x below your code's output; a value
    may also be an (x, y) pair, group data (one y fewer than x) is drawn
    as steps, string labels as bars and a matrix as a heatmap."""
    advent_plot_js(json.dumps(_figs.reader_plot(
        x, curves, logx, logy, title, xlabel, ylabel, xlim, ylim)))
`);
  } catch (e) {
    setStatus("Python failed to load");
    print(String(e), "err");
    return;
  }
  setStatus("Ready");
  $("run").disabled = false;
  $("run").onclick = () => run();

  /**
   * Execute the editor content in a fresh namespace (with `data`, `cell` and
   * `plot` predefined), then run the day's checks, the k-meter and the day's
   * figures. An error in the reader's code is shown but does not stop the
   * checks: functions defined before the error are still checked, which
   * keeps trial-and-error runs informative.
   */
  async function run() {
    clearOut();
    $("run").disabled = true;
    setStatus("Running…");
    let failed = false;
    try {
      py.globals.set("_code", editor.getValue());
      py.runPython(`
from advent.data import load_evaluation, default_cell
_ns = {"__name__": "__reader__", "data": load_evaluation(),
       "cell": default_cell(), "plot": _plot}
_err = None
try:
    exec(compile(_code, "your code", "exec"), _ns)
except BaseException:
    import traceback as _tb
    _e = _tb.format_exc()
    # Keep only the frames in the reader's code.
    _i = _e.find('File "your code"')
    _err = "Traceback, your code:\\n  " + _e[_i:] if _i >= 0 else _e
`);
      const err = py.globals.get("_err");
      if (err) { print(err, "err"); failed = true; }
      setStatus("Checking…");
      await new Promise(r => setTimeout(r, 0));  // let the status paint
      await runChecks();
      setStatus(failed ? "Error in your code" : "Done");
      revealOutput();
    } catch (e) {
      print(String(e.message || e), "err");
      setStatus("Error");
    } finally {
      $("run").disabled = false;
    }
  }

  /**
   * Bring the results into view after a run, as a notebook shows a cell's
   * output under it: scroll the right column so the output starts just
   * below the button bar, unless it already starts on screen.
   */
  function revealOutput() {
    const pane = document.querySelector(".right");
    const out = $("out");
    const top = out.getBoundingClientRect().top - pane.getBoundingClientRect().top;
    const bar = document.querySelector(".bar").offsetHeight;
    // Scroll only this column (scrollIntoView would also move the page).
    if (top > pane.clientHeight * 0.6) {
      pane.scrollTo({ top: pane.scrollTop + top - bar, behavior: "smooth" });
    }
  }

  /**
   * The day's figures, drawn from the reader's functions by figures() in the
   * day's checks module, with that function's source one click away so the
   * plotting is not hidden. Drawn whenever the functions run, also while
   * checks still fail (then labelled as such).
   */
  function showFigures(res) {
    if (!res.checked) return;
    const head = document.createElement("p");
    head.className = "fighead";
    if (!res.figures.length) {
      head.textContent = "The day's figures appear here once your functions run.";
      figPane.appendChild(head);
      return;
    }
    head.textContent = res.pass
      ? "The day's figures, drawn from your functions:"
      : "The day's figures from your functions as they are now (checks still fail):";
    figPane.appendChild(head);
    for (const f of res.figures) {
      AdventPlot.draw(figPane, f);
      // What is plotted, in words, and the few lines that compute it.
      if (f.about) {
        const p = document.createElement("div");
        p.className = "figabout md";
        p.innerHTML = renderMd(f.about);
        figPane.appendChild(p);
      }
      if (f.recipe) {
        const det = document.createElement("details");
        det.className = "figsrc";
        const sum = document.createElement("summary");
        sum.textContent = "Draw it yourself (paste into Try it)";
        const pre = document.createElement("pre");
        pre.textContent = f.recipe;
        det.append(sum, pre);
        figPane.appendChild(det);
      }
    }
  }

  /**
   * Under the k box: the outside answers for this cell (OpenMC on the square
   * cell and OpenMC on the Wigner-Seitz cylinder, each when its file is
   * there) with the difference in pcm, then factor by
   * factor in %. The files use the 0.625 eV-cut convention, where every
   * fission above the cut is in ε and every absorption above it is in p;
   * the days use the textbook split (ε from fast U-238 fission, p from
   * U-238 resonances). So ε and p alone differ by ~20 % by definition, and
   * the product ε·p is the number to compare, together with f and η.
   */
  async function compareWithReference(box, k) {
    const ref = await Advent.reference();
    const ws = await Advent.reference("openmc_ws");
    if (!ref && !ws) return;
    const pct = (a, b) => `${a >= b ? "+" : "−"}${(Math.abs(a / b - 1) * 100).toFixed(1)} %`;
    const row = (name, r, k) => {
      const f = k.factors;
      const q = r.four_factors;
      const std = r.k_inf.std ? ` ± ${(r.k_inf.std * 1e5).toFixed(0)} pcm` : "";
      return `<br>${name}: k∞ ${Advent.refK(r).toFixed(5)}${std}, yours ` +
        `<b>${Advent.fmtPcm((1 / Advent.refK(r) - 1 / k.k) * 1e5)}</b> · ` +
        `ε·p ${pct(f.epsilon * f.p, q.epsilon * q.p)} · f ${pct(f.f, q.f)} · η ${pct(f.eta, q.eta)}` +
        ` <span class="muted">(ε ${pct(f.epsilon, q.epsilon)}, p ${pct(f.p, q.p)})</span>`;
    };
    const rates = k.convention === "rates";
    const block = (kk) =>
      (ref ? row(`OpenMC (${ref.thermal_scattering})`, ref, kk) : "") +
      (ws ? row("OpenMC, Wigner–Seitz cell", ws, kk) : "");
    const line = document.createElement("small");
    line.className = "vsref";
    line.innerHTML = block(k) +
      (k.endf ? `<br><i>ENDF/B-VIII.0 track:</i>` + block(k.endf) : "") +
      (rates
        ? `<br><span class="muted">Factors from reaction rates with the 0.625 eV cut, as the references count them: ` +
          `ε, p, f and η compare one to one.</span>`
        : `<br><span class="muted">Compare ε·p, not ε and p: the references put every fission ` +
          `above 0.625 eV (also U-235's) into ε and every absorption above it into p; ` +
          `the four-factor formulas count only U-238 there. See "Checking against a real code" in the intro.</span>`);
    box.appendChild(line);
  }

  /** Run the day's checks on the reader's namespace and show the results. */
  async function runChecks() {
    const res = JSON.parse(py.runPython(`
import importlib, json, math
_chk = importlib.import_module("${meta.check}")
_res = _chk.run(_ns)
_k = None
_pass = all(r["ok"] for r in _res)
if _pass:
    _k = _chk.kmeter(_ns)
    if _k is not None:
        _e = _k.get("endf")
        _k = {"k": float(_k["k"]), "note": _k["note"],
              "convention": _k.get("convention", "textbook"),
              "factors": {a: float(b) for a, b in _k["factors"].items()},
              # From Day 18 on: the same method on ENDF/B-VIII.0 data.
              "endf": None if _e is None else {
                  "k": float(_e["k"]), "note": _e["note"],
                  "factors": {a: float(b) for a, b in _e["factors"].items()}}}
_f, _has_figs = [], hasattr(_chk, "figures")
if _has_figs:
    try:
        _f = _chk.figures(_ns)
    except Exception:
        _f = []   # some function is unfinished; the checks say which
def _clean(v):
    # NaN/inf (e.g. from unfinished code) are not valid JSON: send null.
    if isinstance(v, float):
        return v if math.isfinite(v) else None
    if isinstance(v, dict):
        return {a: _clean(b) for a, b in v.items()}
    if isinstance(v, (list, tuple)):
        return [_clean(b) for b in v]
    return v
json.dumps(_clean({"checks": _res, "k": _k, "pass": _pass, "figures": _f,
                   "checked": _has_figs, "module": _chk.__name__}))
`));
    const ul = document.createElement("ul");
    ul.className = "checks";
    for (const c of res.checks) {
      const li = document.createElement("li");
      li.className = c.ok ? "ok" : "bad";
      li.textContent = c.name;
      if (!c.ok) {
        const d = document.createElement("span");
        d.className = "detail";
        d.textContent = c.detail;
        li.appendChild(d);
      }
      ul.appendChild(li);
    }
    resPane.appendChild(ul);
    if (res.pass) {
      const st = Advent.load();
      st.passed = st.passed || {};
      st.passed[day] = true;
      Advent.save(st);
    }
    showFigures(res);
    if (res.pass && !res.k) {
      const box = document.createElement("div");
      box.className = "result";
      box.textContent = "All checks pass. No new ingredient for k∞ today.";
      ul.after(box);
    }
    if (res.k) {
      const f = res.k.factors;
      const box = document.createElement("div");
      box.className = "result";
      const fac = (q) => `ε ${q.epsilon.toFixed(4)} · p ${q.p.toFixed(4)} (ε·p ${(q.epsilon * q.p).toFixed(4)}) · f ${q.f.toFixed(4)} · η ${q.eta.toFixed(4)}`;
      const e = res.k.endf;
      box.innerHTML = `All checks pass. <b>k∞ = ${res.k.k.toFixed(5)}</b> with your data
        <br><small>${fac(f)} — ${res.k.note}</small>` +
        (e ? `<br>Same method, ENDF/B-VIII.0 data: <b>k∞ = ${e.k.toFixed(5)}</b>
        <br><small>${fac(e.factors)} — ${e.note}</small>` : "");
      ul.after(box);
      // OpenMC is Day 24's subject; earlier days show only the reader's k.
      if (day === Advent.OPENMC_DAY) compareWithReference(box, res.k);
      const st = Advent.load();
      st.k[day] = { k: res.k.k, note: res.k.note, endf: e ? e.k : null };
      Advent.save(st);
      Advent.renderKmeter($("kmeter"), day);
    }
  }
})();
