/**
 * Shared by the index and the day pages: day list and the k-meter history.
 * Progress lives in localStorage only; every access is guarded because
 * storage can be unavailable (private windows, blocked site data).
 */
const Advent = (() => {
  const KEY = "lattice-advent.v1";

  /** Read the stored progress object {k: {day: {k, note}}, code: {day: str}}. */
  function load() {
    try {
      return JSON.parse(localStorage.getItem(KEY)) || { k: {}, code: {} };
    } catch (e) {
      return { k: {}, code: {} };
    }
  }

  /** Write the progress object; silently ignore storage failures. */
  function save(state) {
    try { localStorage.setItem(KEY, JSON.stringify(state)); } catch (e) { /* no storage */ }
  }

  /**
   * Text of a site file (path relative to the site root). Over http(s) it is
   * always fetched past the browser cache, so a new build shows up on a
   * plain reload. Opened as file:// (where fetch is blocked) it comes from
   * assets/bundle.js, which tools/build.py writes with every site file.
   */
  async function text(path) {
    const bundled = window.ADVENT_FILES;
    if (location.protocol === "file:" || window.ADVENT_SINGLE) {
      if (bundled && path in bundled) return bundled[path];
      throw new Error(`${path}: not in assets/bundle.js (run tools/build.py)`);
    }
    const r = await fetch(path, { cache: "no-store" });
    if (!r.ok) throw new Error(`${path}: HTTP ${r.status}`);
    return r.text();
  }

  // The site ships as separate pages (index.html, intro.html,
  // references.html, day.html?d=N) or as one file built by tools/build.py,
  // where the pages are #, #intro, #references and #day=N. These helpers hide the difference.
  const SINGLE = !!window.ADVENT_SINGLE;

  /** Link to a page: "index", "intro", "references" or "day" (with its number). */
  function href(page, day) {
    if (SINGLE) return page === "index" ? "#" : page === "day" ? `#day=${day}` : `#${page}`;
    return page === "day" ? `day.html?d=${day}` : `${page}.html`;
  }

  /** The day number of the current day page (1 if none is given). */
  function dayParam() {
    const raw = SINGLE ? (location.hash.match(/day=(\d+)/) || [])[1]
                       : new URLSearchParams(location.search).get("d");
    return Math.max(1, parseInt(raw || "1", 10));
  }

  /** Rewrite page links (index.html, intro.html, day.html?d=N) in an HTML
   * string for the single-file build; unchanged otherwise. */
  function fixLinks(html) {
    if (!SINGLE) return html;
    return html.replace(/href="(index|intro|references)\.html"/g, (_, p) => `href="${href(p)}"`)
               .replace(/href="day\.html\?d=(\d+)"/g, (_, d) => `href="${href("day", d)}"`);
  }

  /** Parsed JSON of a site file, via text(). */
  async function json(path) { return JSON.parse(await text(path)); }

  /**
   * An outside answer for our cell, or null while it has not been computed:
   * "openmc" (py/advent/reference_openmc.json, tools/openmc_reference.py,
   * continuous-energy Monte Carlo of the square cell) or "openmc_ws" (the
   * same on the Wigner-Seitz cylinder, --wigner-seitz).
   */
  const refPromises = {};
  function reference(code = "openmc") {
    refPromises[code] = refPromises[code] ||
      json(`py/advent/reference_${code}.json`).catch(() => null);
    return refPromises[code];
  }

  /** The day that compares with OpenMC; only its page shows the reference. */
  const OPENMC_DAY = 24;

  /** k-inf of a reference file (a number or {value, std}). */
  function refK(ref) { return typeof ref.k_inf === "number" ? ref.k_inf : ref.k_inf.value; }

  /** The calendar's last day; later numbers (the bonus) are outside it. */
  const LAST_DAY = 24;

  /** The release switch (days/release.json): calendar days after
   * `open_through` are not published yet. */
  let releasePromise = null;
  function release() {
    releasePromise = releasePromise ||
      json("days/release.json").catch(() => ({ open_through: LAST_DAY }));
    return releasePromise;
  }

  /** True when calendar day `day` is held back by the release switch (or
   * not written yet): its page shows days/later.md instead. */
  async function later(day) {
    if (day > LAST_DAY) return false;
    const [list, rel] = await Promise.all([json("days/index.json"), release()]);
    const d = list.find(x => x.day === day);
    return !d || !d.ready || day > rel.open_through;
  }

  /** Fetch the list of days (title, ready flag). Calendar days held back by
   * the release switch come back with ready: false and later: true. */
  async function days() {
    const [list, rel] = await Promise.all([json("days/index.json"), release()]);
    return list.map(d => d.ready && d.day <= LAST_DAY && d.day > rel.open_through
      ? { ...d, ready: false, later: true } : d);
  }

  /**
   * The k-meter sits folded in the green band: a "View k-meter" button rolls
   * it out under the band, "Hide k-meter" rolls it back. Folded on every
   * page load.
   */
  function setupKmeter() {
    const head = document.querySelector("header.top");
    const km = head && head.querySelector(".kmeter");
    if (!km || head.querySelector(".ktoggle")) return;
    const btn = document.createElement("button");
    btn.type = "button";
    btn.className = "ktoggle";
    btn.setAttribute("aria-controls", km.id || "kmeter");
    const set = open => {
      head.classList.toggle("kopen", open);
      btn.textContent = open ? "Hide k-meter" : "View k-meter";
      btn.setAttribute("aria-expanded", String(open));
      km.setAttribute("aria-hidden", String(!open));
    };
    btn.onclick = () => set(!head.classList.contains("kopen"));
    km.before(btn);
    set(false);
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", setupKmeter);
  else setupKmeter();

  /**
   * Render the k-meter history into `el`: one chip per passed day, the
   * current day highlighted, with the change in pcm from the previous chip.
   */
  async function renderKmeter(el, current) {
    const st = load();
    // The OpenMC answer is Day 24's subject: before that the reader sees
    // only their own k, so the outside answers show on the Day 24 page only.
    const showRef = current === OPENMC_DAY;
    const ref = showRef ? await reference() : null;
    const entries = Object.keys(st.k).map(Number).sort((a, b) => a - b);
    if (!entries.length && !ref) { el.textContent = "k∞ —"; return; }
    let prev = null;
    el.innerHTML = "";
    for (const d of entries) {
      const k = st.k[d].k;
      const chip = document.createElement("span");
      chip.className = "chip" + (d === current ? " now" : "");
      const dk = prev === null ? "" : ` (${fmtPcm((1 / prev - 1 / k) * 1e5)})`;
      // From Day 18 on the same method also runs on ENDF/B-VIII.0 data.
      const e = st.k[d].endf;
      chip.innerHTML = `D${d} <b>${k.toFixed(5)}</b>${dk}` +
        (e ? ` <small class="muted">ENDF ${e.toFixed(5)}</small>` : "");
      chip.title = (st.k[d].note || "") +
        (ref ? `\nvs OpenMC: ${fmtPcm((1 / refK(ref) - 1 / k) * 1e5)}` : "") +
        (e ? `\nsame method on ENDF/B-VIII.0: ${e.toFixed(5)}` +
             (ref ? ` (${fmtPcm((1 / refK(ref) - 1 / e) * 1e5)} vs OpenMC)` : "") : "");
      el.appendChild(chip);
      prev = k;
    }
    if (ref) {
      const chip = document.createElement("span");
      chip.className = "chip ref";
      chip.innerHTML = `OpenMC <b>${ref.k_inf.value.toFixed(5)}</b>`;
      chip.title = `Continuous-energy reference, same cell (${ref.thermal_scattering}, ` +
        `${ref.geometry}), ±${(ref.k_inf.std * 1e5).toFixed(0)} pcm`;
      el.appendChild(chip);
    }
    const ws = showRef ? await reference("openmc_ws") : null;
    if (ws) {
      // The same Monte Carlo on the Wigner-Seitz cylinder (white boundary):
      // the cell every day uses, so ref - ws is the cost of that cylinder.
      const chip = document.createElement("span");
      chip.className = "chip ref";
      chip.innerHTML = `OpenMC WS <b>${refK(ws).toFixed(5)}</b>`;
      chip.title = `Continuous-energy Monte Carlo of the Wigner–Seitz cylinder (white boundary), ` +
        `the cell the days use` + (ws.k_inf.std ? `, ±${(ws.k_inf.std * 1e5).toFixed(0)} pcm` : "") +
        (ref ? `; ${fmtPcm((1 / refK(ref) - 1 / refK(ws)) * 1e5)} from the square cell` : "");
      el.appendChild(chip);
    }
  }

  /** Reactivity difference in pcm with an explicit sign. */
  function fmtPcm(x) {
    return (x >= 0 ? "+" : "−") + Math.abs(x).toFixed(0) + " pcm";
  }

  /**
   * Markdown with TeX: math is cut out before marked sees it (marked would
   * eat backslashes and underscores), rendered with KaTeX, and put back.
   * Needs the marked and katex globals.
   */
  function renderMd(src) {
    const math = [];
    const keep = (tex, display) => {
      math.push(katex.renderToString(tex, { displayMode: display, throwOnError: false }));
      return `@@MATH${math.length - 1}@@`;
    };
    src = src.replace(/\$\$([\s\S]+?)\$\$/g, (_, t) => keep(t, true))
             .replace(/\$([^$\n]+?)\$/g, (_, t) => keep(t, false));
    return fixLinks(marked.parse(src).replace(/@@MATH(\d+)@@/g, (_, i) => math[+i]));
  }

  return { load, save, text, json, days, later, release, LAST_DAY, reference, refK, OPENMC_DAY, fmtPcm, renderKmeter, renderMd, href, dayParam, fixLinks };
})();
