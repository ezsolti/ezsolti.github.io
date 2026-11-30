/**
 * Canvas figures for the day pages.
 *
 * A figure spec (built in Python by advent.figs, or by the reader's plot()):
 *   {title, xlabel, ylabel, logx, logy, xlim: [a, b] | null, ylim,
 *    series: [{name, style, x, y, labels?}]}
 * Styles: "line" (x, y same length), "step" (group data: x = boundaries,
 * len(x) = len(y) + 1), "dots", "bars" (categorical: labels[], y),
 * "heatmap" (z: rows of values or null, row 0 on top; decades, mark, unit).
 */
const AdventPlot = (() => {
  const COLORS = ["#c0392b", "#1f6fb3", "#1f7a4d", "#b07a00", "#6b3fa0", "#5f6b75"];

  /** Tick values: decades on log axes (thinned), 1-2-5 steps on linear ones. */
  function ticks(lo, hi, log) {
    const out = [];
    if (log) {
      const n = Math.floor(hi) - Math.ceil(lo) + 1;
      const step = Math.max(1, Math.ceil(n / 8));
      for (let e = Math.ceil(lo); e <= Math.floor(hi); e += step) out.push(e);
      return out;
    }
    const raw = (hi - lo) / 5 || 1;
    const mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const step = [1, 2, 5, 10].map(m => m * mag).find(s => s >= raw);
    for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-12 * Math.abs(hi); v += step) out.push(v);
    return out;
  }

  /** Tick label: 10^e on log axes, compact number otherwise. */
  function label(v, log) {
    if (log) {
      const sup = "⁰¹²³⁴⁵⁶⁷⁸⁹";
      const s = String(Math.abs(v)).split("").map(c => sup[+c]).join("");
      return v === 0 ? "1" : v === 1 ? "10" : `10${v < 0 ? "⁻" : ""}${s}`;
    }
    if (Math.abs(v) < 1e-12) return "0";
    return Math.abs(v) >= 1e4 || Math.abs(v) < 1e-2 ? v.toExponential(0) : String(+v.toPrecision(3));
  }

  /** Points of a series in data space, as [x, y] pairs (steps expanded). */
  function points(s) {
    if (s.style === "step") {
      const p = [];
      s.y.forEach((y, i) => { p.push([s.x[i], y], [s.x[i + 1], y]); });
      return p;
    }
    return s.x.map((x, i) => [x, s.y[i]]);
  }

  /**
   * Draw one figure into a new block appended to `parent`.
   * @param {HTMLElement} parent
   * @param {Object} spec  see the file comment
   */
  function draw(parent, spec) {
    const box = document.createElement("figure");
    box.className = "fig";
    if (spec.title) {
      const cap = document.createElement("figcaption");
      cap.textContent = spec.title;
      box.appendChild(cap);
    }
    const cv = document.createElement("canvas");
    cv.className = "plot";
    box.appendChild(cv);
    parent.appendChild(box);

    const isHeat = spec.series.length && spec.series[0].style === "heatmap";
    // A matrix wants square cells: make the canvas about as tall as wide.
    if (isHeat) cv.style.height = Math.round(Math.min(cv.clientWidth * 0.85, 440)) + "px";
    const dpr = window.devicePixelRatio || 1;
    const W = cv.clientWidth, H = cv.clientHeight;
    cv.width = W * dpr; cv.height = H * dpr;
    const g = cv.getContext("2d");
    g.scale(dpr, dpr);
    const css = getComputedStyle(document.documentElement);
    const ink = css.getPropertyValue("--muted").trim() || "#666";
    const grid = css.getPropertyValue("--line").trim() || "#ddd";
    const pad = { l: 58, r: 12, t: 10, b: spec.xlabel ? 40 : 26 };
    g.font = "11px system-ui, sans-serif";

    if (spec.series.length && spec.series[0].style === "bars") return bars(g, spec, W, H, pad, ink, grid);
    if (isHeat) return heatmap(cv, g, spec, W, H, css, ink, grid);

    const tx = v => v == null ? NaN : spec.logx ? (v > 0 ? Math.log10(v) : NaN) : v;
    const ty = v => v == null ? NaN : spec.logy ? (v > 0 ? Math.log10(v) : NaN) : v;
    let [xlo, xhi] = spec.xlim ? spec.xlim.map(tx) : [Infinity, -Infinity];
    let [ylo, yhi] = spec.ylim ? spec.ylim.map(ty) : [Infinity, -Infinity];
    const pts = spec.series.map(s => points(s).map(([x, y]) => [tx(x), ty(y)]));
    for (const p of pts) for (const [x, y] of p) {
      if (!isFinite(x) || !isFinite(y)) continue;
      if (!spec.xlim) { xlo = Math.min(xlo, x); xhi = Math.max(xhi, x); }
      if (!spec.ylim && (!spec.xlim || (x >= xlo && x <= xhi))) { ylo = Math.min(ylo, y); yhi = Math.max(yhi, y); }
    }
    if (!isFinite(xlo)) { xlo = 0; xhi = 1; }
    if (!isFinite(ylo)) { ylo = 0; yhi = 1; }
    if (yhi === ylo) { yhi += 1; ylo -= 1; }
    if (!spec.ylim) { const m = 0.04 * (yhi - ylo); yhi += m; if (!spec.logy && ylo !== 0) ylo -= m; }
    const X = v => pad.l + (v - xlo) / (xhi - xlo) * (W - pad.l - pad.r);
    const Y = v => H - pad.b - (v - ylo) / (yhi - ylo) * (H - pad.t - pad.b);

    g.strokeStyle = grid; g.fillStyle = ink; g.lineWidth = 1;
    for (const t of ticks(xlo, xhi, spec.logx)) {
      g.beginPath(); g.moveTo(X(t), pad.t); g.lineTo(X(t), H - pad.b); g.stroke();
      g.textAlign = "center"; g.fillText(label(t, spec.logx), X(t), H - pad.b + 14);
    }
    for (const t of ticks(ylo, yhi, spec.logy)) {
      g.beginPath(); g.moveTo(pad.l, Y(t)); g.lineTo(W - pad.r, Y(t)); g.stroke();
      g.textAlign = "right"; g.fillText(label(t, spec.logy), pad.l - 6, Y(t) + 4);
    }
    if (spec.xlabel) { g.textAlign = "center"; g.fillText(spec.xlabel, (pad.l + W - pad.r) / 2, H - 6); }
    if (spec.ylabel) {
      g.save(); g.translate(12, (pad.t + H - pad.b) / 2); g.rotate(-Math.PI / 2);
      g.textAlign = "center"; g.fillText(spec.ylabel, 0, 0); g.restore();
    }

    g.save();
    g.beginPath(); g.rect(pad.l, pad.t, W - pad.l - pad.r, H - pad.t - pad.b); g.clip();
    spec.series.forEach((s, i) => {
      const c = COLORS[i % COLORS.length];
      g.strokeStyle = c; g.fillStyle = c; g.lineWidth = s.style === "step" ? 1.8 : 1.4;
      g.setLineDash(s.dash ? [5, 4] : []);
      if (s.style === "dots") {
        for (const [x, y] of pts[i]) if (isFinite(x) && isFinite(y)) {
          g.beginPath(); g.arc(X(x), Y(y), 2.5, 0, 2 * Math.PI); g.fill();
        }
        return;
      }
      g.beginPath();
      let pen = false;
      for (const [x, y] of pts[i]) {
        if (!isFinite(x) || !isFinite(y)) { pen = false; continue; }
        pen ? g.lineTo(X(x), Y(y)) : g.moveTo(X(x), Y(y));
        pen = true;
      }
      g.stroke();
    });
    g.restore();
    g.setLineDash([]);
    legend(g, spec.series, W, pad);
  }

  /**
   * Legend in the top-right corner, one line per named series, on a
   * translucent box in the page colour so curves behind it stay readable.
   */
  function legend(g, series, W, pad) {
    const named = series.map((s, i) => [s, i]).filter(([s]) => s.name);
    if (!named.length) return;
    const textW = Math.max(...named.map(([s]) => g.measureText(s.name).width));
    const bg = getComputedStyle(document.body).backgroundColor || "#fff";
    const ink = g.fillStyle;
    g.save();
    g.globalAlpha = 0.85;
    g.fillStyle = bg;
    g.fillRect(W - pad.r - textW - 20, pad.t + 1, textW + 22, 14 * named.length + 6);
    g.restore();
    g.fillStyle = ink;
    named.forEach(([s, i], k) => {
      const y = pad.t + 12 + 14 * k;
      g.fillStyle = COLORS[i % COLORS.length];
      g.fillRect(W - pad.r - 10, y - 7, 8, 8);
      g.textAlign = "right";
      g.fillText(s.name, W - pad.r - 14, y);
    });
  }

  /** Categorical bar chart: one series, labels under the bars, values on top. */
  function bars(g, spec, W, H, pad, ink, grid) {
    const s = spec.series[0];
    const n = s.y.length;
    const top = spec.ylim ? spec.ylim[1] : Math.max(...s.y) * 1.15;
    const lo = spec.ylim ? spec.ylim[0] : 0;
    const bw = (W - pad.l - pad.r) / n;
    const Y = v => H - pad.b - (v - lo) / (top - lo) * (H - pad.t - pad.b);
    g.strokeStyle = grid;
    for (const t of ticks(lo, top, false)) {
      g.beginPath(); g.moveTo(pad.l, Y(t)); g.lineTo(W - pad.r, Y(t)); g.stroke();
      g.fillStyle = ink; g.textAlign = "right"; g.fillText(label(t, false), pad.l - 6, Y(t) + 4);
    }
    s.y.forEach((v, i) => {
      const x = pad.l + i * bw + bw * 0.2;
      g.fillStyle = COLORS[i % COLORS.length];
      g.fillRect(x, Y(v), bw * 0.6, Y(lo) - Y(v));
      g.fillStyle = ink; g.textAlign = "center";
      g.fillText(s.labels[i], x + bw * 0.3, H - pad.b + 14);
      g.fillText(+v.toPrecision(4), x + bw * 0.3, Y(v) - 4);
    });
    if (spec.ylabel) {
      g.save(); g.translate(12, (pad.t + H - pad.b) / 2); g.rotate(-Math.PI / 2);
      g.textAlign = "center"; g.fillText(spec.ylabel, 0, 0); g.restore();
    }
  }

  /** "#rrggbb" / "#rgb" / "rgb(r, g, b)" to [r, g, b]; null if unknown. */
  function rgb(c) {
    c = c.trim();
    let m = c.match(/^#([0-9a-f]{3})$/i);
    if (m) return m[1].split("").map(h => parseInt(h + h, 16));
    m = c.match(/^#([0-9a-f]{6})$/i);
    if (m) return [0, 2, 4].map(i => parseInt(m[1].slice(i, i + 2), 16));
    m = c.match(/rgba?\(([^)]+)\)/);
    if (m) return m[1].split(",").slice(0, 3).map(Number);
    return null;
  }

  /**
   * Matrix heatmap (one series): row 0 at the top, columns left to right,
   * square cells. Shade runs from the panel colour (smallest value shown) to
   * the ink colour (largest) on log10 over `decades` decades, so it reads in
   * light and dark mode alike; null cells stay blank. A colour bar sits on
   * the right; hovering a cell puts its value in the canvas tooltip.
   */
  function heatmap(cv, g, spec, W, H, css, ink, grid) {
    const s = spec.series[0];
    const z = s.z, n = z.length, m = n ? z[0].length : 0;
    const pad = { l: 46, r: 64, t: 10, b: spec.xlabel ? 40 : 26 };
    const cell = Math.max(1, Math.min((W - pad.l - pad.r) / m, (H - pad.t - pad.b) / n));
    const x0 = pad.l, y0 = pad.t, w = cell * m, h = cell * n;
    let top = -Infinity;
    for (const r of z) for (const v of r) if (v != null && v > 0) top = Math.max(top, Math.log10(v));
    const dec = s.decades || 6;
    const lo = top - dec;
    const c0 = rgb(css.getPropertyValue("--panel")) || [255, 255, 255];
    const c1 = rgb(css.getPropertyValue("--ink")) || [0, 0, 0];
    // t = 0 is still a visible tint, so tiny entries differ from zeros.
    const shade = t => {
      const u = 0.1 + 0.9 * Math.max(0, Math.min(1, t));
      return `rgb(${c0.map((a, i) => Math.round(a + (c1[i] - a) * u)).join(",")})`;
    };
    z.forEach((r, i) => r.forEach((v, j) => {
      if (v == null || !(v > 0)) return;
      g.fillStyle = shade((Math.log10(v) - lo) / dec);
      // Overlap by a fraction of a pixel so no seams show between cells.
      g.fillRect(x0 + j * cell, y0 + i * cell, cell + 0.6, cell + 0.6);
    }));
    g.strokeStyle = grid; g.lineWidth = 1;
    g.strokeRect(x0, y0, w, h);
    if (s.mark != null) {
      const acc = css.getPropertyValue("--accent").trim() || "#b3261e";
      g.strokeStyle = acc; g.setLineDash([4, 3]);
      g.beginPath();
      g.moveTo(x0 + s.mark * cell, y0); g.lineTo(x0 + s.mark * cell, y0 + h);
      g.moveTo(x0, y0 + s.mark * cell); g.lineTo(x0 + w, y0 + s.mark * cell);
      g.stroke(); g.setLineDash([]);
    }
    // Group indices at cell centres.
    const step = Math.max(n, m) > 30 ? 5 : Math.max(n, m) > 10 ? 2 : 1;
    g.fillStyle = ink;
    for (let j = 0; j < m; j += step) {
      g.textAlign = "center"; g.fillText(String(j), x0 + (j + 0.5) * cell, y0 + h + 13);
    }
    for (let i = 0; i < n; i += step) {
      g.textAlign = "right"; g.fillText(String(i), x0 - 5, y0 + (i + 0.5) * cell + 4);
    }
    if (spec.xlabel) { g.textAlign = "center"; g.fillText(spec.xlabel, x0 + w / 2, y0 + h + 30); }
    if (spec.ylabel) {
      g.save(); g.translate(12, y0 + h / 2); g.rotate(-Math.PI / 2);
      g.textAlign = "center"; g.fillText(spec.ylabel, 0, 0); g.restore();
    }
    // Colour bar, one label per decade (thinned to about six).
    const bx = x0 + w + 14, bw = 10;
    for (let k = 0; k < 60; k++) {
      g.fillStyle = shade(1 - k / 59);
      g.fillRect(bx, y0 + h * k / 60, bw, h / 60 + 0.6);
    }
    g.strokeStyle = grid; g.strokeRect(bx, y0, bw, h);
    g.fillStyle = ink; g.textAlign = "left";
    const every = Math.max(1, Math.ceil(dec / 6));
    for (let e = Math.floor(top); e >= Math.ceil(lo); e -= every) {
      g.fillText(label(e, true), bx + bw + 4, y0 + h * (top - e) / dec + 4);
    }
    if (s.unit) g.fillText(s.unit, bx, y0 + h + 13);
    cv.addEventListener("mousemove", ev => {
      const rect = cv.getBoundingClientRect();
      const j = Math.floor((ev.clientX - rect.left - x0) / cell);
      const i = Math.floor((ev.clientY - rect.top - y0) / cell);
      const v = i >= 0 && i < n && j >= 0 && j < m ? z[i][j] : undefined;
      cv.title = v === undefined ? "" :
        `${i} → ${j}: ${v == null ? "0" : v.toPrecision(3)}${s.unit ? " " + s.unit : ""}`;
    });
  }

  return { draw };
})();
