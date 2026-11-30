/**
 * Calculation-chain flowchart (days/flow.json) as inline SVG: two columns,
 * data processing on the left and the lattice calculation on the right,
 * each step marked done / current / ahead relative to a given day.
 */
const AdventFlow = (() => {
  const W = 560, BOX_W = 250, BOX_H = 34, GAP = 12, TOP = 30, COL_X = [10, 300];
  const esc = s => String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;");

  /** "done" when every day of the step is before `day`, "now" when the
   * step includes `day` (or is part done), "ahead" otherwise; steps with
   * no days (the evaluation itself) are given, so done. */
  function state(days, day) {
    if (!days.length) return "done";
    if (days.includes(day)) return "now";
    if (days.every(d => d < day)) return "done";
    return days.some(d => d < day) ? "now" : "ahead";
  }

  /** Draw `flow` into `el` for the given day. */
  function draw(el, flow, day) {
    const pos = {};
    let svg = "";
    let height = 0;
    flow.columns.forEach((col, c) => {
      const x = COL_X[c];
      svg += `<text class="fl-col" x="${x + BOX_W / 2}" y="16">${esc(col.title)}</text>`;
      col.nodes.forEach((n, i) => {
        const y = TOP + i * (BOX_H + GAP);
        pos[n.id] = { x, y };
        height = Math.max(height, y + BOX_H);
        if (i > 0) svg += arrow(x + BOX_W / 2, y - GAP, x + BOX_W / 2, y);
        // "bonus": a bonus day that belongs to this step but stays out of
        // the chain; its page marks the step as current.
        const st = n.bonus === day ? "now" : state(n.days, day);
        const tag = (n.days.length ? "Day " + n.days.join(", ") : "given") +
          (n.bonus ? " · bonus" : "");
        svg += `<g class="fl-node ${st}"><title>${esc(n.label)} (${tag})</title>` +
          `<rect x="${x}" y="${y}" width="${BOX_W}" height="${BOX_H}" rx="6"/>` +
          `<text class="fl-label" x="${x + 10}" y="${y + 14}">${esc(n.label)}</text>` +
          `<text class="fl-days" x="${x + 10}" y="${y + 27}">${tag}${st === "now" ? "  ◂ you are here" : ""}</text></g>`;
      });
    });
    // Cross-column arrows: from the right edge of the source to the left
    // edge of each target, routed through the gap between the columns.
    for (const col of flow.columns) for (const n of col.nodes) for (const t of n.feeds || []) {
      const a = pos[n.id], b = pos[t];
      const x0 = a.x + BOX_W, y0 = a.y + BOX_H / 2, x1 = b.x, y1 = b.y + BOX_H / 2;
      const xm = (x0 + x1) / 2;
      svg += `<path class="fl-link" d="M${x0},${y0} H${xm} V${y1} H${x1 - 5}"/>` +
             `<path class="fl-head" d="M${x1},${y1} l-6,-4 v8 z"/>`;
    }
    el.innerHTML = `<svg class="flow" viewBox="0 0 ${W} ${height + 6}" role="img" ` +
      `aria-label="Calculation chain, day ${day}">${svg}</svg>`;
  }

  /** Vertical arrow between two stacked steps. */
  function arrow(x0, y0, x1, y1) {
    return `<path class="fl-link" d="M${x0},${y0} V${y1 - 5}"/>` +
           `<path class="fl-head" d="M${x1},${y1} l-4,-6 h8 z"/>`;
  }

  return { draw, state };
})();
