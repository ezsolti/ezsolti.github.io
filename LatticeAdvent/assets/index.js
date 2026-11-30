/**
 * Index page: the Christmas tree (inline SVG in index.html, the Nuclide
 * Calendar's tree as is). Each door is an <a> to days/decN.html; here it is
 * pointed at day N. Doors of days held back by the release switch
 * (days/release.json) are dimmed and open the "to be uploaded later" page;
 * days whose checks have passed are marked "done" (a title only, the
 * drawing is unchanged).
 */
(async () => {
  const st = Advent.load();
  const days = await Advent.days();
  const byDay = Object.fromEntries(days.map(d => [d.day, d]));
  const XL = "http://www.w3.org/1999/xlink";
  for (const a of document.querySelectorAll("#tree svg a")) {
    const old = a.getAttribute("href") || a.getAttributeNS(XL, "href") || "";
    const m = old.match(/(?:dec|day)(\d+)\.html/);
    if (!m) continue;
    const n = +m[1], d = byDay[n];
    a.removeAttributeNS(XL, "href");
    a.removeAttribute("href");
    const t = document.createElementNS("http://www.w3.org/2000/svg", "title");
    if (d && d.ready) {
      a.setAttribute("href", Advent.href("day", n));
      const done = (st.passed || {})[n] || st.k[n];
      if (done) a.classList.add("done");
      t.textContent = `Day ${n}` + (done ? " ✓" : "");
    } else {
      a.setAttribute("href", Advent.href("day", n));
      a.classList.add("later");
      t.textContent = `Day ${n}: to be uploaded later`;
    }
    a.prepend(t);
  }
  Advent.renderKmeter(document.getElementById("kmeter"), null);
})();
