/**
 * References page: renders days/references.md (one or two sources per day,
 * open access where possible, with the sections where the formulae are).
 */
(async () => {
  // The bonus day's section stays in references.md (its own page shows it)
  // but is not listed here.
  const md = (await Advent.text("days/references.md"))
    .replace(/^## Bonus\b[\s\S]*?(?=^## |(?![\s\S]))/m, "");
  document.getElementById("refs").innerHTML = Advent.renderMd(md);
  // Links to outside sources open in a new tab; page links stay.
  for (const a of document.querySelectorAll("#refs a[href^='http']")) {
    a.target = "_blank";
    a.rel = "noopener";
  }
  Advent.renderKmeter(document.getElementById("kmeter"), null);
})();
