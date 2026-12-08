/* Pentamer ladder track renderer.
   Lifted verbatim in geometry from the Pentamer Ladder Viewer artifact so the two
   pages draw identically; only the module wrapper and the state object are new. */

export const CW = 12, LH = 18, RH = 10, GUT = 34, LEAD = 3, GAP = 9, RULER = 14, EXTRA = 12;

export const state = { frame: 'GGYNN', view: 'repeats' };

const key = o => (5 - o % 5) % 5;

export function track(rec, lines, limit) {
  const ends = lines.map(l => limit ?? (state.view === 'repeats'
    ? Math.min(l.len, l.rep + EXTRA) : l.len));
  const used = new Set();
  lines.forEach((l, k) => l.gg.forEach(g => { if (g.o < ends[k]) used.add(key(g.o)); }));
  const rows = new Map([...used].sort((a, b) => a - b).map((r, i) => [r, i]));
  const n = Math.max(rows.size, 1), block = n * RH + LH + GAP, top = Math.max(...ends);
  const W = GUT + (top + LEAD + 6) * CW, H = RULER + lines.length * block;
  const X = o => GUT + (o + LEAD) * CW;
  let s = '';
  for (let o = 0; o < top; o += 5)
    s += `<text class="tick" x="${X(o) + CW / 2}" y="10">${o + 1}</text>`;
  lines.forEach((l, k) => {
    const y0 = RULER + k * block, yL = y0 + n * RH, end = ends[k];
    s += `<rect class="band" x="${X(0)}" y="${y0}" width="${Math.min(l.rep, end) * CW}" height="${n * RH + LH}"/>`;
    s += `<text class="lab" x="${GUT - 6}" y="${yL + 13}">${l.label}</text>`;
    const last = Math.min(end + 4, l.len + l.tail.length);
    for (let o = -l.lead.length; o < last; o++) {
      const b = o < 0 ? l.lead[l.lead.length + o] : o < l.len ? l.seq[o] : l.tail[o - l.len];
      const c = (o < 0 || o >= end) ? 'nt ctx' : (b === 'G' ? 'nt g' : 'nt');
      s += `<text class="${c}" x="${X(o) + CW / 2}" y="${yL + 13}">${b}</text>`;
    }
    const pos = new Map(); let marks = '', links = '';
    l.gg.forEach(g => {
      if (g.o >= end) return;
      const a = state.frame === 'GGYNN', unit = a ? g.a : g.b, lad = a ? g.la : g.lb;
      const y = y0 + rows.get(key(g.o)) * RH + RH / 2, cx = X(g.o) + CW / 2;
      pos.set(g.o, [cx, y]);
      marks += `<line class="guide" x1="${cx}" y1="${y}" x2="${cx}" y2="${yL + 3}"/>`;
      const tone = lad ? 'lad' : 'lone';
      if (unit) {
        const st = a ? g.o : g.o - 3;
        marks += `<line class="u ${tone}" x1="${X(st) + 2}" y1="${y}" x2="${X(st + 5) - 2}" y2="${y}"/>`;
      }
      marks += `<circle class="d ${unit ? tone : 'open'}" cx="${cx}" cy="${y}" r="3"><title>GG at ${g.p}</title></circle>`;
    });
    l.gg.forEach(g => {
      [[4, 's4', 't4'], [6, 's6', 't6']].forEach(([d, f, t]) => {
        const p = pos.get(g.o), q = pos.get(g.o + d);
        if (!g[f] || !p || !q) return;
        links += `<line class="${f}" x1="${p[0]}" y1="${p[1]}" x2="${q[0]}" y2="${q[1]}"/>`;
        links += `<text class="${t}" x="${(p[0] + q[0]) / 2}" y="${Math.min(p[1], q[1]) - 2}">${d}</text>`;
      });
    });
    s += marks + links;
  });
  const label = rec ? `Array ${rec.order ?? rec.id}, ${lines.length} rows` : 'Example';
  return `<svg width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img" aria-label="${label}">${s}</svg>`;
}

/* Frame / view toggle wiring, shared by both pages. */
export function wireToggles(onChange) {
  const set = (a, b, on) => {
    document.getElementById(a).setAttribute('aria-pressed', on);
    document.getElementById(b).setAttribute('aria-pressed', !on);
  };
  const pair = (a, b, fn) => {
    const ea = document.getElementById(a), eb = document.getElementById(b);
    if (!ea || !eb) return;
    ea.addEventListener('click', () => { set(a, b, true); fn(0); onChange(); });
    eb.addEventListener('click', () => { set(a, b, false); fn(1); onChange(); });
  };
  pair('fr-a', 'fr-b', i => { state.frame = i ? 'YNNGG' : 'GGYNN'; });
  pair('vw-a', 'vw-b', i => { state.view = i ? 'array' : 'repeats'; });
}

