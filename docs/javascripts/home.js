/* The figures of the homepage (docs/index.md), drawn from home-data.json: see utils/homepage/update_data.py.
   One function per figure, under its name in data-figure. Colours and text sizes: docs/stylesheets/home.css */
(function () {
  "use strict";
  const source = new URL("home-data.json", document.currentScript.src);
  const plots = document.querySelectorAll(".fl-plot[data-figure]");
  if (!plots.length) return;

  // ---- names, colours and places of the labels
  const IGNITION = { O2: 1, CH4: 2, H2O: 3 };                              // species: colour
  const PROPERTIES = { CH4: 2, H2O: 3, CO2: 4, O2: 1 };
  const RATES = [                                                          // reaction, colour, label at 1000/T, shift, anchor
    ["OH + CO <=> H + CO2", 1, 0.98, -10, "end"], ["H + O2 <=> O + OH", 2, 0.42, -6, "start"],
    ["O2 + CO <=> O + CO2", 3, 0.42, -2, "start"], ["CH3 + O2 <=> O + CH3O", 4, 0.56, -4, "start"]];
  const COST = [["general", "general procedure", 1], ["explicit", "compiled routine", 2], ["jacobian", "compiled + Jacobian", 3]];
  const SECONDS = 5;                                                       // of the ignition

  // ---- tools
  const NS = "http://www.w3.org/2000/svg";
  const SUB = "₀₁₂₃₄₅₆₇₈₉", SUP = "⁰¹²³⁴⁵⁶⁷⁸⁹";
  const formula = s => s.replace(/([A-Za-z)])(\d+)/g, (_, a, n) => a + [...n].map(d => SUB[d]).join("")).replace("<=>", "⇌");
  const power = n => "10" + (n < 0 ? "⁻" : "") + [...String(Math.abs(n))].map(d => SUP[d]).join("");
  const colour = i => `var(--fl-${i})`;
  const clamp = (x, a, b) => Math.min(b, Math.max(a, x));
  const linear = (a, b, c, d) => x => c + (x - a) / (b - a) * (d - c);
  const nearest = (list, x) => list.reduce((best, v, i) => Math.abs(v - x) < Math.abs(list[best] - x) ? i : best, 0);
  const path = (x, y) => "M" + x.map((v, i) => `${v.toFixed(1)} ${y[i].toFixed(1)}`).join("L");
  const still = matchMedia("(prefers-reduced-motion: reduce)").matches;

  function add(parent, tag, attributes, text) {
    const e = document.createElementNS(NS, tag);
    for (const k in attributes) k === "style" ? e.setAttribute("style", attributes[k]) : e.setAttribute(k, attributes[k]);
    if (text !== undefined) e.textContent = text;
    parent.appendChild(e);
    return e;
  }
  const label = (g, x, y, text, anchor = "start", cls = "") => add(g, "text", { x, y, "text-anchor": anchor, class: cls }, text);

  function canvas(plot, height) {
    plot.replaceChildren();
    const width = plot.clientWidth;
    const svg = add(plot, "svg", { viewBox: `0 0 ${width} ${height}`, height });
    plot.style.minHeight = height + "px";
    return [svg, width];
  }

  /* Axes of the box [x0, x1] by [y0, y1]: ticks are [value, text] */
  function axes(svg, box, x, y, xt, yt, xlabel, ylabel) {
    const g = add(svg, "g", {});
    for (const [v, t] of yt) {
      add(g, "path", { class: "grid", d: `M${box.x0} ${y(v)}H${box.x1}` });
      label(g, box.x0 - 8, y(v) + 4, t, "end");
    }
    add(g, "path", { class: "axis", d: `M${box.x0} ${box.y1}H${box.x1}` });
    for (const [v, t] of xt) {
      add(g, "path", { class: "axis", d: `M${x(v)} ${box.y1}v4` });
      label(g, x(v), box.y1 + 18, t, "middle");
    }
    if (xlabel) label(g, box.x1, box.y1 + 36, xlabel, "end");
    if (ylabel) label(g, box.x0, box.y0 - 10, ylabel, "start");
    return g;
  }
  const same = values => values.map(v => [v, String(v)]);

  /* A box that follows the pointer. show(x, y) gives its content, or nothing to hide it */
  function pointer(plot, svg, show) {
    const tip = document.createElement("div");
    tip.className = "fl-tip";
    tip.hidden = true;
    plot.appendChild(tip);
    const move = e => {
      const r = svg.getBoundingClientRect(), px = e.clientX - r.left, py = e.clientY - r.top, html = show(px, py);
      tip.hidden = !html;
      if (!html) return;
      tip.innerHTML = html;
      tip.style.left = clamp(px + 14 + tip.offsetWidth > r.width ? px - 14 - tip.offsetWidth : px + 14, 0, r.width) + "px";
      tip.style.top = clamp(py - tip.offsetHeight - 10, -20, r.height) + "px";
    };
    svg.addEventListener("pointermove", move);
    svg.addEventListener("pointerdown", move);
    svg.addEventListener("pointerleave", () => { tip.hidden = true; show(-1, -1); });
  }
  const key = c => `<i style="background:${c}"></i>`;

  /* Labels at the end of the lines, moved apart */
  function spread(ys, gap) {
    const order = ys.map((y, i) => [y, i]).sort((a, b) => a[0] - b[0]);
    for (let n = 0; n < 60; n++)
      for (let i = 1; i < order.length; i++) {
        const d = gap - (order[i][0] - order[i - 1][0]);
        if (d > 0) { order[i][0] += d / 2; order[i - 1][0] -= d / 2; }
      }
    return order.reduce((out, [y, i]) => { out[i] = y; return out; }, []);
  }

  const figures = {};

  // ---- the hero: temperature and species of an ignition, up to the time of the cursor
  figures.ignition = function (plot, d) {
    const H = innerWidth < 720 ? 400 : 450, [svg, W] = canvas(plot, H);
    const box = { x0: 44, x1: W - 100 }, top = { ...box, y0: 26, y1: Math.round(H * 0.44) }, low = { ...box, y0: Math.round(H * 0.44) + 42, y1: H - 40 };
    const t = d.t, n = t.length, x = linear(t[0], t[n - 1], box.x0, box.x1);
    const yT = linear(1200, 3000, top.y1, top.y0), yY = linear(0, 0.23, low.y1, low.y0);
    const names = Object.keys(IGNITION), X = t.map(x);

    const defs = add(svg, "defs", {});
    const heat = add(defs, "linearGradient", { id: "fl-heat", gradientUnits: "userSpaceOnUse", x1: 0, x2: 0, y1: yT(1400), y2: yT(2880) });
    [[0, "#1173b5", 0.05], [0.25, "#7a4fa0", 0.35], [0.6, "#f0642a", 0.6], [1, "#ffb347", 0.85]]
      .forEach(([o, c, a]) => add(heat, "stop", { offset: o, "stop-color": c, "stop-opacity": a }));
    const past = add(add(defs, "clipPath", { id: "fl-past" }), "rect", { x: 0, y: 0, height: H, width: 0 });

    axes(svg, top, x, yT, [], same([1500, 2000, 2500, 3000]), "", "Temperature (K)");
    axes(svg, low, x, yY, same([3, 3.1, 3.2, 3.3, 3.4, 3.5]), [[0, "0"], [0.1, "0.1"], [0.2, "0.2"]], "Time (ms)", "Mass fraction");
    const bright = add(svg, "g", { "clip-path": "url(#fl-past)" });
    const curve = path(X, d.T.map(yT));
    add(bright, "path", { d: `${curve}L${X[n - 1]} ${top.y1}L${X[0]} ${top.y1}Z`, fill: "url(#fl-heat)" });
    add(bright, "path", { class: "line", d: curve, stroke: "#ffc27a" });
    for (const s of names) {
      const p = path(X, d.Y[s].map(yY));
      add(bright, "path", { class: "line", d: p, stroke: colour(IGNITION[s]) });
    }
    const c = d.cantera, rings = add(svg, "g", { fill: "var(--fl-ground)", "stroke-width": 1.2 });
    const points = c.t.map((v, i) => {
      const g = add(rings, "g", {});
      add(g, "circle", { cx: x(v), cy: yT(c.T[i]), r: 2.8, stroke: "#ffe0bd" });
      for (const s of names) add(g, "circle", { cx: x(v), cy: yY(c.Y[s][i]), r: 2.8, stroke: colour(IGNITION[s]) });
      return g;
    });

    const cursor = add(svg, "path", { stroke: "var(--fl-ink)", "stroke-width": 1, opacity: 0.75 });
    const spot = add(svg, "circle", { r: 5, fill: "#ffd9a8", stroke: "var(--fl-ground)", "stroke-width": 2 });
    const T = label(svg, box.x1 + 10, 0, "", "start", "big"), clock = label(svg, box.x1 + 10, 0, "");
    const end = spread(names.map(s => yY(d.Y[s][n - 1])), 17);
    const value = names.map((s, i) => {
      const y = end[i] - 10;
      add(svg, "path", { class: "line", d: `M${box.x1 + 10} ${y - 4}h9`, stroke: colour(IGNITION[s]) });
      label(svg, box.x1 + 25, y, formula(s), "start", "strong");
      return label(svg, W, y, "", "end");
    });

    let now = n - 1;
    function set(i) {
      now = clamp(Math.round(i), 0, n - 1);
      past.setAttribute("width", X[now]);
      points.forEach((g, i) => g.setAttribute("visibility", c.t[i] <= t[now] ? "visible" : "hidden"));
      cursor.setAttribute("d", `M${X[now]} ${top.y0 - 6}V${low.y1}`);
      spot.setAttribute("cx", X[now]); spot.setAttribute("cy", yT(d.T[now]));
      const y = clamp(yT(d.T[now]) + 7, top.y0 + 14, top.y1 - 20);
      T.setAttribute("y", y); T.textContent = Math.round(d.T[now]) + " K";
      clock.setAttribute("y", y + 17); clock.textContent = t[now].toFixed(2) + " ms";
      names.forEach((s, k) => value[k].textContent = d.Y[s][now] < 5e-4 ? "0" : d.Y[s][now].toFixed(3));
    }

    // slower where the state changes: the time of the page is the length of the curve, not the time of the reactor
    const length = [0];
    for (let i = 1; i < n; i++)
      length.push(length[i - 1] + 0.55 / n + 0.45 * Math.abs(d.T[i] - d.T[i - 1]) / 1500);
    const button = plot.parentElement.querySelector(".fl-play");
    let frame = 0, start = 0, at = 0;
    const name = () => button.textContent = frame ? "Pause" : at < 1 ? "Play" : "Replay";
    function step(time) {
      if (!start) start = time - at * SECONDS * 1000;
      at = clamp((time - start) / (SECONDS * 1000), 0, 1);
      const l = at * length[n - 1];
      let i = 0;
      while (i < n - 1 && length[i] < l) i++;
      set(i);
      frame = at < 1 ? requestAnimationFrame(step) : 0;
      if (!frame) name();
    }
    const stop = () => { cancelAnimationFrame(frame); frame = 0; };
    const play = () => { if (at >= 1) at = 0; start = 0; frame = requestAnimationFrame(step); name(); };
    button.hidden = false;
    button.onclick = () => { if (frame) { stop(); name(); } else play(); };
    svg.addEventListener("pointermove", e => {
      if (e.pointerType === "touch" && !e.buttons) return;
      stop(); at = 1; name();
      set(nearest(X, e.clientX - svg.getBoundingClientRect().left));
    });
    svg.addEventListener("pointerleave", () => { if (!frame) set(n - 1); });
    if (still || plot.dataset.played) { at = 1; set(n - 1); name(); } else play();
    plot.dataset.played = "1";
  };

  // ---- cp of four species
  figures.properties = function (plot, d) {
    const H = 260, [svg, W] = canvas(plot, H), box = { x0: 30, x1: W - 44, y0: 26, y1: H - 42 };
    const x = linear(300, 3500, box.x0, box.x1), y = linear(0, 8, box.y1, box.y0), X = d.T.map(x), names = Object.keys(PROPERTIES);
    axes(svg, box, x, y, same([500, 1000, 1500, 2000, 2500, 3000, 3500]).filter((_, i) => W > 420 || i % 2), same([0, 2, 4, 6, 8]), "Temperature (K)", "Specific heat, kJ/(kg K)");
    const end = spread(names.map(s => y(d[s].at(-1) / 1e3)), 15);
    names.forEach((s, i) => {
      add(svg, "path", { class: "line", d: path(X, d[s].map(v => y(v / 1e3))), stroke: colour(PROPERTIES[s]) });
      label(svg, box.x1 + 7, end[i] + 4, formula(s), "start", "strong");
    });
    const rule = add(svg, "path", { class: "axis", opacity: 0 });
    pointer(plot, svg, px => {
      const on = px >= box.x0 - 5 && px <= box.x1 + 5;
      rule.setAttribute("opacity", on ? 0.6 : 0);
      if (!on) return "";
      const i = nearest(X, px);
      rule.setAttribute("d", `M${X[i]} ${box.y0}V${box.y1}`);
      return `<b>${Math.round(d.T[i])} K</b><br>` + names.map(s => `${key(colour(PROPERTIES[s]))}${formula(s)} ${(d[s][i] / 1e3).toFixed(2)}`).join("<br>");
    });
  };

  // ---- the rate constants of a mechanism
  figures.rates = function (plot, d) {
    const H = 260, [svg, W] = canvas(plot, H), box = { x0: 36, x1: W - 8, y0: 26, y1: H - 42 };
    const x = linear(0.3, 1, box.x0, box.x1), y = linear(3, 11, box.y1, box.y0), X = d.x.map(x);
    axes(svg, box, x, y, same([0.4, 0.6, 0.8, 1]), [4, 6, 8, 10].map(v => [v, power(v)]), "1000 K / T", "Rate constant, m³/(kmol s)");
    const area = add(add(svg, "defs", {}), "clipPath", { id: "fl-rates" });
    add(area, "rect", { x: box.x0, y: box.y0, width: box.x1 - box.x0, height: box.y1 - box.y0 });
    const g = add(svg, "g", { "clip-path": "url(#fl-rates)" }), Y = d.reactions.map(r => r.k.map(y));
    for (const [eq, c, at, shift, anchor] of RATES) {
      const i = d.reactions.findIndex(r => r.eq === eq), k = nearest(d.x, at);
      add(g, "path", { class: "line thick", d: path(X, Y[i]), stroke: colour(c) });
      label(svg, X[k] + (anchor === "start" ? 6 : 0), Y[i][k] + shift, formula(eq), anchor, "strong halo");
    }
    const mark = add(svg, "circle", { r: 5, fill: "var(--fl-ink)", stroke: "var(--fl-ground)", "stroke-width": 2, opacity: 0 });
    pointer(plot, svg, (px, py) => {
      const on = px >= box.x0 && px <= box.x1 && py >= box.y0 && py <= box.y1, i = nearest(X, px);
      const j = nearest(Y.map(v => v[i]), py), near = on && Math.abs(Y[j][i] - py) < 30;
      mark.setAttribute("opacity", near ? 1 : 0);
      if (!near) return "";
      mark.setAttribute("cx", X[i]); mark.setAttribute("cy", Y[j][i]);
      const k = 10 ** d.reactions[j].k[i], e = Math.floor(Math.log10(k));
      return `<b>${formula(d.reactions[j].eq)}</b><br>${Math.round(1000 / d.x[i])} K: ${(k / 10 ** e).toFixed(1)} × ${power(e)} m³/(kmol s)`;
    });
  };

  // ---- the flame temperature of methane and oxygen
  figures.equilibrium = function (plot, d) {
    const H = 260, [svg, W] = canvas(plot, H), box = { x0: 40, x1: W - 12, y0: 26, y1: H - 42 };
    const lx = linear(Math.log(0.4), Math.log(40), box.x0, box.x1), x = v => lx(Math.log(v)), y = linear(1000, 4000, box.y1, box.y0), X = d.of.map(x);
    axes(svg, box, x, y, same([0.5, 1, 2, 5, 10, 20, 40]), same([1000, 2000, 3000, 4000]), "O₂ / CH₄ by mass", "Temperature (K)");
    add(svg, "path", { class: "axis", d: `M${x(3.99)} ${box.y0}V${box.y1}`, "stroke-dasharray": "3 3" });
    label(svg, x(3.99) + 7, box.y1 - 10, "stoichiometric");
    add(svg, "path", { class: "line thick", d: path(X, d.T.map(y)), stroke: colour(2) });
    d.cantera.of.forEach((v, i) => add(svg, "circle", { cx: x(v), cy: y(d.cantera.T[i]), r: 3.4, fill: "var(--fl-ground)", stroke: "var(--fl-ink)", "stroke-width": 1.2 }));
    const g = add(svg, "g", {}), lx0 = box.x0 + 14, ly = box.y0 + 14;
    add(g, "path", { class: "line thick", d: `M${lx0} ${ly}h18`, stroke: colour(2) }); label(g, lx0 + 25, ly + 4, "FLINT");
    add(g, "circle", { cx: lx0 + 9, cy: ly + 19, r: 3.4, fill: "none", stroke: "var(--fl-ink)", "stroke-width": 1.2 }); label(g, lx0 + 25, ly + 23, "Cantera");
    const spot = add(svg, "circle", { r: 5, fill: colour(2), stroke: "var(--fl-ground)", "stroke-width": 2, opacity: 0 });
    pointer(plot, svg, px => {
      const on = px >= box.x0 && px <= box.x1, i = nearest(X, px);
      spot.setAttribute("opacity", on ? 1 : 0);
      if (!on) return "";
      spot.setAttribute("cx", X[i]); spot.setAttribute("cy", y(d.T[i]));
      return `<b>${Math.round(d.T[i])} K</b><br>O₂ / CH₄ = ${d.of[i].toPrecision(3)}`;
    });
  };

  // ---- the Jacobian: sign and order of magnitude
  figures.jacobian = function (plot, d) {
    const n = d.species.length, W0 = plot.clientWidth, left = 40, top = 74, cell = Math.floor((W0 - left) / n * 10) / 10, H = top + cell * n + 46;
    const [svg] = canvas(plot, H), LOW = 1, HIGH = 10;     // powers of ten: below the first, no colour
    const shade = v => v === 0 ? 0 : clamp((Math.log10(Math.abs(v)) - LOW) / (HIGH - LOW), 0, 1);
    const fill = v => `color-mix(in oklab, var(--fl-${v < 0 ? "negative" : "positive"}) ${Math.round(100 * shade(v) ** 1.6)}%, var(--fl-zero))`;
    label(svg, left, 12, "Derivative of each source term with respect to the density of");
    d.species.forEach((s, i) => {
      const small = cell < 14 ? "small" : "";
      const e = label(svg, 0, 0, formula(s), "start", small);
      e.setAttribute("transform", `translate(${left + (i + 0.5) * cell + 4} ${top - 6}) rotate(-90)`);
      label(svg, left - 6, top + (i + 0.5) * cell + 4, formula(s), "end", small);
      d.J[i].forEach((v, j) => add(svg, "rect", { x: (left + j * cell + 0.5).toFixed(1), y: (top + i * cell + 0.5).toFixed(1), width: cell - 1, height: cell - 1, style: `fill:${fill(v)}` }));
    });
    const y = top + n * cell + 14, w = Math.min(16, (W0 - left - 190) / 18), g = add(svg, "g", {});
    for (let k = -9; k < 9; k++) {
      const e = k < 0 ? -k : k + 1, v = (k < 0 ? -1 : 1) * 10 ** (LOW + e);
      add(g, "rect", { x: left + (k + 9) * w, y, width: w, height: 9, style: `fill:${fill(v)}` });
    }
    label(g, left, y + 23, "−" + power(HIGH)); label(g, left + 9 * w, y + 23, "0", "middle"); label(g, left + 18 * w, y + 23, power(HIGH), "end");
    label(g, left + 18 * w + 12, y + 9, "1/s, log scale");
    const frame = add(svg, "rect", { width: cell + 1, height: cell + 1, fill: "none", stroke: "var(--fl-ink)", "stroke-width": 2, opacity: 0 });
    pointer(plot, svg, (px, py) => {
      const j = Math.floor((px - left) / cell), i = Math.floor((py - top) / cell), on = i >= 0 && j >= 0 && i < n && j < n;
      frame.setAttribute("opacity", on ? 1 : 0);
      if (!on) return "";
      frame.setAttribute("x", left + j * cell - 0.5); frame.setAttribute("y", top + i * cell - 0.5);
      const v = d.J[i][j], e = v ? Math.floor(Math.log10(Math.abs(v))) : 0, a = formula(d.species[i]), b = formula(d.species[j]);
      const effect = Math.abs(v) < 10 ? "almost no effect" : v > 0 ? `more ${b}, more ${a}` : `more ${b}, less ${a}`;
      return `<b>${effect}</b><br>source of ${a}, density of ${b}<br>${v ? `${(v / 10 ** e).toFixed(1).replace("-", "−")} × ${power(e)}` : 0} 1/s`;
    });
  };

  // ---- the time of ten mechanisms
  figures.cost = function (plot, d) {
    const row = 27, y0 = plot.clientWidth < 420 ? 84 : 48, H = y0 + row * d.length + 42, [svg, W] = canvas(plot, H);
    const box = { x0: 98, x1: W - 14, y0, y1: y0 + row * d.length };
    const x = linear(0, 1.05, box.x0, box.x1), y = i => box.y0 + (i + 0.5) * row;
    axes(svg, box, x, y, same([0, 0.25, 0.5, 0.75, 1]), [], "Time / time of Cantera's reactor");
    let lx = 0, ly = 10;
    for (const [, name, c] of COST) {
      add(svg, "circle", { cx: lx + 5, cy: ly, r: 4.5, fill: colour(c) });
      const e = label(svg, lx + 14, ly + 4, name);
      if (y0 > 48) ly += 18; else lx += e.getBBox().width + 30;
    }
    add(svg, "path", { class: "axis", d: `M${x(1)} ${box.y0 - 4}V${box.y1}`, "stroke-width": 1.5 });
    label(svg, x(1), box.y0 - 9, "Cantera", "middle", "strong");
    d.forEach((r, i) => {
      add(svg, "path", { class: "grid", d: `M${box.x0} ${y(i)}H${box.x1}` });
      label(svg, box.x0 - 10, y(i) + 4, `${r.case} (${r.species})`, "end", "strong");
      for (const [k, , c] of COST) if (r[k]) {
        add(svg, "path", { d: `M${x(r[k][1])} ${y(i)}H${x(r[k][2])}`, stroke: colour(c), "stroke-width": 2.5, "stroke-linecap": "round", opacity: 0.55 });
        add(svg, "circle", { cx: x(r[k][0]), cy: y(i), r: 5, fill: colour(c), stroke: "var(--fl-ground)", "stroke-width": 1.5 });
      }
    });
    pointer(plot, svg, (px, py) => {
      const i = Math.floor((py - box.y0) / row), r = d[i];
      if (!r || px < 0) return "";
      return `<b>${r.case}, ${r.species} species</b><br>` + COST.filter(([k]) => r[k]).map(([k, name, c]) =>
        `${key(colour(c))}${name} ${Math.round(100 * r[k][0])}% (${Math.round(100 * r[k][1])}–${Math.round(100 * r[k][2])}%)`).join("<br>");
    });
  };

  // ---- draw, and again when the width changes
  fetch(source).then(r => { if (!r.ok) throw new Error(r.status); return r.json(); }).then(data => {
    const draw = p => figures[p.dataset.figure](p, data[p.dataset.figure]);
    const widths = new Map();
    const watch = new ResizeObserver(entries => entries.forEach(({ target }) => {
      if (widths.get(target) === target.clientWidth || !target.clientWidth) return;
      widths.set(target, target.clientWidth);
      draw(target);
    }));
    plots.forEach(p => watch.observe(p));
  }).catch(e => console.error("home-data.json:", e));
})();
