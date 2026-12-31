"use strict";
const $ = (s) => document.querySelector(s);
const rows = atlas.rows,
  cases = atlas.cases;
const formulas = ["LiAlSi₂O₆", "CdGeO₃", "BiSbO₄"];
const colors = {
  O: "#c65a39",
  Li: "#25877a",
  Al: "#968346",
  Si: "#294970",
  Ge: "#385280",
  Cd: "#20786d",
  Bi: "#284274",
  Sb: "#8b7842",
};
const pad = (x) => x.toFixed(3).replace("-0.000", "0.000").replace("-", "−");
const add = (a, b) => a.map((v, i) => v + b[i]);
const scale = (a, s) => a.map((x) => x * s);
const mix = (m, x) => m.reduce((v, r, i) => add(v, scale(r, x[i])), [0, 0, 0]);
const center = (m) => mix(m, [0.5, 0.5, 0.5]);
const cube = Array.from({ length: 8 }, (_, i) => [
  i & 1,
  (i >> 1) & 1,
  (i >> 2) & 1,
]);
const views = [...document.querySelectorAll("canvas")].map((canvas, i) => ({
  canvas,
  real: i === 1,
}));
let current = 0,
  playing = false,
  frame;

function draw(view) {
  const { canvas, real, yaw, pitch } = view,
    d = cases[current],
    ctx = canvas.getContext("2d");
  const w = canvas.clientWidth,
    h = canvas.clientHeight,
    k = Math.min(devicePixelRatio || 1, 2.5);
  canvas.width = w * k;
  canvas.height = h * k;
  ctx.scale(k, k);
  const a = Math.cos(yaw),
    b = Math.sin(yaw),
    c = Math.cos(pitch),
    s = Math.sin(pitch);
  function rotate([x, y, z]) {
    const f = b * x + a * y;
    return [a * x - b * y, s * f - c * z, c * f + s * z];
  }
  const origin = real ? center(d.cell) : [0, 0, 0];
  const relative = (p) => add(p, scale(origin, -1));
  const box = cube.map((v) =>
    real ? relative(mix(d.cell, v)) : add(v, [-0.5, -0.5, -0.5]),
  );
  const corners = box.map(rotate);
  const zoom = Math.min(
    ...[w - 51, h - 38].map(
      (v, i) => v / (2 * Math.max(...corners.map((p) => Math.abs(p[i])))),
    ),
  );
  function project(p) {
    let [x, y, z] = rotate(p);
    return [w / 2 + x * zoom, h / 2 + y * zoom, z];
  }
  const path = (p, q, color, width = 1) => {
    ctx.strokeStyle = color;
    ctx.lineWidth = width;
    ctx.beginPath();
    ctx.moveTo(p[0], p[1]);
    ctx.lineTo(q[0], q[1]);
    ctx.stroke();
  };
  function dot(p, r, color, outline = "white") {
    ctx.beginPath();
    ctx.arc(p[0], p[1], r, 0, Math.PI * 2);
    ctx.fillStyle = color;
    ctx.fill();
    ctx.strokeStyle = outline;
    ctx.lineWidth = 1.2;
    ctx.stroke();
  }
  box.forEach((v, i) => {
    for (let j of [1, 2, 4])
      if (!(i & j)) path(project(v), project(box[i + j]), "#a0b2c1", 0.9);
  });
  if (real) {
    const t = Number($("#phase").value) * 0.15;
    const points = d.sites.map((v, i) => {
      const p = relative(v);
      return {
        p: project(p),
        end: project(add(p, scale(d.offset[i], t))),
        el: d.atoms[i],
      };
    });
    if (!d.links) {
      d.links = [];
      d.atoms.forEach((el, i) => {
        if (el !== "O") return;
        d.sites.forEach((x, j) => {
          if (
            d.atoms[j] !== "O" &&
            Math.hypot(...add(x, scale(d.sites[i], -1))) <= 2.4
          )
            d.links.push([i, j]);
        });
      });
    }
    for (const [i, j] of d.links)
      path(points[i].end, points[j].end, "#c0d0da", 1);
    points.sort((u, v) => u.end[2] - v.end[2]);
    for (const { p, end, el } of points) {
      const size = Math.max(
        2.7,
        Math.min(6.6, zoom * (el === "O" ? 0.26 : 0.4)),
      );
      ctx.globalAlpha = Math.min(1, Math.max(0.36, 0.79 + end[2] / 28));
      path(p, end, "#283d54", 1.3);
      dot(end, size, colors[el]);
    }
    ctx.globalAlpha = 1;
  } else {
    d.paths.forEach(([p, q]) => path(project(p), project(q), "#20496d", 1.65));
    const v = d.vertices.map(project);
    const triangles = d.faces.map((face) => face.map((i) => v[i]));
    const depth = (tri) => tri.reduce((t, p) => t + p[2], 0);
    triangles.sort((a, b) => depth(a) - depth(b));
    for (const [p, q, r] of triangles) {
      const u = add(q, scale(p, -1)),
        v = add(r, scale(p, -1));
      u[2] *= zoom;
      v[2] *= zoom;
      const n = [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
      ];
      const light = Math.abs(
        (-0.32 * n[0] - 0.48 * n[1] + 0.81 * n[2]) / (Math.hypot(...n) || 1),
      );
      ctx.beginPath();
      ctx.moveTo(p[0], p[1]);
      ctx.lineTo(q[0], q[1]);
      ctx.lineTo(r[0], r[1]);
      ctx.closePath();
      ctx.fillStyle =
        "hsl(" + (10 + 13 * light) + " 72% " + (31 + 40 * light) + "%)";
      ctx.fill();
      ctx.strokeStyle = ctx.fillStyle;
      ctx.lineWidth = 0.85;
      ctx.stroke();
    }
    const gamma = project([0, 0, 0]),
      hit = project(scale(d.q, 1 / d.n));
    dot(gamma, 3.8, "#1b385e");
    dot(hit, 5.6, "#13283d");
    ctx.font = "italic 15px Georgia";
    ctx.fillStyle = "#13283d";
    for (const [p, label] of [
      [gamma, "Γ"],
      [hit, "q"],
    ]) {
      ctx.lineWidth = 3;
      ctx.strokeStyle = "white";
      ctx.strokeText(label, p[0] + 7, p[1] - 4);
      ctx.fillText(label, p[0] + 7, p[1] - 4);
    }
    const base = project(box[0]);
    ["h", "k", "ℓ"].forEach((label, i) => {
      const v = project(box[1 << i]),
        x = base[0] * 0.5 + v[0] * 0.5,
        y = base[1] * 0.5 + v[1] * 0.5;
      ctx.fillText(label, x + 5, y - 5);
    });
  }
}
function reset() {
  Object.assign(views[0], { yaw: -0.42, pitch: 0.39 });
  Object.assign(views[1], { yaw: -0.98, pitch: 0.48 });
  views.forEach(draw);
}
for (const v of views) {
  let start;
  v.canvas.onpointerdown = (e) => {
    v.canvas.setPointerCapture(e.pointerId);
    start = [e.clientX, e.clientY, v.yaw, v.pitch];
  };
  v.canvas.onpointermove = (e) => {
    if (!start) return;
    v.yaw = start[2] + (e.clientX - start[0]) * 0.012;
    v.pitch = start[3] + (e.clientY - start[1]) * 0.012;
    draw(v);
  };
  v.canvas.onlostpointercapture = () => {
    start = null;
  };
  v.canvas.onkeydown = (e) => {
    if (!e.key.startsWith("Arrow")) return;
    e.preventDefault();
    v.pitch += 0.12 * ((e.key === "ArrowDown") - (e.key === "ArrowUp"));
    v.yaw += 0.12 * ((e.key === "ArrowRight") - (e.key === "ArrowLeft"));
    draw(v);
  };
}
function stop() {
  playing = false;
  cancelAnimationFrame(frame);
  $("#play").textContent = "Sweep mode";
}
$("#play").onclick = () => {
  if (playing) return stop();
  playing = true;
  $("#play").textContent = "Pause";
  const initial = Math.asin($("#phase").value / 100),
    start = performance.now();
  function tick(now) {
    $("#phase").value = 100 * Math.sin(initial + (now - start) * 0.002);
    draw(views[1]);
    frame = requestAnimationFrame(tick);
  }
  frame = requestAnimationFrame(tick);
};
$("#phase").oninput = () => {
  stop();
  draw(views[1]);
};
$("#reset").onclick = reset;
window.addEventListener("resize", () => views.forEach(draw));

function save(name, body, type = "text/plain") {
  const link = document.createElement("a");
  link.href = URL.createObjectURL(new Blob([body], { type }));
  link.download = name;
  link.click();
  setTimeout(() => URL.revokeObjectURL(link.href), 1000);
}
$("#export").onclick = () => {
  stop();
  const d = cases[current],
    species = [...new Set(d.atoms)],
    t = Number($("#phase").value) / 100;
  const lines = [
    "OffPath mp-" + d.mp + " mode scale " + t,
    1,
    ...d.cell.map((row) => row.join(" ")),
    species.join(" "),
    species.map((el) => d.atoms.filter((x) => x === el).length).join(" "),
    "Cartesian",
  ];
  for (const el of species)
    d.sites.forEach((p, i) => {
      if (el === d.atoms[i])
        lines.push(
          add(p, scale(d.offset[i], t))
            .map((x) => x.toFixed(9))
            .join(" "),
        );
    });
  save("POSCAR.mp-" + d.mp, lines.join("\n") + "\n");
};

function select(i) {
  stop();
  current = i;
  const d = cases[i],
    r = rows.find((x) => x[0] === d.mp);
  [...$("#tabs").children].forEach((b, j) =>
    b.setAttribute("aria-pressed", j === i),
  );
  $("#legend").innerHTML = [...new Set(d.atoms)]
    .map(
      (el) =>
        '<span class="spot" style="background:' + colors[el] + '"></span>' + el,
    )
    .join("");
  $("#caption").innerHTML =
    "<strong>" +
    formulas[i] +
    " · mp-" +
    d.mp +
    "</strong> &nbsp; The sampled path reaches " +
    pad(r[4]) +
    " THz. A mode at <i>q</i> = (1, 1, −2)/" +
    d.n +
    " reaches <span>" +
    pad(d.frequency) +
    " THz</span>. The smallest qualifying supercell contains " +
    d.n +
    " primitive cells (" +
    d.atoms.length +
    " atoms). " +
    (r[6] === null
      ? "NAC inputs are absent."
      : "With NAC, neither sample crosses the threshold.");
  reset();
}
formulas.forEach((name, i) => {
  const b = document.createElement("button");
  b.textContent = name;
  b.onclick = () => select(i);
  $("#tabs").append(b);
});
select(0);

let page = 0,
  selection = [];
function filter(resetPage = true) {
  if (resetPage) page = 0;
  const nac = $("#nac").checked,
    k = $("#kind").value,
    term = $("#query").value.trim().toLowerCase();
  selection = rows
    .filter(
      (r) =>
        (!nac || r[6] !== null) &&
        (r[1] + " mp-" + r[0] + " " + (r[0] === 6340 ? "LiAlSi2O6" : ""))
          .toLowerCase()
          .includes(term),
    )
    .map((r) => {
      const a = r[nac ? 6 : 4],
        b = r[nac ? 7 : 5];
      return {
        r,
        a,
        b,
        label:
          a < -0.5
            ? b < -0.5
              ? "Both"
              : "Path only"
            : b < -0.5
              ? "Grid only"
              : "Neither",
      };
    })
    .filter((x) => !k || k === x.label)
    .sort((a, b) => Math.abs(b.a - b.b) - Math.abs(a.a - a.b));
  const size = 10,
    pages = Math.ceil(selection.length / size);
  $("#counts").textContent =
    selection.length +
    " records · " +
    ["Grid only", "Path only", "Both", "Neither"]
      .map((k) => k + " " + selection.filter((x) => x.label === k).length)
      .join("  ·  ");
  const table = $("#screen tbody");
  table.replaceChildren();
  for (const { r, a, b, label } of selection.slice(
    page * size,
    (page + 1) * size,
  )) {
    const row = table.insertRow(),
      link = document.createElement("a");
    link.href = "https://mdr.nims.go.jp/concern/datasets/" + r[3];
    link.textContent = r[1];
    link.title = r[2];
    row.insertCell().append(link);
    row.insertCell().textContent = r[0];
    for (const x of [a, b]) {
      const cell = row.insertCell();
      cell.textContent = pad(x);
      if (x < -0.5) cell.className = "hot";
    }
    row.insertCell().textContent = label;
    row.insertCell().textContent = r[6] !== null ? "Available" : "Missing";
  }
  $("#prev").disabled = !page;
  $("#next").disabled = page + 1 >= pages;
  $("#page").textContent = pages ? page + 1 + " / " + pages : "No matches";
}
for (const sel of ["#query", "#kind", "#nac"]) $(sel).oninput = () => filter();
$("#next").onclick = () => {
  page++;
  filter(false);
};
$("#prev").onclick = () => {
  page--;
  filter(false);
};
$("#csv").onclick = () => {
  const text = [
    "mp_id,formula,path_thz,grid_thz,outcome,nac_enabled,mdr",
    ...selection.map(({ r, a, b, label }) =>
      [
        r[0],
        '"' + r[1].replaceAll('"', '""') + '"',
        a,
        b,
        label,
        Number($("#nac").checked),
        r[3],
      ].join(","),
    ),
  ];
  save("offpath.csv", text.join("\n") + "\n", "text/csv");
};
filter();
