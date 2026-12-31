// The slider uses integer micro-THz². The index comes from interval checks,
// independently of line sampling and the rounding of the displayed frequencies.
(() => {
  const { points, seven, eight } = sectionData;
  const get = (id) => document.getElementById(id);
  const x = t => 52 + 472 * t / 0.2;
  const y = f => 137 - 87 * f;
  const nu = (i, delta) => {
    const [, lambda, gain] = points[i];
    const value = lambda + gain * delta;
    return Math.sign(value) * Math.sqrt(Math.abs(value));
  };
  const path = delta => points.map(([t], i) =>
    (i ? "L" : "M") + x(t).toFixed(2) + "," + y(nu(i, delta)).toFixed(2)
  ).join("");
  const svg = get("probe");
  const add = (name, attrs, text) => {
    const e = document.createElementNS(svg.namespaceURI, name);
    for (const [k,v] of Object.entries(attrs)) e.setAttribute(k, v);
    if (text) e.textContent = text;
    svg.appendChild(e);
    return e;
  };
  add("text",{x:52,y:16},"Signed frequency  (THz)");
  for (const f of [-1,-0.5,0,0.5,1]) {
    const color = f === -0.5 ? "#ac4425" : "#c9d4db";
    add("line",{x1:52,x2:524,y1:y(f),y2:y(f),stroke:color,
      "stroke-dasharray":f===-0.5 ? "6 4" : "none"});
    add("text",{x:41,y:y(f)+5,"text-anchor":"end"},String(f).replace("-", "−"));
  }
  for(const t of [0,0.05,0.1,0.15,0.2]) {
    add("text",{x:x(t),y:253,"text-anchor":"middle"}, t.toFixed(2));
  }
  add("text",{x:288,y:279,"text-anchor":"middle"},"q = t (1, 1, −2)");
  for(const k of [7,8]) {
    const a = x(1/k);
    add("line",{x1:a,x2:a,y1:30,y2:235,stroke:"#748697","stroke-dasharray":"2 3"});
    add("text",{x:a,y:21,"text-anchor":"middle"},"1/"+k);
  }
  add("path",{d:path(0),fill:"none",stroke:"#205585","stroke-width":3});
  const altered = add("path",{fill:"none",stroke:"#147668","stroke-width":2.7});
  const marks = [seven,eight].map(i=>add("circle",{
    cx:x(points[i][0]), r:5.1, fill:"#147668", stroke:"white","stroke-width":1.5
  }));
  function render() {
    const micro = Number(get("strength").value);
    const delta = micro / 1e6;
    get("delta").textContent = delta.toFixed(6)+" THz²";
    get("strength").setAttribute("aria-valuetext",get("delta").textContent);
    altered.setAttribute("d",path(delta));
    altered.setAttribute("stroke-dasharray",micro ? "none" : "7 6");
    [seven,eight].forEach((i,j)=>{
      const f=nu(i,delta);
      marks[j].setAttribute("cy",y(f));
      const display=f.toFixed(Math.abs(f+0.5)<0.001 ? 7 : 4).replace("-","−");
      get(j ? "eight" : "seven").textContent=display+" THz";
    });
    get("smallest").textContent = micro<658437 ? "7 cells" : "8 cells";
    document.querySelectorAll("[data-setting]").forEach(b =>
      b.setAttribute("aria-pressed",Number(b.dataset.setting)===micro));
  }
  get("strength").addEventListener("input", render);
  document.querySelectorAll("[data-setting]").forEach(b=>b.onclick=()=>{
    get("strength").value=b.dataset.setting;
    render();
  });
  render();
})();
