"use strict";

const form = document.querySelector("#conditions");
const controls = [...form.querySelectorAll("input")];
const runButton = document.querySelector("#run");
const status = document.querySelector("#status");
const tabs = [...document.querySelectorAll("[role=tab]")];
const axes = [["front", "Front left", "#54c5ff"], ["rear", "Rear left", "#ff826b"]];
const snapshot = document.querySelector("#pneumovis-data").textContent.trim();
const points = new Intl.NumberFormat("en", { maximumFractionDigits: 2 });
const chartIds = ["left-chart", "right-chart"];
const millimetres = 1000;
let result;
let current = "forces";
let generation = 0;

function setStatus(message, error = false) {
  status.textContent = message;
  status.classList.toggle("error", error);
}

function format(value) {
  return Number.isFinite(value) ? points.format(value) : "—";
}

function metric(id, value, unit) {
  const element = document.querySelector(id);
  element.textContent = format(value);
  const suffix = document.createElement("small");
  suffix.textContent = unit;
  element.append(suffix);
}

function stiffnessAt(groups, load) {
  return groups.cfy.find(point => Math.abs(point[0] / 1000 - load) < 1e-8)?.[1];
}

function summary(data) {
  const { settings: s, curves } = data;
  const label = data.model === "pneumos" ? "Pneumos" : `Pneumos ${data.model[0].toUpperCase() + data.model.slice(1)}`;
  document.querySelector("#model").textContent = label;
  document.querySelector("#run-conditions").textContent =
    `${data.setup} · ${s.psi} psi · ${s.speed} km/h · 80 °C entry tread · ${s.load} kN · ${s.camber}° camber`;
  for (const [axle] of axes) {
    metric(`#${axle}-cfy`, stiffnessAt(curves[axle], s.load) / 1000, "kN/deg");
    metric(`#${axle}-area`, curves[axle].patch[0][0] * 10000, "cm²");
  }
}

function traces(data, key, xScale = 1, yScale = 1, options = {}) {
  return axes.flatMap(([axle, name, color]) => {
    const rows = data.curves[axle][key];
    if (!rows?.length) return [];
    const ordered = key === "section" || key === "mould"
      ? meridianOrder(rows)
      : [...rows].sort((a, b) => a[0] - b[0]);
    return [{
      x: ordered.map(r => r[0] * xScale),
      y: ordered.map(r => r[1] === null ? null : r[1] * yScale),
      customdata: ordered.map(r => [r[2], r[3]]),
      mode: "lines",
      name,
      line: { color, width: 2.6 },
      connectgaps: false,
      ...options,
    }];
  });
}

function meridianOrder(rows) {
  // The Rust export walks from crown centre to bead on each half.
  // Reverse the left half and join at the shared crown centre.
  const half = rows.length / 2;
  return rows.slice(0, half).reverse().concat(rows.slice(half + 1));
}

function outline(data) {
  return axes.map(([axle, name, color]) => {
    const rows = data.curves[axle].outline.filter(row => row[1] !== null).sort((a,b) => a[0] - b[0]);
    const upper = rows.map(([y, chord]) => [y * 1000, chord * 500]);
    const lower = [...upper].reverse().map(([y,x]) => [y,-x]);
    const rim = [...upper, ...lower, upper[0]];
    return {
      x: rim.map(p => p[0]), y: rim.map(p => p[1]), mode: "lines",
      name, line: {color, width: 2}, fill: "toself",
      fillcolor: axle === "front" ? "rgba(84,197,255,.11)" : "rgba(255,130,107,.10)",
      hovertemplate: "y %{x:.1f} mm<br>x %{y:.1f} mm<extra>%{fullData.name}</extra>",
    };
  });
}

function chart(id, title, xlabel, ylabel, series, options = {}) {
  const element = document.querySelector(`#${id}`);
  element.setAttribute("aria-label", title);
  if (!series.length) {
    Plotly.purge(element);
    element.textContent = "This setup uses a prescribed crown. A natural section is available with Forma.";
    return;
  }
  if (!element.classList.contains("js-plotly-plot")) element.textContent = "";
  const line = { gridcolor: "#283545", zerolinecolor: "#526277", linecolor: "#415166", automargin: true, fixedrange: false };
  return Plotly.react(element, series, {
    paper_bgcolor: "#151c25", plot_bgcolor: "#151c25",
    font: { family: "Inter, system-ui, sans-serif", color: "#aab9cc", size: 12 },
    title: { text: title, x: .035, xanchor: "left", font: { size: 17, color: "#eef4fc" } },
    autosize: true, margin: { l: 61, r: 20, t: 53, b: 57 },
    xaxis: { ...line, title: xlabel, ...options.x },
    yaxis: { ...line, title: ylabel, ...options.y },
    legend: { orientation: "h", y: 1.06, x: 1, xanchor: "right", font: { size: 10 } },
    showlegend: false, hovermode: options.equal ? "closest" : "x unified",
    hoverlabel: { bgcolor: "#222f3e", bordercolor: "#4b6077", font: { color: "#eef4fc" } },
    annotations: options.annotations || [],
  }, { responsive: true, displaylogo: false, scrollZoom: false,
       modeBarButtonsToRemove: ["select2d", "lasso2d"], toImageButtonOptions: { filename: `pneumovis-${current}` } });
}

function render() {
  if (!result) return;
  const n = document.querySelector("#view-note");
  const [left, right] = chartIds;
  const throttle = {
    hovertemplate: "%{y:.2f} kN<br>Cross force %{customdata[0]:.1f} N<br>Mz %{customdata[1]:.1f} N·m<extra>%{fullData.name}</extra>",
  };
  const settings = result.settings;
  if (current === "forces") {
    n.textContent = "Lateral sweep solves Fx = 0. Longitudinal sweep imposes wheel-speed slip at zero steering angle.";
    chart(left, "Lateral force", "Slip angle [°]", "Fy [kN]", traces(result, "fy", 1, .001, throttle));
    chart(right, "Longitudinal force", "Slip ratio [%]", "Fx [kN]", traces(result, "fx", 1, .001, throttle));
  } else if (current === "stiffness") {
    n.textContent = "Free rolling, centred ±0.5° slopes. Cfy uses zero camber. Hfy uses zero steering slip.";
    chart(left, "Cornering stiffness", "Normal load [kN]", "Cfy [kN/deg]", traces(result, "cfy", .001, .001));
    chart(right, "Camber stiffness", "Normal load [kN]", "Hfy [N/deg]", traces(result, "hfy", .001));
  } else if (current === "geometry") {
    n.textContent = "Solid lines show inflated meridians. Dashed lines show mould geometry. The loaded-radius plot uses the configured vertical law.";
    chart(left, "Tyre cross section", "Lateral position [mm]", "Radius [mm]",
          [...traces(result, "section", millimetres, millimetres),
           ...traces(result, "mould", millimetres, millimetres, { opacity: .5, line: { dash: "dot", width: 1.6 } }).map(t => ({
             ...t, line: { ...t.line, color: axes.find(a => a[1] === t.name)[2] },
           }))],
          { equal: true, y: { scaleanchor: "x", scaleratio: 1 } });
    chart(right, "Loaded radius", "Centre height [mm]", "Elastic normal load [kN]", traces(result, "vertical", 1000, .001));
  } else {
    n.textContent = `Free-rolling footprint at ${settings.patch_alpha}° slip and ${settings.camber}° camber. Pressure is sampled at each lateral row centre.`;
    chart(left, "Contact footprints", "Lateral y [mm]", "Longitudinal x [mm]", outline(result),
          { equal: true, y: { scaleanchor: "x", scaleratio: 1 } });
    chart(right, "Mid-chord contact pressure", "Lateral y [mm]", "Pressure [kPa]",
          traces(result, "pressure", 1000, .001, {
            mode: "lines+markers",
            hovertemplate: "Mid-chord %{y:.1f} kPa<br>Row mean %{customdata[0]:.0f} Pa<extra>%{fullData.name}</extra>",
          }));
  }
}

function update(data) {
  result = data;
  summary(data);
  render();
  document.querySelector("#download").disabled = false;
}

function select(tab) {
  if (current === tab.dataset.view) return;
  for (const element of tabs) {
    const active = element === tab;
    element.setAttribute("aria-selected", active);
    element.tabIndex = active ? 0 : -1;
  }
  current = tab.dataset.view;
  document.querySelector("#view").setAttribute("aria-labelledby", tab.id);
  render();
}
for (const [i, tab] of tabs.entries()) {
  tab.addEventListener("click", () => select(tab));
  tab.addEventListener("keydown", event => {
    const move = { ArrowLeft: i - 1, ArrowRight: i + 1, Home: 0, End: tabs.length - 1 }[event.key];
    if (move === undefined) return;
    event.preventDefault();
    const next = tabs[(move + tabs.length) % tabs.length];
    select(next);
    next.focus();
  });
}

async function run() {
  const id = ++generation;
  runButton.disabled = true;
  runButton.firstChild.textContent = "Running… ";
  setStatus("Solving front and rear equilibrium.");
  const values = Object.fromEntries(controls.map(control => [control.name, control.valueAsNumber]));
  try {
    const response = await fetch("/api/run", {
      method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(values),
    });
    const data = await response.json();
    if (!response.ok) throw new Error(data.error || "The tyre sweep failed");
    if (id !== generation) return;
    update(data);
    setStatus(data.gaps ? `${data.gaps} unresolved samples are shown as gaps.` : "Sweep complete.");
  } catch (error) {
    if (id === generation) setStatus(error.message, true);
  } finally {
    if (id === generation) {
      runButton.disabled = false;
      runButton.firstChild.textContent = "Run tyre sweep ";
    }
  }
}
form.addEventListener("submit", event => {
  event.preventDefault();
  if (!snapshot && form.reportValidity()) run();
});
document.querySelector("#reset").addEventListener("click", () => form.reset());
document.querySelector("#download").addEventListener("click", () => {
  if (!result) return;
  const rows = ["axle,series,x,y,a,b"];
  for (const [axle, groups] of Object.entries(result.curves)) {
    for (const [kind, values] of Object.entries(groups)) {
      rows.push(...values.map(value => [axle, kind, ...value].join(",")));
    }
  }
  const url = URL.createObjectURL(new Blob([rows.join("\n")], { type: "text/csv" }));
  const link = document.createElement("a");
  link.href = url;
  link.download = "pneumovis-tyre-sweep.csv";
  link.click();
  setTimeout(() => URL.revokeObjectURL(url), 3000);
});

if (snapshot) {
  const data = JSON.parse(snapshot);
  for (const control of controls) {
    control.value = data.settings[control.name];
    control.disabled = true;
  }
  runButton.disabled = true;
  document.querySelector("#reset").disabled = true;
  document.querySelector("#connection").textContent = "Offline snapshot";
  update(data);
  setStatus(data.gaps ? `${data.gaps} unresolved samples. Launch PneumoVis to run a new sweep.` : "Launch PneumoVis locally to change test conditions.");
} else {
  document.querySelector("#connection").textContent = "Live Rust";
  run();
}
