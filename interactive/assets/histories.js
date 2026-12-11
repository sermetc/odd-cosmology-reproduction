const byId = id => document.getElementById(id);
const palette = {velocity:"#1a47c8", zero:"#757e93", radiation:"#6838a8", dust:"#df3b2b",
    vacuum:"#0c8567", flux:"#c97a10", reference:"#757e93"};
const names = {velocity:"Velocity", zero:"GR velocity", radiation:"Radiation", dust:"Dust",
    vacuum:"Vacuum", flux:"Flux", reference:"GR dust"};
let data, requestId = 0;
const cursors = [];
const markers = [];
const hiddenSeries = new Set();

function svgElement(tag, attributes, parent, text) {
    const node = document.createElementNS("http://www.w3.org/2000/svg", tag);
    for (const [key, value] of Object.entries(attributes)) node.setAttribute(key, value);
    if (text !== undefined) node.textContent = text;
    parent.append(node);
    return node;
}

function scrub(index) {
    if (!data) return;
    byId("time").value = index;
    const x = 56 + index / (data.n.length - 1) * 400;
    for (const cursor of cursors) {
        cursor.setAttribute("x1", x);
        cursor.setAttribute("x2", x);
    }
    for (const {dot, key, project} of markers) {
        dot.setAttribute("cx", x);
        dot.setAttribute("cy", project(data[key][index]));
    }
    byId("readout").textContent = [
        ["N", data.n], ["x", data.velocity], ["Δφ", data.phi], ["Ωᵣ", data.radiation],
        ["Ωₘ", data.dust], ["ΩΛ", data.vacuum], ["Ωₕ", data.flux]
    ].map(([label, values]) => label + " = " + Number(values[index].toPrecision(4))).join(" · ");
}

function chart(title, keys) {
    const figure = document.createElement("figure");
    byId("histories").append(figure);
    const caption = document.createElement("figcaption");
    caption.textContent = title;
    figure.append(caption);
    const svg = svgElement("svg", {viewBox:"0 0 476 245",role:"img","aria-label":title}, figure);
    const values = keys.filter(k => !hiddenSeries.has(k)).flatMap(k => data[k]);
    let lo = Math.min(0, ...values), hi = Math.max(0, ...values);
    if (lo === hi) hi = lo + 1;
    const py = v => 202 - (v-lo) / (hi-lo) * 178;
    for (let i=0; i<=4; i++) {
        const v = lo + i*(hi-lo)/4, y = py(v);
        svgElement("line",{x1:56,x2:456,y1:y,y2:y,stroke:"#e0e3eb"},svg);
        svgElement("text",{x:51,y:y+4,"text-anchor":"end","font-size":11},svg,Number(v.toPrecision(3)));
    }
    for (const n of [-20,-12,-4,4,12])
        svgElement("text",{x:56+(n+20)*12.5,y:222,"text-anchor":"middle","font-size":12},svg,n);
    svgElement("text",{x:255,y:241,"text-anchor":"middle","font-size":12},svg,"Expansion N");
    const cursorLayer = svgElement("g", {"pointer-events":"none"}, svg);
    const legend = document.createElement("div");
    legend.className = "legend";
    figure.append(legend);
    for (const key of keys) {
        if (!hiddenSeries.has(key)) {
            const d = data[key].map((v,i) => (i ? "L" : "M") + (56+i*400/(data.n.length-1)).toFixed(2)+" "+py(v).toFixed(2)).join(" ");
            svgElement("path",{d,fill:"none",stroke:palette[key],"stroke-width":2.3,
                "stroke-dasharray":key==="reference" || key==="zero" ? "5 4":"none"},svg);
            const dot = svgElement("circle", {r:3.8,fill:palette[key],stroke:"white","stroke-width":1.5},cursorLayer);
            markers.push({dot, key, project:py});
        }
        const label = document.createElement("label"), toggle = document.createElement("input");
        toggle.type = "checkbox";
        toggle.checked = !hiddenSeries.has(key);
        toggle.onchange = () => {
            if (toggle.checked) hiddenSeries.delete(key); else hiddenSeries.add(key);
            draw();
        };
        label.append(toggle,names[key]); label.style.color=palette[key]; legend.append(label);
    }
    cursors.push(svgElement("line",{y1:24,y2:202,stroke:"#111318","stroke-dasharray":"3 3"},svg));
    svg.append(cursorLayer);
    svg.onpointermove = event => {
        const pt = new DOMPoint(event.clientX,event.clientY).matrixTransform(svg.getScreenCTM().inverse());
        scrub(Math.round(Math.max(0,Math.min(1,(pt.x-56)/400))*(data.n.length-1)));
    };
}

function draw() {
    byId("histories").replaceChildren();
    cursors.length=0;
    markers.length=0;
    chart("Dilaton velocity x", ["velocity","zero"]);
    chart("Density parameters Ω", ["radiation","dust","vacuum","flux","reference"]);
    scrub(Number(byId("time").value));
}

async function updateHistory() {
    const id = ++requestId;
    byId("history-status").textContent = "Computing trajectory…";
    try {
        const response = await fetch("/api/history?" + new URLSearchParams({x:byId("velocity").value,h:byId("flux").value}));
        const result = await response.json();
        if (id !== requestId) return;
        if (!response.ok) throw new Error(result.error || "Could not compute this trajectory.");
        data=result;
        data.zero=data.n.map(() => 0);
        byId("time").disabled=false;
        byId("history-status").textContent="";
        draw();
    } catch (error) {
        if (id !== requestId) return;
        data=null;
        byId("history-status").textContent=error.message;
        byId("histories").replaceChildren(); byId("readout").textContent=""; byId("time").disabled=true;
    }
}

for (const tab of document.querySelectorAll("[data-view]")) tab.onclick=() => {
    for (const other of document.querySelectorAll("[data-view]")) {
        const active=other===tab;
        other.setAttribute("aria-pressed", active);
        byId(other.dataset.view).hidden=!active;
    }
    if(tab.dataset.view==="history" && !data) updateHistory();
};
// Keep the 0.05-spaced slider strictly inside the chosen physical sheet.
function constrainVelocity() {
    const slider = byId("velocity");
    const previous = Number(slider.value);
    const lowerEdge = (3 - Math.sqrt(3 + 6 * Number(byId("flux").value))) / 2;
    const upper = byId("sheet").value === "upper";
    const min = upper ? (Math.floor((3 - lowerEdge) * 20) + 1) / 20 : -3;
    const max = upper ? 4 : (Math.ceil(lowerEdge * 20) - 1) / 20;
    slider.max = max;
    slider.min = min;
    slider.value = Math.max(min, Math.min(max, previous));
    slider.nextElementSibling.value = Number(slider.value).toFixed(2);
}

let refreshTimer;
function scheduleHistory() {
    // Invalidate any outstanding response as soon as the inputs change.
    ++requestId;
    clearTimeout(refreshTimer);
    byId("history-status").textContent = "Computing trajectory…";
    refreshTimer = setTimeout(updateHistory, 100);
}

byId("sheet").onchange = () => {
    constrainVelocity();
    scheduleHistory();
};
for (const name of ["velocity", "flux"]) {
    const slider = byId(name);
    slider.oninput = () => {
        slider.nextElementSibling.value = Number(slider.value).toFixed(2);
        if (name === "flux") constrainVelocity();
        scheduleHistory();
    };
}
byId("time").oninput = event => scrub(Number(event.target.value));
