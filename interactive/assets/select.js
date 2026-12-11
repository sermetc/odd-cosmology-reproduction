// Plotly clickData selects a trace. Convert a click on empty axes into a seed too.
let down;
document.addEventListener("pointerdown", event => {
    down = event.target.closest("#portrait .nsewdrag") && [event.clientX, event.clientY];
}, true);
document.addEventListener("pointerup", event => {
    if (!down) return;
    const [x0, y0] = down;
    down = null;
    if (Math.hypot(event.clientX - x0, event.clientY - y0) > 4) return;
    const plot = document.querySelector("#portrait .js-plotly-plot");
    const axes = plot?.querySelector(".nsewdrag");
    if (!axes) return;
    const box = axes.getBoundingClientRect();
    const fx = (event.clientX - box.left) / box.width;
    const fy = (box.bottom - event.clientY) / box.height;
    if (fx < 0 || fx > 1 || fy < 0 || fy > 1) return;
    const [xl, xr] = plot._fullLayout.xaxis.range;
    const [yb, yt] = plot._fullLayout.yaxis.range;
    const x = xl + fx * (xr - xl), y = yb + fy * (yt - yb);
    if (x >= -1 && x <= 3.6 && y >= 0 && y <= 1.6)
        dash_clientside.set_props("seed", {data: [x, y]});
}, true);
