/* Adapted from the authors’ stringy-gravity SVG phase portraits. */
(function () {
  const SVG_NS = "http://www.w3.org/2000/svg";
  const SQRT3 = Math.sqrt(3);
  const X_MINUS = (3 - SQRT3) / 2;
  const X_PLUS = (3 + SQRT3) / 2;

  const C = {
    ink: "#111318",
    muted: "#6C7280",
    klein: "#1A47C8",
    vermilion: "#DF3B2B",
    emerald: "#0C8567",
    amber: "#C97A10",
    violet: "#6838A8",
    grid: "#EFF0F5",
    stream: "#ADB4C4",
    arrow: "#757E93",
    shade: "#F3F5FA",
  };

  function el(tag, attrs = {}, parent = null) {
    const node = document.createElementNS(SVG_NS, tag);
    for (const [k, v] of Object.entries(attrs)) node.setAttribute(k, v);
    if (parent) parent.appendChild(node);
    return node;
  }

  function txt(content, attrs = {}, parent = null) {
    const node = el("text", attrs, parent);
    node.textContent = content;
    return node;
  }

  function makeScales(xlim, ylim, pad, W, H) {
    const sx = (x) => pad.l + ((x - xlim[0]) / (xlim[1] - xlim[0])) * (W - pad.l - pad.r);
    const sy = (y) => H - pad.b - ((y - ylim[0]) / (ylim[1] - ylim[0])) * (H - pad.t - pad.b);
    const invX = (px) => xlim[0] + ((px - pad.l) / (W - pad.l - pad.r)) * (xlim[1] - xlim[0]);
    const invY = (py) => ylim[0] + ((H - pad.b - py) / (H - pad.t - pad.b)) * (ylim[1] - ylim[0]);
    return { sx, sy, invX, invY };
  }

  function svgPointFromEvent(svg, evt) {
    const pt = svg.createSVGPoint();
    const src = (evt.touches && evt.touches[0]) || (evt.changedTouches && evt.changedTouches[0]) || evt;
    pt.x = src.clientX;
    pt.y = src.clientY;
    const ctm = svg.getScreenCTM();
    if (!ctm) return { x: 0, y: 0 };
    return pt.matrixTransform(ctm.inverse());
  }

  function pathFromPts(pts, sx, sy) {
    if (!pts || pts.length < 2) return "";
    let d = `M ${sx(pts[0][0]).toFixed(2)} ${sy(pts[0][1]).toFixed(2)}`;
    for (let i = 1; i < pts.length; i++) {
      d += ` L ${sx(pts[i][0]).toFixed(2)} ${sy(pts[i][1]).toFixed(2)}`;
    }
    return d;
  }

  function addFlowParticle(pathD, color, durSec, beginSec, radius, parent, opacity = 0.9) {
    if (!pathD) return;
    const dot = el("circle", { r: radius, fill: color, opacity }, parent);
    el("animateMotion", { dur: `${durSec}s`, begin: `${beginSec}s`, repeatCount: "indefinite", path: pathD, calcMode: "linear" }, dot);
    el("animate", {
      attributeName: "opacity",
      values: `0;${opacity};${opacity};0`,
      keyTimes: "0;0.12;0.86;1",
      dur: `${durSec}s`, begin: `${beginSec}s`, repeatCount: "indefinite",
    }, dot);
    return dot;
  }

  function drawMidArrow(pts, sx, sy, color, parent, frac = 0.5, size = 5.2) {
    if (!pts || pts.length < 5) return;
    const idx = Math.max(1, Math.min(pts.length - 2, Math.floor(pts.length * frac)));
    const x1 = sx(pts[idx - 1][0]), y1 = sy(pts[idx - 1][1]);
    const x2 = sx(pts[idx + 1][0]), y2 = sy(pts[idx + 1][1]);
    const dx = x2 - x1, dy = y2 - y1;
    const len = Math.hypot(dx, dy);
    if (len < 1e-3) return;
    const ux = dx / len, uy = dy / len;
    const px = sx(pts[idx][0]), py = sy(pts[idx][1]);
    const tipX = px + ux * size * 0.6, tipY = py + uy * size * 0.6;
    const baseX = px - ux * size * 0.8, baseY = py - uy * size * 0.8;
    const wx = -uy * size * 0.55, wy = ux * size * 0.55;
    el("path", {
      d: `M ${tipX.toFixed(1)} ${tipY.toFixed(1)} L ${(baseX + wx).toFixed(1)} ${(baseY + wy).toFixed(1)} L ${(baseX - wx).toFixed(1)} ${(baseY - wy).toFixed(1)} Z`,
      fill: color
    }, parent);
  }

  function drawOpenAxes(svg, pad, W, H) {
    el("line", { x1: pad.l, y1: pad.t, x2: pad.l, y2: H - pad.b, stroke: C.ink, "stroke-width": 1.3 }, svg);
    el("line", { x1: pad.l, y1: H - pad.b, x2: W - pad.r, y2: H - pad.b, stroke: C.ink, "stroke-width": 1.3 }, svg);
  }

  function attachTooltip(container, targetNode, htmlContent) {
    let tip = container.querySelector(".svg-tooltip");
    if (!tip) {
      tip = document.createElement("div");
      tip.className = "svg-tooltip";
      container.appendChild(tip);
    }
    targetNode.style.cursor = "pointer";
    targetNode.addEventListener("mouseenter", (e) => {
      tip.innerHTML = htmlContent;
      tip.classList.add("visible");
      const rect = container.getBoundingClientRect();
      tip.style.left = Math.min(rect.width - 235, Math.max(8, e.clientX - rect.left + 12)) + "px";
      tip.style.top = Math.max(8, e.clientY - rect.top - 58) + "px";
    });
    targetNode.addEventListener("mouseleave", () => tip.classList.remove("visible"));
  }

  function drawEq(cx, cy, type, label, pos, parent, container, tipHtml) {
    const g = el("g", { class: "eq-node" }, parent);
    el("circle", { cx, cy, r: 15, fill: "transparent" }, g);
    if (type === "sink") {
      el("circle", { cx, cy, r: 6.8, fill: C.emerald, stroke: "#FFFFFF", "stroke-width": 2.2 }, g);
    } else if (type === "saddle") {
      el("circle", { cx, cy, r: 6.8, fill: "#FFFFFF", stroke: C.amber, "stroke-width": 2.8 }, g);
    } else if (type === "source-plane") {
      const r = 7.5;
      el("path", { d: `M ${cx} ${cy - r} L ${cx + r} ${cy} L ${cx} ${cy + r} L ${cx - r} ${cy} Z`, fill: C.vermilion, stroke: "#FFFFFF", "stroke-width": 1.8 }, g);
    } else if (type === "unphysical") {
      const r = 5.4;
      el("path", { d: `M ${cx - r} ${cy - r} L ${cx + r} ${cy + r} M ${cx + r} ${cy - r} L ${cx - r} ${cy + r}`, stroke: C.vermilion, "stroke-width": 2.6, "stroke-linecap": "round" }, g);
    }
    if (label) {
      txt(label, {
        x: cx + (pos.dx || 0), y: cy + (pos.dy || -13),
        "text-anchor": pos.anchor || "middle", "font-size": pos.size || 13.5, "font-weight": 700,
        stroke: "#FFFFFF", "stroke-width": 4.2, "paint-order": "stroke",
        fill: pos.color || C.ink
      }, g);
    }
    if (tipHtml && container) attachTooltip(container, g, tipHtml);
  }

  function animateStrokeReveal(pathEl, durMs = 950) {
    if (!pathEl || typeof pathEl.getTotalLength !== "function") return;
    const len = pathEl.getTotalLength();
    if (!len || !isFinite(len)) return;
    pathEl.style.transition = "none";
    pathEl.style.strokeDasharray = `${len.toFixed(1)}`;
    pathEl.style.strokeDashoffset = `${len.toFixed(1)}`;
    pathEl.getBoundingClientRect();
    pathEl.style.transition = `stroke-dashoffset ${durMs}ms cubic-bezier(0.22, 1, 0.36, 1)`;
    pathEl.style.strokeDashoffset = "0";
  }

  function ensureHud(container) {
    let hud = container.querySelector(".lab-hud");
    if (!hud) {
      hud = document.createElement("div");
      hud.className = "lab-hud";
      container.appendChild(hud);
    }
    return hud;
  }

  /* ========================================================================
     EXACT RK4 INTEGRATORS FOR LIVE PHASE-SPACE SANDBOXES
     ======================================================================== */
  function baseRHS(x, oh) {
    const Hcal = 4 * oh - 1 - 2 * x + (4 / 3) * x * x;
    return [
      6 * oh - 3 * x + 2 * x * x - x * Hcal,
      -2 * (3 + Hcal) * oh,
    ];
  }

  function lambdaRHS(x, ol) {
    const Hcal = ol - 1 - 2 * x + (4 / 3) * x * x;
    return [
      -3 * x + 2 * x * x - x * Hcal,
      (-2 * x - 2 * Hcal) * ol,
    ];
  }

  function lambda3DRHS(x, ol, oh) {
    const Hcal = 4 * oh + ol - 1 - 2 * x + (4 / 3) * x * x;
    return [
      6 * oh - 3 * x + 2 * x * x - x * Hcal,
      (-2 * x - 2 * Hcal) * ol,
      -2 * (3 + Hcal) * oh,
    ];
  }

  function integrate2D(rhs, x0, y0, dir, xlim, ylim, stopPts, maxSteps = 260, ds = 0.028) {
    const pts = [[x0, y0]];
    let x = x0, y = y0;
    let reached = null;
    const margin = 0.06;

    function normVec(px, py) {
      const [vx, vy] = rhs(px, py);
      const n = Math.hypot(vx, vy);
      if (n < 1e-6) return [0, 0, n];
      return [(dir * vx) / n, (dir * vy) / n, n];
    }

    for (let i = 0; i < maxSteps; i++) {
      const [k1x, k1y, n1] = normVec(x, y);
      if (n1 < 1e-5) break;
      const [k2x, k2y] = normVec(x + 0.5 * ds * k1x, y + 0.5 * ds * k1y);
      const [k3x, k3y] = normVec(x + 0.5 * ds * k2x, y + 0.5 * ds * k2y);
      const [k4x, k4y] = normVec(x + ds * k3x, y + ds * k3y);
      x += (ds / 6) * (k1x + 2 * k2x + 2 * k3x + k4x);
      y += (ds / 6) * (k1y + 2 * k2y + 2 * k3y + k4y);

      if (!isFinite(x) || !isFinite(y)) break;
      pts.push([x, y]);

      for (const sp of stopPts) {
        if (Math.hypot(x - sp.x, y - sp.y) < (sp.r || 0.042)) {
          // Stop on entering the equilibrium neighborhood.
          reached = sp;
          return { pts, reached };
        }
      }

      if (x < xlim[0] - margin || x > xlim[1] + margin || y < ylim[0] - margin || y > ylim[1] + margin) {
        break;
      }
    }
    return { pts, reached };
  }

  function integrate3D(x0, ol0, oh0, xlim, ylim, maxSteps = 340, ds = 0.025) {
    const pts = [[x0, ol0, oh0]];
    let x = x0, ol = ol0, oh = oh0;
    function normVec(px, pol, poh) {
      const [vx, vol, voh] = lambda3DRHS(px, pol, poh);
      const n = Math.hypot(vx, vol, voh);
      if (n < 1e-6) return [0, 0, 0, n];
      return [vx / n, vol / n, voh / n, n];
    }
    for (let i = 0; i < maxSteps; i++) {
      const [k1x, k1l, k1h, n1] = normVec(x, ol, oh);
      if (n1 < 1e-5) break;
      const [k2x, k2l, k2h] = normVec(x + 0.5 * ds * k1x, ol + 0.5 * ds * k1l, oh + 0.5 * ds * k1h);
      const [k3x, k3l, k3h] = normVec(x + 0.5 * ds * k2x, ol + 0.5 * ds * k2l, oh + 0.5 * ds * k2h);
      const [k4x, k4l, k4h] = normVec(x + ds * k3x, ol + ds * k3l, oh + ds * k3h);
      x += (ds / 6) * (k1x + 2 * k2x + 2 * k3x + k4x);
      ol += (ds / 6) * (k1l + 2 * k2l + 2 * k3l + k4l);
      oh = Math.max(0, oh + (ds / 6) * (k1h + 2 * k2h + 2 * k3h + k4h));
      if (!isFinite(x) || !isFinite(ol) || !isFinite(oh)) break;
      pts.push([x, ol, oh]);
      if (Math.hypot(x - 0, ol - 1) < 0.03 && oh < 0.01) {
        pts.push([0, 1, 0]);
        break;
      }
      if (x < xlim[0] - 0.1 || x > xlim[1] + 0.1 || ol < ylim[0] - 0.1 || ol > ylim[1] + 0.1) break;
    }
    return pts;
  }

  /* ========================================================================
     0. Light Mist Architectural Cover Kinetic Phase Field + Subtle Parallax
     ======================================================================== */
  function drawRegionBadge(cx, cy, title, sub, color, bgFill, parent) {
    const g = el("g", {}, parent);
    const w = sub ? 94 : 62;
    const h = sub ? 34 : 22;
    el("rect", {
      x: cx - w / 2, y: cy - h / 2, width: w, height: h, rx: 4,
      fill: bgFill, stroke: color, "stroke-width": 1, "stroke-opacity": "0.28"
    }, g);
    txt(title, {
      x: cx, y: sub ? cy - 2 : cy + 4, "text-anchor": "middle",
      "font-size": 10.5, "font-weight": 700, "letter-spacing": "0.08em",
      "font-family": "var(--font-mono)", fill: color
    }, g);
    if (sub) {
      txt(sub, {
        x: cx, y: cy + 12, "text-anchor": "middle",
        "font-size": 10.5, "font-weight": 600, fill: color, opacity: "0.85"
      }, g);
    }
  }

  function drawOpenClosedRegions(plotG, xlim, ymax, sx, sy, badgePositions) {
    const disc = Math.sqrt(1 + (2 / 3) * (ymax - 1));
    const xL = 1.5 - 1.5 * disc;
    const xR = 1.5 + 1.5 * disc;
    const nSteps = 44;

    const leftBranch = [];
    for (let i = 0; i <= nSteps; i++) {
      const xv = xL + (X_MINUS - xL) * (i / nSteps);
      leftBranch.push([xv, Math.max(0, 1 - 2 * xv + (2 / 3) * xv * xv)]);
    }
    const rightBranch = [];
    for (let i = 0; i <= nSteps; i++) {
      const xv = X_PLUS + (xR - X_PLUS) * (i / nSteps);
      rightBranch.push([xv, Math.max(0, 1 - 2 * xv + (2 / 3) * xv * xv)]);
    }

    const closedPts = [...leftBranch, ...rightBranch, [xL, ymax]];
    el("path", { d: pathFromPts(closedPts, sx, sy) + " Z", fill: "rgba(26, 71, 200, 0.055)", stroke: "none" }, plotG);

    const openLeftPts = [[xlim[0], 0], [X_MINUS, 0], ...leftBranch.slice().reverse(), [xlim[0], ymax]];
    el("path", { d: pathFromPts(openLeftPts, sx, sy) + " Z", fill: "rgba(12, 133, 103, 0.055)", stroke: "none" }, plotG);

    const openRightPts = [[X_PLUS, 0], [xlim[1], 0], [xlim[1], ymax], ...rightBranch.slice().reverse()];
    el("path", { d: pathFromPts(openRightPts, sx, sy) + " Z", fill: "rgba(12, 133, 103, 0.055)", stroke: "none" }, plotG);

    if (badgePositions.closed) {
      drawRegionBadge(sx(badgePositions.closed[0]), sy(badgePositions.closed[1]), "CLOSED", "Ωₖ < 0", C.klein, "rgba(255,255,255,0.82)", plotG);
    }
    if (badgePositions.openL) {
      drawRegionBadge(sx(badgePositions.openL[0]), sy(badgePositions.openL[1]), "OPEN", "Ωₖ > 0", C.emerald, "rgba(255,255,255,0.82)", plotG);
    }
    if (badgePositions.openR) {
      drawRegionBadge(sx(badgePositions.openR[0]), sy(badgePositions.openR[1]), "OPEN", "Ωₖ > 0", C.emerald, "rgba(255,255,255,0.82)", plotG);
    }
  }

  function addSpotlight(spotId, cx, cy, color, parent) {
    const g = el("g", { id: spotId, class: "v2-spot" }, parent);
    el("circle", { cx, cy, r: 22, fill: color, opacity: "0.12" }, g);
    el("circle", { cx, cy, r: 16, fill: "none", stroke: color, "stroke-width": 1.8, "stroke-dasharray": "4 3" }, g);
    el("circle", { cx, cy, r: 18, fill: "none", stroke: color, "stroke-width": 2.0, class: "flux-pulse-ring" }, g);
    return g;
  }

  function renderFig1a(id) {
    const container = document.getElementById(id);
    if (!container || !window.PLOT_DATA) return;
    container.classList.add("is-clickable-plane");
    const data = window.PLOT_DATA.fig1a;
    const W = 680, H = 475;
    const pad = { l: 56, r: 16, t: 12, b: 48 };
    const { sx, sy, invX, invY } = makeScales(data.xlim, data.ylim, pad, W, H);
    const svg = el("svg", { viewBox: `0 0 ${W} ${H}` }, container);
    const defs = el("defs", {}, svg);
    const clip = el("clipPath", { id: "v2-clip-1a" }, defs);
    el("rect", { x: pad.l, y: pad.t, width: W - pad.l - pad.r, height: H - pad.t - pad.b }, clip);

    const pat = el("pattern", { id: "v2-hatch", width: 8, height: 8, patternUnits: "userSpaceOnUse", patternTransform: "rotate(45)" }, defs);
    el("rect", { width: 8, height: 8, fill: "#FEF3F2" }, pat);
    el("line", { x1: 0, y1: 0, x2: 0, y2: 8, stroke: "#F6D4D0", "stroke-width": 1.5 }, pat);

    const plotG = el("g", { "clip-path": "url(#v2-clip-1a)" }, svg);
    drawOpenClosedRegions(plotG, data.xlim, data.ylim[1], sx, sy, {
      closed: [1.5, 1.18],
      openL: [-0.52, 0.52],
      openR: [3.16, 0.42],
    });
    el("rect", { x: pad.l, y: sy(0), width: W - pad.l - pad.r, height: sy(data.ylim[0]) - sy(0), fill: "url(#v2-hatch)" }, plotG);

    [-0.5, 0, 0.5, 1.0, 1.5].forEach((yv) => {
      el("line", { x1: pad.l, y1: sy(yv), x2: W - pad.r, y2: sy(yv), stroke: yv === 0 ? "#8F96A6" : C.grid, "stroke-width": yv === 0 ? 1.5 : 1 }, plotG);
    });

    // Stage 2 layer: unphysical
    const unphysLayer = el("g", { id: "v2-1a-unphys", class: "v2-build-layer" }, plotG);
    const unphysDecor = el("g", { class: "v2-delayed-decor" }, unphysLayer);
    data.lines_unphys.forEach((pts, i) => {
      el("path", { d: pathFromPts(pts, sx, sy), fill: "none", stroke: "#E5BEBA", "stroke-width": 1.25, class: "v2-stream-path", "data-delay": (i * 0.08).toFixed(2) }, unphysLayer);
      drawMidArrow(pts, sx, sy, "#D29B95", unphysDecor, 0.5, 4.4);
    });
    addSpotlight("spot-unphys", sx(1), sy(-1 / 3), C.vermilion, unphysLayer);
    drawEq(sx(1), sy(-1 / 3), "unphysical", "(1, −1/3)", { dx: 13, dy: 5, anchor: "start", size: 12, color: C.vermilion }, unphysLayer, container, `<strong>Unphysical Source</strong><br/>x=1, Ωₕ=−1/3 · Eigenvalues: +2, +4`);

    // Stage 1 layer: physical flow
    const flowLayer = el("g", { id: "v2-1a-flow", class: "v2-build-layer" }, plotG);
    const flowDecor = el("g", { class: "v2-delayed-decor" }, flowLayer);
    const sortedPhys = data.lines_phys.slice().sort((a, b) => a[0][0] - b[0][0]);
    sortedPhys.forEach((pts, i) => {
      const d = pathFromPts(pts, sx, sy);
      const delaySec = (i / Math.max(1, sortedPhys.length - 1)) * 1.15;
      el("path", { d, fill: "none", stroke: C.stream, "stroke-width": 1.4, class: "v2-stream-path", "data-delay": delaySec.toFixed(2) }, flowLayer);
      drawMidArrow(pts, sx, sy, C.arrow, flowDecor, 0.48, 4.8);
      if (i % 3 === 0 && pts.length > 10) {
        const endX = pts[pts.length - 1][0];
        addFlowParticle(d, endX < 1.2 ? C.klein : C.emerald, 4.8 + (i % 3) * 0.9, (i * 0.55) % 4.0, 3.3, flowDecor, 0.86);
      }
    });

    // Stage 0: flat parabola
    el("path", { d: pathFromPts(data.flat_curve, sx, sy), fill: "none", stroke: C.klein, "stroke-width": 2.8, "stroke-dasharray": "8 5", class: "anim-sweep" }, plotG);
    txt("FLAT  Ωₖ = 0", { x: sx(0.28), y: sy(1.32), "font-size": 12.5, "font-weight": 700, fill: C.klein, stroke: "#FFFFFF", "stroke-width": 4, "paint-order": "stroke" }, plotG);
    txt("Ωₕ < 0  (imaginary flux)", { x: sx(-0.88), y: sy(-0.42), "font-size": 12.5, "font-weight": 600, fill: C.vermilion }, plotG);

    // Interactive User-Launched Orbits Layer + Hover Tangent Probe!
    const userOrbitsG = el("g", { id: "v5-1a-user-orbits" }, plotG);
    const hoverProbeG = el("g", { opacity: "0", style: "pointer-events:none; transition: opacity 0.15s ease;" }, plotG);
    const probeArrow = el("line", { stroke: C.klein, "stroke-width": 2.2, "stroke-linecap": "round" }, hoverProbeG);
    const probeHead = el("path", { fill: C.klein }, hoverProbeG);
    const probeDot = el("circle", { r: 3.5, fill: "#FFFFFF", stroke: C.klein, "stroke-width": 2 }, hoverProbeG);

    addSpotlight("spot-B1", sx(0), sy(0), C.emerald, plotG);
    addSpotlight("spot-B2", sx(X_MINUS), sy(0), C.amber, plotG);
    addSpotlight("spot-B3", sx(X_PLUS), sy(0), C.emerald, plotG);

    // Stage 3: Remark 1 flux arrow
    const fluxLayer = el("g", { id: "v2-1a-flux", class: "v2-build-layer" }, plotG);
    const fluxDecor = el("g", { class: "v2-delayed-decor" }, fluxLayer);
    fluxDecor.style.transitionDelay = "0.75s";
    const bx = sx(X_MINUS), by = sy(0);
    el("circle", { cx: bx, cy: by, r: 22, fill: "none", stroke: C.vermilion, "stroke-width": 2.2, class: "flux-pulse-ring" }, fluxDecor);
    el("circle", { cx: bx, cy: by, r: 24, fill: "rgba(223, 59, 43, 0.1)", stroke: C.vermilion, "stroke-width": 1.6, "stroke-dasharray": "4 3" }, fluxDecor);
    const fluxD = `M ${sx(X_MINUS + 0.06).toFixed(1)} ${sy(0.58).toFixed(1)} Q ${sx(X_MINUS + 0.03).toFixed(1)} ${sy(0.28).toFixed(1)} ${bx.toFixed(1)} ${(by - 11).toFixed(1)}`;
    el("path", { d: fluxD, fill: "none", stroke: C.vermilion, "stroke-width": 3.4, "stroke-linecap": "round", class: "v2-flux-arrow-path", "data-delay": "0.05" }, fluxLayer);
    addFlowParticle(fluxD, C.vermilion, 1.9, 0, 4.5, fluxDecor, 0.98);
    el("path", { d: `M ${bx} ${by - 9} L ${bx - 6} ${by - 20} L ${bx + 6} ${by - 20} Z`, fill: C.vermilion }, fluxDecor);
    txt("μₕ = −6+2√3 < 0", { x: bx + 14, y: sy(0.45), "font-size": 13.5, "font-weight": 700, fill: C.vermilion, stroke: "#FFFFFF", "stroke-width": 4.2, "paint-order": "stroke" }, fluxDecor);

    drawEq(sx(0), sy(0), "sink", "B1 (Milne)", { dx: -8, dy: 23, color: C.emerald }, plotG, container, `<strong>B1 — Milne (Sink)</strong><br/>x=0, Ωₕ=0, Ωₖ=1, q=0<br/>Eigenvalues: −4, −2`);
    drawEq(sx(X_MINUS), sy(0), "saddle", "B2 (V₋)", { dx: 26, dy: 25, color: C.amber }, plotG, container, `<strong>B2 — Decelerating V₋ (Saddle)</strong><br/>x₋ ≈ 0.634, Ωₖ=0<br/>Eigenvalues: −6+2√3 (flux), −2+2√3`);
    drawEq(sx(X_PLUS), sy(0), "sink", "B3 (V₊)", { dx: 0, dy: 23, color: C.emerald }, plotG, container, `<strong>B3 — Superinflation V₊ (Sink)</strong><br/>x₊ ≈ 2.366, Ωₖ=0<br/>Eigenvalues: −6−2√3, −2−2√3`);

    drawOpenAxes(svg, pad, W, H);
    [-1, 0, 1, 2, 3].forEach((xv) => {
      el("line", { x1: sx(xv), y1: H - pad.b, x2: sx(xv), y2: H - pad.b + 5, stroke: C.ink }, svg);
      txt(String(xv), { x: sx(xv), y: H - pad.b + 20, "text-anchor": "middle", "font-size": 12.5, fill: C.ink }, svg);
    });
    [-0.5, 0, 0.5, 1.0, 1.5].forEach((yv) => {
      el("line", { x1: pad.l - 5, y1: sy(yv), x2: pad.l, y2: sy(yv), stroke: C.ink }, svg);
      txt(yv.toFixed(1), { x: pad.l - 9, y: sy(yv) + 4, "text-anchor": "end", "font-size": 12.5, fill: C.ink }, svg);
    });
    txt("x = φ̇ / H", { x: (pad.l + W - pad.r) / 2, y: H - 6, "text-anchor": "middle", "font-size": 14.5, "font-weight": 600, fill: C.ink }, svg);
    txt("Ωₕ", { x: 16, y: (pad.t + H - pad.b) / 2, "text-anchor": "middle", "font-size": 15.5, "font-weight": 600, fill: C.ink, transform: `rotate(-90 16 ${(pad.t + H - pad.b) / 2})` }, svg);

    // --- LIVE INTERACTIVE ENGINE ---
    const hud = ensureHud(container);
    const stopPts = [
      { x: 0, y: 0, name: "B1 (Milne)", color: C.emerald, r: 0.045 },
      { x: X_MINUS, y: 0, name: "B2 (V₋)", color: C.amber, r: 0.04 },
      { x: X_PLUS, y: 0, name: "B3 (V₊)", color: C.emerald, r: 0.045 },
      { x: 1, y: -1 / 3, name: "(1, −1/3)", color: C.vermilion, r: 0.045 },
    ];

    function launchBaseOrbit(x0, oh0, customColor = null) {
      const ok0 = 1 - oh0 - 2 * x0 + (2 / 3) * x0 * x0;
      const geom = oh0 < 0 ? "UNPHYS" : Math.abs(ok0) < 1e-9 ? "FLAT" : ok0 > 0 ? "OPEN" : "CLOSED";
      const color = customColor || (oh0 < 0 ? C.vermilion : Math.abs(ok0) < 0.03 ? C.klein : ok0 > 0 ? C.emerald : C.klein);

      const fwd = integrate2D(baseRHS, x0, oh0, +1, data.xlim, data.ylim, stopPts, 320, 0.024);
      const bwd = integrate2D(baseRHS, x0, oh0, -1, data.xlim, data.ylim, stopPts, 180, 0.026);

      // Keep at most 7 orbits so plot stays super crisp
      while (userOrbitsG.childNodes.length >= 7) {
        userOrbitsG.removeChild(userOrbitsG.firstChild);
      }

      const grp = el("g", {}, userOrbitsG);
      const dBwd = pathFromPts(bwd.pts, sx, sy);
      const dFwd = pathFromPts(fwd.pts, sx, sy);

      if (dBwd) el("path", { d: dBwd, class: "user-orbit-bwd", stroke: color }, grp);
      if (dFwd) {
        const fwdPath = el("path", { d: dFwd, class: "user-orbit-fwd", stroke: color }, grp);
        animateStrokeReveal(fwdPath, 920);
        addFlowParticle(dFwd, color, 3.2, 0, 4.4, grp, 0.98);
      }

      el("circle", { cx: sx(x0), cy: sy(oh0), r: 10, fill: color, opacity: "0.18", class: "flux-pulse-ring" }, grp);
      el("circle", { cx: sx(x0), cy: sy(oh0), r: 4.8, fill: color, class: "user-orbit-seed" }, grp);

      const okDisp = Math.abs(ok0) < 0.005 ? 0 : ok0;
      const fateTxt = fwd.reached ? `near ${fwd.reached.name}` : (oh0 < 0 ? "→ escapes (h imaginary)" : "→ boundary");
      hud.innerHTML = `(${x0.toFixed(2)}, ${oh0.toFixed(2)}) · Ωₖ=${okDisp.toFixed(2)} <strong>${geom}</strong><span class="hud-fate" style="color:${color}">${fateTxt}</span>`;
      hud.style.borderLeftColor = color;
      hud.classList.add("visible");
    }

    svg.addEventListener("mousemove", (e) => {
      const p = svgPointFromEvent(svg, e);
      if (p.x < pad.l || p.x > W - pad.r || p.y < pad.t || p.y > H - pad.b) {
        hoverProbeG.setAttribute("opacity", "0");
        return;
      }
      const xv = invX(p.x), yv = invY(p.y);
      const [vx, vy] = baseRHS(xv, yv);
      // Transform vector to SVG screen direction
      const dvx = sx(xv + vx * 0.01) - p.x;
      const dvy = sy(yv + vy * 0.01) - p.y;
      const n = Math.hypot(dvx, dvy);
      if (n > 1e-4) {
        const L = 24;
        const ux = dvx / n, uy = dvy / n;
        const ex = p.x + ux * L, ey = p.y + uy * L;
        probeArrow.setAttribute("x1", p.x.toFixed(1));
        probeArrow.setAttribute("y1", p.y.toFixed(1));
        probeArrow.setAttribute("x2", ex.toFixed(1));
        probeArrow.setAttribute("y2", ey.toFixed(1));
        const wx = -uy * 4.2, wy = ux * 4.2;
        const bx2 = ex - ux * 6.5, by2 = ey - uy * 6.5;
        probeHead.setAttribute("d", `M ${ex.toFixed(1)} ${ey.toFixed(1)} L ${(bx2 + wx).toFixed(1)} ${(by2 + wy).toFixed(1)} L ${(bx2 - wx).toFixed(1)} ${(by2 - wy).toFixed(1)} Z`);
        probeDot.setAttribute("cx", p.x.toFixed(1));
        probeDot.setAttribute("cy", p.y.toFixed(1));
        const col = yv < 0 ? C.vermilion : C.klein;
        probeArrow.setAttribute("stroke", col);
        probeHead.setAttribute("fill", col);
        probeDot.setAttribute("stroke", col);
        hoverProbeG.setAttribute("opacity", "0.9");
      }
      const ok = 1 - yv - 2 * xv + (2 / 3) * xv * xv;
      const tag = yv < 0 ? "Ωₕ<0" : Math.abs(ok) < 1e-9 ? "FLAT" : ok > 0 ? "OPEN" : "CLOSED";
      if (!userOrbitsG.childNodes.length) {
        hud.innerHTML = `x=${xv.toFixed(2)}, Ωₕ=${yv.toFixed(2)} · Ωₖ=${ok.toFixed(2)} <strong>${tag}</strong> · click to launch`;
        hud.style.borderLeftColor = yv < 0 ? C.vermilion : C.klein;
        hud.classList.add("visible");
      }
    });

    svg.addEventListener("mouseleave", () => {
      hoverProbeG.setAttribute("opacity", "0");
      if (!userOrbitsG.childNodes.length) hud.classList.remove("visible");
    });

    svg.addEventListener("click", (e) => {
      e.stopPropagation();
      const p = svgPointFromEvent(svg, e);
      if (p.x < pad.l || p.x > W - pad.r || p.y < pad.t || p.y > H - pad.b) return;
      launchBaseOrbit(invX(p.x), invY(p.y));
    });

    // Expose preset triggers for toolbar pills
    window.v5Fig1aAction = function (action) {
      if (action === "clear") {
        userOrbitsG.innerHTML = "";
        hud.classList.remove("visible");
      } else if (action === "near-vminus") {
        // Straddle the exact stable manifold (Omega_k = 0) of V_- at Omega_h = 0.45!
        // Left (open) dives toward V_- then peels left to B1 (Milne); right (closed) peels right to B3 (V_+)!
        userOrbitsG.innerHTML = "";
        const ohSeed = 0.45;
        const xFlat = (3 - Math.sqrt(3 + 6 * ohSeed)) / 2;
        launchBaseOrbit(xFlat - 0.055, ohSeed, C.emerald);
        launchBaseOrbit(xFlat + 0.055, ohSeed, C.vermilion);
      } else if (action === "flat-lower") {
        const xf = -0.12;
        const ohf = 1 - 2 * xf + (2 / 3) * xf * xf;
        launchBaseOrbit(xf, ohf, C.klein);
      } else if (action === "closed-drop") {
        launchBaseOrbit(1.35, 0.95, C.violet);
      }
    };
  }

  function renderFig1b(id) {
    const container = document.getElementById(id);
    if (!container || !window.PLOT_DATA) return;
    container.classList.add("is-clickable-plane");
    const data = window.PLOT_DATA.fig1b;
    const W = 680, H = 475;
    const pad = { l: 56, r: 16, t: 14, b: 60 };
    const { sx, sy, invX, invY } = makeScales(data.xlim, data.ylim, pad, W, H);
    const svg = el("svg", { viewBox: `0 0 ${W} ${H}` }, container);
    const defs = el("defs", {}, svg);
    const clip = el("clipPath", { id: "v2-clip-1b" }, defs);
    el("rect", { x: pad.l, y: pad.t, width: W - pad.l - pad.r, height: H - pad.t - pad.b }, clip);
    const plotG = el("g", { "clip-path": "url(#v2-clip-1b)" }, svg);

    drawOpenClosedRegions(plotG, data.xlim, data.ylim[1], sx, sy, {
      closed: [1.75, 1.32],
      openL: [-0.56, 0.56],
      openR: [3.16, 0.36],
    });

    [0.4, 0.8, 1.2, 1.6].forEach((yv) => {
      el("line", { x1: pad.l, y1: sy(yv), x2: W - pad.r, y2: sy(yv), stroke: C.grid, "stroke-width": 1 }, plotG);
    });

    const flowLayer = el("g", { id: "v2-1b-flow", class: "v2-build-layer" }, plotG);
    const flowDecor = el("g", { class: "v2-delayed-decor" }, flowLayer);
    const sortedLines = data.lines.slice().sort((a, b) => a[0][0] - b[0][0]);
    sortedLines.forEach((pts, i) => {
      const d = pathFromPts(pts, sx, sy);
      const delaySec = (i / Math.max(1, sortedLines.length - 1)) * 1.15;
      el("path", { d, fill: "none", stroke: C.stream, "stroke-width": 1.4, class: "v2-stream-path", "data-delay": delaySec.toFixed(2) }, flowLayer);
      drawMidArrow(pts, sx, sy, C.arrow, flowDecor, 0.5, 4.8);
      if (i % 3 === 0 && pts.length > 10) {
        const endX = pts[pts.length - 1][0];
        addFlowParticle(d, endX < 1.2 ? C.emerald : C.klein, 4.8 + (i % 3) * 0.8, (i * 0.5) % 4.0, 3.3, flowDecor, 0.86);
      }
    });

    const flatL = data.flat_curve.filter((p) => p[0] <= X_MINUS + 0.02);
    const flatR = data.flat_curve.filter((p) => p[0] >= X_PLUS - 0.02);
    [flatL, flatR].forEach((branch) => {
      el("path", { d: pathFromPts(branch, sx, sy), fill: "none", stroke: C.klein, "stroke-width": 2.8, "stroke-dasharray": "8 5", class: "anim-sweep" }, plotG);
    });

    txt("FLAT  Ωₖ = 0", { x: sx(2.82), y: sy(0.95), "font-size": 12.5, "font-weight": 700, fill: C.klein, stroke: "#FFFFFF", "stroke-width": 4, "paint-order": "stroke" }, plotG);

    // Interactive User Orbits + Hover Vector Probe
    const userOrbitsG = el("g", { id: "v5-1b-user-orbits" }, plotG);
    const hoverProbeG = el("g", { opacity: "0", style: "pointer-events:none; transition: opacity 0.15s ease;" }, plotG);
    const probeArrow = el("line", { stroke: C.klein, "stroke-width": 2.2, "stroke-linecap": "round" }, hoverProbeG);
    const probeHead = el("path", { fill: C.klein }, hoverProbeG);
    const probeDot = el("circle", { r: 3.5, fill: "#FFFFFF", stroke: C.klein, "stroke-width": 2 }, hoverProbeG);

    drawOpenAxes(svg, pad, W, H);
    [-1, 0, 1, 2, 3].forEach((xv) => {
      el("line", { x1: sx(xv), y1: H - pad.b, x2: sx(xv), y2: H - pad.b + 5, stroke: C.ink }, svg);
      txt(String(xv), { x: sx(xv), y: H - pad.b + 28, "text-anchor": "middle", "font-size": 12.5, fill: C.ink }, svg);
    });
    [0, 0.4, 0.8, 1.2, 1.6].forEach((yv) => {
      el("line", { x1: pad.l - 5, y1: sy(yv), x2: pad.l, y2: sy(yv), stroke: C.ink }, svg);
      txt(yv.toFixed(1), { x: pad.l - 9, y: sy(yv) + 4, "text-anchor": "end", "font-size": 12.5, fill: C.ink }, svg);
    });
    txt("x = φ̇ / H", { x: (pad.l + W - pad.r) / 2, y: H - 6, "text-anchor": "middle", "font-size": 14.5, "font-weight": 600, fill: C.ink }, svg);
    const lbl = el("text", { x: 16, y: (pad.t + H - pad.b) / 2, "text-anchor": "middle", "font-size": 15.5, "font-weight": 600, fill: C.ink, transform: `rotate(-90 16 ${(pad.t + H - pad.b) / 2})` }, svg);
    el("tspan", {}, lbl).textContent = "Ω";
    el("tspan", { dy: "4", "font-size": "11" }, lbl).textContent = "Λ";

    const overlayG = el("g", {}, svg);
    addSpotlight("spot-L1", sx(0), sy(0), C.amber, overlayG);
    addSpotlight("spot-L2", sx(X_MINUS), sy(0), C.vermilion, overlayG);
    addSpotlight("spot-L3", sx(X_PLUS), sy(0), C.emerald, overlayG);

    drawEq(sx(0), sy(0), "saddle", "L1", { dx: -16, dy: -11, anchor: "end", color: C.amber }, overlayG, container, `<strong>L1 — Milne (Saddle)</strong><br/>Eigenvalues: −4, −2, +2`);
    drawEq(sx(X_MINUS), sy(0), "source-plane", "L2 (V₋)", { dx: 14, dy: -14, anchor: "start", color: C.vermilion }, overlayG, container, `<strong>L2 — Source in Ωₕ=0; Saddle in 3D!</strong><br/>Flux eigenvalue: −6+2√3`);
    drawEq(sx(X_PLUS), sy(0), "sink", "L3 (V₊)", { dx: 0, dy: -15, color: C.emerald }, overlayG, container, `<strong>L3 — V₊ (Sink)</strong><br/>Superinflationary vacuum`);

    const l5Layer = el("g", { id: "v2-1b-L5", class: "v2-build-layer" }, overlayG);
    el("line", { x1: pad.l, y1: sy(1), x2: sx(0), y2: sy(1), stroke: C.emerald, "stroke-width": 1.3, "stroke-dasharray": "4 3", opacity: 0.65 }, l5Layer);
    addSpotlight("spot-L5", sx(0), sy(1), C.emerald, l5Layer);
    drawEq(sx(0), sy(1), "sink", "L5 (dS)", { dx: 16, dy: 5, anchor: "start", color: C.emerald }, l5Layer, container, `<strong>L5 — de Sitter-like Sink</strong><br/>x=0, Ω_Λ=1, q=−1 · Eigenvalues: −6, −3, −2`);

    const l4Layer = el("g", { id: "v2-1b-L4", class: "v2-build-layer" }, overlayG);
    el("line", { x1: sx(1), y1: sy(0), x2: sx(1), y2: sy(2 / 3), stroke: C.amber, "stroke-width": 1.3, "stroke-dasharray": "4 3", opacity: 0.65 }, l4Layer);
    el("line", { x1: pad.l, y1: sy(2 / 3), x2: sx(1), y2: sy(2 / 3), stroke: C.amber, "stroke-width": 1.3, "stroke-dasharray": "4 3", opacity: 0.55 }, l4Layer);
    addSpotlight("spot-L4", sx(1), sy(2 / 3), C.amber, l4Layer);
    drawEq(sx(1), sy(2 / 3), "saddle", "L4", { dx: 15, dy: -6, anchor: "start", color: C.amber }, l4Layer, container, `<strong>L4 — Closed Coasting Saddle</strong><br/>x=1, Ω_Λ=2/3, static in Einstein frame`);

    // --- LIVE INTERACTIVE ENGINE ---
    const hud = ensureHud(container);
    const stopPts = [
      { x: 0, y: 1, name: "L5 (de Sitter)", color: C.emerald, r: 0.045 },
      { x: X_PLUS, y: 0, name: "L3 (V₊)", color: C.emerald, r: 0.045 },
      { x: 0, y: 0, name: "L1 (Milne)", color: C.amber, r: 0.04 },
      { x: X_MINUS, y: 0, name: "L2 (V₋)", color: C.vermilion, r: 0.04 },
      { x: 1, y: 2 / 3, name: "L4 (static E-frame)", color: C.amber, r: 0.035 },
    ];

    function launchLambdaOrbit(x0, ol0, customColor = null) {
      const ok0 = 1 - ol0 - 2 * x0 + (2 / 3) * x0 * x0;
      const geom = Math.abs(ok0) < 1e-9 ? "FLAT" : ok0 > 0 ? "OPEN" : "CLOSED";
      const color = customColor || (Math.abs(ok0) < 0.03 ? C.klein : ok0 > 0 ? C.emerald : C.klein);

      const fwd = integrate2D(lambdaRHS, x0, ol0, +1, data.xlim, data.ylim, stopPts, 340, 0.024);
      const bwd = integrate2D(lambdaRHS, x0, ol0, -1, data.xlim, data.ylim, stopPts, 180, 0.026);

      while (userOrbitsG.childNodes.length >= 7) {
        userOrbitsG.removeChild(userOrbitsG.firstChild);
      }
      const grp = el("g", {}, userOrbitsG);
      const dBwd = pathFromPts(bwd.pts, sx, sy);
      const dFwd = pathFromPts(fwd.pts, sx, sy);

      if (dBwd) el("path", { d: dBwd, class: "user-orbit-bwd", stroke: color }, grp);
      if (dFwd) {
        const fwdPath = el("path", { d: dFwd, class: "user-orbit-fwd", stroke: color }, grp);
        animateStrokeReveal(fwdPath, 960);
        addFlowParticle(dFwd, color, 3.3, 0, 4.4, grp, 0.98);
      }

      el("circle", { cx: sx(x0), cy: sy(ol0), r: 10, fill: color, opacity: "0.18", class: "flux-pulse-ring" }, grp);
      el("circle", { cx: sx(x0), cy: sy(ol0), r: 4.8, fill: color, class: "user-orbit-seed" }, grp);

      const okDisp = Math.abs(ok0) < 0.005 ? 0 : ok0;
      const fateTxt = fwd.reached ? `near ${fwd.reached.name}` : "→ boundary";
      hud.innerHTML = `(${x0.toFixed(2)}, ${ol0.toFixed(2)}) · Ωₖ=${okDisp.toFixed(2)} <strong>${geom}</strong><span class="hud-fate" style="color:${color}">${fateTxt}</span>`;
      hud.style.borderLeftColor = color;
      hud.classList.add("visible");
    }

    function launch3DFluxLift() {
      // Full 3D integration starting near V_- with nonzero Omega_h = 0.35!
      const pts3 = integrate3D(X_MINUS + 0.02, 0.06, 0.35, data.xlim, data.ylim, 380, 0.024);
      const pts2 = pts3.map((p) => [p[0], p[1]]);
      const d3 = pathFromPts(pts2, sx, sy);
      const grp = el("g", {}, userOrbitsG);
      const pNode = el("path", { d: d3, class: "user-orbit-fwd", stroke: C.vermilion, "stroke-dasharray": "7 3" }, grp);
      animateStrokeReveal(pNode, 1150);
      addFlowParticle(d3, C.vermilion, 3.6, 0, 4.8, grp, 0.98);
      el("circle", { cx: sx(pts2[0][0]), cy: sy(pts2[0][1]), r: 12, fill: C.vermilion, opacity: "0.16", class: "flux-pulse-ring" }, grp);
      el("circle", { cx: sx(pts2[0][0]), cy: sy(pts2[0][1]), r: 5.2, fill: C.vermilion, class: "user-orbit-seed" }, grp);

      hud.innerHTML = `3D orbit: x₀=0.65, Ω_Λ0=0.06, <strong style="color:${C.vermilion}">Ωₕ₀=0.35 </strong><span class="hud-fate">projected onto (x, ΩΛ)</span>`;
      hud.style.borderLeftColor = C.vermilion;
      hud.classList.add("visible");
    }

    svg.addEventListener("mousemove", (e) => {
      const p = svgPointFromEvent(svg, e);
      if (p.x < pad.l || p.x > W - pad.r || p.y < pad.t || p.y > H - pad.b) {
        hoverProbeG.setAttribute("opacity", "0");
        return;
      }
      const xv = invX(p.x), yv = invY(p.y);
      const [vx, vy] = lambdaRHS(xv, yv);
      const dvx = sx(xv + vx * 0.01) - p.x;
      const dvy = sy(yv + vy * 0.01) - p.y;
      const n = Math.hypot(dvx, dvy);
      if (n > 1e-4) {
        const L = 24;
        const ux = dvx / n, uy = dvy / n;
        const ex = p.x + ux * L, ey = p.y + uy * L;
        probeArrow.setAttribute("x1", p.x.toFixed(1));
        probeArrow.setAttribute("y1", p.y.toFixed(1));
        probeArrow.setAttribute("x2", ex.toFixed(1));
        probeArrow.setAttribute("y2", ey.toFixed(1));
        const wx = -uy * 4.2, wy = ux * 4.2;
        const bx2 = ex - ux * 6.5, by2 = ey - uy * 6.5;
        probeHead.setAttribute("d", `M ${ex.toFixed(1)} ${ey.toFixed(1)} L ${(bx2 + wx).toFixed(1)} ${(by2 + wy).toFixed(1)} L ${(bx2 - wx).toFixed(1)} ${(by2 - wy).toFixed(1)} Z`);
        probeDot.setAttribute("cx", p.x.toFixed(1));
        probeDot.setAttribute("cy", p.y.toFixed(1));
        hoverProbeG.setAttribute("opacity", "0.9");
      }
      const ok = 1 - yv - 2 * xv + (2 / 3) * xv * xv;
      const tag = Math.abs(ok) < 1e-9 ? "FLAT" : ok > 0 ? "OPEN" : "CLOSED";
      if (!userOrbitsG.childNodes.length) {
        hud.innerHTML = `x=${xv.toFixed(2)}, Ω_Λ=${yv.toFixed(2)} · Ωₖ=${ok.toFixed(2)} <strong>${tag}</strong> · click to launch`;
        hud.style.borderLeftColor = C.klein;
        hud.classList.add("visible");
      }
    });

    svg.addEventListener("mouseleave", () => {
      hoverProbeG.setAttribute("opacity", "0");
      if (!userOrbitsG.childNodes.length) hud.classList.remove("visible");
    });

    svg.addEventListener("click", (e) => {
      e.stopPropagation();
      const p = svgPointFromEvent(svg, e);
      if (p.x < pad.l || p.x > W - pad.r || p.y < pad.t || p.y > H - pad.b) return;
      launchLambdaOrbit(invX(p.x), Math.max(0, invY(p.y)));
    });

    window.v5Fig1bAction = function (action) {
      if (action === "clear") {
        userOrbitsG.innerHTML = "";
        hud.classList.remove("visible");
      } else if (action === "open-l5") {
        launchLambdaOrbit(-0.55, 0.34, C.emerald);
      } else if (action === "skim-l4") {
        launchLambdaOrbit(0.96, 0.69, C.amber);
      } else if (action === "flux-3d") {
        launch3DFluxLift();
      }
    };
  }

  renderFig1a("base-canvas");
  renderFig1b("vacuum-canvas");
  document.querySelectorAll("[data-action]").forEach(button => {
    const run = button.closest("#base") ? window.v5Fig1aAction : window.v5Fig1bAction;
    button.addEventListener("click", () => run(button.dataset.action));
  });
})();
