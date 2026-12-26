const test = require("node:test"), A = require("node:assert"), D = require("../web/dlm.js");
const near = (a, b, tol, m) => A.ok(Math.abs(a - b) <= tol, `${m || ""} ${a} vs ${b}`);
test("the wake integral matches brute force", () => { const o = [0, 0]; for (const u of [-3, -.5, 0, .4, 2]) for (const k of [.05, .5, 2]) { let r = 0, i = 0; const h = .0005; for (let x = u + h / 2; x < 80; x += h) { const q = h / Math.pow(1 + x * x, 1.5); r += q * Math.cos(k * x); i -= q * Math.sin(k * x); } D.I1(u, k, o); near(o[0], r, .006, `re u${u} k${k}`); near(o[1], i, .006, `im u${u} k${k}`); } });
const alpha = { z: () => 0, sx: () => -1 }, unit = { z: () => 1, sx: () => 0 };
const lift = (g, nc, ns, f, w, M) => { const P = D.lattice(g, nc, ns), S = P.reduce((a, p) => a + p.area, 0), q = D.forces(P, [unit, f], w, M).Q[0][1]; return [q[0] / S, q[1] / S]; };
test("steady lift slope of a long straight wing nears 2 pi", () => near(lift({ root: 1, tip: 1, span: 500, sweep: 0 }, 4, 20, alpha, 0, 0)[0], 2 * Math.PI, .12));
test("steady lift slope of an aspect ratio 2 wing matches lifting-surface theory (2.47)", () => { const g = { root: 1, tip: 1, span: 1, sweep: 0 }, a = lift(g, 6, 12, alpha, 0, 0)[0], b = lift(g, 6, 24, alpha, 0, 0)[0]; near(2 * b - a, 2.474, .02); });   // error halves with each doubling, so extrapolate
test("heaving long wing matches Theodorsen's exact 2D lift", () => { // Bessel functions by their integrals
  const J = (n, x) => { let s = 0; for (let i = 0; i < 4000; i++) { const t = Math.PI * (i + .5) / 4000; s += Math.cos(n * t - x * Math.sin(t)); } return s / 4000; };
  const Y = (n, x) => { let s = 0; for (let i = 0; i < 4000; i++) { const t = Math.PI * (i + .5) / 4000; s += Math.sin(x * Math.sin(t) - n * t); } s /= 4000; let q = 0; const h = .0005; for (let t = h / 2; t < 14; t += h) q += h * (Math.exp(n * t) + (n % 2 ? -1 : 1) * Math.exp(-n * t)) * Math.exp(-x * Math.sinh(t)); return s - q / Math.PI; };
  for (const k of [.1, .3, .6]) { const j0 = J(0, k), j1 = J(1, k), y0 = Y(0, k), y1 = Y(1, k), a = j1, b = -y1, c = j1 + y0, d = -(y1 - j0), m = c * c + d * d, F = (a * c + b * d) / m, G = (b * c - a * d) / m;
    // chord 1, heave z = e^{iwt}, up positive: cl = 2 pi k^2 - 4 pi i k C(k)
    const re = 2 * Math.PI * k * k + 4 * Math.PI * k * G, im = -4 * Math.PI * k * F, P = D.lattice({ root: 1, tip: 1, span: 30, sweep: 0 }, 6, 100), cp = D.forces(P, [unit], 2 * k, 0).cp[0], q = [0, 0]; for (let n = 0; n < 8; n++) { q[0] += cp.re[n] / 8; q[1] += cp.im[n] / 8; } near(q[0], re, .05, `re k${k}`); near(q[1], im, .05, `im k${k}`); } });
