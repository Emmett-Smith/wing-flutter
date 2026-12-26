/* Unsteady airflow over a thin wing that moves up and down: the doublet lattice method (Albano and Rodden, 1969), from scratch.
   Everything lies in one plane. Lengths in inches; the wall at y = 0 is a mirror. Times are measured in distance flown. */
(function (root) {
  const A = [.24186198, -2.7918027, 24.991079, -111.59196, 271.43549, -305.75288, -41.18363, 545.98537, -644.78155, 328.72755, -64.279511], C = .372;
  // integral of exp(-i k u) / (1 + u^2)^1.5 from u1 to infinity (Laschka's exponential fit), returned in out[0], out[1]
  function I1(u, k, out) {
    const neg = u < 0, a = Math.abs(u), s = Math.sqrt(1 + a * a);
    let r = 0, i = 0; for (let n = 1; n <= 11; n++) { const q = A[n - 1] * Math.exp(-n * C * a) / (n * n * C * C + k * k); r += q * n * C; i -= q * k; }
    // 1 - a/s - i k (r + i i)
    const x = 1 - a / s + k * i, y = -k * r, c = Math.cos(k * a), d = -Math.sin(k * a); const re = x * c - y * d, im = x * d + y * c;
    if (!neg) { out[0] = re; out[1] = im; return; }
    let r0 = 0; { let q0 = 0; for (let n = 1; n <= 11; n++) q0 -= A[n - 1] * k / (n * n * C * C + k * k); r0 = 1 + k * q0; }
    out[0] = 2 * r0 - re; out[1] = im;
  }
  const t2 = [0, 0];
  // the unsteady part of the kernel: full minus steady, for a doublet x0 upstream and |y0| to the side. w is frequency over airspeed.
  function kernel(x0, y0, w, M, out) {
    const r = Math.max(Math.abs(y0), 1e-7), b2 = 1 - M * M, R = Math.sqrt(x0 * x0 + b2 * r * r), u = (M * R - x0) / (b2 * r), k = w * r; I1(u, k, t2);
    const f = M * r / (R * Math.sqrt(1 + u * u)), re = t2[0] + f * Math.cos(k * u), im = t2[1] - f * Math.sin(k * u), c = Math.cos(w * x0), s = -Math.sin(w * x0);
    out[0] = re * c - im * s - (1 + x0 / R); out[1] = re * s + im * c;
  }
  /* panels: nc along the chord, ns along the span. wing: {root, tip, span, sweep (leading edge x per y)} */
  function lattice(g, nc, ns) {
    const P = [];
    for (let j = 0; j < ns; j++) { const y0 = g.span * j / ns, y1 = g.span * (j + 1) / ns, X = (y, f) => g.sweep * y + f * (g.root + (g.tip - g.root) * y / g.span), ym = (y0 + y1) / 2;
      for (let i = 0; i < nc; i++) { const a = i / nc, d = 1 / nc, xq = y => X(y, a + d / 4);
        P.push({ i, j, x1: xq(y0), y1: y0, x2: xq(y1), y2: y1, xf: xq(ym), xw: X(ym, a + .75 * d), y: ym, dx: d * (g.root + (g.tip - g.root) * ym / g.span), e: (y1 - y0) / 2, area: d * (g.root + (g.tip - g.root) * ym / g.span) * (y1 - y0) }); } }
    return P;
  }
  // steady upwash at (x, y) from a horseshoe vortex of pressure 1 on a panel, squeezed by the Prandtl-Glauert factor
  function steady(x, y, p, side, b) {
    let xa = p.x1 / b, ya = p.y1, xb = p.x2 / b, yb = p.y2; if (side < 0) { [xa, xb] = [xb, xa]; [ya, yb] = [-yb, -ya]; } x /= b;
    const r1x = x - xa, r1y = y - ya, r2x = x - xb, r2y = y - yb, cr = r1x * r2y - r1y * r2x, n1 = Math.hypot(r1x, r1y), n2 = Math.hypot(r2x, r2y), r0x = xb - xa, r0y = yb - ya;
    let w = Math.abs(cr) < 1e-9 ? 0 : -(1 / cr) * ((r0x * r1x + r0y * r1y) / n1 - (r0x * r2x + r0y * r2y) / n2);
    w -= -(1 / r1y) * (1 + r1x / n1); w += -(1 / r2y) * (1 + r2x / n2);
    return w * p.dx / (8 * Math.PI) * -1;
  }
  const k0 = [0, 0], kl = [0, 0], kr = [0, 0];
  // influence matrix: upwash at each panel's 3/4 chord point from a unit pressure difference on every panel
  function influence(P, w, M) {
    const n = P.length, re = new Float64Array(n * n), im = new Float64Array(n * n), b = Math.sqrt(1 - M * M);
    for (let r = 0; r < n; r++) for (let s = 0; s < n; s++) { const p = P[s], q = P[r]; let a = 0, c = 0;
      for (const side of [1, -1]) { a += steady(q.xw, q.y, p, side, b); if (w === 0) continue;
        const yc = side * p.y, e = p.e, yb = q.y - yc, sl = side * (p.x2 - p.x1) / (2 * e);
        kernel(q.xw - p.xf, yb, w, M, k0); kernel(q.xw - (p.xf - sl * e), yb + e, w, M, kl); kernel(q.xw - (p.xf + sl * e), yb - e, w, M, kr);
        const F = 2 * e / (yb * yb - e * e), L = Math.log(((yb - e) * (yb - e)) / ((yb + e) * (yb + e)));
        for (let z = 0; z < 2; z++) { const Aa = (kl[z] - 2 * k0[z] + kr[z]) / (2 * e * e), B = (kr[z] - kl[z]) / (2 * e), v = p.dx / (8 * Math.PI) * ((Aa * yb * yb + B * yb + k0[z]) * F + (Aa * yb + B / 2) * L + 2 * e * Aa); if (z) c += v; else a += v; } }
      re[r * n + s] = a; im[r * n + s] = c; }
    return { n, re, im };
  }
  // solve complex D x = b for several right-hand sides, in place (Gaussian elimination with pivoting)
  function solve(D, rhs) {
    const { n, re, im } = D;
    for (let c = 0; c < n; c++) { let p = c, best = -1; for (let r = c; r < n; r++) { const m = re[r * n + c] ** 2 + im[r * n + c] ** 2; if (m > best) { best = m; p = r; } }
      if (p !== c) { for (let k = c; k < n; k++) { let t = re[c * n + k]; re[c * n + k] = re[p * n + k]; re[p * n + k] = t; t = im[c * n + k]; im[c * n + k] = im[p * n + k]; im[p * n + k] = t; } for (const b of rhs) { let t = b.re[c]; b.re[c] = b.re[p]; b.re[p] = t; t = b.im[c]; b.im[c] = b.im[p]; b.im[p] = t; } }
      const dr = re[c * n + c] / best, di = -im[c * n + c] / best;
      for (let r = c + 1; r < n; r++) { const ar = re[r * n + c], ai = im[r * n + c]; if (ar === 0 && ai === 0) continue; const fr = ar * dr - ai * di, fi = ar * di + ai * dr;
        for (let k = c + 1; k < n; k++) { const x = re[c * n + k], y = im[c * n + k]; re[r * n + k] -= fr * x - fi * y; im[r * n + k] -= fr * y + fi * x; }
        for (const b of rhs) { b.re[r] -= fr * b.re[c] - fi * b.im[c]; b.im[r] -= fr * b.im[c] + fi * b.re[c]; } } }
    for (const b of rhs) for (let r = n - 1; r >= 0; r--) { let x = b.re[r], y = b.im[r]; for (let k = r + 1; k < n; k++) { x -= re[r * n + k] * b.re[k] - im[r * n + k] * b.im[k]; y -= re[r * n + k] * b.im[k] + im[r * n + k] * b.re[k]; } const a = re[r * n + r], d = im[r * n + r], m = a * a + d * d; b.re[r] = (x * a + y * d) / m; b.im[r] = (y * a - x * d) / m; }
    return rhs;
  }
  /* shapes: [{z(x,y), sx(x,y)}]. Returns pressures per shape, and the force each pressure pattern does work with on each shape:
     Q[i][j] = sum of area * z_i * pressure from shape j, per unit dynamic pressure. */
  function forces(P, shapes, w, M) {
    const rhs = shapes.map(f => ({ re: Float64Array.from(P, p => f.sx(p.xw, p.y)), im: Float64Array.from(P, p => w * f.z(p.xw, p.y)) }));
    solve(influence(P, w, M), rhs);
    const Q = shapes.map(f => rhs.map(c => { let a = 0, b = 0; P.forEach((p, k) => { const q = p.area * f.z(p.xf, p.y); a += q * c.re[k]; b += q * c.im[k]; }); return [a, b]; }));
    return { Q, cp: rhs };
  }
  root.DLM = { I1, kernel, lattice, influence, solve, forces };
  if (typeof module !== "undefined") module.exports = root.DLM;
})(typeof window === "undefined" ? globalThis : window);
