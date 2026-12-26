/* Wing 445.6 as a set of vibration modes, coupled to the airflow in dlm.js. Units: inches, pounds, seconds. */
(function (root) {
  const D = root.DLM || require("./dlm.js"), MODES = root.MODES || (require("./modes.js"), globalThis.MODES), G = { root: 21.96, tip: 14.496, span: 30, sweep: 31.866 / 30 };
  const FT4 = 20736, REF = { weakened: .12764, solid: .14658 };
  const her = (a, b, da, db, h, t) => { const u = t * t, v = u * t; return (2 * v - 3 * u + 1) * a + (v - 2 * u + t) * h * da + (3 * u - 2 * v) * b + (v - u) * h * db; };
  // smooth surface through NASA's 121 joints, using the deflections and both slopes
  function shape(set, k) {
    const { z, sx, sy } = MODES[set], xy = MODES.xy, Z = z[k], X = sx[k], Y = sy[k];
    function row(j, f) { let i = 0; const x0 = xy[11 * j][0], c = xy[11 * j + 10][0] - x0, x = x0 + f * c; while (i < 9 && x > xy[11 * j + i + 1][0]) i++; const n = 11 * j + i, h = xy[n + 1][0] - xy[n][0], t = (x - xy[n][0]) / h;
      return [her(Z[n], Z[n + 1], X[n], X[n + 1], h, t), (Y[n] * (1 - t) + Y[n + 1] * t), (X[n] * (1 - t) + X[n + 1] * t)]; }
    const at = (x, y) => { const c = G.root + (G.tip - G.root) * y / G.span, f = (x - G.sweep * y) / c, j = Math.min(9, Math.max(0, Math.floor(y / 3))), a = row(j, f), b = row(j + 1, f), dx = G.sweep + f * (G.tip - G.root) / G.span; return her(a[0], b[0], a[1] + a[2] * dx, b[1] + b[2] * dx, 3, y / 3 - j); };
    return { z: at, sx: (x, y) => { const h = .05, le = G.sweep * y, c = G.root + (G.tip - G.root) * y / G.span, a = Math.max(le, x - h), b = Math.min(le + c, x + h); return (at(b, y) - at(a, y)) / (b - a); } };
  }
  const shapes = {}; const get = (set, n) => (shapes[set] = shapes[set] || [0, 1, 2, 3, 4].map(k => shape(set, k))).slice(0, n);
  // eigenvalues of a complex matrix [[re, im], ...] by the QR method with shifts; vectors by inverse iteration
  const C = { mul: (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]], sub: (a, b) => [a[0] - b[0], a[1] - b[1]], div: (a, b) => { const m = b[0] * b[0] + b[1] * b[1]; return [(a[0] * b[0] + a[1] * b[1]) / m, (a[1] * b[0] - a[0] * b[1]) / m]; }, abs: a => Math.hypot(a[0], a[1]), sqrt: a => { const r = Math.hypot(a[0], a[1]), x = Math.sqrt((r + Math.abs(a[0])) / 2); if (!x) return [0, 0]; return a[0] >= 0 ? [x, a[1] / 2 / x] : [Math.abs(a[1]) / 2 / x, a[1] < 0 ? -x : x]; } };
  function eig(M) {
    const n = M.length, A = M.map(r => r.map(x => [x[0], x[1]])), out = [];
    for (let m = n; m > 0;) { if (m === 1) { out.push(A[0][0]); break; }
      let it = 0; for (; it < 500; it++) {
        let off = 0; for (let j = 0; j < m - 1; j++) off += C.abs(A[m - 1][j]); if (off < 1e-13 * (C.abs(A[m - 1][m - 1]) + 1e-300)) break;
        const a = A[m - 2][m - 2], b = A[m - 2][m - 1], c = A[m - 1][m - 2], d = A[m - 1][m - 1], tr = [(a[0] + d[0]) / 2, (a[1] + d[1]) / 2], h = [(a[0] - d[0]) / 2, (a[1] - d[1]) / 2], q = C.mul(h, h), bc = C.mul(b, c), s = C.sqrt([q[0] + bc[0], q[1] + bc[1]]), p1 = [tr[0] + s[0], tr[1] + s[1]], p2 = C.sub(tr, s); let mu = C.abs(C.sub(p1, d)) < C.abs(C.sub(p2, d)) ? p1 : p2; if (it % 30 === 29) mu = [mu[0] * 1.1 + 1e-9, mu[1] + off];
        // one shifted QR step by Gram-Schmidt on the leading m x m block
        const Q = [], Rr = []; for (let j = 0; j < m; j++) { const v = []; for (let i = 0; i < m; i++) v.push(i === j ? C.sub(A[i][j], mu) : A[i][j].slice()); const r = []; for (let pass = 0; pass < 2; pass++) for (let k = 0; k < j; k++) { let x = 0, y = 0; for (let i = 0; i < m; i++) { const e = Q[k][i]; x += e[0] * v[i][0] + e[1] * v[i][1]; y += e[0] * v[i][1] - e[1] * v[i][0]; } r[k] = r[k] ? [r[k][0] + x, r[k][1] + y] : [x, y]; for (let i = 0; i < m; i++) v[i] = C.sub(v[i], C.mul(Q[k][i], [x, y])); } const nn = Math.sqrt(v.reduce((s, x) => s + x[0] * x[0] + x[1] * x[1], 0)) || 1e-300; r[j] = [nn, 0]; Q.push(v.map(x => [x[0] / nn, x[1] / nn])); Rr.push(r); }
        for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) { let x = 0, y = 0; for (let k = i; k < m; k++) { const t = C.mul(Rr[k][i], Q[j][k]); x += t[0]; y += t[1]; } A[i][j] = i === j ? [x + mu[0], y + mu[1]] : [x, y]; }
      }
      out.push(A[m - 1][m - 1]); m--; }
    return out;
  }
  function vector(M, l) { const n = M.length; let v = new Array(n).fill(0).map((_, i) => [1, .3 * i]); for (let it = 0; it < 3; it++) { const re = new Float64Array(n * n), im = new Float64Array(n * n); for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { re[i * n + j] = M[i][j][0] - (i === j ? l[0] * (1 + 1e-9) : 0); im[i * n + j] = M[i][j][1] - (i === j ? l[1] * (1 + 1e-9) : 0); } const b = { re: Float64Array.from(v, x => x[0]), im: Float64Array.from(v, x => x[1]) }; D.solve({ n, re, im }, [b]); let k = 0; for (let i = 0; i < n; i++) if (Math.hypot(b.re[i], b.im[i]) > Math.hypot(b.re[k], b.im[k])) k = i; v = v.map((_, i) => C.div([b.re[i], b.im[i]], [b.re[k], b.im[k]])); } return v; }

  const WS = [.0015, .003, .005, .0075, .0105, .014, .018, .023, .029, .036, .045, .056, .07, .09, .12, .16];   // frequency / airspeed, per inch
  function table(set, M, nc = 10, ns = 16, nm = 4) { const P = D.lattice(G, nc, ns), f = get(set, nm); return { ws: WS, Q: WS.map(w => D.forces(P, f, w, M).Q) }; }
  function interp(T, w) { const x = T.ws; let i = 0; while (i < x.length - 4 && w > x[i + 2]) i++; const n = T.Q[0].length, L = [0, 1, 2, 3].map(a => { let p = 1; for (let b = 0; b < 4; b++) if (b !== a) p *= (w - x[i + b]) / (x[i + a] - x[i + b]); return p; }); return Array.from({ length: n }, (_, r) => Array.from({ length: n }, (_, c) => [0, 1].map(z => L.reduce((s, l, a) => s + l * T.Q[i + a][r][c][z], 0)))); }
  /* the k method: at a chosen frequency/airspeed ratio, find how much structural damping would hold the motion steady. Flutter is where that equals what the wing has. */
  function curve(T, wing, rho, wmin = .002, wmax = .15, steps = 260) {
    const n = T.Q[0].length, r = rho / FT4, s = (wing.span || 2.5) / 2.5, om = wing.freq.slice(0, n).map(f => 2 * Math.PI * f), m = wing.slugs / REF[wing.set], Mx = wing.mass || null, out = [];
    for (let i = 0; i < steps; i++) { const w = wmax * Math.pow(wmin / wmax, i / (steps - 1)), Q = interp(T, w), A = Q.map((row, a) => row.map((q, b) => { const f = .5 * r * s * s * s / (w * w), k = om[a] * om[a] * m; return [((a === b ? m : 0) + (Mx ? Mx[a][b] : 0) + f * q[0]) / k, f * q[1] / k]; }));
      out.push({ w, A, roots: eig(A).filter(l => l[0] > 0).map(l => { const o = 1 / Math.sqrt(l[0]); return { l, omega: o, g: l[1] / l[0], V: o * s / w / 12 }; }) }); }
    return out;
  }
  function flutter(T, wing, rho, g = .02) {
    const cv = curve(T, wing, rho); let best = null, prev = null;
    for (const c of cv) { if (prev) for (const b of c.roots) { let a = null; for (const x of prev.roots) if (!a || C.abs(C.sub(x.l, b.l)) < C.abs(C.sub(a.l, b.l))) a = x; if (a && a.g < g && b.g >= g && Math.abs(a.omega / b.omega - 1) < .2) { const t = (g - a.g) / (b.g - a.g), V = a.V + t * (b.V - a.V); if (!best || V < best.V) best = { V, omega: a.omega + t * (b.omega - a.omega), w: a.w ? a.w : prev.w + t * (c.w - prev.w), vec: vector(c.A, b.l) }; } } prev = c; }
    return best;
  }
  root.Flutter = { G, FT4, REF, shape, get, eig, vector, table, interp, curve, flutter, WS };
  if (typeof module !== "undefined") module.exports = root.Flutter;
})(typeof window === "undefined" ? globalThis : window);
