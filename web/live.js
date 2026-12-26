/* The wing in real time. The air forces from dlm.js are known at steady rhythms only, so they are fitted with a few "memory" terms (Roger, 1977)
   that let the wing move any way it likes. State: 4 mode amounts, their rates, and 3 lag terms per mode. */
(function (root) {
  const F = root.Flutter || require("./flutter.js"), AERO = root.AERO || (require("./aero.js"), globalThis.AERO), B = [.004, .014, .05], NL = B.length, N = 4;
  function lsq(A, b) { const n = A[0].length, M = Array.from({ length: n }, (_, i) => Array.from({ length: n + 1 }, (_, j) => A.reduce((s, r, k) => s + r[i] * (j < n ? r[j] : b[k]), 0))); for (let c = 0; c < n; c++) { let p = c; for (let r = c; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r; [M[c], M[p]] = [M[p], M[c]]; for (let r = 0; r < n; r++) if (r !== c) { const f = M[r][c] / M[c][c]; for (let k = c; k <= n; k++) M[r][k] -= f * M[c][k]; } } return M.map((r, i) => r[n] / r[i]); }
  const fits = {}, wt = w => 1 / (w + .012);                      // flutter happens at slow rhythms, so those count most
  function fit(set, i) { const key = set + i; if (fits[key]) return fits[key]; const Q = AERO[set][i], use = AERO.ws.map((w, k) => k).filter(k => AERO.ws[k] < .13), rows = []; // scaled columns keep the fit well behaved
    for (const k of use) { const w = AERO.ws[k], sc = .03, h = wt(w); rows.push([1, 0, -w * w / sc / sc, ...B.map(b => w * w / (w * w + b * b))].map(v => v * h)); rows.push([0, w / sc, 0, ...B.map(b => w * b / (w * w + b * b))].map(v => v * h)); }
    const out = Array.from({ length: 3 + NL }, () => new Float64Array(N * N)); let err = 0, tot = 0;
    for (let a = 0; a < N; a++) for (let c = 0; c < N; c++) { const y = use.flatMap(k => [Q[k][a][c][0] * wt(AERO.ws[k]), Q[k][a][c][1] * wt(AERO.ws[k])]), x = lsq(rows, y); rows.forEach((r, k) => { const e = r.reduce((s, v, j) => s + v * x[j], 0) - y[k]; err += e * e; tot += y[k] * y[k]; }); x[1] /= .03; x[2] /= .03 * .03; x.forEach((v, j) => out[j][a * N + c] = v); }
    out.err = Math.sqrt(err / tot); return fits[key] = out; }
  function aero(set, M) { const X = AERO.MS; let i = 0; while (i < X.length - 2 && M > X[i + 1]) i++; const t = Math.min(1, Math.max(0, (M - X[i]) / (X[i + 1] - X[i]))), a = fit(set, i), b = fit(set, i + 1); return a.map((q, j) => q.map((v, k) => v * (1 - t) + b[j][k] * t)); }
  function inv(A) { const M = Array.from({ length: N }, (_, i) => Array.from({ length: 2 * N }, (_, j) => j < N ? A[i * N + j] : +(j - N === i))); for (let c = 0; c < N; c++) { let p = c; for (let r = c; r < N; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r; [M[c], M[p]] = [M[p], M[c]]; const d = M[c][c]; for (let k = 0; k < 2 * N; k++) M[c][k] /= d; for (let r = 0; r < N; r++) if (r !== c) { const f = M[r][c]; for (let k = 0; k < 2 * N; k++) M[r][k] -= f * M[c][k]; } } return M.map(r => r.slice(N)); }
  /* wing: as in nasa.js, plus optional tip weight {lb, at: 0 front .. 1 back} and damping. air: {rho slugs/ft3, a ft/s}; V in ft/s. Returns the state matrix. */
  function system(wing, air, V, Mach) {
    const M = Mach == null ? V / air.a : Mach, A = aero(wing.set, M), s = (wing.span || 2.5) / 2.5, U = V * 12 / s, q = .5 * air.rho / F.FT4 * (V * 12) ** 2 * s, m = wing.slugs / F.REF[wing.set], om = wing.freq.map(f => 2 * Math.PI * f), g = wing.g == null ? .02 : wing.g, MM = new Float64Array(N * N), t = tip(wing);
    for (let a = 0; a < N; a++) for (let b = 0; b < N; b++) MM[a * N + b] = (a === b ? m : 0) + t.m * t.z[a] * t.z[b] - q * A[2][a * N + b] / (U * U);
    const I = inv(MM), n = N * (2 + NL), S = Array.from({ length: n }, () => new Float64Array(n));
    for (let a = 0; a < N; a++) { S[a][N + a] = 1; for (let j = 0; j < NL; j++) { S[N * (2 + j) + a][N + a] = 1; S[N * (2 + j) + a][N * (2 + j) + a] = -U * B[j]; }
      for (let b = 0; b < N; b++) for (let k = 0; k < N; k++) { S[N + a][b] += I[a][k] * (q * A[0][k * N + b] - (k === b ? m * om[k] * om[k] : 0)); S[N + a][N + b] += I[a][k] * (q * A[1][k * N + b] / U - (k === b ? m * g * om[k] : 0)); for (let j = 0; j < NL; j++) S[N + a][N * (2 + j) + b] += I[a][k] * q * A[3 + j][k * N + b]; } }
    return S;
  }
  function tip(wing) { const w = wing.tip; if (!w || !w.lb) return { m: 0, z: [0, 0, 0, 0] }; const y = F.G.span, x = F.G.sweep * y + F.G.tip * w.at; return { m: w.lb / 386.1, z: F.get(wing.set, N).map(f => f.z(x, y)) }; }
  // every vibration at this speed: frequency (Hz) and damping (share of critical; negative grows)
  function vibrations(S) { return F.eig(S.map(r => Array.from(r, v => [v, 0]))).filter(l => l[1] > 5).map(l => ({ hz: l[1] / 2 / Math.PI, zeta: -l[0] / Math.hypot(l[0], l[1]), l })).sort((a, b) => a.hz - b.hz); }
  function worst(wing, air, V, Mach) { const v = vibrations(system(wing, air, V, Mach)).filter(x => x.hz > 2); return v.reduce((a, b) => b.zeta < a.zeta ? b : a); }
  function flutter(wing, air, Mach) { const top = Mach == null ? .96 * air.a : 3000; let a = null; const step = top / 40; for (let V = step; V <= top + 1; V += step) { const z = worst(wing, air, V, Mach).zeta; if (z < 0) { let lo = V - step, hi = V; for (let k = 0; k < 14; k++) { const m = (lo + hi) / 2; worst(wing, air, m, Mach).zeta < 0 ? hi = m : lo = m; } a = (lo + hi) / 2; break; } } return a; }
  function stepper(S) { const n = S.length, k1 = new Float64Array(n), k2 = new Float64Array(n), k3 = new Float64Array(n), k4 = new Float64Array(n), t = new Float64Array(n), f = (x, o) => { for (let i = 0; i < n; i++) { let s = 0; const r = S[i]; for (let j = 0; j < n; j++) s += r[j] * x[j]; o[i] = s; } };
    return (x, h) => { f(x, k1); for (let i = 0; i < n; i++) t[i] = x[i] + h / 2 * k1[i]; f(t, k2); for (let i = 0; i < n; i++) t[i] = x[i] + h / 2 * k2[i]; f(t, k3); for (let i = 0; i < n; i++) t[i] = x[i] + h * k3[i]; f(t, k4); for (let i = 0; i < n; i++) x[i] += h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]); }; }
  // the standard atmosphere up to 65,000 ft
  function atmosphere(ft) { const h = ft * .3048, T = h < 11000 ? 288.15 - .0065 * h : 216.65, p = h < 11000 ? 101325 * Math.pow(T / 288.15, 5.2559) : 22632 * Math.exp(-(h - 11000) / 6341.6); return { rho: p / 287.05 / T / 515.379, a: Math.sqrt(1.4 * 287.05 * T) / .3048 }; }
  root.Live = { N, NL, fit, aero, system, vibrations, worst, flutter, stepper, atmosphere, tip };
  if (typeof module !== "undefined") module.exports = root.Live;
})(typeof window === "undefined" ? globalThis : window);
