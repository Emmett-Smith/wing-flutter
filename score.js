// node score.js [chord panels] [span panels] [modes] [part] [parts]: predicted against measured flutter for every subsonic run
const F = require("./web/flutter.js"), N = require("./web/nasa.js"), fs = require("fs"), [nc = 10, ns = 16, nm = 4, part = 0, parts = 1] = process.argv.slice(2).map(Number), out = [];
const Ms = [...new Set(N.runs.filter(r => r.M < 1).map(r => N.wings[r.wing].set + r.M))].filter((_, i) => i % parts === part), T = {};
for (const r of N.runs) { const w = N.wings[r.wing], key = w.set + r.M; if (r.M >= 1 || !Ms.includes(key)) continue; T[key] = T[key] || F.table(w.set, r.M, nc, ns, nm); const f = F.flutter(T[key], w, r.rho); out.push({ ...r, pV: f && +f.V.toFixed(1), pw: f && +f.omega.toFixed(1), ratio: f && +(f.V / r.V).toFixed(4), wratio: f && r.omega ? +(f.omega / r.omega).toFixed(4) : null }); }
for (const o of out) console.log(JSON.stringify(o));
