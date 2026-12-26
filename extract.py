"""Pull the mode shapes out of the scanned NASA report's text layer, and repair reading errors using neighbours.
Joints form an 11 x 11 grid: 11 along the chord, 11 along the span."""
import json, re, sys
import numpy as np
L = open("ref/tm.txt", errors="replace").read().split("\n")
def num(s):
    s = s.replace(" ", "").replace("O", "0").replace("I", "1").replace("l", "1").replace("£", "E").replace("F_", "E").replace("F,", "E").replace("B+", "E+").replace("_", "").replace(",", "")
    try: return float(s)
    except ValueError: return None
def joints():
    root, tip, span = 21.96, 14.496, 30.0; le = 31.866 / 30.0; out = np.zeros((11, 11, 2)); frac = np.arange(11) / 10
    for j in range(11):
        y = 3.0 * j; c = root + (tip - root) * y / span; x = le * y + frac * c; x[5] = 10.75 + (39.5 - 10.75) * y / span; out[j, :, 0] = x; out[j, :, 1] = y
    return out
XY = joints()
def modes(start, end):
    """rows of joint, x, y, z, dz/dx, dz/dy; three or more columns can be misread, so keep what parses"""
    got, mode, freq = {}, None, {}
    for s in L[start:end]:
        m = re.search(r"\(\s*([a-f])\s*\)\s*Mode\s*([1-6])", s)
        if m: mode = "abcdef".index(m[1]); f = re.search(r"=\s*([\d.]+)", s); freq[mode] = float(f[1]) if f else None
        elif re.search(r"\(\s*([b-f])\s*\)", s) and "onc" not in s: pass
        t = re.sub(r"(?<=[-.])\s+(?=[\d.O])", "", s.replace("*", " ")).split()
        if mode is None or not t or not re.fullmatch(r"[\dIlO]{1,3}", t[0]): continue
        j = num(t[0])
        if j is None or not 1 <= j <= 121 or len(t) != 6: continue
        got[mode, int(j)] = [num(v) for v in t[1:]]
    return got, freq
def repair(got, k):
    """Fit a smooth surface through deflections and both slopes; readings far off it are misreads and take the surface's value."""
    x, y = XY[..., 0].ravel(), XY[..., 1].ravel(); X = (x - 23) / 23; Y = y / 30
    P = [(a, b) for a in range(6) for b in range(1, 8) if a + b <= 8] + [(a, 0) for a in range(5)]
    f = lambda: np.column_stack([X ** a * Y ** b for a, b in P]); fx = np.column_stack([(a * X ** (a - 1) if a else 0 * X) * Y ** b / 23 for a, b in P]); fy = np.column_stack([X ** a * (b * Y ** (b - 1) if b else 0 * Y) / 30 for a, b in P])
    v = np.full((121, 3), np.nan)
    for j in range(1, 122):
        r = got.get((k, j))
        if r: v[j - 1] = [np.nan if q is None else q for q in r[2:5]]
    A = np.vstack([f(), 4 * fx, 4 * fy]); b = np.concatenate([v[:, 0], 4 * v[:, 1], 4 * v[:, 2]]); ok = ~np.isnan(b); raw = ok.copy()
    for _ in range(40):
        c = np.linalg.lstsq(A[ok], b[ok], rcond=None)[0]; e = np.abs(A @ c - b); s = np.nanmedian(e[ok]) * 1.48; new = raw & (e < max(6 * s, .02 * np.nanmax(np.abs(b[ok]))))
        if (new == ok).all(): break
        ok = new
    z = np.where(ok[:121], v[:, 0], (f() @ c)); return z, int(raw[:121].sum()), int((raw[:121] & ~ok[:121]).sum()), [round(float(q), 8) for q in c], float(np.sqrt(np.mean((A @ c - b)[ok] ** 2)))
if __name__ == "__main__":
    i3 = next(i for i, s in enumerate(L) if re.search(r"Table\s+3\.-\s+Calculated", s)); i4 = next(i for i, s in enumerate(L) if re.search(r"Table\s+4\.-\s+Calculated", s)); out = {}
    for name, a, b in (("solid", i3, i4), ("weakened", i4, i4 + 900)):
        got, freq = modes(a, b); print(name, freq); out[name] = dict(freq=freq, z=[])
        for k in range(6):
            z, n, bad, c, rms = repair(got, k); out[name]["z"].append([round(float(q), 5) for q in z]); Z = z.reshape(11, 11)
            print(f"  mode {k+1}: read {n} of 121, replaced {bad}; root {np.round(Z[0], 2)[[0, 5, 10]]} tip {np.round(Z[10], 2)[[0, 5, 10]]} fit rms {rms:.3f}")
    json.dump(out, open("ref/modes.json", "w"))
