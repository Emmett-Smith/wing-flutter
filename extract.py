"""Mode shapes from the scanned tables in NASA TM 100492 (pages 9-32 of the PDF), read three times: two fresh OCR passes and the scan's own text layer, which then vote.
The report labels its slope columns dz/dx and dz/dy, but the numbers only fit if they are rotations: the first is dz/dy, the second is -dz/dx.
Joints form an 11 x 11 grid. Where readings disagree, the one that fits the neighbouring joints and slopes wins.
A leading '-.' is a minus sign; a '-' with no point after it is a misread decimal point.
Needs scratch/ocr, scratch/ocr2 and the PDF in ref/."""
import json, re, subprocess
import numpy as np
root, tip, span, le = 21.96, 14.496, 30.0, 31.866 / 30
XY = np.zeros((11, 11, 2))
for j in range(11):
    y = 3.0 * j; x = le * y + (root + (tip - root) * y / span) * np.arange(11) / 10; x[5] = 10.75 + 28.75 * y / span; XY[j, :, 0] = x; XY[j, :, 1] = y

def value(tok):
    m = re.search(r"(\d{3})\D{0,3}?([+-])(\d\d)$", tok)
    return None if not m else (int(m[1]) / 1000 * 10.0 ** (int(m[3]) * (1 if m[2] == "+" else -1)))
def signed(tok):
    v = value(tok); return None if v is None else v * (-1 if re.match(r"[-+~—–]+\s*[.,]|[-+~—–]{2,}", tok) else 1)
def readings(page):
    """for each joint, up to three signed readings of z, dz/dx, dz/dy"""
    out = {}
    def add(j, t):
        if len(t) >= 3 and 1 <= j <= 121: out.setdefault(j, []).append([signed(q) for q in t[-3:]])
    for s in open(f"scratch/ocr/p-{page:02d}.png.txt"):
        m = re.match(r"\s*(\d{1,3})(?=[\s.+-])(.*)", s.strip())
        if m and s.count("*") < 3 and len(m[2].split()) == 5: add(int(m[1]), m[2].split())
    txt = subprocess.run(["pdftotext", "-layout", "-f", str(page), "-l", str(page), "ref/tm100492.pdf", "-"], capture_output=True, text=True).stdout
    for src in (open(f"scratch/ocr2/p-{page:02d}.png.txt").read(), txt):
        for s in src.split("\n"):
            m = re.match(r"\s*(\d{1,3})\s+(.*)", s)
            if not m or s.count("*") >= 3: continue
            r = re.sub(r"[•·]", ".", m[2]); r = re.sub(r"[OQ]", "0", re.sub(r"[IlL]", "1", r.replace("i", "1").replace("S", "5")))
            t = re.findall(r"[-+~—–]*\s*[.,]?\s*\d\s?\d\s?\d[^\d+—–~-]{0,3}[~.,\s]*[-+—–~]+\s*\d\d", r)
            t = [re.sub(r"[~—–]", "-", re.sub(r"\s", "", q)) for q in t]
            t = [re.sub(r"(\d{3})\D*?([+-])-?(\d\d)$", r"\1E\2\3", q) for q in t]
            if len(t) == 5: add(int(m[1]), t)
    return out

def neighbours(v, j, c):
    """what the joints around j say its value should be: straight-line steps using the slopes at both ends"""
    r, i = divmod(j, 11); q = []
    for dr, di, sl in ((0, 1, 1), (0, -1, 1), (1, 0, 2), (-1, 0, 2)):
        R, I = r + dr, i + di
        if not (0 <= R < 11 and 0 <= I < 11): continue
        n = 11 * R + I; d = XY[r, i] - XY[R, I]; mid = (v[1:, j] + v[1:, n]) / 2
        if c == 0: q.append(v[0, n] - mid[1] * d[0] + mid[0] * d[1])
        elif sl == 1: q.append(v[c, n])
    if c and 0 < i < 10: q = [(v[c, j - 1] + v[c, j + 1]) / 2]
    q = [x for x in q if x == x]; return np.median(q) if q else np.nan
def mode(p1, p2):
    got = {}
    for p, keep in ((p1, range(1, 62)), (p2, range(62, 122))): got.update({k: v for k, v in readings(p).items() if k in keep})
    v = np.full((3, 121), np.nan); cand = {}; votes = np.zeros((3, 121), int)
    for j in range(121):
        for c in range(3):
            if 2 <= j <= 8: v[c, j] = 0; votes[c, j] = 9; continue      # clamped to the wall
            q = [round(r[c], 8) for r in got.get(j + 1, []) if r[c] is not None and abs(r[c]) < 1e3]
            if q: best = max(set(q), key=q.count); v[c, j] = best; votes[c, j] = q.count(best); cand[c, j] = sorted(set(q) | {-x for x in q})
    n = int((votes[0] >= 2).sum()); scale = np.nanpercentile(np.abs(v), 95, axis=1); changed = set()
    for _ in range(6):                                                    # unsure readings: take the candidate that agrees with the neighbours
        for c in (1, 2, 0):
            for j in range(121):
                e = neighbours(v, j, c)
                if e != e: continue
                if votes[c, j] >= 2:                                      # an agreed reading only gives way to another reading that fits far better
                    b = min(cand.get((c, j), [v[c, j]]), key=lambda x: abs(x - e))
                    if abs(v[c, j] - e) > .25 * scale[c] and abs(b - e) < .2 * abs(v[c, j] - e): v[c, j] = b; changed.add((c, j))
                    continue
                q = cand.get((c, j), []); b = min(q, key=lambda x: abs(x - e)) if q else np.nan
                new = b if q and abs(b - e) < max(.12 * scale[c], .15 * abs(e)) else e
                if not (v[c, j] == new): v[c, j] = new; changed.add((c, j))
    odd = [(j + 1, round(float(v[0, j]), 2), round(float(neighbours(v, j, 0)), 2)) for j in range(121) if not 1 <= j <= 9 and abs(v[0, j] - neighbours(v, j, 0)) > .05 * scale[0]]
    return v, n, sum(c == 0 for c, _ in changed), odd
def mass(Z, slugs):
    """generalized mass of a mode for a solid wing whose thickness follows the airfoil: should be 1 in the report's units"""
    n = 200; u = (np.arange(n) + .5) / n; th = np.interp(u, *zip(*[(0, 0), (.0125, .0098), (.025, .0133), (.05, .0184), (.1, .0252), (.2, .0338), (.3, .0382), (.4, .0399), (.5, .0390), (.6, .0350), (.7, .0288), (.8, .0206), (.9, .0108), (1, .0004)]))
    X = (XY[..., 0].ravel() - 23) / 23; tot = m = 0
    for j in range(n):
        y = 30 * u[j]; c = root + (tip - root) * u[j]; zj = [np.interp(y, 3 * np.arange(11), Z.reshape(11, 11)[:, i]) for i in range(11)]; fr = np.arange(11) / 10; fr[5] = (10.75 + 28.75 * u[j] - le * y) / c; z = np.interp(u, fr, zj); dm = c * th * c; tot += dm.sum(); m += (dm * z * z).sum()
    return m / tot * slugs / 12
if __name__ == "__main__":
    out = {"xy": XY.reshape(-1, 2).round(4).tolist()}
    for name, first, slugs, fr in (("solid", 9, .14658, [14.1201, 50.9125, 68.9416, 122.2556, 160.5292]), ("weakened", 21, .12764, [9.5992, 38.1650, 48.3482, 91.5448, 118.1132])):
        out[name] = dict(freq=fr, slugs=slugs, z=[], sx=[], sy=[]); print(name)
        for k in range(5):
            v, n, bad, odd = mode(first + 2 * k, first + 2 * k + 1); z = v[0]; out[name]["z"].append([round(float(q), 4) for q in z]); out[name]["sx"].append([round(float(-q), 5) for q in v[2]]); out[name]["sy"].append([round(float(q), 5) for q in v[1]]); Z = z.reshape(11, 11)
            print(f"  mode {k+1}: two or more readings agree at {n}, settled by neighbours {bad}; generalized mass {mass(z, slugs):.3f}; tip {np.round(Z[10], 1)[[0, 5, 10]]}; still odd {odd}")
    open("web/modes.js", "w").write("(typeof window === 'undefined' ? globalThis : window).MODES = " + json.dumps(out, separators=(",", ":")) + ";\n")
