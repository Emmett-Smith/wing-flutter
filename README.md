# Fly it till it breaks

Fly a wing too fast and the air can start feeding its own shaking until the wing tears itself apart. That is flutter. This is a 3D simulator of it, checked against real NASA wind tunnel runs. The airflow, vibration and flutter math are written from scratch.

**[Open it](https://emmett-smith.github.io/wing-flutter/web/)**, or download and open [web/index.html](web/index.html). No install, works offline.

![The wing snapping just past flutter speed](screenshots/snap.png)

Things to try: press "Speed up until it breaks", then put the small weight at the front or the back of the tip and do it again. Or pick a NASA run and see how close the prediction gets.

## Does it match NASA?

| 19 wind tunnel runs, Mach 0.34 to 0.96 | Speed | Shaking rhythm |
| --- | ---: | ---: |
| Typical error (median) | 2.7% | 3.1% |
| Worst error | 12.3% | 9.9% |
| Runs within 6% | 16 of 19 | |

The model got each wing's shape, weight and still-air vibration, plus the air it flew in. The [test plan](PROTOCOL.md) was written before any flutter speed was computed, and nothing was adjusted to fit. NASA's own 1963 calculation reported about 6%.

It also said "no flutter yet" for the two runs where NASA saw none, by a margin of 6 to 8%.

![Where the air feeds the shaking](screenshots/energy.png)

Red is where the air pushes the shake along. Blue is where it holds it back.

## How it works

1. **The wing** (`extract.py`). NASA's 1987 report prints how the wing vibrates at 121 points, but only as a scan. Three separate readings vote on each number, and neighbouring points settle ties. As a check, each vibration shape should give a mass of 1 in the report's units. The four used here give 0.95 to 1.02.
2. **The air** (`web/dlm.js`). The doublet lattice method: 160 panels, each stirring the air for all the others with a delay as the wing moves. It matches Theodorsen's exact answer for a heaving wing.
3. **Flutter** (`web/flutter.js`). Couple the two and find the speed where a small shake stops dying out.
4. **Live view** (`web/live.js`). The same air forces fitted with short "memory" terms so the wing can move in real time.

Two finds along the way: the slope columns in NASA's vibration tables are mislabeled (they only add up as slopes along the other direction), and at Mach 0.85 the printed speed and pressure disagree by about 15%.

## Honest limits

- It stops at Mach 0.96. Shock waves form near the speed of sound, and this kind of model can't see them. The five worst errors are between Mach 0.85 and 0.96, all too high, which is the unsafe direction. NASA's four runs at Mach 1 and above are not covered.
- Against the speed implied by NASA's printed pressure, the Mach 0.85 run would be 17% off, not 9%.
- The wing breaks when its tip bends 8 inches. That number is my choice. After flutter starts, real wood and real air would behave differently.
- The live view is within 2.5% of the scored solver.
- Tip weight, stiffness and altitude results are predictions with no test behind them.
- Two sting-mounted runs were left out of the score, as planned, because the wing root could move. The model was within 1.4% on their speeds.

## Run it

```bash
node --test tests/*.js            # 11 tests, a few seconds
node score.js > results-raw.jsonl # score every run, about 20 seconds
node stats.js results-raw.jsonl
node build-aero.js 0 1 && node build-aero.js join && node build-results.js   # rebuild the page's data
```

Needs Node 18 or later and nothing else. To redo the scan reading, put [NASA TM 100492](https://ntrs.nasa.gov/api/citations/19880001820/downloads/19880001820.pdf) in `ref/tm100492.pdf`, render pages 9 to 34 at 400 dpi, and run Tesseract twice (`--psm 6`, with and without a digits-only whitelist) into `scratch/ocr` and `scratch/ocr2`. Then run `extract.py`.

Data: Yates, *AGARD Standard Aeroelastic Configurations for Dynamic Response I: Wing 445.6*, NASA, 1987. Method: Albano and Rodden, 1969. Drawing: [three.js](https://threejs.org) (MIT). Font: Archivo (OFL). Built with AI assistance.
