# Test plan

Written Dec 26, 2026, before this code had computed any flutter speed. I had seen NASA's measured table, and I know from published papers that this kind of airflow model does well at low speed and worse near the speed of sound.

**Question.** Given only a wing's shape, weight, how it vibrates in still air, and the air density, how close does a from-scratch model get to the airspeed where the wing really starts to flutter?

**Truth.** NASA TM 100492 (Yates, 1987), Tables I to III: wing 445.6 tested in the Langley Transonic Dynamics Tunnel, 1961.

**Scored.** Every wall-mounted point below Mach 1 where the wing fluttered. Points at Mach 1 and above are outside the airflow model and are listed as not covered. The two sting-mounted points are listed but not scored, because their root could move. The two no-flutter runs are checked as a yes or no.

**Method, fixed now.**
- Airflow: doublet lattice, 10 panels along the chord by 16 along the span, mirrored at the wall. A finer grid is run only to check that the answer has settled.
- Structure: NASA's computed mode shapes, the first four modes, with each wing's own measured frequencies and mass. Structural damping 0.02, as NASA suggests.
- For each point, use the measured Mach number and density, and find the speed where the net damping reaches zero.
- Nothing is tuned to the measured flutter speeds. If a bug fix changes the results, the before and after both get reported.

**Score.** Predicted speed over measured speed, typical and worst error, and the same for flutter frequency. The comparison is NASA's own 1963 calculation, stated as within about 6%.

## Notes added after scoring

- The plan says the tunnel tests were in 1961. The report only gives a 1963 publication date, so the README uses that.
- At Mach 0.85, NASA's printed speed (977.8 ft/s) and printed pressure (64.2 lb/sq ft) disagree. The pressure implies 910 ft/s. The score uses the printed speed (9% off). Against 910 it would be 17% off.
- The live 3D view uses a fitted version of the airflow that is within 2.5% of the scored solver. The score never uses it.
