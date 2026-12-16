# printed-beam-topology

[![tests](https://github.com/tunassahin/printed-beam-topology/actions/workflows/tests.yml/badge.svg)](https://github.com/tunassahin/printed-beam-topology/actions/workflows/tests.yml)
[![build](https://github.com/tunassahin/printed-beam-topology/actions/workflows/build.yml/badge.svg)](https://github.com/tunassahin/printed-beam-topology/actions/workflows/build.yml)

**Same 9.5 g of PLA, four layouts.** Which beam is stiffest? This project predicts it with finite elements, prints all four, and measures them in three-point bending.

![Stress maps of the four designs under a 1 kg load](docs/designs.png)

| | design | how it was made | predicted stiffness | vs. solid bar |
|---|---|---|---|---|
| A | solid bar, 8 mm deep | hand-sized | 10.9 N/mm | 1.0× |
| B | Vierendeel (full depth, 8 openings) | opening width solved for equal mass | 23.6 N/mm | 2.2× |
| C | Warren truss, 7 bays | diagonal width solved for equal mass | 54.1 N/mm | 5.0× |
| D | topology-optimised | SIMP, from a blank design domain | **63.0 N/mm** | **5.8×** |

Without being told anything about trusses, the optimiser turns the blank domain into a truss. It ends up 17 % stiffer than the textbook Warren truss: it thickens the members that carry the most force and changes the diagonal angles towards the supports.

## The rules (so the comparison is fair)

- Every specimen is 170 mm long, at most 16 mm deep and 6 mm thick, and printed flat with the same settings.
- Between the supports, every design uses exactly **1200 mm²**, half of the 150 × 16 mm design region. That is about 9.5 g of PLA at 100 % infill.
- Beyond the supports, all four have the same 10 × 4 mm end tabs. These only give the specimen a place to sit.
- The load case is three-point bending: 150 mm span, load from a 6 mm wide stirrup at mid-span.

## Analysis

- **2D plane-stress FEM written from scratch**: bilinear Q4 elements with 2 × 2 Gauss integration, on a pixel grid where every design is rasterised.
  - The supports are single-node rollers, so the beam ends can rotate as they would on a round nose. The load is distributed over the stirrup width.
  - Validation: on the solid bar the FEM matches Timoshenko beam theory within 0.3 %. Stiffness changes by less than 1 % from a 0.5 mm grid to a 0.125 mm grid.
- **Topology optimisation**: SIMP with penalty 3, a 1.5 mm cone density filter (the thinnest members come out about 2 mm wide, five widths of a 0.4 mm nozzle), an optimality-criteria update and passive solid pads under the load and supports. It runs on half the span using the symmetry plane, then is mirrored.
  - The density field is converted to geometry by contouring at the level that gives exactly the target area, then extruded to STL.
- **Strength estimate**: the peak von Mises stress away from the contact pads, against 45 MPa for printed PLA. Treat it as ±20 %; failure of printed parts depends strongly on layer bonding and print quality.

| | k [N/mm] | deflection per kg [mm] | peak stress per kg [MPa] | first failure, estimate |
|---|---|---|---|---|
| A | 10.85 | 0.90 | 5.6 | ~8 kg |
| B | 23.55 | 0.42 | 6.3 | ~7 kg (opening corners) |
| C | 54.06 | 0.18 | 2.3 | ~19 kg |
| D | 63.04 | 0.16 | 1.8 | ~25 kg |

All values use E = 3.0 GPa and ν = 0.35, and come from a 0.125 mm grid (`out/predictions.json`).

## The experiment

![Test plan](docs/predictions.png)

The modulus of printed PLA depends on the printer and the settings, so it is **calibrated on specimen A**, whose behaviour beam theory predicts exactly. B, C and D are then a blind test of the model.

Set-up, using only household items:

1. Two equal stacks of books, with the printed support noses (`support_nose.stl`) on top, 150 mm apart.
2. Slide the load stirrup (`load_stirrup.stl`) to mid-span and hang a bag from it with a cord.
3. Load in steps with 1 kg packs (rice, pasta, sugar) or 1 L water bottles:
   - A and B: 1, 2, 3 and 4 kg;
   - C and D: 2, 4, 6, 8 and 10 kg.

   Every step stays below about half the predicted failure load. Wait 30 s after each step, then take the photo.
4. Fix a phone 25–30 cm in front of the beam with 2× zoom and trigger it remotely. Deflection is measured from the photos by locating the beam's bottom edge 10 mm either side of the stirrup. The beam's own 16 mm depth is the scale bar, giving sub-0.1 mm resolution.
5. Unload and take one more photo to check for permanent set.

**Print settings:** PLA, 0.4 mm nozzle, 0.2 mm layers, 3 walls, 100 % rectilinear infill. Print all four specimens on the same plate, lying flat as exported. Weigh them: each should be 9.5 ± 0.3 g.

**Measured results:** *in progress. This section will be filled in with the load–deflection data, the calibrated modulus and the prediction error for B, C and D.*

## Run it

```bash
pip install -r requirements.txt
python beamstudy.py      # topology optimisation (~2 min) + analysis + STLs + predictions -> out/
python figures.py        # docs/designs.png, docs/predictions.png
pytest                   # 9 tests, ~2 s
```

The `build` workflow regenerates everything in `out/` and `docs/` on every change, so the printed STLs always match the code.

| file | contents |
|---|---|
| `beamstudy.py` | geometry of the four designs, Q4 FEM, SIMP topology optimisation, STL export, test fixtures |
| `figures.py` | README figures |
| `out/*.stl` | the four specimens, two support noses (print 2×) and the load stirrup |
| `out/predictions.json` | stiffness, deflection, stress and failure estimates |
| `tests/` | element patch test, Timoshenko validation, equal-mass checks, optimiser symmetry, STL integrity |

## References

- O. Sigmund, *A 99 line topology optimization code written in Matlab*, Struct. Multidisc. Optim. 21 (2001) 120–127.
- E. Andreassen et al., *Efficient topology optimization in MATLAB using 88 lines of code*, Struct. Multidisc. Optim. 43 (2011) 1–16.
- M. P. Bendsøe, O. Sigmund, *Topology Optimization: Theory, Methods and Applications*, Springer (2003).

MIT licence.
