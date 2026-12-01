# Departures from the Capsis SamsaraLight library

SamsaRaLight re-implements the SamsaraLight ray-tracing model (Courbaud
et al. 2003) of the Capsis platform. The reference implementation is the
Capsis SamsaraLight library: `SLLighterLegacy` (energy balance of the
rays), `SLModel` (search of the trees that can intercept a ray), the
crown and trunk classes (`SLCrownPart*`, `SLTrunk`) and
`SLBeamSetFactory` (sky discretisation into rays). SamsaRaLight follows
the Capsis assumptions. When a difference is found, the package is
aligned on Capsis, unless the difference corrects a numerical or
geometrical error of the ray tracing. This page lists all the known
differences, their reason and their consequences on the results. It is
updated with each version (see also the
[NEWS](https://natheob.github.io/SamsaRaLight/news/index.md)).

## 1. Departures kept on purpose

These differences correct errors of the ray tracing (or use information
that Capsis does not have). Results of SamsaRaLight differ from Capsis
in these cases.

| Topic | Capsis | SamsaRaLight | Since | Consequences |
|----|----|----|----|----|
| Crown fractions (`8E`, `4P`): target on a cut plane | A ray running along a cut plane can be counted in two fractions, and a cut-plane point equal to the target is counted twice (the interception is then dropped) | A target within 1e-10 of a vertical cut plane is placed on it; a ray along a cut plane is attributed to one fraction only; a cut-plane point equal to the target is counted once | 1.1.0 | Exact path lengths when trees lie exactly on cell-centre coordinates (e.g. `data_bechefa`); in adversarial tests, wrong path lengths went from 37,292 (`8E`) and 14,395 (`4P`) to 0 out of 300,000 rays |
| Trees tested for a ray: forward reach | The trees that can intercept a ray are searched in a rectangle along the ray, bounded forward where the ray passes above the highest tree | The forward bound is extended by the maximum crown radius | 1.1.0.9003 | A tree whose centre lies beyond this point can still reach the ray with its crown; such crossings were missed, mostly for wide crowns and steep rays. Targets near wide crowns are darker: sensors, cells and tree-level outputs (`e`, `epot`, `lci`, `rci`); up to −0.047 in sensor PACL in our tests (broadleaved crowns of radius up to 11 m) |
| Trees tested for a ray: position of a sensor in its cell | The rectangle is built from the centre of the target’s cell; its margin covers the position of a tree in its cell, not that of the target | Toward sensors, the margin also covers the position of the sensor in its cell (one list of tested trees for cells, as in Capsis, and a wider one for sensors) | 1.1.0.9004 | Sensors only (a cell is its own centre). Crossings at the edge of the rectangle were missed depending on the sensor position; up to −0.046 in sensor PACL in our tests. No extra cost for cells |
| Height used to bound the search | Maximum tree height given by the simulator, × 1.25 | Maximum tree height of the stand (exact) | (always) | None on the results: with the two corrections above the bound is exact, a margin would only test more trees |
| Height of a trunk base relative to the target | Tolerance of 1e-6 on the bounding box of the trunk | Same, and differences below 1e-9 between the trunk base and the target height are set to 0 | before 1.1.0 | Numerical only (rounding errors) |

## 2. Former departures, now aligned on Capsis

These differences were errors of earlier SamsaRaLight versions. Results
computed with these versions must be recomputed in the cases listed.

| Topic | Earlier SamsaRaLight | Now (as Capsis) | Since | Results to recompute |
|----|----|----|----|----|
| Paraboloid crowns (`P`, `4P`) with an odd number of interception points | Undefined behaviour | Interception ignored | 1.1.0 | ≤ 1.0.2 with `P` or `4P` crowns |
| Crown fractions (`8E`, `4P`): rounding tolerance and particular cases | Missing | Capsis tolerance and particular cases | 1.1.0 | ≤ 1.0.2 with `8E` or `4P` crowns |
| Trunks | Position not initialised; cylinder up to the tree top | Cylinder from the ground to the crown base | 1.1.0 | ≤ 1.0.2 with trunk interception (default in [`run_sl()`](https://natheob.github.io/SamsaRaLight/reference/run_sl.md)) |
| Trunks in the energy balance | Crown parts behind a trunk ignored; a trunk reduced the potential energy of its own crown; a porous crown let the ray through a trunk behind it | A trunk takes all the remaining energy of the ray; the crown parts behind it still count in the potential energy of their tree; the own crown is not reduced | 1.1.0 | ≤ 1.0.2 with trunk interception: `epot`, `lci`, `rci` |
| Order of interceptions at equal distance | Unstable | Stable | 1.1.0 | Rare ties only |
| Energy of a sensor or cell | Energy above the canopy minus the intercepted energy: on a slope, the energy of the sky directions hidden by the slope was counted as received by sensors | Sum of the energies reaching the target along the traced rays; relative energies capped at 1 (horizontal plane: total, direct and diffuse; slope plane: direct and diffuse) | 1.1.0.9001 | ≤ 1.1.0, sensors on sloping stands: a constant shift of PACL per stand (up to −0.12 on steep stands in our tests); cells, trees and flat stands unchanged |

## 3. As in Capsis, but open to discussion

These choices follow Capsis and are kept. They are listed because they
can matter in some applications.

- **Overlapping crowns.** When a ray crosses several crowns that
  overlap, the intercepted energy is shared between trees by sorting the
  crossings by their midpoint. Ground light is not affected, but the
  light intercepted by each tree (`e`, `lci`) depends on how crowns are
  discretised (e.g. `E` vs `8E`) where crowns overlap.
- **Porous crowns and the torus.** With porous envelopes, the openness
  of a tree is applied once per ray, even when the ray crosses the tree
  and one of its copies in the torus borders.
- **Reference above the canopy on slopes.** On a horizontal plane, the
  energy above the canopy covers all sky directions above the minimum
  angle, while rays are traced only if they reach the slope above it: an
  unshaded sensor on a slope does not receive exactly 100 % (relative
  energies are capped at 1).
- **Targets inside a trunk.** A sensor or a cell centre located inside a
  modelled trunk receives no energy (PACL = 0, `punobs` = NaN). For
  sensors, this usually reveals a mapping error; for cells, it is an
  artefact of small cells.

## 4. Not departures

- Unexpected numbers of interception points are ignored as in Capsis;
  SamsaRaLight counts them and reports them in a single warning.
- [`precompute_sl_geometry()`](https://natheob.github.io/SamsaRaLight/reference/precompute_sl_geometry.md)
  and
  [`estimate_pacl_from_geometry()`](https://natheob.github.io/SamsaRaLight/reference/estimate_pacl_from_geometry.md)
  are an exact reformulation of the light on sensors and cells (same
  results as
  [`run_sl()`](https://natheob.github.io/SamsaRaLight/reference/run_sl.md)
  up to rounding errors).
- Additional outputs (e.g. `rci`, `punobs`) do not change the model.

## 5. To be checked against Capsis

- Symmetric crowns (`P`, `E`, `2E`): SamsaRaLight uses the mean of the
  provided radii as crown radius.
