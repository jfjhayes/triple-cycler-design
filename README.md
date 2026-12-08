# triple-cycler-design

Search and optimisation of Venus-Earth-Mars triple cyclers, in support of ENG5041P Individual Project 5 at the James Watt School of Engineering, University of Glasgow. The trajectory model follows Jones, Hernandez and Jesick, *Low Excess Speed Triple Cyclers of Venus, Earth, and Mars*, AAS 17-577 (2017).

<p align="center"><img src="docs/EMEVVE_rotating.gif" width="480" alt="EMEVVE cycler in a frame that turns with the Earth"></p>

*The best one-synodic cycler found: EMEVVE, 114 m/s per cycle with DSMs and unpowered flybys, 2026-2046 (122 m/s in full DE430 gravity). The frame turns with the Earth (blue, right). Venus is yellow and Mars is red.*

## Requirements

- MATLAB with the Optimization, Global Optimization and Parallel Computing toolboxes (tested with R2026a).
- `lambertMR.m`, the Lambert solver by C. Colombo. This repository does not include it. Put your copy in `src/core`.

Run `setup` to add the folders to the MATLAB path.

## Model

- Each leg is a Lambert arc. The search tries all revolution counts up to `maxRevs` and both branches.
- A flyby turns the incoming v∞ onto the outgoing v∞. A tangential periapsis burn corrects the difference in speed. A flyby is feasible if the burn is 0.2 km/s or less and the altitude is 100-100,000 km.
- The taxi ΔV is the burn from a 100 km circular parking orbit onto the transit hyperbola.
- A two-synodic cycle is 4671 days. A one-synodic cycle is 2335.5 days.

## Broad search

`broadSearch` finds cyclers of a fixed itinerary family, for example `EMEVVE`. It solves every leg on a date grid, then uses dynamic programming to find the best chain. It can chain cycles, and it checks the flyby that connects one cycle to the next. `verifyChain` checks a solution independently.

`examples/runBroadSearch` finds two chained EMEVVE cycles from 2022. The best chain has a mean transit v∞ of 3.33 km/s, and each flyby dV is 125 m/s or less. The paper gives 3.55 km/s.

## Deep-space manoeuvres

`refineDSM` starts from a `broadSearch` chain. It adds one deep-space manoeuvre (DSM) to each leg and optimises all dates and DSMs with fmincon. The flybys can be powered or ballistic.

`nbodyCheck` solves a `refineDSM` result again in full DE430 gravity (Sun, planets and Moon) with multiple shooting.

## Genetic algorithm (legacy)

1. Set `startPlanet` in `defineParams`: 3 (Earth) for outbound, 4 (Mars) for inbound.
2. Run `GA3`, then `constrainedOptimiser`.
3. Run `plotCycler`.

The broad search finds many more feasible cyclers than the genetic algorithm for the same computation time so the GA is partially deprecated.

## Ephemeris

The default ephemeris uses Standish mean orbital elements (1800-2050). The error is up to approximately 0.1 million km. To use JPL DE430:

1. Download `header.430_572` and `ascp1950.430` from https://ssd.jpl.nasa.gov/ftp/eph/planets/ascii/de430/ into `cache/de430`.
2. Call `ephemerisModel('de430')`.

`de430State` agrees with the JPL test file `testpo.430` to approximately 2 mm.

## One-synodic-period studies

Run these from `studies` in this order. Each study writes to `results/<ephemeris>`.

1. `oneSynodicSurvey`: single cycles for all families, 2022-2026.
2. `verifyOneSynodic`: independent checks, transit times and close approaches.
3. `chainOneSynodic`: do the cycles repeat?
4. `chainOneSynodicRelaxed`: smallest flyby ΔV for three repeated cycles.
5. `refineOneSynodicDSM`: smallest DSM ΔV for three repeated cycles.
6. `de430Check`: steps 1-4 again with DE430.
7. `sweepOneSynodic`: three-cycle and five-cycle chains for start years 2022-2039, refined with DSMs.
8. `animateOneSynodic`: GIFs of the best cycler of each family from step 7, in `results/anim`.
9. `nbodyEMEVVE`: the best cycler from step 7 in full gravity.
