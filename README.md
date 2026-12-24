# Revised Python implementation (machines-4755901, revision 1)

Requirements: Python 3.10+, numpy, scipy (HiGHS), matplotlib.

- `cdpr.py` – geometry, inverse kinematics, wrench matrix, mast tilt, RWS vertices, feasibility test (capacity margin + HiGHS LP fallback)
- `pit2.py`, `pitlib.py` – idealized pit, sag-limited tensions, clearance test, grid-free bisection
- `ref2.py` – reference robot, disturbance levels A–D (Tables 5 and 8, Fig. 5): `python ref2.py 60 40 1 2 3 4 5`
- `ref_ori.py` – crossed/parallel layouts and orientations (Table 7)
- `pit_all.py base|oat|tilt|wind|ori` – pit floor, one-at-a-time, combined/larger tilts, wind speed and moment, orientations
- `drag.py` – cable-drag bound; `eps_sweep.py` – sag limit sweep; `clr_samp.py` – clearance sampling (40 vs 400 points)
- `pit_cap.py`, `pit_h.py` – feasible mass and coverage versus height; `pit_wall.py` – walls; `gconv.py` – grid convergence
- `fk.py` – positioning error with and without inclinometer correction
- `figs.py`, `fig_sens.py` – figures; `res_*.json` – result logs
