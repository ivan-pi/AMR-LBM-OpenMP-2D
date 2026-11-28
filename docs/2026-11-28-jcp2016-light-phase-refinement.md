# Velocity disturbances inside the bubble with the JCP 2016 model

28 November 2026

With the JCP 2016 model and the refinement criterion of the paper (the
gradient of C alone), the rising bubble shows spots in the velocity at block
corners inside the bubble. They come from coarse blocks in the light phase.
The JCP 2016 model now uses the criterion of the PRE 2017 model, which keeps
the light phase on the finest level. The spots are gone, at 3 % more blocks.

## Setup

- Rising bubble, default parameters (Eo = 40, Re = 40, density ratio 1000,
  W = 5, Gy = 5e-6), `amr_lbm`.
- L0 = 512, 16 x 16 blocks, levels 3 to 5, domain 512 x 1536.
- gfortran 14.2, Release build. State compared at step 40640 (t* = 8.98).

## Observation

![Ux and refinement levels at step 40640, before and after](2026-11-28-jcp2016-light-phase-refinement.png)

Left: interface criterion only. Right: light phase kept on the finest level.
Top: Ux, colour range -0.0101 to 0.0101. Bottom: refinement level (dark: 5,
grey: 4) and the contour C = 0.5.

- The gradient of C is zero inside the bubble, so blocks there are derefined.
  At step 40640 two level-4 blocks of 32 x 32 lattice units lie inside it.
- At the corners of these blocks, neighbouring cells differ in Ux by 2e-3 to
  3e-3, about 30 % of the local velocity. Inside the blocks the velocity
  field differs visibly from the fine solution around them.
- Only corners that reach into the tail of the interface show a spot. Where C
  is exactly 0 the corner is clean; where C is 1e-4 to 2e-3 it is not.

## Cause

- The density is rho = rho_l + C (rho_h - rho_l) = 0.001 + 0.999 C. In the
  light phase C = 0.001 doubles the density. A tolerance of 0.001 on the
  gradient of C is negligible on the heavy side and allows density changes of
  order 100 % per cell on the light side.
- In the JCP 2016 model the first moment of g is the momentum, and the
  velocity is that moment divided by rho (Eq. 35 of the paper). An error of
  the coarse/fine interpolation of g is therefore amplified up to 1000 times
  in the light phase.
- With the coarse blocks C undershoots there: the smallest density of the
  run is 0.00058 instead of 0.00100.

The original code (commit 06e8157) has the same criterion and, on a smaller
case, the same disturbances at refinement, so this is not a regression.

## Result

Both runs to step 40640; changes per step are the largest over all blocks.

| | Interface only | With the light phase |
|---|---|---|
| Coarse cells inside the bubble at step 40640 | 2048 | 0 |
| Smallest density at step 40640 | 0.00058 | 0.00100 |
| Largest abs(Uy) at step 40640 | 0.060 | 0.022 |
| Velocity change in the step after a refinement, largest | 5.3e-2 | 1.0e-3 |
| Velocity change in the step after a refinement, median | 1.9e-4 | 5.5e-5 |
| Pressure change in the step after a refinement, largest | 2.4e-4 | 1.4e-5 |
| Pressure change in the step after a refinement, median | 1.2e-5 | 1.1e-5 |
| Leaf blocks, mean over the run | 331 | 341 |
| Run time, 2 threads | 69 s | 72 s |

## Use

`refine_light_phase` in the namelist `&rising_bubble` selects the criterion
(default `.true.`). To get the criterion of the paper:

```
&rising_bubble
  refine_light_phase = .false.
/
```

The Rayleigh-Taylor case keeps its default `.false.` (density ratio 3); its
`refine_light_phase` now applies to `amr_lbm_rt` as well.

## Smaller effects that remain

Found on a smaller case (L0 = 256, levels 2 to 4) whose bubble holds no
coarse block. They are about 100 times smaller than the spots above.

- Every refinement near the interface emits a pressure pulse of about 1e-5
  (the median in the table). The coarse block accumulates a pressure error
  while the tail of the interface is inside it, and the refinement releases
  it. Lowering the tolerances from 0.002 / 0.001 to 0.0002 / 0.0001 reduces
  the pulse threefold for 4 % more blocks. The PRE 2017 model shows a third
  of it.
- `Prolong_Bilinear` extrapolates h and g linearly in the outer cells of new
  blocks. Next to an existing fine block this leaves a jump in the
  edge-normal velocity (5e-6 to 5e-5), which the first step removes.
  Interpolating with neighbour data instead removes most of it.

Neither is changed here.
