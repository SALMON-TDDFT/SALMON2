# Field-work scheduling of W updates

`hsex_screen_energy` (namelist `&functional`, input energy unit, default 0) switches the W
update schedule from fixed steps to the energy deposited by the field.

* `hsex_screen_energy = 0` – unchanged: updates at `hsex_screen_step`, then every
  `hsex_screen_interval` steps.
* `hsex_screen_energy > 0` – from `hsex_screen_step` on, W is updated when the field work done
  since the previous update reaches the threshold in magnitude. `hsex_screen_interval > 0` is then
  a maximum spacing counted from the previous update.

The deposited energy is the field work per cell,

    W(t) = Omega * sum_steps J_mid . (A(t) - A(t-dt)),   J_mid = (J(t) + J(t-dt))/2,

with SALMON's matter current `J` and total vector potential `A`. It needs no energy functional
(TB-mBJ has none, so `E_tot - E_tot0` is not an absorbed energy there) and contains no jumps from
W replacement. For LDA (Si 8^3, Acos2 pulse, dt=0.05) it reproduces `Eall - Eall0` to 1e-3
relative at all times; in the velocity gauge it includes the reversible part during the pulse
and equals the absorbed energy once A has returned to zero.

`HSEX_SCREEN_WORK step/field_work_per_cell` is printed at each update and at the last step of
HSEX runs.

Notes
* The decision for step n uses the work up to step n-1; it is made once per step and shared by
  the frozen and the projection-based (internal) update paths.
* After the pulse W is no longer updated unless `hsex_screen_interval` is set. W built from a
  snapshot containing interband coherences keeps that coherence phase.
* Periodic systems only; restart is not supported in this mode (the work is not checkpointed).

Test: `hsex_update_schedule` (fixed mode equivalence, work-threshold events, emission,
maximum spacing).
