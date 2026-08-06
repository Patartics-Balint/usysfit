# r2022b-gss branch — review notes for the author

Szia Bálint — this branch fixes the bugs found while auditing usysfit and replaces the
LFR Toolbox backend (unmaintained since 2014) with ONERA's GSS library, per Bálint
Vanek's request. Small commits; the two to scrutinise are the GSS migration and the
check_result rewrite.

1. **GSS migration** (`fit_matrix`): the pipeline
   `lfr → minlfr → gmorton → lfr2rob` becomes
   `gss atoms → overloaded arithmetic (auto-mingss) → mingss → gss2uss`.
   Validated on the example data: identical total reduction order (37 occurrences on the
   full-grid A matrix), ~2× faster, both paths agree with the direct affine evaluation to
   3.4e-9. On the subsampled test grid GSS reduces A from 40 to 30 occurrences. The
   reduction now runs only when `ReduceUnc` is true, so GSS is not needed at all with
   `ReduceUnc=false` (previously the LFRT ran unconditionally — and without it installed,
   every call died).
2. **check_result rewrite**: the chained `usubs`/`'-batch'` grid reconstruction crashed
   with "Arrays have incompatible sizes" whenever a parameter did not appear in the
   fitted model (e.g. a basis that uses only `del_1`). It now builds the full grid with
   a single `usubs` call over full-dimensional `ndgrid` value arrays for the parameters
   that are present.
3. **numcond**: `Ssbal=true` alone was a silent no-op (the early return checked only
   `Balreal`/`Prescale`), and the balreal/prescale loops transformed the original `sys`
   instead of `sys_cond`, discarding earlier conditioning steps. Note the example data
   is already diagonally balanced, so `ssbal` has no visible effect on it — the unit
   test mis-scales the array first.
4. **SamplingGrid names implemented** — the help always promised them; the code only
   ever used `opt.Unames`/`del_k`. Priority: `Unames` → `SamplingGrid` field names →
   `del_k`. Read before `squeeze`; a warning fires when singleton grid dimensions are
   dropped. The help now also states the normalized [-1, 1] uniform-grid assumption and
   the rational-basis requirement (both were implicit).
5. **lsfitmx**: the documented 2-argument call was broken (default handled after the
   argument was already used); least squares now solved via QR (`X \ AA`) instead of the
   normal equations `(X'*X)\X'`, which square the condition number — fit results on the
   example are unchanged to ~1e-3 (unit-tested parity).
6. Smaller fixes: `[usys, info]` no longer crashes for systems without a parameter grid;
   `Display=false` is fully silent ("matix" typo also fixed); `usysfitOptions` errors
   carry identifiers (`usysfit:unknownOption`, `usysfit:oddOptionArgs`) and odd argument
   counts are rejected instead of silently ignored.
7. New `test_units.m`: 10 tests (< ~4 min), including fit-error parity against the
   pre-change values, reduced/unreduced numeric equivalence at random grid points, and
   per-matrix reduction-quality checks.

GSS v2.1 is installed at `~/Documents/MATLAB/GSS` (startup.m) on the test machine;
R2022b verified end to end (10/10 unit tests).
