# usysfit bug fixes + GSS migration — design

Date: 2026-08-06
Target MATLAB: R2022b (verified on macOS)
User decisions: fix all confirmed bugs; replace the LFR Toolbox (unmaintained since 2014)
with ONERA's GSS library v2.1 as the reduction backend; keep the architecture; deliver on
branch `r2022b-gss` for the author's review.

## Verified findings

1. **LFRT dependency ran unconditionally** — `fit_matrix` computed the LFR reduction even
   with `ReduceUnc=false`; without the toolbox every call died at `lfr('name')`.
2. **`Ssbal` option silently dead** — the `numcond` early return checks only
   `Balreal`/`Prescale`; `Ssbal=true` alone is a bit-identical no-op (verified).
3. **Chained conditioning discards prior steps** — the `balreal` and `prescale` loops
   transform `sys` (the original) instead of `sys_cond`.
4. **`[usys, info] = usysfit(sys_without_grid)` crashes** — `info` never assigned in the
   early-return path (verified).
5. **`Display=false` still prints** the "squared sum errors" headers (verified).
6. `usysfitOptions`: error without identifier, "Unknown oprion" typo, dead `isarg`
   helper, odd argument count silently ignored.
7. `fit_matrix`: unused `disp` parameter with a wrong `nargin < 4` guard; global warning
   state permanently stomped (`warning('off', 'MATLAB:nargchk:deprecated')`).
8. `lsfitmx(A, rho)` (2-arg, documented default basis) is broken — the default logic
   sits in `parse_input` but the call passes an undefined `base`.
9. **Help promises `SamplingGrid` names; code never reads them.** Grid *values* are also
   ignored: a uniform normalized [-1, 1] grid is assumed, undocumented.
10. `lsfitmx` solves via normal equations `(X'*X)\X'` — squares the condition number.
11. `squeeze(sys)` silently drops singleton grid dimensions (a 1-point parameter
    disappears, desynchronizing names).

Cleared: `arrayfun(@num2cell, ...)` works in R2022b; `check_result`'s grid
reconstruction is correct (small consistent errors); the large DC-gain error on the
example is genuine inversion-amplified sensitivity, not a bug.

## GSS migration (finding 1 + user direction)

Replace the LFRT pipeline in `fit_matrix`

    lfr(name) atoms → minlfr(base_i(atoms)) → gmorton(mats, base) → lfr2rob → umat(.d)

with the GSS pipeline (probe-validated on the example data):

    gss(name, 0, [-1, 1]) atoms → delvec = vertcat(atoms) →
    m_gss = Σ mats{i} * base{i}(delvec)   (overloaded ops, auto-mingss reduction) →
    mingss(m_gss) → gss2uss(·, 0) → umat(.d)

- If the summed expression is numeric (all-constant basis), wrap directly in `umat`.
- Run the reduction ONLY when `opt.ReduceUnc` is true; otherwise `info.ssred` fields are
  `[]` and the GSS library is not required at all.
- Probe results (A-matrix of the 7×5×3×9 example, 5 basis functions): GSS 1.1 s vs LFRT
  2.2 s; identical total occurrences (37); both match the affine reference to 3.4e-9.
- Basis functions must be rational in `del` (same limitation as LFRT; documented).
- GSS v2.1 installed machine-level at `~/Documents/MATLAB/GSS` via startup.m.

## Fixes

- `numcond`: early return includes `Ssbal`; both transform loops read from and write to
  `sys_cond` so Ssbal → Balreal → Prescale chain correctly.
- No-grid path: assign `info = struct` with a note field before the early return.
- `check_result`: all printing (headers and values) gated on `opt.Display`.
- `usysfitOptions`: identifier `usysfit:unknownOption`, typo fixed, dead code removed,
  odd argument count → `usysfit:oddOptionArgs` error.
- `fit_matrix`: remove the dead `disp` parameter; save/restore warning state around the
  reduction (`ws = warning('off', 'all')`-style scoped suppression is NOT used — only the
  specific nargchk id, restored after).
- `lsfitmx`: default `base` handled in `lsfitmx` itself (2-arg call works); least squares
  via QR (`X \ AA`) instead of normal equations; `lastwarn`-based rank-deficiency passes
  through MATLAB's native warning.
- `usysfit`: parameter names from `opt.Unames`, then `fieldnames(sys.SamplingGrid)` (when
  the count matches the grid dimensionality), then `del_k` fallback — read BEFORE
  `squeeze`. Warn (`usysfit:singletonGridDims`) when squeeze drops singleton grid dims.
  Help updated: SamplingGrid name sourcing, normalized-grid assumption, rational-basis
  requirement.
- README: Requirements section (Control System + Robust Control Toolboxes, GSS library
  with download link; LFRT no longer used).

## Tests (`test_units.m`, same runner pattern as wcunc)

1. Example fit parity: base={1} rel-a-err ≈ 0.2059, 5-basis rel errs ≈ (a 0.0366,
   b 0.0185, c 0.0378, d 0.0417) within 2e-3 absolute — guards the QR change.
2. Reduced/unreduced equivalence: `usubs` of ReduceUnc result matches unreduced result at
   random grid points (< 1e-6); reduction actually reduces (occurrences ≤ unreduced).
3. `ReduceUnc=false`: runs, `info.ssred.a` empty.
4. `Ssbal=true` alone changes the realization (nominal A differs from default run).
5. `Balreal+Prescale` differs from `Prescale`-only (chain no longer discarded).
6. No-grid `[usys, info]` call returns.
7. Options: unknown option → `usysfit:unknownOption`; odd args → `usysfit:oddOptionArgs`.
8. `Display=false` → `evalc` output empty.
9. SamplingGrid names picked up from the example's `del_1..del_4` fields when
   `opt.Unames` empty (and override works).
10. `lsfitmx(A, rho)` 2-arg call works (degree-0 default).

## Delivery

Branch `r2022b-gss` pushed to git.sztaki.hu with review notes for the author
(`docs/review-notes-r2022b-gss.md`). No merge request; nothing lands on master without
the author's review.
