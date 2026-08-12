# usysfit Bug Fixes + GSS Migration Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: superpowers:executing-plans (inline execution chosen: 335-line repo fully in context, every fix verified by MATLAB runs driven directly). Steps use checkbox syntax.

**Goal:** Fix all confirmed usysfit bugs and replace the unmaintained LFR Toolbox backend with ONERA's GSS library, guarded by a new fast unit suite.

**Architecture:** Point fixes in the three existing files plus a new `test_units.m`; the GSS pipeline replaces the LFRT pipeline inside `fit_matrix` only (probe-validated: same reduction order, 2× faster, 3.4e-9 agreement).

**Tech Stack:** MATLAB R2022b, Control System + Robust Control Toolboxes, GSS v2.1 (installed at `~/Documents/MATLAB/GSS` via startup.m).

**Executor notes:** MATLAB batch calls sequential, 300–420 s timeouts, never cancelled; zsh with fully spelled-out commands; branch `r2022b-gss`.

---

### Task 1: Test scaffold with red tests
- [ ] Create `test_units.m` (runner pattern from wcunc: `test_units(name)`, PASS/FAIL lines, `test_units:failed` on any failure) with all 10 tests from the spec §Tests.
- [ ] Run; record which tests fail pre-fix (expected red: ssbal-noop, chain-discard, no-grid info, unknown-option identifier, odd-args, display-silence, samplinggrid-names, lsfitmx-2arg; expected green: example parity, reduce-equivalence on the LFRT path).
- [ ] Commit scaffold.

### Task 2: usysfitOptions fixes
- [ ] Identifier `usysfit:unknownOption`, typo, remove `isarg`, `usysfit:oddOptionArgs` on odd count. Tests 7 green. Commit.

### Task 3: numcond fixes
- [ ] Early return `if ~opt.Balreal && ~opt.Prescale && ~opt.Ssbal`; balreal loop `ss2ss(sys_cond(...), Tbal)`; prescale loop `ssdata(sys_cond(...))`. Tests 4, 5 green. Commit.

### Task 4: usysfit main fixes
- [ ] No-grid path assigns `info = struct('note', 'no parameter grid; plain uss returned')`.
- [ ] All check_result printing gated on `opt.Display`.
- [ ] Parameter names: `opt.Unames` → `fieldnames(sys.SamplingGrid)` (count match, read before squeeze) → `del_k`; warn `usysfit:singletonGridDims` when squeeze drops dims.
- [ ] Help text: SamplingGrid sourcing, normalized [-1, 1] grid assumption, rational basis requirement. Tests 6, 8, 9 green. Commit.

### Task 5: lsfitmx fixes
- [ ] Default `base` in `lsfitmx` (2-arg call); QR solve `Y = X \ AA` replacing `(X'*X)\X'`; drop dead nargin branch in parse_input. Tests 1, 10 green (parity tolerance 2e-3). Commit.

### Task 6: GSS migration in fit_matrix
- [ ] Remove dead `disp` param (and caller's 6th argument); scoped nargchk-warning suppression with restore.
- [ ] Reduction only when `opt.ReduceUnc` (new argument to fit_matrix); `info.ssred` fields `[]` otherwise.
- [ ] GSS pipeline per spec; numeric-sum fallback to `umat`. Tests 2, 3 green; whole suite green. Commit.

### Task 7: README + docs
- [ ] Requirements/Tests sections; GSS link; LFRT removed. Commit.

### Task 8: Validation + delivery
- [ ] Full suite 10/10 in R2022b; review notes `docs/review-notes-r2022b-gss.md`; push `r2022b-gss`. No MR.
