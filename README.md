# ngspice-augmentation

A fork of the [ngspice](https://ngspice.sourceforge.io/) circuit simulator that adds what
analog and power-electronics designers otherwise have to do by hand or in a commercial tool:
loop-stability analysis, fast periodic steady state of switching circuits, and periodic
small-signal analyses (transfer function, loop gain, noise). It also fixes defects in stock
ngspice that give wrong answers without a message, and makes common simulations faster
without changing their results.

- **Base:** the ngspice development branch (`pre-master-48`) at commit `aaba50ba3f49`
  (2026-09-27), kept on the branch [`upstream-base`](../../tree/upstream-base). Since `s155`
  every later upstream commit up to `47eb8ad02` (2026-11-21) is picked on top, unchanged.
- **This fork:** 336 commits on top of that base (87 of them upstream), the branch `main`.
  Releases are the tags `s125` … `s178`; `s178` is the latest.
- **Size of the change** (against upstream `47eb8ad02`): 231 files, about 30 850 lines added, 1540 removed (README and CHANGES-FORK.md not counted).
- **License:** unchanged, the ngspice licenses (see `COPYING`). Upstream authorship is kept in the
  history.
- The full list of changes is in [CHANGES-FORK.md](CHANGES-FORK.md). The upstream ngspice
  README is in [`README`](README).

## Why this fork exists

Stock ngspice is a good transient and AC simulator, but three things a designer needs every
day are missing or slow:

1. **Is my loop stable?** Stock has no stability analysis. Phase margin is found by hand,
   by breaking the loop and running two AC analyses and combining them, or by guessing.
2. **What does my switching converter settle to, and what is its loop gain?** A DC-DC
   converter has no DC operating point to linearise around. Its state repeats every switching
   period. The only stock route is a long transient (you guess when it has settled) and then
   one more transient per frequency with an injected tone. That takes minutes to hours and
   loses accuracy toward half the switching frequency.
3. **Can I trust the answer?** While building this fork we found several stock defects that
   return a wrong number with no warning (listed below). A wrong margin or ripple value is
   worse than none.

The fork's approach: add native analyses where stock has none; refuse with a message when an
analysis cannot be done correctly, rather than answer silently; check every result against an
independent method before shipping it.

## What was added

### 1. Loop stability: `.stb`

A native loop-gain analysis using Tian's two-injection method. It is exact for a loop broken
at a single point, including loading in both directions.

```spice
Vprobe fb fbtop DC 0                      ; a 0 V source spliced into the loop
.stb dec 50 1 1e9 probe="Vprobe"
```

- Reports the loop gain, crossover frequency, phase margin and gain margin. It warns on
  positive feedback at low frequency, and labels rising and falling phase crossings.
- Supports differential and common-mode loops (`probe2=`, `mode=dm|cm`), a local ground
  (`localgnd=`), and automatic probe insertion (`probe=<instance>:<terminal>`).
- **Device mode:** `probe=<MOSFET instance>` gives the loop gain around a transistor's own
  transconductance (gain nulling), for loops that cannot be broken at a wire. Works with
  MOS1 and BSIM4.
- **Sensitivities:** `sens=all|<name>` gives the derivative of the loop gain, phase margin,
  crossover and gain margin with respect to every parameter, from one adjoint solve.
- **`instant`:** linearise at a time point of a transient instead of the DC operating point.
- Bad arguments (`n`, `fstart`, `fstop`) are refused instead of silently replaced by
  defaults.

### 2. Periodic steady state by shooting: `.pss ... method=shoot`

Finds the periodic orbit of a driven circuit (such as a converter clocked by a source)
directly, with a shooting-Newton solver, instead of running a transient until it looks
settled. It reports convergence, so there is no guessing.

```spice
.pss 500e3 300e-6 vout 200 10 150 1e-6 method="shoot"
```

- Staged warm-up, Broyden updates, and a guard against degenerate fixed points. Fast states
  are reduced automatically.
- **Large circuits:** matrix-free Newton-GMRES (`krylov=1`), automatic from 64 states. On a
  1150-state extracted buck the analysis went from 152 s to 8.5 s, and peak memory on a
  parasitic-extracted buck fell from 1.45 GB to 40 MB.
- **Free-running circuits** (oscillators, hysteretic converters): `trigger=<node>` finds the
  period as well. Floquet stability is reported, with an `UNKNOWN` when the check is not
  conclusive. Small-signal analyses on such an orbit record on at least 4000 points per
  period: a hysteretic buck's line-to-output agrees with a brute-force transient within
  0.07 dB / 0.2° from 0.3 % to 13 % of its switching frequency (s156).
- **Ideal switches (`sw`):** the exact switching instant is located, and a saltation
  (jump) correction is applied at each switch event. These events are where small-signal
  results of switching converters go wrong if handled naively.
- Carries hidden state across the period restart: device charges in transistor-level
  circuits, and the state of XSPICE code models.
- **Digital clocks:** a converter whose only clock is an XSPICE `d_pwm` or `d_osc` block
  takes its period from that block (open loop: orbit within 0.05 % of the ripple of a settled
  transient). A loop where the analog control sets the `d_pwm` duty is refused with a
  message, because the edge time is state the solver does not carry.
- Refuses a source that is not periodic from t = 0, rather than converging to the orbit of a
  different circuit.

### 3. Periodic small-signal analyses: `.pac`, `.pstb`, `.pxf`, `.pnoise` with `solver="td"`

Small-signal analysis around the periodic orbit, the way commercial RF and power simulators
do it. This is what a converter designer needs: control-to-output transfer function, loop
gain and margins, and noise of a circuit that never sits at a DC point.

```spice
.pac  100e3 100e-6 vx 20000 1 25 1e-6 dec 10 1k 130k method="shoot" solver="td"
.pstb 500e3 300e-6 vout 200 10 150 1e-6 dec 5 500 200000 probe="Vprobe" method="shoot"
.pxf  ... method="shoot" solver="td" sources=... adjoint=1
.pnoise ... OutNode InSrc dec 10 1k 1meg method="shoot" solver="td"
```

- **`.pac`**: periodic AC (transfer function through the switching circuit).
- **`.pstb`**: periodic loop gain and margins (Tian's method on the periodic orbit). The probe
  takes the same forms as `.stb`: a 0 V source, `probe="<inst>:<terminal>"` (the source is
  inserted for you), or an instance of the `lgprobe` subcircuit; all three give the same loop gain.
- **`.pxf`**: periodic transfer function from every source to one output. `adjoint=1`
  computes all of them in one transposed solve.
- **`.pnoise`**: cyclostationary noise. The noise of each device is evaluated at the bias it
  has at each instant of the orbit. Flicker noise is folded correctly from every sideband.
- Handles ideal-switch converters (buck, boost, half bridge, with or without dead time,
  synchronous or diode rectified), device-model charges (MOS, BSIM3/4 including their
  non-quasi-static models, diode, BJT), lossless transmission lines (`T` element), stateful
  XSPICE analog models, digital XSPICE blocks (a comparator PWM built from `adc_bridge`, gates,
  flip-flops and `dac_bridge`; a `d_pwm` whose duty is an analog input; clock-only digital
  paths), and free-running orbits. Through digital blocks, the small signal moves the edge
  times: a closed comparator-PWM loop gives `.pstb` within 0.0012 dB of a brute-force FRA
  (phase margin 38.350° vs 38.345°).
- Says so when it cannot answer correctly: for example discontinuous conduction at a coarse
  step, lossy transmission lines (LTRA, TXL, coupled lines) in shooting `.pss`, a lossless line in
  `.pnoise`, two digital edges of different origin at the same instant, a multi-bit ADC or a
  voltage-controlled oscillator in the small-signal path, or noise through digital blocks.

### 4. Speed (results unchanged)

Every speed change was required to give the same transient results as the unpatched base
(identical printed measures; waveforms identical or within 8e-9 of range).

- Resistor and capacitor matrix stamps are cached and copied instead of re-scattered every
  iteration. A flat capacitor load is used under KLU.
- Behavioural (B-source) expressions are compiled once into a flat program.
- Better OpenMP scheduling for the BSIM3, BSIM4, HiSIM2 and BSIM-SOI load loops.
- KLU refactors without scaling (pivots still chosen on the scaled matrix). KLU is chosen
  automatically for shooting analyses.
- Each speedup can be switched off at run time, for example with `NGSPICE_FLATB=0`,
  `NGSPICE_CAPBASE=0` or `NGSPICE_CAPFLAT=0`.

### 5. Envelope following for long converter transients: `.tranenv`

A soft-start or load step of a switching converter takes thousands of switching periods.
`.tranenv` simulates a few of them and jumps over the rest along the slow envelope (an implicit
step over M periods, solved by Newton on the one-period map), with a local error estimate.

```spice
.tranenv 500k 200 8 1e-4 4m 100 envtol=5e-4 phase=0.5 uic
*        Fclock Points SC_iter Steady_coeff Tstop Mmax
```

- On a closed-loop voltage-mode buck soft-start (2000 periods), it simulates 171 periods in
  1.09 s. Every simulated period's cycle average of the output voltage and inductor current, and
  its output ripple, is within 0.014 % / 0.16 % / 0.14 % of a plain `.tran` at reltol 1e-7. The
  deck's own plain `.tran` takes 6.8 s and is 0.57 % / 7.6 % / 13.7 % off. At matched accuracy
  the gain is 3.8x. On a peak-current-mode buck the two draw level (1.0–1.05x at matched accuracy).
- What makes the jumps work is that every period map runs at a tight transient tolerance
  (`maptol=`, default reltol 1e-5). At the usual 1e-3 the step control places the switch edges
  differently each period, and the one-period map is too rough for Newton.
- Output: the simulated periods are written as a transient. Jumped periods are not output and not
  interpolated, and the error bound covers simulated periods only: a disturbance that starts and
  ends inside a jumped span is not seen (source corners are never jumped over).
- A separate directive: plain `.tran` runs unchanged code.

### 6. Robustness

- **Transient checkpoint and restart:** a resumed run is bit-exact with an uninterrupted one.
- **Absurd operating points:** a DC operating-point stage that "converges" to absurd node
  voltages (or non-finite ones) is set aside, and the next strategy is tried. The absurd point
  is kept, with a warning, only if nothing else converges. `OP_ABSURD_GUARD=0` restores stock
  behaviour.
- **Random parameters:** `.param` expressions can draw a random value once, explicitly.

## Stock ngspice defects fixed

Each of these gives a wrong result in stock ngspice 45.2 without an error message.

| Defect | Effect in stock | Fixed in |
|---|---|---|
| `reset` drops circuit options | A temperature sweep in one session runs at the wrong temperature. In one test, stock ran all 50 points at 0 °C when 25 should have been at 85 °C (30 % error on a ripple value). | s125 |
| `.sens ac` over more than one frequency | Resistor sensitivities are exactly 0 after the first point. A `lin` sweep steps geometrically (1e4, 7.5e7, 5.6e11 …). | s140 |
| Transient noise (`trnoise`) ignores `.option seed` / `setseed` | Seeded runs never repeat. Now two seeded runs give identical noise, and other random draws are unchanged. | s139 |
| A linear `.ac`, `.sp` or `.stb` sweep of 2 points | Only the first point is computed. | s138 |
| VDMOS quasi-saturation | The drain-resistor derivative is missing in the transient Jacobian (upstream fixed the AC part; the fork also fixed the transient part). | s131 |
| `klu_memgrow_factor` option | Stored as 0/1 instead of its value. | s125 |
| Frequency-domain `.pss` / `.pxf` with `harmonics=1` | Reads past a buffer. | s125 |
| Netlist parser: a dot-card line ending in a quote | Writes past the end of the line and corrupts the heap (crash at quit: `free(): invalid next size`). | s125 |

## Measured results

Summary measured on one 32-thread Linux workstation, compared with stock ngspice 45.2. The periodic rows
(steady state, transfer function, loop gain) were re-measured on 2026-11-02 with `s152`, median of 3 runs;
the transient row comes from the table below (`s140`, 2026-10-18, median of 5). Two threads per run.

| Task | Stock ngspice | Fork | Gain |
|---|---|---|---|
| Plain transient, 11 decks (see the table below, re-measured on s140) | — | same deck, same settings | 1.06x – 1.71x faster (s140: 1.02x – 1.80x) |
| Steady state of a switching converter (versus a transient long enough to settle) | 1.1 – 104 s | 0.3 – 36 s | 2.9x – 58x |
| Control-to-output transfer function, 8 frequencies (stock: injected-tone transient sweep) | 30 – 817 s | 0.1 – 32 s | 26x – 266x |
| Loop gain of a closed-loop buck, 14 frequencies | 141 s | 0.31 s | 450x. Same crossover (33.45 vs 33.46 kHz) and phase margin (38.46° vs 38.45°) |

### Transient speed: stock ngspice vs this fork

Measured 2026-10-18 with the latest release `s140`. The same deck text was run on three
builds: **stock** ngspice 45.2 (the current release), **base** (the unpatched upstream commit
this fork starts from, which separates upstream changes from ours), and the **fork**. Runs
were interleaved and rotated between builds, 5 runs per deck per build, 2 threads, one
simulation at a time, on a 32-thread Linux workstation that had other jobs running (load 2–6).
Wall time in seconds: median, with [min – max] below it.

| Deck | What it stresses | Stock 45.2 | Base | Fork s140 | Fork vs stock | Fork vs base |
|---|---|---|---|---|---|---|
| e_pex_tree | 11 111-node RC tree + 60 BSIM4, KLU, 25 µs | 5.69<br>[4.17 – 14.01] | 5.69<br>[4.20 – 12.43] | **3.17**<br>[2.70 – 6.16] | **1.80x** | 1.80x |
| c_pvt_loop | 50 temperature/corner points in one session | 3.96<br>[3.86 – 4.03] | 4.05<br>[3.91 – 4.15] | **2.29**<br>[2.23 – 2.36] | **1.73x** | 1.77x |
| h_pex_tree_sparse | smaller RC tree + BSIM4, KLU, 20 µs | 0.70<br>[0.69 – 0.73] | 0.71<br>[0.68 – 0.76] | **0.47**<br>[0.45 – 0.49] | **1.49x** | 1.51x |
| b_long_switch | peak-current-mode buck, behavioural switches, 20 ms (10 000 periods) | 15.87<br>[15.52 – 16.49] | 17.09<br>[16.71 – 17.46] | **11.35**<br>[11.08 – 11.99] | **1.40x** | 1.51x |
| r3_vm_buck | voltage-mode buck, 1.5 ms | 1.45<br>[1.40 – 1.50] | 1.48<br>[1.44 – 1.52] | **1.17**<br>[1.13 – 1.22] | **1.24x** | 1.27x |
| r4_pcm_buck | peak-current-mode buck, 6 ms | 7.73<br>[7.38 – 7.78] | 8.15<br>[7.92 – 8.26] | **6.36**<br>[6.09 – 6.43] | **1.22x** | 1.28x |
| r3d_vm_buck_deadtime | buck with dead time, 1.5 ms, 2 ns max step | 8.55<br>[8.28 – 8.74] | 8.74<br>[8.37 – 8.92] | **7.35**<br>[7.02 – 7.51] | **1.16x** | 1.19x |
| a_pex_buck | 12 100-node RC grid + 60 BSIM4, KLU, 25 µs | 59.04<br>[52.36 – 69.89] | 55.77<br>[46.89 – 66.72] | **53.32**<br>[52.40 – 61.40] | **1.11x** | 1.05x |
| r7_bsim_buck | BSIM4 transistor-level buck, 400 µs | 14.59<br>[14.42 – 14.63] | 15.01<br>[14.90 – 15.22] | **13.18**<br>[12.96 – 13.54] | **1.11x** | 1.14x |
| f_analog_block_bsim3_long | 600 BSIM3 transistors, 50 µs | 31.49<br>[30.69 – 31.99] | 31.38<br>[30.59 – 32.21] | **29.69**<br>[29.10 – 30.33] | **1.06x** | 1.06x |
| d_analog_block_long | 300 BSIM4 transistors, 50 µs | 20.79<br>[20.31 – 21.32] | 21.89<br>[21.72 – 22.04] | **20.38**<br>[20.00 – 20.62] | **1.02x** | 1.07x |

**Same answers?**
- **Fork vs base: yes.** Every printed measurement is identical on all 11 decks (300 values),
  and the waveforms are identical or differ by at most 1.2e-8 of their range. The speedups
  do not change results.
- **Fork vs fork, run to run:** identical.
- **Fork vs stock 45.2:** printed values differ by 1.7e-6 to 1.2 % (the largest is output ripple
  on the switching bucks). That difference comes from upstream ngspice changing between 45.2
  and its development branch, not from this fork: base and fork are equal. Switching edges
  land on different time steps. This table does not say which of the two is closer to the truth.
- **c_pvt_loop is the exception.** Stock 45.2 ran all 50 points at 0 °C because of its `reset`
  bug, while 25 points should be at 85 °C (up to 31 % difference in one ripple value). The fork
  runs them at the right temperatures.

**Reading:** the gain is largest where time goes into resistor/capacitor loading, behavioural
sources and per-point overhead (RC trees from layout extraction, switching converters, many
short runs): 1.2x to 1.8x. It is smallest where the time goes into the transistor model itself
(large BSIM blocks): 2–7 %. Memory use is the same on all three builds (within 2 %). On the two
large extracted-RC decks the min–max spread is wide because of the other jobs on the machine;
compare their medians with that in mind.

**Accuracy** was checked against an independent reference: a perturbed periodic steady state,
which uses no small-signal code. At the frequencies checked (10, 21.4 and 100 kHz on three bucks), the fork's `.pac` is within 0.044 dB and 0.18° of it. The
stock injected-tone route drifts toward half the switching frequency. On an ideal-switch buck at
100 kHz it was 3.5 dB and 46° off, and its answer moved by 11 dB with the injection amplitude.

**Where the fork is not better:**
- Plain transient on device-dominated circuits gains only 6–11 %.
- Transient accuracy is not claimed to be better than stock. The fork reproduces its upstream
  base exactly, and both differ from 45.2 by about 1 % of ripple on switching decks.
- A closed loop in which an analog control signal sets an XSPICE `d_pwm` duty cannot run in
  `.pss` (refused); open-loop digital clocks work since `s143`.
- **Earlier silent errors in the fork itself.** Builds before `s123` gave wrong `.pac`/`.pstb`
  results on several ideal-switch converters without a message. They were found by checking
  52 decks against the perturbed reference and fixed in `s123`. Since then all 47 open-loop
  decks agree within 0.067 dB and 0.32°, except three documented cases (up to 0.40 dB);
  since `s143` the discontinuous-conduction case is within 0.03 dB at the default 200 points.
  Builds before `s143` read the control-to-output gain of a half bridge with dead time 0.04 dB
  high (the body diode's series resistance was left out of the switch-event jump).
  Builds before `s144` refused a switch node whose only charge is the devices' (diode or body-diode
  capacitance, no capacitor at the node) when it had an RC snubber; it runs since `s144`, within
  0.024 dB and 0.13° on nine such decks, and a slow turn-off edge no longer delays the phase
  (0.47° to 0.08° at 100 kHz in discontinuous conduction).
  Builds before `s146` read the phase of a boost or buck-boost with a capacitor at its switch
  node up to 0.16° off (gain up to 0.02 dB) against an exact reference; since `s146` within
  0.007 dB and 0.005°. A switching step with more switch-event parts than the engine holds is
  now refused; before `s146` the extra parts (beyond 8) were dropped without a message.
  Builds before `s148` looked for a non-quasi-static option (`nqsmod`, `trnqsmod`) only on the
  `.model` line: given on the device line of a BSIM3 3.0–3.2 or BSIM4 4.5–4.7 device (versions
  refused with the option on the model line), a td small-signal analysis ran unvalidated without
  a message. Since `s148` the device line is checked too and such a device is refused.
  Builds before `s149` reported `.pss` with a lossless transmission line as converged while each
  period restarted the line from its initial history: on test circuits the orbit was 23–100 % of
  its peak-peak off the settled transient (a buck with a line at its output: 3.9 V off a 56 mV
  ripple); LTRA, TXL and coupled lines were accepted too (their error not measured). Since `s149` the line's
  delayed history is part of the periodic state: within 0.03–1.2 % of peak-peak on five circuits,
  and td `.pac`/`.pstb`/`.pxf` run on it (`.pac` against `.ac` within 1.3e-4 dB); lossy lines are refused.
  Builds before `s145` left out the source/drain part of the BSIM4 `tnoimod=1` channel noise
  in `.pnoise` (about 4.4 dB low on a test circuit): the model created those internal noise
  nodes only when the deck also had a plain `.noise` analysis. Since `s145` `.pnoise` (and
  `.sp` with noise) creates them too and agrees with a transient-noise ensemble within 0.3 dB;
  on older builds an inert `.noise` card on a separate node is a workaround.
  Builds before `s141` could report a stable converter as `UNSTABLE(period-doubling)`
  (Floquet multiplier −1.27 instead of 0.994) when the same circuit was written with
  subcircuits; the stability check now uses the same finite-difference step rule as the
  Newton iteration, and both forms read 0.994.

## How it is tested

Each release was run through the full set of test suites (80 at `s178`: stability, periodic analyses, noise,
sensitivities, XSPICE, speed, checkpointing, Monte Carlo and yield tools), a part of them also on a
build with AddressSanitizer (ten at `s178`), plus about 210 checks of documented example results. A fix comes with a
"red proof": its test is run on the previous build, or with the fix switched off, and must
fail there. These suites, the analysis tools built around the fork (FRA, Monte Carlo, yield, loss),
the reference decks and the analysis notes are public in
[ngspice_augmentation-tests](https://github.com/sawmacharles/ngspice_augmentation-tests) (a snapshot at
`s152`); its README says how to run them against a release binary.

Not tested: Windows and macOS builds (Linux only); comparison with a commercial simulator;
an analytic reference for plain transient.

## Building

A Linux x86-64 binary of `s178` is attached to the [s178 release](../../releases/tag/s178)
(extract anywhere, run `bin/ngspice-aug`). To build, Linux, same as stock ngspice:

```sh
./autogen.sh
mkdir release && cd release
../configure --with-x --enable-klu --enable-xspice --enable-openmp CFLAGS="-m64 -O2"
make -j8
sudo make install      # or --prefix=... to keep it beside a system ngspice
```

Syntax notes:
- On a netlist card, put `probe=`, `method=` and `solver=` values in quotes, as in the
  examples above. The interactive commands do not need the quotes.
- The fork can sit beside a stock ngspice: install it to its own prefix.

## Status and history

Development has been active since 2026-09-27. Commit messages refer to internal tracker numbers
(`#458`, `card #465` …); those trackers are not public, but each commit message describes its
change on its own. The tags are:

| Tag | Main change |
|---|---|
| s125 | `.pss` shooting, `.pac/.pstb/.pxf/.pnoise` td, `.stb`, ideal-switch saltation, the speed rounds |
| s131 | five upstream device fixes (VDMOS, MOS2, BSIM3v3/BSIM4v5 derivatives, diode info) plus the VDMOS transient Jacobian |
| s133 | `.stb sens=`: bias-point term and nonlinear devices through the full linearisation |
| s136 | td recording passes at reltol 1e-8 on switch-free circuits: loop gain no longer scatters |
| s137 | absurd operating-point guard |
| s138 | 2-point linear sweeps |
| s139 | `trnoise` follows the seed |
| s140 | `.sens ac` over a sweep |
| s141 | `.pss` Floquet verdict on subcircuit netlists; `.pstb` probe forms of `.stb` |
| s143 | `.pss` with a digital clock; td `.pac` in discontinuous conduction; half bridge with dead time (`s142` was not released: its test run found a regression, fixed in `s143`) |
| s144 | td `.pac` on a switch node with only device capacitance and an RC snubber (was refused); continuation jumps at the event's coefficient |
| s145 | BSIM4 `tnoimod=1` channel noise complete in `.pnoise` |
| s146 | boost / buck-boost with a capacitor at the switch node within 0.005° of an exact reference; full event buffer refused, never dropped |
| s147 | `.pnoise` on non-quasi-static BSIM4 / BSIM3 models (was refused), checked against transient-noise ensembles |
| s148 | a non-quasi-static option on the device line is checked like one on the `.model` line (unvalidated versions ran without a message) |
| s149 | lossless transmission lines in `.pss` shooting and td `.pac/.pstb/.pxf` (the orbit was wrong without a message); lossy lines refused |
| s150 | td `.pac/.pstb/.pxf` through digital XSPICE blocks (was refused): edge-time shifts; exact comparator crossings in `.pss` |
| s151 | `.tranenv`: envelope following for closed-loop converter soft-starts (6x faster than plain `.tran` on a voltage-mode buck, more accurate) |
| s152 | `.pss` with an XSPICE `d_osc` clock: some start phases failed (or crashed) in the restarted period runs; a converter that is off in steady state is accepted instead of reported as not converged |
| s153 | td `.pac/.pstb/.pxf/.pnoise`: no false "model-charge detection run failed" message on transistor-level circuits; the detection run is done once (about 2 % faster) |
| s154 | `.pss` and td `.pac` on a closed loop through an XSPICE `d_pwm` (the period follows the self-timed PWM; was not converged); inverted `dac_bridge` inputs in td small signal (was 12.9 dB low); a stale Newton baseline is re-evaluated before `.pss` gives up |
| s155 | upstream sync to `pre-master-48` of 2026-11-21 (device-model, binning, seeding, `.param agauss` drawn once, KLU 7.14.1, breakpoint fixes); two regressions it caused in `.pss` fixed (retry after a rejected step, XSPICE state restore) |
| s156 | free-running `.pac`/`.pstb` (`trigger=`): recording passes on at least 4000 points per period; line-to-output of a hysteretic buck was up to 10 dB off a transient, now within 0.07 dB |
| s157 | MOS binning: a warning when a device sits exactly on a bin edge where the standard rule (since s155) and the older rule pick different cards; `.option binlegacy` restores the older choice |
| s158 | `.noise`: `inoise_total` right where the gain changes across a frequency interval (a divider with a filter read 12 % high); `trrandom` on a current source no longer freezes after two values |
| s159 | `ddt()` in B sources: the derivative of the converged waveform by the circuit's integration formula, with its Jacobian (was one step late; a B-source capacitor did not run); TXL/CPL lossy lines: history times no longer truncated to whole picoseconds, convolution slope per term (settled values were off by up to 10 % and moved with the step size); a warning for lossy TXL models |
| s160 | XSPICE microstrip lines: the `sqr()` macro had no parentheses, so `sqr(er - 1)` was -1; coupled lines (`cpmlin`) were up to 14 % off in S and single lines with Yamashita dispersion (`mlin disp=2`) up to 10 % in Z; also the coupled-line Kirschning P1 term |
| s161 | BSIM4 `version = 4.5`: a zero drain/source perimeter with `permod = 1` gave a negative sidewall junction capacitance (in forward bias only), a jump at zero bias and Newton cycling there (a sky130 5 V buck stopped in the dead time); now zero, as in BSIM 4.6.2 and later |
| s162 | coupled CPL lines (`P` element with two or more lines): fixes a regression of s159-s161 that made them drift and go unstable as the step shrank (two coupled lines: 12.1 V at 1 ps from a 5 V source); re-run coupled-line results from s159-s161 |
| s163 | CPL lines: the real pole of complex-pole entries now uses the line's own trapezoidal rule; lines with three or more conductors no longer settle to a step-dependent wrong level (cpl3_4_line.sp: 3.72 to 5.03 V before, 4.985 V at every step now; stock ngspice has the same fault), single lines settle exactly |
| s164 | model binning indexed by base name: netlists built from PDK subcircuits with their own binned cards (sky130 and others) no longer take time growing with the square of the transistor count (5120-transistor sky130 netlist: 730 s before, 86 s now, same results) |
| s165 | `autoklu` on by default: a circuit of 2000 nodes or more that names no solver runs on KLU (5120-transistor sky130 netlist: factor 26 s -> 1.8 s, run 86 s -> 47 s); `.options sparse` keeps SPARSE |
| s166 | PDK subcircuits with their own binned cards (sky130 and others): each instance keeps only the cards it may use when that cannot change the chosen card (as hs/spe compatibility did), and a card's size limits are read once (5120-transistor sky130 netlist: 58-66 s -> 26-27 s, peak memory 3.8 GB -> 0.39 GB, same results); `SUBCKT_PRUNE_OFF=1` keeps all the cards |
| s167 | BSIM1 (level 4) and BSIM2 (level 5): `.noise` read the state-vector offsets of gm and the drain current instead of their values (thermal noise 108-161 times too large in amplitude, flicker noise independent of bias; stock ngspice has the same fault), and `.ac` of a transistor with drain and source exchanged used capacitances left from another instance; both now follow the model, DC and transient unchanged |
| s168 | B4SOI `rgatemod=3`: the internal gate node's companion current left out the gate-to-substrate overlap (`cgeo`) term, so a floating-body device had a false constant gate current in every transient (-1.7 uA at rest on a 5 um device, step-dependent; stock ngspice has the same fault); now equal to the operating point |
| s169 | Netlist reading: the `.param` dependency sort and the automatic braces around parameter names on device lines looked for every parameter name in every line; the lines are now cut into names once and looked up (5120-transistor sky130 netlist: netlist loading 2.0 s -> 0.2 s, run 21 s -> 19 s, same results; `INPSORT_OLD=1` keeps the old search). `make dist` now ships all fork headers, so a release tarball builds on its own |
| s170 | Model cards: each parameter name was compared with every parameter of the device (about 1000 for BSIM4); it is now looked up in a hash table per device (5120-transistor sky130 netlist: set-up about 1.1 s shorter, run 19.3 s -> 18.2 s, same results; `MODPARM_SCAN=1` keeps the old search) |
| s171 | **Results change** for decks with `m=` both on an X line and on an instance inside its subcircuit: the two are now multiplied in every compatibility mode; before, one of them was lost without a message (stock ngspice has the same fault except with `ngbehavior=hs`). In the sky130 PDK this concerns the RF transistors, the fixed-width `res_xhigh_po` resistors and one capacitor. Also, a subcircuit defined before its use with an inner X line without `m` no longer stops with "Mismatch: 0 formal but 1 actual params" |
| s172 | **Results change** for B and G sources that compare a parameter with a number: `(k==3)` was false for `k=3` (also 6, 7, 0.5, 2.5n and others), so the wrong branch was taken without a message; `k!=2` and `m==3` stopped the run. Two constants that differ by rounding only (1e-14 relative) now compare equal. Stock ngspice has the same fault. All other expressions give the same results bit by bit |
| s173 | **Results change** for decks with the XSPICE line models. `cpmlin` with its default `model=0` had far too little coupling on a dielectric (impedances up to 41 % off a field solution, now 0.8 %). `tline`, `mlin`, `cpline` and `cpmlin` in transient passed an edge soon after the start at once and then showed no reflections, and the coupled ones ignored the dielectric in the delay. `a` of `tline` and `ae`, `ao` of `cpline` gave half the stated dB in AC and none in transient. Also, a T element with more than one transient run in a deck read past the end of its delay table |
| s174 | **Results change.** Lines: a pulse shorter than the time step vanished without a message in the T element and in `tline`, `mlin`, `cpline`, `cpmlin`; it now arrives with the right area. Decks with lines get other time steps (`rel=1` on a T line gives the old ones). `.pss method=shoot`: pulse and PWL sources set no breakpoints after the first internal run, so the orbit depended on where the steps fell (up to 2.0 % of the ripple off on a filter with an exact solution, now 0.28 %); a warm-up that ends far from the orbit is done once more at the normal step. Diode: the sidewall current (`jsw`) was lost in breakdown without `ns`, and with `rsw` but no `ns` it followed the wrong voltage (0.38 mA instead of 46 mA). |
| s175 | **Results change**, mostly in `.ac`, `.noise`, `.pz` and the analyses built on them, for many older device models: the small signal is now the exact slope of the model's own DC currents and charges. MOS6 was absent from `.ac`; MESA and HFET had conductances of the wrong size, and of the wrong sign with drain and source exchanged; BJT with `rbm`/`irb`, MOS1/2/3/9 and BSIM1 had incomplete slopes. Also in DC or transient: BSIM3 up to 3.2.2 (CJ grew at every analysis away from `tnom`), BSIM3 with `nqsmod=1`, SOI devices of one size that differ in areas, perimeters or stress, BSIM4 with `rgatemod`, MOS2 with `vmax` below threshold, VDMOS breakdown with `M`, `W ... ON`. VDMOS: noise of `rb`, `rds` and the body diode. `meas ... at=` works at the first and last point of a sweep. Most of these faults are in stock ngspice too |
| s176 | **Results change.** Two faults that s175 brought in: HFET level 5 with `gatemod=1` found no operating point at VDS = 0; BSIM1 in `.ac` had no bulk capacitances at VBS = 0 and a far too large output conductance at VDS = 0. Also in DC or transient: diode with `rsw` and a transit time (reverse recovery), VDMOS with `rq` and `vq` but no `rd`, BSIM3 3.0 with `ngate` but no `vth0`. In `.ac` or `.noise`: BSIM2 and BSIM4 4.5 (`lambda`) conductances, MOS2 at VDS = 0, `capmod=0` with `ngate` in BSIM3 3.1 to 3.3 and BSIM4 4.5, flicker noise of BSIM3 3.0 with `noimod=2`, substrate capacitances of SOI levels 55 and 56 |
| s177 | Smaller waveform files: `set rawsingle` (32-bit values, half the size) and compressed raw files (`write out.raw.zst`, also `.xz`, `.gz`). **Results change** in `.ac`, `.noise` and `.pz` at VDS = 0: BSIM1 output conductance near it (a fault of s176), SOI levels 10, 56 and 57 (parasitic bipolar transistor), MOS2 with a forward biased body |
| s178 | New eigenvalue routine for the Floquet multipliers of the shooting `.pss`. Results do not change |
