# Engine Simulator – Xanetis edition

A fork of [Engine Simulator](https://github.com/ange-yaghi/engine-sim) by **AngeTheGreat (Ange Yaghi)**
that adds forced induction, turbo sounds, exhaust sound computed from pipe geometry, overrun pops and
WAV recording. Made by Xanetis together with Claude (Anthropic) for engine sounds in music intros, and for fun.

All credit for the simulator itself goes to AngeTheGreat. The original README is kept in
[docs/ORIGINAL_README.md](docs/ORIGINAL_README.md). This edition is based on `master` (85f7c3b, January 2023).

![Boost / vacuum gauge on the RB26DETT](docs/images/boost_gauge.png)

## What's new

**Forced induction** (`turbocharger`, `supercharger`)
- Boost target from an rpm curve (wastegate / pulley setting), turbo lag (spool up/down), blow-off valve.
- Charge temperature from compressor efficiency and intercooler, turbine backpressure on the exhaust.
- Superchargers: belt-driven, no lag, bypass valve.
- BOOST / VACUUM gauge in the app (psi or bar, follows your pressure units setting).

**Turbo sound**
- Compressor whistle (one or two slightly detuned turbos), intake whoosh, blow-off "psssh".
- No blow-off valve? Compressor surge flutter ("tiu-tiu-tiu"). Supercharger whine.

**Exhaust**
- `exhaust_pipe(...)`: exhaust described by pipe length and diameter (plus muffler, cat, resonator);
  pipe size sets gas volume and flow restriction. Sound: either one of ATG's recorded impulse responses
  (`impulse_response: ir_lib.minimal_muffling_01`, what the presets and included engines use) or,
  experimentally, an impulse response computed from the geometry (the default when none is given; it still
  sounds hollow, "plastic", on single pulses at cranking and idle, see below).
- `rasp`: non-linear steepening of loud pulses, the tearing edge of an open pipe at full load.
- `afterfire`: pops and crackles on overrun, strongest right after lifting off from a hard pull.
- Soft limiter instead of hard clipping.

**Tools**
- **F5 records the audio to WAV** (`run\recordings\`), exactly what you hear.
- `eshead`: a headless harness. Runs a script of controls (ignition, throttle, gears, clutch, dyno sweeps)
  and renders WAV, also as separate engine / turbo stems.
- Keyboard input from macro tools (AutoHotkey, Stream Deck) works.

**Realistic cylinder model** (experimental, `engine(..., cylinder_model: 1)`, default 0 = ATG's model)
- Gas moving between volumes carries enthalpy, specific heat depends on temperature and burned fraction,
  Hohenberg wall heat transfer plus exhaust port losses, Wiebe combustion with a turbulent-flame duration and
  cycle-to-cycle variation, automatic MBT spark timing, friction from an FMEP correlation, air at 21% O2.
- ATG's model reaches realistic power through errors that cancel out (cold charge, ~120-140% filling, 1.4 gamma,
  almost no heat loss, very late combustion, high friction); this one gets realistic cylinder pressures and
  exhaust temperatures, which matters with the pipe gas dynamics below. Engine files need their own calibration
  (included: `suzuki/gs500e_genowefa_m1.mr`, `chrysler/hemi_426_charger69_m1.mr`).

**Engines included** (`assets/engines`): Nissan RB26DETT (stock twin turbo, Group A ~550 PS) and RB26 NA, Mitsubishi 4G63T
Evo 6.5 Group A, Chrysler 426 Street Hemi (also with pipe exhaust), Suzuki GS500E "Genowefa", and "Zero", a
fictional 13 000 rpm V8; GS500E and Hemi also in realistic-cylinder versions (`*_m1.mr`, calibrated against real
dyno data, pipe exhaust and intake). Plus all original examples.

## Building (Windows)

You need Visual Studio 2022 or newer with "Desktop development with C++" (CMake comes with it).

1. Clone with submodules:
   ```
   git clone --recurse-submodules https://github.com/Xanetis/Engine-Simulator-Xanetis-edition.git
   ```
2. Dependencies via [vcpkg](https://github.com/microsoft/vcpkg):
   ```
   vcpkg install sdl2 sdl2-image --triplet x64-windows
   vcpkg install boost-filesystem --triplet x64-windows-static-md
   ```
   and Flex/Bison for Windows: [win_flex_bison](https://github.com/lexxmark/winflexbison/releases) (unzip anywhere).
3. Configure and build (PowerShell; keep the quotes around `-D` arguments):
   ```
   cmake -S . -B build -A x64 "-DCMAKE_POLICY_VERSION_MINIMUM=3.5" "-DDISCORD_ENABLED=OFF" `
     "-DCMAKE_PREFIX_PATH=C:/vcpkg/installed/x64-windows;C:/vcpkg/installed/x64-windows-static-md" `
     "-DFLEX_EXECUTABLE=C:/win_flex_bison/win_flex.exe" "-DBISON_EXECUTABLE=C:/win_flex_bison/win_bison.exe"
   cmake --build build --config Release --target engine-sim-app eshead --parallel
   ```
4. Assemble a run folder (exe, DLLs, script library, assets, fonts, shaders):
   ```
   .\scripts\make-run-folder.ps1 -BuildDir build\Release -VcpkgBin C:\vcpkg\installed\x64-windows\bin -D3DXDir <folder with D3DX10d_43.dll>
   ```
   `D3DX10d_43.dll` is not in the repository: take it from the `bin` folder of an
   [official Engine Simulator release](https://github.com/ange-yaghi/engine-sim/releases) (v0.1.11a works).
5. Start `run\bin\engine-sim-app.exe`.

## Using it

Pick the engine in `run\assets\main.mr` (one active `import` line). Controls are the original ones
(A ignition, S starter, Q/W/E/R throttle, arrows gears, Shift clutch, D dyno, H hold, Z + wheel volume,
Enter reload) plus **F5 = start/stop WAV recording** and **P = sound source** for engines with a gas-dynamics
pipe (synthesizer -> pipe -> half and half).

Turbo in an engine script:
```
function boost_curve(500 * units.rpm)
boost_curve
    .add_sample(0 * units.rpm, 0.0)
    .add_sample(2500 * units.rpm, 0.35 * units.bar)
    .add_sample(3500 * units.rpm, 0.70 * units.bar)
    .add_sample(8000 * units.rpm, 0.60 * units.bar)   // keep sample spacing <= 500 rpm (the filter radius)

turbocharger turbo(
    boost_curve: boost_curve,
    spool_up_time: 0.5 * units.sec,
    intercooler_efficiency: 0.6,
    backpressure_ratio: 1.2,
    twin: true                    // bov_vent_time: 0 * units.sec gives the "tiu-tiu" flutter
)

intake intake(..., forced_induction: turbo)
```
Exhaust from pipe geometry (use in place of `exhaust_system`):
```
exhaust_pipe exhaust0(
    impulse_response: ir_lib.minimal_muffling_01, dry_mix: 0.0,   // recorded sound; omit for the computed one
    length: 3.0 * units.m, diameter: 2.5 * units.inch,
    muffler: 0.0, cat: 0.0, resonator: 0.0, reverb: 0.0,   // 0..1
    rasp: 0.6, afterfire: 0.5,                             // 0..1
    audio_volume: 0.4,
    forced_induction: turbo                                // turbo engines: turbine backpressure
)
```
Presets (recorded ATG sound): `short_pipe_exhaust` (minimal_muffling_01), `straight_pipe_exhaust`
(minimal_muffling_02), `street_exhaust` (mild_exhaust_reverb). `rasp` and `afterfire` also work on a plain
`exhaust_system(...)`. All parameters are documented in `es/objects/objects.mr`.

Known limitation: the computed pipe impulse response rings for only ~6 ms with a ~1.4 ms attack, against
~10 ms attack and ~35-60 ms ring for the recorded open exhausts, so single pulses sound like a rod hitting
concrete.

### Pipe gas dynamics (experimental)

A 1D gas-dynamics model of the exhaust pipe (Euler equations, MUSCL-Hancock + HLLC, wall friction and heat,
radiating open end), validated against analytic cases (shock tube, pipe resonances, open-end reflection,
expansion-chamber transmission loss). Enable it per exhaust:
```
exhaust_pipe exhaust0(..., physics: 1)   // sound from the pipe, engine unchanged
exhaust_pipe exhaust0(..., physics: 2)   // the pipe also replaces the collector: its waves act on the engine
```
`physics_layout: 1` gives every cylinder its own primary pipe joined in a collector (N-1, with the axial
momentum of the jets: ejector effect), `physics_layout: 2` a separate pipe, muffler and outlet per cylinder (N-N),
optionally with balance pipes (`physics_balance_at`, `physics_balance_diameter`). With the realistic cylinder
model the intake runners can be 1D pipes too: `intake(..., physics_runners: 1)` (runner_length, runner_diameter;
gives inertial ram tuning). `physics: 2` with `forced_induction` adds a turbine housing, a turbine nozzle and a
wastegate that opens only at full boost; `muffler`, `cat` and `resonator` become chambers/monolith sections in the pipe (joined by junctions
that keep mass and energy). `physics_turbulence` (default 0.45) adds valve-jet turbulence on overrun only (pedal
released, rpm falling): without it a coasting engine whines with perfectly clean harmonics. With ATG's cylinder
model, engines with very high rpm and long valve overlap (the included "Zero") show exaggerated wave tuning and a
low-power state with `physics: 2` (ATG's very late combustion makes the exhaust pulses 3-5x too strong); the
realistic cylinder model reduces it a lot.

Performance: the pipe solver runs its hot loops with AVX2: fluxes, friction and primitives in single precision, 8
cells at a time, while the cell state (mass, momentum, energy) stays double, so mass and energy remain exactly
conserved (vs all-double: pressure within 0.05 Pa, sound difference ~85 dB down; `ESPIPEF32=0` = all double,
the same results bit for bit as the scalar fallback on CPUs without AVX2), the
main pipes of a network use 3 cm cells (primaries 1.5 cm), and the pipes run on worker threads, pipelined with the
cylinders' valve flows (results identical to a single-threaded run; `ESPIPETHREADS=<n>`, 0 = no threads). Main
thread load for real time on a Ryzen 7 5800X3D: GS500E model 1 with its 2-1 pipe ~41% of a core, the 426 Hemi model 1
with 4-1 exhaust and intake pipes ~96%.

Pipe sound: the tailpipe radiates as a monopole (pressure 1 m away from the volume flux out of the pipe end, summed
over the exhausts). In the app, **P** switches the sound between the synthesizer (ATG's impulse responses driven by
the exhaust port pressure, the default), the pipe sound and half and half; it is resampled from the fluid rate to
44.1 kHz and has its own slow limiter (no pumping within a cycle). In the harness `ESPIPEMIX=<0..1>` sets the same
mix for the WAV given as the third argument, `ESPIPEWAV=<prefix>` writes the raw pipe sound offline. Power with `physics: 2` differs from the
default model by a few percent (turbo engines may need their boost curves recalibrated).

### Headless rendering

From `run\bin`:
```
.\eshead.exe ..\assets\main.mr ..\..\headless\scenarios\pull_rb26.txt pull.wav
```
Commands: `ign`, `starter`, `throttle`, `throttlerc`, `gear`, `clutch`, `clutchrc`, `run <s>`,
`upto <rpm> [max s]` / `downto <rpm> [max s]` (run until the engine reaches an rpm, e.g. shift points; see
`headless/scenarios/pull_shift_rpm.txt`),
`sweep <from> <to> <step> <settle>` (full-throttle dyno), `log`. Environment: `ESENGVOL=0` renders only the
turbo layer, `ESTURBOVOL=0` only the engine (stems for mixing), `ESTRACE=1` prints a per-frame trace, `ESPIPEWAV=<prefix>` the gas-dynamics pipe sound,
`ESCYLDBG=<cylinder>,<start s>` a per-cycle report of one cylinder (gas exchange, charge, work, heat loss) and a
crank-angle trace, `ESPROF=1` where the time goes (share of a core per part of the step, per pipe worker),
`ESPIPETHREADS=<n>` pipe worker threads.

## Limitations

- Windows only, like the original.
- The forced induction model is driven by curves, not compressor maps. By default exhaust acoustics are a 1D
  linear model plus rasp and afterfire as effects; the gas-dynamics pipe (above) is experimental.
- In the harness, the synthesizer's noise and the cycle-to-cycle combustion randomness share `rand()` on one thread,
  so changing how audio is rendered (e.g. the pipe sound input) changes the random cycle variation of later runs
  (statistically the same). In the app the synthesizer runs on its own thread.
- ATG's cylinder model tends to overestimate naturally aspirated torque; some engines are calibrated to real
  figures (explained in their headers). The realistic cylinder model is experimental: it starts primed (intake and
  cylinders hold the carburetted mixture), engines with big valve overlap idle somewhat high (the Hemi ~1040 rpm,
  real ~920), and on the GS500E the intake runner pipes are off for now (the engine stalls after a throttle blip).
- Engine scripts using the new nodes do not load in the original Engine Simulator.

## Credits and license

- Engine Simulator and its libraries (delta-studio, piranha, simple-2d-constraint-solver, csv-io):
  © AngeTheGreat (Ange Yaghi), MIT license.
- Xanetis edition changes and engines: © 2026 Xanetis, MIT license, developed with Claude (Anthropic).
- Third-party components and their licenses: [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

If you are an AI agent working on this code, start with [README_AI.md](README_AI.md).
