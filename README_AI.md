# README for AI agents

Read this before changing code here. Human-facing overview: [README.md](README.md).

## What this is
A fork of Engine Simulator (AngeTheGreat, MIT, C++17, Windows/MSVC only) used to produce engine sounds.
The fork adds: forced induction, a turbo sound layer, exhaust impulse responses computed from pipe geometry,
non-linear exhaust "rasp", overrun afterfire, a soft limiter, F5 WAV recording and a headless harness.
Engines are written in the `.mr` script language (piranha); library in `es/`, engines in `assets/engines/`.

## Map of the fork's code

| Area | Files |
|---|---|
| Forced induction model | `include/forced_induction.h`, `src/forced_induction.cpp` (spool, BOV, surge, charge temperature, backpressure, sound controls) |
| Wiring into the physics | `Engine::updateForcedInduction` (`src/engine.cpp`), called once per step in `PistonEngineSimulator::simulateStep_`; `Intake` inlet pressure/temperature, `ExhaustSystem` outlet pressure |
| Turbo sound | `include/turbo_sound.h`, `src/turbo_sound.cpp` |
| Pipe impulse responses | `include/exhaust_ir_generator.h`, `src/exhaust_ir_generator.cpp`; `ImpulseResponse` can hold generated samples |
| Rasp | `include/rasp_filter.h` (per exhaust channel, inside `Synthesizer::renderAudio`) |
| Afterfire | `include/afterfire.h`, `src/afterfire.cpp`, used in `PistonEngineSimulator::writeToSynthesizer` |
| Synthesizer changes | `src/synthesizer.cpp`: aux control channels, turbo mix after the leveler, soft knee, engine/turbo stem volumes |
| Script bindings | `scripting/include/forced_induction_node.h`, `pipe_impulse_response_node.h`, `exhaust_system_node.h`, `intake_node.h`; registration in `scripting/src/language_rules.cpp`; `.mr` declarations in `es/objects/objects.mr` (also `units.bar`) |
| UI | `src/right_gauge_cluster.cpp` (BOOST / VACUUM gauge), `src/engine_sim_application.cpp` (F5 recording) |
| Harness | `headless/eshead.cpp`, scenarios in `headless/scenarios/` |
| Run folder | `scripts/make-run-folder.ps1` |

## Invariants: keep these true
- Every new feature defaults to off (`0`, `no_forced_induction()`, no generated IR). Existing engine scripts must
  behave exactly as before. When a change should not affect them, check that a naturally aspirated render is
  bit-identical before and after (`eshead` + file hash).
- Synthesizer input channels: `[audio channels: one per exhaust system][aux 0: engine load = manifold pressure / 1 atm][aux 1..4: turbo spool, load, vent, surge]`.
  Control signals go through these channels so they stay sample-aligned with the exhaust audio
  (do not pass them via shared variables: the audio thread runs ~100 ms behind the physics).
- The turbo layer, rasp and afterfire levels are relative to the leveled engine (≈ 0.7 × leveler target RMS).
- Afterfire uses a fixed-seed RNG: renders are repeatable. Keep it deterministic.
- `Simulator::startFixedFrame(dt)` is what makes the harness deterministic; the app uses `startFrame`.
- Script floats arrive as `double` through `addInput`; never bind them to `float` members (stage in a double).
- Pipe gas dynamics (`include/pipe_solver.h`, `src/pipe_solver.cpp`; prototype and tests in the private workspace
  tool pipesolve): `exhaust_system(pipe_physics: 1)` / `exhaust_pipe(physics: 1)`. The exhaust valve flow of each
  fluid step (`PistonEngineSimulator::simulateStep_`) feeds a 1D pipe (one pipe step per fluid step at dx 1.5 cm);
  the engine is unchanged (no pressure feedback yet). The pipe sound (pressure at 1 m, free field) is collected at
  the fluid rate; for now only the harness uses it (`ESPIPEWAV`, resampled to 44.1 kHz). Default 0 = bit-identical.
  `pipe_physics: 2` (pressure feedback): the runners flow straight into the pipe head; the flow of all runners of an
  exhaust is solved together against the pipe-end response p = p0 + (c/A)(mdot - mdot_prev) (bracketed Illinois:
  the orifice law is a square root near equal pressures, Newton did not converge and the loop blew up), then moved
  with `GasSystem::flow` against a reservoir at that pressure. Numerically clean (independent of dx), but ATG's
  lumped runner volume + primary orifice low-passes the pulses: much duller sound than pipe_physics 1. Next: couple
  the exhaust valves straight to the pipe (bypass the lumped runner), later primaries as 1D pipes.
  Turbo (pipe_physics 2 + forced_induction): runners -> turbine housing (pipe_turbine_volume) -> turbine nozzle ->
  pipe, both stages implicit (`solveFlowsInto`); the nozzle adapts like a wastegate to ATG's backpressure; turbine
  work taken out of the gas (eta 0.7). Mufflers/cats/resonators: `PipeSolver::Section` -> uniform segments joined
  by junctions (characteristics + Bernoulli + Borda-Carnot/contraction loss; expansion chamber TL within 0.3 dB of
  theory to ~1 kHz at 1.5 cm cells). exhaust_pipe maps muffler/cat/resonator to sections (pipe_muffler etc.).
  Tests for PipeSolver: workspace tool pipetest (built against src/pipe_solver.cpp).
  Turbine: fixed nozzle (0.2 x outlet_flow_rate) + wastegate opening only when boost >= 0.9 x target (an earlier
  adaptive nozzle opened fully on overrun and made turbo engines louder off-throttle). Overrun turbulence:
  `pipe_turbulence` (0.45) x overrun factor from the PEDAL (`Engine::getSpeedControl()`, 0 = released) and falling
  rpm (full from -200 rpm/s). Pitfall: `Engine::getThrottle()` is the plate closure (1 = shut), not the pedal.
  `pipe_collector_volume` (NA): merge volume between runners and pipe (experimental; did not fix the Zero).
  Known open issue: high-overlap engines (Zero) show a bistable low-power state in pipe_physics 2 (cylinders of a
  bank meet in one pipe point; needs primary pipes = pipe network).
- Pipe networks (`include/pipe_network.h`, `src/pipe_network.cpp`): pipes joined at N-way nodes (common-pressure
  model; collector nodes = axial momentum balance), End types Inlet/Outlet/Closed/External, shared dt.
  `ExhaustSystem::buildPipeNetwork` (layouts 1 = N-1, 2 = N-N + balance pipes); with feedback each runner is
  coupled to the head of its own primary (`couplePipeRunners`).
- Realistic cylinder model, `engine(cylinder_model: 1)` (`Engine::getCylinderModel`, switches set in
  `PistonEngineSimulator::loadSimulation`): `GasSystem::s_enthalpyFlow` (transfers carry enthalpy; the source loses
  E (1 - (1 - x)^g), g = h/e) and `s_realThermo` (c_v/R = A + B T blended fresh/burned by x_b = 1 - p_o2/0.21 -
  p_fuel; p = nRT/V; cached T); `CombustionChamber`: Hohenberg + exhaust port heat loss, Wiebe burn
  (`FlameEvent::burnTime/elapsed/xb`), FMEP friction in `apply()`, intake reversion slug; `IgnitionModule::
  feedAutoAdvance` (auto MBT, CA50 = 8 deg); `Intake::process` 21% O2, lambda 0.87. Mode 0 must stay bit-identical
  (check a GS500 dyno before/after: even reordering a multiplication in initialize() broke it once).
- Intake runner pipes (cylinder_model 1): `intake(physics_runners: 1)`, pipes built in `loadSimulation`, coupled in
  `PistonEngineSimulator::coupleIntakeRunners` (port <-> pipe head implicit, always pressure-dependent: a fixed
  mass draw at a closed pipe end self-excites the quarter-wave mode; open end in the plenum via
  `PipeSolver::setAmbient` + `takeOutletMass/Energy`).
- Real-time work (2d): pipe tasks = every exhaust with a pipe + intake runner groups (<= 4 cylinders), each with a
  coupling phase and a pipe-step phase (`PistonEngineSimulator::pipeCouple/pipeAdvance`), run by `PipeWorkers`
  (one thread per task by default, `ESPIPETHREADS`). Pipelined: the main thread waits only for the couplings; the
  pipe step of fluid step n overlaps the valve flows of n+1 and the rigid-body step; `endFrame()` drains. Invariants:
  threaded == serial bit for bit (check a full dyno sweep with ESPIPETHREADS=0 and default); a worker's pipe step
  must not read anything the main thread writes meanwhile (hence `latchPipeTurbulenceScale`, the plenum state
  recorded by `settleIntakePlenum` after `waitIntakeDone`); profiling counters only on the main thread.
  `PipeSolver` AVX2 kernels (`reconstructAndFluxSimd`, `frictionSimd`) mirror the scalar code operation by
  operation: `pipetest simdcheck` must report 0 differing cells. Default on AVX2 is the single-precision path
  (`s_f32`, `ESPIPEF32=0` off): `reconstructAndFluxF32` + `frictionF32` keep a float mirror of the primitives per
  segment (`fr/fu/fp/fc/fir`, `fValid`), interior face fluxes stay float (finishStep's update reads them), end
  faces and the two end cells per side are exact double (boundaries, junctions, couplings read W/C/IR there; the
  interior W is stale in this mode). MXCSR FTZ/DAZ only inside the f32 kernels (`FtzScope`). Store forwarding:
  load AoS state with `_mm256_set_pd`, never scalar-store-then-vector-load. `pipetest f32check` = error vs double.
  `ESCYLSUB=k` (experiment): valve flows every k-th fluid step. Network main pipes default to 3 cm cells
  (`ESPIPEDXMAIN` overrides). Coupling solve: derivative-guided first bracket + Illinois, tolerance 1e-6 kg/s
  (`ESCOUPLETOL`). `ESPROF=1` in eshead prints the breakdown. Model 1 starts primed (`Intake::carburettedMix`).
- Pipe sound in the app (R6): `PistonEngineSimulator::collectPipeAudio()` (in `endFrame`, after the workers are
  drained) sums `ExhaustSystem::takePipeAudio` over the exhausts, keeps it for the harness
  (`getFramePipePressure/Flux`) and writes it to `Synthesizer::writePipeAudio` (streaming windowed sinc, fluid rate
  -> 44.1 kHz, own ring buffer consumed together with the input channels; the render takes the shorter of the two).
  Mixed after the leveler by `AudioParameters::pipeMix` (key P, `ESPIPEMIX`), `pipeGain` 400 counts/Pa, slow
  limiter at 0.8 x leveler target. With pipeMix 0 the synthesizer output is unchanged, except that its render
  chunks follow the pipe ring (a few samples later).
- Harness WAV (third argument) is the app's output: synthesizer, or the pipe mix with `ESPIPEMIX`; `ESPIPEWAV`
  writes the raw pipe sound offline. In the harness synth noise and combustion randomness share `rand()` (one
  thread): render chunking changes later cycle variation; compare physics bitwise only between runs with the same
  audio path.
- Exhaust sound: presets and included engines use ATG's recorded IRs via `exhaust_pipe(impulse_response: ...)`.
  The geometry-computed IR (`pipe_impulse_response`, default of `exhaust_pipe` when no IR is given) is experimental:
  its pulse attack (~1.4 ms) and ring (~6 ms) are far shorter than recorded open exhausts (~10 ms / 35-60 ms),
  which is what makes it sound "plastic". `dry_mix` (per exhaust, raw signal next to the IR) defaults to 0.03 for
  computed IRs and 0 elsewhere. Planned replacement: 1D gas dynamics in the pipe, then an environment model.

## Build and test loop
- Toolchain: Visual Studio 2022+ (MSVC), CMake (4.x needs `"-DCMAKE_POLICY_VERSION_MINIMUM=3.5"`),
  vcpkg (`sdl2`, `sdl2-image` x64-windows; `boost-filesystem` x64-windows-static-md), win_flex_bison.
  `-DDISCORD_ENABLED=OFF`. Full command in README.md.
- Build targets: `engine-sim-app` and `eshead`. Then `scripts/make-run-folder.ps1`; run from `run\bin`
  (paths `../es`, `../assets`, `../basic` are relative to the working directory).
- After editing `es/` or `assets/`, the run folder needs updating (rerun the script with `-KeepAssets` to keep a
  modified `main.mr`).
- Prefer the harness over driving the GUI: `eshead <top.mr> <scenario> [out.wav]`. Write gear pulls with
  `upto <rpm>` / `downto <rpm>` (shift at an rpm) instead of fixed `run` times, so they fit any engine. `sweep a b step settle` is a
  full-throttle dyno (use settle >= 2 s for turbo engines; sweep in 100–500 rpm steps, 1000 rpm steps hide detail).
  Env: `ESTRACE=1` (per-frame trace incl. boost/spool/charge temp/BOV), `ESAFTER=1` (exhaust heat, overrun, pop
  count), `ESENGVOL=0` / `ESTURBOVOL=0` (stems), `ESDUMPIR=<prefix>` (write generated IRs), `ESSIMFREQ=<Hz>` (override simulation_frequency), `ESFLOWDUMP=<prefix>` (per-step exhaust valve flow,
  gas states and valve data as float32 rows + JSON layout, input for an offline pipe solver).
- `ESCYLDBG=<cyl>,<t0>`: per-cycle cylinder report (gas exchange, charge, work split, heat loss) + per-step
  crank-angle trace (p, T, burn fraction, port p/T). Dyno sweeps of model-1 engines that may stall at idle: keep
  the starter on until the dyno takes over (otherwise the dyno spins a dead engine backwards).
- You cannot listen. Judge sound by measurement and say so: FFT band shares (20–200, 200–500, 500–1500,
  1500–5000, 5000–16000 Hz), spectral centroid, RMS in time windows, transient counts (2 ms envelope vs a
  60 ms median), and stems instead of file differences when the physics differs between variants. The final
  judgement on how it sounds belongs to the human.

## Pitfalls (each of these has already cost time)
- `<windows.h>` defines `min`/`max` macros: write `(std::max)(a, b)` in headers and new code.
- PowerShell 5.1 splits `-DNAME=3.5` arguments: quote every `-D...` argument.
- When patching C++ string literals containing `\n` from a script, the escape can turn into a real newline.
  Use a proper editor/patch tool for those lines.
- `function(r)` curves in `.mr` are sampled with a triangle filter of radius `r`: sample spacing must be <= `r`,
  otherwise the value in the gaps is 0 (this once created a fake power hole).
- `idle_throttle_plate_position` is very sensitive (0.0005 ≈ 200 rpm).
- The simulator overestimates naturally aspirated torque; calibrations to real figures are documented in each
  engine's header. Restricting a turbo engine via `intake_flow_rate` also cuts turbo drive (the model uses
  manifold/inlet pressure as load); use runner, head or exhaust flow instead.
- Replacing text in scenario files: lines like `run 3.0` occur several times (also at idle).
- Delta-studio reads raw input; injected input (no device handle) goes to a virtual device. In the GUI, `A`
  toggles ignition: check its state before cranking.

## Ideas not done yet
Turbo restrictor parameter (choked compressor flow), anti-lag, turbine keeping some speed on overrun,
gearbox whine, branched exhausts (X/H-pipe), dyno CSV export, warning for sparse `function()` curves,
a permanent REC indicator.
