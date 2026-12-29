# Next runs: a short guide

This folder describes the simulations we still want to run before writing the paper. This file
is the readable overview. `RUN_PLAN.md` has every parameter, file path and code change, and is
what you (or an AI agent) should follow when actually running things.

## The project in one paragraph

A dark photon is a hypothetical dark-matter particle that can turn into ordinary plasma waves
when its mass matches the plasma frequency of the gas it passes through. As the universe
expands the gas thins out, so every dark photon goes through this match ("the resonance") once,
slowly. A simple (linear) calculation says how much energy the gas absorbs at that moment, and
observations that limit gas heating (the cosmic microwave background spectrum, the temperature
of intergalactic gas) then limit the dark photon. Two recent papers argue that the real,
nonlinear plasma behaves differently: one (HHS) says it absorbs almost nothing, the other (Li et
al.) says it absorbs a reduced amount. With our own simulations we find that the plasma still
absorbs **about half** of the linear amount, and we have a proof that, under clear assumptions,
it can never absorb less than half. The runs below check the parts of this story that are not
yet tested well enough.

## Words used in this folder

| Word | Meaning |
|---|---|
| **Resonance crossing, sweep** | The slow passage through the mass match. In a simulation we "sweep" the drive frequency through the plasma frequency at a chosen rate. |
| **Linear deposit, `Q_lin`** | The energy a simple (linear) plasma absorbs in one crossing. |
| **Deposit fraction, `f`** | The energy our nonlinear plasma actually absorbs, divided by `Q_lin`. `f = 1` means "as in the simple calculation"; we measure `f ≈ 0.56`. |
| **Linewidth, `ζ`** | How wide in frequency the plasma's response is. A turbulent plasma has a wide line. |
| **Adiabaticity, `A`** | How slowly the sweep crosses the line (the number of response times spent inside it). The real universe is very slow (`A ~ 20,000`); our runs reach `A ≈ 35`. Larger is more realistic and more expensive. |
| **Drive, `E_DP`** | How strongly the dark photon pushes the plasma. Real values are weaker than any we can simulate, so we extrapolate. |
| **2D / 3D** | Simulations in two or three space dimensions. The universe is 3D, but 3D runs cost ~50 times more, so most of our evidence is 2D. |
| **Zakharov model** | The fluid description of plasma waves we simulate most (`python/zakharov.py`). Fast, runs on one GPU. |
| **PIC (particle-in-cell)** | A slower simulation that follows individual particles (`python/espic.py`); used as a check of the fluid model. |
| **Self-detuning** | A hot plasma has a slightly lower plasma frequency. As it absorbs energy it heats, its frequency moves, and it can slide off the resonance and stop absorbing early. |
| **Seed** | The random starting noise of a run. Repeating a run with other seeds measures the run-to-run scatter. |
| **FIRAS bound, Lyman-α bound** | The two observational limits we recompute: early-universe heating seen in the microwave-background spectrum (FIRAS), and late heating of intergalactic gas (Lyman-α). |
| **GPU-hour** | One hour on one GPU (NVIDIA A100). Our allocation at NERSC charges a quarter of a node-hour per GPU-hour. |

## The runs, in order of priority

| Run set | Question it answers | Why it matters | If the answer is bad | Cost (GPU-h) |
|---|---|---|---|---|
| **L1** Self-limited heating | When the plasma heats and slides off its own line, how far does it slide before it stops absorbing? | This one number sets our Lyman-α limit. Today it is measured only in fast, unrealistic sweeps. | Our Lyman-α limit gets weaker by up to ~3×, but Li et al.'s limit stays safe. | 20–40 |
| **B** Three dimensions | Is the ~0.56 deposit the same in 3D as in 2D? | Every number in the paper comes from 2D. Our only 3D sweep is not in the slow regime. | If 3D gives ~0.4, the FIRAS limits weaken by ~1.6× instead of 1.3×; the main claim survives. | 55–85 |
| **D** Strong heating | Does our heating model still work when the gas heats ~40 times, as needed for the lowest masses before recombination? | The FIRAS limit near `10⁻⁷ eV` rests on this model alone. | That part of the FIRAS curve becomes a lower limit only. | ~16 |
| **A** Repeats of the slowest sweep | Does the slowest 2D sweep give the same answer with different random noise, and with a smoother start? | Gives the key number `f` a proper error bar. | The `f ≈ 0.56` value would need revisiting. | ~30 |
| **C** Weak drive | Does `f` stay the same at weaker drive and slower sweep? | Our runs are stronger than reality; this checks the extrapolation. | A small (few %) shift in the limits. | ~50 |
| **L2** Weaker-drive line | How wide is the line at drives closer to the real ones? | Shortens the extrapolation behind the Lyman-α limit. | Optional. | ~120 |
| **E** Particle-code repeats | Is the particle code's slightly lower `f` real or noise? | Our conservative limits already assume the lower value. | Optional. | ~95–130 |

Suggested minimum for the paper: **L1, B and D** (about 90–140 GPU-hours, about 22–35
node-hours on our NERSC allocation).

## What is decided and what is not

- **Decided:** which questions to ask, and, for most runs, a reference run to copy so that the
  new run changes one setting only.
- **Not decided** (marked **[PROVISIONAL]** in `RUN_PLAN.md`, each with the reason and the
  alternatives): the exact design of the L1 runs, the 3D sweep speed and box size, the
  heating settings of D, and how many repeats are worth it. Every provisional design has a cheap
  first run (a "pilot") that should be checked before the expensive ones.

## How to start

1. Read `RUN_PLAN.md` §1 (setting up on another computer: the code is in git, the large raw
   files are only on NERSC, and the job script needs your account name).
2. Pick a run set, make the small code changes listed for it (§4 of `RUN_PLAN.md`), and run its
   pilot first.
3. When runs finish, rebuild the summary tables (`python/build_data.py`), re-run the notebook
   named in the run's section, and update `SUMMARY.md`.

## Where things are

| Place | Content |
|---|---|
| `SUMMARY.md` | The results so far, the paper plan, and what is still open. Start here. |
| `sec_analytic_notes.tex` (with `notes.tex`) | The analytic results, including the proof that `f > 1/2` and the Lyman-α estimate. |
| `python/` | The simulation codes (`zakharov.py`, `espic.py`), the run drivers (`run_zakharov.py`, `run_espic.py`) and the job script (`submit.sh`). |
| `review/` | Three independent reviews of the work and the extra runs they made. |
| `notebooks/` | Notebooks that recompute every number from the stored runs. |
| `data/` | Compact results of all 87 runs so far (`manifest.csv` lists them). |
