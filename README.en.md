# LAMMPS Research Workflow

An Agent Skill for building and running LAMMPS models, resuming simulations and analyzing trajectories. Start from a model description, an existing input deck or a dump file.

[中文](README.md) · [Download the skill](https://github.com/isabellayoungbrown52-hash/lammps-research-workflow/releases/latest/download/lammps-research-workflow.zip) · [Agent instructions](SKILL.md) · [Worked examples in Chinese](references/examples.md) · [Interactive trajectory](https://isabellayoungbrown52-hash.github.io/lammps-research-workflow/)

[![Snapshots and traces for water, an FCC solid, bead chains and a confined fluid](assets/models.png)](references/examples.md)

## Give your agent a problem

> Use $lammps-research-workflow to build an 864-particle FCC crystal at 40 K. After thermalization, sample 4 ps. Compare the nearest-neighbour distance from the lattice constant with the first peak of the radial distribution. Count the neighbours in the first shell.

For a 5.40 Å lattice, the ideal nearest-neighbour distance is **3.82 Å**. The first peak in this run falls in the 3.7–3.8 Å bin. Counting neighbours up to 4.6 Å gives **12.00 per site**. The [worked calculation](references/examples.md#fcc) includes the commands and bin counts.

## Install

Clone into your client's skills directory, or extract the [lightweight package](https://github.com/isabellayoungbrown52-hash/lammps-research-workflow/releases/latest/download/lammps-research-workflow.zip). For Codex, run

```bash
git clone https://github.com/isabellayoungbrown52-hash/lammps-research-workflow.git "$HOME/.codex/skills/lammps-research-workflow"
```

Python 3.10+ is enough for the bundled trajectory. To run simulations, install [LAMMPS](https://docs.lammps.org/Install.html) and put `lmp` on PATH or set `LAMMPS_EXE`. Run these commands from the repository root, using fresh output paths.

```bash
python scripts/analyze.py --out results
python scripts/md.py doctor
python scripts/demo.py --out run/water
python scripts/gallery.py --out run/gallery
```

The first command analyzes 401 frames with the Python standard library. The water demo runs two segments, verifies the checkpoint and writes `run/water/report.svg`. The gallery runs water, crystal and chain simulations, then analyzes the bundled slit trajectory. To render both figures, install the optional plotting dependency and run

```bash
npm install --no-save --package-lock=false @napi-rs/canvas@0.1.80
node scripts/gallery.cjs run/gallery
```

![Water oxygen RDF, FCC coordination, chain relaxation and density in a slit](assets/observables.png)

The water and crystal panels use identical pair counting. The liquid approaches a uniform distribution at larger distances, while the crystal retains distinct shells. The chain panel tracks bending from straight initial conditions. The slit profile counts particles in parallel slabs.

## Try another task

| System | Prompt for your agent |
| --- | --- |
| Water | Run a 216-molecule SPC/E box at 300 K. Check the bonds and angles. Compute the oxygen RDF and self MSD, including the number of time origins at each lag. |
| Linear chains | Simulate 36 six-bead chains for 4 ps. Use the bond graph and image flags to compute the radius of gyration and end-to-end distance of each chain. Which chain has the closest ends at the last frame? |
| Confined fluid | Trace particle 3 in the bundled slit. Explain how two exits belong to one visit and report the exposure used for the exit rate. |
| Existing project | Read the deck and log, identify the last complete step and continue to the planned endpoint. Compare positions and velocities at the join and count the shared frame once. |

![Water trajectories and temperature across a restart at 1 ps](assets/water-run.gif)

## Run a model step by step

```bash
python scripts/md.py build chain --cells 6 --steps 4000 --stride 100 --out run/chain
python scripts/md.py run run/chain
python scripts/md.py verify run/chain
python scripts/chains.py run/chain/chain.data run/chain/traj.dump --dt-fs 1 --out run/shape
python scripts/md.py resume run/chain --steps 1000 --out run/next
python scripts/md.py run run/next
```

The other builders are `spce`, `fcc` and `slit`. The runner keeps editable inputs, a manifest, native logs, trajectories, restart files and a verification record. Use `md.py stage` with existing force fields and a compatible custom deck. Use `bulk.py` on fixed periodic orthogonal boxes, `chains.py` on unbranched linear molecules, and `analyze.py` on planar slits. `bridges.py` accepts per-frame hydrogen bond graphs.

[Model builders](scripts/systems.py) · [Run and restart](references/execution.md) · [Analysis](references/analysis.md) · [Chinese video with subtitles](https://isabellayoungbrown52-hash.github.io/lammps-research-workflow/#movie) · [Full archive](https://github.com/isabellayoungbrown52-hash/lammps-research-workflow/archive/refs/heads/main.zip)
