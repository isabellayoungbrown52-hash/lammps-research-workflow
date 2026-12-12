"""Editable LAMMPS smoke cases. Water parameters: docs.lammps.org/Howto_spc.html."""

import math
import random


def water_data(cells, seed):
    # One O per lattice site, independently rotated rigid geometry.
    n = cells**3
    length = (n * 18.0154 / (0.602214076 * 0.997)) ** (1 / 3)
    step = length / cells
    rng = random.Random(seed)
    atoms, bonds, angles = [], [], []
    for i in range(n):
        center = [(v + 0.5) * step for v in (i % cells, i // cells % cells, i // cells**2)]
        # Rotate two unit vectors by a random orthonormal basis.
        v = [rng.gauss(0, 1) for _ in range(3)]
        u = [x / math.hypot(*v) for x in v]
        t = [rng.gauss(0, 1) for _ in range(3)]
        dot = sum(a * b for a, b in zip(t, u))
        t = [a - dot * b for a, b in zip(t, u)]
        w = [a / math.hypot(*t) for a in t]
        theta = math.radians(109.47)
        arm = [a * math.cos(theta) + b * math.sin(theta) for a, b in zip(u, w)]
        o = 3 * i + 1
        for j, offset in enumerate(([0, 0, 0], u, arm)):
            xyz = " ".join(f"{x + d:.12f}" for x, d in zip(center, offset))
            atoms.append(f"{o + j} {i + 1} {2 if j else 1} {0.4238 if j else -0.8476} {xyz}")
        bonds.extend([f"{2 * i + 1} 1 {o} {o + 1}", f"{2 * i + 2} 1 {o} {o + 2}"])
        angles.append(f"{i + 1} 1 {o + 1} {o} {o + 2}")
    data = [
        "SPC/E bulk water, simple cubic start",
        "",
        f"{3 * n} atoms",
        f"{2 * n} bonds",
        f"{n} angles",
        "",
        "2 atom types",
        "1 bond types",
        "1 angle types",
        "",
    ]
    data += [f"0 {length:.12f} {axis}lo {axis}hi" for axis in "xyz"]
    data += [
        "",
        "Masses",
        "",
        "1 15.9994",
        "2 1.008",
        "",
        "Atoms # full",
        "",
        *atoms,
        "",
        "Bonds",
        "",
        *bonds,
        "",
        "Angles",
        "",
        *angles,
    ]
    return "\n".join(data) + "\n"


def chain_data(n):
    """n² initially straight, equal-mass n-mers in a periodic cube."""
    spacing = 3.8
    atoms, bonds = [], []
    for k in range(n * n):
        for x in range(n):
            i = k * n + x + 1
            coords = " ".join(f"{(v + 0.5) * spacing:.8f}" for v in (x, k % n, k // n))
            atoms.append(f"{i} {k + 1} 1 0 {coords}")
            if x:
                bonds.append(f"{len(bonds) + 1} 1 {i - 1} {i}")
    return "\n".join(
        [
            "Linear bead chains",
            "",
            f"{len(atoms)} atoms",
            f"{len(bonds)} bonds",
            "",
            "1 atom types",
            "1 bond types",
            "",
            *(f"0 {n * spacing:.8f} {a}lo {a}hi" for a in "xyz"),
            "",
            "Masses",
            "",
            "1 39.948",
            "",
            "Atoms # full",
            "",
            *atoms,
            "",
            "Bonds",
            "",
            *bonds,
            "",
        ]
    )


def prepare(folder, cfg, restarting):
    water = cfg["model"] == "spce"
    seed, temp, dt = cfg["seed"], cfg["temperature_K"], cfg["dt_fs"]
    lines = ["units real"]
    if restarting:
        lines += [
            "read_restart start.restart",
            "write_dump all custom restored.dump id type x y z vx vy vz modify sort id format float %.16g",
        ]
    elif water:
        folder.joinpath("water.data").write_text(water_data(cfg["cells"], seed), encoding="ascii")
        lines += [
            "atom_style full",
            "boundary p p p",
            "bond_style zero",
            "angle_style zero",
            "read_data water.data",
            "bond_coeff 1 1.0",
            "angle_coeff 1 109.47",
            "pair_style lj/cut/coul/long 8.0",
            "pair_coeff 1 1 0.1553 3.166",
            "pair_coeff 1 2 0 1",
            "pair_coeff 2 2 0 1",
            "special_bonds lj/coul 0 0 0",
        ]
    elif cfg["model"] == "fcc":
        n = cfg["cells"]
        lines += [
            "atom_style atomic",
            "boundary p p p",
            "lattice fcc 5.40",
            f"region cell block 0 {n} 0 {n} 0 {n} units lattice",
            "create_box 1 cell",
            "create_atoms 1 box",
            "mass 1 39.948",
            "pair_style lj/cut 8.5",
            "pair_coeff 1 1 0.238 3.4",
            "pair_modify shift yes",
        ]
    elif cfg["model"] == "chain":
        folder.joinpath("chain.data").write_text(chain_data(cfg["cells"]), encoding="ascii")
        lines += [
            "atom_style full",
            "boundary p p p",
            "bond_style harmonic",
            "read_data chain.data",
            "bond_coeff 1 5.0 3.8",
            "special_bonds lj 0 1 1",
            "pair_style lj/cut 8.5",
            "pair_coeff 1 1 0.238 3.4",
            "pair_modify shift yes",
        ]
    elif cfg["model"] == "slit":
        lines += [
            "atom_style atomic",
            "boundary p p f",
            "region cell block 0 25.2 0 25.2 0 24 units box",
            "create_box 1 cell",
            "lattice sc 4.2 origin 0.5 0.5 0.857142857143",
            "region fill block INF INF INF INF 3 21 units box",
            "create_atoms 1 region fill",
            "mass 1 39.948",
            "pair_style lj/cut 8.5",
            "pair_coeff 1 1 0.238 3.4",
            "pair_modify shift yes",
        ]
    if water:
        lines += ["kspace_style pppm 1.0e-5", "fix geom all shake 1.0e-9 200 0 b 1 a 1"]
    elif cfg["model"] == "slit":
        lines += [
            "fix walls all wall/lj93 zlo EDGE 0.40 3.4 8.5 zhi EDGE 0.40 3.4 8.5 units box",
            "fix_modify walls energy yes",
        ]
    lines += ["neighbor 1.5 bin", "neigh_modify every 1 delay 0 check yes", f"timestep {dt}"]
    if not restarting:
        lines += [f"velocity all create {temp} {seed} mom yes rot no dist gaussian"]
    stride = cfg["stride"]
    lines += ["thermo_style custom step atoms temp pe ke etotal press vol"]
    if cfg["model"] in ("spce", "fcc") and not restarting:
        warm_dt = 0.5 if water else dt
        damping = 10.0 if water else 100 * dt
        lines += [
            "log warmup.log",
            "thermo_modify lost error flush yes",
            "thermo 100",
            f"timestep {warm_dt}",
            f"fix pre all nvt temp {temp} {temp} {damping}",
            "run 2000",
            "unfix pre",
            "reset_timestep 0",
            f"timestep {dt}",
            "log native.log",
        ]
    lines += [
        f"fix bath all nvt temp {temp} {temp} {100 * dt}",
        "thermo_modify lost error flush yes format float %.15g",
        f"thermo {stride}",
        "run 0",
        "write_dump all custom initial.dump id type x y z vx vy vz modify sort id format float %.16g",
        f"dump trj all custom {stride} traj.dump id type x y z ix iy iz vx vy vz",
        "dump_modify trj sort id format float %.16g",
        f"restart {max(stride, (cfg['steps'] // stride // 4) * stride)} a.restart b.restart",
        f"run {cfg['end']} upto",
        "write_data final.data pair ij",
        "write_restart final.restart",
    ]
    folder.joinpath("run.in").write_text("\n".join(lines) + "\n", encoding="ascii")
    extra = {"spce": ["water.data"], "chain": ["chain.data"]}
    return ["run.in"] + (["start.restart"] if restarting else extra.get(cfg["model"], []))
