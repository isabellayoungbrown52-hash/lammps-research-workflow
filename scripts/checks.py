"""Read-only validation for LAMMPS text outputs. No simulation engine required."""

import collections
import gzip
import math


def require(condition, message):
    if not condition:
        raise ValueError(message)


def audit_data(path, style):
    """Check counts, charges and topology references in an atomic/full data file."""
    counts, ids, sums, kinds = {}, set(), [], collections.Counter()
    rows = {key: 0 for key in ("Bonds", "Angles", "Dihedrals", "Impropers")}
    section = None
    with path.open(encoding="utf-8-sig") as f:
        next(f, None)
        for line in f:
            s = line.split("#", 1)[0].strip()
            if not s:
                continue
            cols = s.split()
            if s[0].isalpha():
                section = s
                if s == "Atoms" and "#" in line:
                    tag = line.split("#", 1)[1].strip().split()
                    if tag and tag[0] in ("atomic", "full", "charge", "molecular"):
                        require(tag[0] == style, "atom style conflicts with Atoms heading")
            elif section is None and len(cols) == 2:
                counts[cols[1]] = int(cols[0])
            elif section == "Atoms":
                size = 7 if style == "full" else 5
                require(len(cols) in (size, size + 3), "unexpected Atoms columns")
                i = int(cols[0])
                require(i > 0 and i not in ids, "duplicate or nonpositive ID")
                ids.add(i)
                kinds[int(cols[2 if style == "full" else 1])] += 1
                require(all(math.isfinite(float(x)) for x in cols), "non-finite atom data")
                if style == "full":
                    sums.append(float(cols[3]))
            elif section in rows:
                n = {"Bonds": 2, "Angles": 3, "Dihedrals": 4, "Impropers": 4}[section]
                require(
                    len(cols) == n + 2 and all(int(x) in ids for x in cols[2:]),
                    f"bad {section} reference or Atoms section missing",
                )
                rows[section] += 1
    require(len(ids) > 0 and counts.get("atoms") == len(ids), "data atom count mismatch")
    for name, n in rows.items():
        require(counts.get(name.lower(), 0) == n, name + " count mismatch")
    return {
        "atoms": len(ids),
        "types": dict(kinds),
        "net_charge_e": math.fsum(sums) if sums else None,
        "topology": rows,
    }


def thermo(path):
    result, warnings, errors = [], [], []
    header = None
    if path.exists():
        with path.open(encoding="utf-8", errors="replace") as stream:
            for line in stream:
                s = line.strip()
                if s.startswith("WARNING"):
                    warnings.append(s[:400])
                if s.startswith("ERROR"):
                    errors.append(s[:400])
                words = s.split()
                if words[:1] == ["Step"]:
                    header = words
                elif s.startswith("Loop time"):
                    header = None
                elif header and len(words) == len(header) and words[0].lstrip("-").isdigit():
                    try:
                        vals = [float(x) for x in words]
                    except ValueError:
                        continue
                    require(all(math.isfinite(x) for x in vals), "nonfinite thermo output")
                    result.append(dict(zip(header, vals)))
    return result, list(dict.fromkeys(warnings)), errors


def frames(path, unwrap=False):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="ascii") as f:

        def read():
            s = f.readline()
            require(s, "truncated dump")
            return s.strip()

        for head in f:
            require(head.strip() == "ITEM: TIMESTEP", "unexpected dump header")
            step = int(read())
            require(read() == "ITEM: NUMBER OF ATOMS", "atom count missing")
            n = int(read())
            hdr = read().split()
            require(
                hdr[:3] == ["ITEM:", "BOX", "BOUNDS"]
                and hdr[3:] in (["pp", "pp", "ff"], ["pp", "pp", "pp"]),
                "unsupported box",
            )
            box = tuple(tuple(map(float, read().split())) for _ in range(3))
            require(
                all(len(v) == 2 and all(map(math.isfinite, v)) and v[1] > v[0] for v in box),
                "invalid box",
            )
            names = read().split()
            require(names[:2] == ["ITEM:", "ATOMS"], "missing atom header")
            names = names[2:]
            require(len(names) == len(set(names)), "duplicate column")
            indices = [names.index(x) for x in ("id", "type", "x", "y", "z")]
            if all(x in names for x in ("vx", "vy", "vz")):
                indices.extend(names.index(x) for x in ("vx", "vy", "vz"))
            images = [names.index(x) for x in ("ix", "iy", "iz")] if unwrap else []
            atoms = {}
            for _ in range(n):
                cols = read().split()
                require(len(cols) == len(names), "malformed atom record")
                i, k, *values = [cols[j] for j in indices]
                i = int(i)
                xyzv = tuple(map(float, values))
                require(
                    i not in atoms and i > 0 and all(map(math.isfinite, xyzv)),
                    "invalid atom ID/coordinate",
                )
                if unwrap:
                    xyzv = tuple(
                        xyzv[a] + int(cols[j]) * (box[a][1] - box[a][0])
                        for a, j in enumerate(images)
                    )
                atoms[i] = (int(k), xyzv)
            require(n > 0, "empty frame")
            yield step, hdr[3:], box, atoms


def scan(path, start=None, end=None, stride=None, count=None, spce=False):
    ids = box0 = first = prev = boundary = None
    n = 0
    max_bond = max_angle = 0.0
    for step, bc, box, atoms in frames(path):
        if n == 0:
            first = step
            ids = {i: x[0] for i, x in atoms.items()}
            box0, boundary = box, bc
            require(start is None or first == start, "unexpected first step")
            require(count is None or count == len(ids), "unexpected atom count")
        else:
            if stride is None:
                stride = step - prev
            require(stride > 0 and step - prev == stride, "missing or irregular frame")
            require(box == box0 and boundary == bc, "box changed")
            require(ids == {i: x[0] for i, x in atoms.items()}, "atom IDs/types changed")
        if bc[2] == "ff":
            require(
                all(box[2][0] <= x[1][2] <= box[2][1] for x in atoms.values()), "outside z bounds"
            )
        if spce:
            require(bc == ["pp"] * 3 and len(atoms) % 3 == 0, "SPC/E case layout differs")
            L = [b - a for a, b in box]
            for i in range(1, len(atoms) + 1, 3):
                require([atoms[j][0] for j in (i, i + 1, i + 2)] == [1, 2, 2], "water type order")
                arms = []
                for j in (i + 1, i + 2):
                    d = [atoms[j][1][a] - atoms[i][1][a] for a in range(3)]
                    v = [x - l * round(x / l) for x, l in zip(d, L)]
                    r = math.hypot(*v)
                    require(r > 0, "zero OH length")
                    max_bond = max(max_bond, abs(r - 1.0))
                    arms.append([x / r for x in v])
                dot = sum(x * y for x, y in zip(*arms))
                max_angle = max(
                    max_angle, abs(math.degrees(math.acos(min(1, max(-1, dot)))) - 109.47)
                )
        prev = step
        n += 1
    require(n > 0 and (end is None or end == prev), "missing final frame or empty dump")
    out = {
        "first_step": first,
        "last_step": prev,
        "frames": n,
        "atoms": len(ids),
        "stride": stride,
        "types": dict(collections.Counter(ids.values())),
        "boundary": boundary,
    }
    if spce:
        out.update(max_OH_error_A=max_bond, max_HOH_error_deg=max_angle)
        require(
            max_bond < 1e-3 and max_angle < 0.1, "rigid water geometry outside smoke tolerances"
        )
    return out


def continuity(before, after, position_limit=1e-7):
    """Compare prior final and resumed initial states, with periodic minimum images."""
    previous = None
    for previous in frames(before):
        pass
    current = next(frames(after))
    require(previous and previous[:3] == current[:3], "step, boundary or box changed")
    _, bc, box, ref = previous
    atoms = current[-1]
    require(ref.keys() == atoms.keys(), "restart IDs changed")
    errors = [0.0, 0.0]
    for i, (kind, v) in atoms.items():
        require(
            kind == ref[i][0] and len(v) == len(ref[i][1]) == 6, "need velocities and stable types"
        )
        for a, (x, y) in enumerate(zip(v, ref[i][1])):
            d = x - y
            if a < 3 and bc[a] == "pp":
                length = box[a][1] - box[a][0]
                d -= length * round(d / length)
            errors[a // 3] = max(errors[a // 3], abs(d))
    require(
        errors[0] < position_limit and errors[1] < 1e-10,
        "restart position or velocity discontinuity",
    )
    return {"position_A": errors[0], "velocity_A_per_fs": errors[1]}
