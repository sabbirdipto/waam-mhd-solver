import csv
import gzip
import re
from functools import lru_cache
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
TIME = re.compile(r"\d+(\.\d+)?$")


def read_text(path):
    path = Path(path)
    if path.exists():
        return path.read_text()
    return gzip.open(f"{path}.gz", "rt").read()


def exists(path):
    return Path(path).exists() or Path(f"{path}.gz").exists()


def read_list(path):
    text = read_text(path)
    head = re.search(r"\n\s*\d+\s*\(", text)
    body = text[head.end():text.rindex(")")]
    return np.array(body.replace("(", " ").replace(")", " ").split(), float)


def read_field(path, size):
    text = read_text(path)
    head = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*\d+\s*\(", text)
    if head:
        body = text[head.end():text.index("\n)", head.end())]
        values = np.array(body.replace("(", " ").replace(")", " ").split(), float)
        return values.reshape(-1, 3) if head[1] == "vector" else values
    value = re.search(r"internalField\s+uniform\s+([^;]+);", text)[1]
    numbers = np.array(value.strip("() ").split(), float)
    return np.tile(numbers, (size, 1)) if len(numbers) == 3 else np.full(size, numbers[0])


def number(text, key):
    found = re.search(rf"^\s*{key}\s+([-+0-9.eE]+)\s*;", text, re.M)
    return float(found[1]) if found else None


class FoamCase:
    def __init__(self, name, runs=ROOT / "runs"):
        self.name = name
        self.path = Path(runs) / name
        if not self.path.is_dir():
            raise SystemExit(f"No results for {name} in {runs}")
        with open(ROOT / "caseMatrix.csv") as f:
            row = next((r for r in csv.DictReader(f) if r["case"] == name), None)
        if row is None:
            raise SystemExit(f"{name} is not in caseMatrix.csv")
        self.parent = FoamCase(row["parent"], runs) if row["parent"] else None

        points = read_list(self.path / "constant/polyMesh/points").reshape(-1, 3) * 1e3
        edges = [np.unique(np.round(points[:, i], 6)) for i in range(3)]
        self.x, self.y, self.z = ((e[1:] + e[:-1]) / 2 for e in edges)
        self.dx, self.dy, self.dz = (np.diff(e) for e in edges)
        self.shape = len(self.x), len(self.y), len(self.z)
        self.size = int(np.prod(self.shape))

        material = (self.path / "constant/transportProperties").read_text()
        metal, _, plate = material.partition("\nplate")
        self.solidus = number(metal, "Tsolidus")
        self.liquidus = number(metal, "Tliquidus")
        self.plate_solidus = number(plate, "Tsolidus") or self.solidus

        self.parameters = (self.path / "constant/caseParameters").read_text()
        field = re.search(r"^\s*B_applied_T\s+\(([^)]*)\)", self.parameters, re.M)
        field = [1e3 * float(b) for b in field[1].split()] if field else [0, 0, 0]
        parts = [f"$B_{a}$ = {b:+.0f} mT" for a, b in zip("xyz", field) if b]
        self.label = ", ".join(parts) or "no applied field"
        if self.parent:
            self.label = f"{self.parent.label}, arc off"

    @lru_cache
    def processors(self):
        return sorted(self.path.glob("processor[0-9]*"), key=lambda p: int(p.name[9:]))

    def times(self):
        folders = [self.path] + self.processors()[:1]
        names = {d.name for f in folders for d in f.iterdir() if TIME.match(d.name) and exists(d / "T")}
        return sorted(names - {"0"}, key=float)

    def find_time(self, time):
        match = [t for t in self.times() if abs(float(t) - time) < 1e-6]
        if not match:
            raise SystemExit(f"{self.name} has no results at {time} s. Available: {' '.join(self.times())}")
        return match[0]

    @lru_cache
    def addressing(self, processor):
        return read_list(processor / "constant/polyMesh/cellProcAddressing").astype(int)

    def read(self, field, time):
        path = self.path / time / field
        if exists(path):
            values = read_field(path, self.size)
        else:
            values = None
            for processor in self.processors():
                cells = self.addressing(processor)
                part = read_field(processor / time / field, len(cells))
                if values is None:
                    values = np.zeros((self.size,) + part.shape[1:])
                values[cells] = part
        nx, ny, nz = self.shape
        return np.moveaxis(values.reshape((nz, ny, nx) + values.shape[1:]), (0, 1, 2), (2, 1, 0))

    def arc_x(self, time):
        start = number(self.parameters, "arc_x0_m")
        speed = number(self.parameters, "travel_speed_m_s")
        return None if start is None or speed is None else 1e3 * (start + speed * float(time))
