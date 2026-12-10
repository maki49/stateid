"""Read operation identifiers, spin lifts and theoretical characters from IRSSG stdout."""
from dataclasses import dataclass
import re

import numpy as np


@dataclass(frozen=True)
class SpinOperation:
    rotation: np.ndarray
    translation: np.ndarray
    spin: np.ndarray
    lift: np.ndarray
    anti: bool


@dataclass(frozen=True)
class IRSSGTable:
    kpoint: np.ndarray
    name: str
    columns: tuple[int, ...]
    anti_ids: tuple[int, ...]
    characters: dict[str, np.ndarray]
    phase: np.ndarray


_NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"
_COMPLEX = re.compile(r"(" + _NUMBER + r")([-+]\d+(?:\.\d*)?)i")


def read_native_tables(output):
    pieces = re.split(r"(?m)^\s*knum\s*=\s*\d+[^\n]*\n", output)
    lines = pieces[0].splitlines()
    operations = {}
    for i, line in enumerate(lines):
        match = re.fullmatch(r"\s*#\s*(\d+)\s+(with|without) time reversal\s*", line)
        if not match:
            continue
        rows = [list(map(float, re.findall(_NUMBER, v))) for v in lines[i+1:i+4]]
        if list(map(len, rows)) != [14, 14, 10]:
            raise ValueError("unsupported IRSSG spin operation layout")
        geom = np.array([v[:7] for v in rows])
        lift = np.array([v[10::2] for v in rows[:2]]) + 1j*np.array([v[11::2] for v in rows[:2]])
        idx = int(match[1])
        if idx in operations:
            raise ValueError("duplicate IRSSG operation ID")
        operations[idx] = SpinOperation(geom[:, 3:6], geom[:, 6], geom[:, :3], lift, match[2] == "with")

    tables = []
    for block in pieces[1:]:
        coords = re.search(r"(?m)^\s*K\s*=([^\n]+)", block)
        point = re.search(r"kname\s*=\s*(\S+)", block)
        heading = re.search(r"(?m)^\s*tor\s+([\d \t]+)\n", block)
        complete = re.search(r"(?:Coirreps|Irreps) for complete group:\s*([^\n]+)", block)
        if not (coords and point and heading and complete):
            raise ValueError("incomplete or unsupported IRSSG theoretical character table")
        columns = tuple(map(int, heading[1].split()))
        if len(set(columns)) != len(columns) or any(c not in operations or operations[c].anti for c in columns):
            raise ValueError("invalid unitary column IDs in IRSSG table")
        anti = re.search(r"(\d+) anti-unitary elements of the little group:\s*\n((?:[ \t]+[0-9 \t]+\n)+)", block)
        anti_ids = tuple(map(int, anti[2].split())) if anti else ()
        if ((anti and len(anti_ids) != int(anti[1])) or len(set(anti_ids)) != len(anti_ids)
                or any(c not in operations or not operations[c].anti for c in anti_ids)
                or (not anti and "No anti-unitary elements" not in block)):
            raise ValueError("invalid antiunitary IDs in IRSSG table")
        raw, phase = {}, np.ones(len(columns), complex)
        for line in block[heading.end():complete.start()].strip().splitlines():
            name = line.split()[0]
            pairs = _COMPLEX.findall(line)
            if len(pairs) != len(columns):
                raise ValueError("incomplete IRSSG character row")
            values = np.array([complex(float(a), float(b)) for a, b in pairs])
            if name == "phase":
                phase = values
            else:
                if name in raw:
                    raise ValueError("duplicate IRSSG character row")
                raw[name] = values
        # Wigner b/c rows may repeat or pair the unitary irrep name.
        # Tokenize against whole known labels (GM1 must not consume GM10).
        labels = sorted(raw, key=len, reverse=True)
        rows = {}
        for label in map(str.strip, complete[1].strip().split(",")):
            rem = label
            values = np.zeros(len(columns), complex)
            while rem:
                token = next((v for v in labels if rem.startswith(v)), None)
                if token is None:
                    raise ValueError(f"unsupported IRSSG corepresentation notation: {label}")
                values += raw[token]
                rem = rem[len(token):]
            if not label or label in rows:
                raise ValueError("empty or repeated IRSSG corepresentation label")
            rows[label] = values
        kpoint = np.array(list(map(float, coords[1].split())))
        if kpoint.shape != (3,) or not np.all(np.isfinite(kpoint)):
            raise ValueError("invalid IRSSG k point")
        tables.append(IRSSGTable(kpoint, point[1], columns, anti_ids, rows, phase))
    if not operations or not tables:
        raise ValueError("IRSSG did not return operations and character tables")
    return operations, tables
