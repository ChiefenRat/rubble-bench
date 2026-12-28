"""Versioned immutable Snapshot Schema v1.0 writer, reader, validator, and SHA-256 helper."""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any, Dict, Union

import numpy as np

from .integrators import State, compute_conserved, dtype_for_precision

SCHEMA_VERSION = "1.0"

REQUIRED_KEYS = (
    "schema_version",
    "seed",
    "integrator",
    "precision",
    "dt",
    "softening_eps",
    "step",
    "time_code",
    "masses",
    "radii",
    "positions",
    "velocities",
    "energy",
    "momentum",
    "angular_momentum",
)


def _is_finite_number(val: Any) -> bool:
    return isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(float(val))


def state_to_snapshot_dict(state: State) -> Dict[str, Any]:
    """Convert a simulation State into a Schema v1.0 dictionary."""
    energy, momentum, angular_momentum = compute_conserved(state)
    snap: Dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "seed": int(state.seed),
        "integrator": str(state.integrator),
        "precision": str(state.precision),
        "dt": float(state.dt),
        "softening_eps": float(state.softening_eps),
        "step": int(state.step),
        "time_code": float(state.time_code),
        "masses": [float(x) for x in state.masses.tolist()],
        "radii": [float(x) for x in state.radii.tolist()],
        "positions": [[float(c) for c in row] for row in state.positions.tolist()],
        "velocities": [[float(c) for c in row] for row in state.velocities.tolist()],
        "energy": {
            "kinetic": float(energy["kinetic"]),
            "potential": float(energy["potential"]),
            "total": float(energy["total"]),
        },
        "momentum": [float(x) for x in momentum],
        "angular_momentum": [float(x) for x in angular_momentum],
    }
    validate_snapshot(snap)
    return snap


def validate_snapshot(snap: Dict[str, Any]) -> None:
    """Validate Schema v1.0 required keys, types, finite values, and array counts."""
    if not isinstance(snap, dict):
        raise ValueError("Snapshot must be a JSON object.")

    missing = [k for k in REQUIRED_KEYS if k not in snap]
    if missing:
        raise ValueError(f"Snapshot missing required keys: {missing}")

    if snap["schema_version"] != SCHEMA_VERSION:
        raise ValueError(
            f"Unsupported schema_version {snap['schema_version']!r} (expected {SCHEMA_VERSION!r})."
        )

    if snap["precision"] not in ("fp64", "fp32"):
        raise ValueError(f"Invalid precision {snap['precision']!r}.")

    for scalar_key in ("dt", "softening_eps", "time_code"):
        if not _is_finite_number(snap[scalar_key]):
            raise ValueError(f"Non-finite scalar field {scalar_key!r}: {snap[scalar_key]!r}")

    for int_key in ("seed", "step"):
        if not isinstance(snap[int_key], int) or isinstance(snap[int_key], bool) or snap[int_key] < 0:
            raise ValueError(f"Invalid non-negative integer field {int_key!r}: {snap[int_key]!r}")

    n = len(snap["masses"])
    if n == 0:
        raise ValueError("Snapshot must contain at least one particle.")
    if len(snap["radii"]) != n or len(snap["positions"]) != n or len(snap["velocities"]) != n:
        raise ValueError(
            f"Mismatched particle array lengths: masses={n}, radii={len(snap['radii'])}, "
            f"positions={len(snap['positions'])}, velocities={len(snap['velocities'])}"
        )

    for arr_name in ("masses", "radii"):
        for idx, v in enumerate(snap[arr_name]):
            if not _is_finite_number(v):
                raise ValueError(f"Non-finite value in {arr_name}[{idx}]: {v!r}")

    for vec_name in ("positions", "velocities"):
        for idx, row in enumerate(snap[vec_name]):
            if not isinstance(row, list) or len(row) != 3:
                raise ValueError(f"{vec_name}[{idx}] must be a 3-element list.")
            for c_idx, v in enumerate(row):
                if not _is_finite_number(v):
                    raise ValueError(f"Non-finite value in {vec_name}[{idx}][{c_idx}]: {v!r}")

    energy = snap["energy"]
    if not isinstance(energy, dict):
        raise ValueError("energy must be an object with kinetic, potential, total.")
    for ek in ("kinetic", "potential", "total"):
        if ek not in energy or not _is_finite_number(energy[ek]):
            raise ValueError(f"Missing or non-finite energy[{ek!r}].")

    for vname in ("momentum", "angular_momentum"):
        vec = snap[vname]
        if not isinstance(vec, list) or len(vec) != 3 or not all(_is_finite_number(v) for v in vec):
            raise ValueError(f"{vname} must be a 3-element list of finite numbers.")


def snapshot_dict_to_state(snap: Dict[str, Any]) -> State:
    """Reconstruct a simulation State from a validated Schema v1.0 dict."""
    validate_snapshot(snap)
    precision = str(snap["precision"])
    ftype = dtype_for_precision(precision)
    return State(
        masses=np.array(snap["masses"], dtype=ftype),
        radii=np.array(snap["radii"], dtype=ftype),
        positions=np.array(snap["positions"], dtype=ftype),
        velocities=np.array(snap["velocities"], dtype=ftype),
        step=int(snap["step"]),
        time_code=float(snap["time_code"]),
        precision=precision,
        seed=int(snap["seed"]),
        softening_eps=float(snap["softening_eps"]),
        dt=float(snap["dt"]),
        integrator=str(snap["integrator"]),
    )


def canonical_json_bytes(snap: Dict[str, Any]) -> bytes:
    """Deterministic UTF-8 canonical JSON bytes for SHA-256 hashing."""
    validate_snapshot(snap)
    payload = json.dumps(snap, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False)
    return payload.encode("utf-8")


def snapshot_sha256(snap: Union[Dict[str, Any], State]) -> str:
    """Return hex SHA-256 content hash of a snapshot dict or State."""
    data = state_to_snapshot_dict(snap) if isinstance(snap, State) else snap
    return hashlib.sha256(canonical_json_bytes(data)).hexdigest()


def write_snapshot(path: Union[str, Path], snap: Union[Dict[str, Any], State]) -> str:
    """Write a Schema v1.0 snapshot JSON file and return its SHA-256 hex digest."""
    data = state_to_snapshot_dict(snap) if isinstance(snap, State) else snap
    validate_snapshot(data)
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(data, indent=2, ensure_ascii=True, allow_nan=False) + "\n"
    out_path.write_text(text, encoding="utf-8")
    return snapshot_sha256(data)


def load_snapshot(path: Union[str, Path]) -> Dict[str, Any]:
    """Load and validate a Schema v1.0 snapshot JSON file."""
    in_path = Path(path)
    raw = in_path.read_text(encoding="utf-8")
    data = json.loads(raw)
    validate_snapshot(data)
    return data
