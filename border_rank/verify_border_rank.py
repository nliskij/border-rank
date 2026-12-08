#!/usr/bin/env python3
"""Verify a rational matrix multiplication border-rank certificate."""

from __future__ import annotations

import argparse
from collections import defaultdict
import json
import sys
from pathlib import Path
from typing import Any

from sympy import Matrix, Rational, expand

from load_exp_sympy import load_exp_as_matrix_triples
from verify_exp import (diff_tensors, expand_terms, infer_dimensions, read_terms,
                        parse_basis_name, target_trace_tensor)


class VerificationError(ValueError):
    pass


def require(condition: bool, message: str) -> None:
    if not condition:
        raise VerificationError(message)


def parse_basis(value: Any, name: str, size: int) -> Matrix:
    matrix = Matrix(value)
    require(matrix.shape == (size, size), f"basis {name} must be {size}x{size}")
    require(matrix.det() != 0, f"basis {name} is singular")
    return matrix


def read_weights(record, dims):
    weights = []
    for axis, size in zip("ABC", dims):
        w = record["weights"][axis]
        require(isinstance(w, list) and len(w) == size and all(type(x) is int for x in w),
                f"invalid weights for axis {axis}")
        weights.append(w)
    return weights


def weight_blocks(data, dims, rank):
    if data["kind"] == "diagonal_limit":
        return [(rank, read_weights(data, dims))]
    require(data["kind"] == "weighted_blocks", "unsupported witness kind")
    blocks = [(b["terms"], read_weights(b, dims)) for b in data["blocks"]]
    require(all(type(n) is int and n > 0 for n, _ in blocks) and sum(n for n, _ in blocks) == rank,
            "block lengths must partition all terms")
    return blocks


def verify(exp_path: Path, witness_path: Path) -> tuple[tuple[int, int, int], int, int, list[int]]:
    data = json.loads(witness_path.read_text())
    require("field" not in data, "expected rational coefficients")
    require(data.get("schema_version") in (1, 2), "unsupported witness schema")
    terms = list(read_terms(exp_path))
    tensor, rank = expand_terms(terms)
    dims = infer_dimensions(tensor)
    require(dims == tuple(sorted(dims)), f"noncanonical dimensions: {dims}")
    target = target_trace_tensor(*dims)
    if data["schema_version"] == 2:
        require(not any(k in data for k in ("deleted_terms", "nullcone_combination", "basis_matrices")),
                "a direct limit acts on the supplied factors")
        blocks = weight_blocks(data, dims, rank)
        residual = defaultdict(int, { (key, 0): -value for key, value in target.items() })
        offset = 0
        for count, weights in blocks:
            part = tensor if count == rank else expand_terms(terms[offset:offset+count])[0]
            offset += count
            for key, coefficient in part.items():
                if coefficient:
                    degree = 0
                    for axis, name in enumerate(key):
                        _, row, col = parse_basis_name(name)
                        degree += weights[axis][row-1] - weights[(axis+1)%3][col-1]
                    residual[key, degree] += coefficient
        orders = []
        for (key, degree), value in residual.items():
            if value:
                require(degree > 0, f"nonzero residual at {key} has degree {degree}")
                orders.append(degree)
        return dims, rank, rank, [min(orders)] if orders else []

    weights = read_weights(data, dims)
    errors = diff_tensors(tensor, target)
    require(not errors, ".exp file is not an exact decomposition of Tr(ABC)")
    require(("deleted_terms" in data) != ("nullcone_combination" in data),
            "expected one deletion or combination witness")
    bases = [parse_basis(data["basis_matrices"][name], name, size) for name, size in zip("ABC", dims)]
    inverses = [basis.inv() for basis in bases]
    triples = load_exp_as_matrix_triples(exp_path)
    combination = "nullcone_combination" in data
    if combination:
        witness = data["nullcone_combination"]
        numbers = witness["terms"]
        coefficients = [Rational(c) for c in witness["coefficients"]]
        require(len(numbers) == len(coefficients) and all(coefficients) and 1 in coefficients,
                "invalid normalized combination")
    else:
        numbers = data["deleted_terms"]
        require(isinstance(numbers, list) and numbers, "deleted_terms must be a nonempty list")
        coefficients = [1] * len(numbers)
    require(isinstance(numbers, list) and len(set(numbers)) == len(numbers)
            and all(type(n) is int and 1 <= n <= rank for n in numbers), "invalid term indices")
    orders = []
    residual = defaultdict(int)
    for number, coefficient in zip(numbers, coefficients):
        factors = []
        for axis, matrix in enumerate(triples[number-1]):
            nxt = (axis+1) % 3
            chart = inverses[axis] * matrix * bases[nxt]
            entries = [(i, j, weights[axis][i] - weights[nxt][j], v)
                       for (i, j), v in chart.todok().items() if expand(v) != 0]
            require(bool(entries), f"zero factor in term {number}")
            factors.append(entries)
        if combination:
            for i, j, a, u in factors[0]:
                for k, l, b, v in factors[1]:
                    for m, n, c, w in factors[2]:
                        residual[(i,j,k,l,m,n,a+b+c)] += coefficient*u*v*w
        else:
            degree = sum(min(e[2] for e in entries) for entries in factors)
            require(degree > 0, f"term {number} has degree {degree}")
            orders.append(degree)
    if combination:
        degrees = [key[-1] for key, value in residual.items() if expand(value) != 0]
        require(all(degree > 0 for degree in degrees), "combination has nonpositive order")
        orders = [min(degrees)] if degrees else []
    return dims, rank, rank - coefficients.count(1), orders


def case_pairs(path: Path) -> list[tuple[Path, Path]]:
    if path.is_file():
        raise VerificationError("directory scan expects a directory")
    return [(witness.parent / "decomposition.exp", witness)
            for witness in sorted(path.rglob("witness.json"))]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exp_or_directory", type=Path)
    parser.add_argument("witness", nargs="?", type=Path)
    args = parser.parse_args()
    pairs = ([(args.exp_or_directory, args.witness)] if args.witness is not None
             else case_pairs(args.exp_or_directory))
    require(bool(pairs), "no witness.json files found")

    failures = 0
    for exp_path, witness_path in pairs:
        try:
            dimensions, rank, border, orders = verify(exp_path, witness_path)
            print(f"VALID   {exp_path.parent}: dims={dimensions}, terms={rank}, "
                  f"border<={border}, orders={orders}")
        except (OSError, KeyError, TypeError, ValueError, json.JSONDecodeError) as error:
            failures += 1
            print(f"INVALID {exp_path} + {witness_path}: {error}")
    print(f"\n{len(pairs) - failures}/{len(pairs)} witnesses verified")
    return 1 if failures else 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except VerificationError as error:
        print(f"error: {error}", file=sys.stderr)
        raise SystemExit(2)
