"""从理论级数生成 green 的 Rust 系数。详见工具说明，调用时不需要阵列或 FEM 数据。"""

import argparse
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat
from pathlib import Path

import numpy as np
from lateral import GAPS, QT, ZMAX, dense, regular
from meridian import pi
from projection import anchors, axial_tables, encode


def rows(pool, function, heights, lateral, betas):
    start = time.perf_counter()
    data = []
    apply = pool.map if pool else map
    for i, row in enumerate(apply(function, heights, repeat(lateral), repeat(betas)), 1):
        data.append(row)
        print(
            f"{function.__name__} {i}/{len(heights)}    {time.perf_counter() - start:.1f} s",
            flush=True,
        )
    return np.stack(data)


def nodes(n):
    return (1 + np.cos(pi * (np.arange(n) + 0.5) / n)) / 2


def lateral_tables(pool):
    t = nodes(28)
    d = np.sqrt(1 - (1 - nodes(32) * ZMAX) ** 4)
    w = nodes(22)
    b = w * (2 - w)
    values = rows(pool, regular, t, d, b)
    packed = encode(t, b, values)

    angle = np.arange(26) * pi / 51
    q = np.sin(angle) ** 2
    t = q * QT / (1 - (1 - QT) * q)
    w = np.cos(angle) ** 2
    b = w * (2 - w)
    k = rows(pool, dense, t, GAPS, b)
    return {"SCALE": 2 / ZMAX, "P16": packed, "QT": QT, "A": GAPS, "EDGE": anchors(t, GAPS, b, k)}


def rust_type(shape):
    name = "f64"
    for size in reversed(shape):
        name = f"[{name}; {size}]"
    return name


def literal(array, level=0):
    if array.ndim == 0:
        return repr(float(array))
    if array.ndim == 1 and len(array) <= 4:
        return "[" + ", ".join(repr(float(x)) for x in array) + "]"
    pad = "    " * level
    indent = pad + "    "
    lines = ["["]
    if array.ndim == 1:
        for i in range(0, len(array), 4):
            lines.append(indent + ", ".join(repr(float(x)) for x in array[i : i + 4]) + ",")
    else:
        for row in array:
            lines.append(indent + literal(row, level + 1) + ",")
    lines.append(pad + "]")
    return "\n".join(lines)


def export(tables, output):
    lines = [
        "// 由 tools/green/generate.py 从 Green 级数生成。推导见 docs/reference/solder-green.md。",
        "// P16 为按总次序排列的幂基，EDGE 按间隙、层高阶、反差阶存放 Chebyshev 系数。",
        "// G4 各表均按幂次升序排列，最内层为同一阶的各个分量。",
    ]
    for name, values in tables.items():
        a = np.asarray(values)
        if not np.isfinite(a).all():
            raise ArithmeticError(f"{name} 含非有限系数")
        kind = "static" if a.size > 8 else "const"
        lines.append("")
        lines.append("#[rustfmt::skip]")
        lines.append(f"pub(super) {kind} {name}: {rust_type(a.shape)} = {literal(a)};")
        print(f"{name:12} {a.shape!s:15}  {a.size:4d} doubles")
    output.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="目标 Rust 文件，计算成功后写入")
    parser.add_argument("--jobs", type=int, default=1, help="面内制表进程数，默认串行")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs 应为正数")
    start = time.perf_counter()
    if args.jobs == 1:
        tables = lateral_tables(None)
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            tables = lateral_tables(pool)
    print("G4", flush=True)
    tables.update(axial_tables())
    args.output.parent.mkdir(parents=True, exist_ok=True)
    export(tables, args.output)
    print(f"{args.output}    {time.perf_counter() - start:.1f} s")


if __name__ == "__main__":
    main()
