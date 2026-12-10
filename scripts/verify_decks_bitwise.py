# -*- coding: utf-8 -*-
"""默认路径逐位不变检查：两个 libpvk 构建在 decks/ 固定卡片上逐点比较。

基线 DLL 用父提交构建（救援改动之前），新 DLL 用当前工作树构建；
两边都不打开 rescue（默认关闭）。比较 V/J、收敛标志、全部输出场、
残差与迭代次数，并打印 J 的 SHA256 片段。

复跑：
    git worktree add %TEMP%\\pvsim-base HEAD~1
    cmake -S %TEMP%\\pvsim-base\\csrc -B %TEMP%\\pvsim-base\\csrc\\build-base ...
    cmake --build %TEMP%\\pvsim-base\\csrc\\build-base -j4
    python scripts/verify_decks_bitwise.py ^
        --base-dll %TEMP%\\pvsim-base\\csrc\\build-base\\libpvk.dll ^
        --new-dll csrc\\build-rescue\\libpvk.dll

依赖平台的 vendor/pvsim 作为 ctypes/AST 驱动（只读），与验收脚本一致。
"""
from __future__ import annotations

import argparse
import hashlib
import sys

sys.dont_write_bytecode = True  # 只读平台依赖，不写平台 __pycache__
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PLAT = Path(r"D:\交互界面")
DECKS = [
    ROOT / "decks" / "device_example.tst",
    ROOT / "decks" / "atlas_style_example.tst",
    ROOT / "decks" / "cs2agbibr6_800nm_ref.tst",
]


def _sha(a) -> str:
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()[:16]


def _run(dll: Path, deck: Path):
    sys.path.insert(0, str(PLAT))
    sys.path.insert(0, str(PLAT / "vendor"))
    from perovskite.solvers import atlas_compat
    from pvsim.kernel.abi import PvkLib
    from pvsim.script import DeckCompiler
    from pvsim.solver import Simulator

    spec = DeckCompiler(
        material_db=atlas_compat.material_db()).compile_text(
            deck.read_text(encoding="utf-8"))
    return Simulator(lib=PvkLib(path=str(dll))).run(spec, run_id="bitwise")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base-dll", required=True)
    ap.add_argument("--new-dll", required=True)
    args = ap.parse_args()
    base, new = Path(args.base_dll), Path(args.new_dll)
    ok_all = True
    for deck in DECKS:
        ra, rb = _run(base, deck), _run(new, deck)
        checks = {
            "V": np.array_equal(ra.V, rb.V),
            "J": np.array_equal(ra.J, rb.J),
            "conv": [p.converged for p in ra.points]
                    == [p.converged for p in rb.points],
            "fields": all(np.array_equal(ra.fields[n], rb.fields[n])
                          for n in ra.fields.names),
            "resid": [p.residual for p in ra.points]
                     == [p.residual for p in rb.points],
            "iters": [p.iterations for p in ra.points]
                     == [p.iterations for p in rb.points],
        }
        ok = all(checks.values())
        ok_all = ok_all and ok
        print("%s: pts=%d conv=%d  %s  Jsha=%s/%s  %s"
              % (deck.name, len(ra.points),
                 sum(p.converged for p in ra.points),
                 " ".join("%s=%s" % (k, v) for k, v in checks.items()),
                 _sha(np.asarray(ra.J)), _sha(np.asarray(rb.J)),
                 "OK" if ok else "DIFF"))
    print("ALL_BITWISE_EQUAL", ok_all)
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
