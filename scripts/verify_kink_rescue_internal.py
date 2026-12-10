# -*- coding: utf-8 -*-
"""用平台官方 layer2_pilot.internal_run 做 LJ052/LJ053 验收。

只读平台（D:\\交互界面）：把 vendor/pvsim 复制到内核仓库
csrc/build-rescue/vendor_sync_test，应用 scripts/vendor_kink_rescue.patch，
再用运行时注入的 Simulator.run(rescue=...) 调 internal_run。
平台目录与 vendor DLL 均不修改；nk 缓存写在内核仓库 build 目录。

复跑：
    python scripts/verify_kink_rescue_internal.py --rescue 0
    python scripts/verify_kink_rescue_internal.py --rescue 1
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True  # 只读平台依赖，不写平台 __pycache__
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PLAT = Path(os.environ.get("PVSIM_PLATFORM", r"D:\交互界面"))
DECK_ROOT = Path(os.environ.get(
    "PVSIM_LJ_DECKS",
    r"D:\交互界面_data\atlas_corpus\teacher\lijiaxi_extra2"))
DLL = ROOT / "csrc" / "build-rescue" / "libpvk.dll"
PATCH = ROOT / "scripts" / "vendor_kink_rescue.patch"
TEST_ROOT = ROOT / "csrc" / "build-rescue" / "vendor_sync_test"
DECKS = {"LJ052": "LJ052_ZnO_VBi1e19", "LJ053": "LJ053_layer_VBi1e17"}


def _prepare_vendor():
    """复制平台 vendor 到内核仓库并应用补丁（git apply）。"""
    if TEST_ROOT.exists():
        def _onerror(func, path, _exc):
            os.chmod(path, 0o777)
            func(path)
        shutil.rmtree(TEST_ROOT, onerror=_onerror)
    dst = TEST_ROOT / "vendor" / "pvsim"
    shutil.copytree(PLAT / "vendor" / "pvsim", dst)
    subprocess.run(["git", "init", "-q"], cwd=TEST_ROOT, check=True)
    subprocess.run(["git", "add", "-A"], cwd=TEST_ROOT, check=True)
    subprocess.run(["git", "-c", "user.email=a@b", "-c", "user.name=t",
                    "commit", "-qm", "base"], cwd=TEST_ROOT, check=True)
    subprocess.run(["git", "apply", str(PATCH)], cwd=TEST_ROOT, check=True)
    return TEST_ROOT / "vendor"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--rescue", type=int, choices=(0, 1), default=1)
    ap.add_argument("--deck", choices=sorted(DECKS), default=None)
    args = ap.parse_args()
    if not DLL.is_file():
        print("DLL 不存在：%s" % DLL)
        return 2

    vendor = _prepare_vendor()
    os.environ["PVK_LIB"] = str(DLL)
    sys.path.insert(0, str(vendor))
    from pvsim.solver import Simulator

    _orig_run = Simulator.run
    def run_with_rescue(self, spec, **kw):
        kw.setdefault("rescue", bool(args.rescue))
        return _orig_run(self, spec, **kw)
    Simulator.run = run_with_rescue

    sys.path.insert(0, str(PLAT / "scripts"))
    sys.path.insert(0, str(PLAT))
    import layer2_pilot as L
    from perovskite.solvers import device as devmod

    L.NK_CACHE = ROOT / "csrc" / "build-rescue" / "nk_cache_internal"

    def _ensure_kernel():
        sys.path.insert(0, str(vendor))
        os.environ.setdefault("PVK_LIB", str(DLL))
    devmod._ensure_kernel = _ensure_kernel

    from perovskite.data.silvaco_deck import parse_deck_text
    ids = [args.deck] if args.deck else sorted(DECKS)
    ok_all = True
    for key in ids:
        d = DECK_ROOT / DECKS[key]
        rep = parse_deck_text((d / "deck.in").read_text(
            encoding="utf-8", errors="ignore"), str(d))
        res, note, n_ok, n_all = L.internal_run(
            rep, d, DECKS[key], v_stop=1.5, nodes=201, continuation=None)
        if res is None:
            print("%s ERR %s" % (key, note))
            ok_all = False
            continue
        V = np.asarray(res["V"]); J = np.asarray(res["J"])
        C = np.asarray(res["converged"], bool)
        voc = res["Voc"]
        voc05 = voc + 0.05
        power = V <= voc05
        rate = float(C[power].mean()) if power.any() else 0.0
        print("%s rescue=%d  conv=%d/%d  Voc=%.6f  Jsc=%.4f  "
              "power_ok=%.3f  J(1.12/1.14/1.16/1.18)="
              "%.6f/%.6f/%.6f/%.6f"
              % (key, args.rescue, int(C.sum()), C.size, voc, res["Jsc"],
                 rate, J[56], J[57], J[58], J[59]))
        if args.rescue:
            ok = int(C.sum()) >= 75 and 1.13 <= voc <= 1.17 and rate >= 0.95
            ok_all = ok_all and ok
            print("  -> %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
