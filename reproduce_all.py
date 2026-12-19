"""Master strictly offline R3 runner, manifest seal/checker, and 10-case adversarial test suite
for M81-Euclid-dwS1 (Euclid J095054.3+652817) bundle_p2_v3/.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

BUNDLE_DIR = pathlib.Path(__file__).resolve().parent
FORBIDDEN_IMPORTS = {"requests", "urllib", "http", "socket", "astroquery", "torch", "cupy", "httpx", "aiohttp"}
SCRIPTS = ["verify_offline.py", "make_figures.py", "generate_docs.py", "reproduce_all.py"]
MD_DOCS = ["REPORT.md", "RED_TEAM_AUDIT.md", "SKYDEX_SUBMISSION_DRAFT.md", "README.md"]


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def iter_payload_files(root: pathlib.Path) -> list[pathlib.Path]:
    files = []
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        if "__pycache__" in p.parts or p.suffix == ".pyc":
            continue
        if p.name in ("manifest.sha256", "SHA256SUMS.txt"):
            continue
        files.append(p)
    return sorted(files, key=lambda x: x.relative_to(root).as_posix())


def write_manifests(root: pathlib.Path) -> int:
    files = iter_payload_files(root)
    lines = [f"{sha256_file(p)}  {p.relative_to(root).as_posix()}" for p in files]
    txt = "\n".join(lines) + "\n"
    (root / "manifest.sha256").write_text(txt, encoding="utf-8", newline="\n")
    (root / "SHA256SUMS.txt").write_text(txt, encoding="utf-8", newline="\n")
    return len(files)


def check_manifest(root: pathlib.Path) -> None:
    m1 = root / "manifest.sha256"
    m2 = root / "SHA256SUMS.txt"
    if not m1.exists() or not m2.exists():
        raise RuntimeError("Missing manifest.sha256 or SHA256SUMS.txt")
    if m1.read_bytes() != m2.read_bytes():
        raise RuntimeError("manifest.sha256 and SHA256SUMS.txt differ!")
    expected: dict[str, str] = {}
    for ln in m1.read_text(encoding="utf-8").splitlines():
        if not ln.strip():
            continue
        digest, rel = ln.split("  ", 1)
        expected[rel] = digest
    actual_files = {p.relative_to(root).as_posix(): p for p in iter_payload_files(root)}
    if set(expected.keys()) != set(actual_files.keys()):
        extra = sorted(set(actual_files) - set(expected))
        missing = sorted(set(expected) - set(actual_files))
        raise RuntimeError(f"Manifest file set mismatch! missing={missing[:5]} extra={extra[:5]}")
    for rel, exp_h in expected.items():
        got_h = sha256_file(actual_files[rel])
        if got_h != exp_h:
            raise RuntimeError(f"SHA-256 mismatch on {rel}: expected {exp_h} got {got_h}")
    print(f"check_manifest PASSED: {len(expected)} payload files + 2 byte-identical manifests verified.", flush=True)


def check_no_dashes_decoded(obj, src_name: str) -> None:
    bad_dashes = (chr(0x2013), chr(0x2014))
    if isinstance(obj, str):
        if any(ch in obj for ch in bad_dashes):
            raise RuntimeError(f"Forbidden decoded U+2013/U+2014 in {src_name}")
    elif isinstance(obj, list):
        for x in obj:
            check_no_dashes_decoded(x, src_name)
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_no_dashes_decoded(k, src_name)
            check_no_dashes_decoded(v, src_name)


def run_hygiene_gates(root: pathlib.Path) -> None:
    for sname in SCRIPTS:
        src = (root / sname).read_text(encoding="utf-8")
        tree = ast.parse(src, filename=sname)
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    top = alias.name.split(".")[0]
                    if top in FORBIDDEN_IMPORTS:
                        raise RuntimeError(f"Forbidden import '{top}' in {sname}")
            elif isinstance(node, ast.ImportFrom) and node.module:
                top = node.module.split(".")[0]
                if top in FORBIDDEN_IMPORTS:
                    raise RuntimeError(f"Forbidden from-import '{top}' in {sname}")
            elif isinstance(node, ast.Attribute) and node.attr == "filterwarnings":
                raise RuntimeError(f"Forbidden warnings.filterwarnings in {sname}")

    def reject_const(c: str) -> None:
        raise ValueError(f"Forbidden JSON constant: {c}")

    def no_dup_pairs(pairs: list[tuple[str, object]]) -> dict:
        d: dict = {}
        for k, v in pairs:
            if k in d:
                raise ValueError(f"Duplicate JSON key: {k}")
            d[k] = v
        return d

    bad_dashes = (chr(0x2013), chr(0x2014))
    json_files = sorted(list((root / "inputs").glob("*.json")) + list((root / "outputs").glob("*.json")))
    for jp in json_files:
        raw = jp.read_text(encoding="utf-8")
        if any(ch in raw for ch in bad_dashes):
            raise RuntimeError(f"Forbidden literal U+2013/U+2014 in {jp.relative_to(root)}")
        parsed = json.loads(raw, parse_constant=reject_const, object_pairs_hook=no_dup_pairs)
        check_no_dashes_decoded(parsed, str(jp.relative_to(root)))

    for fp in [root / s for s in SCRIPTS] + [root / m for m in MD_DOCS]:
        txt = fp.read_text(encoding="utf-8")
        if any(ch in txt for ch in bad_dashes):
            raise RuntimeError(f"Forbidden U+2013/U+2014 dash found in {fp.relative_to(root)}")

    sep_pat = re.compile(r"^\|(\s*:?-{3,}:?\s*\|)+$")
    for mname in MD_DOCS:
        lns = (root / mname).read_text(encoding="utf-8").splitlines()
        i = 0
        while i < len(lns):
            st = lns[i].strip()
            if st.startswith("|") and st.endswith("|"):
                if i + 1 >= len(lns) or not sep_pat.match(lns[i + 1].strip()):
                    raise RuntimeError(f"Malformed GFM table header/delimiter at {mname}:{i+1}")
                ncols = st.count("|") - 1
                j = i + 1
                while j < len(lns) and lns[j].strip().startswith("|") and lns[j].strip().endswith("|"):
                    if lns[j].strip().count("|") - 1 != ncols:
                        raise RuntimeError(f"GFM column count mismatch at {mname}:{j+1}")
                    j += 1
                i = j
            else:
                i += 1
    print("Hygiene gates PASSED: AST (0 net/GPU/filterwarnings), strict RFC-8259 JSON, 0 raw+decoded U+2013/U+2014, strict GFM.", flush=True)


def run_counterfactual_tests(root: pathlib.Path) -> None:
    """10-case adversarial mutation suite verifying zero silent failures."""
    py = sys.executable
    env = dict(os.environ)
    env["PYTHONHASHSEED"] = "0"

    with tempfile.TemporaryDirectory(prefix="dws1_r3_adv_") as td:
        tmp = pathlib.Path(td) / "b"
        tmp.mkdir()
        (tmp / "outputs").mkdir()
        for s in SCRIPTS:
            shutil.copy2(root / s, tmp / s)
        orig_res = json.loads((root / "outputs" / "p2_verification_results.json").read_text(encoding="utf-8"))
        orig_pdat = json.loads((root / "outputs" / "plot_data.json").read_text(encoding="utf-8"))

        # Test 1: Every internal box (1..15) mutated to FAIL -> rc=2 + ALL 4 docs overwritten with FAILED_CHECK!
        for bidx in range(15):
            r_mut = json.loads(json.dumps(orig_res))
            r_mut["capa6_audit"]["boxes"][bidx]["status"] = "FAIL"
            (tmp / "outputs" / "p2_verification_results.json").write_text(json.dumps(r_mut), encoding="utf-8")
            p = subprocess.run([py, "-B", "-W", "error::RuntimeWarning", str(tmp / "generate_docs.py")], capture_output=True, text=True, env=env)
            if p.returncode != 2:
                raise RuntimeError(f"Test 1 failed on Box {bidx+1}: expected rc=2 got {p.returncode}")
            for m in MD_DOCS:
                if "FAILED_CHECK" not in (tmp / m).read_text(encoding="utf-8"):
                    raise RuntimeError(f"Test 1 failed on Box {bidx+1}: {m} missing FAILED_CHECK")

        # Test 2: Missing Box 1 -> rc=2
        r_mut2 = json.loads(json.dumps(orig_res))
        r_mut2["capa6_audit"]["boxes"] = r_mut2["capa6_audit"]["boxes"][1:]
        (tmp / "outputs" / "p2_verification_results.json").write_text(json.dumps(r_mut2), encoding="utf-8")
        p2 = subprocess.run([py, "-B", "-W", "error::RuntimeWarning", str(tmp / "generate_docs.py")], capture_output=True, text=True, env=env)
        if p2.returncode != 2:
            raise RuntimeError(f"Test 2 failed: expected rc=2 got {p2.returncode}")

        # Test 3: Invalid Box 16 token ("PASS" instead of "EXTERNAL") -> rc=2
        r_mut3 = json.loads(json.dumps(orig_res))
        r_mut3["capa6_audit"]["boxes"][15]["status"] = "PASS"
        (tmp / "outputs" / "p2_verification_results.json").write_text(json.dumps(r_mut3), encoding="utf-8")
        p3 = subprocess.run([py, "-B", "-W", "error::RuntimeWarning", str(tmp / "generate_docs.py")], capture_output=True, text=True, env=env)
        if p3.returncode != 2:
            raise RuntimeError(f"Test 3 failed: expected rc=2 got {p3.returncode}")

        # Restore clean results JSON for Tests 4-8 (make_figures.py cross-JSON parity checks!)
        (tmp / "outputs" / "p2_verification_results.json").write_text(json.dumps(orig_res), encoding="utf-8")

        # Test 4: Mutating trgb_m81_ie0 in plot_data.json must fail make_figures.py!
        pd4 = json.loads(json.dumps(orig_pdat))
        pd4["trgb_m81_ie0"] = 28.0
        (tmp / "outputs" / "plot_data.json").write_text(json.dumps(pd4), encoding="utf-8")
        p4 = subprocess.run([py, "-B", "-W", "error::RuntimeWarning", str(tmp / "make_figures.py")], capture_output=True, text=True, env=env)
        if p4.returncode == 0:
            raise RuntimeError("Test 4 failed: make_figures.py accepted mutated trgb_m81_ie0")

        # Test 5: Mutating NISP H full rotation profile angle-0 must fail make_figures.py!
        pd5 = json.loads(json.dumps(orig_pdat))
        pd5["nisp_rot_z_profiles"]["NIR_H"][0] = 0.0
        (tmp / "outputs" / "plot_data.json").write_text(json.dumps(pd5), encoding="utf-8")
        p5 = subprocess.run([py, "-B", "-W", "error::RuntimeWarning", str(tmp / "make_figures.py")], capture_output=True, text=True, env=env)
        if p5.returncode == 0:
            raise RuntimeError("Test 5 failed: make_figures.py accepted mutated NISP H full series")

        # Test 6: Mutating NISP H 50-retained (6-suspect excised) rotation series must fail make_figures.py!
        pd6 = json.loads(json.dumps(orig_pdat))
        pd6["nisp_rot_z_profiles_6suspects_excised"]["NIR_H"][0] = 0.0
        (tmp / "outputs" / "plot_data.json").write_text(json.dumps(pd6), encoding="utf-8")
        p6 = subprocess.run([py, "-B", "-W", "error::RuntimeWarning", str(tmp / "make_figures.py")], capture_output=True, text=True, env=env)
        if p6.returncode == 0:
            raise RuntimeError("Test 6 failed: make_figures.py accepted mutated NISP H 50-retained series")

        # Test 7: Mutating HSC_g union mask pixel count must fail make_figures.py!
        pd7 = json.loads(json.dumps(orig_pdat))
        pd7["hsc_g_mask_counts"]["n_masked_union_pix"] = 1
        (tmp / "outputs" / "plot_data.json").write_text(json.dumps(pd7), encoding="utf-8")
        p7 = subprocess.run([py, "-B", "-W", "error::RuntimeWarning", str(tmp / "make_figures.py")], capture_output=True, text=True, env=env)
        if p7.returncode == 0:
            raise RuntimeError("Test 7 failed: make_figures.py accepted mutated HSC_g union mask count")

        # Test 8: Mutating LVDB/external comparator radius must fail make_figures.py!
        pd8 = json.loads(json.dumps(orig_pdat))
        pd8["lvdb_comparators"][0]["rh_circ_pc"] = 999.0
        (tmp / "outputs" / "plot_data.json").write_text(json.dumps(pd8), encoding="utf-8")
        p8 = subprocess.run([py, "-B", "-W", "error::RuntimeWarning", str(tmp / "make_figures.py")], capture_output=True, text=True, env=env)
        if p8.returncode == 0:
            raise RuntimeError("Test 8 failed: make_figures.py accepted mutated LVDB comparator")

        # Test 9 & 10: Incomplete tree & mismatched manifest pair must fail --check-manifest-only!
        shutil.copy2(root / "manifest.sha256", tmp / "manifest.sha256")
        shutil.copy2(root / "SHA256SUMS.txt", tmp / "SHA256SUMS.txt")
        p9 = subprocess.run([py, "-B", str(tmp / "reproduce_all.py"), "--check-manifest-only"], capture_output=True, text=True, env=env)
        if p9.returncode == 0:
            raise RuntimeError("Test 9 failed: incomplete tree passed --check-manifest-only")
        (tmp / "manifest.sha256").write_text("tampered\n", encoding="utf-8")
        p10 = subprocess.run([py, "-B", str(tmp / "reproduce_all.py"), "--check-manifest-only"], capture_output=True, text=True, env=env)
        if p10.returncode == 0:
            raise RuntimeError("Test 10 failed: mismatched manifest pair passed --check-manifest-only")

    print("Adversarial counterfactual tests PASSED (10/10): 15-box FAIL->4-doc FAILED_CHECK, missing box, invalid Box16, TRGB/NISP-full/NISP-50/HSCg-mask/LVDB parity mutations, manifest tamper.", flush=True)


def run_step(script: str, root: pathlib.Path) -> None:
    env = dict(os.environ)
    env["PYTHONHASHSEED"] = "0"
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["NUMEXPR_NUM_THREADS"] = "1"
    p = subprocess.run([sys.executable, "-B", "-W", "error::RuntimeWarning", str(root / script)], env=env)
    if p.returncode != 0:
        sys.exit(p.returncode)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seal", action="store_true", help="Run full offline pipeline and write manifest.sha256 + SHA256SUMS.txt")
    ap.add_argument("--check-manifest", action="store_true", help="Run full offline pipeline and verify exact manifest parity")
    ap.add_argument("--check-manifest-only", action="store_true", help="Verify manifest parity without recomputing")
    ap.add_argument("--run-tests", action="store_true", help="Run hygiene gates and 10-case adversarial mutation suite")
    args = ap.parse_args()

    if args.check_manifest_only:
        check_manifest(BUNDLE_DIR)
        return
    if args.run_tests:
        run_hygiene_gates(BUNDLE_DIR)
        run_counterfactual_tests(BUNDLE_DIR)
        return

    run_step("verify_offline.py", BUNDLE_DIR)
    run_step("make_figures.py", BUNDLE_DIR)
    run_step("generate_docs.py", BUNDLE_DIR)
    run_hygiene_gates(BUNDLE_DIR)

    if args.seal:
        n_f = write_manifests(BUNDLE_DIR)
        print(f"Manifests sealed: {n_f} payload files written to manifest.sha256 and SHA256SUMS.txt.", flush=True)
    if args.check_manifest:
        check_manifest(BUNDLE_DIR)


if __name__ == "__main__":
    main()
