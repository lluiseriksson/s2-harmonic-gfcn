import ast
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VERIFY = os.path.join(ROOT, "scripts", "verify_zero_float.py")
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import verify_zero_float as vzf  # noqa: E402


def test_ast_zero_float():
    with open(VERIFY, "r", encoding="utf-8") as fh:
        tree = ast.parse(fh.read(), filename=VERIFY)
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise AssertionError(f"Float literal {node.value!r} at line {node.lineno}")
        if isinstance(node, ast.Name) and node.id == "float":
            raise AssertionError(f"Identifier 'float' at line {node.lineno}")


def test_d425_world_record_certificate():
    bin_raw = os.path.join(ROOT, "scripts", "verify_raw_masks")
    if not os.path.exists(bin_raw):
        subprocess.check_call(["gcc", "-O3", os.path.join(ROOT, "scripts", "verify_raw_masks.c"), "-o", bin_raw])
    res = vzf.verify_certificate(os.path.join(ROOT, "certificates", "d425_exact_cert.json"), bin_raw)
    assert res["n"] == 25
    assert res["bases"] == 14
    assert res["raw_adm"] == 7611083
    assert res["B_int"] == 32074972
    assert res["K0"] == 1160
    assert res["bound"] == "3943/6250"


def test_x15_ablation_certificate():
    bin_raw = os.path.join(ROOT, "scripts", "verify_raw_masks")
    if not os.path.exists(bin_raw):
        subprocess.check_call(["gcc", "-O3", os.path.join(ROOT, "scripts", "verify_raw_masks.c"), "-o", bin_raw])
    res = vzf.verify_certificate(os.path.join(ROOT, "certificates", "x15_exact_cert.json"), bin_raw)
    assert res["n"] == 15
    assert res["bases"] == 6
    assert res["raw_adm"] == 15764
    assert res["B_int"] == 6345094
    assert res["K0"] == 360
    assert res["bound"] == "12691/20000"
