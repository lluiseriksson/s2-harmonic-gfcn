#!/usr/bin/env python3
"""
Zero-float, zero-symmetry-trust independent exact rational verifier for
Spherical-Harmonic Geometric Fractional Chromatic Duality certificates on S^2.
"""

import itertools
import json
import os
import subprocess
import sys
from fractions import Fraction


def verify_certificate(json_path: str, bin_raw: str) -> dict:
    with open(json_path, "r", encoding="utf-8") as fh:
        cert = json.load(fh)

    name = cert["probe_name"]
    rays = [tuple(r) for r in cert["rays"]]
    n = len(rays)
    tris = [tuple(t) for t in cert["orthonormal_bases"]]

    # 1. Distinct projective rays in Z^3 \ {0}
    for i in range(n):
        assert any(x != 0 for x in rays[i]), f"Zero ray at index {i}"
        for j in range(i + 1, n):
            a, b = rays[i], rays[j]
            cx = a[1] * b[2] - a[2] * b[1]
            cy = a[2] * b[0] - a[0] * b[2]
            cz = a[0] * b[1] - a[1] * b[0]
            assert (cx, cy, cz) != (0, 0, 0), f"Collinear rays {i} and {j}"

    # 2. Exact orthonormal bases
    G_num = [[sum(rays[i][r] * rays[j][r] for r in range(3)) for j in range(n)] for i in range(n)]
    G_nrm = [G_num[i][i] for i in range(n)]
    true_tris = [
        (i, j, k)
        for i, j, k in itertools.combinations(range(n), 3)
        if G_num[i][j] == 0 and G_num[i][k] == 0 and G_num[j][k] == 0
    ]
    assert sorted(tris) == sorted(true_tris), "Orthonormal basis list mismatch"

    # 3. Expand certificate terms directly to raw subsets (no group quotient trust)
    G_perms = cert.get("group_D4_perms", [list(range(n))])
    raw_coeffs = {}
    for term in cert["terms"]:
        m = term["mask"]
        c = term["coeff"]
        for perm in G_perms:
            img = 0
            for i in range(n):
                if (m >> i) & 1:
                    img |= 1 << perm[i]
            raw_coeffs[img] = raw_coeffs.get(img, 0) + c
    raw_coeffs = {m: c for m, c in raw_coeffs.items() if c != 0}

    # 4. Exact singleton sum, pair sums by cos^2(theta), and k=3 O(3)-congruence zero-sums
    def c2_exact(i: int, j: int) -> Fraction:
        return Fraction(G_num[i][j] * G_num[i][j], G_nrm[i] * G_nrm[j])

    def tri_sig(i: int, j: int, l: int):
        c2s = tuple(sorted([c2_exact(i, j), c2_exact(i, l), c2_exact(j, l)]))
        tp = Fraction(G_num[i][j] * G_num[j][l] * G_num[l][i], G_nrm[i] * G_nrm[j] * G_nrm[l])
        return (c2s, tp)

    K_chk = 0
    W_chk = {}
    T_chk = {}
    for m, c in raw_coeffs.items():
        bits = [i for i in range(n) if (m >> i) & 1]
        k = len(bits)
        if k == 1:
            K_chk += c
        elif k == 2:
            ck = c2_exact(bits[0], bits[1])
            W_chk[ck] = W_chk.get(ck, 0) + c
        elif k == 3:
            sig = tri_sig(bits[0], bits[1], bits[2])
            T_chk[sig] = T_chk.get(sig, 0) + c
        else:
            raise AssertionError(f"Unexpected subset size k={k}")

    assert K_chk == cert["K_int"], f"K mismatch: {K_chk} vs {cert['K_int']}"
    c2_list = [Fraction(num, den) for num, den in cert["c2_list"]]
    W_int = cert["W_int"]
    for ci, ck in enumerate(c2_list):
        assert W_chk.get(ck, 0) == W_int[ci], f"W[{ck}] mismatch"
    assert set(W_chk.keys()).issubset(set(c2_list))
    for sig, s_val in T_chk.items():
        assert s_val == 0, f"Nonzero k=3 congruence class {sig}: {s_val}"

    # 5. Exhaustive raw mask maximum via C verifier
    inp_lines = [f"{n} {len(tris)}"]
    for a, b, c in tris:
        inp_lines.append(f"{a} {b} {c}")
    inp_lines.append(str(len(raw_coeffs)))
    for m, c in raw_coeffs.items():
        inp_lines.append(f"{m} {c}")
    payload = ("\n".join(inp_lines) + "\n").encode("ascii")
    out = subprocess.check_output([bin_raw], input=payload).decode("ascii").strip()
    parts = dict(tok.split("=") for tok in out.split())
    raw_adm = int(parts["RAW_ADM"])
    max_p = int(parts["MAX_P"])
    assert max_p == cert["B_int"], f"Raw max_p mismatch: {max_p} vs {cert['B_int']}"

    # 6. Exact rational even-Legendre positivity H(2k) >= 0 for all 1 <= k <= K0
    a_int = cert["a_int"]
    K0 = cert["K0_exact_tail"]
    C = len(c2_list)
    Q_prev2 = [Fraction(1) for _ in range(C)]
    Q_prev1 = [Fraction(3 * ck - 1, 2) for ck in c2_list]
    H_min = Fraction(a_int) + sum(W_int[ci] * Q_prev1[ci] for ci in range(C))
    assert H_min >= 0, f"H(2) < 0: {H_min}"
    for k in range(1, K0):
        a_den = (2 * k + 2) * (2 * k + 1) * (4 * k - 1)
        c_num = (2 * k) * (2 * k - 1) * (4 * k + 3)
        b1 = (4 * k + 1) * (4 * k + 3) * (4 * k - 1)
        b0 = (4 * k + 1) * (8 * k * k + 4 * k - 1)
        Q_cur = []
        H_k = Fraction(a_int)
        for ci, ck in enumerate(c2_list):
            qn = ((b1 * ck - b0) * Q_prev1[ci] - c_num * Q_prev2[ci]) / a_den
            Q_cur.append(qn)
            H_k += W_int[ci] * qn
        assert H_k >= 0, f"H({2 * (k + 1)}) < 0"
        if H_k < H_min:
            H_min = H_k
        Q_prev2, Q_prev1 = Q_prev1, Q_cur

    # 7. Exact rational m=2 Cauchy-Schwarz infinite-tail certificate for all k >= K0 + 1
    L1_W = sum(abs(w) for w in W_int)
    tail_sum = Fraction(0)
    for ci, ck in enumerate(c2_list):
        wc = abs(W_int[ci])
        if wc == 0:
            continue
        assert 0 <= ck < 1
        alpha = Fraction(K0 + 1, 2) * (1 - ck)
        tail_sum += wc * (2 + alpha) * (2 + alpha) / (4 * (1 + alpha) * (1 + alpha) * (1 + alpha))
    assert L1_W * tail_sum <= Fraction(a_int * a_int), "Infinite tail inequality failed"

    # 8. Exact rational quadratic bound implication
    du = Fraction(cert["certified_bound_frac"][0], cert["certified_bound_frac"][1])
    A_q = a_int + sum(W_int)
    B_q = K_chk - a_int
    assert A_q > 0 and B_q > 0
    assert A_q * du * du + B_q * du >= max_p
    assert du < Fraction(7, 11)

    return {
        "probe": name,
        "n": n,
        "bases": len(tris),
        "raw_adm": raw_adm,
        "raw_terms": len(raw_coeffs),
        "B_int": max_p,
        "K0": K0,
        "H_min_floor": H_min.numerator // H_min.denominator,
        "bound": f"{du.numerator}/{du.denominator}",
    }


def main() -> int:
    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.dirname(here)
    bin_raw = os.path.join(here, "verify_raw_masks")
    src_raw = os.path.join(here, "verify_raw_masks.c")
    if not os.path.exists(bin_raw):
        subprocess.check_call(["gcc", "-O3", src_raw, "-o", bin_raw])

    for fn in ("d425_exact_cert.json", "x15_exact_cert.json"):
        path = os.path.join(root, "certificates", fn)
        res = verify_certificate(path, bin_raw)
        print(
            f"[PASS ZERO-FLOAT] {res['probe']}: n={res['n']}, bases={res['bases']}, "
            f"raw_adm={res['raw_adm']:,}, raw_terms={res['raw_terms']}, "
            f"B={res['B_int']}, K0={res['K0']}, min_H>={res['H_min_floor']}, "
            f"bound={res['bound']} < 7/11"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
