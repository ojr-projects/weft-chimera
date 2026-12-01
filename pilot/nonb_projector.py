"""4-Subspace & Exact Walsh-Hadamard V4 Algebraic Non-B DNA Projector for WEFT-Chimera.

Given any 4x4 log-linear interaction matrix M (e.g. WEFT v1.0.0 `lor_16` indexed in
WEFT alphabet order 0=A, 1=C, 2=G, 3=T), we first doubly-center M into the 9-df
interaction subspace V_9 = {theta in R^{4x4} : theta*1 = 0, theta^T*1 = 0}.

CRITICAL LINEAR ALGEBRA NOTE (verified at CP0):
The raw centered indicator matrices for Watson-Crick (I_WC - J/4) and Identity
(I_id - J/4) have Frobenius inner product -1 != 0, so naive squared projections
onto raw Non-B indicator sets do NOT satisfy Parseval's identity.

Instead, we decompose V_9 in the exact orthonormal Klein four-group (V_4)
Walsh-Hadamard basis {E_{uv} = (u outer v) / 4 : u, v in {r, s, k}}:
  - r = [+1, -1, +1, -1]  (Purine/Pyrimidine RY: A,G vs C,T)
  - s = [+1, -1, -1, +1]  (Weak/Strong SW:       A,T vs C,G)
  - k = [+1, +1, -1, -1]  (Amino/Keto KM:        A,C vs G,T)

This yields an EXACT Pythagorean (Parseval) decomposition to machine precision:
  ||theta||_F^2 = E_RY + E_SW + E_KM + E_sym_cross + E_antisym   (df = 1+1+1+3+3 = 9)

Alongside this exact orthogonal decomposition, we compute unit-normalized signed
template projections (and cosines in [-1, 1]) for each canonical Non-B DNA class:
  - WC       : {AT, TA, CG, GC}              (Cruciform / Hairpin)
  - id       : {AA, CC, GG, TT}              (Direct Repeat / Exact Mirror Identity)
  - RY_mirror: {AA, GG, AG, GA, CC, TT, CT, TC} (H-DNA Homopurine/Homopyrimidine)
  - Z_alt    : {GC, CG, GT, TG, AC, CA}      (Z-DNA alternating purine-pyrimidine)
  - G4_hom   : {GG, CC}                      (G-Quadruplex / C-rich tract homopairing)
"""

from __future__ import annotations

import math
from typing import Dict, Tuple

import numpy as np

# WEFT alphabet order: 0=A, 1=C, 2=G, 3=T
BASES = ("A", "C", "G", "T")
BASE_TO_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}

# Exact orthogonal vectors spanning R^4_0 (||v||^2 = 4)
_R = np.array([1.0, -1.0, 1.0, -1.0], dtype=np.float64)  # RY: Purine (+1) vs Pyrimidine (-1)
_S = np.array([1.0, -1.0, -1.0, 1.0], dtype=np.float64)  # SW: Weak A/T (+1) vs Strong C/G (-1)
_K = np.array([1.0, 1.0, -1.0, -1.0], dtype=np.float64)  # KM: Amino A/C (+1) vs Keto G/T (-1)

# Orthonormal 9-element Walsh-Hadamard basis of V_9 (||E||_F = 1)
E_RR = np.outer(_R, _R) / 4.0
E_SS = np.outer(_S, _S) / 4.0
E_KK = np.outer(_K, _K) / 4.0

E_RS_SYM = (np.outer(_R, _S) + np.outer(_S, _R)) / (4.0 * math.sqrt(2.0))
E_RK_SYM = (np.outer(_R, _K) + np.outer(_K, _R)) / (4.0 * math.sqrt(2.0))
E_SK_SYM = (np.outer(_S, _K) + np.outer(_K, _S)) / (4.0 * math.sqrt(2.0))

E_RS_ANTI = (np.outer(_R, _S) - np.outer(_S, _R)) / (4.0 * math.sqrt(2.0))
E_RK_ANTI = (np.outer(_R, _K) - np.outer(_K, _R)) / (4.0 * math.sqrt(2.0))
E_SK_ANTI = (np.outer(_S, _K) - np.outer(_K, _S)) / (4.0 * math.sqrt(2.0))

WALSH_BASIS_9 = {
    "RY": E_RR,
    "SW": E_SS,
    "KM": E_KK,
    "RS_sym": E_RS_SYM,
    "RK_sym": E_RK_SYM,
    "SK_sym": E_SK_SYM,
    "RS_anti": E_RS_ANTI,
    "RK_anti": E_RK_ANTI,
    "SK_anti": E_SK_ANTI,
}


def double_center(mat: np.ndarray) -> np.ndarray:
    """Project a 4x4 matrix onto the doubly-centered 9-df subspace V_9."""
    m = np.asarray(mat, dtype=np.float64).reshape(4, 4)
    return m - m.mean(axis=1, keepdims=True) - m.mean(axis=0, keepdims=True) + m.mean()


def _unit_template(pairs: Tuple[Tuple[int, int], ...]) -> np.ndarray:
    m = np.zeros((4, 4), dtype=np.float64)
    for a, b in pairs:
        m[a, b] = 1.0
    c = double_center(m)
    norm = float(np.linalg.norm(c))
    if norm == 0.0:
        raise ValueError("Template collapses to zero after double centering")
    return c / norm


# Unit-normalized signed Non-B templates in V_9 (||U||_F = 1)
U_WC = _unit_template(((0, 3), (3, 0), (1, 2), (2, 1)))  # AT, TA, CG, GC
U_ID = _unit_template(((0, 0), (1, 1), (2, 2), (3, 3)))  # AA, CC, GG, TT
U_RY_MIRROR = E_RR.copy()  # Exact: +1 on {AA,AG,GA,GG,CC,CT,TC,TT}, -1 on alternating R-Y
U_Z_ALT = _unit_template(((2, 1), (1, 2), (2, 3), (3, 2), (0, 1), (1, 0)))  # GC,CG,GT,TG,AC,CA
U_G4_HOM = _unit_template(((2, 2), (1, 1)))  # GG, CC homopairing (G4 / C-rich tract)


def parse_lor16(lor_str: str) -> np.ndarray:
    """Parse WEFT v1.0.0 `lor_16` string (comma- or bracket-formatted 16 floats) into 4x4 array."""
    cleaned = lor_str.strip().lstrip("[").rstrip("]")
    vals = [float(x) for x in cleaned.split(",")]
    if len(vals) != 16:
        raise ValueError(f"Expected 16 entries in lor_16, got {len(vals)}")
    return np.array(vals, dtype=np.float64).reshape(4, 4)


def project_theta(mat: np.ndarray) -> Dict[str, float]:
    """Compute exact Walsh-Hadamard orthogonal energy decomposition + signed Non-B cosines."""
    theta = double_center(mat)
    norm_sq = float(np.sum(theta * theta))
    norm = math.sqrt(norm_sq)

    c_ry = float(np.sum(theta * E_RR))
    c_sw = float(np.sum(theta * E_SS))
    c_km = float(np.sum(theta * E_KK))

    c_rs_s = float(np.sum(theta * E_RS_SYM))
    c_rk_s = float(np.sum(theta * E_RK_SYM))
    c_sk_s = float(np.sum(theta * E_SK_SYM))

    c_rs_a = float(np.sum(theta * E_RS_ANTI))
    c_rk_a = float(np.sum(theta * E_RK_ANTI))
    c_sk_a = float(np.sum(theta * E_SK_ANTI))

    e_ry = c_ry * c_ry
    e_sw = c_sw * c_sw
    e_km = c_km * c_km
    e_sym_cross = c_rs_s * c_rs_s + c_rk_s * c_rk_s + c_sk_s * c_sk_s
    e_antisym = c_rs_a * c_rs_a + c_rk_a * c_rk_a + c_sk_a * c_sk_a

    # Signed template scores (<theta, U_template>_F)
    s_wc = float(np.sum(theta * U_WC))
    s_id = float(np.sum(theta * U_ID))
    s_ry = c_ry
    s_z = float(np.sum(theta * U_Z_ALT))
    s_g4 = float(np.sum(theta * U_G4_HOM))

    inv_norm = (1.0 / norm) if norm > 1e-15 else 0.0
    return {
        "norm_sq": norm_sq,
        "norm": norm,
        # Exact Parseval orthogonal components (sum == norm_sq to < 1e-15)
        "E_RY": e_ry,
        "E_SW": e_sw,
        "E_KM": e_km,
        "E_sym_cross": e_sym_cross,
        "E_antisym": e_antisym,
        "parseval_err": abs(norm_sq - (e_ry + e_sw + e_km + e_sym_cross + e_antisym)),
        # Signed Walsh diagonal coordinates
        "c_RY": c_ry,
        "c_SW": c_sw,
        "c_KM": c_km,
        # Signed unit-template projections & cosines
        "score_WC": s_wc,
        "score_id": s_id,
        "score_RY_mirror": s_ry,
        "score_Z": s_z,
        "score_G4": s_g4,
        "cos_WC": s_wc * inv_norm,
        "cos_id": s_id * inv_norm,
        "cos_RY_mirror": s_ry * inv_norm,
        "cos_Z": s_z * inv_norm,
        "cos_G4": s_g4 * inv_norm,
    }


def classify_nonb_pair(
    proj: Dict[str, float],
    regime: str = "single",
    min_cos: float = 0.75,
    min_margin: float = 0.10,
) -> str:
    """Assign dominant Non-B DNA algebraic class from signed cosines (Steer 9 fix).

    Because raw Non-B templates are non-orthogonal (`id·RY = +0.577`, `id·G4 = +0.775`,
    `WC·RY = -0.577`, `RY·Z = -0.832`), classification competes ALL canonical positive
    AND negative (depletion) templates simultaneously and requires BOTH:
      1. `best_cos >= min_cos` (default 0.75, strictly above cross-template leakage 0.577), AND
      2. `best_cos - second_best_cos >= min_margin` (default 0.10) — except between the
         correlated pair `(U_Z_ALT, -U_RY_MIRROR)` which both represent alternating R-Y Z-DNA.

    Negative/depletion archetypes (`-U_WC`, `-U_ID`, `-U_G4`) compete explicitly and map to
    `DEPLETED_*` (never silently mislabeled as an enriched Non-B structure).
    """
    cos_wc = proj["cos_WC"]
    cos_id = proj["cos_id"]
    cos_ry = proj["cos_RY_mirror"]
    cos_z = proj["cos_Z"]
    cos_g4 = proj["cos_G4"]

    if regime == "trans-LR":
        scores = [
            ("TRANS_ID_MH", cos_id),
            ("TRANS_WC", cos_wc),
            ("TRANS_RY", cos_ry),
            ("TRANS_ALT_RY", -cos_ry),
            ("TRANS_G4_HOMOPAIR", cos_g4),
            ("DEPLETED_ID", -cos_id),
            ("DEPLETED_WC", -cos_wc),
            ("DEPLETED_G4", -cos_g4),
        ]
        scores.sort(key=lambda kv: kv[1], reverse=True)
        best_label, best_val = scores[0]
        second_val = scores[1][1]
        if best_val < min_cos or (best_val - second_val) < min_margin:
            return "TRANS_OTHER"
        return best_label

    # Single-locus / cis classification: compete all enriched + depleted archetypes
    # Combine alternating R-Y templates (`-cos_ry` and `cos_z`) into one Z_DNA_ALT_RY score
    # so they don't cancel each other's margin (`-RY · Z = +0.832`).
    z_score = max(-cos_ry, cos_z)
    scores = [
        ("WC_CRUCIFORM", cos_wc),
        ("IDENTITY", cos_id),
        ("HDNA_RY_TRACT", cos_ry),
        ("Z_DNA_ALT_RY", z_score),
        ("G4_HOMOPAIR", cos_g4),
        ("DEPLETED_WC", -cos_wc),
        ("DEPLETED_ID", -cos_id),
        ("DEPLETED_G4", -cos_g4),
    ]
    scores.sort(key=lambda kv: kv[1], reverse=True)
    best_label, best_val = scores[0]
    second_val = scores[1][1]
    if best_val < min_cos or (best_val - second_val) < min_margin:
        return "OTHER"
    return best_label


def verify_basis_orthonormality() -> float:
    """Return max absolute deviation from I_9 of the 9x9 Gram matrix of WALSH_BASIS_9."""
    mats = list(WALSH_BASIS_9.values())
    n = len(mats)
    gram = np.zeros((n, n), dtype=np.float64)
    for a in range(n):
        for b in range(n):
            gram[a, b] = float(np.sum(mats[a] * mats[b]))
    return float(np.max(np.abs(gram - np.eye(n))))
