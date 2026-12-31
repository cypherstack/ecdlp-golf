#!/usr/bin/env python3
"""theta_sign_recovery -- rigorous sign evaluation of rank-s lattice Gaussian sums.

    Z_tau(A, C, alpha) = sum_{x in alpha + 2*Z^s}
                         exp(-pi * tau * x^T A x) * exp(2*pi*i * x^T C x)

This is the quantity whose sign (sign of Re Z_tau) is the subject of the open
"sign recovery" conjecture studied in cypherstack/ecdlp-golf. The tool evaluates
Z_tau to full working precision -- the WHOLE lattice sum, never a truncation or
a bound -- so that sign(Re Z) can be decided, or honestly reported as a
numerical zero when |Re Z| sits at the precision noise floor.

Why rigorous theta (and not tail bounds)?
    A tail bound is an upper estimate: when the bound exceeds |Re Z| (the
    typical hard regime: small tau / small eigenvalues of A, heavy phase
    cancellation) it certifies nothing. Riemann-theta duplication evaluation
    (python-flint `acb_theta`, wrapping flint's `acb_theta_all`, an
    Elkies-Kieffer-style duplication-normalized evaluator) returns the exact
    value of the 1D / genus-s theta series to the requested bit precision,
    with no truncation error. That turns "bound too big to certify" into a
    direct sign decision.

Two evaluation routes (auto-selected by `z_tau`):

  method='diag_1d' -- A diagonal AND C rational (C = Cnum/D with integer
      matrix Cnum and small denominator D). The damping exp(-pi tau x^T A x)
      separates exactly per dimension, and the phase exp(2 pi i x^T Cnum x / D)
      depends only on x mod D, hence is constant on residue classes. Combining
      with the parity constraint x_i = 2 n_i + alpha_i:
        D odd : class label v in [0, 2D), v = alpha_i (mod 2), lattice v + 2D k
        D even: class label v in [0,  D), v = alpha_i (mod 2), lattice v + D k
      Per dimension each class sum is a full 1D theta:
        G_i(v) = sum_k exp(-pi c_i (v + M k)^2)
               = exp(-c_i v^2) * theta_00(i*a_i*v/M, i*a_i),
        a_i = tau*lambda_i*M^2,  c_i = pi*tau*lambda_i,  M = 2D (D odd) / D (D even)
      and
        Z = sum_classes exp(2 pi i q / D) * prod_i G_i(v_i),
        q = (sum_{a,b} Cnum[a,b] v_a v_b) mod D.
      Every G_i is an exact 1D lattice sum (acb_theta); the class sum is finite.

  method='multidim' -- general A (non-diagonal allowed) and any real C.
      Substituting x = alpha + 2n (n in Z^s) and completing the square gives
      the genus-s Riemann theta representation
        Z = exp(-pi tau a^T A a) * exp(2 pi i a^T C a) * theta(z, Omega)
        Omega = 8 C + 4 i tau A          (Im Omega = 4 tau A must be pos. def.)
        z     = 4 C alpha + 2 i tau A alpha
      No rationality of C and no diagonality of A is required: the phase lives
      in the complex period matrix Omega.

      PHASE CONVENTION (important): C is the matrix exactly as you pass it; if
      your sum carries phase exp(2 pi i x^T Cnum x / D), pass C = Cnum/D -- the
      1/D is ALREADY inside C. Do not divide by D a second time (an earlier
      research draft of this code had exactly that off-by-one-D bug; it was
      caught by canaries against independent high-precision enumeration).

Install:
    pip install python-flint==0.9.0
    (tested with python-flint 0.9.0 / flint acb_theta; stdlib only otherwise --
    numpy is optional, list-of-lists input works everywhere.)

Cost / convergence notes:
  * The multidim route evaluates a genus-s theta; the duplication depth grows
    with the genus, so cost rises steeply with s (genus 2-3: milliseconds;
    genus 4-5: tens of ms at 320 bit; beyond that, expect seconds+).
  * Convergence slows when the smallest eigenvalue of Im(Omega) = 4*tau*A is
    small -- i.e. small tau and/or small eigenvalues of A. In that regime the
    theta series needs many duplication levels to reach the working precision.
  * The diag_1d route has (D or D/2)^s residue classes; cheap for small D,
    exponential in s*D. If the class count is impractical the tool falls back
    to the multidim route with a warning.

Sign criterion (honest by construction):
    sign = +/-1 only if |Re Z| exceeds a precision-derived threshold
    (10^(-prec_bits/4)) AND a dual-precision agreement check passes
    (value recomputed at prec_bits and prec_bits/2 agree to 1e-40 relative;
    reported as 'converged'). Otherwise sign = 0: a numerical zero is a real
    result (e.g. symmetrically cancelling cells), not a failure -- the tool
    never forces a sign.

Usage (library):
    from fractions import Fraction
    from theta_sign_recovery import z_tau

    A = [[1, 0], [0, 1]]                      # diagonal
    C = [[Fraction(1, 7), 0], [0, Fraction(-2, 7)]]   # rational, D = 7
    print(z_tau(A, C, 0.5, [0, 1]))
    # {'sign': -1, 'ReZ': ..., 'absReZ': ..., 'absZ': ...,
    #  'prec_bits': 320, 'method': 'diag_1d', 'converged': True}

    # non-diagonal A, arbitrary real C -> multidim route:
    A = [[1.2, 0.3], [0.3, 0.9]]
    C = [[0.125, 0.0625], [0.0625, 0.25]]     # == Cnum/16, phase 1/D inside C
    print(z_tau(A, C, 0.065, [0, 1]))
    # {..., 'method': 'multidim', 'sign': -1, 'ReZ': -0.10164921105415708, ...}

Usage (CLI):
    python3 theta_sign_recovery.py --example
    python3 theta_sign_recovery.py --selftest
    python3 theta_sign_recovery.py \
        --A '[[1.2,0.3],[0.3,0.9]]' \
        --C '[[0.125,0.0625],[0.0625,0.25]]' \
        --tau 0.065 --alpha 01

Input notes:
  * A, C: list-of-lists or numpy arrays; entries may be int, float, str,
    Decimal, or Fraction. Floats are interpreted as their exact decimal value
    (0.125 -> 1/8); for exact rationals prefer Fraction or "p/q" strings.
    Only the symmetric part of A and C contributes to the sum; matrices are
    symmetrized internally (a no-op for symmetric input).
  * tau > 0; alpha is a vector of 0/1 integers.
  * Deterministic: no runtime randomness anywhere.
"""
from __future__ import annotations

import argparse
import itertools
import json
import numbers
import sys
from decimal import Decimal, localcontext
from fractions import Fraction
from math import gcd

try:
    import flint
    from flint import acb, acb_mat, ctx
    from flint.types.acb_theta import acb_theta
except ImportError:  # pragma: no cover
    sys.stderr.write(
        "theta_sign_recovery requires python-flint (provides acb_theta):\n"
        "    pip install python-flint==0.9.0\n")
    raise

__version__ = "1.0.0"

# 100 decimal digits of pi (fixed, deterministic)
PI_DEC = Decimal(
    "3.14159265358979323846264338327950288419716939937510"
    "58209749445923078164062862089986280348253421170679")
DEC_PREC = 120          # Decimal working digits for setup arithmetic (~399 bits)
MAX_DEN = 10 ** 6       # max denominator for the rational (diag_1d) route
MAX_CLASSES = 10 ** 6   # cap on residue classes before falling back to multidim
CONVERGED_REL = 1e-40   # dual-precision agreement gate for 'converged'


# ---------------------------------------------------------------- small helpers
def _ds(d: Decimal) -> str:
    """Decimal -> plain (non-scientific) string for exact acb parsing."""
    s = str(d)
    if "E" in s or "e" in s:
        s = format(d, "f")
    return s


def _dec(x) -> Decimal:
    """Exact Decimal from int / float / str / Decimal / Fraction."""
    if hasattr(x, "item") and not isinstance(x, (str, Decimal, Fraction)):
        x = x.item()                    # numpy scalar -> python scalar
    if isinstance(x, Decimal):
        return x
    if isinstance(x, numbers.Integral):
        return Decimal(x)
    if isinstance(x, float):
        return Decimal(str(x))          # exact decimal value of the float
    if isinstance(x, str):
        return Decimal(x)
    if isinstance(x, Fraction):
        with localcontext() as c:
            c.prec = DEC_PREC
            return Decimal(x.numerator) / Decimal(x.denominator)
    raise TypeError(f"cannot convert {type(x).__name__} to Decimal")


def _frac(x) -> Fraction:
    """Exact Fraction from int / float / str / Decimal / Fraction."""
    if hasattr(x, "item") and not isinstance(x, (str, Decimal, Fraction)):
        x = x.item()
    if isinstance(x, Fraction):
        return x
    if isinstance(x, numbers.Integral):
        return Fraction(x)
    if isinstance(x, float):
        return Fraction(str(x))         # exact decimal interpretation
    return Fraction(_dec(x))


def _dec_exp(x: Decimal) -> Decimal:
    """Real exp at DEC_PREC+6 digits."""
    with localcontext() as c:
        c.prec = DEC_PREC + 6
        return +x.exp()


def _exp_2pi_i(e: Decimal) -> acb:
    """exp(2*pi*i*e) as an acb at the current ctx.prec (flint exp_pi_i)."""
    return acb(_ds(2 * e)).exp_pi_i()


def _theta00(z: acb, tau: acb) -> acb:
    """theta_{0,0}(z, tau) = sum_n exp(pi*i*tau*n^2 + 2*pi*i*n*z), genus 1.

    python-flint acb_theta returns the four characteristics in column order
    (0,0), (0,1/2), (1/2,0), (1/2,1/2); column 0 is theta_{0,0}.
    """
    out = acb_theta(acb_mat([[z]]), acb_mat([[tau]]))
    return out[0, 0]


def _as_matrix(M, name: str):
    """-> list-of-lists of exact Fractions (symmetrized)."""
    rows = M.tolist() if hasattr(M, "tolist") else M
    rows = [list(r) for r in rows]
    s = len(rows)
    if any(len(r) != s for r in rows):
        raise ValueError(f"{name} must be square")
    fr = [[_frac(v) for v in row] for row in rows]
    # only the symmetric part of a quadratic-form matrix contributes;
    # symmetrizing is a mathematical no-op and keeps Omega symmetric.
    sym = [[(fr[i][j] + fr[j][i]) / 2 for j in range(s)] for i in range(s)]
    return sym, s


def _is_diagonal(M) -> bool:
    s = len(M)
    return all(M[i][j] == 0 for i in range(s) for j in range(s) if i != j)


def _rational_form(C, max_den: int = MAX_DEN):
    """If C = Cnum/D exactly with integer matrix Cnum and D <= max_den,
    return (Cnum, D); else None. Exact only -- no limit_denominator games:
    pathological float entries (e.g. 1/3 as 0.3333333333333333) simply fail
    and route to the multidim method, which needs no rationality."""
    s = len(C)
    dens = [C[i][j].denominator for i in range(s) for j in range(s)]
    D = 1
    for d in dens:
        D = D * d // gcd(D, d)
    if D > max_den:
        return None
    Cnum = [[int(C[i][j] * D) for j in range(s)] for i in range(s)]
    for i in range(s):
        for j in range(s):
            if Fraction(Cnum[i][j], D) != C[i][j]:   # exact check
                return None
    return Cnum, D


# ---------------------------------------------------------------- route 1: diag_1d
def _z_diag(lams, Cnum, D, alpha, tau, prec_bits):
    """Residue-class decomposition (diagonal A, rational C). Full sums only.

    lams: per-dimension A diagonal (list of Decimal > 0); alpha: 0/1 ints.
    """
    s = len(lams)
    M = 2 * D if D % 2 == 1 else D
    ctx.prec = prec_bits          # inputs must be built at working precision
    per_dim = []
    for i in range(s):
        a_i = tau * lams[i] * (M * M)          # S-mapping parameter
        c_i = PI_DEC * tau * lams[i]           # damping coefficient pi*tau*lambda
        Gs = []
        for v in range(M):
            if v % 2 != alpha[i]:
                continue
            # G(v) = sum_k exp(-c_i (v + M k)^2)
            #      = exp(-c_i v^2) * theta_00(i*a_i*v/M, i*a_i)
            z = acb(_ds(a_i * v / M)) * 1j
            pref = acb(_ds(_dec_exp(-c_i * v * v)))
            Gs.append((v, pref * _theta00(z, acb(_ds(a_i)) * 1j)))
        if not Gs:
            raise ValueError("empty residue class -- check alpha/parity")
        per_dim.append(Gs)
    n_classes = 1
    for lst in per_dim:
        n_classes *= len(lst)
    if n_classes > MAX_CLASSES:
        raise ValueError(
            f"diag_1d would need {n_classes} residue classes (> {MAX_CLASSES})")
    Z = acb(0)
    DD = Decimal(D)
    for combo in itertools.product(*per_dim):
        vs = [v for v, _ in combo]
        q = 0
        for a in range(s):
            if vs[a] == 0:
                continue
            for b in range(s):
                if Cnum[a][b]:
                    q += Cnum[a][b] * vs[a] * vs[b]
        q %= D
        term = _exp_2pi_i(Decimal(q) / DD)
        for _, g in combo:
            term = term * g
        Z = Z + term
    return Z


# ---------------------------------------------------------------- route 2: multidim
def _z_multidim(A, C, alpha, tau, prec_bits):
    """Genus-s multidim theta (any A with 4*tau*A pos. def. imag part, any C).

    A, C: Fraction matrices (symmetric); tau: Fraction; alpha: 0/1 ints.
        Z = exp(-pi tau a^T A a) * exp(2 pi i a^T C a) * theta(z, Omega)
        Omega = 8 C + 4 i tau A,  z = 4 C alpha + 2 i tau A alpha
    """
    s = len(A)
    ctx.prec = prec_bits          # inputs must be built at working precision
    with localcontext() as c:
        c.prec = DEC_PREC
        Ad = [[_dec(A[i][j]) for j in range(s)] for i in range(s)]
        Cd = [[_dec(C[i][j]) for j in range(s)] for i in range(s)]
        taud = _dec(tau)
        Aal = [sum(Ad[i][j] * alpha[j] for j in range(s)) for i in range(s)]
        Cal = [sum(Cd[i][j] * alpha[j] for j in range(s)) for i in range(s)]
        aAa = sum(alpha[i] * Aal[i] for i in range(s))
        aCa = sum(alpha[i] * Cal[i] for i in range(s))
        om = [[acb(_ds(8 * Cd[i][j])) + acb(_ds(4 * taud * Ad[i][j])) * 1j
               for j in range(s)] for i in range(s)]
        z = [acb(_ds(4 * Cal[i])) + acb(_ds(2 * taud * Aal[i])) * 1j
             for i in range(s)]
        damp = acb(_ds(_dec_exp(-PI_DEC * taud * aAa)))
        phase = _exp_2pi_i(aCa)
        theta_val = acb_theta(acb_mat([[z[i]] for i in range(s)]),
                              acb_mat(om))[0, 0]
    return damp * phase * theta_val


# ---------------------------------------------------------------- public API
def z_tau(A, C, tau, alpha, prec_bits: int = 320) -> dict:
    """Evaluate Z_tau = sum_{x in alpha+2Z^s} exp(-pi*tau*x^T A x) exp(2*pi*i*x^T C x)
    by theta duplication (python-flint acb_theta); full sum, no truncation.

    Returns dict:
        {'sign': int(-1/0/+1), 'ReZ': float, 'absReZ': float, 'absZ': float,
         'prec_bits': int, 'method': 'diag_1d'|'multidim', 'converged': bool}

    sign is +/-1 only when |ReZ| > 10^(-prec_bits/4) AND the dual-precision
    agreement check passes ('converged'); otherwise 0 (numerical zero).
    """
    if prec_bits < 64:
        raise ValueError("prec_bits must be >= 64")
    # all Decimal setup arithmetic runs at DEC_PREC digits (~399 bits) so the
    # acb inputs carry full precision for the requested working precision.
    with localcontext() as _ctx:
        _ctx.prec = DEC_PREC
        tau_f = _frac(tau)
        if tau_f <= 0:
            raise ValueError("tau must be > 0")
        Af, s = _as_matrix(A, "A")
        Cf, s2 = _as_matrix(C, "C")
        if s2 != s:
            raise ValueError("A and C must have the same dimension")
        if hasattr(alpha, "tolist"):
            alpha = alpha.tolist()
        alpha = [int(v) for v in alpha]
        if len(alpha) != s or any(v not in (0, 1) for v in alpha):
            raise ValueError("alpha must be a length-s vector of 0/1")
        if any(Af[i][i] <= 0 for i in range(s)):
            raise ValueError("A must be positive definite (check diagonal entries)")

        method = None
        diag_args = None
        if _is_diagonal(Af):
            rat = _rational_form(Cf)
            if rat is not None:
                Cnum, D = rat
                lams = [Af[i][i] for i in range(s)]
                n_cls = (D if D % 2 == 1 else D // 2) ** s
                if n_cls <= MAX_CLASSES:
                    method = "diag_1d"
                    diag_args = (lams, Cnum, D, alpha, tau_f)
                else:
                    sys.stderr.write(
                        f"warning: diag_1d needs {n_cls} classes; using multidim\n")
        if method is None:
            method = "multidim"

        def _eval(prec: int):
            if method == "diag_1d":
                lams, Cnum, D, al, tf = diag_args
                lams_d = [_dec(l) for l in lams]
                return _z_diag(lams_d, Cnum, D, al, _dec(tf), prec)
            return _z_multidim(Af, Cf, alpha, tau_f, prec)

        old_prec = ctx.prec
        try:
            Z_hi = _eval(prec_bits)
            Z_lo = _eval(max(64, prec_bits // 2))
            diff = float(abs(Z_hi - Z_lo))
            absZ = abs(Z_hi)
            converged = bool(diff <= CONVERGED_REL * max(1.0, float(absZ)))
        finally:
            ctx.prec = old_prec

    zc = complex(Z_hi)
    thresh = 10.0 ** (-(prec_bits // 4))
    sign = 0
    if converged and abs(zc.real) > thresh:
        sign = 1 if zc.real > 0 else -1
    return {
        "sign": sign,
        "ReZ": zc.real,
        "absReZ": abs(zc.real),
        "absZ": float(absZ),
        "prec_bits": prec_bits,
        "method": method,
        "converged": converged,
    }


# ---------------------------------------------------------------- selftest
# Expectations from validated canaries of the upstream research pipeline
# (p205/p207/p208 lineage):
#  - diag cells: Decimal-80 ellipsoid-enumeration references (independent of
#    any theta code), cross-checked there against the theta pipeline to ~1e-32.
#  - multidim cells: genus-2/3 canaries verified there against Decimal-80
#    enumeration with rel diff 0.0 at printed precision; values regenerated
#    at 320 bit and consistent with the recorded 10-digit table values.
# NOTE the canonical phase convention: C below already contains the 1/D
# (e.g. [[0.125, 0.0625], [0.0625, 0.25]] is Cnum/16). No extra 1/D anywhere.
_SELFTEST_CELLS = [
    dict(
        name="p208-sc01 (diag, D=7)",
        method="diag_1d",
        A=[[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 0.005]],
        C=[[Fraction(1, 7), 0, 0, 0], [0, Fraction(-2, 7), 0, 0],
           [0, 0, Fraction(3, 7), 0], [0, 0, 0, Fraction(-1, 7)]],
        alpha=(0, 0, 0, 0), tau=0.5,
        expect_sign=-1,
        expect_rez=Decimal(
            "-0.0361589645097472836836249739148627145605531984872"
            "12783718452999338346159803622241"),
    ),
    dict(
        name="p208-sc06 (diag, offdiag C, D=16)",
        method="diag_1d",
        A=[[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 0.005]],
        C=[[0.5, 0.25, 0, 0.125], [0.25, 0.25, 0.125, 0],
           [0, 0.125, 0.5, 0.25], [0.125, 0, 0.25, 0.5]],
        alpha=(0, 0, 0, 1), tau=0.5,
        expect_sign=-1,
        expect_rez=Decimal(
            "-10.03720884067844742059292235114785850619062141175"
            "0128364893906001560441969638494"),
    ),
    dict(
        name="nd_canary_s2_A2_0 (genus 2)",
        method="multidim",
        A=[[1.2, 0.3], [0.3, 0.9]],
        C=[[0.125, 0.0625], [0.0625, 0.25]],
        alpha=(0, 1), tau=0.065,
        expect_sign=-1,
        expect_rez=Decimal(
            "-0.10164921105415707843094845417481514548267960094803"
            "15914623941215164141958497115138573015216"),
    ),
    dict(
        name="nd_canary_s2_A2_2 (genus 2)",
        method="multidim",
        A=[[1.0, 0.4], [0.4, 0.8]],
        C=[[0.125, 0.0625], [0.0625, 0.25]],
        alpha=(1, 0), tau=0.2,
        expect_sign=+1,
        expect_rez=Decimal(
            "0.98253097634821253898734362549899724035750428380373"
            "7285529647482761187325724126550107815225366"),
    ),
    dict(
        name="nd_s3_A3_0_C3_0 (genus 3)",
        method="multidim",
        A=[[2, 1, 0], [1, 3, 1], [0, 1, 2]],
        C=[[0.25, 0.125, 0], [0.125, 0.5, 0.0625], [0, 0.0625, 0.125]],
        alpha=(0, 1, 0), tau=0.1,
        expect_sign=-1,
        expect_rez=Decimal(
            "-0.53875453620053319150868874799647711523918862197803"
            "1667717641194990161265689253540517301163832"),
    ),
]


def _selftest(rel_crit: float = 1e-12) -> int:
    print(f"theta_sign_recovery selftest (flint {flint.__version__}, "
          f"rel_crit={rel_crit:g})")
    print(f"{'cell':<36} {'method':<9} {'sign':>4} {'conv':>5}  rel_diff")
    failures = []
    for cell in _SELFTEST_CELLS:
        res = z_tau(cell["A"], cell["C"], cell["tau"], cell["alpha"])
        got = res["ReZ"]
        exp = float(cell["expect_rez"])
        rel = abs(got - exp) / abs(exp)
        ok = (rel < rel_crit and res["sign"] == cell["expect_sign"]
              and res["method"] == cell["method"] and res["converged"])
        print(f"{cell['name']:<36} {res['method']:<9} {res['sign']:>+d} "
              f"{str(res['converged']):>5}  {rel:.3e}{'  OK' if ok else '  FAIL'}")
        if not ok:
            failures.append((cell["name"], rel, res))
    if failures:
        print(f"\nSELFTEST FAILED: {len(failures)}/{len(_SELFTEST_CELLS)} cells")
        for name, rel, res in failures:
            print(f"  {name}: rel={rel:.3e} result={res}")
        return 1
    print(f"\nALL {len(_SELFTEST_CELLS)} SELFTEST CELLS PASSED "
          f"(diag_1d x2, multidim x3)")
    return 0


# ---------------------------------------------------------------- example & CLI
def _example() -> int:
    """Small rank-s lattice Gaussian sums (one per route)."""
    print("example 1: diagonal A, rational C -> diag_1d")
    r1 = z_tau([[1, 0], [0, 0.05]],
               [[Fraction(1, 8), 0], [0, Fraction(1, 16)]], 0.3, [1, 0])
    print("  ", json.dumps({k: (str(v) if isinstance(v, Decimal) else v)
                            for k, v in r1.items()}))
    print("example 2: non-diagonal A -> multidim (genus-2 theta)")
    r2 = z_tau([[1.2, 0.3], [0.3, 0.9]],
               [[0.125, 0.0625], [0.0625, 0.25]], 0.065, [0, 1])
    print("  ", json.dumps(r2))
    return 0


def _parse_matrix(text: str):
    data = json.loads(text)
    def conv(v):
        if isinstance(v, str):
            return Fraction(v)          # "1/8" or "0.125" -> exact
        return v
    if isinstance(data, list) and data and isinstance(data[0], list):
        return [[conv(v) for v in row] for row in data]
    raise ValueError("expected a list of lists (JSON)")


def _parse_alpha(text: str, s: int):
    t = text.strip()
    if t.startswith("["):
        vals = [int(v) for v in json.loads(t)]
    elif "," in t:
        vals = [int(v) for v in t.split(",")]
    elif t and all(ch in "01" for ch in t):
        vals = [int(ch) for ch in t]
    else:
        raise ValueError(f"cannot parse alpha: {text!r}")
    if len(vals) != s:
        raise ValueError(f"alpha has {len(vals)} entries, expected {s}")
    return vals


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description="Rigorous sign evaluation of rank-s lattice Gaussian "
                    "sums via theta duplication (python-flint acb_theta).")
    ap.add_argument("--A", help="JSON matrix, e.g. '[[1,0],[0,1]]'")
    ap.add_argument("--C", help="JSON matrix (entries may be 'p/q' strings)")
    ap.add_argument("--tau", type=float, help="tau > 0")
    ap.add_argument("--alpha", help="0/1 vector: '01', '0,1' or '[0,1]'")
    ap.add_argument("--prec", type=int, default=320, help="working bits (>=64)")
    ap.add_argument("--selftest", action="store_true",
                    help="run built-in canary cells and exit")
    ap.add_argument("--example", action="store_true",
                    help="run small usage examples and exit")
    args = ap.parse_args(argv)

    if args.selftest:
        return _selftest()
    if args.example:
        return _example()
    if not (args.A and args.C and args.tau is not None and args.alpha):
        ap.error("--A, --C, --tau and --alpha are required "
                 "(or use --selftest / --example)")
    A = _parse_matrix(args.A)
    C = _parse_matrix(args.C)
    s = len(A)
    alpha = _parse_alpha(args.alpha, s)
    res = z_tau(A, C, args.tau, alpha, args.prec)
    for k in ("method", "sign", "ReZ", "absReZ", "absZ", "converged",
              "prec_bits"):
        print(f"{k}: {res[k]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
