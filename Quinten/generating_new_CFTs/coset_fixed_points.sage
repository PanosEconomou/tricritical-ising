# =============================================================================
#  Coset primaries + modular S and T matrices, INCLUDING fixed-point resolution
#
#  Replaces  find_primaries  and  get_modular_matrices.
#
#  Main entry point:
#       primaries, S, T = get_coset_modular_data(coset)
#
#  coset = [ 'description',
#            [ (num_alg_1, level_1), (num_alg_2, level_2), ... ],              # one or several numerator factors
#            [ (den_alg_1, level_1, P_1), (den_alg_2, level_2, P_2), ... ] ]  # denominator factors
#  P_i : integer matrix with rank(den_alg_i) rows and (sum of the ranks of the numerator factors) columns; it maps
#        the CONCATENATED Dynkin labels of the numerator weights (in the order of the numerator list) to the
#        Dynkin labels of the denominator factor.  (The old single-numerator format with four entries
#        [name, (num, level), [(den, level)...], [(den, P)...]] is still accepted.)
#  A field of the coset is given as a tuple of affine Dynkin label tuples:  (num_1, ..., num_r, den_1, ..., den_s)
#
#  Reference: Fuchs, Schellekens, Schweigert, "A matrix S for all simple current
#  extensions", hep-th/9601078  (formula (5.1), treated as a fact), together with
#  the orbit-Lie-algebra table of section 6.3 and the Kac-Peterson formula of 6.4.
#
#  Denominators with U(1) factors are NOT supported (a ValueError is raised).
# =============================================================================
from fractions import Fraction
from math import gcd, isqrt
import itertools as itr
import numpy as np

UCF = UniversalCyclotomicField()

CHECK_CONSISTENCY = True   # cheap internal sanity checks (set to False to skip)

# NB: this file is written so that it behaves identically whether it is run as plain python
# (load('coset_fixed_points.py')) or pasted into a preparsed Sage notebook cell: rationals are python
# Fractions built only from python ints, and there are no float / complex literals.
_TOL = float('1e-9')
_ZERO = int(0)
_TOL8 = float('1e-8')
_TOL6 = float('1e-6')
_HALF = float('0.5')
_TWO_PI = float(np.pi) + float(np.pi)


# -----------------------------------------------------------------------------
#  Small helpers
# -----------------------------------------------------------------------------
def _c(x):
    """Numerical value (python complex) of an exact or numerical number."""
    try:
        return complex(x.n())
    except AttributeError:
        return complex(x)


def _is_zero(x):
    return abs(_c(x)) < _TOL


def _frac(x):
    """Sage rational / integer / python Fraction  ->  python Fraction."""
    return Fraction(str(x))


def _Q(a, b=1):
    """Fraction from (possibly Sage) integers."""
    return Fraction(int(a), int(b))


def _is_int(q):
    return q.denominator == 1


def _det(rows):
    """Determinant of a square matrix (list of rows) over UCF."""
    n = len(rows)
    if n == 1:
        return rows[0][0]
    if n == 2:
        return rows[0][0] * rows[1][1] - rows[0][1] * rows[1][0]
    try:
        return matrix(UCF, rows).determinant()
    except Exception:          # fall back to Laplace expansion
        tot = UCF(0)
        for j in range(n):
            minor = [r[:j] + r[j + 1:] for r in rows[1:]]
            tot = tot + (rows[0][j] if j % 2 == 0 else -rows[0][j]) * _det(minor)
        return tot


def _mod1(q):
    """Fractional part of a Fraction, in [0,1)."""
    return q - (q.numerator // q.denominator)


_E_cache = {}


def _E(q):
    """exp(2 pi i q) in the universal cyclotomic field, q a Fraction."""
    q = _mod1(Fraction(q))          # q is already a Fraction
    if q not in _E_cache:
        _E_cache[q] = UCF.gen(int(q.denominator)) ** int(q.numerator)
    return _E_cache[q]


_sqrt_cache = {}


def _ucf_sqrt(N):
    """Exact sqrt(N) in UCF for a positive integer N, via the quadratic Gauss sum
    G(4N) = sum_k exp(2 pi i k^2/(4N)) = 2(1+i) sqrt(N)."""
    N = int(N)
    if N not in _sqrt_cache:
        g = UCF.gen(4 * N)
        G = sum((g ** ((k * k) % (4 * N)) for k in range(4 * N)), UCF(0))
        _sqrt_cache[N] = G / (2 * (1 + UCF.gen(4)))
    return _sqrt_cache[N]


def _perm_orbits(perm):
    """Orbits of a permutation (tuple i -> perm[i]), each sorted, ordered by smallest element."""
    seen, orbits = set(), []
    for i in range(len(perm)):
        if i in seen:
            continue
        orb, j = [i], perm[i]
        while j != i:
            orb.append(j)
            j = perm[j]
        seen.update(orb)
        orbits.append(tuple(sorted(orb)))
    return orbits


def _perm_order(perm):
    order = 1
    for orb in _perm_orbits(perm):
        order = order * len(orb) // gcd(order, len(orb))
    return order


# -----------------------------------------------------------------------------
#  Four bigger helpers
# -----------------------------------------------------------------------------

def find_weights(cmks, lvl):
    """
    Finds all non-negative integer tuples `weight` of length len(cmks)
    such that sum(weight[i] * cmks[i]) == lvl.
    """
    n = len(cmks)

    # Non-negative bounds: 0 + 1*w_i >= 0
    ieqs = [[0] + [1 if j == i else 0 for j in range(n)] for i in range(n)]

    # Linear constraint: -lvl + sum(w_i * cmks[i]) == 0
    eqns = [[-lvl] + list(cmks)]

    # Construct the polyhedron and extract integer points
    P = Polyhedron(ieqs=ieqs, eqns=eqns)
    return [tuple(pt) for pt in P.integral_points()]


def congruence_data(ct):
    """
    Compute the congruence invariants of P/Q directly from the
    Smith normal form of the Cartan matrix.

    In the fundamental-weight basis,

        P = Z^r
        Q = A Z^r.

    If U*A*V = S is the Smith normal form, then the quotient
    coordinates are

        U * lambda  (mod diagonal entries of S).

    Returns:

        (v, moduli)

    where v is a list of the independent 
    congruence vectors.
    """
    A = matrix(ZZ, ct.cartan_matrix())

    S, U, V = A.smith_form()

    rows = []
    moduli = []

    for i in range(A.nrows()):
        s = abs(ZZ(S[i,i]))

        if s > 1:
            rows.append(vector(ZZ, U.row(i)))
            moduli.append(s)

    return matrix(ZZ,rows), moduli

    
def additional_data(cartan_type):
    """
    Return (comarks, theta, F, v, modulus).

    comarks:
        the comarks of the Lie Algebra
    
    theta:
        highest root in fundamental-weight coordinates.

    quadF:
        Gram matrix of the fundamental weights, with the longest
        roots normalized to have squared norm 2.
    
    outer_aut:
        List of tuples of outer automorphisms

    v:
        congruence vectors for P/Q.

    modulus:
        order of simple abelian groups in P/Q
    """
    ct = CartanType(cartan_type)

    if not ct.is_finite():
        raise ValueError("Cartan type must be finite")

    # Cartan Matrix
    A = ct.cartan_matrix()

    # After normalization, d_i = (alpha_i, alpha_i)/2.
    d = vector(QQ, ct.symmetrizer())
    d /= max(d)

    # Gram matrix of simple roots.
    G = diagonal_matrix(QQ, d) * A

    if G != G.transpose():
        raise ValueError("DA is not symmetric")

    # Gram matrix of fundamental weights.
    quadF = A.transpose().inverse() * G * A.inverse()

    # Root system.
    R = ct.root_system().root_lattice()
    # Highest root (multiply by A to convert to fundamental weight coordinates).
    theta = A * vector(ZZ, R.highest_root())

    # Calculate the comarks via them being in the left kernel of the affine Cartan matrix
    Ahat = ct.affine().cartan_matrix()
    comarks = Ahat.left_kernel().basis()[0]
    comarks /= comarks[0] # Normalise the zeroeth comark to one

    # Now get the outer automorphism group
    Og = ExtendedAffineWeylGroup(ct.affine()).fundamental_group()
    outer_aut = []
    for s in Og.special_nodes():
        outer_aut.append( tuple(Og.action(s)(v) for v in Og.index_set()) )

    # Congruence vector is handled separately below.
    v, modulus = congruence_data(ct)

    return comarks, theta, quadF, outer_aut, v, modulus



def get_prop_of_lie_algebra(letter, rnk, detail = False):
    ''' 
    Function to compute the dimension and dual coxeter number of a Lie Algebra
    Input: letter (string) - cartan label of the lie algbra
            rnk (int) - rank of the lie algebra
            detail (bool) - whether or not to compute theta, F, v, modulus
    Output: dim (int) - dimension of the lie Algebra
            dcox (int) - dual Coxeter number
            *** Only if details=True *** 
            theta (vector) - highest root vector
            comarks (vector) - the affine comarks
            quadF (matrix) - quadratic form
            outer_aut (list) - list of outer automorphisms
            v (matrix) - congruence matrix
            modulus (list) - list of orders of the abelian groups in P/Q
    '''

    # Default values indicate errors
    dim = -1 # Dimension of the Lie Algebra
    dcox = -1 # Rank of the Lie Algebra

    # Go through all the Cartan types and compute the dimension and rnk
    if letter == 'A':
        dim = rnk**2 + 2*rnk
        dcox = rnk + 1
        
    elif letter == 'B':
        dim = 2*rnk**2 + rnk
        dcox = 2*rnk - 1

    elif letter == 'C':
        dim = 2*rnk**2 + rnk
        dcox = rnk + 1

    elif letter == 'D':
        dim = 2*rnk^2 - rnk
        dcox = 2*rnk - 2

    elif letter == 'E':
        if rnk == 8:
            dim = 248
            dcox = 30

        elif rnk == 7:
            dim = 133
            dcox = 18

        elif rnk == 6:
            dim = 78
            dcox = 12

    elif letter == 'F' and rnk == 4:
        dim = 52
        dcox = 9

    elif letter == 'G' and rnk == 2:
        dim = 14
        dcox = 4
    
    # If detail == true we compute more stuff
    if detail:
        comarks, theta, quadF, outer_aut, v, modulus = additional_data([letter,rnk])
        # if letter == 'D' and (rnk/2).denominator()==1:
        #     v = matrix(ZZ, [[0]*(rnk-2)+[1,1]])
        #     modulus = [2]
        return dim, dcox, comarks, theta, quadF, outer_aut, v, modulus

    return dim,dcox



# -----------------------------------------------------------------------------
#  Twisted orbit algebra  Btilde_n^(2) = A_{2n}^(2): Kac-Peterson S-matrix
#
#  Horizontal subalgebra C_n, level p, h^vee = 2n+1, lattice M = root lattice of B_n.
#  In an orthonormal basis (long root of C_n has norm 4) the Weyl sum over the
#  hyperoctahedral group is a determinant:
#       S = i^{n(n-2)} N^{-n/2} det_{jk}[ E_N^{x_j y_k} - E_N^{-x_j y_k} ],   N = p+2n+1
#  with x_j = sum_{i>=j} (c_i+1) for horizontal weight c=(c_1..c_n), E_N=exp(2 pi i/N).
#  For ODD p this equals the S-matrix of C_n^(1) at level (p-1)/2 (Ginory, Prop. 4.1).
#  For EVEN p it is a genuinely different matrix (NOT C_n at level p/2 with signs).
# -----------------------------------------------------------------------------
def _twisted_S_entry(n, p, ca, cb):
    N = p + 2 * n + 1
    xa = [sum(ca[i] + 1 for i in range(j, n)) for j in range(n)]
    xb = [sum(cb[i] + 1 for i in range(j, n)) for j in range(n)]
    g = UCF.gen(N)
    rows = [[g ** ((xa[j] * xb[k]) % N) - g ** ((-xa[j] * xb[k]) % N) for k in range(n)]
            for j in range(n)]
    det = _det(rows)
    phase = UCF.gen(4) ** ((n * (n - 2)) % 4)
    return phase * det / (_ucf_sqrt(N) ** n)


# -----------------------------------------------------------------------------
#  Orbit Lie algebras (table on p.39 of the paper)
#
#  Given a simple factor (letter, rank n) and a non-trivial diagram automorphism
#  `perm` (permutation of the affine nodes 0..n) this returns
#     kind   : 'untwisted' | 'twisted' | 'trivial'(= A_0^(1))
#     name   : Sage name of the untwisted orbit algebra (e.g. 'C3')
#     n_tw   : n of Btilde_n^(2)  (twisted case)
#     reps   : representative node of each orbit, in the order of the nodes of the
#              orbit algebra  (labels of the fixed point = labels at these nodes)
#     ratio  : level of the factor / level p of the orbit algebra
#     dpp    : shift delta per unit of p   (delta = dpp * p)
#  Node orderings assume Sage's conventions for the affine diagrams.
# -----------------------------------------------------------------------------
def _orbit_algebra(letter, n, perm, adjacency=None):
    orbits = _perm_orbits(perm)
    r = int(_perm_order(perm))

    def fail():
        raise NotImplementedError("Unrecognised diagram automorphism %s of %s%d (orbits %s)"
                                  % (perm, letter, n, orbits))

    def c_name(m):                     # C_m^(1); C_1 = A_1
        return 'A1' if m == 1 else 'C%d' % m

    if letter == 'A':
        ell = len(orbits)
        reps = [o[0] for o in orbits]
        if reps != list(range(ell)) or any(len(o) != r for o in orbits):
            fail()
        return dict(kind='untwisted' if ell > 1 else 'trivial', name='A%d' % (ell - 1),
                    reps=reps, ratio=r, dpp=_Q((n + 1) ** 2 - ell ** 2, 24 * ell))

    if letter == 'B':                  # B_n^(1) -> Btilde_{n-1}^(2),  p = level
        if orbits != [(0, 1)] + [(i,) for i in range(2, n + 1)]:
            fail()
        return dict(kind='twisted', n_tw=n - 1, reps=[0] + list(range(2, n + 1)),
                    ratio=int(1), dpp=_Q(2 * n + 1, 24))

    if letter == 'C':
        if orbits != [tuple(sorted({i, n - i})) for i in range(n // 2 + 1)]:
            fail()
        if n % 2 == 0:                 # C_{2m}^(1) -> Btilde_m^(2),  p = level
            return dict(kind='twisted', n_tw=n // 2, reps=list(range(n // 2 + 1)),
                        ratio=int(1), dpp=_Q(5 * (n // 2), 24))
        return dict(kind='untwisted', name=c_name(n // 2),   # C_{2m+1}^(1) -> C_m^(1), level 2p
                    reps=list(range(n // 2 + 1)), ratio=int(2), dpp=_Q(n, 8))

    if letter == 'D':
        vec = sorted([(0, 1), (n - 1, n)] + [(i,) for i in range(2, n - 1)])
        if sorted(orbits) == vec:      # vector current -> C_{n-2}^(1), level 2p
            return dict(kind='untwisted', name=c_name(n - 2),
                        reps=[0] + list(range(2, n - 1)) + [n - 1], ratio=int(2), dpp=_Q(1, 4))
        if n % 2 == 0 and r == 2:      # spinor currents of D_{2m} -> B_m^(1), level 2p
            m = n // 2
            if [o[0] for o in orbits] != list(range(m + 1)) or \
               any(len(o) != (1 if i == m else 2) for i, o in enumerate(orbits)):
                fail()
            return dict(kind='untwisted', name='B%d' % m, reps=list(range(m + 1)),
                        ratio=int(2), dpp=_Q(m, 8))
        if n % 2 == 1 and r == 4:      # spinor currents of D_{2m+1} -> C_{m-1}^(1), level 4p
            m = (n - 1) // 2
            if orbits != [(0, 1, n - 1, n)] + [tuple(sorted({i, n - i})) for i in range(2, m + 1)]:
                fail()
            return dict(kind='untwisted', name=c_name(m - 1), reps=[0] + list(range(2, m + 1)),
                        ratio=int(4), dpp=_Q(n + 2, 8))
        fail()

    if letter == 'E' and n in (6, 7):  # E6 -> G2 (level 3p), E7 -> F4 (level 2p)
        if adjacency is None:
            fail()
        orb_of = {i: k for k, o in enumerate(orbits) for i in o}
        order = [orb_of[0]]
        while len(order) < len(orbits):
            nxt = {orb_of[j] for i in orbits[order[-1]] for j in adjacency[i]} - set(order)
            if len(nxt) != 1:
                fail()
            order.append(nxt.pop())
        return dict(kind='untwisted', name='G2' if n == 6 else 'F4',
                    reps=[orbits[k][0] for k in order], ratio=r,
                    dpp=_Q(2, 3) if n == 6 else _Q(3, 8))
    fail()


# -----------------------------------------------------------------------------
#  One simple factor of the coset (numerator, or one denominator factor)
# -----------------------------------------------------------------------------
class _CosetFactor(object):

    def __init__(self, name, level, conj):
        self.name = name
        self.letter = name[0]
        self.rank = int(name[1:])
        self.level = int(level)
        self.conj = bool(conj)                       # denominators enter complex conjugated
        self.sign = int(-1) if conj else int(1)
        dim, dcox, cmks, theta, F, aut, v, mod = get_prop_of_lie_algebra(self.letter, self.rank, detail=True)
        n = self.rank
        self.dim, self.dcox = int(dim), int(dcox)
        self.cmks = tuple(int(x) for x in cmks)
        self.F = [[_frac(F[i, j]) for j in range(n)] for i in range(n)]
        _C = CartanMatrix(name)
        self.cartan = [[int(_C[i, j]) for j in range(n)] for i in range(n)]   # a_ij = <alpha_i^vee, alpha_j>
        self.aut = [tuple(int(x) for x in p) for p in aut]
        self.ident = tuple(range(n + 1))
        self.vac = (self.level,) + (0,) * n
        self.primaries = [tuple(int(x) for x in w) for w in find_weights(self.cmks, self.level)]
        self._rhoFrho = sum(sum(row) for row in self.F)
        self._fusion_data = None
        self._S1 = {}
        self._SJ = {}
        self._fixed = {}
        self._orbit = {}
        self._hcur = {}
        self._adj = None

    # ---- elementary data ---------------------------------------------------
    def act(self, perm, lab):
        return tuple(lab[perm[i]] for i in range(len(lab)))

    def h(self, lab):
        """conformal weight of the primary with affine Dynkin labels lab"""
        x = [_Q(l + 1) for l in lab[1:]]
        n = self.rank
        q = sum(x[i] * self.F[i][j] * x[j] for i in range(n) for j in range(n))
        return (q - self._rhoFrho) / _Q(2 * (self.level + self.dcox))

    def central_charge(self):
        return _Q(self.level * self.dim, self.level + self.dcox)

    def h_current(self, perm):
        """conformal weight of the simple current  perm.(vacuum)"""
        if perm not in self._hcur:
            self._hcur[perm] = self.h(self.act(perm, self.vac))
        return self._hcur[perm]

    def fixed(self, perm):
        if perm not in self._fixed:
            self._fixed[perm] = [p for p in self.primaries if self.act(perm, p) == p]
        return self._fixed[perm]

    # ---- ordinary (unitary) S-matrix of the factor --------------------------
    def _fusion(self):
        if self._fusion_data is None:
            fr = FusionRing(self.name, self.level)
            qd = fr.global_q_dimension().sqrt()
            if _c(qd).real < 0:
                qd = -qd
            self._fusion_data = (fr, qd)
        return self._fusion_data

    def S1(self, a, b):
        key = (a, b)
        if key not in self._S1:
            fr, qd = self._fusion()
            self._S1[key] = UCF(fr.s_ij(fr(a[1:]), fr(b[1:])) / qd)
        return self._S1[key]

    # ---- orbit algebra data and S^J -----------------------------------------
    def _adjacency(self):
        if self._adj is None:
            A = CartanType([self.letter, self.rank, 1]).cartan_matrix()
            n = self.rank
            self._adj = [[j for j in range(n + 1) if j != i and A[i, j] != 0] for i in range(n + 1)]
        return self._adj

    def orbit_data(self, perm):
        orbs = tuple(_perm_orbits(perm))
        if orbs not in self._orbit:
            od = _orbit_algebra(self.letter, self.rank, perm,
                                self._adjacency() if self.letter == 'E' else None)
            od['p'] = int(self.level // od['ratio']) if self.level % od['ratio'] == 0 else None
            od['delta'] = od['dpp'] * od['p'] if od['p'] is not None else None
            od['orbits'] = orbs
            od['fusion'] = None
            self._orbit[orbs] = od
        return self._orbit[orbs]

    def orbit_weight(self, od, lab):
        """Weight of the orbit algebra corresponding to the fixed point lab."""
        b = [lab[r] for r in od['reps']]
        if od['kind'] == 'twisted':                  # horizontal C_n weight (c_1..c_n) = (b_n..b_1)
            return tuple(reversed(b[:-1]))
        return tuple(b[1:])

    def _check_level(self, od, lab):
        b = [lab[r] for r in od['reps']]
        if od['kind'] == 'twisted':
            p = 2 * sum(b[:-1]) + b[-1]
        elif od['kind'] == 'trivial':
            p = b[0]
        else:
            lt, rk = od['name'][0], int(od['name'][1:])
            cm = [int(x) for x in get_prop_of_lie_algebra(lt, rk, detail=True)[2]]
            p = sum(c * x for c, x in zip(cm, b))
        if p != od['p']:
            raise RuntimeError("Level mismatch for fixed point %s of %s: %s != %s" % (lab, self.name, p, od['p']))

    def SJ(self, perm, a, b):
        """S^J_{a,b} of this factor (not conjugated), a and b fixed points of perm."""
        if perm == self.ident:
            return self.S1(a, b)
        od = self.orbit_data(perm)
        key = (od['orbits'], a, b)
        if key not in self._SJ:
            if self.act(perm, a) != a or self.act(perm, b) != b:
                return UCF(0)
            if CHECK_CONSISTENCY:
                self._check_level(od, a)
                self._check_level(od, b)
            wa, wb = self.orbit_weight(od, a), self.orbit_weight(od, b)
            if od['kind'] == 'trivial':
                val = UCF(1)
            elif od['kind'] == 'twisted':
                val = _twisted_S_entry(od['n_tw'], od['p'], wa, wb)
            else:
                if od['fusion'] is None:
                    fr = FusionRing(od['name'], od['p'])
                    qd = fr.global_q_dimension().sqrt()
                    if _c(qd).real < 0:
                        qd = -qd
                    od['fusion'] = (fr, qd)
                fr, qd = od['fusion']
                val = UCF(fr.s_ij(fr(wa), fr(wb)) / qd)
            self._SJ[key] = _E(-_Q(3) * od['delta']) * val          # exp(-6 pi i delta) * S-check
        return self._SJ[key]

    def check_SJ(self, perm):
        """(S^J T^J)^3 = (S^J)^2 and unitarity on the fixed points (condition {2},{3})."""
        fx = self.fixed(perm)
        if len(fx) == 0 or len(fx) > 80:
            return
        S = np.array([[_c(self.SJ(perm, a, b)) for b in fx] for a in fx])
        c24 = self.central_charge() / _Q(24)
        T = np.diag([np.exp(complex(0, _TWO_PI * float(self.h(a) - c24))) for a in fx])
        ST = S @ T
        if np.abs(S @ S.conj().T - np.eye(len(fx))).max() > _TOL8 or \
           np.abs(ST @ ST @ ST - S @ S).max() > _TOL8:
            raise RuntimeError("S^J for factor %s (level %d), automorphism %s fails unitarity or "
                               "(S^J T^J)^3 = (S^J)^2.  (If this factor is of type A, check that "
                               "FusionRing.s_ij uses the same convention as T = exp(2 pi i (h - c/24)).)"
                               % (self.name, self.level, perm))

    # ---- phase F(a,K,J) of this factor, as an exponent mod 1 ----------------
    def F_exp(self, a, K, J):
        """F(a,K,J) = exp(2 pi i * result);  a is fixed by K and J.
        Uses  F(a,K,J) = exp(-2 pi i Q_K(b))  for any b with S^J_{a,b} != 0."""
        if K == self.ident or J == self.ident:
            return _Q(0)
        qs = set()
        for b in self.fixed(J):
            if not _is_zero(self.SJ(J, a, b)):
                qs.add(_mod1(self.h(b) + self.h_current(K) - self.h(self.act(K, b))))
                if not CHECK_CONSISTENCY:
                    break
        if len(qs) != 1:
            raise RuntimeError("F(a,K,J) is not well defined for factor %s, a=%s: monodromy charges %s"
                               % (self.name, a, sorted(qs)))
        return _mod1(-qs.pop())


# -----------------------------------------------------------------------------
#  Finite abelian group helpers (group elements = tuples of permutations)
# -----------------------------------------------------------------------------
def _gmul(g, h):
    return tuple(tuple(q[p[i]] for i in range(len(p))) for p, q in zip(g, h))


def _closure(gens, ident):
    group, frontier = {ident}, [ident]
    while frontier:
        new = []
        for x in frontier:
            for g in gens:
                y = _gmul(x, g)
                if y not in group:
                    group.add(y)
                    new.append(y)
        frontier = new
    return group


def _characters(elems, ident):
    """All characters of a finite abelian group: list of dicts  element -> Fraction in [0,1).
    The first one is the trivial character."""
    elems = list(elems)
    if len(elems) == 1:
        return [{ident: _Q(0)}]
    gens, sub = [], {ident}
    for g in elems:
        if g not in sub:
            gens.append(g)
            sub = _closure(gens, ident)
    expo = 1
    for g in gens:
        o, x = 1, g
        while x != ident:
            x = _gmul(x, g)
            o += 1
        expo = expo * o // gcd(expo, o)
    chars = []
    for xs in itr.product(range(expo), repeat=len(gens)):
        val, queue, ok = {ident: _Q(0)}, [ident], True
        while queue and ok:
            e = queue.pop()
            for g, x in zip(gens, xs):
                new, v = _gmul(e, g), _mod1(val[e] + _Q(x, expo))
                if new in val:
                    if val[new] != v:
                        ok = False
                        break
                else:
                    val[new] = v
                    queue.append(new)
        if ok:
            chars.append(val)
    if len(chars) != len(elems):
        raise RuntimeError("character enumeration failed (group not abelian?)")
    return chars


def _isqrt_exact(n):
    n = int(n)
    r = isqrt(n)
    if r * r != n:
        raise RuntimeError("|S_a|/|U_a| = %d is not a perfect square" % n)
    return r


# -----------------------------------------------------------------------------
#  Core: resolve fixed points, formula (5.1) of the paper.
#    factors : list of _CosetFactor (numerator first)
#    group   : list of group elements (identity included) -- the extension group G
#    fields  : all fields of the unextended theory that are neutral under G
# -----------------------------------------------------------------------------
def _resolve_fixed_points(factors, group, fields, check=True):
    nf = len(factors)
    ident = tuple(f.ident for f in factors)
    group = list(group)
    fields = list(fields)
    field_set = set(fields)

    def gact(g, a):
        return tuple(factors[i].act(g[i], a[i]) for i in range(nf))

    # ---- sanity checks on the extension group -------------------------------
    if check:
        for g in group:
            spin = sum(factors[i].sign * factors[i].h_current(g[i]) for i in range(nf))
            if not _is_int(spin):
                raise ValueError("Identification current %s has non-integer spin %s" % (g, spin))
        for g in group:
            for a in fields:
                Q = sum(factors[i].sign * (factors[i].h(a[i]) + factors[i].h_current(g[i])
                                           - factors[i].h(factors[i].act(g[i], a[i]))) for i in range(nf))
                if not _is_int(Q):
                    raise ValueError("Field %s has non-zero monodromy charge %s under %s: "
                                     "selection rules and identification group are inconsistent." % (a, Q, g))

    # ---- orbits and stabilisers (representative = first member in `fields`) --
    seen, reps, Sa = set(), [], {}
    for a in fields:
        if a in seen:
            continue
        orbit = {gact(g, a) for g in group}
        if not orbit <= field_set:
            raise ValueError("Orbit of %s leaves the list of selected fields" % (a,))
        seen |= orbit
        reps.append(a)
        Sa[a] = [g for g in group if gact(g, a) == a]

    # ---- F(a,K,J), untwisted stabiliser U_a, characters ----------------------
    def F_exp(a, K, J):
        tot = _Q(0)
        for i in range(nf):
            tot += factors[i].sign * factors[i].F_exp(a[i], K[i], J[i])
        return _mod1(tot)

    Ua, mult, chars = {}, {}, {}
    for a in reps:
        if len(Sa[a]) == 1:
            Ua[a] = Sa[a]
        else:
            Ua[a] = [J for J in Sa[a] if all(F_exp(a, K, J).numerator == 0 for K in Sa[a])]
        mult[a] = _isqrt_exact(len(Sa[a]) // len(Ua[a])) if len(Sa[a]) % len(Ua[a]) == 0 else None
        if mult[a] is None:
            raise RuntimeError("U_a does not divide S_a")
        chars[a] = _characters(Ua[a], ident)
        if check:
            for J in Sa[a]:                                     # F(a,J,K) = F(a,K,J)^*   (A.12)
                for K in Sa[a]:
                    if _mod1(F_exp(a, J, K) + F_exp(a, K, J)).numerator != 0:
                        raise RuntimeError("F(a,J,K) F(a,K,J) != 1 for a=%s" % (a,))

    # ---- check the factor matrices S^J for every non-trivial J that occurs ---
    if check:
        done = set()
        for a in reps:
            for J in Sa[a]:
                for i in range(nf):
                    if J[i] != factors[i].ident and (i, J[i]) not in done:
                        factors[i].check_SJ(J[i])
                        done.add((i, J[i]))

    # ---- primaries (fixed points are repeated |U_a| times) and T -------------
    c_tot = sum(f.sign * f.central_charge() for f in factors)
    primaries, offsets = [], {}
    for a in reps:
        offsets[a] = len(primaries)
        primaries += [a] * len(chars[a])
    N = len(primaries)

    T = matrix(UCF, N, N)
    for a in reps:
        expo = sum(factors[i].sign * factors[i].h(a[i]) for i in range(nf)) - c_tot / _Q(24)
        for k in range(len(chars[a])):
            T[offsets[a] + k, offsets[a] + k] = _E(expo)

    # ---- S, formula (5.1) -----------------------------------------------------
    def SJ_total(J, a, b):
        val = UCF(1)
        for i in range(nf):
            v = factors[i].SJ(J[i], a[i], b[i])
            if _is_zero(v):
                return UCF(0)
            val = val * (v.conjugate() if factors[i].conj else v)
        return val

    S = matrix(UCF, N, N)
    order_G = len(group)
    Uset = {a: set(Ua[a]) for a in reps}
    Sset = {a: set(Sa[a]) for a in reps}
    for a in reps:
        for b in reps:
            common = [J for J in Ua[a] if J in Uset[b]]
            if check:                                           # S^J_{ab} = 0 unless J in U_a and U_b   (5.6)
                for J in Sa[a]:
                    if J in Sset[b] and not (J in Uset[b] and J in Uset[a]):
                        if not _is_zero(SJ_total(J, a, b)):
                            raise RuntimeError("S^J_{a,b} != 0 although J not in U_a and U_b (a=%s, b=%s)" % (a, b))
            vals = [(J, SJ_total(J, a, b)) for J in common]
            pref = _Q(order_G, len(Ua[a]) * mult[a] * len(Ua[b]) * mult[b])
            prefU = UCF(int(pref.numerator)) / int(pref.denominator)
            for i, ca in enumerate(chars[a]):
                for j, cb in enumerate(chars[b]):
                    s = UCF(0)
                    for J, v in vals:
                        s = s + _E(ca[J] - cb[J]) * v
                    S[offsets[a] + i, offsets[b] + j] = prefU * s
    return primaries, S, T


# -----------------------------------------------------------------------------
#  Selection rules and field-identification group, for any number of numerator factors
#
#  A tuple (lam_1..lam_r ; mu_1..mu_s) can occur in the coset iff there is phi in the root lattice
#  Q = Q_1 + ... + Q_r of the numerator with  P_i(phi) = P_i(lam) - mu_i  for all denominator factors i, i.e. iff
#       delta = P lam - mu   lies in the lattice generated by the vectors P alpha  (alpha: simple roots of all
#       numerator factors).  (P stacks the P_i.)  This is the selection rule of your find_primaries; here it is
#       decided by reducing delta with an echelon basis of that lattice, vectorised over all mu.
#  The identification group consists of the tuples of outer automorphisms (J_1..J_r ; J'_1..J'_s) for which the
#  monodromy of every fundamental weight of every numerator factor cancels (as in your joint_centre test).
# -----------------------------------------------------------------------------
def _lattice_basis(gens, N):
    """Echelon basis {(pivot column, row)} of the integer lattice generated by the vectors `gens` (length N)."""
    rows = [[int(v) for v in g] for g in gens if any(int(v) != 0 for v in g)]
    basis = []
    for col in range(N):
        while True:
            nz = [r for r in rows if r[col] != 0]
            if len(nz) <= 1:
                break
            nz.sort(key=lambda r: abs(r[col]))
            piv = nz[0]
            for r in nz[1:]:
                q = r[col] // piv[col]
                for j in range(N):
                    r[j] -= q * piv[j]
        nz = [r for r in rows if r[col] != 0]
        if nz:
            piv = nz[0]
            if piv[col] < 0:
                for j in range(N):
                    piv[j] = -piv[j]
            basis.append((col, np.array(piv, dtype=np.int64)))
            rows = [r for r in rows if r is not piv]
    return basis


def _in_lattice(D, basis, N):
    """Boolean array: which rows of the integer array D (n x N) lie in the lattice with echelon basis `basis`."""
    D = D.copy()
    ok = np.ones(D.shape[0], dtype=bool)
    pivots = dict(basis)
    for col in range(N):
        if col in pivots:
            row = pivots[col]
            p = int(row[col])
            ok &= (D[:, col] % p == _ZERO)
            D -= (D[:, col] // p)[:, None] * row[None, :]
        else:
            ok &= (D[:, col] == _ZERO)
    return ok


def _monodromy_pairing(fac, perm, vec):
    """<J, weight>  for the simple current J given by the permutation `perm` of the affine nodes, and the weight with
    finite Dynkin labels `vec`:  (indicator of the node mapped to node 0) F vec."""
    n = fac.rank
    ind = [int(perm[i + 1] == 0) for i in range(n)]
    return sum((_Q(ind[i]) * fac.F[i][j] * _Q(vec[j]) for i in range(n) for j in range(n)), _Q(0))


def _selection_rules(factors, nnum, projs):
    """Returns (fields, joint_centre): all fields allowed by the selection rules (no identification applied), and the
    non-trivial elements of the identification group.  factors: numerator factors first; projs: one integer numpy
    matrix P_i per denominator factor."""
    nums, dens = factors[:nnum], factors[nnum:]
    ranks = [f.rank for f in nums]
    offs = [sum(ranks[:a]) for a in range(nnum)]
    R = sum(ranks)
    N = sum(f.rank for f in dens)
    Ptot = np.vstack(projs) if dens else np.zeros((0, R), dtype=np.int64)

    # ---- selection rules
    gens = []
    for a, f in enumerate(nums):
        for j in range(f.rank):
            alpha = np.zeros(R, dtype=np.int64)
            for i in range(f.rank):
                alpha[offs[a] + i] = f.cartan[i][j]
            gens.append(Ptot @ alpha)
    basis = _lattice_basis(gens, N)
    den_combos = list(itr.product(*[f.primaries for f in dens]))
    M = np.array([[x for lab in combo for x in lab[1:]] for combo in den_combos], dtype=np.int64).reshape(len(den_combos), N)
    fields = []
    for ncombo in itr.product(*[f.primaries for f in nums]):
        lam = np.array([x for lab in ncombo for x in lab[1:]], dtype=np.int64)
        D = (Ptot @ lam)[None, :] - M
        for idx in np.flatnonzero(_in_lattice(D, basis, N)):
            fields.append(tuple(ncombo) + den_combos[int(idx)])

    # ---- identification group
    joint_centre = []
    trivial = tuple(f.ident for f in factors)
    for g in itr.product(*[f.aut for f in factors]):
        if g == trivial:
            continue
        ok = True
        for a, f in enumerate(nums):
            for j in range(f.rank):
                unit = [1 if l == j else 0 for l in range(f.rank)]
                lhs = _monodromy_pairing(f, g[a], unit)
                rhs, row0 = _Q(0), 0
                for d, fd in enumerate(dens):
                    col = [int(projs[d][r, offs[a] + j]) for r in range(fd.rank)]
                    rhs += _monodromy_pairing(fd, g[nnum + d], col)
                if not _is_int(lhs - rhs):
                    ok = False
                    break
            if not ok:
                break
        if ok:
            joint_centre.append(g)
    return fields, joint_centre


def _np_int_matrix(P):
    if isinstance(P, np.ndarray):
        return P.astype(np.int64)
    if hasattr(P, 'nrows'):
        return np.array([[int(P[i, j]) for j in range(P.ncols())] for i in range(P.nrows())], dtype=np.int64)
    return np.array([[int(v) for v in row] for row in P], dtype=np.int64)


def _parse_coset(coset):
    """-> (numerators [(alg, level)], denominators [(alg, level)], projections [numpy int matrices])"""
    if 'U(1)' in str(coset[0]):
        raise ValueError("Cosets with U(1) factors in the denominator are not supported.")
    if len(coset) == 4:                                          # old single-numerator format
        nums = [(coset[1][0], coset[1][1])]
        dens = [(alg, lvl) for alg, lvl in coset[2]]
        projs = [_np_int_matrix(P) for _, P in coset[3]]
    else:
        nums = [(t[0], t[1]) for t in coset[1]]
        dens = [(t[0], t[1]) for t in coset[2]]
        projs = [_np_int_matrix(t[2]) for t in coset[2]]
    if any(str(alg).startswith('U') for alg, _ in dens):
        raise ValueError("Cosets with U(1) factors in the denominator are not supported.")
    if not nums:
        raise ValueError("The numerator has no factors.")
    R = sum(int(str(alg)[1:]) for alg, _ in nums)
    for (alg, _), P in zip(dens, projs):
        if P.shape != (int(str(alg)[1:]), R):
            raise ValueError("Projection matrix of %s has shape %s, expected %s (denominator rank x total numerator rank)"
                             % (alg, P.shape, (int(str(alg)[1:]), R)))
    return nums, dens, projs


def _coset_factors(coset):
    nums, dens, projs = _parse_coset(coset)
    return ([_CosetFactor(alg, lvl, False) for alg, lvl in nums] +
            [_CosetFactor(alg, lvl, True) for alg, lvl in dens]), len(nums), projs


# -----------------------------------------------------------------------------
#  MAIN FUNCTION
# -----------------------------------------------------------------------------
def get_coset_modular_data(coset, check=True):
    '''
    Input : coset - [description, [(num_alg, level), ...], [(den_alg, level, P), ...]]   (see top of the file)
            check - run internal consistency checks (monodromy charges, F well defined,
                    (S^J T^J)^3 = (S^J)^2 for every factor, ...)
    Output: primaries - list of the primaries; each primary is a tuple of affine Dynkin label tuples, one for every
                        numerator factor followed by one for every denominator factor.  A fixed point of the
                        field identification group appears |U_a| times, once for each resolved field.
            S, T      - modular S and T matrices (over UCF) in the ordering of `primaries`.
                        T = exp(2 pi i (h - c/24)).
    '''
    factors, nnum, projs = _coset_factors(coset)
    fields, joint_centre = _selection_rules(factors, nnum, projs)
    ident = tuple(f.ident for f in factors)
    group = sorted(_closure(joint_centre, ident))
    return _resolve_fixed_points(factors, group, fields, check=check)


# -----------------------------------------------------------------------------
#  Extras
# -----------------------------------------------------------------------------
def get_conformal_weights(coset, primaries):
    '''Conformal weights h of the primaries returned by get_coset_modular_data.'''
    factors = _coset_factors(coset)[0]
    out = []
    for p in primaries:
        h = sum(f.sign * f.h(p[i]) for i, f in enumerate(factors))
        out.append(QQ(int(h.numerator)) / QQ(int(h.denominator)))
    return out


def _numpy(M):
    n = M.nrows()
    return np.array([[_c(M[i, j]) for j in range(n)] for i in range(n)])


def check_modular_relations(S, T, verbose=True):
    '''Numerical check of: S unitary & symmetric, S^4 = 1, (ST)^3 = S^2.'''
    Sn, Tn = _numpy(S), _numpy(T)
    I = np.eye(Sn.shape[0])
    S2, ST = Sn @ Sn, Sn @ Tn
    res = dict(unitary=np.abs(Sn @ Sn.conj().T - I).max() < _TOL8,
               symmetric=np.abs(Sn - Sn.T).max() < _TOL8,
               S4=np.abs(S2 @ S2 - I).max() < _TOL8,
               ST3=np.abs(ST @ ST @ ST - S2).max() < _TOL8)
    if verbose:
        print('  '.join('%s: %s' % (k, v) for k, v in res.items()))
    return all(res.values())


def check_fusion_rules(S, verbose=True):
    '''Verlinde formula: are all fusion coefficients non-negative integers?
    (The identity is the unique primary whose row of S is real and positive.)'''
    Sn = _numpy(S)
    n = Sn.shape[0]
    cands = [i for i in range(n) if np.all(np.abs(Sn[i].imag) < _TOL) and np.all(Sn[i].real > _TOL)]
    if len(cands) != 1:
        if verbose:
            print('could not identify the vacuum uniquely: candidates', cands)
        return False
    i0 = cands[0]
    ok = True
    for i in range(n):                       # N_{ij}^k = sum_m S_im S_jm conj(S_km) / S_0m
        Ni = (Sn * (Sn[i] / Sn[i0])) @ Sn.conj().T
        Nr = Ni.real
        if np.abs(Ni.imag).max() > _TOL6 * (1 + np.abs(Nr).max()) or \
           np.any(np.abs(Nr - np.round(Nr)) > _TOL * (1 + np.abs(Nr))) or Nr.min() < -_HALF:
            ok = False
            break
    if verbose:
        print('fusion coefficients are non-negative integers: %s  (vacuum = index %d)' % (ok, i0))
    return ok
