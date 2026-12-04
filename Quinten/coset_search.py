# =============================================================================
#  All WZW cosets  (G_1 x ... x G_r) / H  with semisimple numerator and denominator
#  at a given central charge.                                  [U(1) factors are ignored]
#
#     build_tables()                         # ONCE (slow); saves the subalgebra tables to disk
#     load_tables()                          # every session
#     cosets = find_cosets(target_c, max_numerator_factors)
#
#  LOAD THIS FILE WITH   load('coset_search.py')   (do not paste it into a notebook cell: it
#  relies on plain-python integer semantics, and the check below will tell you if you do).
#
#  Needs from your notebook: weight_projection, correct_branching, get_prop_of_lie_algebra
#  (the functions you already have, unchanged).
#
#  METHOD
#  ------
#  * Subalgebras are never described by branching rules any more, only by projection matrices
#    P (rows: simple coroots of the factor written in simple coroots of the numerator; a weight with
#    Dynkin labels lam is restricted to the factor with labels P*lam).  Chains of embeddings are
#    products of matrices; a diagonal embedding is a SUM of matrices.
#  * A piece of an embedding is (alg, P, x, key): x is the embedding index.
#  * For every simple algebra G the table SUBS[G] holds all "selections" (sets of commuting simple
#    pieces: maximal subalgebras, their maximal subalgebras, ..., diagonal merges inside G, and any
#    sub-collection of these), grouped by their signature sig = ((alg, x), ...).
#  * For a numerator G_1 x ... x G_r we choose one signature per factor, merge isomorphic pieces from
#    DIFFERENT numerator factors diagonally in all possible ways (Goursat), which gives a list of
#    denominator factors (alg_j, x_j) with x_j = (x_j1..x_jr) their index in each numerator factor.
#    The central charge only depends on these data:
#         c = sum_a c(G_a, k_a) - sum_j c(alg_j, K_j),     K_j = sum_a x_ja k_a ,
#    so the level equation is solved once per such "structure"  (exactly for r = 1; for r >= 2 on the
#    box 1 <= k_a <= max_level, restricted by rigorous bounds, see _process_numerator).
#  * Only for structures that have solutions are the actual matrices built.
#  * Equivalent results (permutations of isomorphic numerator factors, outer automorphisms of the
#    numerator factors, relabellings of the denominator factors, order of the denominator factors) are
#    brought to a canonical form and duplicates removed.
#
#  OUTPUT  (one entry per coset)
#     [name, [(num_alg, level), ...], [(den_alg, level), ...], [(den_alg, P), ...]]
#  P: Sage integer matrix, rank(den_alg) x (sum of the ranks of the numerator factors); the numerator
#  weights are the concatenated Dynkin labels of the numerator factors, in the order of the second entry.
# =============================================================================
import io
import itertools as itr
from contextlib import redirect_stdout
from fractions import Fraction
from math import gcd
import numpy as np

if type(1) is not int:
    raise RuntimeError("Please load this file with  load('coset_search.py')  instead of pasting it into a "
                       "notebook cell (the Sage preparser changes integer literals).")

_TOL = 1e-9

SIMPLE_ALGEBRAS = (['A%d' % n for n in range(1, 9)] + ['B%d' % n for n in range(3, 9)] +
                   ['C%d' % n for n in range(2, 9)] + ['D%d' % n for n in range(4, 9)] +
                   ['E6', 'E7', 'E8', 'F4', 'G2'])
# canonical names: B1, C1 -> A1;  B2 -> C2;  D3 -> A3

TABLES = {}          # filled by build_tables / load_tables:  'MAXIMAL', 'EMB', 'SUBS'
LIE = {}             # algebra data, filled lazily


# -----------------------------------------------------------------------------
#  small helpers
# -----------------------------------------------------------------------------
def _Q(a, b=1):
    return Fraction(int(a), int(b))


def _frac(x):
    return Fraction(str(x))


def _lie(alg):
    '''rank, dimension, dual Coxeter number, coroot form and outer automorphisms of a simple algebra'''
    if alg not in LIE:
        letter, rank = alg[0], int(alg[1:])
        dim, dcox = get_prop_of_lie_algebra(letter, rank)
        LIE[alg] = dict(rank=rank, dim=int(dim), dcox=int(dcox),
                        form=CartanMatrix(alg).dual().symmetrized_matrix(), out=_outer_automorphisms(alg))
    return LIE[alg]


def _perm_matrix(n, image):
    """matrix M with M[image[i], i] = 1  (new Dynkin label at node image[i] = old label at node i)"""
    M = zero_matrix(ZZ, n, n)
    for i in range(n):
        M[image[i], i] = 1
    return M


def _canonical_type(alg):
    """(canonical name, R) with R the permutation matrix taking the Dynkin labels of `alg` to those of the
    canonical copy:  B1, C1 ~ A1;  B2 ~ C2;  D3 ~ A3."""
    t, n = alg[0], int(alg[1:])
    if t in 'BC' and n == 1:
        return 'A1', identity_matrix(ZZ, 1)
    if t == 'B' and n == 2:
        return 'C2', _perm_matrix(2, [1, 0])
    if t == 'D' and n == 3:
        return 'A3', _perm_matrix(3, [1, 0, 2])
    return alg, identity_matrix(ZZ, n)


def _outer_automorphisms(alg):
    """Dynkin-label permutation matrices of all diagram automorphisms of a simple algebra."""
    t, n = alg[0], int(alg[1:])
    if t == 'A' and n >= 2:
        images = [list(range(n)), [n - 1 - i for i in range(n)]]
    elif t == 'D' and n == 4:
        images = []
        for p in itr.permutations([0, 2, 3]):
            im = [0, 1, 2, 3]
            im[0], im[2], im[3] = p
            images.append(im)
    elif t == 'D' and n >= 5:
        im = list(range(n))
        im[n - 2], im[n - 1] = n - 1, n - 2
        images = [list(range(n)), im]
    elif t == 'E' and n == 6:
        images = [list(range(6)), [5, 1, 4, 3, 2, 0]]
    else:
        images = [list(range(n))]
    return [_perm_matrix(n, im) for im in images]


def _set_partitions(items):
    """all set partitions of a list; blocks keep the original order of their members"""
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for part in _set_partitions(rest):
        yield [[first]] + part
        for i in range(len(part)):
            yield part[:i] + [[first] + part[i]] + part[i + 1:]


# -----------------------------------------------------------------------------
#  pieces and embeddings
#     piece      = (alg, P, x, key)       P: rank(alg) x rank(G) Sage matrix over ZZ, x: embedding index
#     embedding  = tuple of pieces
# -----------------------------------------------------------------------------
def _make_piece(alg, P, x):
    return (alg, P, int(x), (alg, tuple(tuple(int(v) for v in row) for row in P.rows())))


def _embedding_key(pieces):
    return tuple(sorted(p[3] for p in pieces))


def _identity_embedding(alg):
    return (_make_piece(alg, identity_matrix(ZZ, _lie(alg)['rank']), 1),)


def _merge_variants(pieces):
    '''All embeddings obtained from `pieces` by replacing blocks (size >= 2) of isomorphic pieces by a
    diagonal piece  P = P_1 + sigma_2 P_2 + ...,  sigma_i in Out(alg);  x = sum of the x's.'''
    classes = {}
    for i, p in enumerate(pieces):
        classes.setdefault(p[0], []).append(i)
    groups = [idx for idx in classes.values() if len(idx) > 1]
    if not groups:
        return []
    out = []
    for combo in itr.product(*[list(_set_partitions(idx)) for idx in groups]):
        blocks = [b for part in combo for b in part if len(b) > 1]
        if not blocks:
            continue
        twist_choices = [list(itr.product(_lie(pieces[b[0]][0])['out'], repeat=len(b) - 1)) for b in blocks]
        for twists in itr.product(*twist_choices):
            merged, absorbed = {}, set()
            for block, tw in zip(blocks, twists):
                alg, P, x, _ = pieces[block[0]]
                for f, sigma in zip(block[1:], tw):
                    P = P + sigma * pieces[f][1]
                    x += pieces[f][2]
                merged[block[0]] = _make_piece(alg, P, x)
                absorbed.update(block[1:])
            out.append(tuple(merged.get(i, pieces[i]) for i in range(len(pieces)) if i not in absorbed))
    return out


def _build_embeddings(alg, maximal, emb):
    '''All proper nested embeddings of `alg` (incl. diagonal merges), built from its maximal embeddings and the
    already known embeddings `emb` of the algebras of smaller dimension, by MULTIPLYING projection matrices.'''
    found = {}
    for m in maximal[alg]:
        option_lists = []
        for (alg_j, P_j, x_j, _) in m:
            composed = []
            for opt in [_identity_embedding(alg_j)] + list(emb[alg_j]):
                composed.append(tuple(_make_piece(a2, Q * P_j, x2 * x_j) for (a2, Q, x2, _) in opt))
            option_lists.append(composed)
        for combo in itr.product(*option_lists):
            pieces = tuple(p for opt in combo for p in opt)
            for e in (pieces,) + tuple(_merge_variants(pieces)):
                key = _embedding_key(e)
                if key not in found:
                    found[key] = e
    return list(found.values())


def _build_subs(alg, emb):
    '''SUBS[alg]: signature -> list of selections (tuples of pieces sorted by (alg, x, key)).
    A selection is any sub-collection of the pieces of one embedding (the empty selection has signature ()).'''
    subs = {(): [()]}
    seen = {()}
    for e in list(emb[alg]) + [_identity_embedding(alg)]:
        pieces = sorted(e, key=lambda p: (p[0], p[2], p[3]))
        n = len(pieces)
        for size in range(1, n + 1):
            for idx in itr.combinations(range(n), size):
                sel = tuple(pieces[i] for i in idx)
                key = tuple(p[3] for p in sel)
                if key in seen:
                    continue
                seen.add(key)
                subs.setdefault(tuple((p[0], p[2]) for p in sel), []).append(sel)
    return subs


# -----------------------------------------------------------------------------
#  SageMath part: maximal embeddings of every simple algebra, as projection matrices
# -----------------------------------------------------------------------------
def _index(P, alg_G, alg_H):
    F = P * _lie(alg_G)['form'] * P.transpose()
    FH = _lie(alg_H)['form']
    x = F[0, 0] / FH[0, 0]
    if F != x * FH or x.denominator() != 1:
        raise ValueError("There is no well-defined, integral embedding index (%s in %s)." % (alg_H, alg_G))
    return int(x)


def _maximal_embeddings_of(alg):
    '''All maximal embeddings of the simple algebra `alg` (list of tuples of pieces), via .maximal_subgroups()
    and .describe() (through weight_projection).  Factors are renamed to canonical names.'''
    ct = CartanType(alg)
    if alg == 'A1':
        return []
    if alg == 'C2':      # as in your find_subalg, rank 2 is treated explicitly
        iso = branching_rule("C1", "A1", "isomorphic")
        rules = [branching_rule("C2", "A1", "symmetric_power"),
                 branching_rule("C2", "C1xC1", "orthogonal_sum") * branching_rule("C1xC1", "A1xA1", [iso, iso])]
    else:
        f = io.StringIO()
        with redirect_stdout(f):
            WeylCharacterRing(ct).maximal_subgroups()
        rules = []
        for line in f.getvalue().strip().split('\n'):
            if not line.strip():
                continue
            rules.append(correct_branching(eval(line.split(':', 1)[1])))
    result, seen = [], set()
    for b_rule in rules:
        pieces = []
        for sub, P in weight_projection(b_rule):
            sub_c, R = _canonical_type(sub)
            P = R * P
            pieces.append(_make_piece(sub_c, P, _index(P, alg, sub_c)))
        key = _embedding_key(pieces)
        if key not in seen:
            seen.add(key)
            result.append(tuple(pieces))
    return result


_maximal_embeddings_parallel = parallel(_maximal_embeddings_of)
_build_subs_parallel = parallel(lambda alg, emb: _build_subs(alg, emb))


def build_tables(path='coset_tables.sobj', verbose=True):
    '''Compile the tables (slow, do it once).  1) maximal embeddings of every simple algebra of rank <= 8,
    2) nested embeddings by matrix multiplication (in order of increasing dimension), 3) selections by signature.'''
    global TABLES
    maximal = {}
    for (args, kw), out in _maximal_embeddings_parallel([((alg,), {}) for alg in SIMPLE_ALGEBRAS]):
        maximal[args[0]] = out
        if verbose:
            print('maximal embeddings of %s: %d' % (args[0], len(out)))
    emb = {}
    for alg in sorted(SIMPLE_ALGEBRAS, key=lambda a: _lie(a)['dim']):
        emb[alg] = _build_embeddings(alg, maximal, emb)
        if verbose:
            print('%s: %d nested embeddings' % (alg, len(emb[alg])))
    subs = {}
    for (args, kw), out in _build_subs_parallel([((alg, emb), {}) for alg in SIMPLE_ALGEBRAS]):
        subs[args[0]] = out
        if verbose:
            print('%s: %d signatures, %d selections' % (args[0], len(out), sum(len(v) for v in out.values())))
    TABLES = dict(MAXIMAL=maximal, EMB=emb, SUBS=subs)
    save(TABLES, path)
    return TABLES


def load_tables(path='coset_tables.sobj'):
    global TABLES
    TABLES = load(path)
    return TABLES


# -----------------------------------------------------------------------------
#  central charges and the level equation
# -----------------------------------------------------------------------------
def _cG(alg, K):
    '''c(alg, K) for numpy arrays K'''
    d = _lie(alg)
    return d['dim'] * K / (K + d['dcox'])


def _cG_exact(alg, K):
    d = _lie(alg)
    return _Q(d['dim'] * K, K + d['dcox'])


def _exact_c(numerator, structure, k):
    c = sum((_cG_exact(G, k[a]) for a, G in enumerate(numerator)), _Q(0))
    for alg, xv in structure:
        c -= _cG_exact(alg, sum(xv[a] * k[a] for a in range(len(k))))
    return c


def _poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            out[i + j] += u * v
    return out


def _poly_add(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def _integer_roots(coeffs):
    '''integer roots of the polynomial with integer coefficients (lowest degree first); None if it is zero'''
    R = PolynomialRing(ZZ, 'k')
    pol = R(coeffs)
    if pol == 0:
        return None
    return [int(r) for r, _ in pol.roots(ring=ZZ)]


def _solve_single(G, structure, target):
    '''exact solutions k >= 1 of  c(G,k) - sum_j c(alg_j, x_j k) = target  (single numerator factor)'''
    terms = [(1, _lie(G)['dim'], _lie(G)['dcox'], 1)] + \
            [(-1, _lie(alg)['dim'], _lie(alg)['dcox'], xv[0]) for alg, xv in structure]
    denoms = [[h, x] for (_, _, h, x) in terms]                  # x k + h  as [h, x]
    pol = [0]
    for i, (eps, d, h, x) in enumerate(terms):
        term = [0, eps * d * x * target.denominator]             # eps d x k * q
        for j, den in enumerate(denoms):
            if j != i:
                term = _poly_mul(term, den)
        pol = _poly_add(pol, term)
    full = [1]
    for den in denoms:
        full = _poly_mul(full, den)
    pol = _poly_add(pol, [-target.numerator * v for v in full])
    roots = _integer_roots(pol)
    if roots is None:
        return []                                                # identically zero: not expected for target > 0
    return sorted((k,) for k in roots if k >= 1)


_GRID_LIMIT = 4000000


def _solve_grid(numerator, structure, allowed, target):
    '''solutions of the level equation with k_a in allowed[a] (integer arrays)'''
    tf = float(target)
    r = len(numerator)
    sols = []
    first = allowed[0]
    inner = int(np.prod([len(a) for a in allowed[1:]])) if r > 1 else 1
    step = max(1, _GRID_LIMIT // max(1, inner))
    for s in range(0, len(first), step):
        axes = [first[s:s + step]] + list(allowed[1:])
        grids = np.meshgrid(*[a.astype(float) for a in axes], indexing='ij')
        F = sum(_cG(G, grids[a]) for a, G in enumerate(numerator))
        for alg, xv in structure:
            K = sum(xv[a] * grids[a] for a in range(r) if xv[a])
            F = F - _cG(alg, K)
        for idx in np.argwhere(np.abs(F - tf) < _TOL):
            k = tuple(int(axes[a][idx[a]]) for a in range(r))
            if _exact_c(numerator, structure, k) == target:
                sols.append(k)
    return sorted(sols)


# -----------------------------------------------------------------------------
#  signature tables used for the pruning (r >= 2)
#    c_a^sig(k) = c(G,k) - sum_{(alg,x) in sig} c(alg, x k)   >= 0   (coset of G by a subalgebra)
#    and, by concavity of c(alg, K) in K, for any structure obtained from sigs (sig_1..sig_r):
#         c_total(k)  >=  sum_a c_a^{sig_a}(k_a)
# -----------------------------------------------------------------------------
_SIGTABLE = {}


def _sigtable(G, cap):
    key = (G, cap)
    if key not in _SIGTABLE:
        ks = np.arange(1, cap + 1, dtype=float)
        base = _cG(G, ks)
        sigs = list(TABLES['SUBS'][G].keys())
        carr = np.array([base - sum((_cG(a2, x * ks) for a2, x in sig), np.zeros(cap)) for sig in sigs])
        minc = carr.min(axis=1)
        order = np.argsort(minc, kind='stable')
        _SIGTABLE[key] = ([sigs[i] for i in order], carr[order], minc[order])
    return _SIGTABLE[key]


def _sig_tuples(numerator, tf, cap):
    '''all tuples of signature indices (one per numerator factor) that are not excluded by the lower bound;
    identical numerator factors are taken in non-decreasing order of the signature index'''
    r = len(numerator)
    tabs = [_sigtable(G, cap) for G in numerator]
    suffix = [0.0] * (r + 1)
    for a in range(r - 1, -1, -1):
        suffix[a] = suffix[a + 1] + float(tabs[a][2][0])

    def rec(a, chosen, partial):
        if a == r:
            yield tuple(chosen)
            return
        start = chosen[-1] if (a > 0 and numerator[a] == numerator[a - 1]) else 0
        minc = tabs[a][2]
        for i in range(start, len(minc)):
            if partial + float(minc[i]) + suffix[a + 1] > tf + _TOL:
                break                                            # minc is sorted
            for t in rec(a + 1, chosen + [i], partial + float(minc[i])):
                yield t
    return tabs, rec(0, [], 0.0)


# -----------------------------------------------------------------------------
#  merging pieces of different numerator factors
# -----------------------------------------------------------------------------
def _cross_partitions(items):
    '''set partitions of items = [(index, origin), ...] into blocks whose members have pairwise different origins'''
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for part in _cross_partitions(rest):
        yield [[first]] + part
        for i, block in enumerate(part):
            if all(first[1] != member[1] for member in block):
                yield part[:i] + [[first] + block] + part[i + 1:]


def _merge_patterns(sigs):
    '''sigs: one signature per numerator factor.  Returns (flat, patterns): flat = [(alg, x, origin)] lists the
    pieces; each pattern is (structure, blocks) with blocks = lists of indices into flat and
    structure = sorted tuple of (alg, x-vector).'''
    r = len(sigs)
    flat = [(alg, x, a) for a, sig in enumerate(sigs) for (alg, x) in sig]
    by_alg = {}
    for i, (alg, x, a) in enumerate(flat):
        by_alg.setdefault(alg, []).append((i, a))
    algs = sorted(by_alg)
    patterns = []
    for combo in itr.product(*[list(_cross_partitions(by_alg[alg])) for alg in algs]):
        blocks = [[it[0] for it in block] for part in combo for block in part]
        structure = []
        for block in blocks:
            xv = [0] * r
            for i in block:
                xv[flat[i][2]] += flat[i][1]
            structure.append((flat[block[0]][0], tuple(xv)))
        patterns.append((tuple(sorted(structure)), blocks))
    return flat, patterns


# -----------------------------------------------------------------------------
#  canonical form of a result  (permutations of isomorphic numerator factors, outer automorphisms)
# -----------------------------------------------------------------------------
_OUT_NP = {}


def _out_np(alg):
    if alg not in _OUT_NP:
        _OUT_NP[alg] = [np.array([[int(v) for v in row] for row in M.rows()], dtype=np.int64)
                        for M in _lie(alg)['out']]
    return _OUT_NP[alg]


def _symmetry_group(numerator):
    '''list of (perm, B): new numerator position i is the old position perm[i] relabelled by an outer
    automorphism; B is the matrix with  P_new = P_old * B  on the concatenated Dynkin labels.'''
    r = len(numerator)
    ranks = [_lie(G)['rank'] for G in numerator]
    runs, i = [], 0
    while i < r:
        j = i
        while j < r and numerator[j] == numerator[i]:
            j += 1
        runs.append(list(range(i, j)))
        i = j
    offs = [sum(ranks[:a]) for a in range(r)]
    total = sum(ranks)
    perms = [[0] * r]
    for run in runs:
        perms = [dict(zip(run, p)) for p in itr.permutations(run)] and [
            {**base, **dict(zip(run, p))} if isinstance(base, dict) else dict(zip(run, p))
            for base in ([{}] if perms == [[0] * r] else perms) for p in itr.permutations(run)]
    group = []
    for perm in perms:
        for taus in itr.product(*[_out_np(G) for G in numerator]):
            B = np.zeros((total, total), dtype=np.int64)
            for i in range(r):
                src = perm[i]
                B[offs[src]:offs[src] + ranks[src], offs[i]:offs[i] + ranks[i]] = taus[i].T
            group.append(([perm[i] for i in range(r)], B))
    return group


def _canonical(numerator, levels, dens, group):
    '''dens: list of (alg, level, P as numpy array).  Returns (key, levels', dens') minimal over the symmetry group.'''
    best = None
    for perm, B in group:
        lv = tuple(levels[perm[i]] for i in range(len(levels)))
        items = []
        for alg, K, P in dens:
            P2 = P @ B
            cand = min((M @ P2 for M in _out_np(alg)), key=lambda Z: Z.tobytes())
            items.append((alg, K, cand))
        items.sort(key=lambda t: (t[0], t[1], t[2].tobytes()))
        key = (lv, tuple((a, K, P.tobytes()) for a, K, P in items))
        if best is None or key < best[0]:
            best = (key, lv, items)
    return best


# -----------------------------------------------------------------------------
#  everything for one numerator
# -----------------------------------------------------------------------------
def _default_cap(r):
    return {2: 120, 3: 40, 4: 20}.get(r, 12)


def _process_numerator(numerator, target_c, max_level=None):
    '''All cosets with this numerator (tuple of simple algebras).  Returns (entries, truncated) where
    truncated says that for r >= 2 the level search touched max_level (solutions beyond it cannot be excluded).'''
    numerator = tuple(numerator)
    target = _frac(target_c)
    tf = float(target)
    r = len(numerator)
    ranks = [_lie(G)['rank'] for G in numerator]
    offsets = [sum(ranks[:a]) for a in range(r)]
    total_rank = sum(ranks)
    cap = max_level or _default_cap(r)
    subs = [TABLES['SUBS'][G] for G in numerator]
    group = _symmetry_group(numerator)
    cache, truncated, raw = {}, False, {}

    if r == 1:
        tabs = None
        leaves = (((sig,), None) for sig in subs[0])
    else:
        tabs, it = _sig_tuples(numerator, tf, cap)
        leaves = ((tuple(tabs[a][0][i] for a, i in enumerate(idx)), idx) for idx in it)

    for sigs, idx in leaves:
        flat, patterns = _merge_patterns(sigs)
        allowed = None
        if r > 1:
            mincs = [float(tabs[a][2][i]) for a, i in enumerate(idx)]
            total_min = sum(mincs)
            allowed = [np.flatnonzero(tabs[a][1][i] <= tf - (total_min - mincs[a]) + _TOL) + 1 for a, i in enumerate(idx)]
            if any(len(al) == 0 for al in allowed):
                continue
            if any(int(al[-1]) == cap for al in allowed):
                truncated = True
        solved = []
        for structure, blocks in patterns:
            if structure not in cache:
                cache[structure] = _solve_single(numerator[0], structure, target) if r == 1 else \
                    _solve_grid(numerator, structure, allowed, target)
            if cache[structure]:
                solved.append((structure, blocks))
        if not solved:
            continue
        # ---- build the actual embeddings for this choice of signatures
        for combo in itr.product(*[subs[a][sigs[a]] for a in range(r)]):
            padded = []
            for a, sel in enumerate(combo):
                for p in sel:
                    M = zero_matrix(ZZ, _lie(p[0])['rank'], total_rank)
                    M.set_block(0, offsets[a], p[1])
                    padded.append(M)
            for structure, blocks in solved:
                twist_choices = [list(itr.product(_lie(flat[b[0]][0])['out'], repeat=len(b) - 1)) for b in blocks]
                for twists in itr.product(*twist_choices):
                    dens = []
                    for block, tw in zip(blocks, twists):
                        P = padded[block[0]]
                        for f, sigma in zip(block[1:], tw):
                            P = P + sigma * padded[f]
                        dens.append((flat[block[0]][0], block, P))
                    mats = [(alg, np.array([[int(v) for v in row] for row in P.rows()], dtype=np.int64))
                            for alg, _, P in dens]
                    for k in cache[structure]:
                        levels = [(alg, sum(flat[i][1] * k[flat[i][2]] for i in block)) for alg, block, _ in dens]
                        canon = _canonical(numerator, k, [(alg, K, M) for (alg, K), (_, M) in zip(levels, mats)], group)
                        raw[canon[0]] = canon

    entries = []
    for key in sorted(raw):
        _, lv, items = raw[key]
        name = ' x '.join('%s_%d' % (G, lv[a]) for a, G in enumerate(numerator))
        if items:
            name += ' / ' + ' x '.join('%s_%d' % (alg, K) for alg, K, _ in items)
        entries.append([name, [(G, int(lv[a])) for a, G in enumerate(numerator)],
                        [(alg, int(K)) for alg, K, _ in items],
                        [(alg, matrix(ZZ, P.tolist())) for alg, _, P in items]])
    return entries, truncated


_process_numerator_parallel = parallel(_process_numerator)


# -----------------------------------------------------------------------------
#  MAIN FUNCTION
# -----------------------------------------------------------------------------
def find_cosets(target_c, max_numerator_factors, max_level=None, ncpus=None, verbose=True):
    '''
    All WZW cosets (G_1 x ... x G_r) / H with central charge target_c, where the numerator has between 1 and
    max_numerator_factors simple factors (rank <= 8) and H is a semisimple subalgebra (possibly empty: pure
    WZW models), embedded in any possible way (including diagonal embeddings).

    max_level : for numerators with r >= 2 factors the levels are searched in 1..max_level (default 120, 40, 20,
                12 for r = 2, 3, 4, >= 5); for r = 1 the level equation is solved exactly.  If the search
                touches max_level a message is printed.
    ncpus     : number of processes for @parallel (default: all cores)
    Returns a list of entries  [name, [(num, level)], [(den, level)], [(den, P)]]  (see top of the file).
    '''
    if not TABLES:
        raise RuntimeError("Tables not loaded: run build_tables() once, then load_tables().")
    jobs = []
    for r in range(1, max_numerator_factors + 1):
        for numerator in itr.combinations_with_replacement(SIMPLE_ALGEBRAS, r):
            jobs.append(((numerator, target_c, max_level), {}))
    runner = parallel(ncpus=ncpus)(_process_numerator) if ncpus else _process_numerator_parallel
    cosets, truncated = [], []
    for (args, kw), out in runner(jobs):
        if not isinstance(out, tuple):                           # a failed job comes back as a string
            print('numerator %s failed: %s' % (args[0], out))
            continue
        entries, trunc = out
        cosets.extend(entries)
        if trunc:
            truncated.append(args[0])
        if verbose and entries:
            print('%s: %d cosets' % (' x '.join(args[0]), len(entries)))
    if truncated:
        print('NOTE: the level search reached max_level for %d numerators (e.g. %s); '
              'solutions with larger levels cannot be excluded there.' % (len(truncated), ' x '.join(truncated[0])))
    return cosets


def to_single_numerator_format(coset):
    '''[name, (num_alg, level), [(den_alg, level)], [(den_alg, P)]]  -- the format of your single-numerator code'''
    name, nums, dens, projs = coset
    if len(nums) != 1:
        raise ValueError("more than one numerator factor")
    return [name, nums[0], dens, projs]
