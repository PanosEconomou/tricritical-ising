import itertools
import os
import io
from contextlib import redirect_stdout
from collections import Counter, defaultdict, deque
from dataclasses import dataclass
from functools import lru_cache,cache

from sage.combinat.root_system.branching_rules import maximal_subgroups

# Number of processes to use for parallel computations
# First is most accurate for Linux systems second is for
# Mac or Windows plebians
try:
    NUM_PROCESSES = len(os.sched_getaffinity(0))
except AttributeError:
    NUM_PROCESSES = os.cpu_count() or 1

SIMPLE_LIE_FAMILIES = (
    ("A", 1, None),
    ("B", 3, None),
    ("C", 2, None),
    ("D", 4, None),
    ("E", 6, 8),
    ("F", 4, 4),
    ("G", 2, 2),
)


@dataclass(frozen=True, order=True)
class FactorEmbedding:
    """An embedding of a single simple Lie algebra factor."""

    cartan_type: str
    dynkin_index: object
    projection_matrix: object


@dataclass
class Embedding:
    """An embedding of a semisimple Lie algebra represented by its sorted simple factors."""

    factors: tuple
    projection_matrix: object = None

    @property
    def num_factors(self):
        """Return the number of simple factors in the embedded algebra."""
        return len(self.factors)

    @property
    def factor_counter(self):
        """Return a Counter of (cartan_type, projection_matrix) pairs."""
        return Counter((factor.cartan_type, factor.projection_matrix) for factor in self.factors)

    @property
    def exact_key(self):
        """Return a hashable exact key identifying the embedded factors."""
        return tuple((factor.cartan_type, factor.projection_matrix) for factor in self.factors)


def _make_embedding(factors):
    """Construct an Embedding with canonically sorted factors."""
    return Embedding(factors=tuple(sorted(factors)))


def _split_cartan_type(cartan_type):
    """Split a Cartan type into its list of simple Cartan type strings."""
    if isinstance(cartan_type, str):
        return cartan_type.split("x")
    parsed_type = CartanType(cartan_type)
    if parsed_type.is_irreducible():
        return [f"{parsed_type[0]}{parsed_type[1]}"]
    return [f"{component[0]}{component[1]}" for component in parsed_type.component_types()]


def _cartan_type_to_str(cartan_type):
    """Normalize a CartanType or string into a canonical 'x'-joined string."""
    if isinstance(cartan_type, str):
        return cartan_type
    return "x".join(_split_cartan_type(cartan_type))


def _simple_algebra_dimension(cartan_type_str):
    """Return the dimension of a simple Lie algebra given its Cartan type string."""
    letter = cartan_type_str[0]
    rank = int(cartan_type_str[1:])
    if letter == "A":
        return rank * (rank + 2)
    if letter in ("B", "C"):
        return rank * (2 * rank + 1)
    if letter == "D":
        return rank * (2 * rank - 1)
    if letter == "E":
        return {6: 78, 7: 133, 8: 248}[rank]
    if letter == "F":
        return 52
    if letter == "G":
        return 14
    raise ValueError(f"Unsupported simple Cartan type: {cartan_type_str}")


@lru_cache(maxsize=None)
def _cartan_matrix_and_rank(cartan_type_str):
    """Return the cached Cartan matrix and rank for a Cartan type."""
    cartan_type = CartanType(cartan_type_str)
    cartan_matrix = CartanMatrix(cartan_type)
    return cartan_matrix, cartan_type.rank()


@lru_cache(maxsize=None)
def _dual_weyl_vector(cartan_type_str):
    """Return the cached dual Weyl vector for a Cartan type."""
    cartan_matrix, rank = _cartan_matrix_and_rank(cartan_type_str)
    return vector(ZZ, [1] * rank) * cartan_matrix.inverse()


@lru_cache(maxsize=None)
def _coroot_form(cartan_type_str):
    """Return the cached symmetrized dual Cartan matrix for a Cartan type."""
    cartan_matrix, _ = _cartan_matrix_and_rank(cartan_type_str)
    return cartan_matrix.dual().symmetrized_matrix()


@lru_cache(maxsize=None)
def _dynkin_automorphism_tuples(cartan_type_str):
    """Return all Dynkin diagram automorphisms as 0-indexed index tuples."""
    cartan_type = CartanType(cartan_type_str)
    index_set = list(cartan_type.index_set())
    position = {vertex: idx for idx, vertex in enumerate(index_set)}
    aut_group = DynkinDiagram(cartan_type).automorphism_group(edge_labels=True)
    return tuple(
        tuple(position[perm(vertex)] for vertex in index_set)
        for perm in aut_group
    )


@cache
def _get_branching_corrections():
    """Return a lookup map from ambient type to known erroneous SageMath branching rules and fixes."""
    return {
        "B5": (
            branching_rule("B5", "D2xB3", "extended")
            * branching_rule("D2xB3", "A1xA2xB3", [branching_rule("D2", "A1xA1", "isomorphic"), "identity"]),
            branching_rule("B5", "D2xB3", "extended")
            * branching_rule("D2xB3", "A1xA1xB3", [branching_rule("D2", "A1xA1", "isomorphic"), "identity"]),
        ),
        "C4": (
            branching_rule("C4", "C1xC3", "orthogonal_sum")
            * branching_rule("C1xC3", "A1xA3", [branching_rule("C1", "A1", "isomorphic"), "identity"]),
            branching_rule("C4", "C1xC3", "orthogonal_sum")
            * branching_rule("C1xC3", "A1xC3", [branching_rule("C1", "A1", "isomorphic"), "identity"]),
        ),
        "D5": (
            branching_rule("D5", "B1xB3", "orthogonal_sum")
            * branching_rule("B1xB3", "A1xA3", [branching_rule("B1", "A1", "isomorphic"), "identity"]),
            branching_rule("D5", "B1xB3", "orthogonal_sum")
            * branching_rule("B1xB3", "A1xB3", [branching_rule("B1", "A1", "isomorphic"), "identity"]),
        ),
        "D6": (
            branching_rule("D6", "C1xC3", "tensor")
            * branching_rule("C1xC3", "A1xA3", [branching_rule("C1", "A1", "isomorphic"), "identity"]),
            branching_rule("D6", "C1xC3", "tensor")
            * branching_rule("C1xC3", "A1xC3", [branching_rule("C1", "A1", "isomorphic"), "identity"]),
        ),
    }


def get_simple_Lie_algebras(max_rank):
    """Return a list of all simple Lie algebra Cartan type strings up to max_rank."""
    simple_algebras = []
    for letter, min_rank, max_cap in SIMPLE_LIE_FAMILIES:
        upper_rank = max_rank if max_cap is None else min(max_cap, max_rank)
        for rank in range(min_rank, upper_rank + 1):
            simple_algebras.append(f"{letter}{rank}")
    return simple_algebras


def canonicalise_projection_matrix(alg, emb_alg, projection_matrix):
    """Return an equivalent projection matrix in canonical Weyl-chamber form."""
    alg_str = _cartan_type_to_str(alg)
    emb_alg_str = _cartan_type_to_str(emb_alg)
    cartan_matrix, rank = _cartan_matrix_and_rank(alg_str)
    emb_cartan_matrix, emb_rank = _cartan_matrix_and_rank(emb_alg_str)

    if projection_matrix.nrows() != emb_rank:
        raise ValueError("Number of rows of the projection matrix must align with the rank of the embedded algebra.")
    if projection_matrix.ncols() != rank:
        raise ValueError("Number of columns of the projection matrix must align with the rank of the algebra.")

    dual_emb_weyl_vector = _dual_weyl_vector(emb_alg_str)
    weyl_vector = vector(ZZ, [1] * rank)
    proj_matrix = matrix(ZZ, projection_matrix)

    changed = True
    while changed:
        changed = False

        # Act with the Weyl group of the embedded algebra
        projected_weyl_vector = proj_matrix * weyl_vector
        for row_index in range(emb_rank):
            if projected_weyl_vector[row_index] < 0:
                proj_matrix -= emb_cartan_matrix.column(row_index).outer_product(proj_matrix.row(row_index))
                changed = True
                break
        if changed:
            continue

        # Act with the Weyl group of the ambient algebra
        projected_dual_emb_weyl_vector = (dual_emb_weyl_vector * proj_matrix) * cartan_matrix
        for col_index in range(rank):
            if projected_dual_emb_weyl_vector[col_index] < 0:
                delta_column = proj_matrix * cartan_matrix.column(col_index)
                for row_index in range(emb_rank):
                    proj_matrix[row_index, col_index] -= delta_column[row_index]
                changed = True
                break

    proj_matrix.set_immutable()
    return proj_matrix


def weight_projection_matrices(b_rule):
    '''
    Function to get the weight lattice projection matrix from the branching rule.
    Input: b_rule (branching rule object) - The branching rule in question
    Output: proj_matrices (list) - 
    '''
    # Get the description as a string
    f = io.StringIO()
    with redirect_stdout(f):
        b_rule.describe(verbose=True)
    b_d = f.getvalue().strip()
    # Now build the dictionary by looping through the lines of the description
    # We extract the relevant information about fundamental weight restrictions
    weight_section = False
    proj_matrices = [] 
    for line in b_d.split('\n')+[""]:
        if weight_section and line.strip()=="":
            weight_section=False
            proj_matrices.append((subalg, canonicalise_projection_matrix(b_rule.Rtype(),subalg,matrix(ZZ,proj_mat).T)))
        if weight_section:
            proj_mat += [eval(line.split(" => ")[1].replace(' ',''))]
        if "fundamental weight restrictions" in line:
            weight_section = True
            subalg = line.split(" => ")[1].strip()[:2]
            proj_mat = []

    return proj_matrices


def correct_branching(rule):
    """Return a corrected branching rule for known erroneous SageMath branching rules."""
    ambient_type_str = _cartan_type_to_str(rule.Rtype())
    correction = _get_branching_corrections().get(ambient_type_str)
    if correction is not None:
        buggy_rule, fixed_rule = correction
        if rule == buggy_rule:
            return fixed_rule
    return rule


def dynkin_index(cartan_type, embedded_cartan_type, projection_matrix):
    """Compute the Dynkin index of an embedding of one simple Lie algebra into another."""
    coroot_form = _coroot_form(_cartan_type_to_str(cartan_type))
    embedded_coroot_form = _coroot_form(_cartan_type_to_str(embedded_cartan_type))
    projected_coroot_form = projection_matrix * coroot_form * projection_matrix.T
    # Raises an error if the Dynkin index is not integral
    index = ZZ(projected_coroot_form[0, 0] / embedded_coroot_form[0, 0])
    if projected_coroot_form != index * embedded_coroot_form:
        raise ValueError(
            f"There is no well-defined Dynkin index for the embedding of "
            f"{embedded_cartan_type} into {cartan_type} with the "
            f"weight-space projection matrix {projection_matrix}!"
        )
    return index


def get_maximal_embeddings(cartan_type):
    """Find all maximal subalgebra embeddings of a simple Lie algebra of rank at most eight."""
    cartan_type = CartanType(cartan_type)
    if cartan_type.rank() == 1:
        return []

    maximal_subalgebras = []
    rules_dict = maximal_subgroups(cartan_type, mode="get_rule")

    for rule_or_rules in rules_dict.values():
        rules = (
            rule_or_rules
            if isinstance(rule_or_rules, (list, tuple))
            else [rule_or_rules]
        )
        for rule in rules:
            rule = correct_branching(rule)
            subalgebra_types = _split_cartan_type(rule.Stype())

            # Normalize all B2 factors to C2
            for index, sub_type in enumerate(subalgebra_types):
                if sub_type == "B2":
                    iso_rule = branching_rule("B2", "C2", "isomorphic")
                    if len(subalgebra_types) == 1:
                        rule = rule * iso_rule
                    else:
                        custom_rule = (
                            ["identity"] * index
                            + [iso_rule]
                            + ["identity"] * (len(subalgebra_types) - index - 1)
                        )
                        updated_types = subalgebra_types.copy()
                        updated_types[index] = "C2"
                        rule = rule * branching_rule(
                            "x".join(subalgebra_types),
                            "x".join(updated_types),
                            custom_rule,
                        )
                    subalgebra_types[index] = "C2"

            all_subalgebras_str = "x".join(subalgebra_types)

            # Add distinct outer automorphic representations for all even-rank D factors
            rule_list = [rule]
            for index, sub_type in enumerate(subalgebra_types):
                sub_rank = int(sub_type[1:])
                if sub_type[0] != "D" or sub_rank % 2 != 0:
                    continue

                aut_factor_rule = branching_rule(sub_type, sub_type, "automorphic")
                if len(subalgebra_types) == 1:
                    automorphic_rule = aut_factor_rule
                else:
                    custom_rule = (
                        ["identity"] * index
                        + [aut_factor_rule]
                        + ["identity"] * (len(subalgebra_types) - index - 1)
                    )
                    automorphic_rule = branching_rule(
                        all_subalgebras_str, all_subalgebras_str, custom_rule
                    )

                if sub_rank == 4:
                    tri_factor_rule = branching_rule("D4", "D4", "triality")
                    if len(subalgebra_types) == 1:
                        triality_rule = tri_factor_rule
                    else:
                        custom_rule = (
                            ["identity"] * index
                            + [tri_factor_rule]
                            + ["identity"] * (len(subalgebra_types) - index - 1)
                        )
                        triality_rule = branching_rule(
                            all_subalgebras_str, all_subalgebras_str, custom_rule
                        )

                expanded_rules = []
                for existing_rule in rule_list:
                    aut_rule = existing_rule * automorphic_rule
                    expanded_rules.append(existing_rule)
                    expanded_rules.append(aut_rule)
                    if sub_rank == 4:
                        expanded_rules.append(existing_rule * triality_rule)
                        expanded_rules.append(
                            existing_rule * triality_rule * triality_rule
                        )
                        expanded_rules.append(aut_rule * triality_rule)
                        expanded_rules.append(
                            aut_rule * triality_rule * triality_rule
                        )
                rule_list = expanded_rules

            for this_rule in rule_list:
                factors = [
                    FactorEmbedding(
                        cartan_type=embedded_type,
                        dynkin_index=dynkin_index(
                            cartan_type, embedded_type, proj_matrix
                        ),
                        projection_matrix=proj_matrix,
                    )
                    for embedded_type, proj_matrix in weight_projection_matrices(
                        this_rule
                    )
                ]
                maximal_subalgebras.append(_make_embedding(factors))

    return maximal_subalgebras


def prune_subsumed_embeddings(embeddings):
    """Return the maximal embeddings under factor-multiset inclusion, removing duplicates and sub-embeddings."""
    unique_by_key = {}
    for embedding in embeddings:
        key = embedding.exact_key
        if key not in unique_by_key:
            unique_by_key[key] = embedding

    sorted_embeddings = sorted(
        unique_by_key.values(),
        key=lambda embedding: embedding.num_factors,
        reverse=True,
    )

    kept_embeddings = []
    kept_counters = []
    for candidate in sorted_embeddings:
        candidate_counter = candidate.factor_counter
        if any(candidate_counter <= existing_counter for existing_counter in kept_counters):
            continue
        kept_embeddings.append(candidate)
        kept_counters.append(candidate_counter)

    return kept_embeddings


def total_projection_matrix(cartan_type, factors):
    """Compute the canonical stacked projection matrix minimized over outer automorphisms of both algebras."""
    ambient_type_str = _cartan_type_to_str(cartan_type)
    _, ambient_rank = _cartan_matrix_and_rank(ambient_type_str)

    if not factors:
        empty_matrix = matrix(ZZ, 0, ambient_rank)
        empty_matrix.set_immutable()
        return empty_matrix

    factors_by_type = defaultdict(list)
    for factor in factors:
        rows = tuple(tuple(int(entry) for entry in row) for row in factor.projection_matrix.rows())
        factors_by_type[factor.cartan_type].append(rows)

    grouped_factors = [
        (factor_type, _dynkin_automorphism_tuples(factor_type), factors_by_type[factor_type])
        for factor_type in sorted(factors_by_type)
    ]

    ambient_col_perms = _dynkin_automorphism_tuples(ambient_type_str)
    best_rows = None

    for col_perm in ambient_col_perms:
        candidate_rows = []
        is_worse = False
        for _, row_perms, factor_matrices in grouped_factors:
            canonical_blocks = []
            for factor_rows in factor_matrices:
                col_permuted = tuple(tuple(row[col] for col in col_perm) for row in factor_rows)
                if len(row_perms) == 1:
                    canonical_blocks.append(col_permuted)
                else:
                    canonical_blocks.append(
                        min(tuple(col_permuted[row] for row in row_perm) for row_perm in row_perms)
                    )
            canonical_blocks.sort()
            for block in canonical_blocks:
                candidate_rows.extend(block)
            if best_rows is not None and candidate_rows > best_rows[:len(candidate_rows)]:
                is_worse = True
                break

        if not is_worse and (best_rows is None or candidate_rows < best_rows):
            best_rows = candidate_rows

    canonical_matrix = matrix(ZZ, best_rows)
    canonical_matrix.set_immutable()
    return canonical_matrix


def _automorphism_invariant_signature(cartan_type_str, embedding):
    """Compute a fast signature invariant under outer automorphisms of the ambient and embedded algebras."""
    ambient_factors = _split_cartan_type(cartan_type_str)
    is_semisimple = len(ambient_factors) > 1
    ambient_rank = sum(int(factor[1:]) for factor in ambient_factors)

    if is_semisimple:
        indices_by_ambient_type = defaultdict(list)
        for index, ambient_factor in enumerate(ambient_factors):
            indices_by_ambient_type[ambient_factor].append(index)
        ambient_groups = tuple(
            tuple(indices_by_ambient_type[key])
            for key in sorted(indices_by_ambient_type)
        )
    else:
        ambient_groups = None

    factor_signatures = []
    col_sums = [0] * ambient_rank

    for factor in embedding.factors:
        if is_semisimple:
            dynkin_sig = tuple(
                tuple(sorted(int(factor.dynkin_index[idx]) for idx in group))
                for group in ambient_groups
            )
        else:
            dynkin_val = factor.dynkin_index
            dynkin_sig = int(dynkin_val[0]) if hasattr(dynkin_val, "__len__") else int(dynkin_val)

        rows = factor.projection_matrix.rows()
        row_sums = tuple(sorted(sum(int(entry) for entry in row) for row in rows))
        entries = tuple(sorted(int(entry) for row in rows for entry in row))
        for row in rows:
            for col_index, entry in enumerate(row):
                col_sums[col_index] += int(entry)

        factor_signatures.append((factor.cartan_type, dynkin_sig, row_sums, entries))

    factor_signatures.sort()
    return (tuple(factor_signatures), tuple(sorted(col_sums)))


def eliminate_duplicate_embeddings(cartan_type, list_of_embeddings):
    """Remove embeddings that are equivalent up to outer automorphisms of both algebras."""
    ambient_type_str = _cartan_type_to_str(cartan_type)
    buckets = defaultdict(list)
    for embedding in list_of_embeddings:
        signature = _automorphism_invariant_signature(ambient_type_str, embedding)
        buckets[signature].append(embedding)

    no_duplicate_embeddings = []
    for bucket in buckets.values():
        if len(bucket) == 1:
            no_duplicate_embeddings.append(bucket[0])
            continue

        seen_keys = set()
        for embedding in bucket:
            if embedding.projection_matrix is None:
                embedding.projection_matrix = total_projection_matrix(ambient_type_str, embedding.factors)
            embedded_types = tuple(factor.cartan_type for factor in embedding.factors)
            dedup_key = (embedded_types, embedding.projection_matrix)
            if dedup_key not in seen_keys:
                seen_keys.add(dedup_key)
                no_duplicate_embeddings.append(embedding)

    return no_duplicate_embeddings


def get_all_embeddings_of_simple_Lie_algebras_no_diagonals(max_rank):
    """Find all non-diagonal embeddings of simple Lie algebras up to max_rank."""
    if max_rank > 8:
        raise ValueError("max_rank greater than eight not supported.")

    simple_algebras = get_simple_Lie_algebras(max_rank)
    maximal_embeddings = {
        algebra: get_maximal_embeddings(algebra)
        for algebra in simple_algebras
    }

    # Process in ascending dimension order so every proper factor's embeddings are already computed
    algebras_by_dimension = sorted(simple_algebras, key=_simple_algebra_dimension)
    raw_embeddings_by_type = {}

    for cartan_type in algebras_by_dimension:
        candidate_embeddings = list(maximal_embeddings[cartan_type])
        for embedding in maximal_embeddings[cartan_type]:
            all_factor_embeddings = []
            for factor in embedding.factors:
                factor_options = [_make_embedding((factor,))]
                for sub_embedding in raw_embeddings_by_type[factor.cartan_type]:
                    composed_factors = tuple(
                        FactorEmbedding(
                            cartan_type=sub_factor.cartan_type,
                            dynkin_index=factor.dynkin_index * sub_factor.dynkin_index,
                            projection_matrix=canonicalise_projection_matrix(
                                cartan_type,
                                sub_factor.cartan_type,
                                sub_factor.projection_matrix * factor.projection_matrix,
                            ),
                        )
                        for sub_factor in sub_embedding.factors
                    )
                    factor_options.append(_make_embedding(composed_factors))
                all_factor_embeddings.append(prune_subsumed_embeddings(factor_options))

            for combination in itertools.product(*all_factor_embeddings):
                combined_factors = tuple(
                    itertools.chain.from_iterable(option.factors for option in combination)
                )
                candidate_embeddings.append(_make_embedding(combined_factors))

        raw_embeddings_by_type[cartan_type] = prune_subsumed_embeddings(candidate_embeddings)

    @parallel(NUM_PROCESSES)
    def _deduplicate_simple(cartan_type):
        """Deduplicate all non-diagonal embeddings for a single simple Lie algebra."""
        return eliminate_duplicate_embeddings(cartan_type, raw_embeddings_by_type[cartan_type])

    heaviest_first = list(reversed(algebras_by_dimension))
    return {
        args[0][0]: deduped
        for args, deduped in _deduplicate_simple(heaviest_first)
    }


def add_diagonals(our_embeddings):
    """Add all diagonal and multi-diagonal sub-embeddings to a list of embeddings."""
    queue = deque(our_embeddings)
    seen_keys = {embedding.exact_key for embedding in our_embeddings}
    all_embeddings = list(our_embeddings)

    while queue:
        embedding = queue.popleft()
        factors = embedding.factors
        num_factors = len(factors)
        for first_index in range(num_factors):
            for second_index in range(first_index + 1, num_factors):
                if factors[first_index].cartan_type != factors[second_index].cartan_type:
                    continue

                factor_type = factors[first_index].cartan_type
                remaining_factors = (
                    factors[:first_index]
                    + factors[first_index + 1:second_index]
                    + factors[second_index + 1:]
                )
                new_dynkin_index = factors[first_index].dynkin_index + factors[second_index].dynkin_index
                if hasattr(new_dynkin_index, "set_immutable"):
                    new_dynkin_index.set_immutable()

                first_matrix = factors[first_index].projection_matrix
                second_matrix = factors[second_index].projection_matrix
                identity_perm = tuple(range(second_matrix.nrows()))

                for row_perm in _dynkin_automorphism_tuples(factor_type):
                    if row_perm == identity_perm:
                        permuted_second = second_matrix
                    else:
                        permuted_second = matrix(ZZ, [second_matrix.row(row) for row in row_perm])
                    summed_matrix = first_matrix + permuted_second
                    summed_matrix.set_immutable()

                    diagonal_factor = FactorEmbedding(factor_type, new_dynkin_index, summed_matrix)
                    candidate = _make_embedding((*remaining_factors, diagonal_factor))
                    if candidate.exact_key not in seen_keys:
                        seen_keys.add(candidate.exact_key)
                        all_embeddings.append(candidate)
                        queue.append(candidate)

    return prune_subsumed_embeddings(all_embeddings)


def find_embeddings_semisimple_numerator(numerator, all_embeddings_simple_no_diagonals):
    """Find all maximal-chain and diagonal embeddings into a fixed semisimple numerator."""
    numerator_factors = numerator.split("x")
    numerator_ranks = [int(factor[1:]) for factor in numerator_factors]
    num_factors = len(numerator_factors)
    factor_embeddings = []

    for factor_index in range(num_factors):
        factor_rank = numerator_ranks[factor_index]
        identity_block = block_matrix(
            ZZ,
            [[
                identity_matrix(ZZ, factor_rank)
                if col_index == factor_index
                else zero_matrix(ZZ, factor_rank, numerator_ranks[col_index])
                for col_index in range(num_factors)
            ]],
            subdivide=False,
        )
        identity_block.set_immutable()
        unit_index = vector(ZZ, num_factors, {factor_index: 1})
        unit_index.set_immutable()

        # Include the numerator factor itself so add_diagonals can form diagonal embeddings with it
        embeddings_for_factor = [
            (FactorEmbedding(numerator_factors[factor_index], unit_index, identity_block),)
        ]

        for embedding in all_embeddings_simple_no_diagonals[numerator_factors[factor_index]]:
            lifted_factors = []
            for factor in embedding.factors:
                lifted_index = vector(ZZ, num_factors, {factor_index: factor.dynkin_index})
                lifted_index.set_immutable()
                lifted_matrix = block_matrix(
                    ZZ,
                    [[
                        factor.projection_matrix
                        if col_index == factor_index
                        else zero_matrix(ZZ, factor.projection_matrix.nrows(), numerator_ranks[col_index])
                        for col_index in range(num_factors)
                    ]],
                    subdivide=False,
                )
                lifted_matrix.set_immutable()
                lifted_factors.append(
                    FactorEmbedding(factor.cartan_type, lifted_index, lifted_matrix)
                )
            embeddings_for_factor.append(tuple(lifted_factors))

        factor_embeddings.append(embeddings_for_factor)

    embeddings_no_diagonal = prune_subsumed_embeddings(
        _make_embedding(tuple(itertools.chain.from_iterable(combination)))
        for combination in itertools.product(*factor_embeddings)
    )
    embeddings_with_diagonals = add_diagonals(embeddings_no_diagonal)
    return eliminate_duplicate_embeddings(numerator, embeddings_with_diagonals)


def get_semisimple_Lie_algebras(total_max_rank, simple_Lie_algebras):
    """Return all semisimple Lie algebra Cartan type strings up to total_max_rank."""
    semisimple_algebras = []
    sorted_simple_algebras = sorted(
        simple_Lie_algebras,
        key=lambda algebra: (int(algebra[1:]), algebra[0]),
        reverse=True,
    )

    def _build_semisimple(start_index, current_rank, current_algebra):
        """Recursively construct non-decreasing combinations of simple Lie algebras."""
        for index in range(start_index, len(sorted_simple_algebras)):
            algebra = sorted_simple_algebras[index]
            new_rank = current_rank + int(algebra[1:])
            if new_rank > total_max_rank:
                continue
            combined = f"{current_algebra}x{algebra}" if current_algebra else algebra
            semisimple_algebras.append(combined)
            if new_rank < total_max_rank:
                _build_semisimple(index, new_rank, combined)

    _build_semisimple(0, 0, "")
    return semisimple_algebras


def add_sub_embeddings(embeddings):
    """Generate all non-empty sub-embeddings obtained by dropping subsets of factors."""
    if not embeddings:
        return []

    factor_by_key = {}
    for embedding in embeddings:
        for factor in embedding.factors:
            factor_key = (factor.cartan_type, factor.projection_matrix)
            if factor_key not in factor_by_key:
                factor_by_key[factor_key] = factor

    sorted_keys = sorted(factor_by_key.keys(), key=lambda key: factor_by_key[key])
    key_to_id = {key: index for index, key in enumerate(sorted_keys)}
    id_to_factor = [factor_by_key[key] for key in sorted_keys]

    levels = defaultdict(set)
    originals = {}
    max_size = 0

    for embedding in embeddings:
        factor_ids = tuple(
            sorted(key_to_id[(factor.cartan_type, factor.projection_matrix)] for factor in embedding.factors)
        )
        size = len(factor_ids)
        if factor_ids not in originals:
            originals[factor_ids] = embedding
            levels[size].add(factor_ids)
            if size > max_size:
                max_size = size

    # Expand top-down by removing one factor at a time
    for size in range(max_size, 1, -1):
        current_level = levels.get(size)
        if not current_level:
            continue
        next_level = levels[size - 1]
        for factor_ids in current_level:
            for index in range(size):
                if index > 0 and factor_ids[index] == factor_ids[index - 1]:
                    continue
                next_level.add(factor_ids[:index] + factor_ids[index + 1:])

    result = []
    for size in range(max_size, 0, -1):
        for factor_ids in levels.get(size, ()):
            if factor_ids in originals:
                result.append(originals[factor_ids])
            else:
                result.append(
                    Embedding(factors=tuple(id_to_factor[factor_id] for factor_id in factor_ids))
                )

    return result


def filter_out_common_factors(numerator, embeddings_list):
    """Keep only embeddings that share no untouched simple factor with the numerator."""
    numerator_factors = numerator.split("x")
    numerator_ranks = [int(factor[1:]) for factor in numerator_factors]
    rank_offsets = [0]
    for rank in numerator_ranks:
        rank_offsets.append(rank_offsets[-1] + rank)

    filtered_embeddings = []
    for embedding in embeddings_list:
        has_common_factor = False
        for factor in embedding.factors:
            if sum(factor.dynkin_index) > 1:
                continue
            for num_index, numerator_factor in enumerate(numerator_factors):
                if factor.cartan_type == numerator_factor and factor.dynkin_index[num_index] == 1:
                    has_common_factor = True
                    break
            if has_common_factor:
                break

        if not has_common_factor:
            filtered_embeddings.append(embedding)

    return filtered_embeddings


def find_all_embeddings(total_max_rank):
    """Find all reduced semisimple embeddings for every semisimple numerator up to total_max_rank."""
    factor_max_rank = min(8, total_max_rank)
    simple_embeddings_no_diag = get_all_embeddings_of_simple_Lie_algebras_no_diagonals(factor_max_rank)
    simple_algebras = get_simple_Lie_algebras(factor_max_rank)
    semisimple_algebras = get_semisimple_Lie_algebras(total_max_rank, simple_algebras)

    # Schedule heavier numerators first to reduce parallel tail latency
    scheduled_algebras = sorted(
        semisimple_algebras,
        key=lambda algebra: (
            sum(int(factor[1:]) for factor in algebra.split("x")),
            algebra.count("x"),
        ),
        reverse=True,
    )

    @parallel(NUM_PROCESSES)
    def _compute_embeddings_for_numerator(numerator):
        """Compute all reduced, deduplicated embeddings for a single semisimple numerator."""
        max_chain_embeddings = find_embeddings_semisimple_numerator(
            numerator,
            simple_embeddings_no_diag,
        )
        reduced_embeddings = filter_out_common_factors(numerator, max_chain_embeddings)
        all_sub_embeddings = add_sub_embeddings(reduced_embeddings)
        return eliminate_duplicate_embeddings(numerator, all_sub_embeddings)

    all_embeddings = {algebra: [] for algebra in semisimple_algebras}
    for (args, _), deduplicated in _compute_embeddings_for_numerator(scheduled_algebras):
        # 0th index of args is the numerator
        all_embeddings[args[0]] = deduplicated

    return all_embeddings



from functools import cached_property


class CosetCFT:
    """A class to represent a WZW coset CFT."""

    def __init__(self, numerator, embedding, levels, central_charge = None):
        self._central_charge = None if central_charge is None else QQ(central_charge)
        self.numerator_levels = levels
        self.numerator_factors = [ CartanType(ct) for ct in numerator.split('x') ]
        self.denominator_levels = [ levels*factor.dynkin_index for factor in embedding.factors ]
        self.denominator_factors = [ CartanType(factor.cartan_type) for factor in embedding.factors ]
        self.factor_projection_matrices = [ factor.projection_matrix for factor in embedding.factors ]
        self._projection_matrix = embedding.projection_matrix
        self.dynkin_indices = [ factor.dynkin_index for factor in embedding.factors ]
        self.numerator = ''.join( [ self.numerator_factors[i].type() + str(self.numerator_factors[i].rank()) + '_%dx'%self.numerator_levels[i] \
                for i in range(len(self.numerator_factors)) ] )[:-1]
        self.denominator = ''.join( [ self.denominator_factors[i].type() + str(self.denominator_factors[i].rank()) + '_%dx'%self.denominator_levels[i] \
                for i in range(len(self.denominator_factors)) ] )[:-1]


    def __repr__(self):
        return 'WZW coset model ( ' + self.numerator + ' ) / ( ' + self.denominator + ' )'
    

    @cached_property
    def central_charge(self):
        if self._central_charge is not None:
            return self._central_charge

        return  sum( self.numerator_levels[i] * \
                self.numerator_factors[i].rank()*(self.numerator_factors[i].coxeter_number()+1) \
                / ( self.numerator_levels[i] + self.numerator_factors[i].dual_coxeter_number() ) \
                for i in range(len(self.numerator_factors)) ) \
                \
                - sum( self.denominator_levels[i] * \
                self.denominator_factors[i].rank()*(self.denominator_factors[i].coxeter_number()+1) \
                / ( self.denominator_levels[i] + self.denominator_factors[i].dual_coxeter_number() ) \
                for i in range(len(self.denominator_factors)) )


    @cached_method
    def get_modular_data(self):
        '''Computing stuff'''
        return { 'primaries':primaries, 'S':S_matrix, 'T':T_matrix }

    @property
    def primaries(self):
        return self.get_modular_data()['primaries']

    @property
    def S_matrix(self):
        return self.get_modular_data()['S']

    @property
    def T_matrix(self):
        return self.get_modular_data()['T']


