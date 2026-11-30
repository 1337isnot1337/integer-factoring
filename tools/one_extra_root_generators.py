"""Generate the whole two-part from one-extra-level root certificates.

In a finite abelian group, the supplied generator images must span G/G^2.
The bound that 2**L annihilates the two-part guarantees roots exist.
Spanning and ambient finiteness are promises, not black-box tests.
Every root identity is checked.  The output need not be the exact two-part
projection of each input.  This module does not acquire any class root.
"""

from early_stop_class_factoring import factor_from_annihilated_generators
from high_root_projection import two_power
from quadratic_form_arithmetic import (
    compose_primitive, form_discriminant, inverse_primitive, reduce_primitive,
)


def two_part_generators_from_one_extra_roots(
        generators, roots, two_exponent_bound, identity, multiply, inverse):
    """Verify z_i^(2^(L+1))=g_i^(2^L), then return g_i/z_i^2.

    In one common finite abelian ambient group, assume that the images of
    generators span G/G^2.  The returned elements then
    generate exactly G_2.  Roots may be chosen arbitrarily among all valid
    witnesses.  Full generation of G and a group order are unnecessary.

    The numerical L is charged: each input uses 2*L+3 multiplications
    and one inversion.  Root acquisition is outside this function.
    """
    generators, roots = tuple(generators), tuple(roots)
    if not generators or len(roots) != len(generators):
        raise ValueError('One root per nonempty supplied generator list is required')
    if not isinstance(two_exponent_bound, int) or two_exponent_bound < 0:
        raise ValueError('The numerical two-exponent bound must be nonnegative')
    level = two_exponent_bound
    output = []
    for generator, root in zip(generators, roots):
        target = two_power(generator, level, multiply)
        if two_power(root, level + 1, multiply) != target:
            raise ValueError('A supplied root fails the one-extra-level identity')
        root_square = multiply(root, root)
        output.append(multiply(generator, inverse(root_square)))
    return output


def factor_from_one_extra_class_roots(odd_n, generators, roots, with_trace=False):
    """Use supplied roots in Cl(-4*N), without constructing a root engine.

    The generator images must span Cl(-4*N)/Cl(-4*N)^2.  This condition
    follows from, but is weaker than, supplying complete class generators.
    With L=bits(4*N), every required root exists.  If N has two distinct
    prime factors, valid witnesses force the imported early-stop routine
    to find a factor.  No squarefreeness promise is required.
    """
    if not isinstance(odd_n, int) or odd_n <= 1 or odd_n % 2 == 0:
        raise ValueError('An odd integer greater than one is required')
    generators, roots = tuple(generators), tuple(roots)
    if any(form_discriminant(form) != -4 * odd_n
           for form in generators + roots):
        raise ValueError('Every generator and root must have discriminant -4*N')
    generators = tuple(reduce_primitive(form) for form in generators)
    roots = tuple(reduce_primitive(form) for form in roots)
    level = (4 * odd_n).bit_length()
    two_generators = two_part_generators_from_one_extra_roots(
        generators, roots, level, (1, 0, odd_n),
        compose_primitive, inverse_primitive)
    result = factor_from_annihilated_generators(
        odd_n, two_generators, 1 << level, with_trace=with_trace)
    result['one_extra_root_contract'] = {
        'two_exponent_bound': level,
        'root_depth': level + 1,
        'previous_exact_projection_depth': 2 * level,
        'generator_promise': 'images span the class group modulo squares',
        'root_acquisition': 'not implemented',
    }
    return result
