#!/usr/bin/env python3
"""Exact certificate controls for the one-extra-level generation theorem.

Finite enumeration supplies every test root; it is not a root-acquisition
algorithm or evidence of a faster uniform factoring bound.
"""

import argparse
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path

from binary_quadratic_forms import reduced_forms
from high_root_projection import two_power
from one_extra_root_generators import (
    factor_from_one_extra_class_roots, two_part_generators_from_one_extra_roots,
)
from quadratic_form_arithmetic import compose_primitive, power_primitive

ROOT = Path(__file__).resolve().parents[1]
RECEIPT = ROOT / 'evidence/one-extra-root-generators.json'


def generated_subgroup(generators, identity, multiply):
    states = {identity}
    while True:
        enlarged = states | {multiply(x, g) for x in states for g in generators}
        if enlarged == states:
            return states
        states = enlarged


def product_controls():
    fixtures = [(2,), (3,), (4,), (6,), (2, 2), (4, 2), (4, 3),
                (8, 2), (2, 9), (4, 4), (8, 3), (8, 8)]
    runs = unequal_projections = proper_generator_subgroups = smaller_exponent_bounds = 0
    for moduli in fixtures:
        identity = (0,) * len(moduli)
        elements = tuple(product(*(range(n) for n in moduli)))
        multiply = lambda a, b: tuple((x + y) % n for x, y, n in zip(a, b, moduli))
        inverse = lambda a: tuple(-x % n for x, n in zip(a, moduli))
        # Charge only the exponent of the two-part, not the group size.
        # In C8 x C8 this is L=3, below the old order bound L=6.
        level = max((n & -n).bit_length() - 1 for n in moduli)
        smaller_exponent_bounds += level < (prod(moduli) - 1).bit_length()
        expected = {x for x in elements if two_power(x, level, multiply) == identity}
        canonical = [tuple(int(i == j) for j in range(len(moduli)))
                     for i in range(len(moduli))]
        # Multiplying each basis element by its odd modulus removes all
        # odd components but preserves its image modulo squares.
        two_only = []
        for i, modulus in enumerate(moduli):
            odd = modulus
            while odd % 2 == 0:
                odd //= 2
            two_only.append(tuple(odd * int(i == j) % n for j, n in enumerate(moduli)))
        for generators in (canonical, two_only):
            subgroup = generated_subgroup(generators, identity, multiply)
            assert expected <= subgroup
            if len(subgroup) < len(elements):
                proper_generator_subgroups += 1
            choices = []
            for generator in generators:
                target = two_power(generator, level, multiply)
                choices.append([z for z in elements
                                if two_power(z, level + 1, multiply) == target])
                assert choices[-1]
            for roots in product(*choices):
                output = two_part_generators_from_one_extra_roots(
                    generators, roots, level, identity, multiply, inverse)
                assert all(two_power(w, level, multiply) == identity for w in output)
                assert generated_subgroup(output, identity, multiply) == expected
                # The output is allowed to differ from the unique exact
                # two-part projection of the corresponding generator.
                for g, w in zip(generators, output):
                    projected = []
                    for coordinate, modulus in zip(g, moduli):
                        odd = modulus
                        while odd % 2 == 0:
                            odd //= 2
                        two = modulus // odd
                        projected.append(0 if two == 1 else
                                         odd * pow(odd, -1, two) * coordinate % modulus)
                    unequal_projections += w != tuple(projected)
                runs += 1
    assert unequal_projections and proper_generator_subgroups and smaller_exponent_bounds
    return {'groups': len(fixtures), 'all_root_choice_runs': runs,
            'outputs_not_exact_projections': unequal_projections,
            'generator_lists_missing_odd_components': proper_generator_subgroups,
            'groups_with_exponent_bound_below_order_bound': smaller_exponent_bounds}


def guards_and_cost():
    rejected = 0
    multiply = lambda x, y: (x + y) % 6
    inverse = lambda x: -x % 6
    for generators, roots, level in [([], [], 2), ([1], [], 2),
                                      ([1], [0], 3), ([1], [1], -1)]:
        try:
            two_part_generators_from_one_extra_roots(
                generators, roots, level, 0, multiply, inverse)
        except ValueError:
            rejected += 1
        else:
            raise AssertionError('invalid certificate accepted')
    assert rejected == 4
    # Equal depth does not suffice for the new formula: in C3, z=g is a
    # valid depth-L root, but g/z^2 is a nonidentity odd-order element.
    mul3 = lambda x, y: (x + y) % 3
    assert two_power(1, 2, mul3) == two_power(1, 2, mul3)
    assert (1 - 2 * 1) % 3 == 2
    # The natural equal-depth correction g/z instead loses the entire C2
    # component for the valid choice z=g.
    mul2 = lambda x, y: (x + y) % 2
    assert two_power(1, 1, mul2) == two_power(1, 1, mul2)
    assert (1 - 1) % 2 == 0
    # Mod-squares generation is a real promise, not checked by root equations.
    missing = two_part_generators_from_one_extra_roots(
        [0], [0], 2, 0, lambda x, y: (x + y) % 4, lambda x: -x % 4)
    assert missing == [0]
    costs = []
    for level in (4, 64, 2048):
        operations = 0

        def counted_multiply(x, y):
            nonlocal operations
            operations += 1
            return (x + y) % 3

        # 2^level=1 and 2^(level+1)=2 mod3, so z=2 is a valid root of g=1.
        output = two_part_generators_from_one_extra_roots(
            [1], [2], level, 0, counted_multiply, lambda x: -x % 3)
        assert output == [0] and operations == 2 * level + 3
        costs.append({'level': level, 'multiplications': operations})
    return {'invalid_certificates_rejected': rejected,
            'equal_depth_C3': {'level': 2, 'generator': 1, 'root': 1,
                               'output_of_new_formula': 2, 'output_order': 3},
            'equal_depth_C2': {'level': 1, 'generator': 1, 'root': 1,
                               'output_of_natural_correction': 0},
            'missing_generator_promise_C4_output': missing, 'charged_depth': costs}


def class_controls():
    output = []
    for odd_n in (15, 21, 35, 45, 65, 77, 105, 161):
        forms = reduced_forms(-4 * odd_n)
        level = (4 * odd_n).bit_length()
        roots = []
        for generator in forms:
            target = power_primitive(generator, 1 << level)
            roots.append(next(z for z in reversed(forms)
                              if power_primitive(z, 1 << (level + 1)) == target))
        result = factor_from_one_extra_class_roots(odd_n, forms, roots)
        divisor = result['factor']
        assert divisor is not None and 1 < divisor < odd_n and odd_n % divisor == 0
        assert result['one_extra_root_contract']['root_depth'] == level + 1 < 2 * level
        output.append({'N': odd_n, 'classes_enumerated_only_in_checker': len(forms),
                       'level': level, 'root_depth': level + 1, 'factor': divisor})
    return output


def run():
    names = ['tools/one_extra_root_generators.py', 'tools/check_one_extra_root_generators.py',
             'formal/OneExtraRoot.lean', 'tools/high_root_projection.py',
             'tools/early_stop_class_factoring.py']
    return {'scope': 'One-extra-level root certificates generate the two-part; no root engine or stronger complete factoring bound.',
            'product_controls': product_controls(), 'guards': guards_and_cost(),
            'class_controls': class_controls(),
            'source_sha256': {name: sha256((ROOT / name).read_bytes()).hexdigest() for name in names}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    result = run()
    if args.output:
        args.output.write_text(json.dumps(result, indent=2) + '\n')
    else:
        assert result == json.loads(RECEIPT.read_text()), 'receipt differs; inspect before regeneration'
    print('One-extra-level roots: all root choices, weaker generation, class extraction and guards PASS')
