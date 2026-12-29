#!/usr/bin/env python3
from collections import Counter
from fractions import Fraction as Rat
from itertools import permutations, product


class Invalid(Exception):
    pass


def require(condition, name):
    if not condition:
        raise Invalid(name)


def plus(*terms):
    total = Counter()
    for term in terms:
        total.update(term)
    return {key: value for key, value in total.items() if value}


def times(factor, terms):
    return {key: factor * value for key, value in terms.items() if factor * value}


def bar_faces(arguments):
    yield arguments[1:]
    for index in range(len(arguments) - 1):
        left, right = arguments[index:index + 2]
        merged = '*' if '*' in (left, right) else left + right
        yield arguments[:index] + (merged,) + arguments[index + 2:]
    yield arguments[:-1]


def boundary(function, arguments):
    return plus(*(times((-1) ** index, function(face))
                  for index, face in enumerate(bar_faces(arguments))))


def cochains(broken):
    def formal(arguments):
        return {arguments: 1}

    def contracted(arguments):
        return formal(('*',) + arguments)

    for degree in (1, 2, 3):
        inputs = tuple('abcd'[:degree])
        first = boundary(formal, ('*',) + inputs)
        second = boundary(contracted, inputs)
        require(plus(first, times(-1 if broken else 1, second)) == formal(inputs),
                'averaging contraction')
        require(not boundary(lambda face: boundary(formal, face), inputs + ('e', 'f')),
                'double differential')
    return 'bar contraction in degrees 1,2,3 on formal associative words'


def fusion(broken):
    labels = range(3)
    dimensions_squared = (1, 1, 2)
    haar = tuple(Rat(weight, 4) for weight in dimensions_squared)

    def outcomes(left, right):
        if left == right == 2:
            return (0, 1)
        return (2,) if 2 in (left, right) else (left ^ right,)

    def distribution(left, right):
        choices = outcomes(left, right)
        return {output: Rat(1, len(choices)) for output in choices}

    for left, right in product(labels, repeat=2):
        require(distribution(left, right) == distribution(right, left), 'fusion symmetry')
        for output, weight in distribution(left, right).items():
            require(weight ** 2 * dimensions_squared[left] * dimensions_squared[right]
                    == dimensions_squared[output], 'dimension normalization')
    for label in labels:
        average = plus(*(times(haar[index], distribution(index, label)) for index in labels))
        require(average == dict(enumerate(haar)), 'Haar identity')
    for left, middle, right in product(labels, repeat=3):
        forward = plus(*(times(weight, distribution(intermediate, right))
                         for intermediate, weight in distribution(left, middle).items()))
        backward = plus(*(times(weight, distribution(left, intermediate))
                          for intermediate, weight in distribution(middle, right).items()))
        require(forward == backward, 'fusion associativity')
    for inputs in product(labels, repeat=3):
        left, middle, right = inputs
        source, target = Counter(), Counter()
        for intermediate, weight in distribution(left, middle).items():
            source[left, middle] += weight
            source[intermediate, right] += weight
        for intermediate, weight in distribution(middle, right).items():
            target[middle, right] += weight
            target[left, intermediate] += weight

        def vertex(pair):
            return {pair: 1}

        change = plus(vertex((middle, right)), times(-1, vertex((left, middle))),
                      *(times(-weight, vertex((intermediate, right)))
                        for intermediate, weight in distribution(left, middle).items()),
                      *(times(weight, vertex((left, intermediate)))
                        for intermediate, weight in distribution(middle, right).items()))
        require(not plus(source, times(-1, target), times(-1 if broken else 1, change)),
                'tree gauge sign')
    return 'nonintegral fusion weights and symbolic source/target basis changes'


def tagged(broken):
    group = tuple(permutations(range(3)))
    identity = group[0]

    def compose(left, right):
        return tuple(left[position] for position in right)

    def inverse(element):
        return tuple(element.index(index) for index in identity)

    def step(state, position, reverse=False):
        (degree, tag), (other, label) = state[position:position + 2]
        if reverse:
            new = ((other, label), (compose(compose(inverse(other), degree), other),
                                     compose(inverse(other), tag)))
        else:
            shift = inverse(degree) if broken else degree
            new = ((compose(compose(degree, other), inverse(degree)),
                    compose(shift, label)), (degree, tag))
        return state[:position] + new + state[position + 2:]

    for degrees in product(group, repeat=3):
        state = tuple((degree, identity) for degree in degrees)
        require(step(step(state, 0), 0, True) == state, 'tag inverse')
        forward = step(step(step(state, 0), 1), 0)
        backward = step(step(step(state, 1), 0), 1)
        require(forward == backward, 'tag braid relation')
        bundle = ((identity, identity),) + state
        moved = step(step(bundle, 1), 0)
        require((moved[0],) + moved[2:] == step(state, 0), 'delete neutral overcrossing')
        incoming = (state[0], (identity, identity)) + state[1:]
        moved = step(step(incoming, 0), 1)
        require(moved[1:] == step(state, 0) and moved[0][1] == moved[1][1],
                'delete neutral undercrossing')
    return 'crossed tags, inverses, braid relation and neutral cabling on S3'


def fermion(broken):
    parity = (0, 0, 1, 1)
    for shuffle in permutations(range(4)):
        if any(parity[shuffle[index]] == parity[index] for index in range(4)):
            continue
        absorb = matrix(4, lambda row, col: int(row == shuffle[col]) * (col + 1))
        cross = matrix(4, lambda row, col:
                       int(row == col) * (-1) ** (parity[col] * (not broken)))
        right = mul(absorb, cross)
        odd = mul(right, absorb)
        require(odd == matrix(4, lambda row, col: -mul(absorb, right)[row][col]),
                'odd intertwining sign')
        require(len(row_basis(comm(right, absorb))) == 4, 'odd cancellation')
    return 'graded odd absorbers: right versus left action and full-rank commutator'


def matrix(size, entry):
    return tuple(tuple(Rat(entry(row, col)) for col in range(size)) for row in range(size))


def identity(size):
    return matrix(size, lambda row, col: row == col)


def transpose(value):
    return tuple(zip(*value))


def mul(left, right, *tail):
    columns = transpose(right)
    joined = tuple(tuple(sum(first * second for first, second in zip(row, column))
                         for column in columns) for row in left)
    return mul(joined, *tail) if tail else joined


def subtract(left, right):
    return matrix(len(left), lambda row, col: left[row][col] - right[row][col])


def comm(left, right):
    return subtract(mul(left, right), mul(right, left))


def tensor(left, right):
    width = len(right)
    return matrix(len(left) * width, lambda row, col:
                  left[row // width][col // width] * right[row % width][col % width])


def trace(value):
    return sum(row[index] for index, row in enumerate(value))


def row_basis(rows):
    basis = {}
    for original in rows:
        reduced = list(original)
        for index in range(len(reduced)):
            entry = reduced[index]
            if not entry:
                continue
            if index not in basis:
                basis[index] = [Rat(item, entry) for item in reduced]
                break
            reduced = [item - entry * pivot for item, pivot in zip(reduced, basis[index])]
    return basis


def transfer(broken):
    index_pairs = tuple(product(range(2), repeat=2))
    unit = identity(2)
    cup = ((1,), (0,), (0,), (1,))
    packed = tuple((first[0] * second[0],) for first in cup for second in cup)
    columns = []
    for output, source in product(range(4), repeat=2):
        operator = matrix(4, lambda row, col: int(row == output and col == source))
        action = tensor(tensor(unit, operator), unit)
        vector = mul(action, packed)
        first, second = index_pairs[source]
        left, right = index_pairs[output]
        if broken:
            left, right = right, left
        basis_index = 8 * first + 4 * left + 2 * right + second
        require(vector == tuple((int(row == basis_index),) for row in range(16)),
                'bending order')
        columns.append(sum(vector, ()))
    require(len(row_basis(columns)) == 16, 'bent basis')
    return 'transfer by bending both outer inputs on every two-bit matrix unit'


def probes(broken):
    bell = (1, 0, 0, 1)
    projector = matrix(4, lambda row, col: Rat(bell[row] * bell[col], 2))
    unit = identity(2)
    first = tensor(projector, unit)
    last = tensor(unit, projector)
    require(mul(first, first) == first and mul(last, last) == last, 'projection')
    require(mul(first, last) != mul(last, first), 'noncommuting example')
    require(trace(mul(first, last)) / 8 == (trace(first) / 8) * (trace(last) / 8),
            'product trace')
    joint = subtract(identity(8), first) + subtract(identity(8), last)
    require(len(row_basis(joint)) == 8, 'intersection')
    constraints = []
    for left, right in product(range(2), repeat=2):
        desired = Rat(left == right, 4)
        require(sum(projector[2 * left + index][2 * right + index]
                    for index in range(2)) / 2 == desired, 'partial trace')
    for label in range(2):
        for channel in range(2):
            constraints.append([int(index == 2 * label + channel) for index in range(5)])
    spectator = (int(broken), 0, 0, 0, 1)
    require(len(row_basis(constraints)) < len(spectator), 'proper bent support')
    require(all(not sum(left * right for left, right in zip(row, spectator))
                for row in constraints), 'bent spectator exclusion')
    return 'noncommuting projections, partial trace, intersection and bent support'


def coupling(broken):
    flags = list(product(range(2), repeat=2))
    charges = list(product(range(2), repeat=4))
    state = [(left, right, extra) for left, right in flags for extra in charges]
    flip = matrix(64, lambda row, col: state[row] == (1 - state[col][0],) + state[col][1:])
    def crossing(item):
        left, right, (outer, first, second, end) = item
        if left and right and not broken:
            return left, right, (outer, second, first, end)
        return item
    braid = matrix(64, lambda row, col: state[row] == crossing(state[col]))
    cups = tuple(tuple(Rat(int((left, right) == chosen and outer == first and second == end), 2)
                       for chosen in flags) for left, right, (outer, first, second, end) in state)
    require(mul(transpose(cups), cups) == identity(4), 'normalized cups')
    compressed = mul(transpose(cups), braid, flip, transpose(braid), cups)
    switch = ((0, 1), (1, 0))
    coefficient = trace(matrix(4, lambda row, col: flags[row] == flags[col][::-1])) / 4
    expected = tensor(switch, ((1, 0), (0, coefficient)))
    require(compressed == expected and coefficient != 1, 'double-crossing coefficient')
    local = ((1, 0), (0, coefficient))
    double = comm(comm(compressed, tensor(local, identity(2))), tensor(identity(2), switch))
    require(abs(double[3][0]) == (1 - coefficient) ** 2 != 0, 'mixed bracket')
    return 'two normalized cups, conditional crossing, compression and mixed bracket'


def coefficient_extraction(broken):
    first = ((1, 0), (0, -1))
    second = ((0, 1), (1, 0))
    target = ((2, 1), (1, -2))
    coefficients = (first, second, target)
    functionals = []
    for vector in ((1, 0), (1, 1)):
        norm = sum(item ** 2 for item in vector)
        projector = matrix(2, lambda row, col: Rat(vector[row] * vector[col], norm))
        reflection = subtract(matrix(2, lambda row, col: 2 * projector[row][col]), identity(2))
        values = []
        for operator in coefficients:
            reflected = mul(reflection, operator, reflection)
            averaged = matrix(2, lambda row, col: Rat(operator[row][col] + reflected[row][col], 2))
            if broken:
                averaged = operator
            value = trace(mul(projector, operator))
            require(mul(averaged, projector) == matrix(2, lambda row, col:
                                                     value * projector[row][col]),
                    'catalyst leakage')
            values.append(value)
        require(values[2] == 2 * values[0] + values[1], 'linear functional')
        functionals.append(values)
    require(len(row_basis(functionals)) == 2, 'spanning dual')
    return 'noncommuting coefficients: averaging before fixing the catalyst'


def anchor(broken):
    adjacency = ((0, 1, 0), (1, 0, 1), (0, 1, 0))
    powers = [identity(3)]
    for count in range(6):
        powers.append(mul(powers[-1], adjacency))
    for exponent, power in enumerate(powers):
        require(all(not power[0][label] or exponent % 2 == label % 2 for label in range(3)),
                'cyclic classes')
    blocks = (0, 2)
    sizes = [int(powers[4][0][label]) for label in blocks]
    anchors = [int(powers[6][0][label]) for label in blocks]
    require(sizes == [2, 2] and anchors == [4, 4], 'cyclic multiplicity growth')
    source = [(label, slot, copy) for label in range(2)
              for slot in range(sizes[label]) for copy in range(label + 1)]
    target = [(label, slot, copy) for label in range(2)
              for slot in range(sizes[label]) for copy in range(anchors[label])]
    embedding = tuple(tuple(int(output == (label, slot ^ int(broken), copy))
                            for label, slot, copy in source) for output in target)
    require(mul(transpose(embedding), embedding) == identity(len(source)), 'anchor isometry')
    for label, row, col in product(range(2), repeat=3):
        def action(space):
            return matrix(len(space), lambda dest, origin:
                          space[dest] == (label, row, space[origin][2])
                          and space[origin][:2] == (label, col))
        require(mul(action(target), embedding) == mul(embedding, action(source)),
                'anchor intertwining')
    return 'period-two multiplicities and global anchor on every sector matrix unit'


def control(broken):
    unit = identity(2)
    switch = ((0, 1), (1, 0))
    diagonal = ((1, 0), (0, -1))
    seeds = [tensor(local, unit) for local in (switch, diagonal)]
    seeds.extend(tensor(unit, local) for local in (switch, diagonal))
    seeds.append(tensor(switch, ((1, 0), (0, Rat(1, 1 if broken else 2)))))
    independent, rows = [], []
    pending = seeds[:]
    while pending:
        candidate = pending.pop()
        require(trace(candidate) == 0, 'traceless Lie word')
        vector = sum(candidate, ())
        if len(row_basis(rows + [vector])) == len(rows):
            continue
        rows.append(vector)
        pending.extend(comm(candidate, old) for old in independent)
        independent.append(candidate)
    require(len(rows) == 4 ** 2 - 1, 'two-qubit Lie span')
    return 'two-qubit complexified Lie rank 15 by rational elimination'


def routing(broken):
    for pair in product(range(2), repeat=2):
        for output in product(range(2), repeat=2):
            for entry in product(range(2), repeat=2):
                state = (pair[1], pair[0], 0) if broken else (0, pair[1], pair[0])
                actual = {}
                if (state[2], state[1]) == entry:
                    actual[output + (state[0],)] = 1
                desired = {output + (0,): 1} if pair == entry else {}
                require(actual == desired, 'swap routing')
    lower = Rat(3, 2)
    require(0 < 2 * lower - 1 and (2 * lower - 1) ** 2 < 5 and lower ** 2 > 2,
            'golden ratio bound')
    return 'routing on every matrix unit, spare restoration and exponent inequality'


def main():
    checks = [(cochains, 'averaging contraction'), (fusion, 'tree gauge sign'),
              (tagged, 'tag inverse'), (fermion, 'odd intertwining sign'),
              (transfer, 'bending order'), (probes, 'bent spectator exclusion'),
              (coupling, 'double-crossing coefficient'), (coefficient_extraction, 'catalyst leakage'),
              (control, 'two-qubit Lie span'), (anchor, 'anchor intertwining'), (routing, 'swap routing')]
    for verify, expected_error in checks:
        description = verify(False)
        print('PASS:', description)
        try:
            verify(True)
        except Invalid as error:
            require(str(error) == expected_error, 'wrong rejection: ' + str(error))
            print('REJECT:', error)
        else:
            raise Invalid('negative control escaped: ' + expected_error)
    print('All exact finite checks passed; all', len(checks), 'mutations rejected.')


if __name__ == '__main__':
    main()
