"""Independent exact replay for the PC-508 ridge submission."""

import argparse
import hashlib
import json
import math
import re
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
DIGEST = '98c2612c25a777e847757f71e50c8f5342cf738605a9e3c73809188d771b12e2'
RUN = 'MAGPIE/KernelRidge_RepeatedKFold_NoPreprocessor_NoSelect_07_08_16_39_12'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unique(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs), 'Duplicate key')
    return result


def ridge_recipe(columns):
    path = ROOT / 'submission' / 'forecast.json'
    require(not path.is_symlink() and path.is_file() and path.stat().st_size <= 8192,
            'Expected a regular forecast file of at most 8192 bytes')
    recipe = json.loads(path.read_bytes(), object_pairs_hook=unique)
    require(set(recipe) == {'method', 'terms', 'lambda_power'} and recipe['method'] == 'ridge',
            'This replay expects a ridge recipe')
    power = recipe['lambda_power']
    require(type(power) is int and -8 <= power <= 2, 'Invalid ridge power')
    terms = recipe['terms']
    require(isinstance(terms, list) and 1 <= len(terms) <= 12, 'Invalid term count')
    parsed = []
    for term in terms:
        require(isinstance(term, list) and len(term) in (1, 2), 'Invalid term')
        parsed.append(tuple(sorted(columns.index(name) for name in term)))
    require(len(set(parsed)) == len(parsed), 'Repeated term')
    return parsed, Fraction(10) ** power


def design(features, train, terms):
    scaled = {}
    for column in set().union(*terms):
        values = [row[column] for row in features]
        sample = [values[index] for index in train]
        low = min(sample)
        span = max(sample) - low
        scaled[column] = [(value - low) / span if span else Fraction(0) for value in values]
    return [[Fraction(1)] + [math.prod(scaled[col][index] for col in term) for term in terms]
            for index in range(len(features))]


def dot(left, right):
    return sum(first * second for first, second in zip(left, right))


def fit(matrix, targets, train, penalty):
    columns = list(zip(*(matrix[index] for index in train)))
    observed = [targets[index] for index in train]
    augmented = []
    for number, column in enumerate(columns):
        row = [dot(column, other) for other in columns]
        if number:
            row[number] += len(train) * penalty
        augmented.append(row + [dot(column, observed)])
    for pivot, row in enumerate(augmented):
        divisor = row[pivot]
        require(divisor > 0, 'Nonpositive pivot')
        normalized = [value / divisor for value in row]
        for number, other in enumerate(augmented):
            if number != pivot:
                augmented[number] = [value - other[pivot] * factor
                                     for value, factor in zip(other, normalized)]
        augmented[pivot] = normalized
    return [row[-1] for row in augmented]


def ratio(value):
    return f'{Decimal(value.numerator)}/{Decimal(value.denominator)}'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('verifier', type=Path, help='Directory containing benchmark.json and records.json')
    parser.add_argument('--exact', action='store_true', help='Include full reduced fractions')
    args = parser.parse_args()
    content = (args.verifier / 'benchmark.json').read_bytes()
    require(hashlib.sha256(content).hexdigest() == DIGEST, 'Unexpected benchmark digest')
    data = json.loads(content)
    record = json.loads((args.verifier / 'records.json').read_bytes(), object_pairs_hook=unique)
    baseline = Fraction(record['exact'])
    require(record['direction'] == 'min' and float(baseline) == record['value'], 'Record mismatch')
    terms, penalty = ridge_recipe(data['columns'])
    names, rates, descriptors = zip(*data['rows'])
    targets = list(map(Fraction, rates))
    features = [list(map(Fraction, row)) for row in descriptors]
    scored = set(data['scored_indices'])
    folds = data['archived_runs'][RUN]
    require((len(names), len(scored), len(folds)) == (78, 58, 20), 'Unexpected archive size')
    groups = defaultdict(list)
    for start in range(0, 20, 5):
        held = [index for test, pred in folds[start:start + 5] for index in test]
        require(sorted(held) == list(range(78)), 'Repeat is not a partition')
    for number, (held, archived) in enumerate(folds):
        require(len(held) == len(archived), 'Misaligned comparator')
        train = sorted(set(range(78)).difference(held))
        matrix = design(features, train, terms)
        weights = fit(matrix, targets, train, penalty)
        for index, reference in zip(held, archived):
            if index not in scored:
                continue
            system = '-'.join(sorted(re.findall('[A-Z][a-z]?', names[index])))
            if system == 'Ag-Al':
                system = 'Al-Ag'
            errors = ((dot(matrix[index], weights) - targets[index]) ** 2,
                      (Fraction(reference) - targets[index]) ** 2)
            for key in ('pooled', f'fold_{number:02}', f'repeat_{number // 5 + 1}', system):
                groups[key].append(errors)
    require(len(groups['pooled']) == 232, 'Wrong prediction count')
    report = {}
    for key, errors in sorted(groups.items()):
        score, comparator = (sum(values) / len(errors) for values in zip(*errors))
        summary = dict(count=len(errors), ridge=float(score), comparator=float(comparator))
        if args.exact:
            summary.update(ridge_exact=ratio(score), comparator_exact=ratio(comparator))
        if key == 'pooled':
            require(comparator == baseline, 'Archived comparator does not reproduce the record')
            require(score < baseline, 'Record not improved')
            summary.update(rmse=math.sqrt(score), reduction=float(1 - score / baseline),
                           fraction_sha256=hashlib.sha256(ratio(score).encode()).hexdigest())
        report[key] = summary
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
