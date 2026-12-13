"""Exploratory float64 diagnostics, not the exact scoring implementation."""

import json
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np

data = json.loads((Path(sys.argv[1]) / 'benchmark.json').read_text())
names, targets, features = zip(*data['rows'])
response = np.array(targets, float)
raw = np.array(features, float)
labels = np.array([''.join(sorted(re.findall('[A-Z][a-z]?', name))) for name in names])
indices = np.arange(len(names))
scored = np.isin(indices, data['scored_indices'])
systems = np.unique(labels[scored])
folds = next(run for key, run in data['archived_runs'].items() if key.endswith('07_08_16_39_12'))
outer = [~np.isin(indices, held) for held, pred in folds]
codes = 'glpuidvthcWwRrEeVbMm'


def loss(train, test, model, params):
    minimum = raw[train].min(axis=0)
    width = np.ptp(raw[train], axis=0)
    scaled = (raw - minimum) / np.where(width, width, 1) * (width != 0)
    values = dict(zip(codes, scaled.T))
    design = np.column_stack([np.prod([values[key] for key in term], axis=0) for term in model.split()])
    basis = design[train]
    observed = response[train]
    means = basis.mean(axis=0)
    centered = basis - means
    gram = centered.T @ centered / len(observed)
    rhs = centered.T @ (observed - observed.mean()) / len(observed)
    predictions = []
    for param in params:
        if param < 0:
            weights = np.linalg.solve(gram + 10.**param * np.eye(len(means)), rhs)
            predictions.append(observed.mean() + (design[test] - means) @ weights)
        else:
            distance = ((design[test, None] - basis)**2).sum(axis=2)
            cutoff = np.sort(distance, axis=1)[:, param-1:param]
            selected = distance <= cutoff + 1e-14
            predictions.append(selected @ observed / selected.sum(axis=1))
    return ((np.array(predictions) - response[test])**2).sum(axis=1)


def grouped(pool):
    for system in systems:
        test = pool & (labels == system) & scored
        if test.any():
            yield pool & (labels != system), test


models = ['t i h d c','g l i h c','g l i h c cr ce','g l i h c cb ce',
          'g l i h c ce cV','g l i h c ce ch','g l i h c ce ci',
          'g l i h c ce cl','g l i h c ce cg','g l i h c ce cV ch ci',
          'g l i h c ce cV cr cb','g l i h c ce cV p v','g l i h c ce cV M d',
          'l i h M d c ce cV','g i h M d c ce cV','l i h v c ce cV',
          'g l p u i d v t h c','g l i h c ce cV cc tt']
core = 'i h v c ce cg'
chosen = core + ' vh cW'
for host in ['i h v', 'i h v g', 'i h v p', 'i h v l', 'i h v u']:
    for slope in ['ce cg','ce cV','ce cg cr cb','ce cg hh ii','ce cg ci ch','ce cg cl cV']:
        models.append(host + ' c ' + slope)
for extra in ('iv ih vh vv ig hg vg it ht vt ip hp vp id hd vd iu hu vu '
              'cR cE cW cM cv cu ct cp cd cw cm').split() + [
                  'iv ih vh','iv hv vv','ig hg vg','it ht vt','id hd vd','iu hu vu','V R']:
    models.append(core + ' ' + extra)
for coupling in ['vh','hu']:
    base = core + ' ' + coupling
    for extra in ['ct','cW','ct cW','it','it ct','ht ct','ht it ct','it cW','ct t',
                  'ct cl','ct cr','ct cb','ct ch','ct ci','ct cc']:
        models.append(base + ' ' + extra)
    for key in base.split():
        models.append(' '.join(item for item in base.split() if item != key))
models = list(dict.fromkeys(models))
params = [-6,-5,-4,-3,1,2,3]


def evaluate(splits):
    totals = np.zeros((len(models), len(params)))
    count = 0
    for train, test in splits:
        totals += np.array([loss(train, test, model, params) for model in models])
        count += test.sum()
    return totals/count


def nested():
    print(dict(zip(codes, data['columns'])))
    print(len(models), 'candidate entries (126 distinct bases); negative = ridge power, positive = k:', params)
    results = []
    for number, pool in enumerate(outer):
        others = outer[number//5*5:number//5*5+5]
        composition = evaluate((pool & mask, pool & ~mask & scored) for mask in others if mask is not pool)
        system = evaluate(grouped(pool))
        row = []
        for criterion in [composition, system, .8*composition + .2*system]:
            for subset, columns in [(models,range(7)), ([chosen],range(4)), (models,range(4,7))]:
                _, model, param = min((criterion[models.index(model),col],model,params[col])
                                      for model in subset for col in columns)
                row.append((model,param,loss(pool,~pool & scored,model,[param])[0]))
        results.append(row)
    strategies = [f'{criterion} / {scope}' for criterion in ('composition', 'system', '80:20')
                  for scope in ('all', 'fixed basis', 'neighbors')]
    for label, strategy in zip(strategies, zip(*results)):
        print(label, sum(item[2] for item in strategy)/232,
              Counter(item[:2] for item in strategy).most_common(4))
    replay = evaluate((pool,~pool & scored) for pool in outer)
    system = evaluate(grouped(indices>=0))
    for label, criterion in [('replay', replay), ('system', system), ('80:20', .8*replay+.2*system)]:
        for columns in [range(4),range(4,7)]:
            print(label, min((float(criterion[num,col]),model,params[col])
                             for num,model in enumerate(models) for col in columns))
    print('Basis / replay MSE / leave-system-out MSE')
    for model in [models[0],models[2],models[-1],core,core+' vh',core+' vh ct',chosen]:
        print(model,replay[models.index(model)],system[models.index(model)])
    print('Fixed recipe, leave-system-out MSE')
    for train,test in grouped(indices>=0):
        print(labels[test][0],loss(train,test,chosen,[-4])/test.sum())


if __name__ == '__main__':
    nested()
